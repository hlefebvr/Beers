/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsLambdaCleanup.h"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

#include "bilevel/data/env_flag.hpp"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"
#include "mip/HighsDomain.h"
#include "mip/HighsLambdaCleanupTrace.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

// The input is nonzero. Keep a portable implementation for compilers that
// do not expose the GCC/Clang intrinsic, including MSVC.
static constexpr int cleanupTrailingZerosPortable(uint64_t value) {
  return (value & uint64_t{1}) ? 0 : 1 + cleanupTrailingZerosPortable(value >> 1);
}
static_assert(cleanupTrailingZerosPortable(uint64_t{1}) == 0, "low bit");
static_assert(cleanupTrailingZerosPortable(uint64_t{1} << 37) == 37, "middle bit");
static_assert(cleanupTrailingZerosPortable(uint64_t{1} << 63) == 63, "high bit");

static int cleanupTrailingZeros(uint64_t value) {
  assert(value != 0);
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(value);
#else
  return cleanupTrailingZerosPortable(value);
#endif
}

// Simplex iterations of the solve that just returned: a failed solve reports
// -1, which must not be summed into the counters.
static int64_t lastRunIters(const LpSolveResult& result) {
  return std::max<int64_t>(0, result.simplex_iterations);
}

// One cleanup solve: the remaining wall time and, under the worker's clamp,
// its work deadline.  Both are per solve; the backend converts them for its
// own clocks and restores its configuration afterwards.
//
// Wall time: worker.lp is a separate persistent LP with no deadline of its
// own; a node whose branch() runs after -t would otherwise grind a full
// (often large) LP -- and run() fires several (warm, cold retry, mixed-row
// probe) -- for 100+ s past the limit, the tree driver only re-checking the
// clock at the next node (the cause of the -j>=2 wall-limit overruns on the
// pair models).  Once the wall is spent the solve returns at once with
// kTimeLimit, which every caller treats as a sound fallback -- never a prune
// or a repair.  An infinite outer limit leaves the limit alone.
static LpSolveRequest cleanupRequest(const HighsMipSolverData& mipdata,
                                     const HighsLambdaCleanupWorker& worker,
                                     LpStart start) {
  LpSolveRequest request;
  request.start = start;
  request.time_limit =
      std::max(0.0, mipdata.mipsolver.options_mip_->time_limit -
                        mipdata.mipsolver.timer_.read());
  if (worker.clamp) request.work_deadline = worker.stop_tick;
  return request;
}

void HighsLambdaCleanup::traceOutcome(HighsLambdaCleanupWorker& worker,
                                      bool changed, int64_t num_candidates) {
  lambda_cleanup_trace::outcome(worker, changed, num_candidates);
}

// DEFAULT ON.  HBS_LAMBDA_CLEANUP=0 restores the un-cleaned pair scoring.
// Flipped after a 434-instance measurement: +8 solved, zero lost, search
// tree cut by 63%.  (full numbers: docs/lambda_cleanup.md)
bool lambdaCleanupEnabled() {
  static const bool on = [] {
    const char* e = std::getenv("HBS_LAMBDA_CLEANUP");
    return !e || std::atoi(e) != 0;
  }();
  return on;
}

// Preserve signed zeros too: sparse updates must not silently retain a
// different zero representation than the full-vector update would install.
// NaNs compare unequal (never "unchanged"), so they are sent through the
// normal API validation.  Branch-free form: equal non-NaN doubles with the same sign of zero
// are exactly the bit-identical non-NaN ones (the per-element branches of
// a == b && (a != 0 || ...) mispredicted on mixed zero / nonzero vectors).
static inline bool sameCleanupValue(const double a, const double b) {
  uint64_t x, y;
  std::memcpy(&x, &a, sizeof x);
  std::memcpy(&y, &b, sizeof y);
  return (x == y) & (a == a);
}

// DEFAULT ON.  HBS_USERSOL_DUAL_REPAIR=0 restores the plain discard of a
// user solution whose duals do not certify (see the header).
bool userSolutionDualRepairEnabled() {
  static const bool on = [] {
    const char* e = std::getenv("HBS_USERSOL_DUAL_REPAIR");
    return !e || std::atoi(e) != 0;
  }();
  return on;
}

// Per-call scratch of HighsLambdaCleanup::run (see the header comment).
// Every buffer is assigned/resized at the start of the code that uses it;
// no state is carried between calls, only capacity.
struct HighsLambdaCleanupWorker::Scratch {
  std::vector<HighsMipSolverData::ComplementarityPairValue> pv;
  std::vector<double> lb, ub;
  std::vector<double> w, vals;
  std::vector<LpIndex> idx;
  std::vector<double> v1, v2;
  // pv holds the pair values of the last run() call at pv_sol (see
  // lambdaCleanupPairValues)
  bool pv_filled = false;
  const std::vector<double>* pv_sol = nullptr;
  // HBS_LAMBDA_CLEANUP_PV_INCR: pv persists across calls and only
  // the pairs with a changed input are re-evaluated.  The inputs of a pair
  // value are the clamped values of its columns (and of its row's support
  // for a row pair) and, for a row pair, its row's local bounds; a pair
  // whose inputs are all bitwise unchanged keeps its value, the others are
  // re-evaluated by complementarityPairValue (a row pair's activity sum only
  // when a support value changed), so pv is bitwise that of a full pass.
  int64_t inc_gen = -1;
  size_t inc_ncol = 0;
  bool inc_valid = false;
  std::vector<HighsInt> inc_cols;       // referenced columns
  std::vector<double> inc_colval;       // their clamped values, last call
  std::vector<HighsInt> inc_col_start;  // column -> 2 * pair + (1: row support)
  std::vector<HighsInt> inc_col_ref;
  std::vector<uint8_t> inc_summed;      // row pair r is summed (cacheable)
  std::vector<double> inc_rowlo, inc_rowup;  // row pair's clamp bounds
  std::vector<double> act;              // activity per row pair
  // Anchored activity sums (bitwise): per summed row pair r, its row's
  // entries are in 64-entry blocks; rp_mask has a bit per entry whose
  // clamped value is nonzero, rp_pre[b] the sum of the nonzero terms before
  // block b (in row order, from +0.0), rp_minchg the first entry changed
  // since the last sum.  A sum restarts at the first changed block's anchor
  // and adds only the nonzero terms: a zero term adds +-0.0 to a sum that
  // started at +0.0, which leaves it bitwise unchanged (the sum is never
  // -0.0), so this is the full row-order sum bit for bit.
  std::vector<HighsInt> inc_col_pos;  // per ref: entry in its row, or -1
  std::vector<HighsInt> rp_start;     // per row pair: first entry slot
  std::vector<HighsInt> rp_slot;      // per entry: index into inc_colval
  std::vector<HighsInt> rp_wstart;    // per row pair: first block
  std::vector<uint64_t> rp_mask;
  std::vector<double> rp_pre;
  std::vector<HighsInt> rp_minchg;
  // Inc_cols as runs of consecutive columns (first index, length), and
  // the cleanup columns as runs of consecutive model columns (first
  // cleanup column, length; built per structure generation), for the
  // two-at-a-time compare passes.
  std::vector<std::pair<HighsInt, HighsInt>> inc_runs;
  int64_t fc_runs_gen = -1;
  std::vector<std::pair<HighsInt, HighsInt>> fc_runs;
  std::vector<uint8_t> dirty;           // per pair: 1 value, 2 activity
  std::vector<HighsInt> dirty_list;
  std::vector<HighsInt> uncached;       // pairs evaluated on every call
  // What the incremental pass maintains for run()'s per-call update.
  // viol[i] = pair i violated (valid, violation > feastol) at the last
  // evaluation, num_viol their count.  wdirty / wdirty_list: pairs
  // re-evaluated since the last weight pass (their value may have
  // changed); w_full: the next weight pass recomputes every weight (no
  // incremental history, or the LP's applied costs were reset).
  std::vector<uint8_t> viol;
  // Cand[i] = pair i passes the branching loop's candidate test
  // (valid and !(violation <= feastol)), kept with viol by the incremental
  // pass; cand_ok when the last pass maintained it (PV_INCR).
  std::vector<uint8_t> cand;
  bool cand_ok = false;
  int64_t num_viol = 0;
  double viol_tol = -1.0;
  std::vector<uint8_t> wdirty;
  std::vector<HighsInt> wdirty_list;
  bool w_full = true;
  // Pairs of each cleanup column (ascending), for the incremental weight
  // pass: a column's weight is re-summed over its pairs in the same order
  // as the full pass, so it is bitwise the full pass's value.
  int64_t colpairs_gen = -1;
  std::vector<HighsInt> colpairs_start, colpairs;
  std::vector<uint8_t> wcol_mark;
  std::vector<HighsInt> wcols;
  // Incremental row update: the mutable rows (fixed support or row
  // pair), the distinct model columns of their fixed entries with the
  // rows using each (rows ascending), the node-solution value of each such
  // column and the local row bounds of each row-pair row at the last
  // sparse row update (bit compared), and whether applied_rl / applied_ru
  // hold that update's values for every mutable row (rows_valid).
  int64_t rows_gen = -1;
  std::vector<HighsInt> mut_rows;
  std::vector<HighsInt> fix_cols, fix_start, fix_rows;
  std::vector<double> fix_val;
  std::vector<double> rp_lo, rp_up;  // by mutable-row slot
  std::vector<HighsInt> mut_slot;    // row -> mutable-row slot, -1 constant
  std::vector<uint8_t> row_mark;
  std::vector<HighsInt> row_dirty;
  bool rows_valid = false;
};

// Incremental pair values in run()'s pair pass (see Scratch), default on.
// HBS_LAMBDA_CLEANUP_PV_INCR=0 is the full-pass reference of the ctest
// check_lambda_sparse.py and stays only for it; HBS_LAMBDA_CLEANUP_PV_CHECK=1
// (diagnostic) recomputes every pair in full and aborts on any bit difference.
static bool lambdaCleanupPvIncr() {
  static const bool on = highs::bilevel::util::hbs_env_on(
      "HBS_LAMBDA_CLEANUP_PV_INCR", true);
  return on;
}

// Bitwise equality, a NaN equal to itself: the incremental pair pass uses
// it to ask "is this input unchanged since the last call", where an
// unchanged NaN must not force a re-evaluation every call.  (Unlike
// sameCleanupValue above, which sends a NaN to the LP API's validation.)
static bool sameBits(double a, double b) {
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

// Fill sc.pv for every pair at (sol, localdom), incrementally (see Scratch).
static void pairValuesIncremental(
    const HighsMipSolverData& mipdata, const HighsLambdaCleanup& lc,
    const HighsDomain& localdom, const std::vector<double>& sol,
    const double feastol, HighsLambdaCleanupWorker::Scratch& sc) {
  const HighsLp& model = *mipdata.mipsolver.model_;
  const auto& pairs = model.bilevel_.pairs;
  const auto& row_pairs = model.bilevel_.row_pairs;
  const HighsInt ncp = (HighsInt)pairs.size();
  const HighsInt num_rp = (HighsInt)row_pairs.size();
  const HighsInt numpairs = ncp + num_rp;
  const HighsInt numcol = (HighsInt)sol.size();
  const size_t clampcols = localdom.col_lower_.size();
  const size_t clamprows = localdom.row_lower_.size();
  auto rowLo = [&](HighsInt row) {
    return (size_t)row < clamprows ? localdom.row_lower_[row] : -kHighsInf;
  };
  auto rowUp = [&](HighsInt row) {
    return (size_t)row < clamprows ? localdom.row_upper_[row] : kHighsInf;
  };
  if (sc.inc_gen != lc.generation || sc.inc_ncol != sol.size() ||
      sc.pv.size() != (size_t)numpairs || sc.viol_tol != feastol) {
    sc.inc_gen = lc.generation;
    sc.inc_ncol = sol.size();
    sc.inc_valid = false;
    sc.pv.assign(numpairs, HighsMipSolverData::ComplementarityPairValue());
    sc.inc_summed.assign(num_rp, 0);
    sc.uncached.clear();
    std::vector<HighsInt> pos(numcol, -1);
    sc.inc_cols.clear();
    std::vector<std::pair<HighsInt, HighsInt>> refs;  // (column, ref)
    std::vector<HighsInt> refpos;  // entry in the row (row refs), else -1
    // The referenced columns are kept in ascending order, so the
    // per-call scan reads the solution and the bounds in address order;
    // which pairs a change marks does not depend on the order.
    auto ref = [&](HighsInt c, HighsInt r, HighsInt p = -1) {
      pos[c] = 0;
      refs.emplace_back(c, r);
      refpos.push_back(p);
    };
    sc.rp_start.assign(num_rp + 1, 0);
    sc.rp_wstart.assign(num_rp + 1, 0);
    sc.rp_slot.clear();
    for (HighsInt i = 0; i < ncp; ++i) {
      const auto& pr = pairs[i];
      if (pr.first < 0 || pr.second < 0 || pr.first >= numcol ||
          pr.second >= numcol) {
        sc.uncached.push_back(i);
        continue;
      }
      ref(pr.first, 2 * i);
      ref(pr.second, 2 * i);
    }
    for (HighsInt r = 0; r < num_rp; ++r) {
      const auto& pr = row_pairs[r];
      const HighsInt row = pr.first, i = ncp + r;
      if (row < 0 || pr.second < 0 || pr.second >= numcol ||
          row + 1 >= (HighsInt)mipdata.ARstart_.size()) {
        sc.uncached.push_back(i);
        continue;
      }
      sc.inc_summed[r] = 1;
      ref(pr.second, 2 * i);
      const HighsInt k0 = mipdata.ARstart_[row];
      for (HighsInt k = k0; k < mipdata.ARstart_[row + 1]; ++k)
        ref(mipdata.ARindex_[k], 2 * i + 1, k - k0);
    }
    sc.inc_runs.clear();
    for (HighsInt c = 0; c < numcol; ++c) {
      if (pos[c] < 0) continue;
      pos[c] = (HighsInt)sc.inc_cols.size();
      if (!sc.inc_cols.empty() && sc.inc_cols.back() == c - 1)
        ++sc.inc_runs.back().second;
      else
        sc.inc_runs.emplace_back(pos[c], 1);
      sc.inc_cols.push_back(c);
    }
    // Entry slots and blocks per row pair (empty for an unsummed one).
    for (HighsInt r = 0; r < num_rp; ++r) {
      HighsInt len = 0;
      if (sc.inc_summed[r]) {
        const HighsInt row = row_pairs[r].first;
        len = mipdata.ARstart_[row + 1] - mipdata.ARstart_[row];
        for (HighsInt k = mipdata.ARstart_[row]; k < mipdata.ARstart_[row + 1];
             ++k)
          sc.rp_slot.push_back(pos[mipdata.ARindex_[k]]);
      }
      sc.rp_start[r + 1] = sc.rp_start[r] + len;
      sc.rp_wstart[r + 1] = sc.rp_wstart[r] + (len + 63) / 64;
    }
    sc.rp_mask.assign(sc.rp_wstart[num_rp], 0);
    sc.rp_pre.assign(sc.rp_wstart[num_rp], 0.0);
    sc.rp_minchg.assign(num_rp, 0);
    const size_t ns = sc.inc_cols.size();
    sc.inc_col_start.assign(ns + 1, 0);
    for (const auto& cr : refs) ++sc.inc_col_start[pos[cr.first] + 1];
    for (size_t j = 0; j < ns; ++j) sc.inc_col_start[j + 1] += sc.inc_col_start[j];
    sc.inc_col_ref.assign(refs.size(), 0);
    sc.inc_col_pos.assign(refs.size(), -1);
    std::vector<HighsInt> fill(sc.inc_col_start.begin(), sc.inc_col_start.end() - 1);
    for (size_t k = 0; k < refs.size(); ++k) {
      const HighsInt at = fill[pos[refs[k].first]]++;
      sc.inc_col_ref[at] = refs[k].second;
      sc.inc_col_pos[at] = refpos[k];
    }
    sc.inc_colval.assign(ns, 0.0);
    sc.inc_rowlo.assign(num_rp, 0.0);
    sc.inc_rowup.assign(num_rp, 0.0);
    sc.act.assign(num_rp, 0.0);
    sc.dirty.assign(numpairs, 0);
    sc.viol.assign(numpairs, 0);
    sc.cand.assign(numpairs, 0);
    sc.num_viol = 0;
    sc.viol_tol = feastol;
    sc.wdirty.assign(numpairs, 0);
    sc.wdirty_list.clear();
    sc.w_full = true;
  }
  // Record pair i's (re-)evaluated value: violated flag, count, and the
  // weight pass's dirty mark.
  auto noteEval = [&](HighsInt i) {
    const uint8_t v = sc.pv[i].valid && sc.pv[i].violation > feastol;
    sc.num_viol += (int64_t)v - (int64_t)sc.viol[i];
    sc.viol[i] = v;
    sc.cand[i] = sc.pv[i].valid && !(sc.pv[i].violation <= feastol);
    if (!sc.wdirty[i]) {
      sc.wdirty[i] = 1;
      sc.wdirty_list.push_back(i);
    }
  };
  auto evalPair = [&](HighsInt i) {
    if (i < ncp) {
      sc.pv[i] = mipdata.complementarityPairValue(i, sol, &localdom);
      return;
    }
    const HighsInt r = i - ncp;
    if (!sc.inc_summed[r]) {
      sc.pv[i] = mipdata.complementarityPairValue(i, sol, &localdom);
      return;
    }
    sc.pv[i] = mipdata.complementarityPairValue(i, sol, &localdom, &sc.act[r]);
  };
  // Row pair r's activity from its first changed block on (see Scratch).
  auto anchoredActivity = [&](HighsInt r) {
    const HighsInt row = row_pairs[r].first;
    const double* const a = mipdata.ARvalue_.data() + mipdata.ARstart_[row];
    const HighsInt* const slot = sc.rp_slot.data() + sc.rp_start[r];
    const double* const val = sc.inc_colval.data();
    uint64_t* const mask = sc.rp_mask.data() + sc.rp_wstart[r];
    double* const pre = sc.rp_pre.data() + sc.rp_wstart[r];
    const HighsInt nw = sc.rp_wstart[r + 1] - sc.rp_wstart[r];
    HighsInt b = sc.rp_minchg[r] >> 6;
    double s = b < nw ? pre[b] : 0.0;
    for (; b < nw; ++b) {
      pre[b] = s;
      uint64_t m = mask[b];
      while (m) {
        const HighsInt k = (b << 6) + (HighsInt)cleanupTrailingZeros(m);
        s += a[k] * val[slot[k]];
        m &= m - 1;
      }
    }
    sc.rp_minchg[r] = sc.rp_start[r + 1] - sc.rp_start[r];
    return s;
  };
  for (HighsInt i : sc.uncached) {
    sc.pv[i] = mipdata.complementarityPairValue(i, sol, &localdom);
    noteEval(i);
  }
  if (!sc.inc_valid) {
    for (size_t j = 0; j < sc.inc_cols.size(); ++j) {
      const HighsInt c = sc.inc_cols[j];
      double v = sol[c];
      if ((size_t)c < clampcols)
        v = std::max(localdom.col_lower_[c], std::min(v, localdom.col_upper_[c]));
      sc.inc_colval[j] = v;
    }
    for (HighsInt r = 0; r < num_rp; ++r) {
      if (!sc.inc_summed[r]) continue;
      const HighsInt row = row_pairs[r].first;
      sc.inc_rowlo[r] = rowLo(row);
      sc.inc_rowup[r] = rowUp(row);
      const HighsInt e0 = sc.rp_start[r], len = sc.rp_start[r + 1] - e0;
      uint64_t* const mask = sc.rp_mask.data() + sc.rp_wstart[r];
      for (HighsInt w = sc.rp_wstart[r]; w < sc.rp_wstart[r + 1]; ++w)
        sc.rp_mask[w] = 0;
      for (HighsInt k = 0; k < len; ++k)
        if (sc.inc_colval[sc.rp_slot[e0 + k]] != 0.0)
          mask[k >> 6] |= uint64_t{1} << (k & 63);
      sc.rp_minchg[r] = 0;
      sc.act[r] = anchoredActivity(r);
    }
    for (HighsInt i = 0; i < ncp; ++i)
      evalPair(i);
    for (HighsInt r = 0; r < num_rp; ++r)
      if (sc.inc_summed[r]) evalPair(ncp + r);
    sc.inc_valid = true;
    // Every pair holds a fresh value: count afresh, full weight pass next.
    sc.num_viol = 0;
    for (HighsInt i = 0; i < numpairs; ++i) {
      sc.viol[i] = sc.pv[i].valid && sc.pv[i].violation > feastol;
      sc.cand[i] = sc.pv[i].valid && !(sc.pv[i].violation <= feastol);
      sc.num_viol += sc.viol[i];
    }
    sc.w_full = true;
  } else {
    sc.dirty_list.clear();
    auto mark = [&](HighsInt i, uint8_t what) {
      if (!sc.dirty[i]) sc.dirty_list.push_back(i);
      sc.dirty[i] |= what;
    };
    // One referenced column: re-read its clamped value, and on a bitwise
    // change record it and mark the pairs reading it.
    auto scanCol = [&](size_t j) {
      const HighsInt c = sc.inc_cols[j];
      double v = sol[c];
      if ((size_t)c < clampcols)
        v = std::max(localdom.col_lower_[c], std::min(v, localdom.col_upper_[c]));
      if (sameBits(v, sc.inc_colval[j])) return;
      sc.inc_colval[j] = v;
      for (HighsInt k = sc.inc_col_start[j]; k < sc.inc_col_start[j + 1]; ++k) {
        const HighsInt rf = sc.inc_col_ref[k];
        if (rf & 1) {
          // A row-support entry: its nonzero bit and the row's first change.
          const HighsInt r = (rf >> 1) - ncp, p = sc.inc_col_pos[k];
          uint64_t& w = sc.rp_mask[sc.rp_wstart[r] + (p >> 6)];
          const uint64_t bit = uint64_t{1} << (p & 63);
          w = v != 0.0 ? (w | bit) : (w & ~bit);
          sc.rp_minchg[r] = std::min(sc.rp_minchg[r], p);
        }
        mark(rf >> 1, (rf & 1) ? 2 : 1);
      }
    };
    // Columns in ascending order, two at a time inside a run of consecutive
    // columns below the clamp size: the pair's clamped values are computed
    // with MINPD / MAXPD (min(up, v) and max(m, lo) return the same operand
    // as std::min(v, up) and std::max(lo, m) for every input, NaNs and
    // signed zeros included), and a pair whose two values are bitwise the
    // cached ones is skipped; any other pair goes through scanCol.
    for (const auto& run : sc.inc_runs) {
      size_t j = (size_t)run.first;
      const size_t jend = j + (size_t)run.second;
#if defined(__SSE2__)
      const size_t c0 = (size_t)sc.inc_cols[j];
      if (c0 + (size_t)run.second <= clampcols) {
        const double* const xs = sol.data() + c0;
        const double* const lo = localdom.col_lower_.data() + c0;
        const double* const up = localdom.col_upper_.data() + c0;
        const double* const cv = sc.inc_colval.data() + j;
        for (size_t d = 0; j + 2 <= jend; j += 2, d += 2) {
          const __m128d m = _mm_min_pd(_mm_loadu_pd(up + d), _mm_loadu_pd(xs + d));
          const __m128d v = _mm_max_pd(m, _mm_loadu_pd(lo + d));
          const __m128i eq = _mm_cmpeq_epi32(
              _mm_castpd_si128(v),
              _mm_loadu_si128(reinterpret_cast<const __m128i*>(cv + d)));
          if (_mm_movemask_epi8(eq) == 0xFFFF) continue;
          scanCol(j);
          scanCol(j + 1);
        }
      }
#endif
      for (; j < jend; ++j) scanCol(j);
    }
    for (HighsInt r = 0; r < num_rp; ++r) {
      if (!sc.inc_summed[r]) continue;
      const HighsInt row = row_pairs[r].first;
      const double lo = rowLo(row), up = rowUp(row);
      if (sameBits(lo, sc.inc_rowlo[r]) && sameBits(up, sc.inc_rowup[r])) continue;
      sc.inc_rowlo[r] = lo;
      sc.inc_rowup[r] = up;
      mark(ncp + r, 1);
    }
    for (HighsInt i : sc.dirty_list) {
      if ((sc.dirty[i] & 2) && i >= ncp)
        sc.act[i - ncp] = anchoredActivity(i - ncp);
      sc.dirty[i] = 0;
      evalPair(i);
      noteEval(i);
    }
  }
  // PV_CHECK=2: the failing control -- perturb one cached value by one ulp
  // first, so a live check must abort.
  static const int check = std::getenv("HBS_LAMBDA_CLEANUP_PV_CHECK")
                               ? std::atoi(std::getenv("HBS_LAMBDA_CLEANUP_PV_CHECK"))
                               : 0;
  if (check == 0) return;
  if (check == 2 && numpairs > 0)
    sc.pv[0].violation = std::nextafter(sc.pv[0].violation, kHighsInf);
  for (HighsInt i = 0; i < numpairs; ++i) {
    const auto ref = mipdata.complementarityPairValue(i, sol, &localdom);
    const auto& v = sc.pv[i];
    if (ref.valid != v.valid || ref.is_row != v.is_row ||
        ref.primal_col != v.primal_col || ref.row != v.row ||
        ref.dual_col != v.dual_col || !sameBits(ref.primal, v.primal) ||
        !sameBits(ref.dual, v.dual) || !sameBits(ref.violation, v.violation) ||
        !sameBits(ref.col_value, v.col_value) ||
        !sameBits(ref.col_boundval, v.col_boundval) ||
        ref.col_boundtype != v.col_boundtype ||
        !sameBits(ref.row_activity, v.row_activity) ||
        !sameBits(ref.row_boundval, v.row_boundval) ||
        ref.row_boundtype != v.row_boundtype) {
      std::fprintf(stderr, "HBS_LAMBDA_CLEANUP_PV_CHECK mismatch pair %d\n", (int)i);
      std::abort();
    }
  }
}

const std::vector<HighsMipSolverData::ComplementarityPairValue>*
lambdaCleanupPairValues(const HighsLambdaCleanupWorker& worker,
                        const std::vector<double>& sol) {
  const HighsLambdaCleanupWorker::Scratch* sc = worker.scratch.get();
  return sc && sc->pv_filled && sc->pv_sol == &sol ? &sc->pv : nullptr;
}

const uint8_t* lambdaCleanupCandidateFlags(
    const HighsLambdaCleanupWorker& worker, const std::vector<double>& sol) {
  const HighsLambdaCleanupWorker::Scratch* sc = worker.scratch.get();
  return sc && sc->pv_filled && sc->pv_sol == &sol && sc->cand_ok &&
                 sc->cand.size() == sc->pv.size()
             ? sc->cand.data()
             : nullptr;
}

HighsLambdaCleanupWorker::HighsLambdaCleanupWorker() : scratch(new Scratch()) {}
HighsLambdaCleanupWorker::~HighsLambdaCleanupWorker() = default;

void HighsLambdaCleanup::build(const HighsMipSolverData& mipdata) {
  built = false;
  build_status = BuildStatus::kNeverBuilt;
  ++generation;
  float_cols.clear();
  cleanup_col_of.clear();
  pair_dual_col.clear();
  rows.clear();

  const HighsMipSolver& mipsolver = mipdata.mipsolver;
  const HighsLp& model = *mipsolver.model_;
  const auto& pairs = model.bilevel_.pairs;
  const auto& row_pairs = model.bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) {
    // Not a refusal: an SD-EXACT model (kkt_reformulation::enable_sd_exact_mode
    // drops every complementarity) legitimately lands here, and so does any
    // plain MIP.  Recorded so the user-solution report does not blame the
    // closure guard, which never ran.
    build_status = BuildStatus::kNoPairs;
    return;
  }
  const HighsInt num_col = model.num_col_;
  const HighsInt num_row = model.num_row_;

  // Columns that must never float: the primal side of a column pair (its
  // value IS the pair's partner value), and any column in the support of a
  // row_pairs row (moving it would move a branched row's activity, i.e. the
  // primal side of a row pair).  The same test is applied to the seeds: a
  // dual column that fails it stays fixed and its pair keeps the raw dual --
  // graceful per-pair degradation instead of refusing the whole structure.
  // Zero cost is part of the test for a second reason: the incumbent overlay
  // reuses the node LP objective, which is only exact when every overlaid
  // column has zero cost.
  std::vector<uint8_t> excluded(num_col, 0);
  for (const auto& p : pairs)
    if (p.first >= 0 && p.first < num_col) excluded[p.first] = 1;
  std::vector<uint8_t> is_rowpair_row(num_row, 0);
  for (const auto& rp : row_pairs) {
    if (rp.first < 0 || rp.first >= num_row) continue;
    is_rowpair_row[rp.first] = 1;
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    mipdata.getRow(rp.first, len, inds, vals);
    for (HighsInt k = 0; k < len; ++k) excluded[inds[k]] = 1;
  }

  auto eligible = [&](HighsInt col) {
    return !excluded[col] && model.col_cost_[col] == 0.0 &&
           mipsolver.variableType(col) == HighsVarType::kContinuous;
  };

  cleanup_col_of.assign(num_col, -1);
  bool overflow = false;
  std::vector<HighsInt> worklist;
  // Grows during seeding, then frozen as the closure guard below.
  HighsInt max_float = num_col;
  auto addFloat = [&](HighsInt col) {
    if (cleanup_col_of[col] >= 0 || overflow) return;
    if ((HighsInt)float_cols.size() >= max_float) {
      overflow = true;
      return;
    }
    cleanup_col_of[col] = (HighsInt)float_cols.size();
    float_cols.push_back(col);
    worklist.push_back(col);
  };

  const HighsInt numpairs = mipdata.numComplementarityPairs();
  for (HighsInt i = 0; i < numpairs; ++i) {
    const HighsInt dual = i < (HighsInt)pairs.size()
                              ? pairs[i].second
                              : row_pairs[i - pairs.size()].second;
    // lb >= 0 keeps the gap semantics honest: a paired dual that may go
    // negative would be driven below zero for "free" gap while |dual| still
    // reads as a violation.  Such a pair keeps its raw dual instead.
    if (dual >= 0 && dual < num_col && eligible(dual) &&
        model.col_lower_[dual] >= 0.0)
      addFloat(dual);
  }
  // Size guard: the SEEDS (the dual block) are exempt -- on KKT models they
  // are legitimately a large share of all columns.  What must not happen is
  // the CLOSURE escaping the dual block through mixed rows and pulling in a
  // large share of the rest of the model, which would make the cleanup LP a
  // second node LP.  Refuse and stay inert instead.
  const HighsInt num_seed = (HighsInt)float_cols.size();
  max_float = std::max(2 * num_seed, num_col / 2);

  // Closure to fixpoint: every model row touching a float column joins R;
  // every eligible column in an R row joins F.  Linear in nnz (each column
  // enters the worklist once, each row is expanded once).
  std::vector<uint8_t> row_in_R(num_row, 0);
  std::vector<HighsInt> R;
  while (!worklist.empty() && !overflow) {
    const HighsInt col = worklist.back();
    worklist.pop_back();
    const HighsInt start = model.a_matrix_.start_[col];
    const HighsInt end = model.a_matrix_.start_[col + 1];
    for (HighsInt k = start; k < end; ++k) {
      const HighsInt row = model.a_matrix_.index_[k];
      if (row_in_R[row]) continue;
      row_in_R[row] = 1;
      R.push_back(row);
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      mipdata.getRow(row, len, inds, vals);
      for (HighsInt j = 0; j < len; ++j)
        if (cleanup_col_of[inds[j]] < 0 && eligible(inds[j]))
          addFloat(inds[j]);
    }
  }

  if (overflow || float_cols.empty()) {
    build_status = BuildStatus::kClosureRefused;
    ++refused_;
    float_cols.clear();
    cleanup_col_of.clear();
    return;
  }

  rows_self_contained = true;
  has_narrowed_rows = false;
  rows.reserve(R.size());
  for (HighsInt row : R) {
    Row r;
    r.model_row = row;
    r.lower = model.row_lower_[row];
    r.upper = model.row_upper_[row];
    r.is_row_pair = is_rowpair_row[row] != 0;
    r.widen = std::min(1.0, mipdata.presolvedRowScale(row));
    if (r.widen < 1.0) has_narrowed_rows = true;
    // Unreachable today: every column in a row_pairs row's support is
    // excluded from the float set, so no float column has a nonzero in such
    // a row and R can only acquire it through a float support.  Kept as a
    // guarded lane (localdom row bounds per call) in case a future float
    // rule changes that; the assert documents the invariant the
    // self-containment argument additionally relies on.
    assert(!r.is_row_pair);
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    mipdata.getRow(row, len, inds, vals);
    for (HighsInt k = 0; k < len; ++k) {
      const HighsInt c = cleanup_col_of[inds[k]];
      if (c >= 0)
        r.float_entries.emplace_back(c, vals[k]);
      else
        r.fixed_entries.emplace_back(inds[k], vals[k]);
    }
    if (!r.fixed_entries.empty()) rows_self_contained = false;
    rows.push_back(std::move(r));
  }

  pair_dual_col.resize(numpairs);
  HighsInt unmapped_pairs = 0;
  for (HighsInt i = 0; i < numpairs; ++i) {
    const HighsInt dual = i < (HighsInt)pairs.size()
                              ? pairs[i].second
                              : row_pairs[i - pairs.size()].second;
    // Keep the SEEDING invariant (see the lb >= 0 test above) through the
    // closure: a dual whose lower bound may go negative was deliberately not
    // seeded, but eligible() does not carry that test, so the closure can
    // re-admit the same column via any R row.  Mapping it here would let the
    // LP buy "free" objective by driving that lambda negative while |lambda|
    // still reads as a violation -- and with no lower bound and a positive
    // cost the cleanup LP can be outright UNBOUNDED, which never reaches
    // kOptimal and so pays a warm solve plus a forced cold retry at every
    // such node before falling back anyway.  Leave it unmapped; the pair then
    // keeps its raw dual, exactly as the seeding comment promises.
    pair_dual_col[i] = (dual >= 0 && dual < num_col &&
                        model.col_lower_[dual] >= 0.0)
                           ? cleanup_col_of[dual]
                           : -1;
    if (pair_dual_col[i] < 0) ++unmapped_pairs;
  }

  built = true;
  build_status = BuildStatus::kOk;
  if (std::getenv("HBS_LAMBDA_CLEANUP_DIAG")) {
    size_t fixed_rows = 0, fixed_nnz = 0;
    for (const auto& r : rows) {
      if (!r.fixed_entries.empty()) ++fixed_rows;
      fixed_nnz += r.fixed_entries.size();
    }
    std::cout << "[lambda-cleanup-build] cols=" << float_cols.size()
              << " (seeds=" << num_seed << ") rows=" << rows.size()
              << " fixed-rows=" << fixed_rows << " fixed-nnz=" << fixed_nnz
              << " unmapped-pairs=" << unmapped_pairs << " of " << numpairs
              << "\n";
  }
}

double HighsLambdaCleanupWorker::lpEffort() const {
  return lp ? lp->effort() : 0.0;
}

double HighsLambdaCleanupWorker::ticks() const {
  return ticks_retired + lpEffort();
}

// (Re)build the worker's LP: a fresh instance from the default backend,
// configured for warm re-solves under cost/bound changes, holding the
// closure system.  `iteration_limit` is the simplex iteration limit of every
// solve (kLpCountInf: none).  False when no LP could be set up (the worker
// is then left without one, and its caller falls back).
//
// `elastic` builds the min-violation variant repairAtFixedPrimal needs:
// closure rows keep their EXACT bounds and each finite side gets a
// unit-priced slack column, so the LP measures the smallest achievable row
// violation instead of being handed feastol of it for free.  run() passes
// false and gets the feastol-widened pure-feasibility LP it has always had.
static bool buildWorkerLp(const HighsLambdaCleanup& lc,
                          const HighsMipSolverData& mipdata,
                          HighsLambdaCleanupWorker& worker, bool elastic,
                          LpCount iteration_limit) {
  if (worker.lp) worker.ticks_retired += worker.lp->effort();
  worker.lp =
      createLpSolver(lpBackendFromOptions(*mipdata.mipsolver.options_mip_),
                     lpNodeEngineFromOptions(*mipdata.mipsolver.options_mip_));
  worker.generation = -1;
  if (!worker.lp) return false;
  // the fresh LP's counter starts at 0, so the clamp's stop is the budget
  if (worker.clamp && worker.tick_budget > 0.0)
    worker.stop_tick = worker.tick_budget;
  worker.elastic = elastic;
  worker.elastic_lo.clear();
  worker.elastic_hi.clear();
  worker.applied_lb.clear();
  worker.applied_ub.clear();
  worker.applied_cost.clear();
  worker.applied_rl.clear();
  worker.applied_ru.clear();
  LpSolverInterface& lp = *worker.lp;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  // Presolve off keeps the warm basis meaningful across cost/bound changes.
  settings.presolve = LpToggle::kOff;
  // Serial, on whichever thread solves: an instance may be built on one
  // thread and solved on another, so the backend fits it at solve time.
  settings.threads = LpThreads::kSerial;
  settings.iteration_limit = iteration_limit;
  if (lp.configure(settings) == LpReturn::kError) {
    worker.lp.reset();
    return false;
  }
  if (HighsLpBackend* highs_lp = HighsLpBackend::from(&lp)) {
    // Fresh Highs instances need the profiling pointer re-attached (solveLp
    // dereferences it unconditionally; see complementarityProbeSeedLp).
    highs_lp->setProfiling(mipdata.mipsolver.profiling_);
    // Repeated warm re-solves of ONE LP with only cost/bound changes: the
    // same pattern as the node LP, so carry the density estimates rather
    // than re-learning them from zero on each call (see
    // HEkk::initialiseControl).  Performance only.
    highs_lp->setHighsOptionValue("simplex_carry_densities", true);
    highs_lp->setHighsOptionValue("simplex_carry_dse_weights", true);
  }

  const HighsLp& full = *mipdata.mipsolver.model_;
  LpModel model;
  const HighsInt n = (HighsInt)lc.float_cols.size();
  const HighsInt m = (HighsInt)lc.rows.size();
  model.num_row = m;
  // Constant rows (no fixed support, not row pairs) keep these bounds for the
  // whole solve; the others are overwritten per call.  In the NON-elastic
  // (branching) build every row is relaxed by feastol on both sides: the node
  // solution satisfies these rows only to the node LP's tolerance, and once
  // propagation has pinned many duals the EXACT system (in particular the
  // stationarity equalities) can be empty while tolerance-feasible points
  // exist -- observed as kInfeasible fallbacks on enigma.  The raw dual
  // vertex is no better a witness than a feastol-relaxed cleaned point.
  // The elastic build must NOT do that: there the same slack would be handed
  // straight to the certification gate as a row violation, which is exactly
  // the defect the elastic columns exist to measure instead.
  const double feastol = elastic ? 0.0 : mipdata.feastol;
  model.row_lower.resize(m);
  model.row_upper.resize(m);
  // The closure is row-wise; it is assembled row-wise here and transposed
  // below into the model's column-wise matrix.
  std::vector<LpIndex> row_start(1, 0), row_index;
  std::vector<double> row_value;
  if (elastic) {
    worker.elastic_lo.assign(m, -1);
    worker.elastic_hi.assign(m, -1);
  }
  HighsInt num_col = n;
  for (HighsInt r = 0; r < m; ++r) {
    const auto& row = lc.rows[r];
    model.row_lower[r] =
        row.lower == -kHighsInf ? row.lower : row.lower - feastol * row.widen;
    model.row_upper[r] =
        row.upper == kHighsInf ? row.upper : row.upper + feastol * row.widen;
    for (const auto& e : row.float_entries) {
      row_index.push_back(e.first);
      row_value.push_back(e.second);
    }
    if (elastic) {
      // +1 on the lower side, -1 on the upper: activity + s_lo - s_hi in
      // [lower, upper] is activity in [lower - s_lo, upper + s_hi], so each
      // slack's VALUE is that side's violation, in the same absolute units
      // solutionFeasible measures row infeasibility in.  A side with no
      // finite bound has nothing to relax and gets no column.
      if (row.lower != -kHighsInf) {
        worker.elastic_lo[r] = num_col++;
        row_index.push_back(worker.elastic_lo[r]);
        row_value.push_back(1.0);
      }
      if (row.upper != kHighsInf) {
        worker.elastic_hi[r] = num_col++;
        row_index.push_back(worker.elastic_hi[r]);
        row_value.push_back(-1.0);
      }
    }
    row_start.push_back((LpIndex)row_index.size());
  }
  model.num_col = num_col;
  // Transpose: each column lists its rows in increasing order.
  const LpIndex num_nz = (LpIndex)row_index.size();
  model.a_start.assign(num_col + 1, 0);
  for (LpIndex k = 0; k < num_nz; ++k) ++model.a_start[row_index[k] + 1];
  for (HighsInt c = 0; c < num_col; ++c)
    model.a_start[c + 1] += model.a_start[c];
  model.a_index.resize(num_nz);
  model.a_value.resize(num_nz);
  {
    std::vector<LpIndex> fill(model.a_start.begin(), model.a_start.end() - 1);
    for (HighsInt r = 0; r < m; ++r)
      for (LpIndex k = row_start[r]; k < row_start[r + 1]; ++k) {
        const LpIndex pos = fill[row_index[k]]++;
        model.a_index[pos] = r;
        model.a_value[pos] = row_value[k];
      }
  }
  // Float columns: zero cost (their values are not what is being minimised)
  // and the MODEL's own bounds.  Elastic columns: [0, inf) at cost 1, so the
  // optimal objective is the minimum total row violation.  Unit weights, not
  // row-scaled ones, because the gate's row test is absolute too.
  model.col_cost.assign(n, 0.0);
  model.col_cost.resize(num_col, 1.0);
  model.col_lower.assign(num_col, 0.0);
  model.col_upper.assign(num_col, kHighsInf);
  for (HighsInt c = 0; c < n; ++c) {
    model.col_lower[c] = full.col_lower_[lc.float_cols[c]];
    model.col_upper[c] = full.col_upper_[lc.float_cols[c]];
  }
  if (!elastic && lambda_cleanup_trace::enabled()) {
    // HBS_LAMBDA_CLEANUP_TRACE: the build record, with the mixed rows the
    // infeasibility probe frees.
    std::vector<HighsInt> mixed;
    for (HighsInt r = 0; r < m; ++r)
      if (lc.rows[r].is_row_pair || !lc.rows[r].fixed_entries.empty()) mixed.push_back(r);
    lambda_cleanup_trace::model(worker, (int64_t)lc.generation, model, iteration_limit, lc.rows_self_contained,
                                mipdata.feastol, mixed);
  }
  // applied_cost restarts from the model's zeros: next weight pass in full;
  // the applied row sides are the model's: next row update in full
  if (worker.scratch) {
    worker.scratch->w_full = true;
    worker.scratch->rows_valid = false;
  }
  if (!elastic) {
    worker.applied_lb = model.col_lower;
    worker.applied_ub = model.col_upper;
    worker.applied_cost = model.col_cost;
    worker.applied_rl = model.row_lower;
    worker.applied_ru = model.row_upper;
  }
  if (lp.loadModel(std::move(model)) == LpReturn::kError) {
    worker.lp.reset();
    return false;
  }
  worker.generation = lc.generation;
  return true;
}

HighsLambdaCleanup::Result HighsLambdaCleanup::run(
    const HighsMipSolverData& mipdata, const HighsDomain& localdom,
    const std::vector<double>& sol, HighsLambdaCleanupWorker& worker,
    std::vector<double>& cleaned_dual, std::vector<double>* cleaned_float) {
  worker.scratch->pv_filled = false;
  worker.scratch->cand_ok = false;
  worker.trace_last_call = -1;
  if (!built) return Result::kFallback;
  const double feastol = mipdata.feastol;
  const HighsInt numpairs = mipdata.numComplementarityPairs();
  const double t0 = mipdata.mipsolver.timer_.read();
  static const bool stats_on = std::getenv("HBS_LAMBDA_CLEANUP_STATS") != nullptr;

  // Pair values with the same local-domain clamp the branching loop uses, so
  // the weights describe what is still open in THIS node.
  std::vector<HighsMipSolverData::ComplementarityPairValue>& pv =
      worker.scratch->pv;
  HighsInt num_violated = 0;
  if (!lambdaCleanupPvIncr())
    pv.assign(numpairs, HighsMipSolverData::ComplementarityPairValue());
  if (lambdaCleanupPvIncr()) {
    pairValuesIncremental(mipdata, *this, localdom, sol, feastol,
                          *worker.scratch);
    num_violated = (HighsInt)worker.scratch->num_viol;
    worker.scratch->cand_ok = true;
  } else {
    for (HighsInt i = 0; i < numpairs; ++i) {
      pv[i] = mipdata.complementarityPairValue(i, sol, &localdom);
      if (pv[i].valid && pv[i].violation > feastol) ++num_violated;
    }
    worker.scratch->w_full = true;
  }
  worker.scratch->pv_filled = true;
  worker.scratch->pv_sol = &sol;
  if (num_violated == 0) return Result::kFallback;

  // Backoff (see HighsLambdaCleanupWorker::futile_streak): the skip comes
  // after the pair pass, which keeps the pair values and the incremental
  // mirrors current for the branching loop and the next call.  The state
  // belongs to the LP structure of one generation, so a restart clears it.
  if (worker.backoff_generation != generation) {
    worker.backoff_generation = generation;
    worker.futile_streak = 0;
    worker.skip_left = 0;
  }
  if (worker.skip_left > 0) {
    --worker.skip_left;
    ++backoff_skips_;
    return Result::kFallback;
  }
  if (stats_on) pass_time_ += mipdata.mipsolver.timer_.read() - t0;

  ++calls_;
  pairs_violated_ += num_violated;

  // `worker.elastic` in the test because an elastic LP is a different program
  // (extra columns, exact row bounds); run() must never inherit one.
  // Every solve below is bounded by the remaining wall time
  // (cleanupRequest).  The 10000-iteration limit is the LP's configured one.
  if (!worker.lp || worker.generation != generation || worker.elastic) {
    if (!buildWorkerLp(*this, mipdata, worker, /*elastic=*/false, 10000)) {
      ++fallbacks_;
      ++fallback_error_;
      time_ += mipdata.mipsolver.timer_.read() - t0;
      return Result::kFallback;
    }
  }
  LpSolverInterface& lp = *worker.lp;
  const HighsInt n = (HighsInt)float_cols.size();
  HighsLambdaCleanupWorker::Scratch& sc = *worker.scratch;
  // HBS_LAMBDA_CLEANUP_TRACE (HighsLambdaCleanupTrace.h): this call's
  // record, written once by the guard at every return.
  lambda_cleanup_trace::Call trace;
  if (lambda_cleanup_trace::enabled() && worker.trace_id >= 0)
    trace.begin(worker, lp, pv, numpairs, pair_dual_col, feastol);
  worker.trace_depth = -1;
  auto traceEdits = [&](const char* tag, bool two) { trace.edits(tag, sc.idx, sc.v1, sc.v2, two); };
  // Send only the entries that changed since the last call, through the
  // interface's set-form edits (every backend).
  const bool profile = stats_on;
  if (profile) ++sparse_calls_;
  // Every solve is the backend's full solve with its final status checks
  // (Highs::run() on the HiGHS backend); only the edits before it differ.
  auto solve = [&](LpStart start, LpSolveResult& out,
                   char kind) -> LpReturn {
    const double start_time = profile ? mipdata.mipsolver.timer_.read() : 0.0;
    if (profile) ++solve_calls_;
    const auto wall0 = std::chrono::steady_clock::now();
    LpSolveRequest request = cleanupRequest(mipdata, worker, start);
    // run() reads statuses, objectives and column values only.
    request.hints |= kLpHintBilevelCleanup | kLpHintNoQualityMeasures;
    const LpReturn status = lp.solve(request, out);
    if (profile) solve_time_ += mipdata.mipsolver.timer_.read() - start_time;
    if (trace.on)
      trace.solve(kind, status, out,
                  (long long)std::chrono::duration_cast<std::chrono::nanoseconds>(
                      std::chrono::steady_clock::now() - wall0)
                      .count());
    return status;
  };
  const double t_update = profile ? mipdata.mipsolver.timer_.read() : 0.0;

  // Float column bounds = the node's local domain (branching fixings + FBBT
  // tightenings); anything else would score a different subproblem.
  // Track the LP-update statuses: a failed bounds/cost update leaves the LP
  // describing a DIFFERENT subproblem than the node, and the infeasible-
  // prune verdict below must never be derived from that.
  bool lp_desc_ok = true;
  {
    sc.idx.clear();
    sc.v1.clear();
    sc.v2.clear();
    // One pass: read the node's bound and compare it with the applied
    // one (the gather into scratch arrays was a second pass).
    const double* const dl = localdom.col_lower_.data();
    const double* const du = localdom.col_upper_.data();
    double* const al = worker.applied_lb.data();
    double* const au = worker.applied_ub.data();
    const HighsInt* const fc = float_cols.data();
    auto boundCol = [&](HighsInt c) {
      const double l = dl[fc[c]], u = du[fc[c]];
      if (sameCleanupValue(l, al[c]) & sameCleanupValue(u, au[c])) return;
      sc.idx.push_back((LpIndex)c);
      sc.v1.push_back(l);
      sc.v2.push_back(u);
      al[c] = l;
      au[c] = u;
    };
    // Runs of cleanup columns over consecutive model columns,
    // compared two at a time (bitwise equal and not NaN, the scalar
    // test); a pair with any difference goes through boundCol in
    // ascending order, so the edit list is the scalar loop's.
    if (sc.fc_runs_gen != generation) {
      sc.fc_runs_gen = generation;
      sc.fc_runs.clear();
      for (HighsInt c = 0; c < n; ++c) {
        if (c > 0 && fc[c] == fc[c - 1] + 1)
          ++sc.fc_runs.back().second;
        else
          sc.fc_runs.emplace_back(c, 1);
      }
    }
    for (const auto& run : sc.fc_runs) {
      HighsInt c = run.first;
      const HighsInt cend = c + run.second;
#if defined(__SSE2__)
      const double* const l0 = dl + fc[c];
      const double* const u0 = du + fc[c];
      for (HighsInt d = 0; c + 2 <= cend; c += 2, d += 2) {
        const __m128d l = _mm_loadu_pd(l0 + d), u = _mm_loadu_pd(u0 + d);
        const __m128i eq = _mm_and_si128(
            _mm_cmpeq_epi32(_mm_castpd_si128(l),
                            _mm_loadu_si128(reinterpret_cast<const __m128i*>(al + c))),
            _mm_cmpeq_epi32(_mm_castpd_si128(u),
                            _mm_loadu_si128(reinterpret_cast<const __m128i*>(au + c))));
        const __m128d ord = _mm_and_pd(_mm_cmpord_pd(l, l), _mm_cmpord_pd(u, u));
        if ((_mm_movemask_epi8(eq) == 0xFFFF) & (_mm_movemask_pd(ord) == 3))
          continue;
        boundCol(c);
        boundCol(c + 1);
      }
#endif
      for (; c < cend; ++c) boundCol(c);
    }
    if (profile) {
      bounds_changed_ += (int64_t)sc.idx.size();
      bounds_skipped_ += n - (int64_t)sc.idx.size();
    }
    traceEdits("b", true);
    if (!sc.idx.empty())
      lp_desc_ok &= lp.changeColBounds((LpIndex)sc.idx.size(), sc.idx.data(),
                                       sc.v1.data(), sc.v2.data()) !=
                    LpReturn::kError;
  }

  // Sparse objective swap: send the weights that changed since the last call.
  //
  // Uniform weights: 1.0 per violated-partner pair, not w_i = |partner
  // value| (the true complementarity gap).  Uniform gives up the exact-gap
  // reading, but an optimum of 0 still means every violated pair's dual can
  // be driven to zero -- the property the incumbent overlay and the
  // load-bearing test actually use, so the contract survives.
  // (why uniform measures better: docs/lambda_cleanup.md)
  {
    std::vector<double>& w = worker.scratch->w;
    // Pairs the node solution does NOT violate (raw dual <= feastol, so
    // not branching candidates) weigh HBS_LAMBDA_CLEANUP_NONCAND_W
    // (default 1.1; 1 = the old uniform objective): the min-gap face is
    // usually not a point, and with equal weights its residual gap could
    // sit on candidates or on satisfied pairs at no cost difference.  The
    // weight keeps the residual on candidates.  W > 1 is a trade: the
    // cleaned point may carry up to (W - 1) more total gap; at 1.1 that buys
    // air04 / air05 / ic97 and costs pg5 a ~1.1x gap on every seed (owner
    // decision 2026-11-10: 1.1 kept, pg5 the recorded cost;
    // docs/lambda_cleanup.md).
    static const double noncand_w = [] {
      const char* e = std::getenv("HBS_LAMBDA_CLEANUP_NONCAND_W");
      return e ? std::atof(e) : 1.1;
    }();
    // Incremental weight pass (bitwise): with the incremental pair values,
    // w and applied_cost hold the previous pass's weights, and only the
    // columns of pairs re-evaluated since then can change.  Each such column is re-summed over its own pairs in
    // ascending order -- the additions the full pass makes to it, in the
    // same order -- and the changed ones are sent in ascending column
    // order, as the full compare sends them.
    const bool w_inc = lambdaCleanupPvIncr() && !sc.w_full &&
                       w.size() == (size_t)n &&
                       worker.applied_cost.size() == (size_t)n;
    // Pair i's term of its dual column's weight; both passes add it, so
    // they stay bitwise equal.  Pairs with a ~zero partner get weight 0:
    // they are free to absorb dual mass, which is exactly what lets the gap
    // reach 0 when possible.  Added as +0.0 instead of skipped (branch-free):
    // w holds sums of positive terms from +0.0, never -0.0, so x + 0.0 == x
    // bitwise.
    auto weightTerm = [&](HighsInt i) {
      const double s = std::fabs(pv[i].primal);
      const double f = pv[i].violation > feastol ? 1.0 : noncand_w;
      return s <= feastol ? 0.0 : f;
    };
    if (w_inc) {
      if (sc.colpairs_gen != generation) {
        sc.colpairs_gen = generation;
        sc.colpairs_start.assign(n + 1, 0);
        for (HighsInt i = 0; i < numpairs; ++i)
          if (pair_dual_col[i] >= 0) ++sc.colpairs_start[pair_dual_col[i] + 1];
        for (HighsInt c = 0; c < n; ++c)
          sc.colpairs_start[c + 1] += sc.colpairs_start[c];
        sc.colpairs.assign(sc.colpairs_start[n], 0);
        std::vector<HighsInt> fill(sc.colpairs_start.begin(),
                                   sc.colpairs_start.end() - 1);
        for (HighsInt i = 0; i < numpairs; ++i)
          if (pair_dual_col[i] >= 0) sc.colpairs[fill[pair_dual_col[i]]++] = i;
        sc.wcol_mark.assign(n, 0);
      }
      sc.wcols.clear();
      for (HighsInt i : sc.wdirty_list) {
        sc.wdirty[i] = 0;
        const HighsInt c = pair_dual_col[i];
        if (c < 0 || sc.wcol_mark[c]) continue;
        sc.wcol_mark[c] = 1;
        sc.wcols.push_back(c);
      }
      sc.wdirty_list.clear();
      std::sort(sc.wcols.begin(), sc.wcols.end());
      for (HighsInt c : sc.wcols) {
        sc.wcol_mark[c] = 0;
        double sum = 0.0;
        const HighsInt k1 = sc.colpairs_start[c + 1];
        for (HighsInt k = sc.colpairs_start[c]; k < k1; ++k) {
          const HighsInt i = sc.colpairs[k];
          if (pv[i].valid) sum += weightTerm(i);
        }
        w[c] = sum;
      }
    } else {
      w.assign(n, 0.0);
      for (HighsInt i : sc.wdirty_list) sc.wdirty[i] = 0;
      sc.wdirty_list.clear();
      sc.w_full = false;
      double* const wd = w.data();
      for (HighsInt i = 0; i < numpairs; ++i) {
        if (!pv[i].valid || pair_dual_col[i] < 0) continue;
        wd[pair_dual_col[i]] += weightTerm(i);
      }
    }
    sc.idx.clear();
    sc.v1.clear();
    auto sendCost = [&](HighsInt c) {
      if (sameCleanupValue(w[c], worker.applied_cost[c])) return;
      sc.idx.push_back((LpIndex)c);
      sc.v1.push_back(w[c]);
      worker.applied_cost[c] = w[c];
    };
    if (w_inc) {
      for (HighsInt c : sc.wcols) sendCost(c);
    } else {
      for (HighsInt c = 0; c < n; ++c) sendCost(c);
    }
    if (profile) {
      costs_changed_ += (int64_t)sc.idx.size();
      costs_skipped_ += n - (int64_t)sc.idx.size();
    }
    traceEdits("o", false);
    if (trace.on) {
      int64_t weighted = 0;
      for (HighsInt c = 0; c < n; ++c) weighted += w[c] != 0.0;
      trace.node(worker.node_iters, weighted);
    }
    if (!sc.idx.empty())
      lp_desc_ok &= lp.changeColCosts((LpIndex)sc.idx.size(), sc.idx.data(),
                                      sc.v1.data()) != LpReturn::kError;
  }

  // Rows with fixed support get the node solution folded into the RHS; rows
  // that are row_pairs rows additionally read their bounds from the local
  // domain (row-active branching tightens row bounds node-locally).  The
  // folded RHS inherits the node solution's tolerance: sol satisfies these
  // rows only to the node LP's unscaled feasibility tolerance, so demanding
  // the cleanup LP's tighter default on the shifted (in particular equality)
  // rows manufactures infeasible-by-epsilon systems.  Relax shifted rows by
  // feastol -- the raw dual vertex also satisfies stationarity only to
  // tolerance, so a feastol-relaxed cleaned point is no worse a witness.
  // Row widening is feastol * row.widen (feastol in ORIGINAL units, see
  // Row::widen).  `full_widen` instead widens every row by feastol in
  // presolved units, as before issue #36, and also rewrites the constant
  // rows; `all_rows` rewrites the constant rows at their own widening (to
  // restore them after a full-widen solve).  Only the per-call update
  // (neither flag) uses the skip-unchanged path; the re-check
  // writes every row it touches and keeps the applied caches in step.
  // One row's per-call sides (bit for bit what every update path sends).
  auto rowSides = [&](size_t r, bool full_widen, double& rl, double& ru) {
    const Row& row = rows[r];
    double shift = 0.0;
    // Guarded for the same reason complementarityPairValue guards: the
    // codebase treats a short node solution as reachable, and this indexes
    // it by MODEL column.  Practically unreachable (the relaxation carries
    // numCol columns), but it is a read off the end if it ever is.
    for (const auto& e : row.fixed_entries)
      if (e.first >= 0 && e.first < (HighsInt)sol.size())
        shift += e.second * sol[e.first];
    const double tol = feastol * (full_widen ? 1.0 : row.widen);
    rl = row.is_row_pair ? localdom.row_lower_[row.model_row] : row.lower;
    ru = row.is_row_pair ? localdom.row_upper_[row.model_row] : row.upper;
    if (rl != -kHighsInf) rl -= shift + tol;
    if (ru != kHighsInf) ru -= shift - tol;
  };
  // Incremental sparse row update (bitwise): a mutable row's sides
  // depend only on the node-solution values of its fixed entries and, for
  // a row-pair row, its local row bounds.  With applied_rl / applied_ru
  // holding the last sparse update's sides (rows_valid), only the rows
  // with a bitwise changed input are recomputed and compared, in
  // ascending row order as the full loop sends them.  The column lists are
  // built once per structure generation.
  auto rowInputs = [&]() {
    if (sc.rows_gen == generation) return;
    sc.rows_gen = generation;
    sc.rows_valid = false;
    sc.mut_rows.clear();
    sc.mut_slot.assign(rows.size(), -1);
    std::vector<std::pair<HighsInt, HighsInt>> refs;  // (column, row)
    for (size_t r = 0; r < rows.size(); ++r) {
      const Row& row = rows[r];
      if (!row.is_row_pair && row.fixed_entries.empty()) continue;
      sc.mut_slot[r] = (HighsInt)sc.mut_rows.size();
      sc.mut_rows.push_back((HighsInt)r);
      for (const auto& e : row.fixed_entries)
        if (e.first >= 0) refs.emplace_back(e.first, (HighsInt)r);
    }
    std::sort(refs.begin(), refs.end());
    refs.erase(std::unique(refs.begin(), refs.end()), refs.end());
    sc.fix_cols.clear();
    sc.fix_start.assign(1, 0);
    sc.fix_rows.clear();
    for (size_t k = 0; k < refs.size(); ++k) {
      if (k == 0 || refs[k].first != refs[k - 1].first) {
        if (k > 0) sc.fix_start.push_back((HighsInt)sc.fix_rows.size());
        sc.fix_cols.push_back(refs[k].first);
      }
      sc.fix_rows.push_back(refs[k].second);
    }
    if (!refs.empty()) sc.fix_start.push_back((HighsInt)sc.fix_rows.size());
    sc.fix_val.assign(sc.fix_cols.size(), 0.0);
    sc.rp_lo.assign(sc.mut_rows.size(), 0.0);
    sc.rp_up.assign(sc.mut_rows.size(), 0.0);
    sc.row_mark.assign(rows.size(), 0);
    sc.row_dirty.clear();
  };
  // The inputs a mutable row's sides read: column values (absent past the
  // end of sol, as rowSides skips them) and a row pair's local bounds.
  auto fixValue = [&](HighsInt c) {
    return c < (HighsInt)sol.size() ? sol[c] : 0.0;
  };
  auto setRowBounds = [&](bool full_widen, bool all_rows) {
    const bool sparse = !full_widen && !all_rows;
    if (sparse) {
      sc.idx.clear();
      sc.v1.clear();
      sc.v2.clear();
    }
    bool desc_ok = true;
    int64_t mutable_rows = 0;
    auto sendSparse = [&](size_t r) {
      double rl, ru;
      rowSides(r, false, rl, ru);
      if (sameCleanupValue(rl, worker.applied_rl[r]) &
          sameCleanupValue(ru, worker.applied_ru[r]))
        return;
      sc.idx.push_back((LpIndex)r);
      sc.v1.push_back(rl);
      sc.v2.push_back(ru);
      worker.applied_rl[r] = rl;
      worker.applied_ru[r] = ru;
    };
    if (sparse) {
      rowInputs();
      mutable_rows = (int64_t)sc.mut_rows.size();
      if (sc.rows_valid) {
        sc.row_dirty.clear();
        auto markRow = [&](HighsInt r) {
          if (sc.row_mark[r]) return;
          sc.row_mark[r] = 1;
          sc.row_dirty.push_back(r);
        };
        for (size_t j = 0; j < sc.fix_cols.size(); ++j) {
          const double v = fixValue(sc.fix_cols[j]);
          if (sameBits(v, sc.fix_val[j])) continue;
          sc.fix_val[j] = v;
          for (HighsInt k = sc.fix_start[j]; k < sc.fix_start[j + 1]; ++k)
            markRow(sc.fix_rows[k]);
        }
        for (size_t t = 0; t < sc.mut_rows.size(); ++t) {
          const Row& row = rows[sc.mut_rows[t]];
          if (!row.is_row_pair) continue;
          const double lo = localdom.row_lower_[row.model_row];
          const double up = localdom.row_upper_[row.model_row];
          if (sameBits(lo, sc.rp_lo[t]) && sameBits(up, sc.rp_up[t])) continue;
          sc.rp_lo[t] = lo;
          sc.rp_up[t] = up;
          markRow(sc.mut_rows[t]);
        }
        std::sort(sc.row_dirty.begin(), sc.row_dirty.end());
        for (HighsInt r : sc.row_dirty) {
          sc.row_mark[r] = 0;
          sendSparse((size_t)r);
        }
      } else {
        for (HighsInt r : sc.mut_rows) sendSparse((size_t)r);
        for (size_t j = 0; j < sc.fix_cols.size(); ++j)
          sc.fix_val[j] = fixValue(sc.fix_cols[j]);
        for (size_t t = 0; t < sc.mut_rows.size(); ++t) {
          const Row& row = rows[sc.mut_rows[t]];
          if (!row.is_row_pair) continue;
          sc.rp_lo[t] = localdom.row_lower_[row.model_row];
          sc.rp_up[t] = localdom.row_upper_[row.model_row];
        }
        sc.rows_valid = true;
      }
    } else {
      // Full rewrites (full-widening re-check, restore):
      // the next sparse update starts over.
      sc.rows_valid = false;
      for (size_t r = 0; r < rows.size(); ++r) {
        const Row& row = rows[r];
        const bool constant_row = !row.is_row_pair && row.fixed_entries.empty();
        if (constant_row && !full_widen && !all_rows) continue;
        double rl, ru;
        rowSides(r, full_widen, rl, ru);
        const LpIndex ri = (LpIndex)r;
        desc_ok &= lp.changeRowBounds(1, &ri, &rl, &ru) != LpReturn::kError;
        worker.applied_rl[r] = rl;
        worker.applied_ru[r] = ru;
      }
    }
    if (sparse) {
      if (profile) {
        rows_changed_ += (int64_t)sc.idx.size();
        rows_skipped_ += mutable_rows - (int64_t)sc.idx.size();
      }
      traceEdits("r", true);
      if (!sc.idx.empty())
        desc_ok &= lp.changeRowBounds((LpIndex)sc.idx.size(), sc.idx.data(),
                                      sc.v1.data(), sc.v2.data()) !=
                   LpReturn::kError;
    }
    return desc_ok;
  };
  lp_desc_ok &= setRowBounds(false, false);
  if (profile) update_time_ += mipdata.mipsolver.timer_.read() - t_update;
  if (!lp_desc_ok) {
    // The LP no longer matches the node; rebuild next call and fall back.
    worker.generation = -1;
    ++fallbacks_;
    time_ += mipdata.mipsolver.timer_.read() - t0;
    return Result::kFallback;
  }

  // Warm start from the retained basis is automatic (persistent instance,
  // presolve off, only costs and bounds changed).
  LpSolveResult result;
  solve(LpStart::kWarm, result, 'w');
  lp_iters_ += lastRunIters(result);
  LpReturn run_status = LpReturn::kOk;
  if (!worker.clamp &&
      (result.status == LpStatus::kIterationLimit ||
       result.status == LpStatus::kTimeLimit)) {
    worker.futile_streak = std::min(worker.futile_streak + 1, 10);
    worker.skip_left = ((int64_t)1 << worker.futile_streak) - 1;
    ++fallbacks_;
    if (result.status == LpStatus::kTimeLimit)
      ++fallback_timelimit_;
    else
      ++fallback_iterlimit_;
    time_ += mipdata.mipsolver.timer_.read() - t0;
    return Result::kFallback;
  }
  if (result.status == LpStatus::kOptimal) worker.futile_streak = 0;
  if (result.status != LpStatus::kOptimal) {
    // The persistent warm basis degrades under the stream of exact ub=0
    // fixings (observed as kUnknown verdicts on a 106-column LP that is
    // plainly feasible).  These LPs are tiny; a cold re-solve costs
    // microseconds and converts nearly all of them.
    ++retries_cold_;
    run_status = solve(LpStart::kCold, result, 'c');
    lp_iters_ += lastRunIters(result);
  }
  // A failed solve must not feed the prune below: its status is not a
  // proof of anything.
  if (run_status == LpReturn::kError) {
    ++fallbacks_;
    ++fallback_error_;
    time_ += mipdata.mipsolver.timer_.read() - t0;
    return Result::kFallback;
  }
  const bool ok = result.status == LpStatus::kOptimal;
  // Status of the REAL system, before the mixed-row probe below can overwrite
  // it; the fallback counters classify against this.
  const LpStatus st_real = result.status;
  // The mixed-row probe below errored: this fallback is a failed solve, not
  // an infeasible system, and is counted as one.
  bool probe_errored = false;
  // A prune must not rest on the narrowed widening (issue #36): rows scaled
  // by presolve are widened by far less than feastol in presolved units, so
  // an LP that is infeasible only for lack of that slack proves nothing the
  // pre-#36 system would not have refuted.  Before declaring a prune,
  // re-solve with every row widened by feastol as before, and prune only if
  // that is infeasible too.  The constant rows are restored afterwards.
  auto infeasibleAtFullWidening = [&]() {
    if (!has_narrowed_rows) return true;
    ++prune_rechecks_;
    if (!setRowBounds(true, true)) {
      // Rows partly rewritten: no confirmation, and the LP no longer
      // matches the node -- rebuild on the next call.
      worker.generation = -1;
      return false;
    }
    LpSolveResult recheck;
    // trace kind 'f': the full-widening re-check (not modelled by
    // pin-cleanup-replay, whose rows carry the per-call widening only)
    const LpReturn st = solve(LpStart::kCold, recheck, 'f');
    lp_iters_ += lastRunIters(recheck);
    const bool infeasible =
        st != LpReturn::kError && recheck.status == LpStatus::kInfeasible;
    if (!setRowBounds(false, true)) worker.generation = -1;
    return infeasible;
  };
  if (!ok) {
    // A proven-infeasible COLD solve of the self-contained system is a
    // subtree prune: stationarity has no primal columns, so "no dual point
    // within the local domain satisfies it (even feastol-relaxed)" holds for
    // every (x, y) the subtree could ever visit.  The typical source is
    // cutoff-conditional dual-bound tightening (redcost/propagation) applied
    // after the node LP solved -- the node LP never saw these bounds, FBBT
    // cannot refute the row system, and only this LP notices.  kUnknown or
    // an iteration-limit out prove nothing and fall back to raw values.
    if (rows_self_contained && st_real == LpStatus::kInfeasible &&
        infeasibleAtFullWidening()) {
      trace.result = 2;
      ++infeas_prunes_;
      time_ += mipdata.mipsolver.timer_.read() - t0;
      return Result::kInfeasiblePrune;
    }
    if (!rows_self_contained && st_real == LpStatus::kInfeasible) {
      // Mixed rows (e.g. the now-default -R lin_sd row) carry node-valued
      // fixed entries, so infeasibility of the FULL system proves nothing
      // about the subtree.  But the pure-dual row subset alone still does:
      // dropping rows only weakens the system, so if the subsystem without
      // the mixed rows is infeasible under the local bounds, so is every
      // completion at every (x, y) of the subtree.  Probe it by freeing the
      // mixed rows and re-solving cold; the freed bounds are rewritten by
      // the per-call update on the next call, so nothing needs restoring.
      bool has_pure_dual_row = false;
      bool probe_desc_ok = true;
      const double t_probe_update =
          profile ? mipdata.mipsolver.timer_.read() : 0.0;
      for (size_t r = 0; r < rows.size(); ++r) {
        const Row& row = rows[r];
        if (row.is_row_pair || !row.fixed_entries.empty()) {
          const LpIndex ri = (LpIndex)r;
          const double free_lo = -kLpInf, free_up = kLpInf;
          probe_desc_ok &= lp.changeRowBounds(1, &ri, &free_lo, &free_up) !=
                           LpReturn::kError;
          // Force the next sparse call to restore every row freed here.
          worker.applied_rl[r] = -kLpInf;
          worker.applied_ru[r] = kLpInf;
          sc.rows_valid = false;
        } else {
          has_pure_dual_row = true;
        }
      }
      if (profile)
        update_time_ += mipdata.mipsolver.timer_.read() - t_probe_update;
      if (!probe_desc_ok) {
        worker.generation = -1;
        probe_errored = true;
      } else if (has_pure_dual_row) {
        if (trace.on) trace.probeFreed();
        const LpReturn probe_status = solve(LpStart::kCold, result, 'p');
        probe_errored = probe_status == LpReturn::kError;
        lp_iters_ += lastRunIters(result);
        if (probe_status != LpReturn::kError &&
            result.status == LpStatus::kInfeasible) {
          // Re-check the pure-dual subsystem at the full widening: free the
          // mixed rows again after setRowBounds rewrites them.
          bool recheck_infeasible = true;
          if (has_narrowed_rows) {
            ++prune_rechecks_;
            bool desc_ok = setRowBounds(true, true);
            for (size_t r = 0; r < rows.size(); ++r)
              if (rows[r].is_row_pair || !rows[r].fixed_entries.empty()) {
                const LpIndex ri = (LpIndex)r;
                const double free_lo = -kLpInf, free_up = kLpInf;
                desc_ok &= lp.changeRowBounds(1, &ri, &free_lo, &free_up) !=
                           LpReturn::kError;
                worker.applied_rl[r] = -kLpInf;
                worker.applied_ru[r] = kLpInf;
                sc.rows_valid = false;
              }
            recheck_infeasible = false;
            if (desc_ok) {
              LpSolveResult recheck;
              const LpReturn st = solve(LpStart::kCold, recheck, 'f');
              lp_iters_ += lastRunIters(recheck);
              recheck_infeasible = st != LpReturn::kError &&
                                   recheck.status == LpStatus::kInfeasible;
            }
            if (!desc_ok || !setRowBounds(false, true)) worker.generation = -1;
          }
          if (!recheck_infeasible) {
            ++fallbacks_;
            ++fallback_infeasible_;
            time_ += mipdata.mipsolver.timer_.read() - t0;
            return Result::kFallback;
          }
          trace.result = 2;
          ++infeas_prunes_;
          time_ += mipdata.mipsolver.timer_.read() - t0;
          return Result::kInfeasiblePrune;
        }
      }
    }
    ++fallbacks_;
    // Classify against the status of the REAL solve, captured before the
    // mixed-row probe above ran: `result` here would be the PROBE's status,
    // which misattributes exactly the cases these counters exist to explain.
    if (probe_errored)
      ++fallback_error_;
    else if (st_real == LpStatus::kInfeasible)
      ++fallback_infeasible_;
    else if (st_real == LpStatus::kIterationLimit)
      ++fallback_iterlimit_;
    else if (st_real == LpStatus::kTimeLimit)
      ++fallback_timelimit_;
    time_ += mipdata.mipsolver.timer_.read() - t0;
    return Result::kFallback;
  }

  const double t_extract = stats_on ? mipdata.mipsolver.timer_.read() : 0.0;
  // The column values are read in place (no copy unless asked for),
  // the pair records only for pairs without a dual column, and the
  // violated flags from the incremental pass when it ran.
  const std::vector<double>& cf = lp.colValues();
  if (cleaned_float) *cleaned_float = cf;
  trace.result = 1;
  trace.cleaned = &cf;
  cleaned_dual.resize(numpairs);
  {
    const HighsInt* const pdc = pair_dual_col.data();
    const double* const cfv = cf.data();
    double* const cd = cleaned_dual.data();
    for (HighsInt i = 0; i < numpairs; ++i) {
      if (pdc[i] >= 0)
        cd[i] = cfv[pdc[i]];
      else
        cd[i] = pv[i].dual;
    }
    int64_t zeroed = 0;
    if (lambdaCleanupPvIncr() && sc.viol.size() == (size_t)numpairs) {
      const uint8_t* const vf = sc.viol.data();
      for (HighsInt i = 0; i < numpairs; ++i)
        zeroed += vf[i] & (std::fabs(cd[i]) <= feastol);
    } else {
      for (HighsInt i = 0; i < numpairs; ++i)
        zeroed += pv[i].valid && pv[i].violation > feastol &&
                  std::fabs(cd[i]) <= feastol;
    }
    pairs_zeroed_ += zeroed;
  }
  {
    const double t_end = mipdata.mipsolver.timer_.read();
    if (stats_on) extract_time_ += t_end - t_extract;
    time_ += t_end - t0;
  }
  return Result::kCleaned;
}

const std::vector<double>* HighsLambdaCleanup::cleanedFloat(
    const HighsLambdaCleanupWorker& worker) {
  return worker.lp ? &worker.lp->colValues() : nullptr;
}

bool HighsLambdaCleanup::repairAtFixedPrimal(
    const HighsMipSolverData& mipdata, const std::vector<double>& sol,
    HighsLambdaCleanupWorker& worker, std::vector<double>& repaired,
    double& residual) {
  residual = kHighsInf;
  last_repair_verdict = RepairVerdict::kNotAttempted;
  if (!built) return false;
  // ONE tolerance, read from the gate that will judge the repaired candidate
  // (HighsMipSolver::solutionFeasible).  mipdata.feastol is assigned from the
  // same option and never re-scaled, so the two agree today; the assert keeps
  // that an invariant rather than a coincidence, because BOTH uses below
  // depend on it:
  //   * the complementarity fixings: pinning the dual to 0 whenever
  //     |primal| > certtol is what makes min(|primal|, |dual|) = 0 under the
  //     gate's own measure, and leaving it free when |primal| <= certtol
  //     passes that measure whatever the dual is.  Read against a LOOSER
  //     tolerance than the gate's, a pair could be left free while the gate
  //     still calls its primal side slack.  (The original-space gate judges
  //     the primal side in the bound-test form, complPairViolation, which
  //     accepts at least what |primal| <= certtol accepts, so pinning by the
  //     residual form here is at worst stricter -- never looser.);
  //   * the residual acceptance test, which is the same absolute row
  //     infeasibility the gate computes.
  // Nothing here may be loosened to make a candidate pass.
  const double certtol =
      mipdata.mipsolver.options_mip_->mip_feasibility_tolerance;
  assert(certtol == mipdata.feastol);
  const HighsInt numpairs = mipdata.numComplementarityPairs();
  const double t0 = mipdata.mipsolver.timer_.read();

  const HighsInt n = (HighsInt)float_cols.size();
  if (n == 0) return false;
  // An LP built by run() is a different program (feastol-widened rows, no
  // slack columns), so it is rebuilt rather than reused.  In practice this
  // worker is only ever used from here, so the rebuild fires once.
  // run()'s 10000-iteration cap is sized for per-NODE cleanup where the LP
  // is WARM-STARTED and only costs and bounds move between calls.  This
  // caller's FIRST solve is COLD, on an LP whose float set is seeded from
  // every complementarity pair -- ~90k columns on the larger KKT models, plus
  // the elastic slacks -- where 10000 iterations returns kUnknown ("no
  // verdict") instead of a verdict we can act on.  That is what made the
  // repair unavailable on sing44_0_100 (89373 pairs) while succeeding on
  // atlanta-ip_0_100 (60439).  Scale the cap with the LP, floored at the
  // original value.  HBS_USERSOL_REPAIR_ITERS overrides; 0 = unlimited.
  // n is fixed per structure generation, so the cap is set when the LP is
  // built for it.
  //
  // The attempt is counted before the build, so a build failure (counted in
  // repair_lp_failed_) never shows more failures than attempts.
  ++repair_attempts_;
  if (!worker.lp || worker.generation != generation || !worker.elastic) {
    static const HighsInt cap_env = [] {
      const char* e = std::getenv("HBS_USERSOL_REPAIR_ITERS");
      return e ? (HighsInt)std::atoi(e) : (HighsInt)-1;
    }();
    HighsInt cap = cap_env;
    if (cap < 0) cap = std::max((HighsInt)10000, (HighsInt)(20 * n));
    if (!buildWorkerLp(*this, mipdata, worker, /*elastic=*/true,
                       cap == 0 ? kLpCountInf : LpCount(cap))) {
      ++repair_lp_failed_;
      repair_time_ += mipdata.mipsolver.timer_.read() - t0;
      return false;
    }
  }
  LpSolverInterface& lp = *worker.lp;
  // Same wall-time bound as run() (cleanupRequest): this caller's cold
  // solves can be very large (float set seeded from every pair), so an
  // uncapped or high iteration cap must not let one solve run past -t.  A
  // time-limited LP returns non-optimal, which the status handling below
  // maps to kNoVerdict (never a prune/repair).

  // Float bounds come from the MODEL, which already carries every dual-side
  // presolve pin (a pinned column arrives as [0, 0]).  Deliberately NOT from
  // a HighsDomain: worker domains carry node-local and cutoff-conditional
  // redcost tightenings, and certifying a candidate against those could
  // exclude a valid optimum.
  const HighsLp& full = *mipdata.mipsolver.model_;
  std::vector<double>& lb = worker.scratch->lb;
  std::vector<double>& ub = worker.scratch->ub;
  lb.resize(n);
  ub.resize(n);
  for (HighsInt c = 0; c < n; ++c) {
    lb[c] = full.col_lower_[float_cols[c]];
    ub[c] = full.col_upper_[float_cols[c]];
  }

  // Complementarity, with (x, y) fixed, is no longer a disjunction: a pair
  // whose PRIMAL side is slack at `sol` forces its dual to zero; a tight one
  // leaves the dual free.  Both are bound fixings, which is exactly what
  // turns the dual-completion problem into an LP.  The test is |primal| >
  // certtol -- the gate's own tolerance, see the contract above.  Pairs whose
  // dual did not make the float set keep the candidate's own value and are
  // re-certified downstream.
  for (HighsInt i = 0; i < numpairs; ++i) {
    const HighsMipSolverData::ComplementarityPairValue pv =
        mipdata.complementarityPairValue(i, sol, nullptr);
    if (!pv.valid || pv.dual_col < 0 ||
        pv.dual_col >= (HighsInt)cleanup_col_of.size())
      continue;
    const HighsInt c = cleanup_col_of[pv.dual_col];
    if (c < 0) continue;
    if (std::fabs(pv.primal) > certtol) {
      // Pin to the value CLOSEST TO ZERO the model allows, not to a literal
      // zero.  Duals normally arrive with lower bound 0 and the two coincide,
      // but the closure can admit a dual column whose model bounds exclude 0
      // (see the pair_dual_col comment in build()), and overwriting the bound
      // there would hand back a point violating a bound the gate checks --
      // while intersecting would leave lower > upper, which is not a bound
      // change any LP will accept.  The clamped pin minimises |dual| and so
      // minimises min(|primal|, |dual|), the gate's own complementarity
      // measure; if even that minimum is too big, the gate rejects, which is
      // the correct outcome and not this function's call to make.
      const double pin = std::max(lb[c], std::min(0.0, ub[c]));
      lb[c] = pin;
      ub[c] = pin;
    }
  }
  bool ok_desc =
      lp.changeColBoundsRange(0, n - 1, lb.data(), ub.data()) !=
      LpReturn::kError;

  // The objective is the elastic columns' unit costs, installed at build time
  // and never changed (run() edits costs only on its own non-elastic LP).

  // Fold the FIXED primal entries at this candidate into the row bounds --
  // the step that makes this "the KKT system at this (x, y)".  No feastol
  // widening, unlike run(): the whole point is to MEASURE the miss (through
  // the elastic columns) rather than to be handed feastol of it and hand that
  // straight on to the gate.  Row-pair rows take their bounds from the model,
  // not a node-local tightening: we are certifying against the model.
  for (size_t r = 0; r < rows.size(); ++r) {
    const Row& row = rows[r];
    if (!row.is_row_pair && row.fixed_entries.empty()) continue;
    double shift = 0.0;
    for (const auto& e : row.fixed_entries)
      if (e.first >= 0 && e.first < (HighsInt)sol.size())
        shift += e.second * sol[e.first];
    double rl = row.lower;
    double ru = row.upper;
    if (rl != -kHighsInf) rl -= shift;
    if (ru != kHighsInf) ru -= shift;
    const LpIndex ri = (LpIndex)r;
    ok_desc &= lp.changeRowBounds(1, &ri, &rl, &ru) != LpReturn::kError;
  }
  if (!ok_desc) {
    worker.generation = -1;  // LP no longer describes the system; rebuild
    last_repair_verdict = RepairVerdict::kNotAttempted;
    ++repair_lp_failed_;
    repair_time_ += mipdata.mipsolver.timer_.read() - t0;
    return false;
  }

  LpSolveResult result;
  lp.solve(cleanupRequest(mipdata, worker, LpStart::kWarm), result);
  repair_lp_iters_ += lastRunIters(result);
  if (result.status != LpStatus::kOptimal) {
    // Same warm-basis degradation run() documents under streams of exact
    // ub=0 fixings; these LPs are tiny, so a cold re-solve is cheap.
    ++repair_retries_cold_;
    if (lp.solve(cleanupRequest(mipdata, worker, LpStart::kCold), result) ==
        LpReturn::kError) {
      last_repair_verdict = RepairVerdict::kNoVerdict;
      ++repair_lp_failed_;
      repair_time_ += mipdata.mipsolver.timer_.read() - t0;
      return false;
    }
    repair_lp_iters_ += lastRunIters(result);
  }
  if (result.status != LpStatus::kOptimal) {
    // With the elastic columns the row system alone can no longer be
    // infeasible, so this is an LP failure (iteration limit, kUnknown), not
    // a verdict about the candidate.  Infeasible is still reachable through
    // the COLUMN bounds -- a pair whose dual must be 0 for complementarity
    // and nonzero to respect its model bound -- and that IS information: this
    // (x, y) admits no KKT completion -- reported as such through
    // last_repair_verdict, so the discard message does not call a proof about
    // the point an LP failure or vice versa.  Neither is a subtree prune,
    // because the rows carry this candidate's fixed primal entries (the same
    // reason run() refuses to prune on mixed rows).
    last_repair_verdict = result.status == LpStatus::kInfeasible
                              ? RepairVerdict::kNoCompletion
                              : RepairVerdict::kNoVerdict;
    ++repair_lp_failed_;
    repair_time_ += mipdata.mipsolver.timer_.read() - t0;
    return false;
  }

  const std::vector<double>& v = lp.colValues();
  if ((LpIndex)v.size() < lp.numCols()) {
    last_repair_verdict = RepairVerdict::kNoVerdict;
    ++repair_lp_failed_;
    repair_time_ += mipdata.mipsolver.timer_.read() - t0;
    return false;
  }

  // The residual reported is the LARGEST single-row violation, because that
  // is what the gate tests (max row infeasibility <= certtol); the LP
  // minimises their SUM, which bounds the max and is an LP rather than the
  // min-max program.  A sum optimum of 0 gives max 0, so an exactly
  // completable candidate is still recognised as exact.
  double max_viol = 0.0;
  for (size_t r = 0; r < rows.size(); ++r) {
    if (worker.elastic_lo[r] >= 0)
      max_viol = std::max(max_viol, v[worker.elastic_lo[r]]);
    if (worker.elastic_hi[r] >= 0)
      max_viol = std::max(max_viol, v[worker.elastic_hi[r]]);
  }
  residual = max_viol;
  repair_max_residual_ = std::max(repair_max_residual_, max_viol);
  if (max_viol > certtol) {
    // A dual completion exists only with more slack than the gate allows.
    // Leave `repaired` untouched so the caller reports the candidate's own
    // violations, and let it be discarded -- that is the gate doing its job,
    // not a case to widen the tolerance for.
    last_repair_verdict = RepairVerdict::kOverTolerance;
    ++repair_over_tol_;
    repair_time_ += mipdata.mipsolver.timer_.read() - t0;
    return false;
  }

  last_repair_verdict = RepairVerdict::kWithinTolerance;
  ++repair_within_tol_;
  for (HighsInt c = 0; c < n; ++c) {
    const HighsInt col = float_cols[c];
    if (col < 0 || col >= (HighsInt)repaired.size()) continue;
    repaired[col] = v[c];
  }
  repair_time_ += mipdata.mipsolver.timer_.read() - t0;
  return true;
}
