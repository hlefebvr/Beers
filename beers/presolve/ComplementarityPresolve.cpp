/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HPresolve written for Beers: the complementarity presolve
// (bound tightening with the scratch FBBT certificates, the free-dual and
// member bound passes, the infeasibility prescan, redundancy release,
// resolved-pair release and drop, complementarity probing), the capacity
// guards, the column pair index, the deferred equation reinserts, the loop
// time limit, and the strong-duality template veto on merges; with the
// counters and diagnostics only they use.  The forked
// beers/forked/presolve/HPresolve.cpp keeps the upstream members.
#include "presolve/HPresolve.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <unordered_map>
#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "Highs.h"
#include "beers/util/env_flag.hpp"
#include "beers/mip/SdRootAggregate.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsObjectiveFunction.h"
#include "mip/MipTimer.h"
#include "presolve/HighsPostsolveStack.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"
#include "beers/presolve/PresolveTiming.h"

using namespace beers::mip;

// The forked HPresolve.cpp's return-on-failure wrapper of a presolve call.
#define HPRESOLVE_CHECKED_CALL(presolveCall)                           \
  do {                                                                 \
    HPresolve::Result __result = presolveCall;                         \
    if (__result != presolve::HPresolve::Result::kOk) return __result; \
  } while (0)

// Cumulative wall time spent in complementarityBoundTighten across a presolve
// run (the "complementarity presolve" work, interleaved with the generic
// rounds). Global scope (like the other cross-TU profiling globals) so the MIP
// driver can read + reset it to report the presolve timing split.  One per
// thread, like complTiming below: presolves on other threads (PADM lanes,
// sub-MIPs) must not add to the MIP driver's measurement or race with it.
thread_local double hpresolve_compl_time_global = 0.0;

namespace presolve {

// Read once at load time, never written after: safe to read from any thread,
// and the hot paths (findNonzero, link/unlink) test it without touching the
// thread-local counters below.
const bool complTimingEnabled = std::getenv("BEERS_PRESOLVE_TIMING") != nullptr;

// One set of counters per thread: presolve runs concurrently on several
// threads (the PADM lanes' LP solves, sub-MIPs of the parallel tree), and a
// shared set was a data race.  Every reader -- the BEERS_PRESOLVE_TIMING
// report and complScratchFbbtCounts / complFreeDualCounts for the MIP log --
// reads the counters of the presolve that ran on its own thread.
thread_local ComplPresolveTiming complTiming;

namespace {
// Certificate strength of complementarityBoundTighten (component C2 of the
// lower-level presolve spec, beers/docs/ll_presolve_spec.md): number
// of scratch interval-tightening (FBBT) rounds run over local copies of the
// hard bounds before the pair rules of each tighten call.  0 restores the
// pre-C2 one-level residual certificates exactly (and skips the scratch pass
// entirely).  Read-once env override.
HighsInt complFbbtRounds() {
  static HighsInt v = [] {
    return (HighsInt)beers::util::beers_env_integer(
        "BEERS_COMPL_FBBT_ROUNDS", 2);
  }();
  return v;
}

// Work budget for the scratch FBBT pass, in matrix-nonzero visits per
// tighten call (the pass costs ~(2K+1)*nnz visits: K activity passes,
// K tighten passes, one final activity pass).  Above the budget the pass is
// skipped and the pair rules fall back to the one-level certificates, so
// huge models never pay for it.
constexpr double kComplFbbtBudget = 1e8;

// Commit hygiene for the finite dual upper bounds the scratch pass hands
// over as HARD bounds (complFreeDualUbPass, complementarityBoundTighten): a
// cap above which a "finite" bound is numerical noise rather than
// information.  The bound is committed as computed, with no outward margin,
// like the implied bounds of presolve and domain propagation.  An interval
// bound carries only the rounding error of its row sums, of order 1e-16
// times the magnitude of the terms (over the curated benchmark set at most
// 2e-13 absolute), far inside the feasibility tolerance.  A margined bound
// is not a value for the multiplier: a reduction that later
// fixes the dual at it, or derives another bound from it, leaves the
// strong-duality block a folded multiplier that misses the exact one by the
// margin, and rows of margin-sized coefficients (ll_presolve_spec.md, C3).
constexpr double kComplMemberUbCap = 1e14;
// A commit that improves the hard bound by less than this (relative) is
// still made, but does not count as progress: fastPresolveLoop must not be
// re-entered for floating-point dust.
constexpr double kComplMemberUbProgressTol = 1e-6;

// Per-fixing evidence log (stderr, original model indices via the postsolve
// stack) for the complementarity tighten rules; acceptance tooling for the
// scratch-FBBT certificates.
bool complFbbtLog() {
  static bool v = std::getenv("BEERS_COMPL_FBBT_LOG") != nullptr;
  return v;
}
}  // namespace

void complScratchFbbtCounts(int64_t& calls, int64_t& budget_skips,
                            int64_t& dried_skips, int64_t& member_ub_commits,
                            int64_t& member_ub_suppressed) {
  calls = complTiming.tightenCalls;
  budget_skips = complTiming.fbbtSkipped;
  dried_skips = complTiming.fbbtDriedSkips;
  member_ub_commits = complTiming.memberUbCommits;
  member_ub_suppressed = complTiming.memberUbSuppressed;
}

void complFreeDualCounts(int64_t& ub_commits, int64_t& budget_skips,
                         double& secs) {
  ub_commits = complTiming.freeDualUbCommits;
  budget_skips = complTiming.freeDualBudgetSkips;
  secs = complTiming.freeDualPassT;
}

// "Bound redundant" for DUAL consumers.  isLowerImplied/isUpperImplied answer
// a primal question ("is the column bound implied by the rows?"), but
// modifyImpliedRowDualBound turns the answer into a statement about the SIGN
// OF A ROW DUAL by LP complementary slackness -- a dual reduction, unsound
// while complementarity is enforced by branching rather than by the LP (see
// hasComplementarity()).  A complementarity MEMBER must therefore never be
// reported redundant on the strength of a recorded implied bound; only a
// genuinely infinite hard bound counts.
//
// KEEP THIS GUARD EXPLICIT even though it is currently equivalent to the
// plain predicates (changeImplColLower/Upper refuse to record for members):
// the exclusion is the soundness statement; the recording block is merely
// why it costs nothing today.
// (rationale + measurements: docs/internal/misc.md)
bool HPresolve::isLowerImpliedForDual(HighsInt col) const {
  if (hasComplementarity() && isComplMember(col))
    return model->col_lower_[col] == -kHighsInf;
  return isLowerImplied(col);
}

bool HPresolve::isUpperImpliedForDual(HighsInt col) const {
  if (hasComplementarity() && isComplMember(col))
    return model->col_upper_[col] == kHighsInf;
  return isUpperImplied(col);
}

bool HPresolve::capacityGuard() const {
  return mipsolver != nullptr && !mipsolver->submip &&
         mipsolver->orig_model_ != nullptr &&
         !mipsolver->orig_model_->bilevel_.sd_capbound.links.empty();
}

bool HPresolve::capacityGuardKeepsCol(
    const HighsPostsolveStack& postsolve_stack, HighsInt col) const {
  if (!capacityGuard()) return false;
  const HighsInt orig = postsolve_stack.getOrigColIndex(col);
  const HighsInt firstDual =
      mipsolver->orig_model_->bilevel_.sd_capbound.orig_first_dual_col;
  // Only an untransformed PRIMAL column (leader or follower primal) may be
  // fixed by an objective argument: fixing it restricts primal columns only
  // (docs/sd_capacity_bound.md, class (P)).  A dual-block column (which
  // includes every link's h and u), a transformed column (shifted, scaled
  // or a merge of parallel columns, possibly of both blocks) and any column
  // when the block boundary is unknown are kept.
  return firstDual < 0 || orig < 0 || orig >= firstDual ||
         postsolve_stack.origColTransformed(orig);
}

void HPresolve::resetRowDualImpliedBoundsDerivedFromRowCols(HighsInt row) {
  // a row that gains a finite side loosens its dual bound from zero to
  // infinity; implied row dual bounds derived from the dual constraints of
  // the row's columns used the old dual bound and are reset
  for (const HighsSliceNonzero& nz : getRowVector(row))
    resetRowDualImpliedBoundsDerivedFromCol(nz.index());
}

void HPresolve::flushEquationReinserts() {
  if (pendingEqReinsert.empty()) return;
  for (HighsInt row : pendingEqReinsert) {
    if (row < 0 || row >= (HighsInt)eqReinsertPending.size()) continue;
    eqReinsertPending[row] = 0;
    // Replay the queued key, NOT the current rowsize, and do not re-test
    // isEquation/rowDeleted: those are properties of flush time, whereas the
    // eager path decided at re-key time.  A row deleted since it was queued
    // was erased from the set by markRowDeleted, which also reset its
    // iterator to end(), so the first test covers deletion; a row re-keyed
    // back to its stored size is caught by the second.  Both are no-ops here
    // exactly as they would be for the eager version.
    if (eqiters[row] == equations.end()) continue;
    if (eqiters[row]->first == pendingEqKey[row]) continue;
    if (complTimingEnabled) ++complTiming.nReinsertEqDone;
    equations.erase(eqiters[row]);
    eqiters[row] = equations.emplace(pendingEqKey[row], row).first;
  }
  pendingEqReinsert.clear();
}

void HPresolve::buildColPairIndex() {
  // Counting sort of the pair positions by member column: each list is
  // walked in order, so every column's positions come out ascending.  A pair
  // whose two members are the same column is listed once.
  const HighsInt numCol = model->num_col_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& rowPairs = model->bilevel_.row_pairs;
  auto inRange = [&](HighsInt c) { return c >= 0 && c < numCol; };
  colPairStart.assign(numCol + 1, 0);
  for (const auto& pr : pairs) {
    if (inRange(pr.first)) ++colPairStart[pr.first + 1];
    if (pr.second != pr.first && inRange(pr.second))
      ++colPairStart[pr.second + 1];
  }
  for (HighsInt c = 0; c < numCol; ++c) colPairStart[c + 1] += colPairStart[c];
  colPairIndex.resize(colPairStart[numCol]);
  std::vector<HighsInt> next(colPairStart.begin(), colPairStart.end() - 1);
  for (HighsInt k = 0; k < (HighsInt)pairs.size(); ++k) {
    const auto& pr = pairs[k];
    if (inRange(pr.first)) colPairIndex[next[pr.first]++] = k;
    if (pr.second != pr.first && inRange(pr.second))
      colPairIndex[next[pr.second]++] = k;
  }
  colRowPairCount.assign(numCol, 0);
  for (const auto& pr : rowPairs)
    if (inRange(pr.second)) ++colRowPairCount[pr.second];
  colPairIndexValid = true;
}

// The dualFixing exemption under complementarity (see there): a column that
// is no pair member and appears in no pair row.
bool HPresolve::complDualFixExempt(HighsInt col) const {
  if (!options->bilevel_presolve_compl_dual_fixing || isComplMember(col))
    return false;
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos])
    if (isComplRow(Arow[pos])) return false;
  return true;
}

// --- C2 scratch fixpoint FBBT ----------------------------------------------
// Local (never committed) bound arrays over ALL non-deleted columns,
// members included, seeded from the committed hard bounds, plus per-row
// activity bounds from the scratch bounds.  impliedRowBounds is NOT used
// for this pass: it tracks committed/implied state and by design carries
// nothing for members.
void HPresolve::complScratchFbbt(ComplScratchBounds& scratch) {
  // The scratch object is reused across calls (member scratch): reset the
  // validity flag so a call that skips the pass leaves it invalid, exactly
  // like a freshly constructed instance.
  scratch.valid = false;
  const HighsInt fbbtRounds = complFbbtRounds();
  if (fbbtRounds > 0 && complFbbtDried) ++complTiming.fbbtDriedSkips;
  if (fbbtRounds > 0 && !complFbbtDried) {
    // Per-call work limit: the pass visits each nonzero once per activity
    // pass (K + 1 of them) and once per tighten round (K), so huge models
    // skip it and keep the cheap one-level certificates.
    const double estWork = (2.0 * fbbtRounds + 1.0) * (double)numNonzeros();
    if (estWork > kComplFbbtBudget) {
      ++complTiming.fbbtSkipped;
    } else {
      const double fbbtStart = complTimingEnabled ? complTiming.now() : 0.0;
      scratch.valid = true;
      complScratchFbbtRounds(scratch, fbbtRounds, nullptr);
      complTiming.fbbtRounds += fbbtRounds;
      if (complTimingEnabled)
        complTiming.fbbt += complTiming.now() - fbbtStart;
    }
  }
}

// The interval rounds of the scratch pass (no budget, latch or timing):
// seed the scratch box from the committed hard bounds, run `rounds` rounds
// of row-based tightening over `rows` (nullptr = every row, in index order),
// then one final activity pass.  With a row list only the listed rows'
// activities are computed (the others keep whatever the arrays held), so a
// caller passing one may read nothing but scratch.lb/ub.
void HPresolve::complScratchFbbtRounds(ComplScratchBounds& scratch,
                                       HighsInt rounds,
                                       const std::vector<HighsInt>* rows) {
  scratch.lb = model->col_lower_;
  scratch.ub = model->col_upper_;
  scratch.actLo.resize(model->num_row_);
  scratch.actHi.resize(model->num_row_);
  scratch.nInfLo.resize(model->num_row_);
  scratch.nInfHi.resize(model->num_row_);
  const HighsInt numIter =
      rows ? static_cast<HighsInt>(rows->size()) : model->num_row_;

  auto computeScratchActivities = [&]() {
    for (HighsInt it = 0; it < numIter; ++it) {
      const HighsInt row = rows ? (*rows)[it] : it;
      if (rowDeleted[row]) {
        // Keep deleted-row entries at the values a freshly resized
        // vector would hold (the arrays are reused across calls).
        scratch.actLo[row] = 0.0;
        scratch.actHi[row] = 0.0;
        scratch.nInfLo[row] = 0;
        scratch.nInfHi[row] = 0;
        continue;
      }
      double lo = 0.0, hi = 0.0;
      HighsInt nInfLo = 0, nInfHi = 0;
      for (const HighsSliceNonzero& nz : getRowVector(row)) {
        const double val = nz.value();
        const double lb = scratch.lb[nz.index()];
        const double ub = scratch.ub[nz.index()];
        if (val > 0) {
          if (ub == kHighsInf)
            ++nInfHi;
          else
            hi += val * ub;
          if (lb == -kHighsInf)
            ++nInfLo;
          else
            lo += val * lb;
        } else {
          if (lb == -kHighsInf)
            ++nInfHi;
          else
            hi += val * lb;
          if (ub == kHighsInf)
            ++nInfLo;
          else
            lo += val * ub;
        }
      }
      scratch.actLo[row] = lo;
      scratch.actHi[row] = hi;
      scratch.nInfLo[row] = nInfLo;
      scratch.nInfHi[row] = nInfHi;
    }
  };

  for (HighsInt round = 0; round < rounds; ++round) {
    computeScratchActivities();
    for (HighsInt it = 0; it < numIter; ++it) {
      const HighsInt row = rows ? (*rows)[it] : it;
      if (rowDeleted[row]) continue;
      const double rl = model->row_lower_[row];
      const double ru = model->row_upper_[row];
      if (rl == -kHighsInf && ru == kHighsInf) continue;
      for (const HighsSliceNonzero& nz : getRowVector(row)) {
        const HighsInt col = nz.index();
        const double val = nz.value();
        // The column's own contribution to each activity side, from its
        // CURRENT scratch bounds.  The stored activities are from the
        // round start (bounds are tightened in place), which keeps the
        // residuals conservative: a stale activity over-covers, and a
        // bound that is infinite now was infinite at the round start
        // (bounds only shrink), so the n_inf accounting below never
        // under-counts the remaining infinite contributors.
        double cHi, cLo;
        bool cHiInf, cLoInf;
        if (val > 0) {
          cHiInf = scratch.ub[col] == kHighsInf;
          cHi = cHiInf ? 0.0 : val * scratch.ub[col];
          cLoInf = scratch.lb[col] == -kHighsInf;
          cLo = cLoInf ? 0.0 : val * scratch.lb[col];
        } else {
          cHiInf = scratch.lb[col] == -kHighsInf;
          cHi = cHiInf ? 0.0 : val * scratch.lb[col];
          cLoInf = scratch.ub[col] == kHighsInf;
          cLo = cLoInf ? 0.0 : val * scratch.ub[col];
        }
        // Residual activity of the OTHER columns: finite only when no
        // other contributor is infinite.
        const double resMax = scratch.nInfHi[row] == 0
                                  ? scratch.actHi[row] - cHi
                              : (scratch.nInfHi[row] == 1 && cHiInf)
                                  ? scratch.actHi[row]
                                  : kHighsInf;
        const double resMin = scratch.nInfLo[row] == 0
                                  ? scratch.actLo[row] - cLo
                              : (scratch.nInfLo[row] == 1 && cLoInf)
                                  ? scratch.actLo[row]
                                  : -kHighsInf;
        if (ru != kHighsInf && resMin != -kHighsInf) {
          const double bound = (ru - resMin) / val;
          if (val > 0) {
            double newUb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newUb = std::floor(newUb + primal_feastol);
            scratch.ub[col] = std::min(scratch.ub[col], newUb);
          } else {
            double newLb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newLb = std::ceil(newLb - primal_feastol);
            scratch.lb[col] = std::max(scratch.lb[col], newLb);
          }
        }
        if (rl != -kHighsInf && resMax != kHighsInf) {
          const double bound = (rl - resMax) / val;
          if (val > 0) {
            double newLb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newLb = std::ceil(newLb - primal_feastol);
            scratch.lb[col] = std::max(scratch.lb[col], newLb);
          } else {
            double newUb = bound;
            if (model->integrality_[col] != HighsVarType::kContinuous)
              newUb = std::floor(newUb + primal_feastol);
            scratch.ub[col] = std::min(scratch.ub[col], newUb);
          }
        }
        // Crossed scratch bounds (empty box) are left as they are: they
        // mean the feasible set is empty, every certificate below is
        // vacuously sound, and the resulting commits reach the existing
        // infeasibility detection inside changeColUpper -- no new commit
        // path is introduced here.
      }
    }
  }
  // Final activity recompute so the row-pair tests below see activities
  // of the fully tightened scratch bounds.
  computeScratchActivities();
}

void HPresolve::pinRowActive(HighsInt row, double bound_val, bool at_upper) {
  if (at_upper)
    model->row_lower_[row] = bound_val;
  else
    model->row_upper_[row] = bound_val;
  // the row is an equality now: drop the inequality's dual sign claim
  // (freeing both sides is always sound; the claim would be invalid
  // when the pin comes from the complementarity certificate)
  changeRowDualLower(row, -kHighsInf);
  changeRowDualUpper(row, kHighsInf);
  markChangedRow(row);
  // a newly created equation must enter the equation set
  // (reinsertEquation only handles rows that are already in it)
  if (eqiters[row] == equations.end())
    eqiters[row] = equations.emplace(rowsize[row], row).first;
}

// Live row scale (max abs coefficient of the row's CURRENT nonzero set),
// needed to margin the certificates the same way HighsDomain::
// propagateComplementarity margins its node-level row-pair certificates
// (docs/propagation_hardening.md item 1).  Recomputed here because presolve
// rewrites rows as it runs.  Caching per row (in the caller-owned
// rowScaleCache) is safe within one tighten call: every fixing committed
// there is bound-only, so a surviving row keeps its coefficients, and
// deleted rows are skipped by the rowDeleted checks at every call site
// before this helper is consulted.  Returns the margin
// eps * max(1, 10 * row_scale).
double HPresolve::complCertMargin(
    HighsInt row, std::unordered_map<HighsInt, double>& rowScaleCache) const {
  double scale;
  auto it = rowScaleCache.find(row);
  if (it != rowScaleCache.end()) {
    scale = it->second;
  } else {
    double maxabsval = 0.0;
    for (const HighsSliceNonzero& nz : getRowVector(row))
      maxabsval = std::max(maxabsval, std::abs(nz.value()));
    scale = std::max(1.0, maxabsval);
    rowScaleCache.emplace(row, scale);
  }
  return primal_feastol * std::max(1.0, 10.0 * scale);
}

// Fresh implied bounds of a column from the rows it appears in, using only
// committed hard bounds of the other columns (Orig variants).  When the
// scratch pass ran, lb/ub are additionally seeded from the scratch bounds
// (clamped with the live hard bounds, which commits made during the
// pair-rule fixpoint may have tightened further); lbHard/ubHard carry the
// scratch-free (pre-C2) certificate alongside, so callers can attribute a
// firing to the scratch pass for the dry-out latch.
//
// NOTE on the scratch floor (`lb = max(lb, scratch.lb[col])` below): it is
// deliberately left UNMARGINED -- and as of 2026-09-21 that is a MEASURED
// decision, not just a modelling one.  scratch.lb/ub are the result of
// multi-round chained propagation through DIFFERENT rows, a recurrence with
// no fixpoint and no defensible per-round error bound; everything else in
// complementarityBoundTighten reads a SINGLE row's activity or one-hop
// residual and is margined below.  Adding even the smallest margin of the
// complCertMargin family to the floor flips ALL 262403 scratch-only
// col-slack-zero commits on the curated set (their decisive residual is
// exactly 0.0 and the minimum margin is 10x the rule's eps), while flipping
// nothing else -- it would delete the dominant rule, not harden it.
// (measured amplification: docs/propagation_hardening.md)
void HPresolve::complFreshImpliedBounds(
    HighsInt col, const ComplScratchBounds& scratch,
    std::unordered_map<HighsInt, double>& rowScaleCache, double& lb,
    double& ub, double& lbHard, double& ubHard) {
  lb = model->col_lower_[col];
  ub = model->col_upper_[col];
  if (scratch.valid) {
    lb = std::max(lb, scratch.lb[col]);
    ub = std::min(ub, scratch.ub[col]);
  }
  lbHard = model->col_lower_[col];
  ubHard = model->col_upper_[col];
  for (HighsInt pos = colhead[col]; pos != -1; pos = Anext[pos]) {
    const HighsInt row = Arow[pos];
    const double val = Avalue[pos];
    if (rowDeleted[row]) continue;
    const double rowLower = model->row_lower_[row];
    const double rowUpper = model->row_upper_[row];
    // Outward margin for this one-hop candidate: the residual sum
    // amplifies feastol-level errors in the row's OTHER members by their
    // coefficients (row_scale), and dividing by val amplifies again when
    // val is small relative to them -- the textbook big-M shape the module
    // doc's intro warns about. Same margin family as the node-level
    // certificate (feastol * max(1, 10*row_scale)), scaled by 1/|val|
    // because this candidate is a per-column bound rather than a row
    // activity.
    const double margin = complCertMargin(row, rowScaleCache) / std::fabs(val);
    if (val > 0) {
      if (rowLower != -kHighsInf) {
        const double resMax =
            impliedRowBounds.getResidualSumUpperOrig(row, col, val);
        if (resMax < kHighsInf) {
          const double cand = (rowLower - resMax) / val - margin;
          lb = std::max(lb, cand);
          lbHard = std::max(lbHard, cand);
        }
      }
      if (rowUpper != kHighsInf) {
        const double resMin =
            impliedRowBounds.getResidualSumLowerOrig(row, col, val);
        if (resMin > -kHighsInf) {
          const double cand = (rowUpper - resMin) / val + margin;
          ub = std::min(ub, cand);
          ubHard = std::min(ubHard, cand);
        }
      }
    } else {
      if (rowUpper != kHighsInf) {
        const double resMin =
            impliedRowBounds.getResidualSumLowerOrig(row, col, val);
        if (resMin > -kHighsInf) {
          const double cand = (rowUpper - resMin) / val - margin;
          lb = std::max(lb, cand);
          lbHard = std::max(lbHard, cand);
        }
      }
      if (rowLower != -kHighsInf) {
        const double resMax =
            impliedRowBounds.getResidualSumUpperOrig(row, col, val);
        if (resMax < kHighsInf) {
          const double cand = (rowLower - resMax) / val + margin;
          ub = std::min(ub, cand);
          ubHard = std::min(ubHard, cand);
        }
      }
    }
  }
}

// bilevel_presolve_compl_prescan (default ON): up-front complementarity
// infeasibility prescan.  Off restores the pre-prescan behaviour exactly
// (the pass is read-only, so off == on on every feasible model).

// BEERS_DEBUG_PRESCAN: print the certificate whenever the prescan fires.
static bool complPrescanLog() {
  static const bool v = getenv("BEERS_DEBUG_PRESCAN") != nullptr;
  return v;
}

// ---------------------------------------------------------------------------
// Up-front complementarity infeasibility prescan.
//
// PROOF.  A column pair (s, lambda) with reference bound bv and side
// at_upper states  residual(s) * lambda == 0  with residual(s) >= 0,
// lambda >= 0, where residual(s) = at_upper ? bv - value(s)
//                                           : value(s) - bv.
// complFreshImpliedBounds derives, from the current hard column boxes by
// ONE-HOP row residual arithmetic carrying the standard scale-aware outward
// margin (complCertMargin), bounds valid at every feasible point of the
// linear relaxation -- hence at every feasible point of the complementarity
// problem, which is a subset of it.  If those bounds give
//        residual(s) >= r_lb > eps   AND   lambda >= lb_l > eps,
// then residual(s) * lambda > 0 at every feasible point, so there is none:
// the model is infeasible.  Row pairs use the row's tracked activity bounds
// (getSumUpper/getSumLower, same margin) as the residual certificate, which
// is the certificate the tighten fixpoint's `nonbinding` rule already uses.
//
// This conjunction is exactly what the tighten fixpoint's two one-sided
// rules each see half of ("residual provably positive => lambda := 0";
// "lambda provably positive => pin s at bv"): the fixpoint commits the first
// and only reaches the contradiction once that commit has propagated into
// some row's activity bounds -- and it only runs at all AFTER
// initialRowAndColPresolve, the single most expensive pass on dense KKT
// models.  The prescan runs before it and returns immediately.
//
// READ-ONLY BY CONSTRUCTION: no changeCol*/changeRow*/postsolve call, no
// bound write, no deletion.  A run in which it does not fire is therefore
// bit-identical to a run without it -- the only observable difference is the
// verdict on models it proves infeasible.
//
// Cheap side first: lambda's implied lower bound is scanned before the
// primal side, so the (much more common) pairs with a vacuous dual bound
// cost one column scan rather than two.
// --- Early free-dual upper bounds (C3's free-dual half) --------------------
// The follower's FREE duals -- lambda_r of the '=' LL rows, published by the
// front end as BilevelAnnotations::follower_free_duals -- belong to no
// complementarity pair, so commitMemberUb never bounds them.  The front
// end's former stationarity FBBT (C3) did, and on instances whose follower
// stationarity system is infeasible on its own (square47_50_50,
// square41_50_50) those bounds are what let complInfeasiblePrescan prove
// Infeasible BEFORE initialRowAndColPresolve, the most expensive pass on a
// dense KKT model.  Committing them inside complementarityBoundTighten is
// too late for that (it runs after the sweep), hence this pass, placed
// right before the prescan.
//
// SCOPE: the scratch interval rounds run over the rows that contain an
// annotated free dual only (the stationarity rows they sit in), so the cost
// is that block's nonzeros, not the whole model's (27.5M nonzeros on
// square47_50_50 -- over the full pass's budget -- vs 175k).  K is the same
// BEERS_COMPL_FBBT_ROUNDS (default 2; 0 disables this pass too), and the
// same work budget applies to the SCOPED nonzeros.
//
// COMMIT: finite scratch upper bounds, hard, tighten-only, with C3's cap
// and no margin, clamped to the column's lb.  Unlike commitMemberUb there
// is NO "<= eps" skip: for a member that band belongs to the lambda := 0
// rule, which fixes the dual and retires its pair; a free dual has no pair
// and no rule owns the band, so skipping it would drop exactly the bounds
// that matter (every one of the 43 on square47_50_50 is ub = 0).
//
// WHO IS NEVER TOUCHED: bound duals (mu).  The list holds row duals only,
// so the FIXED-side mu of a duality-fixed follower variable (lb = 0, the one
// multiplier that absorbs that variable's reduced cost and must stay free
// above: the fast0507_0_100 / vpphard_50_50 false-Infeasible class) is
// excluded by construction.  The "primal side resolved" skip of the member
// commit is moot here: a free dual has no pair, hence no primal side.
//
// Validity: scratch bounds hold at every feasible point of the model this
// presolve run was handed (the pass runs before any of its reductions), so
// each committed bound is a valid inequality there; the annotation only
// selects which ones to keep.
HPresolve::Result HPresolve::complFreeDualUbPass(
    HighsPostsolveStack& postsolve_stack) {
  // Part of the complementarity tightening (bilevel_presolve_compl_tightening).
  if (!options->bilevel_presolve_compl_tightening) return Result::kOk;
  if (complFreeDualOrig_.empty()) return Result::kOk;
  if (model->bilevel_.pairs.empty() && model->bilevel_.row_pairs.empty())
    return Result::kOk;
  const HighsInt rounds = complFbbtRounds();
  if (rounds <= 0) return Result::kOk;
  const double t0 = complTiming.now();
  const HighsInt numOrig = static_cast<HighsInt>(complFreeDualOrig_.size());

  // Live annotated columns, mapped through the cumulative postsolve stack
  // (valid in every presolve round, restarts included).
  std::vector<HighsInt> cols;
  for (HighsInt col = 0; col < model->num_col_; ++col) {
    if (colDeleted[col] || isComplMember(col)) continue;
    const HighsInt oc = postsolve_stack.getOrigColIndex(col);
    if (oc >= 0 && oc < numOrig && complFreeDualOrig_[oc]) cols.push_back(col);
  }
  if (cols.empty()) return Result::kOk;

  // Scope: every row an annotated column appears in, in index order.
  std::vector<uint8_t> inScope(model->num_row_, 0);
  for (const HighsInt col : cols)
    for (const HighsSliceNonzero& nz : getColumnVector(col))
      inScope[nz.index()] = 1;
  std::vector<HighsInt> rows;
  double scopedNnz = 0.0;
  for (HighsInt row = 0; row < model->num_row_; ++row)
    if (inScope[row] && !rowDeleted[row]) {
      rows.push_back(row);
      scopedNnz += rowsize[row];
    }
  if ((2.0 * rounds + 1.0) * scopedNnz > kComplFbbtBudget) {
    ++complTiming.freeDualBudgetSkips;
    complTiming.freeDualPassT += complTiming.now() - t0;
    return Result::kOk;
  }

  ComplScratchBounds scratch;
  complScratchFbbtRounds(scratch, rounds, &rows);

  HighsInt committed = 0;
  for (const HighsInt col : cols) {
    const double s = scratch.ub[col];
    if (!(s < kHighsInf) || s > kComplMemberUbCap) continue;
    const double newUb = std::max(s, model->col_lower_[col]);
    if (!(newUb < model->col_upper_[col])) continue;
    HPRESOLVE_CHECKED_CALL(changeColUpper(col, newUb));
    ++committed;
  }
  complTiming.freeDualUbCommits += committed;
  complTiming.freeDualPassT += complTiming.now() - t0;
  return Result::kOk;
}

HPresolve::Result HPresolve::complInfeasiblePrescan() {
  if (!options->bilevel_presolve_compl_prescan) return Result::kOk;
  if (model->bilevel_.pairs.empty() && model->bilevel_.row_pairs.empty())
    return Result::kOk;
  const double eps = primal_feastol;
  // Deliberately INVALID scratch: the prescan uses only the one-hop
  // certificates, never the multi-round chained scratch bounds whose
  // unmargined floor is a documented open gap (see complFreshImpliedBounds).
  ComplScratchBounds noScratch;
  noScratch.valid = false;
  std::unordered_map<HighsInt, double> rowScaleCache;
  double lb_l, ub_l, lbHard_l, ubHard_l;
  double lb_s, ub_s, lbHard_s, ubHard_s;

  for (const auto& pair : model->bilevel_.pairs) {
    const HighsInt s_col = pair.first, lam_col = pair.second;
    if (s_col < 0 || s_col >= model->num_col_) continue;
    if (lam_col < 0 || lam_col >= model->num_col_) continue;
    if (colDeleted[s_col] || colDeleted[lam_col]) continue;
    // pair already resolved on the dual side (same skip as the fixpoint)
    if (model->col_upper_[lam_col] <= eps) continue;
    complFreshImpliedBounds(lam_col, noScratch, rowScaleCache, lb_l, ub_l,
                            lbHard_l, ubHard_l);
    if (!(lb_l > eps)) continue;  // dual not provably positive
    complFreshImpliedBounds(s_col, noScratch, rowScaleCache, lb_s, ub_s,
                            lbHard_s, ubHard_s);
    const double r_lb = pair.at_upper ? pair.bound_val - ub_s
                                      : lb_s - pair.bound_val;
    if (r_lb > eps) {
      if (complPrescanLog())
        fprintf(stderr,
                "[compl-prescan] FIRE colpair s=%d lam=%d at_upper=%d bv=%g "
                "r_lb=%g lam_lb=%g s_box=[%g,%g] lam_box=[%g,%g]\n",
                (int)s_col, (int)lam_col, (int)pair.at_upper, pair.bound_val,
                r_lb, lb_l, model->col_lower_[s_col], model->col_upper_[s_col],
                model->col_lower_[lam_col], model->col_upper_[lam_col]);
      return Result::kPrimalInfeasible;
    }
  }

  for (const auto& pair : model->bilevel_.row_pairs) {
    const HighsInt row = pair.first, lam_col = pair.second;
    if (row < 0 || row >= model->num_row_) continue;
    if (lam_col < 0 || lam_col >= model->num_col_) continue;
    if (rowDeleted[row] || colDeleted[lam_col]) continue;
    if (model->col_upper_[lam_col] <= eps) continue;  // already resolved
    const double bv =
        pair.at_upper ? model->row_upper_[row] : model->row_lower_[row];
    if (bv <= -kHighsInf || bv >= kHighsInf) continue;
    complFreshImpliedBounds(lam_col, noScratch, rowScaleCache, lb_l, ub_l,
                            lbHard_l, ubHard_l);
    if (!(lb_l > eps)) continue;
    const double margin = complCertMargin(row, rowScaleCache);
    const bool nonbinding =
        pair.at_upper
            ? impliedRowBounds.getSumUpper(row) < bv - margin
            : impliedRowBounds.getSumLower(row) > bv + margin;
    if (nonbinding) {
      if (complPrescanLog())
        fprintf(stderr,
                "[compl-prescan] FIRE rowpair row=%d lam=%d at_upper=%d bv=%g "
                "sumLo=%g sumUp=%g margin=%g lam_lb=%g\n",
                (int)row, (int)lam_col, (int)pair.at_upper, bv,
                (double)impliedRowBounds.getSumLower(row),
                (double)impliedRowBounds.getSumUpper(row), margin, lb_l);
      return Result::kPrimalInfeasible;
    }
  }

  return Result::kOk;
}

HPresolve::Result HPresolve::complementarityBoundTighten(
    HighsPostsolveStack& postsolve_stack) {
  // Accumulate this call's wall time on every return path.
  struct ComplTimeGuard {
    std::chrono::steady_clock::time_point t0 =
        std::chrono::steady_clock::now();
    ~ComplTimeGuard() {
      hpresolve_compl_time_global +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
              .count();
    }
  } _compl_time_guard;
  if (!options->bilevel_presolve_compl_tightening)
    return complementarityReleaseTail(postsolve_stack);
  const double eps = primal_feastol;

  // Complementarity bound tightening over the registered pairs, iterated to a
  // fixpoint.  All certificates are *fresh* interval arithmetic over the
  // current committed hard bounds -- never the stored implied bounds
  // (implColLower/Upper), which are soft, may be stale, and are not
  // maintained for members at all.
  //
  // Deductions per pair (s, lam), all sound for the complementarity problem:
  //   1. a side provably zero      -> commit it (pure primal certificate);
  //   2. a side provably positive  -> the partner must be zero;
  //   3. row pairs: residual provably positive (row can never bind) -> dual
  //      is zero; residual provably zero or dual provably positive -> pin the
  //      row active (equality), which resolves the pair.
  // Every fixing shrinks a hard bound, which strengthens the residual bounds
  // of the remaining pairs -- hence the fixpoint loop.
  //
  // Scratch-fixpoint upgrade (spec component C2): before the pair-rule
  // fixpoint each call runs K rounds (BEERS_COMPL_FBBT_ROUNDS, default 2,
  // 0 = old behaviour) of plain row-based interval tightening over SCRATCH
  // copies of the hard bounds, to see through *member* columns (whose implied
  // bounds are never recorded).  Scratch bounds are valid inequalities for
  // every feasible point of the relaxation -- exactly the strength the pair
  // rules need -- but must NEVER be committed as implied or hard bounds:
  // recording them for a member re-opens the door the changeImplCol* guard
  // closed.  The scratch arrays are local to this call and feed nothing but
  // the certificate tests below.  Commits made inside the do/while are not
  // folded back into the scratch state; a scratch certificate stays valid
  // because commits only shrink the feasible set, and fastPresolveLoop
  // re-enters this function (recomputing scratch) while progress is made.
  // (history + motivating instances: docs/ll_presolve_spec.md)

  // --- C2 scratch fixpoint FBBT (see complScratchFbbt) ---------------------
  // Member scratch, reused across calls to avoid the per-call allocations
  // (complScratchFbbt rebuilds/invalidates it; same semantics as a local).
  ComplScratchBounds& scratch = complScratch_;
  complScratchFbbt(scratch);

  // --- Finite member upper bounds, committed (C3 in presolved space) ------
  // The front end used to run an interval FBBT over the stationarity rows
  // and commit every finite lambda/mu upper bound onto the KKT model before
  // it was handed over (LLPresolve::lambda_fbbt_commit, "C3").  That is a
  // presolve of the REFORMULATED model, so it lives here now: the scratch
  // pass above is the same interval arithmetic over ALL rows, and its
  // finite upper bounds on the pairs' DUAL members are committed as HARD
  // bounds.  Upper bounds only, tighten-only, in presolved units, with C3's
  // cap and no margin.
  //
  // MEMBERS ONLY here.  C3 bounded every dual column; its other half --
  // the free duals of '=' LL rows -- is committed by complFreeDualUbPass,
  // before the initial sweep, where it matters.  The fixed-side mu stays
  // free by design (see the scope notes below and that pass).
  //
  // THIS IS NOT the forbidden "record a scratch bound as an implied bound"
  // (the class comment above, and the changeImplCol* guard): the hazard
  // there is IMPLIED bounds, which drive implied-free substitution and
  // could relocate a member's zero.  A hard bound drives no substitution;
  // it is a valid inequality at every feasible point (scratch bounds are),
  // and it is exactly the kind of bound the front end handed over before
  // this moved here.  Hard bounds on members are explicitly allowed
  // (colComplMember).
  //
  // Scope notes:
  //   * the <= eps band is left alone: there the lambda := 0 rule below
  //     owns the decision (it fixes and retires the pair);
  //   * C3's fixed-side-mu exemption (the mu that alone absorbs a fixed
  //     follower's reduced cost must stay free, the fast0507 / vpphard
  //     wrong-Infeasible class): a pair whose PRIMAL side is already
  //     resolved -- y pinned at the pair's reference bound, or a row pair's
  //     row pinned active -- is skipped.  When the FRONT END fixes y (duality
  //     fixing) the pair is never registered at all; when a presolve pass
  //     pins y, the pair stays registered until the release at the end of
  //     this function / in shrinkProblem, and committing a finite ub on its
  //     dual in that window is exactly the configuration C3 guarded;
  //   * a commit counts as progress (fastPresolveLoop re-enters, scratch
  //     is recomputed over the tighter box) unless it only shaves dust, and
  //     it keeps the dry-out latch open -- a pass that commits paid.
  HighsInt memberUbCommitted = 0;
  bool memberUbProgress = false;
  if (scratch.valid) {
    auto commitMemberUb = [&](HighsInt col) -> Result {
      if (col < 0 || colDeleted[col]) return Result::kOk;
      const double s = scratch.ub[col];
      if (!(s < kHighsInf) || s > kComplMemberUbCap) return Result::kOk;
      if (s <= eps) return Result::kOk;
      // Never below the column's own lower bound (scratch dust on a
      // sign-constrained dual reads as "pinned at its lb").
      const double newUb = std::max(s, model->col_lower_[col]);
      const double ub = model->col_upper_[col];
      if (!(newUb < ub)) return Result::kOk;
      HPRESOLVE_CHECKED_CALL(changeColUpper(col, newUb));
      ++memberUbCommitted;
      if (ub >= kHighsInf ||
          ub - newUb > kComplMemberUbProgressTol * (1.0 + std::fabs(ub)))
        memberUbProgress = true;
      return Result::kOk;
    };
    // Would commitMemberUb tighten `col`?  (Counts the commits the
    // resolved-primal-side skip suppresses; diagnostic only.)
    auto wouldCommit = [&](HighsInt col) {
      if (col < 0 || colDeleted[col]) return false;
      const double s = scratch.ub[col];
      if (!(s < kHighsInf) || s > kComplMemberUbCap || s <= eps) return false;
      return std::max(s, model->col_lower_[col]) < model->col_upper_[col];
    };
    for (const auto& pair : model->bilevel_.pairs) {
      if (complPrimalSideResolved(pair)) {
        if (wouldCommit(pair.second)) ++complTiming.memberUbSuppressed;
        continue;
      }
      HPRESOLVE_CHECKED_CALL(commitMemberUb(pair.second));
    }
    for (const auto& rpair : model->bilevel_.row_pairs) {
      const HighsInt row = rpair.first;
      bool resolved = row < 0 || rowDeleted[row];
      if (!resolved) {
        // row pinned ACTIVE at the pair's reference side
        const double bv = rpair.at_upper ? model->row_upper_[row]
                                         : model->row_lower_[row];
        resolved = bv > -kHighsInf && bv < kHighsInf &&
                   (rpair.at_upper
                        ? model->row_lower_[row] >= bv - primal_feastol
                        : model->row_upper_[row] <= bv + primal_feastol);
      }
      if (resolved) {
        if (wouldCommit(rpair.second)) ++complTiming.memberUbSuppressed;
        continue;
      }
      HPRESOLVE_CHECKED_CALL(commitMemberUb(rpair.second));
    }
    complTiming.memberUbCommits += memberUbCommitted;
    if (memberUbProgress) ++complTightenProgress;
  }

  // Scratch activity bounds of a row (whole-row versions for the row-pair
  // tests): finite only when the pass ran and no contributor is infinite.
  auto scratchRowActLo = [&](HighsInt row) {
    return scratch.valid && scratch.nInfLo[row] == 0 ? scratch.actLo[row]
                                                     : -kHighsInf;
  };
  auto scratchRowActHi = [&](HighsInt row) {
    return scratch.valid && scratch.nInfHi[row] == 0 ? scratch.actHi[row]
                                                     : kHighsInf;
  };

  // Per-fixing evidence log (BEERS_COMPL_FBBT_LOG), original model indices.
  auto logFix = [&](const char* rule, HighsInt col, HighsInt row = -1) {
    if (!complFbbtLog()) return;
    fprintf(stderr, "[compl-tighten] rule=%s origCol=%d origRow=%d\n", rule,
            col >= 0 ? (int)postsolve_stack.getOrigColIndex(col) : -1,
            row >= 0 ? (int)postsolve_stack.getOrigRowIndex(row) : -1);
  };

  // Whether the current tighten call fired at least one rule off a
  // certificate only the scratch pass supplied (the same rule evaluated on
  // the hard-bound certificate would not have fired).  Feeds the
  // complFbbtDried dry-out latch: a scratch pass that changed no decision
  // is not re-run on the remaining tighten calls of this presolve run.
  bool scratchPaid = false;

  // Per-call cache for the scale-aware certificate margin (complCertMargin);
  // see its definition for the live-row-scale rationale and why per-call
  // caching is safe.  Member storage, cleared here so each call still starts
  // from an empty cache (the per-call safety argument is unchanged).
  std::unordered_map<HighsInt, double>& rowScaleCache = complRowScaleCache_;
  rowScaleCache.clear();

  // Fresh implied bounds of a column (complFreshImpliedBounds carries the
  // full soundness contract, including the deliberately unmargined scratch
  // floor): lb/ub see the scratch bounds, lbHard/ubHard carry the
  // scratch-free (pre-C2) certificate for the dry-out latch attribution.
  auto freshImpliedBounds = [&](HighsInt col, double& lb, double& ub,
                                double& lbHard, double& ubHard) {
    complFreshImpliedBounds(col, scratch, rowScaleCache, lb, ub, lbHard,
                            ubHard);
  };

  BEERS_PHASE_SCOPE(kPhComplTighten);
  const double timeStart = complTimingEnabled ? complTiming.now() : 0.0;
  ++complTiming.tightenCalls;

  size_t numFixed;
  do {
    numFixed = 0;
    ++complTiming.tightenRounds;

    for (const auto& pair : model->bilevel_.pairs) {
      const HighsInt s_col = pair.first, lam_col = pair.second;
      // Skip pairs already resolved or with an eliminated member
      if (colDeleted[s_col] || colDeleted[lam_col]) continue;
      if (model->col_upper_[lam_col] <= eps) continue;
      // The s-side residual is `first`'s distance from the pair's reference
      // bound (see ComplementarityPair): value - bound_val for a
      // lower-side pair, bound_val - value for an upper-side one.  With a
      // materialized slack every eps test below was a bare eps on the slack
      // VALUE; the residual is that same quantity, so bare eps on the
      // residual reproduces the historic arithmetic exactly.
      const double bv = pair.bound_val;
      // s side pinned AT the reference bound: residual identically zero,
      // pair resolved.  (bv == 0 reduces to the historic ub<=eps && lb>=-eps.)
      if (model->col_upper_[s_col] <= bv + eps &&
          model->col_lower_[s_col] >= bv - eps)
        continue;

      double lb_s, ub_s, lb_l, ub_l;
      double lbHard_s, ubHard_s, lbHard_l, ubHard_l;
      freshImpliedBounds(s_col, lb_s, ub_s, lbHard_s, ubHard_s);
      freshImpliedBounds(lam_col, lb_l, ub_l, lbHard_l, ubHard_l);
      // Implied bounds of the RESIDUAL from the implied bounds of the column.
      const double r_lb = pair.at_upper ? bv - ub_s : lb_s - bv;
      const double r_ub = pair.at_upper ? bv - lb_s : ub_s - bv;
      const double rHard_lb = pair.at_upper ? bv - ubHard_s : lbHard_s - bv;
      const double rHard_ub = pair.at_upper ? bv - lbHard_s : ubHard_s - bv;
      // Pinning the s side "residual = 0" means pinning the column AT the
      // reference bound: cap its far side at bv.
      auto pinAtBound = [&]() -> Result {
        return pair.at_upper ? changeColLower(s_col, bv)
                             : changeColUpper(s_col, bv);
      };
      // The model bound on the NEAR side of the reference bound must already
      // agree before we pin (mirror of the historic col_lower >= -eps guard).
      const bool near_side_ok = pair.at_upper
                                    ? model->col_upper_[s_col] <= bv + eps
                                    : model->col_lower_[s_col] >= bv - eps;

      if (ub_l <= eps) {
        // dual provably zero
        scratchPaid = scratchPaid || ubHard_l > eps;
        logFix("col-dual-zero", lam_col);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
      } else if (r_ub <= eps && near_side_ok) {
        // residual provably zero: pin the s side at its reference bound
        scratchPaid = scratchPaid || rHard_ub > eps;
        logFix("col-slack-zero", s_col);
        HPRESOLVE_CHECKED_CALL(pinAtBound());
        ++numFixed;
      } else if (r_lb > eps) {
        // residual provably positive (the column can never reach its
        // reference bound -- for an upper-side pair this includes a model
        // upper bound tightened strictly inside bound_val): dual must be
        // zero.  changeColUpper marks all rows containing lam_col as
        // changed, so the next presolveChangedRows pass propagates further.
        scratchPaid = scratchPaid || rHard_lb <= eps;
        logFix("col-slack-pos", lam_col);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
      } else if (lb_l > eps) {
        // dual provably positive: the s side must sit at its reference
        // bound.  For a CONSTRAINT/VAR_UB pair this pins the row/upper bound
        // active; for a Tier-1 VAR_LB pair (s_col == y_j, bv == 0) it fixes
        // y_j = 0.  A crossing with a hard bound strictly inside bv is
        // caught as primal infeasibility inside changeColUpper/Lower.
        scratchPaid = scratchPaid || lbHard_l <= eps;
        logFix("col-dual-pos", s_col);
        HPRESOLVE_CHECKED_CALL(pinAtBound());
        ++numFixed;
      }
    }

    // Row-based pairs (row_i, lambda_i): the "slack" is the row residual
    // from the pair's OWN reference side.  The side is the pair's explicit
    // at_upper; the reference bound is read LIVE from that side of the row
    // (presolve legitimately rewrites member-row bounds -- substitution
    // shifts, scaling -- and every rewrite moves bound and activity
    // consistently; see ComplementarityRowPair).
    for (const auto& pair : model->bilevel_.row_pairs) {
      const HighsInt row = pair.first;
      const HighsInt lam_col = pair.second;
      if (rowDeleted[row] || colDeleted[lam_col]) continue;
      if (model->col_upper_[lam_col] <= eps) continue;  // resolved
      const double bv = pair.at_upper ? model->row_upper_[row]
                                      : model->row_lower_[row];
      // Validation only: the reference side must have stayed finite (member
      // rows are only rewritten by affine-consistent transforms, which
      // preserve finiteness).
      if (bv <= -kHighsInf || bv >= kHighsInf) continue;
      // Resolved when the row is pinned active AT THIS PAIR'S side (its far
      // bound has reached bv): the residual is then identically zero and the
      // pair holds for any dual.  For a one-sided row this is exactly
      // isEquation(row) -- the historic test -- but stated per pair, so a
      // ranged row pinned at its OTHER side does not wrongly release this
      // one.
      if (pair.at_upper ? model->row_lower_[row] >= bv - eps
                        : model->row_upper_[row] <= bv + eps)
        continue;

      // dual provably zero from its own rows (stationarity arithmetic)
      double lb_l, ub_l, lbHard_l, ubHard_l;
      freshImpliedBounds(lam_col, lb_l, ub_l, lbHard_l, ubHard_l);
      if (ub_l <= eps) {
        scratchPaid = scratchPaid || ubHard_l > eps;
        logFix("row-dual-zero", lam_col, row);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
        continue;
      }

      // residual provably positive (row can never bind) -> dual is zero.
      // Once lambda_i is fixed the row may be removed as redundant (see
      // rowPresolve), dropping the pair.  Two certificates are consulted:
      // the tracked activity bounds (getSumUpper/Lower; live, so they see
      // commits made earlier in this fixpoint) and, when the scratch pass
      // ran, the scratch-bound activities (which see through member columns
      // the tracked state is blind to).  With K=0 only the former apply.
      //
      // The TRACKED half gets the scale-aware margin (docs/
      // propagation_hardening.md item 1): a bare eps chains with the
      // column-pair deduction into excluding eps-complementary optima on
      // big-M-coefficient rows, and unlike the node-level twin this fixing
      // is PERMANENT.  The SCRATCH half is deliberately left at bare `eps`:
      // a SINGLE row's scale cannot bound multi-row chained error, so
      // margining it would launder an underivable error through a margin
      // that looks rigorous but is not -- the same honest open gap as the
      // scratch floor in freshImpliedBounds.
      // (review history: docs/propagation_hardening.md)
      const double margin = complCertMargin(row, rowScaleCache);
      bool nonbinding = false;
      bool nonbindingScratch = false;
      if (pair.at_upper) {
        if (impliedRowBounds.getSumUpper(row) < bv - margin)
          nonbinding = true;  // upper side: max activity below the bound
        else if (scratchRowActHi(row) < bv - eps)
          nonbinding = nonbindingScratch = true;
      } else {
        if (impliedRowBounds.getSumLower(row) > bv + margin)
          nonbinding = true;  // lower side: min activity above the bound
        else if (scratchRowActLo(row) > bv + eps)
          nonbinding = nonbindingScratch = true;
      }
      if (nonbinding) {
        scratchPaid = scratchPaid || nonbindingScratch;
        logFix("row-nonbinding", lam_col, row);
        HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
        ++numFixed;
        continue;
      }

      // residual provably zero (row always binds; pinning changes nothing
      // feasible), or dual provably positive (the row must bind): pin the row
      // active at the pair's reference side.  The equality resolves the pair
      // -- the release sweep drops it, or remapComplementarityPairs reports
      // a survivor as "row primal active".
      //
      // `lb_l > eps` compares against lam_col's OWN freshImpliedBounds
      // output, which already carries its own margin -- that half of this OR
      // is hardened.  The `getSum*Orig`/`scratchRowAct*` half is DELIBERATELY
      // LEFT AT BARE `eps`: unlike nonbinding (a robust-GAP claim), this is a
      // near-EQUALITY claim against a value the row constraint itself already
      // bounds activity by, and widening it would demand activity provably
      // OVERSHOOT its own row limit.  Left as future work alongside the
      // scratch-floor gap rather than shipped unverified.
      // (full deliberation: docs/propagation_hardening.md)
      bool pinActive = false;
      if (pair.at_upper) {
        if (lb_l > eps ||
            impliedRowBounds.getSumLowerOrig(row) >= bv - eps ||
            scratchRowActLo(row) >= bv - eps) {
          scratchPaid =
              scratchPaid ||
              (lbHard_l <= eps &&
               impliedRowBounds.getSumLowerOrig(row) < bv - eps);
          pinActive = true;
        }
      } else {
        if (lb_l > eps ||
            impliedRowBounds.getSumUpperOrig(row) <= bv + eps ||
            scratchRowActHi(row) <= bv + eps) {
          scratchPaid =
              scratchPaid ||
              (lbHard_l <= eps &&
               impliedRowBounds.getSumUpperOrig(row) > bv + eps);
          pinActive = true;
        }
      }
      if (pinActive) {
        logFix("row-pin-active", lam_col, row);
        pinRowActive(row, bv, pair.at_upper);
        ++numFixed;
      }
    }
    complTightenProgress += (HighsInt)numFixed;
  } while (numFixed > 0);

  // Dry-out: a scratch pass whose certificates fired nothing the one-level
  // machinery would not also have fired is not recomputed on the remaining
  // tighten calls of this run (measured: the dense xu KKT models pay
  // seconds across 6 calls for zero decisions).  Paying passes keep the
  // latch open, so the general*-class cascades are unaffected.
  if (scratch.valid && !scratchPaid && memberUbCommitted == 0)
    complFbbtDried = true;

  if (complTimingEnabled) complTiming.tighten += complTiming.now() - timeStart;

  return complementarityReleaseTail(postsolve_stack);
}

HPresolve::Result HPresolve::complementarityReleaseTail(
    HighsPostsolveStack& postsolve_stack) {
  // bilevel_presolve_compl_redundancy (default ON): vacuous-dual redundancy release.
  // Runs after the resolution fixpoint (its certificates only get stronger
  // as bounds commit) and before the release sweep, which then drops the
  // pairs whose lambdas it fixed.  Progress is folded into
  // complTightenProgress so fastPresolveLoop lets the generic reductions
  // cascade on the released columns/rows.
  {
    ComplTimeScope redundancyScope(complTiming.redundancy);
    size_t redundancyFixed = 0;
    HPRESOLVE_CHECKED_CALL(
        complRedundancyRelease(postsolve_stack, redundancyFixed));
    complTightenProgress += (HighsInt)redundancyFixed;
    complTiming.redundancyReleases += (int64_t)redundancyFixed;
  }

  // Release the pairs that the passes above (or any generic reduction) have
  // resolved, so that the surviving sides become ordinary columns/rows again.
  const double timeRelease = complTimingEnabled ? complTiming.now() : 0.0;
  const size_t pairsBefore = model->bilevel_.pairs.size() +
                             model->bilevel_.row_pairs.size();
  HPRESOLVE_CHECKED_CALL(releaseResolvedComplementarityPairs());
  complTightenProgress +=
      (HighsInt)(pairsBefore - model->bilevel_.pairs.size() -
                 model->bilevel_.row_pairs.size());
  if (complTimingEnabled)
    complTiming.release += complTiming.now() - timeRelease;

  return Result::kOk;
}

// bilevel_presolve_compl_redundancy (default ON since c5-redundancy-300):
// vacuous-dual pair redundancy release; off restores the pre-C5 behaviour
// for A/B.
//
// Evidence (434 curated, -t 300, -j 1, same binary with the gate toggled):
// 329 vs 328 solved, geomean 0.77 vs 0.78 at both shifts, 0 objective
// disagreements.  Fired on 40 instances, 36 timing-neutral; sorrell3
// 63.5->2.6s and 16.8->1.9s (all pairs released, reaching CPLEX's reduced
// model size), n3seq24_0_100 newly solved.  One known regression:
// cvs16r128-89_0_100 0.5->2.0s, where only 16 of 4,633 pairs are
// certifiable and the certificate scan repeats every fastPresolveLoop
// iteration -- the fix is a dirty-set scan (re-examine only pairs whose
// lambda column/rows changed), NOT a dry-pass latch, which would forfeit
// releases that later bound commits make certifiable.

// Vacuous-dual redundancy release (bilevel_presolve_compl_redundancy, default ON).
//
// CERTIFICATE.  A pair (s, lambda) -- column- or row-based -- is released by
// fixing lambda := 0 when every feasible point P of the CURRENT
// pair-constrained model maps to a feasible point P' with identical values
// on every column except lambda, an optional free helper column z, and one
// designated cost-0 column-singleton absorber w per equality row, such that
// P' has lambda = 0.  Since none of the moved columns carries objective
// cost, P' has the SAME objective value; since lambda = 0 satisfies the
// pair's product trivially and no other pair's member moves, P' satisfies
// every pair; and because P' is primal feasible + dual feasible + fully
// complementary, it is a genuine KKT point -- strong duality holds at P',
// so every SD-derived downstream certificate (lin_sd row, OE rows, z-free
// SD-template cuts) remains valid at P'.  Fixing lambda's upper bound to 0
// therefore preserves the optimal value and at least one optimal solution.
//
// The map is  lambda -> 0,  z -> z - t*lambda  (t >= 0 chosen below), and
// per absorbed equality row w := (rhs - rest)/a_w.  Feasibility of P' is
// certified row-by-row over the union of lambda's and z's rows:
//
//  1. ABSORBED equality row: the row contains a cost-0, continuous,
//     non-member column singleton w whose forced value (rhs - rest)/a_w is
//     interval-certified inside w's bounds over the hard boxes of ALL other
//     columns (margin: complCertMargin/|a_w|).  The row stays satisfied
//     with unchanged activity for ANY values of the other columns --
//     including the mapped ones -- so it is member-safe.  When w itself is
//     FREE the containment test passes unconditionally (a free singleton
//     absorbs anything -- sound); a free NON-singleton column elsewhere in
//     the row makes the residual interval infinite and the test declines,
//     unless a free w covers it (also sound, same absorber argument).
//  2. TWIN-EXEMPT one-sided inequality: another one-sided row K of lambda's
//     column has, after normalizing both rows to <=-form, identical
//     coefficients on every column except lambda (exact fp equality; the
//     rows come from the same generator) and rhs_K <= rhs_E.  At the mapped
//     point lambda = 0, so act(E) = act(K) + (aE - aK)*0 = act(K) <= rhs_K
//     <= rhs_E: E is satisfied whenever K is.  K itself stays in the
//     direction system (3.), so this cannot chain through an unenforced row.
//  3. DIRECTION one-sided inequality (normalized to <=-form, coefficients
//     a'_lam, a'_z): the per-unit activity change is c0 + c1*t with
//     c0 = -a'_lam, c1 = -a'_z, and the certificate demands c0 + c1*t <= 0,
//     i.e. the row only relaxes along the map.  All such conditions are
//     one-sided linear constraints on t; the release fires iff their
//     intersection with t >= 0 is nonempty.  Rows whose activity changes
//     must not be complementarity member rows (their residual feeds another
//     pair) -- absorbed rows are exempt from that requirement because their
//     activity is invariant.
//
// Numerics: the t-conditions are evaluated in plain floating point; a
// binding condition (c0 + c1*t == 0 at the chosen t) can be off by sub-ulp
// rounding, orders of magnitude below primal_feastol.  This is the same
// class of honest, documented gap as the C2 scratch floor (see
// docs/propagation_hardening.md); everything interval-based (absorbers)
// carries the standard scale-aware margin.
//
// WHY the blanket dual-reduction ban (hasComplementarity()) does not apply:
// the generic dominated-column argument is blind to the pairs; this rule
// requires lambda to be the dual side of EXACTLY ONE pair, moves only
// non-member helper columns, and produces a mapped point that satisfies
// every pair -- the mapping preserves the complementarity-feasible set's
// optimal value by construction.
HPresolve::Result HPresolve::complRedundancyRelease(
    HighsPostsolveStack& postsolve_stack, size_t& numFixed) {
  if (!options->bilevel_presolve_compl_redundancy) return Result::kOk;
  // Off under the capacity guard (see capacityGuard()): the release keeps
  // SOME optimal point, and nothing shows that it keeps one at which the
  // representative follower dual of the lazy capacity cuts exists; the
  // helper and absorber columns it moves may be primal columns, so the kept
  // optimum may have a different primal part (issue #417,
  // docs/sd_capacity_bound.md, "The pair features next to the capacity
  // cut").
  if (capacityGuard()) return Result::kOk;
  ++complTiming.redundancyCalls;
  const double eps = primal_feastol;
  const double inf = kHighsInf;

  // Work caps: the certificate only pays on small dual columns; anything
  // bigger is skipped rather than half-checked.
  const HighsInt kMaxLamCol = 32;   // lambda / helper column length
  const HighsInt kMaxRowLen = 64;   // absorbed / twin / helper-scan row length
  const int kMaxHelpers = 4;        // helper candidates tried per lambda

  // lambda must be the dual (second) side of exactly one pair and never a
  // primal (first) side.  Dense per-column counts: the hash containers this
  // replaces were rebuilt from scratch on every pass, i.e. O(#pairs) hash
  // inserts per fastPresolveLoop iteration.
  std::vector<HighsInt>& secondCount = complC5SecondCount_;
  std::vector<uint8_t>& firstCols = complC5IsFirst_;
  secondCount.assign(model->num_col_, 0);
  firstCols.assign(model->num_col_, 0);
  // Range-guarded exactly like okSetInput's member-flag loops: these are
  // DENSE arrays indexed by raw pair column indices, so an out-of-range
  // index would be a silent heap write here (the unordered_map/set this
  // replaced merely stored a garbage key).  The codebase does not assume
  // pair indices are in range -- do not assume it here either.
  const HighsInt nCol = model->num_col_;
  auto validCol = [nCol](HighsInt c) { return c >= 0 && c < nCol; };
  for (const auto& pair : model->bilevel_.pairs) {
    if (validCol(pair.second)) ++secondCount[pair.second];
    if (validCol(pair.first)) firstCols[pair.first] = 1;
  }
  for (const auto& pair : model->bilevel_.row_pairs)
    if (validCol(pair.second)) ++secondCount[pair.second];

  // --- dirty-set bookkeeping (see the memo contract in HPresolve.h) -------
  // Propagate the column channel first, stamped at the pass we are leaving,
  // then open the new pass: a memo taken at pass P is valid at pass P+1
  // exactly while every row of its lambda carries a touch stamp < P.
  if (complC5Hash_.size() != static_cast<size_t>(model->num_col_) ||
      complC5RowTouch_.size() != static_cast<size_t>(model->num_row_)) {
    complC5Hash_.assign(model->num_col_, 0);
    complC5Pass_.assign(model->num_col_, -1);
    complC5ColDirty_.assign(model->num_col_, 0);
    complC5DirtyCols_.clear();
    complC5RowTouch_.assign(model->num_row_, complC5PassCounter_);
  }
  for (const HighsInt c : complC5DirtyCols_) {
    complC5ColDirty_[c] = 0;
    for (HighsInt pos = colhead[c]; pos != -1; pos = Anext[pos])
      complC5RowTouch_[Arow[pos]] = complC5PassCounter_;
  }
  complC5DirtyCols_.clear();
  ++complC5PassCounter_;

  // Hash of the certificate's level-1 inputs (lambda's own column state, its
  // pair role, and the identity/coefficient/bounds/size/member flag of every
  // row it sits in).  Level-2 inputs are covered by complC5RowTouch_.
  auto hashMix = [](uint64_t h, uint64_t v) {
    return h ^ (v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
  };
  auto hashDbl = [&](uint64_t h, double d) {
    uint64_t u;
    std::memcpy(&u, &d, sizeof(u));
    return hashMix(h, u);
  };
  auto levelOneHash = [&](HighsInt lam) {
    uint64_t h = 0xcbf29ce484222325ULL;
    h = hashDbl(h, model->col_lower_[lam]);
    h = hashDbl(h, model->col_upper_[lam]);
    h = hashDbl(h, model->col_cost_[lam]);
    h = hashMix(h, static_cast<uint64_t>(
                       model->integrality_.empty()
                           ? 0
                           : static_cast<int>(model->integrality_[lam])));
    h = hashMix(h, static_cast<uint64_t>(colsize[lam]));
    h = hashMix(h, static_cast<uint64_t>(secondCount[lam]));
    h = hashMix(h, static_cast<uint64_t>(firstCols[lam]));
    for (HighsInt pos = colhead[lam]; pos != -1; pos = Anext[pos]) {
      const HighsInt row = Arow[pos];
      h = hashMix(h, static_cast<uint64_t>(row));
      h = hashDbl(h, Avalue[pos]);
      h = hashMix(h, static_cast<uint64_t>(rowDeleted[row] ? 1 : 0));
      h = hashDbl(h, model->row_lower_[row]);
      h = hashDbl(h, model->row_upper_[row]);
      h = hashMix(h, static_cast<uint64_t>(rowsize[row]));
      h = hashMix(h, static_cast<uint64_t>(isComplRow(row) ? 1 : 0));
    }
    return h;
  };

  std::unordered_map<HighsInt, double>& rowScaleCache = complRowScaleCache_;

  auto isContinuous = [&](HighsInt col) {
    return model->integrality_.empty() ||
           model->integrality_[col] == HighsVarType::kContinuous;
  };

  // One-sided-inequality normalization to <=-form.  Returns false for
  // equality/ranged rows.  sgn = +1 keeps the row, -1 negates it.
  auto normalizeIneq = [&](HighsInt row, double& sgn, double& rhs) {
    const double rl = model->row_lower_[row];
    const double ru = model->row_upper_[row];
    const bool hasLo = rl != -inf, hasUp = ru != inf;
    if (hasLo == hasUp) return false;  // equality/ranged or free row
    if (hasUp) {
      sgn = 1.0;
      rhs = ru;
    } else {
      sgn = -1.0;
      rhs = -rl;
    }
    return true;
  };

  // Absorber test for an equality row (rl == ru finite): some cost-0
  // continuous non-member column singleton w != lam whose forced value is
  // interval-contained in its bounds (margin complCertMargin/|a_w|).
  auto rowAbsorbable = [&](HighsInt row, HighsInt lam) {
    const double rl = model->row_lower_[row];
    if (rl != model->row_upper_[row] || rl == -inf || rl == inf) return false;
    if (rowsize[row] > kMaxRowLen) return false;
    for (const HighsSliceNonzero& nz : getRowVector(row)) {
      const HighsInt w = nz.index();
      if (w == lam) continue;
      if (colsize[w] != 1) continue;
      if (isComplMember(w)) continue;
      if (model->col_cost_[w] != 0.0) continue;
      if (!isContinuous(w)) continue;
      const double a = nz.value();
      if (a == 0.0) continue;
      const double resLo = impliedRowBounds.getResidualSumLowerOrig(row, w, a);
      const double resHi = impliedRowBounds.getResidualSumUpperOrig(row, w, a);
      double wlo, whi;
      if (a > 0) {
        wlo = resHi >= inf ? -inf : (rl - resHi) / a;
        whi = resLo <= -inf ? inf : (rl - resLo) / a;
      } else {
        wlo = resLo <= -inf ? -inf : (rl - resLo) / a;
        whi = resHi >= inf ? inf : (rl - resHi) / a;
      }
      const double m = complCertMargin(row, rowScaleCache) / std::fabs(a);
      const double wl = model->col_lower_[w], wu = model->col_upper_[w];
      const bool loOk = wl == -inf || (wlo > -inf && wlo >= wl + m);
      const bool hiOk = wu == inf || (whi < inf && whi <= wu - m);
      if (loOk && hiOk) return true;
    }
    return false;
  };

  // Classification of one of lambda's rows, normalized to <=-form.  The
  // scratch vectors live at call scope: they were function-local per lambda
  // and cost four heap allocations per certificate try (millions per pass on
  // pair-dense models).
  struct IneqRow {
    HighsInt row;
    double sgn;    // normalization to <=-form
    double rhs;    // normalized rhs
    double aLam;   // normalized lambda coefficient
    bool exempt;
  };
  std::vector<IneqRow> ineq;
  std::vector<const IneqRow*> kept;
  std::vector<const IneqRow*> blocked;
  std::vector<HighsInt> helpers;

  // The certificate proper: pure (reads only, commits nothing), so its
  // verdict is a function of the inputs the memo tracks.  `memoizable` is
  // cleared as soon as the evaluation reaches the helper arm, which reads
  // rows outside lambda's own neighbourhood.
  auto certify = [&](HighsInt lam, bool& memoizable) -> bool {
    // Classify lambda's rows.
    ineq.clear();
    for (HighsInt pos = colhead[lam]; pos != -1; pos = Anext[pos]) {
      const HighsInt row = Arow[pos];
      if (rowDeleted[row]) continue;
      if (model->row_lower_[row] == -inf && model->row_upper_[row] == inf)
        continue;  // free row constrains nothing
      double sgn, rhs;
      if (normalizeIneq(row, sgn, rhs)) {
        if (isComplRow(row)) return false;  // residual feeds a pair
        ineq.push_back({row, sgn, rhs, sgn * Avalue[pos], false});
      } else {
        // equality (or ranged, which rowAbsorbable rejects): must absorb
        if (!rowAbsorbable(row, lam)) return false;
      }
    }

    // Twin exemption: process in (rhs asc, aLam desc) order so every kept
    // row precedes the rows it can exempt (kept.rhs <= exempt.rhs) and the
    // kept representative of a twin group carries the weakest t-burden.
    std::sort(ineq.begin(), ineq.end(), [](const IneqRow& a, const IneqRow& b) {
      return a.rhs < b.rhs || (a.rhs == b.rhs && a.aLam > b.aLam);
    });
    auto twinOf = [&](const IneqRow& kept, const IneqRow& cand) {
      // identical normalized coefficients on every column except lam
      if (rowsize[kept.row] != rowsize[cand.row]) return false;
      if (rowsize[cand.row] > kMaxRowLen) return false;
      for (const HighsSliceNonzero& nz : getRowVector(cand.row)) {
        const HighsInt c = nz.index();
        if (c == lam) continue;
        const HighsInt kpos = findNonzero(kept.row, c);
        if (kpos == -1) return false;
        if (kept.sgn * Avalue[kpos] != cand.sgn * nz.value()) return false;
      }
      return true;
    };
    for (size_t i = 0; i < ineq.size(); ++i) {
      if (ineq[i].exempt) continue;
      for (size_t k = 0; k < i; ++k) {
        if (ineq[k].exempt) continue;
        if (ineq[k].rhs <= ineq[i].rhs && twinOf(ineq[k], ineq[i])) {
          ineq[i].exempt = true;
          break;
        }
      }
    }

    // Direction system.  First try without a helper (t irrelevant): every
    // kept row must have c0 = -aLam <= 0.
    kept.clear();
    blocked.clear();
    for (const IneqRow& r : ineq) {
      if (r.exempt) continue;
      kept.push_back(&r);
      if (-r.aLam > 0.0) blocked.push_back(&r);
    }
    bool certified = blocked.empty();

    if (!certified) {
      // Helper candidates: free, cost-0, continuous, non-member columns of
      // the blocked rows whose own rows are all one-sided non-member
      // inequalities.
      helpers.clear();
      for (size_t bi = 0; bi < blocked.size() && bi < 2; ++bi) {
        const HighsInt brow = blocked[bi]->row;
        if (rowsize[brow] > kMaxRowLen) continue;
        for (const HighsSliceNonzero& nz : getRowVector(brow)) {
          const HighsInt h = nz.index();
          if ((int)helpers.size() >= kMaxHelpers) break;
          if (h == lam || isComplMember(h)) continue;
          if (model->col_cost_[h] != 0.0) continue;
          if (!isContinuous(h)) continue;
          if (model->col_lower_[h] != -inf || model->col_upper_[h] != inf)
            continue;
          if (colsize[h] > kMaxLamCol) continue;
          if (std::find(helpers.begin(), helpers.end(), h) != helpers.end())
            continue;
          helpers.push_back(h);
        }
      }

      for (const HighsInt h : helpers) {
        // From here the certificate reads the helper's OWN rows, which are
        // not in lambda's tracked neighbourhood: the verdict must not be
        // memoized.
        memoizable = false;
        // z's own rows must all be one-sided non-member inequalities (an
        // equality containing the free z can never absorb it).
        bool hOk = true;
        for (HighsInt pos = colhead[h]; pos != -1 && hOk; pos = Anext[pos]) {
          const HighsInt row = Arow[pos];
          if (rowDeleted[row]) continue;
          if (model->row_lower_[row] == -inf && model->row_upper_[row] == inf)
            continue;  // free row constrains nothing
          double sgn, rhs;
          if (!normalizeIneq(row, sgn, rhs) || isComplRow(row)) hOk = false;
        }
        if (!hOk) continue;

        double tlo = 0.0, thi = inf;
        bool tInfeasible = false;
        auto addCond = [&](double c0, double c1) {
          // condition: c0 + c1 * t <= 0 over t in [tlo, thi]
          if (c1 == 0.0) {
            if (c0 > 0.0) tInfeasible = true;
          } else if (c1 < 0.0) {
            tlo = std::max(tlo, c0 / -c1);
          } else {
            thi = std::min(thi, -c0 / c1);
          }
        };
        // kept lambda-rows (helper coefficient looked up per row)
        for (const IneqRow* r : kept) {
          const HighsInt hpos = findNonzero(r->row, h);
          const double aH = hpos == -1 ? 0.0 : r->sgn * Avalue[hpos];
          addCond(-r->aLam, -aH);
        }
        // helper-only rows (rows of z that do not contain lam; rows that do
        // are already classified above -- kept or twin-exempt)
        for (HighsInt pos = colhead[h]; pos != -1; pos = Anext[pos]) {
          const HighsInt row = Arow[pos];
          if (rowDeleted[row]) continue;
          if (findNonzero(row, lam) != -1) continue;
          double sgn, rhs;
          if (!normalizeIneq(row, sgn, rhs)) continue;  // unreachable (hOk)
          addCond(0.0, -sgn * Avalue[pos]);
        }
        if (!tInfeasible && tlo <= thi) {
          certified = true;
          break;
        }
      }
    }

    return certified;
  };

  // Attempt to certify the release of `lam`; on success commit lam := 0.
  // Returns kOk always except on a propagation error from changeColUpper.
  auto tryRelease = [&](HighsInt lam, HighsInt pairRow) -> Result {
    ++complTiming.redundancyScans;
    if (colDeleted[lam]) return Result::kOk;
    if (model->col_upper_[lam] <= eps) return Result::kOk;  // already resolved
    if (model->col_lower_[lam] > 0.0 || model->col_lower_[lam] < -eps)
      return Result::kOk;
    if (model->col_cost_[lam] != 0.0) return Result::kOk;
    if (!isContinuous(lam)) return Result::kOk;
    if (secondCount[lam] != 1 || firstCols[lam]) return Result::kOk;
    if (colsize[lam] > kMaxLamCol) return Result::kOk;
    ++complTiming.redundancyTries;

    // Dirty-set skip: a memoized DECLINE stands while none of lambda's rows
    // has been touched since it was taken and its level-1 hash is unchanged.
    const uint64_t hash = levelOneHash(lam);
    if (complC5Pass_[lam] >= 0 && complC5Hash_[lam] == hash) {
      bool clean = true;
      for (HighsInt pos = colhead[lam]; pos != -1 && clean; pos = Anext[pos])
        if (complC5RowTouch_[Arow[pos]] >= complC5Pass_[lam]) clean = false;
      if (clean) {
        ++complTiming.redundancySkips;
        return Result::kOk;
      }
    }

    bool memoizable = true;
    const bool certified = certify(lam, memoizable);
    if (!certified) {
      // certify() commits nothing, so the hash taken above still describes
      // the state the decline was derived from.
      complC5Hash_[lam] = hash;
      complC5Pass_[lam] = memoizable ? complC5PassCounter_ : int64_t{-1};
      return Result::kOk;
    }
    complC5Pass_[lam] = -1;
    if (complFbbtLog())
      fprintf(stderr, "[compl-redundancy] release origCol=%d origRow=%d\n",
              (int)postsolve_stack.getOrigColIndex(lam),
              pairRow >= 0 ? (int)postsolve_stack.getOrigRowIndex(pairRow)
                           : -1);
    HPRESOLVE_CHECKED_CALL(changeColUpper(lam, 0.0));
    // An OPTIMALITY argument (some optimal dual has lambda = 0), not a
    // feasibility one: mark it so the effective-bounds back-map does not
    // publish [0, 0] as a bound of the original model.
    postsolve_stack.markOptimalityFix(lam);
    ++numFixed;
    return Result::kOk;
  };

  for (const auto& pair : model->bilevel_.row_pairs) {
    if (rowDeleted[pair.first]) continue;
    HPRESOLVE_CHECKED_CALL(tryRelease(pair.second, pair.first));
  }
  for (const auto& pair : model->bilevel_.pairs) {
    if (colDeleted[pair.first]) continue;
    HPRESOLVE_CHECKED_CALL(tryRelease(pair.second, HighsInt{-1}));
  }
  return Result::kOk;
}

bool HPresolve::complSideFixedAtZero(HighsInt col) const {
  const double eps = primal_feastol;
  if (colDeleted[col]) {
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && std::fabs(it->second) <= eps;
  }
  return model->col_upper_[col] <= eps && model->col_lower_[col] >= -eps;
}

bool HPresolve::complSidePositive(HighsInt col) const {
  const double eps = primal_feastol;
  if (colDeleted[col]) {
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && it->second > eps;
  }
  return model->col_lower_[col] > eps;
}

bool HPresolve::complPrimalSideResolved(
    const HighsLp::ComplementarityPair& pair) const {
  const double eps = primal_feastol;
  const HighsInt col = pair.first;
  const double bv = pair.bound_val;
  if (colDeleted[col]) {
    // removed at a fix value: resolved iff that value sits at the reference
    // bound (residual zero there)
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && std::fabs(it->second - bv) <= eps;
  }
  // live: pinned at the reference bound by its model bounds
  return model->col_upper_[col] <= bv + eps &&
         model->col_lower_[col] >= bv - eps;
}

bool HPresolve::complPrimalSidePositive(
    const HighsLp::ComplementarityPair& pair) const {
  const double eps = primal_feastol;
  const HighsInt col = pair.first;
  const double bv = pair.bound_val;
  if (colDeleted[col]) {
    // removed at a fix value strictly away from the reference bound: the
    // residual is committed positive, so the dual partner must be zero
    auto it = complColFixValue.find(col);
    if (it == complColFixValue.end()) return false;
    return pair.at_upper ? it->second < bv - eps : it->second > bv + eps;
  }
  // live: the committed hard bounds keep the column strictly away from the
  // reference bound
  return pair.at_upper ? model->col_upper_[col] < bv - eps
                       : model->col_lower_[col] > bv + eps;
}

HPresolve::Result HPresolve::releaseResolvedComplementarityPairs() {
  // A complementarity pair is resolved once one side is pinned at zero: the
  // product condition then holds for every feasible point, branching on the
  // pair is unnecessary, and -- crucially -- the surviving side no longer
  // needs member protection.  Releasing it re-opens substitution,
  // aggregation, parallel-column detection and implied-bound recording for
  // that column/row, so the generic reductions can cascade (the
  // complementarity analogue of eliminating a redundant SOS1 constraint).
  //
  // Before dropping, commit the forced side of half-decided pairs: a side
  // bounded away from zero by a *committed hard* bound (or removed at a
  // strictly positive fix value) forces the partner to zero.  Soft/implied
  // bounds must not trigger this (see the Phase-2 note above): they are not
  // committed statements about the feasible set.
  for (const auto& pair : model->bilevel_.pairs) {
    const HighsInt s_col = pair.first, lam_col = pair.second;
    // s side measured as its residual from the pair's reference bound; the
    // dual side stays a plain value-at-zero test.
    const bool sPos = complPrimalSidePositive(pair);
    const bool lamPos = complSidePositive(lam_col);
    if (sPos && lamPos) return Result::kPrimalInfeasible;
    if (sPos && !colDeleted[lam_col] && !complSideFixedAtZero(lam_col)) {
      HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
    } else if (lamPos && !colDeleted[s_col] &&
               !complPrimalSideResolved(pair)) {
      // the primal side must sit AT its reference bound; bounds crossing is
      // caught by checkColBounds inside changeColUpper/Lower
      HPRESOLVE_CHECKED_CALL(pair.at_upper
                                 ? changeColLower(s_col, pair.bound_val)
                                 : changeColUpper(s_col, pair.bound_val));
    }
  }

  // Row pairs: a dual bounded away from zero pins the row active at the
  // pair's reference side (the sound, hard-bound version of the disabled
  // Phase 2) -- the residual is then identically zero and the pair is
  // resolved.
  for (const auto& pair : model->bilevel_.row_pairs) {
    const HighsInt row = pair.first;
    if (rowDeleted[row]) continue;
    if (!complSidePositive(pair.second)) continue;
    // The reference bound is the live bound on the pair's side (see the
    // fixpoint pass); pin the opposite side to it.  Finiteness is validation
    // only -- affine-consistent rewrites preserve it.
    const double bv = pair.at_upper ? model->row_upper_[row]
                                    : model->row_lower_[row];
    if (bv <= -kHighsInf || bv >= kHighsInf) continue;
    // Already pinned at THIS pair's side: nothing to do (the per-pair form
    // of the historic isEquation skip; see the fixpoint pass).
    if (pair.at_upper ? model->row_lower_[row] >= bv - primal_feastol
                      : model->row_upper_[row] <= bv + primal_feastol)
      continue;
    if (pair.at_upper)
      model->row_lower_[row] = bv;
    else
      model->row_upper_[row] = bv;
    // equality now: drop the inequality's dual sign claim (see the fixpoint
    // pass -- freeing both sides is always sound)
    changeRowDualLower(row, -kHighsInf);
    changeRowDualUpper(row, kHighsInf);
    markChangedRow(row);
    // a newly created equation must enter the equation set (reinsertEquation
    // only handles rows that are already in it)
    if (eqiters[row] == equations.end())
      eqiters[row] = equations.emplace(rowsize[row], row).first;
  }

  dropResolvedComplementarityPairs();

  return Result::kOk;
}

void HPresolve::dropResolvedComplementarityPairs() {
  bool anyReleased = false;

  auto& pairs = model->bilevel_.pairs;
  for (size_t k = 0; k < pairs.size();) {
    // s side resolved when pinned AT the pair's reference bound (residual
    // zero); dual side when pinned at zero.  The swap-erase copies the whole
    // struct, so at_upper/bound_val ride along.
    if (complPrimalSideResolved(pairs[k]) ||
        complSideFixedAtZero(pairs[k].second)) {
      pairs[k] = pairs.back();
      pairs.pop_back();
      anyReleased = true;
    } else {
      ++k;
    }
  }

  auto& rowPairs = model->bilevel_.row_pairs;
  for (size_t k = 0; k < rowPairs.size();) {
    const HighsInt row = rowPairs[k].first;
    const HighsInt lam = rowPairs[k].second;
    // Resolved when the dual is pinned at zero, when the row is pinned to
    // equality AT this pair's reference bound (residual identically zero, so
    // the pair holds for ANY dual value -- with one pair per row side every
    // pin in the current pipeline lands at the pair's own side, so the plain
    // isEquation test is that per-pair test; a ranged row's other-side pin
    // is unreachable until two-pair rows exist, see the struct docs), or
    // when the row was removed -- rowPresolve only allows that once the dual
    // is pinned, so a removal that is neither of the first two is the one
    // case that would actually relax the model.
    //
    // The three reasons are distinguished HERE because this is the only place
    // that can tell them apart: removeRow leaves row_lower_/row_upper_ intact,
    // so isEquation still reads the bounds the row had when it was removed;
    // once presolve has finished that information is unrecoverable.
    // (post-hoc-check false-alarm history: docs/internal/misc.md)
    const bool dual_pinned = complSideFixedAtZero(lam);
    // Residual zero means the row is pinned active AT THIS PAIR'S reference
    // side: its far bound has reached the pair's side bound.  For a
    // one-sided row that is exactly isEquation(row) (the historic test); a
    // ranged row pinned at its OTHER side keeps a positive residual here and
    // must NOT be released.  removeRow leaves the bounds readable, so this
    // still evaluates correctly for a removed row.
    const double bv = rowPairs[k].at_upper ? model->row_upper_[row]
                                           : model->row_lower_[row];
    const bool residual_zero =
        bv > -kHighsInf && bv < kHighsInf &&
        (rowPairs[k].at_upper
             ? model->row_lower_[row] >= bv - primal_feastol
             : model->row_upper_[row] <= bv + primal_feastol);
    const bool removed = rowDeleted[row];
    // For a removed row the verdict was recorded at deletion time (2 = the
    // row was still slack with an unpinned dual); anything else is sound.
    const bool removed_unresolved =
        removed && row < (HighsInt)complRowDeletedResolved.size() &&
        complRowDeletedResolved[row] == 2;
    if (dual_pinned || residual_zero || removed) {
      if (removed_unresolved)
        // kError, not kWarning: this is the one release reason that actually
        // relaxes the model, i.e. the solver may go on to report a wrong
        // optimum as "Optimal".  kWarning is routinely filtered in batch
        // runs, which is exactly where a silent wrong answer does the most
        // damage.  The status is deliberately NOT turned into
        // kPrimalInfeasible: the model is RELAXED, not infeasible, so that
        // verdict would be wrong too -- and MEASURED over the 434 curated
        // instances this branch never fires (841291 row-pair releases, 330
        // of them by row removal, verdict 2 exactly 0 times), so changing
        // control flow here would be a change to a path no measurement can
        // exercise.  The diagnostic is the shippable half.
        highsLogUser(options->log_options, HighsLogType::kError,
                     "complementarity row pair (row %d, dual col %d) released "
                     "because the row was removed while its residual could "
                     "still be positive and its dual is not pinned at zero; "
                     "model may be relaxed\n",
                     (int)row, (int)lam);
      rowPairs[k] = rowPairs.back();
      rowPairs.pop_back();
      anyReleased = true;
    } else {
      ++k;
    }
  }

  if (!anyReleased) return;
  colPairIndexValid = false;

  // Rebuild the member flags from the surviving pairs and queue every
  // released column/row (and the rows it appears in) for another pass of the
  // generic reductions, which may now act on it.
  complC5InvalidateMemo();
  std::vector<uint8_t> oldColMember = colComplMember;
  std::vector<uint8_t> oldRowMember = rowComplMember;

  std::fill(colComplMember.begin(), colComplMember.end(), uint8_t{0});
  if (!colBoundPairPrimal.empty())
    std::fill(colBoundPairPrimal.begin(), colBoundPairPrimal.end(),
              uint8_t{0});
  std::fill(rowComplMember.begin(), rowComplMember.end(), uint8_t{0});
  std::fill(rowComplDual.begin(), rowComplDual.end(), HighsInt{-1});

  for (const auto& pair : pairs) {
    colComplMember[pair.first] = 1;
    colComplMember[pair.second] = 1;
    if ((pair.at_upper || pair.bound_val != 0.0) &&
        pair.first < (HighsInt)colBoundPairPrimal.size())
      colBoundPairPrimal[pair.first] = 1;
  }
  for (const auto& pair : rowPairs) {
    rowComplMember[pair.first] = 1;
    rowComplDual[pair.first] = pair.second;
    colComplMember[pair.second] = 1;
  }

  for (HighsInt col = 0; col < HighsInt(oldColMember.size()); ++col) {
    if (!oldColMember[col] || colComplMember[col]) continue;
    complColFixValue.erase(col);
    if (colDeleted[col]) continue;
    markChangedCol(col);
    for (const HighsSliceNonzero& nonzero : getColumnVector(col))
      markChangedRow(nonzero.index());
  }
  for (HighsInt row = 0; row < HighsInt(oldRowMember.size()); ++row) {
    if (oldRowMember[row] && !rowComplMember[row] && !rowDeleted[row])
      markChangedRow(row);
  }

  // The last pair is gone: the dual reductions (dualReductionsBanned()) open
  // up on this model.  The implied row-dual bounds were recorded while pairs
  // existed, from the dual constraints of columns whose bounds the
  // complementarity deductions have tightened since (a pin of y at its bound,
  // lambda := 0).  Those tightenings are not implied by the linear rows, so a
  // row-dual bound derived from the looser column box need not hold on the
  // current model.  Example: y0 with an infinite upper bound and cost -6 in
  // row 3 y0 + 3 y4 = 4 implies the row dual is <= -2; once complementarity
  // fixes y0 = 0, that bound makes y4 look weakly dominated, and fixing y4 at
  // its lower bound 0 empties the row.  Drop every implied row-dual bound;
  // resetting marks the row's columns changed, so the column presolve derives
  // them again from the current bounds.
  if (pairs.empty() && rowPairs.empty()) {
    for (HighsInt row = 0; row < model->num_row_; ++row)
      if (!rowDeleted[row]) resetRowDualImpliedBounds(row, -1);
  }
}

HPresolve::Result HPresolve::complementarityProbing(HighsInt& numCommits) {
  ComplTimeScope setupScope(complTiming.probeSetupT);
  numCommits = 0;
  const double eps = primal_feastol;
  // Pair-safe guard.  commitIntersection below may pin a complementarity
  // MEMBER at zero.  That RESOLVES the pair: releaseResolvedComplementarityPairs
  // drops it, both members lose colComplMember protection, and the generic
  // reductions then substitute away the KKT rows they live in.  The deduction
  // itself is sound (union of the two probe branches) but resolving pairs
  // this way can be catastrophic for the search; declining a valid tightening
  // is always sound, so the guard is safe by construction.
  //
  // The guard is mechanism-based and round-independent: decline a zero pin
  // on a member whose CURRENT upper bound is already FINITE -- what hurts is
  // not the pin's strength but that ub=0 KILLS the pair (never branched on,
  // never yields a complementarity cut again).  A member still carrying +inf
  // is exempt: pinning it is a genuine strengthening.  Declining always
  // costs weish10 2.4x the nodes (OR30/weish10 measurements and the history
  // of the rejected modes: docs/presolve_paper_analysis.md).
  HighsInt numPairSafeSkips = 0;
  // Resolving-pin levels per member column, for the pair-safe guard below:
  // committing col_upper down to ubPinLevel[c] (dual members and lower-side
  // s members -- level 0 for every historic pair) or col_lower up to
  // lbPinLevel[c] (upper-side s members) RESOLVES a pair, which is exactly
  // what pair-safe mode declines.  The lb direction had no guard before
  // because no pair could be resolved by raising a lower bound.
  // emplace is first-wins: a column serving as the dual of one pair AND the
  // nonzero-bound primal of another would keep only one level.  KKT models
  // cannot produce that (primal and dual index ranges are disjoint), and the
  // guard is a productivity heuristic, not a soundness gate.
  std::unordered_map<HighsInt, double> ubPinLevel;
  std::unordered_map<HighsInt, double> lbPinLevel;
  for (const auto& pr : model->bilevel_.pairs) {
    ubPinLevel.emplace(pr.second, 0.0);
    if (pr.at_upper)
      lbPinLevel.emplace(pr.first, pr.bound_val);
    else
      ubPinLevel.emplace(pr.first, pr.bound_val);
  }
  for (const auto& rp : model->bilevel_.row_pairs)
    ubPinLevel.emplace(rp.second, 0.0);
  setupScope.stop();
  const double timeStart = complTimingEnabled ? complTiming.now() : 0.0;
  struct TimeGuard {
    double start;
    ~TimeGuard() {
      if (complTimingEnabled)
        complTiming.probing += complTiming.now() - start;
    }
  } timeGuard{timeStart};

  // Infeasibility margin: a probe declared infeasible commits the opposite
  // side permanently, so require a clear violation (10x feastol, scaled).
  auto violated = [&](double excess, double bound) {
    return excess > 10.0 * eps * (1.0 + std::fabs(bound));
  };

  // Temporary bound overlay, epoch-stamped so consecutive probes reuse the
  // scratch vectors without clearing them.
  std::vector<double> probeLb(model->num_col_);
  std::vector<double> probeUb(model->num_col_);
  std::vector<HighsInt> probeEpoch(model->num_col_, -1);
  std::vector<HighsInt> touched;  // columns with overlay bounds, this probe
  HighsInt epoch = -1;

  auto colLb = [&](HighsInt c) {
    return probeEpoch[c] == epoch ? probeLb[c] : model->col_lower_[c];
  };
  auto colUb = [&](HighsInt c) {
    return probeEpoch[c] == epoch ? probeUb[c] : model->col_upper_[c];
  };

  // Global work budget over the whole pass (nonzeros visited); each probe
  // stops when exhausted -- a truncated probe is still valid, just weaker.
  // The per-probe cap keeps one cascading probe from eating the whole budget
  // so that every pair gets its share; the row-size cap keeps dense rows
  // (whose residual bounds are loose and rarely deduce anything) out of the
  // propagation queue.
  int64_t nzBudget = std::max(int64_t{1000000}, 20 * (int64_t)numNonzeros());
  const int64_t kProbeNzCap = 50000;
  const HighsInt kProbeMaxRowSize = 500;
  int64_t probeBudget = 0;
  // Unproductive-abort: if a quarter of the budget is gone without a single
  // commit, the instance's structure does not support probing -- stop.
  const int64_t nzBudgetStart = nzBudget;
  auto unproductive = [&]() {
    return numCommits == 0 && nzBudgetStart - nzBudget > nzBudgetStart / 4;
  };

  std::vector<HighsInt> queue;
  std::vector<uint8_t> inQueue(model->num_row_, 0);

  // --- pair-rule candidate index -------------------------------------------
  // The pair rules below can only FIRE for a pair whose s or lambda column
  // carries a probe overlay, or that already fires off the COMMITTED bounds
  // (their triggers `sPos`/`lamPos` read nothing else).  Re-scanning the
  // whole pair vector on every propagation sweep of every probe is
  // O(#probes * #sweeps * #pairs) and dominated presolve on pair-dense KKT
  // models (supportcase19_0_100: 36.9s of a 43.2s presolve).  The candidate
  // set below reproduces exactly the same evaluations, in exactly the same
  // ascending-pair-index order within a sweep -- including the original
  // single-pass semantics that a pair whose column is overlaid by an
  // EARLIER pair of the same sweep is only re-examined if its index is
  // still ahead (the heap only accepts indices > the current position).
  // Same idea as HighsDomain::complAdj_ at node level.
  const std::vector<HighsLp::ComplementarityPair>& cpairs =
      model->bilevel_.pairs;
  std::vector<HighsInt> pairAdjStart(model->num_col_ + 1, 0);
  std::vector<HighsInt> pairAdj;
  {
    // Range-guarded like okSetInput's member-flag loops: pairAdjStart is a
    // DENSE array indexed by raw pair column indices, so an out-of-range
    // index would be a silent heap write (the probing code this replaced
    // never indexed by column at all).  A pair with an invalid column
    // simply gets no adjacency entry -- it can then only be visited via
    // staticPairs, which is what the pre-change full scan did for it too.
    const HighsInt nCol = model->num_col_;
    auto validCol = [nCol](HighsInt c) { return c >= 0 && c < nCol; };
    for (const auto& pr : cpairs) {
      if (validCol(pr.first)) ++pairAdjStart[pr.first];
      if (validCol(pr.second)) ++pairAdjStart[pr.second];
    }
    HighsInt sum = 0;
    for (HighsInt c = 0; c <= model->num_col_; ++c) {
      const HighsInt cnt = pairAdjStart[c];
      pairAdjStart[c] = sum;
      sum += cnt;
    }
    pairAdj.resize(sum);
    std::vector<HighsInt> fill(pairAdjStart.begin(), pairAdjStart.end() - 1);
    for (size_t k = 0; k < cpairs.size(); ++k) {
      if (validCol(cpairs[k].first))
        pairAdj[fill[cpairs[k].first]++] = (HighsInt)k;
      if (validCol(cpairs[k].second))
        pairAdj[fill[cpairs[k].second]++] = (HighsInt)k;
    }
  }
  // Pairs that fire off the committed bounds alone (no overlay needed), i.e.
  // the ones a full ascending scan would evaluate even with an empty overlay.
  //
  // Maintained INCREMENTALLY.  The membership test below reads only
  // col_lower_/col_upper_ of the pair's own two columns, and inside this
  // function the only writers of committed column bounds are changeColUpper/
  // changeColLower (neither cascades to another column: they update implied
  // ROW bounds and mark rows changed, nothing else) called from
  // commitIntersection and probePairAndCommit.  So a pair's membership can
  // only change when one of its two columns is committed, and the column ->
  // pairs adjacency above turns the rebuild into work proportional to the
  // committed columns instead of a full pass over every pair.  The full pass
  // was O(#commits x #pairs) and dominated presolve on pair-dense models with
  // an EMPTY static set (neos-787933_50_50: 16,058 rebuilds x 232,848 pairs =
  // 3.74e9 evaluations = 6.0s of a 6.4s probing pass, |staticPairs| == 0
  // throughout).
  //
  // The set is additionally filtered to pairs whose rule can still DO
  // something.  applyPairRules acts only under `sPos && colUb(lam) > eps` or
  // `lamPos && !sResolved`, and the probe overlay is always contained in the
  // committed bounds, so a pair failing both action guards on the committed
  // bounds fails them under every overlay too -- evaluating it is a no-op in
  // every sweep of every probe.  Pairs already resolved by an earlier commit
  // of this very pass are exactly that case, and re-pushing them into every
  // sweep was the other O(#probes x #pairs) leftover (nexp-150-20-8-5_50_50:
  // 149.6M of 149.7M pair-rule calls came from 10,832 static pairs re-pushed
  // across 31,422 sweeps = 6.7s of a 7.0s probing pass).
  // `sPos && lamPos` (a committed-bound infeasibility) is kept unconditionally.
  std::vector<HighsInt> staticPairs;
  std::vector<uint8_t> inStatic(cpairs.size(), 0);
  std::vector<HighsInt> dirtyCols;
  std::vector<uint8_t> dirtyColFlag(model->num_col_, 0);
  bool staticInitialised = false;
  // Record a committed bound change so the next refresh revisits this
  // column's pairs.  Must be called for EVERY changeCol{Upper,Lower} in this
  // function.
  auto markProbeDirty = [&](HighsInt c) {
    if (c < 0 || c >= model->num_col_ || dirtyColFlag[c]) return;
    dirtyColFlag[c] = 1;
    dirtyCols.push_back(c);
  };
  auto staticQualifies = [&](HighsInt k) {
    const auto& pr = cpairs[k];
    const double bv = pr.bound_val;
    const bool sPos = (pr.at_upper ? bv - model->col_upper_[pr.first]
                                   : model->col_lower_[pr.first] - bv) > eps;
    const bool lamPos = model->col_lower_[pr.second] > eps;
    if (!sPos && !lamPos) return false;
    if (sPos && lamPos) return true;  // committed-bound infeasibility
    if (sPos) return model->col_upper_[pr.second] > eps;
    // lamPos: the s side must not already sit at the pair's reference bound
    return !(pr.at_upper ? model->col_lower_[pr.first] >= bv - eps
                         : model->col_upper_[pr.first] <= bv + eps);
  };
  auto refreshStaticPairs = [&]() {
    ComplTimeScope reb(complTiming.probeRebuildT);
    ++complTiming.probeRebuilds;
    if (!staticInitialised) {
      staticInitialised = true;
      complTiming.probeRebuildScans += (int64_t)cpairs.size();
      for (size_t k = 0; k < cpairs.size(); ++k) {
        if (!staticQualifies((HighsInt)k)) continue;
        inStatic[k] = 1;
        staticPairs.push_back((HighsInt)k);
      }
    } else {
      bool dropped = false;
      for (HighsInt c : dirtyCols) {
        for (HighsInt i = pairAdjStart[c]; i != pairAdjStart[c + 1]; ++i) {
          const HighsInt k = pairAdj[i];
          ++complTiming.probeRebuildScans;
          const bool q = staticQualifies(k);
          if (q && !inStatic[k]) {
            inStatic[k] = 1;
            staticPairs.push_back(k);
          } else if (!q && inStatic[k]) {
            inStatic[k] = 0;
            dropped = true;
          }
        }
      }
      if (dropped)
        staticPairs.erase(
            std::remove_if(staticPairs.begin(), staticPairs.end(),
                           [&](HighsInt k) { return !inStatic[k]; }),
            staticPairs.end());
    }
    // Clear the flags on BOTH paths: the initial full scan also consumes
    // dirtyCols, and leaving a flag set would make markProbeDirty a permanent
    // no-op for that column, silently freezing its pairs' membership.
    for (HighsInt c : dirtyCols) dirtyColFlag[c] = 0;
    dirtyCols.clear();
    complTiming.probeStaticSize = (int64_t)staticPairs.size();
  };
  // Per-sweep "already evaluated" stamps and the ascending-order work heap.
  std::vector<HighsInt> pairSweepStamp(cpairs.size(), -1);
  HighsInt pairSweep = -1;
  std::vector<HighsInt> pairHeap;  // min-heap over pair indices

  // Propagate one assumption.  seedCol/seedUb impose ub(seedCol) = seedUb;
  // pinnedRow >= 0 additionally pins that row to [pinnedVal, pinnedVal].
  // Returns false if the assumption is provably infeasible.
  // seedLb/seedUb: the assumed overlay interval of seedCol.  Fixing at zero
  // (the historic single sides) is (col_lower, 0); pinning an upper-side
  // pair member AT its reference bound is (bound_val, col_upper) -- a raised
  // LOWER bound, which the old seedUb-only shape could not express.
  auto probe = [&](HighsInt seedCol, double seedLb, double seedUb,
                   HighsInt pinnedRow, double pinnedVal) -> bool {
    ++complTiming.probes;
    // committed bounds only move between probes (commitIntersection and the
    // two single-side commits, each of which marks the columns it moved)
    if (!staticInitialised || !dirtyCols.empty()) refreshStaticPairs();
    ++epoch;
    touched.clear();
    // Reset only the residual inQueue flags: every popped row clears its own
    // flag, so the set rows are exactly those still sitting in `queue` from
    // the previous probe's exit (unpopped tail / pair-rule enqueues).
    // Sweeping the queue (idempotent on already-popped entries) replaces the
    // O(num_row) full fill.
    for (HighsInt r : queue) inQueue[r] = 0;
    queue.clear();
    probeBudget = std::min(nzBudget, kProbeNzCap);

    auto setOverlay = [&](HighsInt c, double lb, double ub) {
      if (probeEpoch[c] != epoch) {
        probeEpoch[c] = epoch;
        touched.push_back(c);
      }
      probeLb[c] = lb;
      probeUb[c] = ub;
    };
    auto enqueueRowsOfCol = [&](HighsInt c) {
      for (HighsInt pos = colhead[c]; pos != -1; pos = Anext[pos]) {
        const HighsInt row = Arow[pos];
        if (rowDeleted[row] || inQueue[row]) continue;
        if (rowsize[row] > kProbeMaxRowSize) continue;
        inQueue[row] = 1;
        queue.push_back(row);
      }
    };

    if (seedCol >= 0) {
      if (seedLb > seedUb + eps ||
          model->col_lower_[seedCol] > seedUb + eps ||
          model->col_upper_[seedCol] < seedLb - eps)
        return false;
      setOverlay(seedCol, std::max(seedLb, model->col_lower_[seedCol]),
                 std::min(seedUb, model->col_upper_[seedCol]));
      enqueueRowsOfCol(seedCol);
    }
    if (pinnedRow >= 0 && !inQueue[pinnedRow]) {
      inQueue[pinnedRow] = 1;
      queue.push_back(pinnedRow);
    }

    // Propagation: row sweeps interleaved with complementarity-pair rules
    // (a side provably positive under the assumption forces its partner to
    // zero under the assumption) -- the pair rules are where implications
    // between different pairs come from.
    bool pairRulesPending = true;
    while (pairRulesPending && probeBudget > 0) {
      ++complTiming.probeSweeps;
      ComplTimeScope rowScope(complTiming.probeRowT);
      for (size_t qi = 0; qi < queue.size() && probeBudget > 0; ++qi) {
        const HighsInt row = queue[qi];
        ++complTiming.probeRowPops;
        inQueue[row] = 0;
        const double rl =
            row == pinnedRow ? pinnedVal : model->row_lower_[row];
        const double ru =
            row == pinnedRow ? pinnedVal : model->row_upper_[row];
        if (rl == -kHighsInf && ru == kHighsInf) continue;

        nzBudget -= rowsize[row];
        probeBudget -= rowsize[row];

        // activity bounds under the overlay, with infinity counting
        HighsCDouble minAct = 0.0, maxAct = 0.0;
        HighsInt numInfMin = 0, numInfMax = 0;
        for (const HighsSliceNonzero& nz : getRowVector(row)) {
          const double l = colLb(nz.index());
          const double u = colUb(nz.index());
          const double a = nz.value();
          const double cmin = a > 0 ? a * l : a * u;
          const double cmax = a > 0 ? a * u : a * l;
          if (cmin == -kHighsInf)
            ++numInfMin;
          else
            minAct += cmin;
          if (cmax == kHighsInf)
            ++numInfMax;
          else
            maxAct += cmax;
        }

        if (numInfMin == 0 && ru != kHighsInf &&
            violated(double(minAct) - ru, ru))
          return false;
        if (numInfMax == 0 && rl != -kHighsInf &&
            violated(rl - double(maxAct), rl))
          return false;

        // column deductions from the row residuals
        if (numInfMin > 1 && numInfMax > 1) continue;
        for (const HighsSliceNonzero& nz : getRowVector(row)) {
          const HighsInt c = nz.index();
          const double a = nz.value();
          const double l = colLb(c);
          const double u = colUb(c);
          const double cmin = a > 0 ? a * l : a * u;
          const double cmax = a > 0 ? a * u : a * l;

          // residual min/max activity of the row without column c
          double resMin, resMax;
          if (numInfMin == 0)
            resMin = double(minAct - cmin);
          else if (numInfMin == 1 && cmin == -kHighsInf)
            resMin = double(minAct);
          else
            resMin = -kHighsInf;
          if (numInfMax == 0)
            resMax = double(maxAct - cmax);
          else if (numInfMax == 1 && cmax == kHighsInf)
            resMax = double(maxAct);
          else
            resMax = kHighsInf;

          double newLb = -kHighsInf, newUb = kHighsInf;
          if (a > 0) {
            if (ru != kHighsInf && resMin != -kHighsInf)
              newUb = (ru - resMin) / a;
            if (rl != -kHighsInf && resMax != kHighsInf)
              newLb = (rl - resMax) / a;
          } else {
            if (ru != kHighsInf && resMin != -kHighsInf)
              newLb = (ru - resMin) / a;
            if (rl != -kHighsInf && resMax != kHighsInf)
              newUb = (rl - resMax) / a;
          }

          // require a meaningful improvement before iterating (a strict
          // threshold: sub-percent tightenings cascade through dense blocks
          // at real cost and buy nothing downstream)
          bool improved = false;
          double lb2 = l, ub2 = u;
          if (newUb < ub2 - std::max(1000.0 * eps, 1e-2 * std::fabs(ub2)) ||
              (ub2 == kHighsInf && newUb != kHighsInf)) {
            ub2 = newUb;
            improved = true;
          }
          if (newLb > lb2 + std::max(1000.0 * eps, 1e-2 * std::fabs(lb2)) ||
              (lb2 == -kHighsInf && newLb != -kHighsInf)) {
            lb2 = newLb;
            improved = true;
          }
          if (!improved) continue;
          if (violated(lb2 - ub2, ub2)) return false;
          setOverlay(c, lb2, ub2);
          enqueueRowsOfCol(c);
        }
      }
      // Reset the residual inQueue flags (the unpopped tail left on budget
      // exhaustion; popped rows already cleared their own flag) instead of
      // the O(num_row) full fill.
      for (HighsInt r : queue) inQueue[r] = 0;
      queue.clear();

      // complementarity-pair rules under the overlay.  The s side is
      // measured as its residual from the pair's reference bound (see
      // ComplementarityPair); for the historic lower-side bv == 0
      // pairs both directions reduce to the old symmetric value rule.
      rowScope.stop();
      ComplTimeScope pairScope(complTiming.probePairT);
      pairRulesPending = false;
      auto applyPairRules = [&](const HighsLp::ComplementarityPair& pr) {
        ++complTiming.probePairRuleCalls;
        const HighsInt s = pr.first, lam = pr.second;
        if (colDeleted[s] || colDeleted[lam]) return true;
        const double bv = pr.bound_val;
        // residual lower bound under the overlay
        const bool sPos =
            (pr.at_upper ? bv - colUb(s) : colLb(s) - bv) > eps;
        const bool lamPos = colLb(lam) > eps;
        if (sPos && lamPos) return false;  // both positive: infeasible
        // residual provably positive -> lam = 0 under the assumption
        if (sPos && colUb(lam) > eps) {
          setOverlay(lam, colLb(lam), 0.0);
          enqueueRowsOfCol(lam);
          pairRulesPending = true;
        }
        // lam provably positive -> s pinned AT its reference bound
        const bool sResolved = pr.at_upper ? colLb(s) >= bv - eps
                                           : colUb(s) <= bv + eps;
        if (lamPos && !sResolved) {
          if (pr.at_upper)
            setOverlay(s, bv, colUb(s));
          else
            setOverlay(s, colLb(s), bv);
          enqueueRowsOfCol(s);
          pairRulesPending = true;
        }
        return true;
      };
      // Candidate-restricted ascending pass (see the pair-rule candidate
      // index above): seed the heap with the committed-bound firing set and
      // the pairs of every column overlaid so far, then feed it the pairs of
      // columns this sweep newly overlays -- but only those still AHEAD of
      // the cursor, which is exactly what the full ascending scan would have
      // reached.
      ++pairSweep;
      pairHeap.clear();
      auto pushPair = [&](HighsInt p) {
        if (pairSweepStamp[p] == pairSweep) return;
        pairSweepStamp[p] = pairSweep;
        pairHeap.push_back(p);
        std::push_heap(pairHeap.begin(), pairHeap.end(),
                       std::greater<HighsInt>());
      };
      auto pushColPairs = [&](HighsInt c, HighsInt after) {
        for (HighsInt i = pairAdjStart[c]; i != pairAdjStart[c + 1]; ++i)
          if (pairAdj[i] > after) pushPair(pairAdj[i]);
      };
      complTiming.probeStaticPushes += (int64_t)staticPairs.size();
      for (HighsInt p : staticPairs) pushPair(p);
      size_t touchedSeen = touched.size();
      for (size_t ti = 0; ti < touchedSeen; ++ti)
        pushColPairs(touched[ti], HighsInt{-1});
      while (!pairHeap.empty()) {
        std::pop_heap(pairHeap.begin(), pairHeap.end(),
                      std::greater<HighsInt>());
        const HighsInt p = pairHeap.back();
        pairHeap.pop_back();
        if (!applyPairRules(cpairs[p])) return false;
        // columns newly overlaid by this pair enter the same sweep, but only
        // with their pairs that the ascending scan has not passed yet
        for (; touchedSeen < touched.size(); ++touchedSeen)
          pushColPairs(touched[touchedSeen], p);
      }
      // row pairs: only the "row cannot bind -> dual zero" direction is
      // cheap to evaluate here; skip it (the main fixpoint pass covers it).
    }
    return true;
  };

  // Save the overlay of a finished probe so it can be intersected with the
  // other side's probe.
  std::vector<std::pair<HighsInt, std::pair<double, double>>> sideBounds;
  auto snapshotOverlay = [&]() {
    sideBounds.clear();
    sideBounds.reserve(touched.size());
    for (HighsInt c : touched)
      sideBounds.push_back({c, {probeLb[c], probeUb[c]}});
  };

  // Commit every bound that holds under both assumptions: the union of the
  // two branch feasible sets contains all complementarity-feasible points.
  auto commitIntersection = [&]() -> Result {
    for (const auto& side_entry : sideBounds) {
      const HighsInt c = side_entry.first;
      const auto& bA = side_entry.second;
      if (probeEpoch[c] != epoch) continue;  // not tightened on side B
      if (colDeleted[c]) continue;
      const double newUb = std::max(bA.second, probeUb[c]);
      const double newLb = std::min(bA.first, probeLb[c]);
      const double oldUb = model->col_upper_[c];
      const double oldLb = model->col_lower_[c];
      if (newUb < oldUb - std::max(1000.0 * eps, 1e-3 * std::fabs(oldUb)) ||
          (oldUb == kHighsInf && newUb != kHighsInf)) {
        // Pair-safe guard: skip a bound that would resolve a pair by pinning
        // a member at its resolving level -- 0 for duals and lower-side
        // members with bound_val 0, the reference bound in general (see the
        // note at the top of this function).
        auto pin = ubPinLevel.find(c);
        if (oldUb != kHighsInf &&
            pin != ubPinLevel.end() && newUb <= pin->second + eps &&
            model->col_lower_[c] >= pin->second - eps) {
          ++numPairSafeSkips;
          continue;  // historic flow: a declined pin skips the whole column
        }
        HPRESOLVE_CHECKED_CALL(changeColUpper(c, newUb));
        markProbeDirty(c);
        ++numCommits;
      }
      if (newLb > oldLb + std::max(1000.0 * eps, 1e-3 * std::fabs(oldLb)) ||
          (oldLb == -kHighsInf && newLb != -kHighsInf)) {
        // Mirror guard for the lb direction: raising an upper-side member's
        // lower bound onto its reference bound resolves that pair the same
        // way (unreachable before bound-aware pairs existed).
        auto pin = lbPinLevel.find(c);
        if (oldLb != -kHighsInf &&
            pin != lbPinLevel.end() && newLb >= pin->second - eps &&
            model->col_upper_[c] <= pin->second + eps) {
          ++numPairSafeSkips;
          continue;
        }
        HPRESOLVE_CHECKED_CALL(changeColLower(c, newLb));
        markProbeDirty(c);
        ++numCommits;
      }
    }
    return Result::kOk;
  };

  // Productivity budget: track a fruitless streak (probed pairs since the
  // last commit) and stop once it exceeds a generous cap.  Truncating probing
  // is always sound -- it only forgoes optional tightenings -- and productive
  // instances reset the streak on every commit, so they are never truncated.
  // (rationale + measurements: docs/internal/misc.md)
  constexpr int64_t kMaxFruitlessPairs = 2000;

  // Shared two-sided probe skeleton of the column-pair and row-pair loops
  // below.  Side A (dual = 0) and the side-B-infeasible commit are identical
  // for both pair kinds; the side-B assumption (probeSideB) and the
  // side-A-infeasible commit (commitSideA) are supplied by the caller.
  auto probePairAndCommit =
      [&](HighsInt lam_col, const std::function<bool()>& probeSideB,
          const std::function<Result()>& commitSideA) -> Result {
    // side A: dual = 0
    const bool feasA =
        probe(lam_col, model->col_lower_[lam_col], 0.0, -1, 0.0);
    if (feasA) snapshotOverlay();
    // side B: the pair's own reference-side assumption
    const bool feasB = probeSideB();

    if (!feasA && !feasB) return Result::kPrimalInfeasible;
    if (!feasA) {
      HPRESOLVE_CHECKED_CALL(commitSideA());
      ++numCommits;
    } else if (!feasB) {
      HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
      markProbeDirty(lam_col);
      ++numCommits;
    } else {
      HPRESOLVE_CHECKED_CALL(commitIntersection());
    }
    return Result::kOk;
  };

  // ---- column pairs ----
  int64_t fruitlessPairs = 0;
  for (size_t k = 0; k < model->bilevel_.pairs.size(); ++k) {
    if (nzBudget <= 0 || unproductive()) break;
    const auto& cpair = model->bilevel_.pairs[k];
    const HighsInt s_col = cpair.first;
    const HighsInt lam_col = cpair.second;
    if (colDeleted[s_col] || colDeleted[lam_col]) continue;
    if (complPrimalSideResolved(cpair) || complSideFixedAtZero(lam_col))
      continue;
    const HighsInt commitsBefore = numCommits;
    // The s-side assumption pins the column AT the pair's reference bound:
    // (bv, col_upper) for an upper-side pair, (col_lower, bv) otherwise --
    // the historic (col_lower, 0) for bound_val == 0.
    const double bv = cpair.bound_val;
    const double sPinLb = cpair.at_upper ? bv : model->col_lower_[s_col];
    const double sPinUb = cpair.at_upper ? model->col_upper_[s_col] : bv;

    HPRESOLVE_CHECKED_CALL(probePairAndCommit(
        lam_col,
        // side B: s side pinned at its reference bound
        [&]() { return probe(s_col, sPinLb, sPinUb, -1, 0.0); },
        // side A infeasible: the s side must sit at its reference bound
        [&]() {
          markProbeDirty(s_col);
          return cpair.at_upper ? changeColLower(s_col, bv)
                                : changeColUpper(s_col, bv);
        }));
    if (numCommits > commitsBefore)
      fruitlessPairs = 0;
    else if (++fruitlessPairs > kMaxFruitlessPairs)
      break;
  }

  // ---- row pairs ----
  fruitlessPairs = 0;
  for (size_t k = 0; k < model->bilevel_.row_pairs.size(); ++k) {
    if (nzBudget <= 0 || unproductive()) break;
    const auto& rpair = model->bilevel_.row_pairs[k];
    const HighsInt row = rpair.first;
    const HighsInt lam_col = rpair.second;
    if (rowDeleted[row] || colDeleted[lam_col]) continue;
    if (complSideFixedAtZero(lam_col)) continue;
    const HighsInt commitsBefore = numCommits;

    // The active side to probe is the pair's own reference side; its bound
    // is read live (see the fixpoint pass).  Finiteness is validation only.
    const double pinnedVal = rpair.at_upper ? model->row_upper_[row]
                                            : model->row_lower_[row];
    if (pinnedVal <= -kHighsInf || pinnedVal >= kHighsInf) continue;
    // Already pinned at this pair's side: resolved, nothing to probe (the
    // per-pair form of the historic isEquation skip).
    if (rpair.at_upper ? model->row_lower_[row] >= pinnedVal - eps
                       : model->row_upper_[row] <= pinnedVal + eps)
      continue;

    HPRESOLVE_CHECKED_CALL(probePairAndCommit(
        lam_col,
        // side B: row active
        [&]() { return probe(-1, 0.0, 0.0, row, pinnedVal); },
        // side A infeasible: the dual cannot vanish, so the row must bind at
        // the pair's side
        [&]() {
          pinRowActive(row, pinnedVal, rpair.at_upper);
          return Result::kOk;
        }));
    if (numCommits > commitsBefore)
      fruitlessPairs = 0;
    else if (++fruitlessPairs > kMaxFruitlessPairs)
      break;
  }

  if (numPairSafeSkips)
    highsLogDev(options->log_options, HighsLogType::kInfo,
                "Complementarity probing declined %d pair-resolving "
                "fixings (pair-safe)\n", (int)numPairSafeSkips);
  return Result::kOk;
}

bool HPresolve::treeStopped() const {
  return mipsolver != nullptr && mipsolver->tree_stop != nullptr &&
         mipsolver->tree_stop->load(std::memory_order_relaxed);
}

HPresolve::Result HPresolve::checkLoopTimeLimit(size_t iteration,
                                                size_t interval,
                                                const char* loop) {
  assert(interval > 0 && (interval & (interval - 1)) == 0);
  if ((iteration & (interval - 1)) != 0) return Result::kOk;
  if (checkTimeLimit() == Result::kOk) return Result::kOk;
  highsLogDev(options->log_options, HighsLogType::kInfo,
              "Presolve stopped at the time limit in %s\n", loop);
  return Result::kStopped;
}

void HPresolve::ensureSdTplVetoIndex() {
  // Lazy build (first merge candidate OR first transformColumn): index the
  // ORIGINAL template forms (base + every link's expr/expr2) per original
  // column, and the multiplier columns per link.  The veto mirrors EXACTLY
  // the conditions remapSdTemplate's rescue paths verify (transformForm's
  // pair rewrite and the item-3 link merge), so veto and rescue always
  // agree.
  if (sdTplVetoBuilt) return;
  sdTplVetoBuilt = true;
  sdTplVetoActive = false;
  const HighsLp* orig = mipsolver ? mipsolver->orig_model_ : nullptr;
  if (orig != nullptr) {
    const HighsLp::SdTemplate& t = orig->bilevel_.sd_template;
    // PROTECTION POLICY, a cost decision and not a gate: the veto forgoes
    // reductions and buys only remappability, so it is spent only where
    // the template's stored boxes already prove the block derivable
    // (sdTemplateCoveredOnStoredBoxes).  An unprotected template is still
    // installed, and still reaches the root whenever presolve happens to
    // leave it mappable (6 of the 45 such espresso templates got a root
    // block that way).
    if (t.aggregate_root && !t.links.empty() &&
        sdTemplateCoveredOnStoredBoxes(t)) {
      sdTplVetoActive = true;
      HighsInt form = 0;
      // The original template's forms are built from model rows, so their
      // double-double link coefficients are doubles.
      auto addForm = [&](const std::vector<HighsInt>& idx,
                         const std::vector<HighsCDouble>& val) {
        for (size_t k = 0; k < idx.size(); ++k)
          if (double(val[k]) != 0.0)
            sdTplCoef[idx[k]][form] += double(val[k]);
        ++form;
      };
      addForm(t.base_index, std::vector<HighsCDouble>(t.base_value.begin(),
                                                      t.base_value.end()));
      for (size_t li = 0; li < t.links.size(); ++li) {
        addForm(t.links[li].expr_index, t.links[li].expr_value);
        addForm(t.links[li].expr2_index, t.links[li].expr2_value);
        sdTplUcolLink.emplace(t.links[li].u_col, (HighsInt)li);
      }
    }
  }
}

bool HPresolve::sdTemplateVetoesMerge(
    const HighsPostsolveStack& postsolve_stack, HighsInt col,
    HighsInt duplicateCol, double colScale) {
  ensureSdTplVetoIndex();
  if (!sdTplVetoActive) return false;
  const HighsInt oc = postsolve_stack.getOrigColIndex(col);
  const HighsInt od = postsolve_stack.getOrigColIndex(duplicateCol);
  auto ic = sdTplCoef.find(oc);
  auto id = sdTplCoef.find(od);
  const bool c_u = sdTplUcolLink.count(oc) > 0;
  const bool d_u = sdTplUcolLink.count(od) > 0;
  const bool c_sup = ic != sdTplCoef.end() || c_u;
  const bool d_sup = id != sdTplCoef.end() || d_u;
  if (!c_sup && !d_sup) return false;  // pair foreign to the template
  // b == colScale * a exactly: the remap composes the merged forms only on
  // exact proportionality, so a merge it cannot use is vetoed here.
  auto exactlyScaled = [colScale](double a, double b) {
    HighsCDouble d = HighsCDouble(a) * colScale - b;
    d.renormalize();
    return double(d) == 0.0;
  };
  // CHAIN rule: the pairwise rewrite captures the merged variable's own
  // recovery at merge time; a SECOND merge on the surviving slot poisons
  // that capture (dup-chained-merge), and no pairwise identity rescues a
  // chain -- veto.
  if (sdTplMergedSurvivor.count(oc) || sdTplMergedSurvivor.count(od)) {
    return true;
  }
  // PRE-MERGE TRANSFORM rule (review finding C1): a member that a
  // transformColumn already scaled/shifted makes the pair unrescuable --
  // the rewrite's captured merged variable would live in transformed
  // space while the substitution uses original-space coefficients.
  // Mirrors the map builder's z_ok invalidation exactly.
  if (sdTplTransformedCol.count(oc) || sdTplTransformedCol.count(od)) {
    return true;
  }
  // FORM proportionality: every form containing either member must contain
  // both with  c_od == colScale * c_oc  exactly (as the rewrite checks it;
  // an absent member counts as coefficient 0 and fails against a nonzero
  // partner).
  {
    auto coefOf = [&](decltype(ic) it, HighsInt f) -> double {
      if (it == sdTplCoef.end()) return 0.0;
      auto fit = it->second.find(f);
      return fit == it->second.end() ? 0.0 : fit->second;
    };
    std::set<HighsInt> forms;
    if (ic != sdTplCoef.end())
      for (const auto& t : ic->second) forms.insert(t.first);
    if (id != sdTplCoef.end())
      for (const auto& t : id->second) forms.insert(t.first);
    for (HighsInt f : forms) {
      const double a = coefOf(ic, f);
      const double b = coefOf(id, f);
      if (!exactlyScaled(a, b)) {
        return true;
      }
    }
  }
  // MULTIPLIER columns: a lambda merged with a non-lambda is unrecoverable
  // (the pair rewrite works on forms, not on the multiplier slot); two
  // lambdas merge into one link only when the links' expr forms close the
  // item-3 algebra  C_od-link == colScale * C_oc-link.
  if (c_u != d_u) {
    return true;
  }
  if (c_u && d_u) {
    const HighsLp::SdTemplate& t =
        mipsolver->orig_model_->bilevel_.sd_template;
    const HighsLp::SdLink& lp_ = t.links[sdTplUcolLink[oc]];
    const HighsLp::SdLink& lq_ = t.links[sdTplUcolLink[od]];
    std::map<HighsInt, double> r1, r2;
    for (size_t k = 0; k < lp_.expr_index.size(); ++k)
      r1[lp_.expr_index[k]] += double(lp_.expr_value[k]);
    for (size_t k = 0; k < lq_.expr_index.size(); ++k)
      r2[lq_.expr_index[k]] += double(lq_.expr_value[k]);
    bool prop = true;
    for (const auto& kv1 : r1) {
      const HighsInt c = kv1.first;
      const double a1 = kv1.second;
      auto it2 = r2.find(c);
      const double a2 = it2 == r2.end() ? 0.0 : it2->second;
      if (!exactlyScaled(a1, a2)) {
        prop = false;
        break;
      }
    }
    if (prop)
      for (const auto& kv2 : r2) {
        const HighsInt c = kv2.first;
        const double a2 = kv2.second;
        if (r1.count(c)) continue;
        if (a2 != 0.0) {
          prop = false;
          break;
        }
      }
    if (!prop) {
      return true;
    }
  }
  // Allowed: the rescue paths can handle it.  Remember the SURVIVOR so a
  // later chain-forming merge on this slot is vetoed.  (Conservative if the
  // postsolve record ends up not being pushed -- vetoing more is sound.)
  sdTplMergedSurvivor.insert(oc);
  return false;
}

}  // namespace presolve
