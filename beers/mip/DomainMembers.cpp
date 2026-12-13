/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsDomain written for Beers: complementarity propagation and
// its pair adjacency, row-bound changes, the clearing of the propagation
// queues, the two-sided row scan and the anchored scans of long rows of
// propagation, and the infeasibility test of an upper-bound change.  The
// forked beers/forked/mip/HighsDomain.cpp keeps the upstream members.
#include <algorithm>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <queue>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/data/env_flag.hpp"
#include "beers/mip/PropagationPreTests.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsCutSafety.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolverData.h"

using namespace beers::mip;

void HighsDomain::clearPropagationQueues() {
  for (HighsInt row : propagateinds_) propagateflags_[row] = 0;
  propagateinds_.clear();
  for (auto& cutpoolprop : cutpoolpropagation) {
    for (HighsInt cut : cutpoolprop.propagatecutinds_)
      cutpoolprop.propagatecutflags_[cut] &= 2;
    cutpoolprop.propagatecutinds_.clear();
  }
  for (auto& conflictprop : conflictPoolPropagation) {
    for (HighsInt conflict : conflictprop.propagateConflictInds_)
      conflictprop.conflictFlag_[conflict] &= (3 | 8);
    conflictprop.propagateConflictInds_.clear();
  }
}

double HighsDomain::doChangeRowBound(const HighsDomainChange& boundchg,
                                     bool complmarks) {
  // boundchg.column is a row index here.  Row-bound tightenings do not alter
  // column activities; they constrain the row and are flushed to the LP (and,
  // once wired, drive row -> column propagation).  We only record the change
  // and mark the row for flushing.
  const HighsInt row = boundchg.column;
  double oldbound;
  if (boundchg.boundtype == HighsBoundType::kLower) {
    oldbound = row_lower_[row];
    row_lower_[row] = boundchg.boundval;
  } else {
    oldbound = row_upper_[row];
    row_upper_[row] = boundchg.boundval;
  }
  if (oldbound != boundchg.boundval) {
    if (!changedrowsflags_[row]) {
      changedrowsflags_[row] = 1;
      changedrows_.push_back(row);
    }
    // A tightened row bound must be propagated to re-derive implied column
    // bounds.  Row activities are unchanged, so markPropagate's activity-based
    // heuristic may decline to queue it; force it onto the propagation queue.
    if (!propagateflags_[row]) {
      propagateflags_[row] = 1;
      propagateinds_.push_back(row);
    }
    if (complmarks) complMarkRowPairsForRow(row);
  }
  return oldbound;
}

void HighsDomain::complEnsureAdjacency() {
  const auto& pairs = mipsolver->model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver->model_->bilevel_.row_pairs;
  const HighsInt numCol = mipsolver->numCol();
  const HighsInt numRow = mipsolver->numRow();
  if (complAdj_ && complAdj_->pairs_data == (const void*)pairs.data() &&
      complAdj_->num_pairs == pairs.size() && complAdj_->num_col == numCol &&
      complAdj_->rp_data == (const void*)row_pairs.data() &&
      complAdj_->num_row_pairs == row_pairs.size() &&
      complAdj_->num_row == numRow)
    return;

  // (Re)build: pair data or column space changed under this domain (fresh
  // domain, presolve/restart remap).  The stale dirty state describes the
  // old pair vector, so discard it and force a full rescan.
  auto adj = std::make_shared<ComplPairAdjacency>();
  adj->pairs_data = (const void*)pairs.data();
  adj->num_pairs = pairs.size();
  adj->num_col = numCol;
  adj->colStart.assign(numCol + 1, 0);
  auto validCol = [&](HighsInt c) { return c >= 0 && c < numCol; };
  for (const auto& pair : pairs) {
    if (validCol(pair.first)) ++adj->colStart[pair.first + 1];
    if (validCol(pair.second)) ++adj->colStart[pair.second + 1];
  }
  for (HighsInt c = 0; c < numCol; ++c)
    adj->colStart[c + 1] += adj->colStart[c];
  adj->colEntry.resize(adj->colStart[numCol]);
  std::vector<HighsInt> fill(adj->colStart.begin(), adj->colStart.end() - 1);
  for (size_t k = 0; k < pairs.size(); ++k) {
    if (validCol(pairs[k].first))
      adj->colEntry[fill[pairs[k].first]++] = (HighsInt)k;
    if (validCol(pairs[k].second))
      adj->colEntry[fill[pairs[k].second]++] = (HighsInt)k;
  }
  // Row pairs: row -> pairs, lam -> pairs, and which columns touch a row
  // that has a pair (so complMarkRowPairsForCol can skip the column walk for
  // the vast majority of columns).
  adj->rp_data = (const void*)row_pairs.data();
  adj->num_row_pairs = row_pairs.size();
  adj->num_row = numRow;
  adj->rowStart.assign(numRow + 1, 0);
  adj->lamStart.assign(numCol + 1, 0);
  adj->colTouchesRowPair.assign(numCol, 0);
  auto validRow = [&](HighsInt r) { return r >= 0 && r < numRow; };
  for (const auto& rp : row_pairs) {
    if (validRow(rp.first)) ++adj->rowStart[rp.first + 1];
    if (validCol(rp.second)) ++adj->lamStart[rp.second + 1];
  }
  for (HighsInt r = 0; r < numRow; ++r) adj->rowStart[r + 1] += adj->rowStart[r];
  for (HighsInt c = 0; c < numCol; ++c) adj->lamStart[c + 1] += adj->lamStart[c];
  adj->rowEntry.resize(adj->rowStart[numRow]);
  adj->lamEntry.resize(adj->lamStart[numCol]);
  {
    std::vector<HighsInt> rfill(adj->rowStart.begin(), adj->rowStart.end() - 1);
    std::vector<HighsInt> lfill(adj->lamStart.begin(), adj->lamStart.end() - 1);
    for (size_t k = 0; k < row_pairs.size(); ++k) {
      if (validRow(row_pairs[k].first))
        adj->rowEntry[rfill[row_pairs[k].first]++] = (HighsInt)k;
      if (validCol(row_pairs[k].second))
        adj->lamEntry[lfill[row_pairs[k].second]++] = (HighsInt)k;
    }
  }
  if (!row_pairs.empty()) {
    const auto& ARstart = mipsolver->mipdata_->ARstart_;
    const auto& ARindex = mipsolver->mipdata_->ARindex_;
    if ((HighsInt)ARstart.size() >= numRow + 1) {
      for (HighsInt r = 0; r < numRow; ++r) {
        if (adj->rowStart[r] == adj->rowStart[r + 1]) continue;
        for (HighsInt k = ARstart[r]; k < ARstart[r + 1]; ++k)
          if (validCol(ARindex[k])) adj->colTouchesRowPair[ARindex[k]] = 1;
      }
    } else {
      // No row-wise matrix yet: be conservative, every column may touch a
      // paired row (the marking then walks the column's rows itself).
      std::fill(adj->colTouchesRowPair.begin(), adj->colTouchesRowPair.end(), 1);
    }
  }
  if (!row_pairs.empty()) {
    const HighsLp* mip = mipsolver->model_;
    const auto& Astart = mip->a_matrix_.start_;
    const auto& Aindex = mip->a_matrix_.index_;
    adj->markStart.assign(numCol + 1, 0);
    auto rowPairs = [&](HighsInt row) {
      return validRow(row) ? adj->rowStart[row + 1] - adj->rowStart[row] : 0;
    };
    for (HighsInt c = 0; c < numCol; ++c) {
      HighsInt n = adj->lamStart[c + 1] - adj->lamStart[c];
      if (adj->colTouchesRowPair[c])
        for (HighsInt k = Astart[c]; k < Astart[c + 1]; ++k)
          n += rowPairs(Aindex[k]);
      adj->markStart[c + 1] = adj->markStart[c] + n;
    }
    adj->markEntry.resize(adj->markStart[numCol]);
    for (HighsInt c = 0; c < numCol; ++c) {
      HighsInt pos = adj->markStart[c];
      for (HighsInt i = adj->lamStart[c]; i < adj->lamStart[c + 1]; ++i)
        adj->markEntry[pos++] = adj->lamEntry[i];
      if (!adj->colTouchesRowPair[c]) continue;
      for (HighsInt k = Astart[c]; k < Astart[c + 1]; ++k) {
        const HighsInt row = Aindex[k];
        if (!validRow(row)) continue;
        for (HighsInt i = adj->rowStart[row]; i < adj->rowStart[row + 1]; ++i)
          adj->markEntry[pos++] = adj->rowEntry[i];
      }
    }
  }
  complAdj_ = std::move(adj);
  complPairDirty_.assign(pairs.size(), 0);
  complDirtyPairs_.clear();
  complInpassHeap_.clear();
  complCursor_ = -1;
  complFullScan_ = true;
  complRowPairDirty_.assign(row_pairs.size(), 0);
  complDirtyRowPairs_.clear();
  complRowInpassHeap_.clear();
  complRowCursor_ = -1;
  complRowFullScan_ = true;
  complMarksLivePos_ = (HighsInt)domchgstack_.size();
}

void HighsDomain::complMarkRowPairsForCol(HighsInt col) {
  if (!complAdj_ || complAdj_->num_row_pairs == 0) return;
  const ComplPairAdjacency& adj = *complAdj_;
  if (col < 0 || col >= adj.num_col) return;
  // the lam pairs of col, then the pairs of every row of col (markEntry)
  for (HighsInt i = adj.markStart[col]; i < adj.markStart[col + 1]; ++i)
    complMarkRowPair(adj.markEntry[i]);
}

void HighsDomain::complMarkRowPairsForRow(HighsInt row) {
  if (!complAdj_ || complAdj_->num_row_pairs == 0) return;
  const ComplPairAdjacency& adj = *complAdj_;
  if (row < 0 || row >= adj.num_row) return;
  for (HighsInt i = adj.rowStart[row]; i < adj.rowStart[row + 1]; ++i)
    complMarkRowPair(adj.rowEntry[i]);
}

bool HighsDomain::propagateComplementarity() {
  const auto& pairs = mipsolver->model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver->model_->bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) return false;
  if (infeasible_) return false;
  // This call may clear dirty flags (and marks the changes it makes during
  // its sweep, which it may consume again): from here on only entries pushed
  // after it returns are known to have their marks set.
  struct MarksLiveOnExit {
    HighsDomain& d;
    ~MarksLiveOnExit() {
      d.complMarksLivePos_ = (HighsInt)d.domchgstack_.size();
    }
  } marks_live_on_exit{*this};

  // Node-level analogue of HPresolve::complementarityBoundTighten, using the
  // domain's own (node-local) bounds and incrementally maintained row
  // activities as certificates.  Sound in any (sub)domain: the deductions
  // only claim validity relative to this domain's bounds.  If both sides are
  // provably positive, changeBound detects the bound crossing and marks the
  // domain infeasible, pruning the node.
  // Deduction classes, the bit mask of the option bilevel_compl_propagation:
  // 1 = column pairs, 2 = row residual nonbinding -> dual zero,
  // 4 = dual positive -> pin row active.
  // Default 5 (1+4).  With the scale-aware trigger margins below every
  // PAIRWISE combination (masks 3, 5, 6) is sound; mask 7 (all three) still
  // churns -- the three-way cascade exceeds the pairwise margins -- and is
  // not recommended. (mask history + measurements: docs/propagation_hardening.md)
  const int prop_mask = (int)mipsolver->options_mip_->bilevel_compl_propagation;
  if (prop_mask == 0) return false;

  static const bool prop_verbose =
      std::getenv("BEERS_COMPL_PROP_VERBOSE") != nullptr;
  // Atomics: this runs concurrently on the private domain copies of the
  // parallel root probe's workers and the tree workers (TSAN-confirmed race
  // as plain statics).
  static std::atomic<size_t> prop_calls{0}, prop_changes{0};
  const size_t my_call =
      1 + prop_calls.fetch_add(1, std::memory_order_relaxed);
  if (prop_verbose && (my_call <= 20 || my_call % 1000 == 0))
    fprintf(stderr, "[compl-prop] calls=%zu changes=%zu stack=%zu infeas=%d\n",
            my_call, prop_changes.load(std::memory_order_relaxed),
            domchgstack_.size(), (int)infeasible_);

  const double feastol = mipsolver->mipdata_->feastol;
  const HighsInt numCol = mipsolver->numCol();
  bool changed = false;

  if (prop_mask & 1) {
    // Dirty-set filtering: a pure visitation filter over the column pairs.
    // The rules below read only the four member bounds; doChangeBound marks
    // every incident pair on any member-bound mutation, and a visited pair's
    // trigger is false afterwards (or re-firing is a changeBound no-op), so
    // skipping clean pairs cannot skip a firing.  Visitation order matches
    // the unfiltered ascending pass exactly (see complMarkColDirty and the
    // sweep below), keeping domchgstack_ bit-identical.
    complEnsureAdjacency();

    auto processPair = [&](HighsInt pairIdx) {
      const auto& pair = pairs[pairIdx];
      const HighsInt s = pair.first;
      const HighsInt lam = pair.second;
      if (s < 0 || s >= numCol || lam < 0 || lam >= numCol) return;
      // The s side is measured as its residual from the pair's reference
      // bound (see ComplementarityPair): residual provably positive
      // means the local domain keeps the column strictly away from that
      // bound; pinning the s side means moving the column's far bound ONTO
      // the reference bound.  bound_val == 0 with lower side reproduces the
      // historic at-zero rules exactly.
      const double bv = pair.bound_val;
      const bool residual_pos = pair.at_upper
                                    ? col_upper_[s] < bv - feastol
                                    : col_lower_[s] > bv + feastol;
      const bool s_unpinned =
          pair.at_upper ? col_lower_[s] < bv : col_upper_[s] > bv;
      if (residual_pos && col_upper_[lam] > 0.0) {
        // s provably away from its reference bound: the dual must be zero.
        if (prop_verbose)
          fprintf(stderr,
                  "[prop-r1] s=%d [%g,%g] bv=%g up=%d -> lam=%d [%g,%g] := 0\n",
                  (int)s, col_lower_[s], col_upper_[s], bv, (int)pair.at_upper,
                  (int)lam, col_lower_[lam], col_upper_[lam]);
        changeBound({0.0, lam, HighsBoundType::kUpper}, Reason::unspecified());
        changed = true;
        prop_changes.fetch_add(1, std::memory_order_relaxed);
      } else if (col_lower_[lam] > feastol && s_unpinned) {
        // dual provably positive: the s side must sit at its reference bound.
        if (prop_verbose)
          fprintf(stderr,
                  "[prop-r2] lam=%d [%g,%g] -> s=%d [%g,%g] pin %s %g up=%d\n",
                  (int)lam, col_lower_[lam], col_upper_[lam], (int)s,
                  col_lower_[s], col_upper_[s],
                  pair.at_upper ? "lb" : "ub", bv, (int)pair.at_upper);
        changeBound({bv, s,
                     pair.at_upper ? HighsBoundType::kLower
                                   : HighsBoundType::kUpper},
                    Reason::unspecified());
        changed = true;
        prop_changes.fetch_add(1, std::memory_order_relaxed);
      }
    };

    if (complFullScan_) {
      // Full pass, identical to the historic loop.  Pre-existing marks are
      // subsumed by the pass; marks generated DURING it (cursor stays -1, so
      // they land on complDirtyPairs_) are consumed as the pass reaches them
      // -- a mark behind the pass position survives for the next call, just
      // as the historic code caught it on its next pass.
      for (HighsInt p : complDirtyPairs_) complPairDirty_[p] = 0;
      complDirtyPairs_.clear();
      const HighsInt numPairs = (HighsInt)pairs.size();
      prop_work_ += numPairs;  // full scan: every pair examined
      prop_pair_work_ += numPairs;
      for (HighsInt k = 0; k < numPairs; ++k) {
        if (infeasible_) return changed;  // keep complFullScan_: rescan later
        complPairDirty_[k] = 0;
        processPair(k);
      }
      complFullScan_ = false;
    } else if (complDirtyPairs_.size() >= pairs.size() / 8) {
      // Dense flag sweep for high dirty fractions (mass-propagation rounds):
      // the heap sweep below costs O(D log D) with cache-hostile sifts and
      // loses to a plain O(#pairs) flag walk once D is a sizable fraction of
      // the pairs (measured 3x slower on eilA101-2's root rounds).  Same
      // visitation semantics: ascending index over flagged pairs; cursor
      // stays -1, so in-sweep marks land on complDirtyPairs_ -- one at an
      // index still ahead keeps its flag until this sweep reaches it (its
      // list entry goes stale), one at or behind the position stays flagged
      // for the next call, exactly like the full scan handles its marks.
      const HighsInt numPairs = (HighsInt)pairs.size();
      prop_work_ += numPairs;  // flag sweep: every pair's flag examined
      prop_pair_work_ += numPairs;
      for (HighsInt k = 0; k < numPairs; ++k) {
        if (!complPairDirty_[k]) continue;
        // On infeasibility everything still flagged is already on the list
        // (pre-sweep entries and in-sweep marks alike), so just stop.
        if (infeasible_) return changed;
        complPairDirty_[k] = 0;
        processPair(k);
      }
      // Compact: drop entries whose flag was consumed by this sweep.
      complDirtyPairs_.erase(
          std::remove_if(complDirtyPairs_.begin(), complDirtyPairs_.end(),
                         [&](HighsInt p) { return !complPairDirty_[p]; }),
          complDirtyPairs_.end());
    } else {
      // Incremental sweep in ascending pair index.  Marks made during the
      // sweep with index > cursor join it via the min-heap (the historic
      // pass would still reach them); marks at or behind the cursor wait on
      // complDirtyPairs_ for the next call (the historic pass had already
      // passed them, catching them one propagate round later).
      std::vector<HighsInt>& work = complInpassHeap_;  // empty between calls
      assert(work.empty());
      work.swap(complDirtyPairs_);
      prop_work_ += (int64_t)work.size();  // dirty pass: listed pairs only
      prop_pair_work_ += (int64_t)work.size();
      std::make_heap(work.begin(), work.end(), std::greater<HighsInt>());
      while (!work.empty()) {
        if (infeasible_) {
          // Salvage: everything still flagged stays queued for later calls.
          complDirtyPairs_.insert(complDirtyPairs_.end(), work.begin(),
                                  work.end());
          work.clear();
          complCursor_ = -1;
          return changed;
        }
        std::pop_heap(work.begin(), work.end(), std::greater<HighsInt>());
        const HighsInt k = work.back();
        work.pop_back();
        if (!complPairDirty_[k]) continue;  // duplicate entry
        complPairDirty_[k] = 0;
        complCursor_ = k;
        processPair(k);
        complCursor_ = -1;
      }
    }
  }

  // Row pairs (2026-09-15): dirty-set filtered like the column pairs.  A row
  // pair's rules read the row's activity bounds, lam's bounds and the row's
  // own bounds; doChangeBound marks the pairs of every row a changed column
  // appears in plus the pairs where the column is lam, doChangeRowBound marks
  // the row's pairs, so a clean pair's trigger cannot have become true.
  // Visitation order matches the historic ascending loop (same cursor /
  // heap scheme as above).  BEERS_COMPL_ROWDIRTY_CHECK=1 re-runs the full scan
  // after the filtered pass and reports any firing the filter missed.
  if ((prop_mask & 6) && !row_pairs.empty()) {
    static const bool rowdirty_check =
        std::getenv("BEERS_COMPL_ROWDIRTY_CHECK") != nullptr;
    complEnsureAdjacency();
    size_t row_fires = 0;
    auto processRowPair = [&](HighsInt k) {
      const auto& pair = row_pairs[k];

    if (infeasible_) return;
    const HighsInt row = pair.first;
    const HighsInt lam = pair.second;
    if (row < 0 || row >= (HighsInt)row_upper_.size() || lam < 0 ||
        lam >= numCol)
      return;
    // The pair's stored side replaces the bound-structure reading (<= ->
    // upper, >= -> lower, ranged skipped): residual = at_upper ? bv -
    // activity : activity - bv.  The reference bound bv is this domain's own
    // row bound on that side, the bound its activities and row propagation
    // are measured against.  The stored pair.bound_val equals it only while
    // the model is at rest; inside presolve the member row is rewritten
    // (fixed-column shifts, substitutions, scaling) and bound_val keeps its
    // registration value, so probing and enumeration would test the
    // residual against a bound the row no longer has.  Assumption: a row
    // carries one pair (the pipeline drops ranged rows), so a row-active pin
    // moves only the side opposite to the one read here.  A row with pairs on
    // both sides would read the other pair's pin as its reference bound
    // after that pin; its pair would then look resolved and lose a
    // deduction, which weakens propagation but is not unsound.
    const double bv = pair.at_upper ? row_upper_[row] : row_lower_[row];
    if (bv == kHighsInf || bv == -kHighsInf) return;
    // Resolved when the node has pinned the row active AT this pair's
    // reference bound (the opposite-side bound moved to bv) -- the per-pair
    // form of the "node interval collapsed" test, which they coincide with
    // while rows are one-sided.
    if (pair.at_upper ? row_lower_[row] >= bv - feastol
                      : row_upper_[row] <= bv + feastol)
      return;
    const double s_sign = pair.at_upper ? 1.0 : -1.0;

    // Residual provably positive (the row can never bind under the current
    // bounds): the dual must be zero.  CONTRACT: the certificate margin is
    // scale-aware -- activity bounds accumulate tolerance-level errors
    // amplified by the row coefficients, and a bare feastol margin chains
    // with the column-pair deduction into excluding every eps-complementary
    // optimum; require the margin to dominate 10x the row inf-norm times
    // feastol.  The inf-norm reuses the precomputed maxAbsRowCoef (same
    // value by construction; no per-call row rescan), keeping the
    // max(1.0, .) floor. (incident + measurements: docs/propagation_hardening.md)
    const auto& maxAbsRowCoef = mipsolver->mipdata_->maxAbsRowCoef;
    const double row_scale = row < (HighsInt)maxAbsRowCoef.size()
                                 ? std::max(1.0, maxAbsRowCoef[row])
                                 : 1.0;

    // Dynamism guard (propagation_hardening.md item 4): the margin above
    // scales with the row's LARGEST coefficient, but a row that mixes a
    // huge and a tiny coefficient (the shape of a big-M row) can still lose
    // precision when its activity is summed, independent of how generous
    // that margin is.  Refuse the certificate on such rows rather than trust
    // it. Uses the precomputed min/max (no row rescan).
    constexpr double max_dynamism = 1e8;
    const auto& minAbsRowCoef = mipsolver->mipdata_->minAbsRowCoef;
    if (row < (HighsInt)minAbsRowCoef.size() && minAbsRowCoef[row] > 0.0 &&
        maxAbsRowCoef[row] > minAbsRowCoef[row] * max_dynamism)
      return;

    const double margin = feastol * std::max(1.0, 10.0 * row_scale);
    const bool nonbinding = s_sign > 0
                                ? getMaxActivity(row) < bv - margin
                                : getMinActivity(row) > bv + margin;
    if (nonbinding) {
      if ((prop_mask & 2) && col_upper_[lam] > 0.0) {
        changeBound({0.0, lam, HighsBoundType::kUpper}, Reason::unspecified());
        changed = true;
        ++row_fires;
      }
      return;
    }

    // Dual provably positive: the row must bind; pin it active exactly like
    // the primal-tight child of row-active branching.  CONTRACT: the trigger
    // margin is scale-aware like the nonbinding certificate above (a
    // bare-feastol trigger re-created the no-incumbent cascade); the pair's
    // own row bounds the dual column's inf-norm, so reuse row_scale rather
    // than rescanning rows.
    // (incident + perf measurements: docs/propagation_hardening.md)
    const double lam_scale = row_scale;
    if ((prop_mask & 4) &&
        col_lower_[lam] > feastol * std::max(1.0, 10.0 * lam_scale)) {
      const HighsDomainChange rowChg =
          s_sign > 0
              ? HighsDomainChange{bv, row, HighsBoundType::kLower, true}
              : HighsDomainChange{bv, row, HighsBoundType::kUpper, true};
      changeBound(rowChg, Reason::unspecified());
      changed = true;
        ++row_fires;
    }
      };
    const HighsInt numRowPairs = (HighsInt)row_pairs.size();
    if (complRowFullScan_) {
      for (HighsInt p : complDirtyRowPairs_) complRowPairDirty_[p] = 0;
      complDirtyRowPairs_.clear();
      prop_work_ += numRowPairs;
      prop_pair_work_ += numRowPairs;
      for (HighsInt k = 0; k < numRowPairs; ++k) {
        if (infeasible_) return changed;  // keep complRowFullScan_
        complRowPairDirty_[k] = 0;
        processRowPair(k);
      }
      complRowFullScan_ = false;
    } else if (complDirtyRowPairs_.size() >= (size_t)numRowPairs / 8) {
      prop_work_ += numRowPairs;
      prop_pair_work_ += numRowPairs;
      for (HighsInt k = 0; k < numRowPairs; ++k) {
        if (!complRowPairDirty_[k]) continue;
        if (infeasible_) return changed;
        complRowPairDirty_[k] = 0;
        processRowPair(k);
      }
      complDirtyRowPairs_.erase(
          std::remove_if(complDirtyRowPairs_.begin(), complDirtyRowPairs_.end(),
                         [&](HighsInt p) { return !complRowPairDirty_[p]; }),
          complDirtyRowPairs_.end());
    } else {
      std::vector<HighsInt>& work = complRowInpassHeap_;
      assert(work.empty());
      work.swap(complDirtyRowPairs_);
      prop_work_ += (int64_t)work.size();
      prop_pair_work_ += (int64_t)work.size();
      std::make_heap(work.begin(), work.end(), std::greater<HighsInt>());
      while (!work.empty()) {
        if (infeasible_) {
          complDirtyRowPairs_.insert(complDirtyRowPairs_.end(), work.begin(),
                                     work.end());
          work.clear();
          complRowCursor_ = -1;
          return changed;
        }
        std::pop_heap(work.begin(), work.end(), std::greater<HighsInt>());
        const HighsInt k = work.back();
        work.pop_back();
        if (!complRowPairDirty_[k]) continue;
        complRowPairDirty_[k] = 0;
        complRowCursor_ = k;
        processRowPair(k);
        complRowCursor_ = -1;
      }
    }
    if (rowdirty_check && !infeasible_) {
      // Verification: the filter claims every pair with a true trigger was
      // visited.  Re-run the unfiltered scan; any firing now is a miss.
      const size_t fires_before = row_fires;
      for (HighsInt k = 0; k < numRowPairs && !infeasible_; ++k)
        processRowPair(k);
      static std::atomic<size_t> missed{0}, checks{0};
      checks.fetch_add(1, std::memory_order_relaxed);
      if (row_fires > fires_before) {
        const size_t m = missed.fetch_add(row_fires - fires_before,
                                          std::memory_order_relaxed) +
                         (row_fires - fires_before);
        fprintf(stderr,
                "[rowdirty-check] MISSED %zu row-pair firing(s) (total %zu "
                "over %zu checks)\n",
                row_fires - fires_before, m,
                checks.load(std::memory_order_relaxed));
      }
    }
  }

  return changed;
}

void HighsDomain::debugCheckStoredConflict(
    const HighsDomainChange* entries, HighsInt len,
    HighsInt numUnweakenedLeading) const {
  mipsolver->mipdata_->debugSolution.checkStoredConflict(entries, len,
                                                        numUnweakenedLeading);
}

// A row whose two sides both propagate is scanned once.  The per-entry code of each side is that of
// propagateRowUpper / propagateRowLower; the sides read the same column
// bounds (deductions are applied after the scan), the capacity threshold is
// the same expression over the same entries in the same order, and the
// lower side's deductions are written behind the upper side's in entry
// order.  The output array, its counts and the threshold are therefore those
// of the two separate calls.  The separate calls remain for the shadow
// instruments (BEERS_PROP_ROW_SKIP_SHADOW, BEERS_PROP_FUSED_CAPACITY_SHADOW),
// which therefore also check this identity.

void HighsDomain::propagateRowBoth(
    const HighsInt* Rindex, const double* Rvalue, HighsInt Rlen, double Rupper,
    const HighsCDouble& minactivity, HighsInt ninfmin, double Rlower,
    const HighsCDouble& maxactivity, HighsInt ninfmax,
    HighsDomainChange* boundchgs, HighsInt& nup, HighsInt& nlo,
    double* capacity) const {
  assert(std::isfinite(double(minactivity)));
  assert(std::isfinite(double(maxactivity)));
  assert(ninfmin <= 1 && ninfmax <= 1);
  const double captol = mipsolver->mipdata_->feastol;
  const double feastol = mipsolver->mipdata_->feastol;
  double cap = -captol;
  assert(propRowSkipMode() == PropRowSkip::kOn);
  const bool skipup = ninfmin == 0;
  const bool skiplo = ninfmax == 0;
  const bool infskipup = ninfmin == 1;
  const bool infskiplo = ninfmax == 1;
  const double upslack = Rupper - double(minactivity);
  const double upmargin =
      kPropRowSkipRel * (std::fabs(Rupper) + std::fabs(double(minactivity)));
  const double loslack = double(maxactivity) - Rlower;
  const double lomargin =
      kPropRowSkipRel * (std::fabs(Rlower) + std::fabs(double(maxactivity)));
  const double skipeps = mipsolver->mipdata_->epsilon;
  HighsDomainChange* lobuf = boundchgs + Rlen;
  HighsInt nu = 0, nl = 0;
  for (HighsInt i = 0; i != Rlen; ++i) {
    const HighsInt col = Rindex[i];
    const double val = Rvalue[i];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (capacity && ub != lb) {
      const double threshold =
          std::fabs(val) *
          boundRange(ub, lb, captol, mipsolver->variableType(col));
      cap = std::max({cap, threshold, captol});
    }
    const bool integral = (skipup || skiplo) && mipsolver->isColIntegral(col);
    // upper side (propagateRowUpper's loop body)
    if (!(skipup && propRowEntryCannotTighten(val, lb, ub, integral, upslack,
                                              upmargin, skipeps))) {
      const HighsCDouble actcontribution = activityContributionMin(val, lb, ub);
      bool take = true;
      HighsCDouble minresact;
      if (ninfmin == 1) {
        if (actcontribution != -kHighsInf ||
            (infskipup && propRowInfEntryCannotTighten(
                              val > 0, Rupper, double(minactivity), val, lb,
                              ub, mipsolver->isColIntegral(col), feastol)))
          take = false;
        else
          minresact = minactivity;
      } else {
        minresact = minactivity - actcontribution;
      }
      if (take) {
        HighsCDouble boundVal = (Rupper - minresact) / val;
        if (!(std::fabs(double(boundVal) * kHighsTiny) > feastol)) {
          bool accept;
          if (val > 0) {
            double bound = adjustedUb(col, boundVal, accept);
            if (accept) boundchgs[nu++] = {bound, col, HighsBoundType::kUpper};
          } else {
            double bound = adjustedLb(col, boundVal, accept);
            if (accept) boundchgs[nu++] = {bound, col, HighsBoundType::kLower};
          }
        }
      }
    }
    // lower side (propagateRowLower's loop body)
    if (!(skiplo && propRowEntryCannotTighten(val, lb, ub, integral, loslack,
                                              lomargin, skipeps))) {
      const HighsCDouble actcontribution = activityContributionMax(val, lb, ub);
      bool take = true;
      HighsCDouble maxresact;
      if (ninfmax == 1) {
        if (actcontribution != kHighsInf ||
            (infskiplo && propRowInfEntryCannotTighten(
                              val < 0, Rlower, double(maxactivity), val, lb,
                              ub, mipsolver->isColIntegral(col), feastol)))
          take = false;
        else
          maxresact = maxactivity;
      } else {
        maxresact = maxactivity - actcontribution;
      }
      if (take) {
        HighsCDouble boundVal = (Rlower - maxresact) / val;
        if (!(std::fabs(double(boundVal) * kHighsTiny) > feastol)) {
          bool accept;
          if (val < 0) {
            double bound = adjustedUb(col, boundVal, accept);
            if (accept) lobuf[nl++] = {bound, col, HighsBoundType::kUpper};
          } else {
            double bound = adjustedLb(col, boundVal, accept);
            if (accept) lobuf[nl++] = {bound, col, HighsBoundType::kLower};
          }
        }
      }
    }
  }
  if (nl > 0 && nu != Rlen) std::copy(lobuf, lobuf + nl, boundchgs + nu);
  nup = nu;
  nlo = nl;
  if (capacity) *capacity = cap;
}

// BEERS_PROP_ROW_ANCHOR_SHADOW: every anchored lookup is compared with a full
// scan of its row (capacity threshold and the single infinite entry of each
// scanned side); counts printed at exit.  The lookup equals the full scan
// only while every bound write since the anchor went through the
// domain-change stack (doChangeBound), which is also what lets an anchor
// survive backtrack() to an empty stack.  Assert-enabled builds always
// check.
namespace {
struct PropRowAnchorShadow {
  bool on = false;
  std::atomic<int64_t> lookups{0}, mismatches{0};
  PropRowAnchorShadow()
      : on(beers::util::beers_env_on("BEERS_PROP_ROW_ANCHOR_SHADOW",
                                            false)) {}
  ~PropRowAnchorShadow() {
    if (!on) return;
    fprintf(stderr,
            "[prop-row-anchor-shadow] lookups %lld mismatches %lld\n",
            (long long)lookups.load(), (long long)mismatches.load());
  }
};
PropRowAnchorShadow& propRowAnchorShadow() {
  static PropRowAnchorShadow shadow;
  return shadow;
}
#ifdef NDEBUG
constexpr bool kAnchorAssert = false;
#else
constexpr bool kAnchorAssert = true;
#endif
}  // namespace

void HighsDomain::anchoredRowShadowCheck(HighsInt row, bool upscan,
                                         bool loscan, double cap,
                                         HighsInt ucol, HighsInt lcol) const {
  const double feastol = mipsolver->mipdata_->feastol;
  const HighsInt start = mipsolver->mipdata_->ARstart_[row];
  const HighsInt end = mipsolver->mipdata_->ARstart_[row + 1];
  double fullcap = -feastol;
  HighsInt nfu = 0, nfl = 0, fu = -1, fl = -1;
  for (HighsInt p = start; p != end; ++p) {
    const HighsInt col = mipsolver->mipdata_->ARindex_[p];
    const double val = mipsolver->mipdata_->ARvalue_[p];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (ub != lb)
      fullcap = std::max(
          {fullcap,
           std::fabs(val) * boundRange(ub, lb, feastol, variableType(col)),
           feastol});
    if (upscan && activityContributionMin(val, lb, ub) == -kHighsInf) {
      ++nfu;
      fu = col;
    }
    if (loscan && activityContributionMax(val, lb, ub) == kHighsInf) {
      ++nfl;
      fl = col;
    }
  }
  const bool same = fullcap == cap && (!upscan || (nfu == 1 && fu == ucol)) &&
                    (!loscan || (nfl == 1 && fl == lcol));
  PropRowAnchorShadow& shadow = propRowAnchorShadow();
  shadow.lookups.fetch_add(1, std::memory_order_relaxed);
  if (!same) shadow.mismatches.fetch_add(1, std::memory_order_relaxed);
  assert(same);
}

// Anchored scans of long model rows: see AnchoredRow in HighsDomain.h.
bool HighsDomain::anchoredRowScan(HighsInt row, bool propRowBoth,
                                  HighsDomainChange* boundchgs,
                                  HighsInt& nup, HighsInt& nlo) {
  const double feastol = mipsolver->mipdata_->feastol;
  const HighsInt minf = activitymininf_[row];
  const HighsInt maxf = activitymaxinf_[row];
  // propagate()'s side conditions; the renormalizations it performs in
  // between do not change the activities' values
  const bool doupper =
      row_upper_[row] != kHighsInf &&
      (maxf != 0 || activitymax_[row] > row_upper_[row] + feastol);
  const bool dolower =
      row_lower_[row] != -kHighsInf &&
      (minf != 0 || activitymin_[row] < row_lower_[row] - feastol);
  if (!doupper && !dolower) return false;
  const bool upscan = doupper && minf <= 1;
  const bool loscan = dolower && maxf <= 1;
  if ((upscan && minf == 0) || (loscan && maxf == 0)) return false;

  if (anchoredRowId_.size() != size_t(mipsolver->numRow())) {
    anchoredRowsClear();
    anchoredRowId_.assign(mipsolver->numRow(), -1);
    const auto& ARstart = mipsolver->mipdata_->ARstart_;
    for (HighsInt i = 0; i != mipsolver->numRow(); ++i)
      if (ARstart[i + 1] - ARstart[i] >= kAnchoredRowMinLen) {
        anchoredRowId_[i] = anchoredRows_.size();
        anchoredRows_.emplace_back();
      }
  }
  if (anchoredRowId_[row] < 0) return false;
  AnchoredRow& a = anchoredRows_[anchoredRowId_[row]];

  double cap;
  HighsInt ucol = -1, lcol = -1;
  double uval = 0.0, lval = 0.0;
  if (!anchoredRowLookup(row, a, upscan, loscan, cap, ucol, uval, lcol,
                         lval)) {
    anchoredRowRebuild(row, a);
    return false;
  }
  // BEERS_PROP_ROW_ANCHOR_SHADOW (and every assert-enabled build): check
  // the lookup against a full scan of the row.
  if (propRowAnchorShadow().on || kAnchorAssert)
    anchoredRowShadowCheck(row, upscan, loscan, cap, ucol, lcol);

  // the renormalizations propagate() performs on this row, in its order
  if (doupper && propRowBoth && minf <= 1) {
    activitymin_[row].renormalize();
    if (!(dolower && maxf <= 1)) activitymin_[row].renormalize();
  } else if (doupper) {
    activitymin_[row].renormalize();
  }
  if (dolower) activitymax_[row].renormalize();

  nup = upscan ? propagateRowUpper(&ucol, &uval, 1, row_upper_[row],
                                   activitymin_[row], minf, boundchgs)
               : 0;
  nlo = loscan ? propagateRowLower(&lcol, &lval, 1, row_lower_[row],
                                   activitymax_[row], maxf, boundchgs + nup)
               : 0;
  capacityThreshold_[row] = cap;
  return true;
}

bool HighsDomain::anchoredRowLookup(HighsInt row, const AnchoredRow& a,
                                    bool upscan, bool loscan, double& cap,
                                    HighsInt& ucol, double& uval,
                                    HighsInt& lcol, double& lval) const {
  const HighsInt T = domchgstack_.size();
  if (a.q < 0 || a.q > T) return false;
  const HighsInt len = mipsolver->mipdata_->ARstart_[row + 1] -
                       mipsolver->mipdata_->ARstart_[row];
  int64_t budget = len / 4;
  const double captol = mipsolver->mipdata_->feastol;
  const HighsLp& model = *mipsolver->model_;
  const HighsInt* Astart = model.a_matrix_.start_.data();
  const HighsInt* Aindex = model.a_matrix_.index_.data();
  const double* Avalue = model.a_matrix_.value_.data();
  cap = a.cap;
  bool mingone[2] = {false, false}, maxgone[2] = {false, false};
  HighsInt nu = 0, nl = 0;
  for (HighsInt k = a.q; k != T; ++k) {
    const HighsDomainChange& c = domchgstack_[k];
    if (c.isRow) continue;
    const HighsInt col = c.column;
    HighsInt p = Astart[col];
    const HighsInt pend = Astart[col + 1];
    budget -= 1 + (pend - p);
    if (budget < 0) return false;
    while (p != pend && Aindex[p] != row) ++p;
    if (p == pend) continue;
    if (col == a.witness) return false;
    const double val = Avalue[p];
    const double lb = col_lower_[col], ub = col_upper_[col];
    if (ub != lb)
      cap = std::max({cap,
                      std::fabs(val) * boundRange(ub, lb, captol,
                                                  variableType(col)),
                      captol});
    for (HighsInt b = 0; b != 2; ++b) {
      if (a.infmincol[b] == col) mingone[b] = true;
      if (a.infmaxcol[b] == col) maxgone[b] = true;
    }
    if (upscan && activityContributionMin(val, lb, ub) == -kHighsInf &&
        !(nu > 0 && ucol == col)) {
      ++nu;
      ucol = col;
      uval = val;
    }
    if (loscan && activityContributionMax(val, lb, ub) == kHighsInf &&
        !(nl > 0 && lcol == col)) {
      ++nl;
      lcol = col;
      lval = val;
    }
  }
  if (upscan) {
    if (a.ninfmin > 2) return false;
    for (HighsInt b = 0; b != a.ninfmin; ++b)
      if (!mingone[b]) {
        ++nu;
        ucol = a.infmincol[b];
        uval = a.infminval[b];
      }
    if (nu != 1) return false;
  }
  if (loscan) {
    if (a.ninfmax > 2) return false;
    for (HighsInt b = 0; b != a.ninfmax; ++b)
      if (!maxgone[b]) {
        ++nl;
        lcol = a.infmaxcol[b];
        lval = a.infmaxval[b];
      }
    if (nl != 1) return false;
  }
  return true;
}

void HighsDomain::anchoredRowRebuild(HighsInt row, AnchoredRow& a) {
  const HighsInt T = domchgstack_.size();
  const HighsInt start = mipsolver->mipdata_->ARstart_[row];
  const HighsInt end = mipsolver->mipdata_->ARstart_[row + 1];
  // the anchor sits just below the last branching (a probe's tentative
  // change, a node's branching decision), unless the changes since then
  // exceed what a lookup may walk: then at the current state
  HighsInt q = branchPos_.empty() ? 0 : branchPos_.back();
  if (T - q > (end - start) / 4) q = T;
  // column bounds at stack size q: the bound before the first change of
  // that side in stack[q, T)
  if (anchoredColSlot_.size() != size_t(mipsolver->numCol()))
    anchoredColSlot_.assign(mipsolver->numCol(), -1);
  anchoredOv_.clear();
  for (HighsInt k = q; k != T; ++k) {
    const HighsDomainChange& c = domchgstack_[k];
    if (c.isRow) continue;
    HighsInt& slot = anchoredColSlot_[c.column];
    if (slot < 0) {
      slot = anchoredOv_.size();
      anchoredOv_.push_back({c.column, col_lower_[c.column],
                             col_upper_[c.column], false, false});
    }
    AnchoredOverride& ov = anchoredOv_[slot];
    if (c.boundtype == HighsBoundType::kLower) {
      if (!ov.lbset) {
        ov.lb = prevboundval_[k].first;
        ov.lbset = true;
      }
    } else if (!ov.ubset) {
      ov.ub = prevboundval_[k].first;
      ov.ubset = true;
    }
  }
  const double captol = mipsolver->mipdata_->feastol;
  const HighsInt* ARindex = mipsolver->mipdata_->ARindex_.data();
  const double* ARvalue = mipsolver->mipdata_->ARvalue_.data();
  double cap = -captol;
  HighsInt witness = -1;
  a.ninfmin = 0;
  a.ninfmax = 0;
  for (HighsInt i = start; i != end; ++i) {
    const HighsInt col = ARindex[i];
    const double val = ARvalue[i];
    const HighsInt slot = anchoredColSlot_[col];
    const double lb = slot < 0 ? col_lower_[col] : anchoredOv_[slot].lb;
    const double ub = slot < 0 ? col_upper_[col] : anchoredOv_[slot].ub;
    if (ub != lb) {
      // recomputeCapacityThreshold's step; the witness is the entry that
      // last raised the maximum (the first unfixed entry raises it to at
      // least the floor)
      const double next = std::max(
          {cap, std::fabs(val) * boundRange(ub, lb, captol, variableType(col)),
           captol});
      if (next != cap) witness = col;
      cap = next;
    }
    if (activityContributionMin(val, lb, ub) == -kHighsInf) {
      if (a.ninfmin < 2) {
        a.infmincol[a.ninfmin] = col;
        a.infminval[a.ninfmin] = val;
      }
      a.ninfmin = std::min<HighsInt>(a.ninfmin + 1, 3);
    }
    if (activityContributionMax(val, lb, ub) == kHighsInf) {
      if (a.ninfmax < 2) {
        a.infmaxcol[a.ninfmax] = col;
        a.infmaxval[a.ninfmax] = val;
      }
      a.ninfmax = std::min<HighsInt>(a.ninfmax + 1, 3);
    }
  }
  for (const AnchoredOverride& ov : anchoredOv_) anchoredColSlot_[ov.col] = -1;
  for (HighsInt b = a.ninfmin; b < 2; ++b) a.infmincol[b] = -1;
  for (HighsInt b = a.ninfmax; b < 2; ++b) a.infmaxcol[b] = -1;
  a.q = q;
  a.cap = cap;
  a.witness = witness;
  anchoredMaxQ_ = std::max(anchoredMaxQ_, q);
}

bool HighsDomain::upperBoundChangeInfeasible(HighsInt col,
                                             double newub) const {
  const HighsLp& mip = *mipsolver->model_;
  const double oldub = col_upper_[col];
  if (newub >= oldub) return false;
  const double feastol = mipsolver->mipdata_->feastol;
  for (HighsInt i = mip.a_matrix_.start_[col];
       i != mip.a_matrix_.start_[col + 1]; ++i) {
    const HighsInt row = mip.a_matrix_.index_[i];
    const double val = mip.a_matrix_.value_[i];
    if (val > 0) {
      if (mip.row_lower_[row] == -kHighsInf) continue;
      HighsInt ninf = activitymaxinf_[row];
      const HighsCDouble act =
          activitymax_[row] + computeDelta(val, oldub, newub, kHighsInf, ninf);
      if (ninf == 0 && mip.row_lower_[row] - act > feastol) return true;
    } else {
      if (mip.row_upper_[row] == kHighsInf) continue;
      HighsInt ninf = activitymininf_[row];
      const HighsCDouble act =
          activitymin_[row] + computeDelta(val, oldub, newub, kHighsInf, ninf);
      if (ninf == 0 && act - mip.row_upper_[row] > feastol) return true;
    }
  }
  return false;
}
