/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: complementarity verdicts
// and pair values, the restart policy of pair models, the incumbent cutoff
// check, the memory stops, external solutions at nodes, effective original
// bounds, the user-solution certifier with its repair LP
// (beers/mip/RepairLp.h) and the footer's tree snapshot.  The root probe is in
// MipSolverDataProbe.cpp, the presolve remap in MipSolverDataRemap.cpp; the
// forked beers/forked/mip/HighsMipSolverData.cpp keeps the upstream members.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/core/det_effort.hpp"
#include "beers/core/root_primal.hpp"
#include "beers/data/env_flag.hpp"
#include "beers/data/log_layout.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/HeuristicCandidate.h"
#include "beers/mip/MipHeuristicHook.h"
#include "beers/mip/RepairLp.h"
#include "beers/mip/SdRootAggregate.h"
#include "beers/util/MemoryProbe.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCutSafety.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "presolve/HPresolve.h"
#include "util/HighsIntegers.h"

using namespace beers::mip;

// The pair-value arithmetic shared by complementarityRowActivity,
// complementarityPairValue and complementarityVerdict (the addIncumbent
// acceptance gate), so the copies cannot drift apart.
//
// Column value pushed back inside the clamp domain (none: unchanged).
static inline double clampToDomain(const HighsDomain* clampdom, HighsInt col,
                                   double v) {
  if (!clampdom || col >= (HighsInt)clampdom->col_lower_.size()) return v;
  return std::max(clampdom->col_lower_[col],
                  std::min(v, clampdom->col_upper_[col]));
}
// A pair's primal side: the residual of the column value or row activity
// from the pair's reference bound (see ComplementarityPair /
// ComplementarityRowPair).
static inline double pairPrimalResidual(bool at_upper, double bound_val,
                                        double value) {
  return at_upper ? bound_val - value : value - bound_val;
}

double HighsMipSolverData::complementarityRowActivity(
    HighsInt row, const std::vector<double>& colvalue,
    const HighsDomain* clampdom) const {
  double activity = 0.0;
  for (HighsInt k = ARstart_[row]; k < ARstart_[row + 1]; ++k) {
    const HighsInt col = ARindex_[k];
    activity += ARvalue_[k] * clampToDomain(clampdom, col, colvalue[col]);
  }
  return activity;
}

HighsMipSolverData::ComplementarityPairValue
HighsMipSolverData::complementarityPairValue(
    HighsInt index, const std::vector<double>& colvalue,
    const HighsDomain* clampdom, const double* row_activity) const {
  ComplementarityPairValue value;
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  const HighsInt numcol = static_cast<HighsInt>(colvalue.size());
  // See the header: with a clamp domain the point is first pushed back inside
  // that domain, so a value the node has already fixed cannot report a
  // violation.
  auto colVal = [&](HighsInt col) {
    return clampToDomain(clampdom, col, colvalue[col]);
  };

  if (index < (HighsInt)pairs.size()) {
    const auto& pair = pairs[index];
    value.primal_col = pair.first;
    value.dual_col = pair.second;
    if (pair.first < 0 || pair.second < 0 || pair.first >= numcol ||
        pair.second >= numcol)
      return value;
    // The primal side is the column's residual from the pair's reference
    // bound (see ComplementarityPair); bound_val == 0 with lower side
    // reproduces the historic "residual = value" exactly.  The pin the
    // primal-tight child imposes is recorded alongside, mirroring the
    // row-pair fields below.
    value.col_value = colVal(pair.first);
    value.primal =
        pairPrimalResidual(pair.at_upper, pair.bound_val, value.col_value);
    value.col_boundval = pair.bound_val;
    value.col_boundtype =
        pair.at_upper ? HighsBoundType::kLower : HighsBoundType::kUpper;
    value.dual = colVal(pair.second);
  } else {
    const auto& pair = row_pairs[index - (HighsInt)pairs.size()];
    const HighsInt row = pair.first;
    value.is_row = true;
    value.row = row;
    value.dual_col = pair.second;
    if (row < 0 || pair.second < 0 || pair.second >= numcol ||
        row + 1 >= (HighsInt)ARstart_.size())
      return value;
    // Row activity is computed from the column solution and the row-wise
    // matrix: getSolution().row_value is NOT reliably populated in the node-LP
    // context, so reading it would silently test garbage.
    double activity = row_activity
                          ? *row_activity
                          : complementarityRowActivity(row, colvalue, clampdom);
    // Clamping the columns does NOT make an activity respect a ROW pin, so the
    // activity is clamped in its own right -- that is the step that makes a
    // row an ancestor pinned to equality report residual 0 instead of the
    // distance from a point outside the node.
    if (clampdom && row < (HighsInt)clampdom->row_lower_.size())
      activity = std::max(clampdom->row_lower_[row],
                          std::min(activity, clampdom->row_upper_[row]));
    // The residual and the branch bound stay measured against the pair's
    // stored reference bound -- the MODEL row bound on its at_upper side
    // (model_ is at rest here, so they coincide; see
    // ComplementarityRowPair): the primal-tight child must make the
    // ORIGINAL row active AT THAT BOUND.  An upper-side pair's child raises
    // row_lower to it, a lower-side pair's child lowers row_upper.
    value.row_activity = activity;
    value.primal = pairPrimalResidual(pair.at_upper, pair.bound_val, activity);
    value.row_boundtype =
        pair.at_upper ? HighsBoundType::kLower : HighsBoundType::kUpper;
    value.row_boundval = pair.bound_val;
    value.dual = colVal(pair.second);
  }

  value.valid = true;
  value.violation = std::min(std::fabs(value.primal), std::fabs(value.dual));
  return value;
}

bool HighsMipSolverData::complementarityFeasible(
    const std::vector<double>& colvalue, HighsInt* num_violated,
    double* max_violation) const {
  if (num_violated) *num_violated = 0;
  if (max_violation) *max_violation = 0.0;
  if (colvalue.empty()) return true;
  const bool full_sweep = num_violated != nullptr || max_violation != nullptr;
  if (!full_sweep) return complementarityVerdict(colvalue);

  bool feasible = true;
  const HighsInt numpairs = numComplementarityPairs();
  for (HighsInt i = 0; i < numpairs; ++i) {
    const ComplementarityPairValue value = complementarityPairValue(i, colvalue);
    if (!value.valid) {
      // FAIL CLOSED.  This is an acceptance gate (addIncumbent), so skipping a
      // pair we cannot evaluate certifies it vacuously: a row pair is
      // unevaluable whenever ARstart_ has not been built yet, and any
      // addIncumbent reaching this before runSetup would then accept an
      // incumbent with every row pair unchecked.  "Cannot certify" must mean
      // reject, not accept.
      feasible = false;
      if (num_violated) ++*num_violated;
      if (!full_sweep) return false;
      continue;
    }
    if (max_violation) *max_violation = std::max(*max_violation, value.violation);
    if (value.violation > feastol) {
      feasible = false;
      if (num_violated) ++*num_violated;
      if (!full_sweep) return false;
    }
  }
  return feasible;
}

// The verdict of complementarityFeasible without the counts: a pair
// makes the point infeasible when it cannot be evaluated or when
// min(|primal|, |dual|) > feastol, and the verdict is the OR over the pairs,
// so neither the order nor which pair is found first can change it.  Every
// value is computed by the helpers of complementarityPairValue without a
// clamp domain; the only difference is that a row pair whose |dual| is at
// most feastol is not violated whatever its activity (the minimum is at most
// |dual|, and a NaN primal compares false), so its activity sum is skipped.
bool HighsMipSolverData::complementarityVerdict(
    const std::vector<double>& colvalue) const {
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  const HighsInt numcol = static_cast<HighsInt>(colvalue.size());
  const double* const x = colvalue.data();
  for (const auto& pair : pairs) {
    if (pair.first < 0 || pair.second < 0 || pair.first >= numcol ||
        pair.second >= numcol)
      return false;
    const double primal =
        pairPrimalResidual(pair.at_upper, pair.bound_val, x[pair.first]);
    const double violation =
        std::min(std::fabs(primal), std::fabs(x[pair.second]));
    if (violation > feastol) return false;
  }
  for (const auto& pair : row_pairs) {
    const HighsInt row = pair.first;
    if (row < 0 || pair.second < 0 || pair.second >= numcol ||
        row + 1 >= (HighsInt)ARstart_.size())
      return false;
    const double dual = x[pair.second];
    if (std::fabs(dual) <= feastol) continue;
    const double activity = complementarityRowActivity(row, colvalue, nullptr);
    const double primal =
        pairPrimalResidual(pair.at_upper, pair.bound_val, activity);
    const double violation = std::min(std::fabs(primal), std::fabs(dual));
    if (violation > feastol) return false;
  }
  return true;
}

void HighsMipSolverData::originalSpaceViolatedPairs(
    const std::vector<double>& sol, std::vector<HighsInt>& violated) {
  violated.clear();
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  if (sol.empty() || (pairs.empty() && row_pairs.empty())) return;
  const HighsLp& orig = *mipsolver.orig_model_;
  HighsSolution solution;
  solution.col_value = sol;
  solution.value_valid = true;
  postSolveStack.undoPrimal(*mipsolver.options_mip_, solution, -1, true);
  if (calculateRowValuesQuad(orig, solution) != HighsStatus::kOk) return;
  const std::vector<double>& x = solution.col_value;
  const std::vector<double>& ax = solution.row_value;
  const HighsInt* orig_col = postSolveStack.getOrigColsIndex();
  const HighsInt* orig_row = postSolveStack.getOrigRowsIndex();
  const HighsInt num_col = mipsolver.model_->num_col_;
  const HighsInt num_row = mipsolver.model_->num_row_;
  auto origCol = [&](HighsInt col) -> HighsInt {
    if (col < 0 || col >= num_col) return -1;
    const HighsInt oc = orig_col[col];
    return oc >= 0 && oc < orig.num_col_ && oc < (HighsInt)x.size() ? oc : -1;
  };
  // solutionFeasible's pair verdict (complPairViolation, bound-form residual
  // test), so the pairs named here are the ones that rejected the point
  auto isViolated = [&](double value, double bound_val, bool at_upper,
                        double lam) {
    return complPairViolation(value, bound_val, at_upper, lam, feastol) >
               feastol ||
           lam < -feastol;
  };
  // Column pairs: a surviving pair's (at_upper, bound_val) is the original
  // pair's, and a bound-aware member is never transformed (see
  // remapComplementarityPairs), so the residual can be measured directly on
  // the postsolved columns.
  for (size_t i = 0; i < pairs.size(); ++i) {
    const HighsInt os = origCol(pairs[i].first);
    const HighsInt ol = origCol(pairs[i].second);
    if (os < 0 || ol < 0) continue;
    if (isViolated(x[os], pairs[i].bound_val, pairs[i].at_upper, x[ol]))
      violated.push_back((HighsInt)i);
  }
  // Row pairs: the presolved pair's side metadata describes the PRESOLVED
  // row, so look up the original pair of the original row.
  if (row_pairs.empty()) return;
  const auto& orig_row_pairs = orig.bilevel_.row_pairs;
  std::unordered_map<HighsInt, size_t> orig_pair_of_row;
  orig_pair_of_row.reserve(orig_row_pairs.size());
  for (size_t k = 0; k < orig_row_pairs.size(); ++k)
    orig_pair_of_row.emplace(orig_row_pairs[k].first, k);
  for (size_t k = 0; k < row_pairs.size(); ++k) {
    const HighsInt row = row_pairs[k].first;
    if (row < 0 || row >= num_row) continue;
    const HighsInt orow = orig_row[row];
    if (orow < 0 || orow >= orig.num_row_ || orow >= (HighsInt)ax.size())
      continue;
    const auto it = orig_pair_of_row.find(orow);
    if (it == orig_pair_of_row.end()) continue;
    const auto& opair = orig_row_pairs[it->second];
    if (opair.second < 0 || opair.second >= (HighsInt)x.size()) continue;
    if (isViolated(ax[orow], opair.bound_val, opair.at_upper,
                   x[opair.second]))
      violated.push_back((HighsInt)(pairs.size() + k));
  }
}

/// Check whether the given LP's current solution has any violated
/// complementarity pair: both members > feastol.  Covers column pairs
/// (s_i, λ_i) and row pairs (row_i, λ_i), where the row member is the
/// residual of the inequality row.  See the header for how this deliberately
/// differs from complementarityFeasible.
bool HighsMipSolverData::hasViolatedComplementarityPair(
    const HighsLpRelaxation& lp) const {
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) return false;
  const HighsLpRelaxation::Solution sol = lp.getSolution();
  // The column loop indexes col_value unguarded while the row loop below
  // checks row_value's length, and that asymmetry looks like an oversight.
  // It was measured 2026-09-09 and it is not one -- do not "harmonise" them
  // by adding a size guard here.  Over ~87 000 live calls on 4 curated
  // instances x {-r lp-lp, -r mip-lp}, plus a 40-instance sweep:
  //   * col_value.size() == num_col_ at EVERY call (never empty, never
  //     short), and no pair index was out of range or negative;
  //   * the LP model status was kOptimal at every call, which is why -- all
  //     four call sites sit behind scaledOptimal() or immediately after a
  //     separation round that keeps it;
  //   * the row_value guard below never fired either (size == num_row_ at
  //     every call), i.e. the precedent for adding one here is itself inert.
  // A negative index cannot arise at all: Highs::addComplementarityPair and
  // addComplementarityRowPair reject out-of-range indices at the API
  // boundary and are the only writers of orig_model_->bilevel_, and
  // remapComplementarityPairs only pushes under `ps >= 0 && pl >= 0`.
  for (const auto& pair : pairs) {
    // s side violated when its RESIDUAL from the pair's reference bound is
    // positive (== value for the historic lower-side-at-zero pairs)
    const double s_res = pair.at_upper
                             ? pair.bound_val - sol.col_value[pair.first]
                             : sol.col_value[pair.first] - pair.bound_val;
    if (s_res > feastol && sol.col_value[pair.second] > feastol) return true;
  }
  const HighsInt lp_num_row = lp.numRows();
  if ((HighsInt)sol.row_value.size() == lp_num_row) {
    for (const auto& pair : row_pairs) {
      if (pair.first < 0 || pair.first >= lp_num_row) continue;
      if (sol.col_value[pair.second] <= feastol) continue;
      // row residual from the pair's stored reference bound (a row pinned
      // active by branching has its activity forced there, so res ~ 0 --
      // the verdict the old bound-structure reading produced via its
      // nearest-side arm)
      const double act = sol.row_value[pair.first];
      const double res = pair.at_upper ? pair.bound_val - act
                                       : act - pair.bound_val;
      if (res > feastol) return true;
    }
  }
  return false;
}

// SD/EF finalization phase (see the header comment): the explicit tail of
// runMipPresolve, so the pipeline reads presolve -> SD/EF finalization ->
// root.
void HighsMipSolverData::finalizeRootModel() {
  // Root SD aggregation, permanent-row delivery (the -R default, with
  // bilevel_sd_root_block=on): derive on the freshly presolved model and
  // append the rows BEFORE runSetup builds any row-indexed structure, so
  // they are ordinary model rows everywhere (node LPs, propagation,
  // conflicts).  Self-gates on the aggregate_root template and fires once
  // per solve (sd_root_agg_rows_done); the root cut-path delivery in
  // evaluateRootNode is the fallback when this did not run.
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
    addSdRootAggregateModelRows(*this);
}

bool HighsMipSolverData::isPurePairModel() const {
  return numintegercols == 0 &&
         (!mipsolver.model_->bilevel_.pairs.empty() ||
          !mipsolver.model_->bilevel_.row_pairs.empty());
}

bool HighsMipSolverData::mixedPairRestartPolicy() const {
  return mipsolver.options_mip_->bilevel_mixed_pair_restarts &&
         !mipsolver.submip && numintegercols > 0 &&
         (!mipsolver.model_->bilevel_.pairs.empty() ||
          !mipsolver.model_->bilevel_.row_pairs.empty());
}

// A tree of a model with integer columns holds more than a pair tree does
// (integer fixings, pseudocosts).  Issue #87: the 0.5-cap losses on
// interdiction45-3 fired at 0.20-0.24 of the tree weight pruned; with 0.1 it
// solves 11 of 18 seeds against 8 (both-parts arm), and its remaining losses
// fire as early as the wins (0.006-0.055 against up to 0.097).  Chosen
// in-sample.
static constexpr double kMaxTreeWeightMixedRestart = 0.1;

// Pure-pair models never take the stock restart triggers (restartAllowed);
// their one restart path is this incumbent trigger.  We usually find the
// optimum at the root, so a ROOT restart has nothing new to work with; a
// large improvement found in the TREE gives presolve and the cutoff-driven
// root probe a new cutoff.  bilevel_pair_restarts=off turns it off.
// Pair models with integer columns take it too under
// mixedPairRestartPolicy (bilevel_mixed_pair_restarts).
// (measurements: docs/restart_policy.md)
bool HighsMipSolverData::pairIncumbentRestartDue(double ref_ub,
                                                 double ref_lb) const {
  const bool mixed = mixedPairRestartPolicy();
  if (mipsolver.submip) return false;
  if (!(mixed || (mipsolver.options_mip_->bilevel_pair_restarts &&
                  isPurePairModel())))
    return false;
  // The stall flag (a byte-identical rebuild) guards the level-based stock
  // triggers, which would re-fire on the unchanged state.  On a model with
  // integer columns the stock rebuild can come back unchanged while the tree
  // later finds a far better incumbent: the new cutoff is new material for
  // the root probe (it runs on any strictly better cutoff), and the cap
  // below bounds the restarts, so the mixed policy passes the flag here
  // (interKP-400-100-4-4 -r mip-lp, issue #87); the tree driver then
  // restarts only if the cutoff decides something (incumbentCutoffDecides,
  // issue #271).
  if (!mipsolver.options_mip_->mip_allow_restart ||
      (restart_sig_stalled_ && !mixed))
    return false;
  if (mipsolver.options_mip_->presolve == kHighsOffString) return false;
  // kIncumbentRestartGapShare: share of the gap at tree start, ref_ub -
  // ref_lb, the incumbent must have closed since then (a primal-only test
  // against a fixed yardstick); max_restarts: cap on
  // incumbent-triggered restarts per solve; max_treewt: skip once this much
  // tree weight is pruned (the tree is nearly done and a rebuild would throw
  // it away).
  constexpr HighsInt max_restarts = 2;
  constexpr double max_treewt = 0.5;
  if (pair_inc_restarts_ >= max_restarts) return false;
  if (ref_ub == kHighsInf || !(upper_bound < ref_ub)) return false;
  if (double(pruned_treeweight) >=
      (mixed ? kMaxTreeWeightMixedRestart : max_treewt))
    return false;
  const double gap = ref_ub - ref_lb;
  if (!(gap > 0) || gap == kHighsInf) return false;
  return ref_ub - upper_bound >= kIncumbentRestartGapShare * gap;
}

// Whether pair p (the flat index space of numComplementarityPairs: column
// pairs first, then row pairs) is resolved under the given bounds: its
// primal member pinned at the reference bound, or its dual at zero.  The
// same tests the probe uses to skip a pair.
static bool pairResolvedUnder(const HighsLp& model, size_t p,
                              const std::vector<double>& col_lower,
                              const std::vector<double>& col_upper,
                              const std::vector<double>& row_lower,
                              const std::vector<double>& row_upper,
                              double feastol) {
  const auto& pairs = model.bilevel_.pairs;
  if (p < pairs.size()) {
    const auto& pr = pairs[p];
    if (col_upper[pr.second] <= feastol) return true;
    return pr.at_upper ? col_lower[pr.first] >= pr.bound_val - feastol
                       : col_upper[pr.first] <= pr.bound_val + feastol;
  }
  const auto& rp = model.bilevel_.row_pairs[p - pairs.size()];
  if (col_upper[rp.second] <= feastol) return true;
  return rp.at_upper ? row_lower[rp.first] >= rp.bound_val - feastol
                     : row_upper[rp.first] <= rp.bound_val + feastol;
}

// Issue #271.  The incumbent trigger fires on a share of the gap; whether
// the better incumbent's cutoff changes the model is a separate question.
// Once a rebuild has come back byte-identical and the global domain has not
// moved past the model's bounds since (cutoffCheckApplies), what a restart
// can bring is what the incumbent's cutoff resolves: the root probe under
// it, and the pairs the global domain has resolved.  The probe pass below is the one the
// restarted root would run, on the global domain instead of the rebuilt
// model (restart_policy.md has the measured agreement).  It is a probe pass
// like the root's: admitted while the probes' cumulative budget
// (kComplProbeBudget) lasts and booked to it, so a solve's check passes cost
// at most that budget plus one pass.  Without the budget the check cannot
// look, and the restart goes ahead as without the check.
bool HighsMipSolverData::incumbentCutoffDecides() {
  cutoff_decided_pairs_ = 0;
  cutoff_open_pairs_ = 0;
  cutoff_check_proved_ = false;
  cutoff_probe_pairs_ = 0;
  cutoff_check_time_ = -1.0;
  cutoff_check_decisions_.clear();
  if (percentageInactiveIntegers() >= kRestartDecidedPercent) {
    cutoff_open_pairs_ = -1;
    return true;
  }
  const HighsLp& model = *mipsolver.model_;
  const size_t num_pairs =
      model.bilevel_.pairs.size() + model.bilevel_.row_pairs.size();
  std::vector<size_t> open;
  open.reserve(num_pairs);
  for (size_t p = 0; p < num_pairs; ++p)
    if (!pairResolvedUnder(model, p, model.col_lower_, model.col_upper_,
                           model.row_lower_, model.row_upper_, feastol))
      open.push_back(p);
  cutoff_open_pairs_ = (HighsInt)open.size();
  if (open.empty()) return false;
  const double needed = 0.01 * kRestartDecidedPercent * double(open.size());
  HighsDomain dom(getDomain());
  auto countResolved = [&]() {
    HighsInt n = 0;
    for (size_t p : open)
      if (pairResolvedUnder(model, p, dom.col_lower_, dom.col_upper_,
                            dom.row_lower_, dom.row_upper_, feastol))
        ++n;
    return n;
  };
  const HighsInt resolved_globally = countResolved();
  cutoff_decided_pairs_ = resolved_globally;
  if (cutoff_decided_pairs_ >= needed) return true;
  // The restarted root probes only under bilevel_root_probing; without it
  // the rebuild sees the global domain alone.
  if (!mipsolver.options_mip_->bilevel_root_probing ||
      upper_limit == kHighsInf)
    return false;
  const bool det_budget = ::beers::core::det_effort() &&
                          mipsolver.model_->bilevel_.from_bilevel_driver();
  if ((det_budget ? root_probe_effort_
                  : root_probe_time_ + cutoff_check_wall_) >= kComplProbeBudget)
    return true;
  const double t0 = mipsolver.timer_.read();
  const double lp_work0 = complprobelp ? complprobelp->effort() : 0.0;
  const auto prop_work0 = dom.getPropWork();
  if (complprobelp) complprobelp->setObjectiveLimit(upper_limit);
  const std::vector<size_t> order = complementarityProbeOrder();
  std::atomic<bool> no_cancel{false};
  ProbePassConfig cfg;
  cfg.count_only = true;
  cfg.deadline = mipsolver.options_mip_->time_limit;
  const bool proved =
      probePass(dom, complprobelp.get(), upper_limit, order,
                complProbeStallLimit(num_pairs), no_cancel,
                cutoff_check_decisions_, cfg, ProbePassOutputs());
  if (det_budget)
    root_probe_effort_ +=
        ((complprobelp ? complprobelp->effort() - lp_work0 : 0.0) +
         double(dom.getPropWork() - prop_work0)) /
        ::beers::core::det_ticks_per_sec();
  // The wall time stays out of root_probe_time_ (the report's root line):
  // the pass runs in the tree.  It counts against the wall budget through
  // cutoff_check_wall_.
  cutoff_check_time_ = mipsolver.timer_.read() - t0;
  cutoff_check_wall_ += cutoff_check_time_;
  if (!proved && !dom.infeasible() && !cutoff_check_decisions_.empty())
    dom.propagate();
  if (proved || dom.infeasible()) {
    cutoff_check_proved_ = true;
    cutoff_decided_pairs_ = cutoff_open_pairs_;
    cutoff_probe_pairs_ = cutoff_open_pairs_ - resolved_globally;
    return true;
  }
  cutoff_decided_pairs_ = countResolved();
  cutoff_probe_pairs_ = cutoff_decided_pairs_ - resolved_globally;
  return cutoff_decided_pairs_ >= needed;
}

// The stall flag says that a rebuild came back byte-identical.  It goes
// stale once the global domain has tightened the bounds of a tenth of the
// columns past the model's (kRestartDecidedPercent, the rate the check uses
// for pairs): a rebuild then changes the model by itself, and its root
// re-separates on the tighter bounds (weish11.dat-50 -r mip-lp, seed 11:
// the declined rebuild's root lifts the bound from 406.27 to 425.46 in 215
// separation rounds).  The pair count of the check does not see that.
bool HighsMipSolverData::cutoffCheckApplies() {
  cutoff_tightened_cols_ = 0;
  if (!restart_sig_stalled_) return false;
  const HighsLp& model = *mipsolver.model_;
  const HighsDomain& dom = getDomain();
  for (HighsInt j = 0; j < model.num_col_; ++j)
    if (dom.col_lower_[j] > model.col_lower_[j] + feastol ||
        dom.col_upper_[j] < model.col_upper_[j] - feastol)
      ++cutoff_tightened_cols_;
  return cutoff_tightened_cols_ <
         0.01 * kRestartDecidedPercent * double(model.num_col_);
}

bool HighsMipSolverData::guessedCutoffApplies() const {
  return mipsolver.options_mip_->bilevel_guessed_cutoff_submip &&
         !mipsolver.submip && numintegercols > 0 &&
         (!mipsolver.model_->bilevel_.pairs.empty() ||
          !mipsolver.model_->bilevel_.row_pairs.empty());
}

// The guessed-cutoff sub-MIP's point asks for one restart of its own
// (runGuessedCutoffSubMip): the cutoff it brings is the one the
// cutoff-driven reductions need, and the incumbent trigger above may not
// see it -- its tree started without an incumbent (no reference), or its
// cap went to earlier tree points above the threshold.  The other
// conditions of the trigger apply.  The request is served once the synced
// incumbent has reached the point's objective: at -j >= 2 the point waits
// in its worker's buffer until a sync, and a point the serial acceptance
// rejects never restarts the tree.  Returns true and drops the request when
// it is served.
bool HighsMipSolverData::consumeGuessedCutoffRestart() {
  const double target =
      guessed_cutoff_restart_ub_.load(std::memory_order_relaxed);
  if (target == kHighsInf ||
      !(upper_bound <= target + feastol * std::max(1.0, std::fabs(target))) ||
      !guessedCutoffApplies() ||
      !mipsolver.options_mip_->mip_allow_restart ||
      mipsolver.options_mip_->presolve == kHighsOffString ||
      !(double(pruned_treeweight) < kMaxTreeWeightMixedRestart))
    return false;
  guessed_cutoff_restart_ub_.store(kHighsInf, std::memory_order_relaxed);
  return true;
}

bool HighsMipSolverData::restartAllowed() const {
  if (!mipsolver.options_mip_->mip_allow_restart) return false;
  // A previous restart's rebuild came back byte-identical (pair-carrying
  // models only): further level-triggered rebuilds from this state are dry
  // and the level-based trigger would re-fire them forever.  See
  // restart_sig_stalled_ in the header.
  if (restart_sig_stalled_) return false;
  // Pure complementarity model: no stock restart triggers (root fixing-rate
  // or tree huge-tree / vote).  Measured on the current code they almost
  // only fire at the root, where we usually already hold the optimum, and
  // do not pay; the one restart path for these models is the incumbent
  // trigger, pairIncumbentRestartDue.  MIP-LP models (numintegercols > 0)
  // keep stock behavior.  (measurements: docs/restart_policy.md)
  if (isPurePairModel()) return false;
  // The former bound-pair soundness quarantine (no restarts while bound-aware
  // column pairs are present) is retired: its trigger was root-caused to
  // implication RECORDING (row-bound stack entries harvested as column
  // bounds, now filtered in computeImplications), not the restart machinery.
  // (incident history: docs/restart_policy.md)
  return true;
}

// For LP-LP bilevel: no integer vars → getFractionalIntegers() is always empty.
// Also trigger root separation when complementarity pairs are violated.
// Root separation only fires with the root cut lane on (bilevel_compl_root_cuts;
// the lane flag also raises the stall limit to 25, see compl_root_cuts_lane).
bool HighsMipSolverData::hasViolatedComplementarityPairs() {
  if (!beers::core::compl_root_cuts_lane(*mipsolver.options_mip_))
    return false;
  if (!beers::core::compl_cuts_enabled(*mipsolver.options_mip_))
    return false;
  // The scan itself (signed residual-vs-dual test on the LP solution) is
  // the canonical member; see its header comment for the semantics.
  return hasViolatedComplementarityPair(getLp());
}

bool HighsMipSolverData::seedRootLpFromFirstLp() {
  // The SD root block already solved this LP (docs/sd_architecture.md);
  // measured: opm2's first root LP 12.5 s -> 0.09 s (docs/root_lp_racing.md).
  if (!sd_seed_root_lp || !sd_first_lp_basis.valid) return false;
  sd_seed_root_lp = false;  // one shot
  const HighsInt num_col = mipsolver.numCol();
  const HighsInt num_row = mipsolver.numRow();
  if ((HighsInt)sd_first_lp_basis.col_status.size() != num_col ||
      (HighsInt)sd_first_lp_basis.row_status.size() > num_row) {
    sd_first_lp_basis = HighsBasis();
    sd_first_lp_iters = 0;
    sd_first_lp_ticks = 0.0;
    return false;
  }
  const HighsInt first_rows = (HighsInt)sd_first_lp_basis.row_status.size();
  HighsBasis basis = sd_first_lp_basis;
  sd_first_lp_basis = HighsBasis();
  // Rows appended after the first LP (the aggregated strong-duality row)
  // are basic: the basis stays dual feasible and the dual simplex re-solves
  // across them.
  basis.row_status.resize(num_row, HighsBasisStatus::kBasic);
  basis.valid = true;
  basis.alien = true;
  basis.useful = true;
  getLp().setBasis(basis);
  getLp().setRootSeedLaterRows(num_row - first_rows);
  // The first LP did this root's cold solve; count it for the root LP.
  getLp().creditRootWork(sd_first_lp_iters);
  sd_first_lp_iters = 0;
  // ... and its ticks to firstlp_ticks_, the root primal stack's yardstick
  // for the root LP's cost (issue #46).
  root_seed_ticks_ += sd_first_lp_ticks;
  sd_first_lp_ticks = 0.0;
  if (beers::util::beers_verbose())
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[sd-root-agg] root LP seeded with the first LP's basis "
                 "(%d later rows basic)\n",
                 (int)(num_row - first_rows));
  return true;
}

bool HighsMipSolverData::memoryStop() const {
  const HighsOptions& options = *mipsolver.options_mip_;
  if (memory_stop_.load(std::memory_order_relaxed)) return true;

  // (1) Explicit cap on the open-node storage estimate.  Depends only on the
  // queue contents, so it is deterministic.  Plus the solver
  // state the workers' LP LPs retain for the tree (the node-LP
  // engine's checkpoint cache and kept parent states, each shared factor
  // epoch / LP table once; Highs::simplexRetainedBytes, 0 for plain
  // MIP and with bilevel_simplex_solver=highs), recounted at deterministic points.
  // The asynchronous tree's worker queues count too (async_queue_tally_,
  // zero outside that loop); a stop a worker saw (asyncTreeMemoryReached)
  // holds even if the estimate is back below the limit here.
  if (options.bilevel_max_tree_memory < kHighsInf) {
    double retained = 0;
    for (const HighsMipWorker& w : workers) retained += double(w.getLpRelaxation().retainedBytes());
    double est_mb =
        (nodequeue.estimatedBytes() +
         double(async_queue_tally_.estimatedBytes.load(std::memory_order_relaxed)) +
         retained) /
        1048576.0;
    const bool reached = async_memory_reached_.load(std::memory_order_relaxed);
    if (reached)
      est_mb = std::max(
          est_mb,
          double(async_memory_reached_bytes_.load(std::memory_order_relaxed)) /
              1048576.0);
    if (reached || est_mb >= options.bilevel_max_tree_memory) {
      if (!memory_stop_.exchange(true) &&
          mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
        highsLogUser(options.log_options, HighsLogType::kWarning,
                     "Open-node storage estimate %g MB (of it LP solver "
                     "state %g MB) reached bilevel_max_tree_memory = %g MB: "
                     "stopping\n",
                     est_mb, retained / 1048576.0, options.bilevel_max_tree_memory);
        mipsolver.modelstatus_ = HighsModelStatus::kMemoryStop;
      }
      return true;
    }
  }

  // (2) Live check of the free-memory floor.
  if (!freeMemoryFloorReached()) return false;
  if (!memory_stop_.exchange(true) &&
      mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
    highsLogUser(options.log_options, HighsLogType::kWarning,
                 "Available memory %.0f MB is below the floor of %.0f MB "
                 "(this process holds %.0f MB): stopping\n",
                 floor_available_mb_.load(std::memory_order_relaxed),
                 floor_mb_.load(std::memory_order_relaxed),
                 floor_rss_mb_.load(std::memory_order_relaxed));
    mipsolver.modelstatus_ = HighsModelStatus::kMemoryStop;
  }
  return true;
}

// Stop before the system runs out, but only when this process holds a
// sizeable share, so the process that grew is the one that stops and not a
// small neighbour that happened to poll first.  The stop depends on what else
// runs on the machine (not deterministic).  One reading per
// kCheckIntervalSeconds of solve time over all callers (the compare-exchange
// picks the one that reads); a call between readings costs a clock read.
bool HighsMipSolverData::freeMemoryFloorReached() const {
  if (floor_reached_.load(std::memory_order_acquire)) return true;
  const double min_free_mb = mipsolver.options_mip_->bilevel_min_free_memory;
  if (min_free_mb == 0.0) return false;
  constexpr double kCheckIntervalSeconds = 0.25;
  constexpr double kMinOwnRssMb = 1024.0;
  const double now = mipsolver.timer_.read();
  double next = memory_next_check_.load(std::memory_order_relaxed);
  if (now < next ||
      !memory_next_check_.compare_exchange_strong(
          next, now + kCheckIntervalSeconds, std::memory_order_relaxed))
    return false;
  const beers::memory_probe::Reading r = beers::memory_probe::read();
  if (!r.valid) return false;
  const double floor_mb = min_free_mb >= 0.0
                              ? min_free_mb
                              : std::max(2048.0, 0.03 * r.total_mb);
  if (r.available_mb >= floor_mb || r.rss_mb < kMinOwnRssMb) return false;
  floor_available_mb_.store(r.available_mb, std::memory_order_relaxed);
  floor_mb_.store(floor_mb, std::memory_order_relaxed);
  floor_rss_mb_.store(r.rss_mb, std::memory_order_relaxed);
  floor_reached_.store(true, std::memory_order_release);
  return true;
}

// Worker-side half of the tree memory limit in the asynchronous tree: the
// worker queues' estimate plus the LP solver state as of the last pause.
// Lock-free (relaxed atomics); the status and the warning are left to the
// main thread's memoryStop, which this latch makes see the stop too.
bool HighsMipSolverData::asyncTreeMemoryReached() const {
  if (!async_queue_tally_live_) return false;
  if (async_memory_reached_.load(std::memory_order_relaxed)) return true;
  const double limit = mipsolver.options_mip_->bilevel_max_tree_memory;
  if (!(limit < kHighsInf)) return false;
  const int64_t bytes =
      async_queue_tally_.estimatedBytes.load(std::memory_order_relaxed) +
      async_retained_bytes_.load(std::memory_order_relaxed);
  if (double(bytes) / 1048576.0 < limit) return false;
  async_memory_reached_bytes_.store(bytes, std::memory_order_relaxed);
  async_memory_reached_.store(true, std::memory_order_relaxed);
  return true;
}

void HighsMipSolverData::possiblyQueryExternalSolutionAtNode(
    const HighsInt depth, const std::vector<double>* node_point,
    const std::vector<double>* own_lp_point) {
  if (usersol_node_freq_ <= 0) return;
  if (clns_active_) return;  // CLNS search nodes are not tree nodes
  // The callback machinery is main-thread-only (addIncumbent asserts
  // !parallelLockActive()); dive() also runs on parallel workers, so the
  // query never runs there.  A plain user callback is skipped under the
  // lock, as upstream does.  The heuristic hook keeps its node cadence: the
  // cadence counts the evaluated open nodes of all workers, and a worker
  // that hits it defers the point to the main thread's next sync
  // (runDeferredNodeQueries).  With more than one worker every dive runs
  // under the lock, so without this the hook never saw a node point.
  const bool locked = parallelLockActive();
  if (locked && !mipsolver.callback_->mip_heuristic_hook) return;
  // Under the lock a heuristic dive (node_point == nullptr) publishes its
  // own LP's column values.  The serial search publishes getLp()'s there:
  // the master LP, which for a RENS/RINS dive on its copy (heurlp) is the
  // point of the node the heuristic started from, not the dive's.  Under
  // the lock getLp() belongs to another thread, so the dive's own point
  // stands in.  The calling worker owns own_lp_point.  A search without
  // one publishes nothing and does not take a cadence slot.
  const std::vector<double>* defer_src =
      locked ? (node_point ? node_point : own_lp_point) : nullptr;
  if (locked && (!defer_src || defer_src->empty())) return;
  if ((usersol_node_count_.fetch_add(1, std::memory_order_relaxed) + 1) %
          usersol_node_freq_ !=
      0)
    return;
  if (locked) {
    // Copied before taking the lock: the source is this worker's.
    DeferredNodeQuery q{depth, *defer_src};
    // (copies: std::min binds references, which would odr-use the members)
    const size_t max_points = kMaxDeferredNodeQueries;
    const size_t max_doubles = kMaxDeferredNodeDoubles;
    const size_t cap = std::max<size_t>(
        1, std::min(max_points, max_doubles / q.point.size()));
    std::lock_guard<std::mutex> lk(deferred_node_mx_);
    // Newest kept: an older point is staler (its node has moved on).
    while (deferred_node_queries_.size() >= cap) {
      deferred_node_queries_.pop_front();
      ++deferred_node_evicted_;
    }
    deferred_node_queries_.push_back(std::move(q));
    ++deferred_node_buffered_;
    return;
  }
  usersol_query_depth_ = depth;
  usersol_node_point_ = node_point;
  queryExternalSolution(mipsolver.solution_objective_,
                        kExternalMipSolutionQueryOriginDive);
  usersol_query_depth_ = -1;
  usersol_node_point_ = nullptr;
}

void HighsMipSolverData::runDeferredNodeQueries() {
  assert(!parallelLockActive());
  std::deque<DeferredNodeQuery> pending;
  {
    std::lock_guard<std::mutex> lk(deferred_node_mx_);
    pending.swap(deferred_node_queries_);
  }
  if (pending.empty()) return;
  // Newest first: the queue holds at most kMaxDeferredNodeQueries points
  // (the newest; older ones were evicted on arrival), so one sync replays
  // -- postsolve plus hook entry, with every worker waiting -- at most that
  // many, whatever the worker count and the pause interval.  The points may
  // be stale (their nodes branched or pruned since): they are warm starts
  // only, and every candidate is certified at the serial acceptance.  The
  // hook's own gates (warm-up, cadence over published points, pool,
  // backoff) decide what runs, as at -j 1.
  size_t done = 0;
  for (auto it = pending.rbegin(); it != pending.rend(); ++it, ++done) {
    if (checkLimits()) break;
    usersol_query_depth_ = it->depth;
    usersol_node_point_ = &it->point;
    queryExternalSolution(mipsolver.solution_objective_,
                          kExternalMipSolutionQueryOriginDive);
    usersol_query_depth_ = -1;
    usersol_node_point_ = nullptr;
  }
  std::lock_guard<std::mutex> lk(deferred_node_mx_);
  deferred_node_replayed_ += done;
  ++deferred_node_syncs_;
  deferred_node_max_per_sync_ =
      std::max<int64_t>(deferred_node_max_per_sync_, done);
  deferred_node_discarded_ += pending.size() - done;
}

// The presolved model's column boxes, mapped back to ORIGINAL space, for the
// external heuristics (published through the hook's data_out).
//
// VALIDITY -- what "presolve-valid" means for a BACK-MAP.  A box published
// here should hold at every feasible point of the ORIGINAL model, which is a
// stronger claim than "presolve kept an optimal solution".  The boxes are
// feasibility-valid EXCEPT for the known optimality-based reductions listed
// at the end of this comment.  Two kinds of presolve fact qualify:
//   * bound TIGHTENINGS while any complementarity pair is alive: HPresolve
//     then blocks every DUAL reduction (dominatedColumns, dualFixing,
//     singletonColStuffing, removeDependentFreeCols, ...: all gated on
//     hasComplementarity()), so each tightening is a feasibility consequence;
//   * FORCED removals: removedFixedCol (the bounds had collapsed) and the
//     substitution / doubleton / slack recoveries, which are equalities.
// NOT valid: a CHOSEN fixing (fixedColAtLower / AtUpper / AtZero), where
// presolve PICKED a value among several feasible ones.  The motivating case:
// a retired pair's mu loses member protection, its only row disappears, and
// the now EMPTY zero-cost column is fixed at its lower bound 0 -- "any value
// works" in the presolved model, but in the original model that mu can be
// positive at a feasible point (sing44_0_100: 12795 mu pins of this kind,
// violated by greedy's gate-accepted duals by up to 3.1e5).  The flag lives
// on the affine map (AffinePrimalMap::Expr::chosen) and contaminates every
// expression composed from a chosen column.  Also chosen: any column whose
// bounds carry an OPTIMALITY-based fixing that the postsolve stack records
// (markOptimalityFix -- the C5 redundancy release's lambda := 0, which would
// otherwise leave via removedFixedCol and look forced).  (The SD template
// remap may use chosen constants: it works in PRESOLVED space, whose feasible
// set already contains the choice.)
//
// KNOWN EXCEPTIONS, still published: bounds PROPAGATED from an
// optimality-based fixing (the fixing itself is tracked, its consequences
// are not), including those from parallel-column dominance fixings of
// non-members, and implied-integer rounding after convertImpliedInteger.
// Harmless for correctness -- every heuristic candidate is re-certified
// against orig_model_ -- but they can cost a heuristic a point.
//
// The boxes are computed ONCE, from the first presolve, and published only
// while pairs are alive (call site): a restart's presolve sees cutoff-driven
// fixings (the incumbent bound), which are optimality-conditional, so the
// boxes are deliberately NOT refreshed there.
//
// Per original column j, from the affine postsolve map
// (HighsPostsolveStack::buildAffinePrimalMap, x_orig = c + sum a_k w_k):
//   forced removal (no linear part)  -> [c, c]
//   identity / linear transform / multi-column affine recovery
//                                    -> interval of c + a'w over the presolved
//                                       column boxes
//   chosen (or composed from chosen), poisoned recovery (ForcingColumn /
//   DuplicateColumn) or no entry     -> the original bound
// always intersected with the original bounds, so never looser.  A crossed
// intersection (numerical) keeps the original bounds for that column.
void HighsMipSolverData::computeEffectiveOrigBounds() {
  eff_orig_bounds_computed_ = true;
  eff_orig_col_lower_.clear();
  eff_orig_col_upper_.clear();
  const HighsLp& orig = *mipsolver.orig_model_;
  const HighsLp& pres = *mipsolver.model_;
  if (pres.bilevel_.pairs.empty() && pres.bilevel_.row_pairs.empty()) return;
  const HighsInt n = orig.num_col_;
  const double t_start = mipsolver.timer_.read();
  std::vector<double> lo = orig.col_lower_, hi = orig.col_upper_;
  std::vector<HighsInt> cols(n);
  for (HighsInt j = 0; j < n; ++j) cols[j] = j;
  HighsInt n_chosen = 0, n_const_forced = 0, n_const_lower = 0,
           n_const_upper = 0, n_const_zero = 0, n_const_comp_forced = 0,
           n_const_comp_chosen = 0;
  presolve::HighsPostsolveStack::AffinePrimalMap amap;
  if (!postSolveStack.buildAffinePrimalMap(cols, amap)) return;
  for (const auto& kv : amap.expr) {
    const HighsInt j = kv.first;
    const auto& e = kv.second;
    if (j < 0 || j >= n || e.poisoned) continue;
    if (e.lin.empty()) {
      // census of the constant recoveries, by record kind (diagnostic)
      if (e.fix_type == (int)HighsBasisStatus::kNonbasic) ++n_const_forced;
      else if (e.fix_type == (int)HighsBasisStatus::kLower) ++n_const_lower;
      else if (e.fix_type == (int)HighsBasisStatus::kUpper) ++n_const_upper;
      else if (e.fix_type == (int)HighsBasisStatus::kZero) ++n_const_zero;
      else if (e.chosen) ++n_const_comp_chosen;
      else ++n_const_comp_forced;
    }
    if (e.chosen) {
      ++n_chosen;
      continue;  // a CHOSEN value is not a bound of the original model
    }
    double l = e.constant, u = e.constant;
    for (const auto& t : e.lin) {
      const HighsInt k = t.first;
      const double a = t.second;
      if (k < 0 || k >= pres.num_col_ || a == 0.0) continue;
      const double wl = pres.col_lower_[k], wu = pres.col_upper_[k];
      if (a > 0) {
        l = (l <= -kHighsInf || wl <= -kHighsInf) ? -kHighsInf : l + a * wl;
        u = (u >= kHighsInf || wu >= kHighsInf) ? kHighsInf : u + a * wu;
      } else {
        l = (l <= -kHighsInf || wu >= kHighsInf) ? -kHighsInf : l + a * wu;
        u = (u >= kHighsInf || wl <= -kHighsInf) ? kHighsInf : u + a * wl;
      }
    }
    const double nl = std::max(l, lo[j]);
    const double nu = std::min(u, hi[j]);
    if (nl > nu + mipsolver.options_mip_->primal_feasibility_tolerance)
      continue;  // numerically crossed: keep the original box
    lo[j] = std::min(nl, nu);
    hi[j] = nu;
  }
  eff_orig_col_lower_ = std::move(lo);
  eff_orig_col_upper_ = std::move(hi);
  if (beers::util::beers_verbose() ||
      beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[eff-bounds] effective boxes for %d original columns "
                 "(%.2fs); constant recoveries: removedFixedCol %d, "
                 "fixedColAtLower %d, AtUpper %d, AtZero %d, composed forced "
                 "%d, composed chosen %d; %d chosen expression(s) skipped\n",
                 (int)n, mipsolver.timer_.read() - t_start,
                 (int)n_const_forced, (int)n_const_lower,
                 (int)n_const_upper, (int)n_const_zero,
                 (int)n_const_comp_forced, (int)n_const_comp_chosen,
                 (int)n_chosen);
}

bool HighsMipSolverData::userSolutionCertifierCallback(
    void* mipdata, const std::vector<double>& sol) {
  HighsMipSolverData& md = *static_cast<HighsMipSolverData*>(mipdata);
  // The certification's deterministic cost -- the dual-repair LP's simplex
  // ticks -- reported back to the caller (HighsCallbackInput::
  // user_solution_cert_ticks), so it can budget certifications in work
  // rather than wall time.
  const double ticks0 = md.user_solution_cleanup_worker_.ticks();
  const bool ok = md.certifyUserSolution(sol);
  if (md.mipsolver.callback_)
    md.mipsolver.callback_->data_in.user_solution_cert_ticks +=
        md.user_solution_cleanup_worker_.ticks() - ticks0;
  return ok;
}

// The acceptance gate for a candidate user solution, as a question that can be
// asked before the injection is spent.  Everything that decides whether a
// point can become an incumbent lives here -- the original-space feasibility
// check and, for a point whose DUAL block is the only thing wrong with it, the
// re-derivation that rescues it -- so a caller with several candidates can put
// each one to the real gate and move on to the next when the answer is no.
// The incumbent gate (addIncumbent) is deliberately NOT part of it: it mutates
// the search, and a certified point that it declines for not improving cannot
// be beaten by anything behind it anyway.
bool HighsMipSolverData::certifyUserSolution(
    const std::vector<double>& user_solution) {
  // A point is certified column by column against the original model, so
  // one of another width cannot be read at all: decline it.  (A point
  // written for a model without some of this model's columns is the
  // typical case.)
  if (user_solution.size() !=
      static_cast<size_t>(mipsolver.orig_model_->num_col_)) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                 "User solution has %d entries, the model has %d columns: "
                 "ignored\n",
                 int(user_solution.size()),
                 int(mipsolver.orig_model_->num_col_));
    return false;
  }
  // Same point as last time: reuse the verdict rather than re-solving the
  // repair LP (see UserSolutionCertification).
  if (user_solution_cert_.valid && user_solution_cert_.point == user_solution)
    return user_solution_cert_.accepted;
  user_solution_cert_.valid = true;
  user_solution_cert_.point = user_solution;
  user_solution_cert_.accepted = false;
  user_solution_cert_.repaired = false;
  user_solution_cert_.repair_residual = kHighsInf;
  user_solution_cert_.reduced.clear();
  user_solution_cert_.objective = 0;

  // Objective is assumed to be original_offset +
  // (original_c)^T(original_x), but MIP solver bounds are based on the
  // reduced objective (reduced_c)^T(reduced_x)
  //
  // Now, original_sense*[reduced_offset + (reduced_c)^T(reduced_x)] is an
  // objective in the original space, so
  //
  // f0 + c0^Tx0 = s*(f1 + c1^Tx1)
  //
  // where 0 => original; 1 => reduced
  //
  // This allows the reduced objective value to be deduced as
  //
  // c1^Tx1 = s*(f0 + c0^Tx0) - f1
  //
  // (reduced_c)^T(reduced_x) = original_sense*[original_offset +
  // (original_c)^T(original_x) - reduced_offset]
  double bound_violation_ = 0;
  double row_violation_ = 0;
  double integrality_violation_ = 0;
  double complementarity_violation_ = 0;
  HighsCDouble user_solution_quad_objective_value = 0;
  const bool feasible = mipsolver.solutionFeasible(
      mipsolver.orig_model_, user_solution, nullptr, bound_violation_,
      row_violation_, integrality_violation_, complementarity_violation_,
      user_solution_quad_objective_value);
  double user_solution_objective_value =
      double(user_solution_quad_objective_value);
  std::vector<double> reduced_user_solution =
      postSolveStack.getReducedPrimalSolution(user_solution);
  // Set when the dual re-derivation below produced a candidate that
  // passes the SAME gate that rejected the original, so the outcome can
  // be reported once, after addIncumbent has had its say.
  bool repaired = false;
  double repair_residual = kHighsInf;
  // Why the repair did not save the candidate, for the discard report.
  const char* repair_note = "";
  if (!feasible) {
    // The candidate's DUALS came from a model that is not this one: a
    // heuristic that solves the follower independently returns whichever
    // optimal dual basis its own LP landed on, which need not respect the
    // KKT model's dual-side presolve pins (dead rows, released bounds,
    // duality-fixed sides, elastic lambda pins, dominated bounds).  Its
    // PRIMAL part is usually fine -- often the optimum.  So do not throw
    // the candidate away: re-derive the duals at this fixed (x, y) and
    // re-certify.  See LambdaCleanup::repairAtFixedPrimal.
    // Re-deriving duals can only fix violations in the DUAL block -- bound
    // violations on pinned duals, stationarity rows, complementarity.  An
    // INTEGRALITY violation is on an integer, hence primal, column and is
    // out of reach, so do not pay for the LP there.
    //
    // The tolerance is read from mipsolver.options_mip_ rather than
    // mipdata's feastol mirror, because it is the CERTIFICATION gate's
    // tolerance that has to govern here -- the same one
    // repairAtFixedPrimal builds its fixings and its residual test
    // against (see the contract in LambdaCleanup.h).
    const double certtol = mipsolver.options_mip_->mip_feasibility_tolerance;
    // Provisional: the reasons it could not even be attempted.  If it does
    // run, the note is replaced by what the LP actually said, so an
    // iteration-limit-out is never reported as a proof about the point.
    const bool repair_on =
        mipsolver.options_mip_->bilevel_user_solution_dual_repair;
    repair_note = !repair_on ? "disabled"
                  : !lambda_cleanup_.built
                      ? lambda_cleanup_.notBuiltReason()
                  : integrality_violation_ > certtol
                      ? "integrality violation is out of its reach"
                      : "not attempted";
    if (repair_on && lambda_cleanup_.built &&
        integrality_violation_ <= certtol) {
      // A separate vector: repairAtFixedPrimal reads `sol` while it
      // builds the LP and writes the result at the end, so the two must
      // not alias, and a failed repair must leave the candidate's own
      // values intact for the report below.
      std::vector<double> repaired_reduced = reduced_user_solution;
      const bool lp_ok = lambda_cleanup_.repairAtFixedPrimal(
          *this, reduced_user_solution, user_solution_cleanup_worker_,
          repaired_reduced, repair_residual);
      // Report what the LP ACTUALLY said.  An infinite residual covers
      // three different outcomes -- the iteration limit (no verdict), a
      // proven-infeasible column system (this point has no KKT completion at
      // all) and a setup failure -- and calling all three "no verdict" both
      // hides a real proof and lets an iteration-limit-out read as one.
      repair_note = lambda_cleanup_.repairNote();
      if (lp_ok) {
        // Re-certify in the ORIGINAL space, with the same function and
        // the same tolerance that rejected the candidate a few lines up.
        // The auxiliary LP measures the closure rows in the REDUCED
        // space; postsolve reconstructs eliminated rows and columns from
        // them, so a reduced-space residual is a proxy, not the verdict.
        // Running the real gate costs one postsolve on a path that only
        // fires for an already-rejected candidate, and it makes the
        // contract exact: the repair is accepted only if the repaired
        // point passes the identical test the original failed.
        HighsSolution repaired_solution;
        repaired_solution.col_value = repaired_reduced;
        repaired_solution.value_valid = true;
        postSolveStack.undoPrimal(*mipsolver.options_mip_, repaired_solution);
        calculateRowValuesQuad(*mipsolver.orig_model_, repaired_solution);
        double repaired_bound_violation = 0;
        double repaired_row_violation = 0;
        double repaired_integrality_violation = 0;
        double repaired_complementarity_violation = 0;
        HighsCDouble repaired_quad_objective_value = 0;
        if (mipsolver.solutionFeasible(
                mipsolver.orig_model_, repaired_solution.col_value,
                &repaired_solution.row_value, repaired_bound_violation,
                repaired_row_violation, repaired_integrality_violation,
                repaired_complementarity_violation,
                repaired_quad_objective_value)) {
          repaired = true;
          reduced_user_solution = std::move(repaired_reduced);
          // The re-derived duals are a different point, so its objective
          // is re-read rather than inherited (dual columns are cost-free
          // in the presolved model, but postsolve can reconstruct
          // eliminated columns -- with their original cost -- from them).
          user_solution_objective_value = double(repaired_quad_objective_value);
        } else {
          // Reported below with the ORIGINAL violations; the repaired
          // point is dropped rather than handed on, so a still-infeasible
          // repair can never be stored as the reported solution.
          if (reportCandidate(mipsolver)) {
            highsLogUser(mipsolver.options_mip_->log_options,
                         HighsLogType::kWarning,
                         "%s: re-derived duals (stationarity "
                         "residual %.4g) still violate the original model: bound "
                         "= %.4g; row = %.4g; complementarity = %.4g\n",
                         internalHeuristicCandidate(mipsolver)
                             ? "Heuristic candidate" : "User-supplied solution",
                         repair_residual, repaired_bound_violation,
                         repaired_row_violation,
                         repaired_complementarity_violation);
          }
        }
      }
    }
    if (!repaired) {
      if (reportCandidate(mipsolver)) {
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kWarning,
                     "%s with objective %g has "
                     "violations: bound = %.4g; integrality = %.4g; row = "
                     "%.4g; complementarity = %.4g (dual re-derivation: "
                     "%s)\n",
                     internalHeuristicCandidate(mipsolver)
                         ? "Heuristic candidate" : "User-supplied solution",
                     user_solution_objective_value, bound_violation_,
                     integrality_violation_, row_violation_,
                     complementarity_violation_, repair_note);
      }
      return false;
    }
  }
  user_solution_cert_.accepted = true;
  user_solution_cert_.reduced = std::move(reduced_user_solution);
  user_solution_cert_.objective = user_solution_objective_value;
  user_solution_cert_.repaired = repaired;
  user_solution_cert_.repair_residual = repair_residual;
  return true;
}

// The terminal footer's tree snapshot (and BEERS_BNB_PLOT's data point), four
// times a second, whether or not a table row prints: between rows it is what
// shows the search moving.  Called from printDisplayLine and, so that a long
// dive does not freeze it, after every node the serial search evaluates --
// `unflushed_nodes` is that search's count not yet added to num_nodes.
// Cheap when not due: a timer read and a comparison.
void HighsMipSolverData::publishTreeSnapshot(const int solution_source,
                                             const int64_t unflushed_nodes) {
  if (mipsolver.submip || root_eval_active_ ||
      mipsolver.options_mip_->timeless_log ||
      !mipsolver.model_->bilevel_.from_bilevel_driver())
    return;
  const double now = mipsolver.timer_.read();
  if (now - last_footer_time_ < 0.25 &&
      solution_source == kSolutionSourceNone)
    return;
  if (!beers::util::log_tree_view()) return;
  {
    last_footer_time_ = now;
    const int64_t shown_nodes = num_nodes + unflushed_nodes;
    double flb, fub;
    const double fgap = 1e2 * limitsToGap(lower_bound, upper_bound, flb, fub);
    char gap_s[32];
    if (fgap >= 9999.)
      std::snprintf(gap_s, sizeof(gap_s), "gap large");
    else
      std::snprintf(gap_s, sizeof(gap_s), "gap %.2f%%", fgap);
    // What a reader wants at a glance first: incumbent, bound, gap (the
    // clocks are the footer's own), then how far the tree has come.
    const int sense = (int)mipsolver.orig_model_->sense_;
    const std::string inc_s =
        upper_bound != kHighsInf
            ? highsFormatToString("incumbent %.10g", sense * fub) +
                  (has_follower_obj_
                       ? highsFormatToString(" \u00b7 follower %.10g",
                                             follower_obj_)
                       : std::string())
            : std::string("no incumbent");
    char b[240] = "";
    if (beers::util::log_tree_view()) {
      // The tree view's table carries the figures: the footer keeps only
      // the stage and its clocks.
    } else
      std::snprintf(b, sizeof(b),
                    "%s \u00b7 bound %.10g \u00b7 %s \u00b7 %s nodes",
                    inc_s.c_str(), sense * flb, gap_s,
                    convertToPrintString(shown_nodes).data());
    beers::util::log_footer_detail(b);
    // The source letter marks the incumbent's step on the chart and its row
    // in the chart's table -- only for a STRICT improvement: HiGHS also
    // reports solutions that merely tie the incumbent.
    // "Strict" beyond round-off: a tie can come back smaller in the last
    // digits, below what the table shows (1e-9 relative).
    const bool improving =
        solution_source != kSolutionSourceNone &&
        (last_plot_ub_ == kHighsInf ||
         upper_bound <
             last_plot_ub_ - 1e-9 * std::max(1.0, std::fabs(last_plot_ub_)));
    if (improving) last_plot_ub_ = upper_bound;
    const std::string src_s =
        improving ? solutionSourceToString(solution_source) : std::string();
    const size_t src_at = src_s.find_first_not_of(' ');
    beers::util::log_plot_point(
        sense * flb, sense * fub, upper_bound != kHighsInf, fgap,
        (long long)shown_nodes,
        src_at == std::string::npos ? '\0' : src_s[src_at],
        src_at == std::string::npos
            ? std::string()
            : solutionSourceToString(solution_source, false),
        // Under the async tree the open nodes live in the workers' queues:
        // the driver's pause sets the count, as for the tree table.
        (long long)(display_open_nodes_override_ >= 0
                        ? display_open_nodes_override_
                        : nodequeue.numActiveNodes()));
  }
}

namespace beers {
namespace mip {

// The repair LP's settings.  Every setting has a neutral meaning; the
// limits (wall time, work cap) are per solve (transformNewIntegerFeasible-
// Solution).
static LpSettings repairLpSettings(const HighsMipSolver& mipsolver) {
  LpSettings settings;
  settings.output = LpToggle::kOff;
  // Set primal feasibility tolerance for LP solves according to
  // mip_feasibility_tolerance. Interestingly, dual feasibility
  // tolerance not set to smaller tolerance as in
  // HighsLpRelaxationconstructor.
  double mip_primal_feasibility_tolerance =
      mipsolver.options_mip_->mip_feasibility_tolerance;
  if (!mipsolver.orig_model_->bilevel_.row_pairs.empty())
    // A row forced active for a complementarity pair has no single
    // column to snap to an exact value afterward, unlike a fixed column --
    // its residual is whatever slack the LP's own tolerance allows. Give
    // it headroom under mip_feasibility_tolerance by keeping HiGHS's own
    // (tighter) default here instead of loosening to match, so the
    // residual lands well clear of the edge instead of right on it.
    mip_primal_feasibility_tolerance =
        std::min(mip_primal_feasibility_tolerance, 1e-7);
  settings.primal_feasibility_tolerance = mip_primal_feasibility_tolerance;
  // Presolve is the LP's choice (HiGHS: "choose") unless only root
  // presolve is allowed.
  if (mipsolver.options_mip_->mip_root_presolve_only)
    settings.presolve = LpToggle::kOff;
  // Until a good decision can be made on whether to use simplex or
  // IPX to solve an LP without a basis, use simplex
  settings.method = LpMethod::kDualSimplex;
  // Serial, on whichever thread publishes the solution.
  settings.threads = LpThreads::kSerial;
  return settings;
}

// A new repair LP: orig_model_ with integrality and the complementarity
// pairs cleared (the repair enforces complementarity through its pinned
// bounds, and solutionFeasible re-checks it on the result) and the given
// bounds.  nullptr when no LP could be set up (the repair then fails).
std::unique_ptr<BeersObjectLp> newRepairLp(
    const HighsMipSolver& mipsolver, const std::vector<double>& col_lower,
    const std::vector<double>& col_upper, const std::vector<double>& row_lower,
    const std::vector<double>& row_upper) {
  // The repair LP is a routed LP: its cold solve carries the cold hint
  // (with bilevel_node_lp_cold_solves), its re-solves the auxiliary hint
  // (solve_repair), tallied in the repair row.
  const HighsOptions& options = *mipsolver.options_mip_;
  std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
  lp->setUpRouted(options);
  // The node route alone: the repair LP carries no cleanup hint.
  lp->setAuxiliaryRoutes(LpRouteClass::kRepair);
  // The MIP's minimal solve entry (optimizeLp) and the profiling target it
  // dereferences.
  lp->setRunEntry(false);
  lp->highs().setProfiling(mipsolver.profiling_);
  if (lp->configure(repairLpSettings(mipsolver)) == LpReturn::kError)
    return nullptr;
  HighsLp model = *mipsolver.orig_model_;
  model.integrality_.clear();
  model.bilevel_.pairs.clear();
  model.bilevel_.row_pairs.clear();
  model.col_lower_ = col_lower;
  model.col_upper_ = col_upper;
  model.row_lower_ = row_lower;
  model.row_upper_ = row_upper;
  if (lp->loadLp(std::move(model)) == LpReturn::kError) return nullptr;
  return lp;
}

}  // namespace mip
}  // namespace beers
