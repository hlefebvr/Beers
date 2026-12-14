/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: complementarity pair
// values and verdicts (the addIncumbent acceptance gate, the original-space
// pair check, the LP-solution scans that trigger root separation).  The
// forked beers/forked/mip/HighsMipSolverData.cpp keeps the upstream members.
#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

#include "beers/core/feature_controls.h"
#include "beers/mip/ComplementarityPairCheck.h"
#include "lp_data/HighsLpUtils.h"
#include "mip/HighsMipSolverData.h"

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
