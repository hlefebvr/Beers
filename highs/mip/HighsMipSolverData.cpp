/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsMipSolverData.h"

#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <random>
#include <sstream>

#include "../extern/pdqsort/pdqsort.h"
#include "bilevel/core/det_effort.hpp"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCutSafety.h"
#include "mip/HighsMipHeuristicHook.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "mip/HighsSdRootAggregate.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "presolve/HPresolve.h"
#include "util/HighsIntegers.h"

namespace {
// LEVERAGE-PROMOTED BRANCHING knobs (see the promotion block at the end of
// complementarityRootProbe).  HBS_BRANCH_LEVERAGE_MAX=0 turns the feature off
// entirely (and with it the per-pair min(zA,zB) harvest).
size_t complLeverageMax() {
  static const size_t v = [] {
    const char* p = std::getenv("HBS_BRANCH_LEVERAGE_MAX");
    if (!p) return size_t{8};
    const long x = std::atol(p);
    return x <= 0 ? size_t{0} : (size_t)x;
  }();
  return v;
}
double complLeverageFrac() {
  static const double v = [] {
    const char* p = std::getenv("HBS_BRANCH_LEVERAGE_FRAC");
    // 0.3, not 0.1: measured on the full curated sweep (leverage-300).  A pair
    // that only just clears the gate is not a leverage pair, it is noise, and
    // branching on it costs a worse tree.  The separation is wide and was
    // measured per instance -- the harmful lseu-0.900000 pair drops out between
    // 0.1 and 0.2, while both useful pairs (mushroom-best, neos-2978193-inde)
    // survive to 0.5 and only drop between 0.5 and 0.8.  Anything in [0.2, 0.5]
    // keeps every win and sheds the loss; 0.3 is the midpoint.
    return p ? std::atof(p) : 0.3;
  }();
  return v;
}
// One-shot snapshot of the HBS_PROBE_* experiment-knob family for the
// complementarity probe (probePass and its drivers). Latched per process on
// first use -- the same per-process latching the former per-knob function-local
// statics gave -- so every consumer reads one consistent set of values.
// Each field preserves its knob's exact historical parse and default; the
// per-knob semantics are documented at the use sites.
// Not consolidated here (deliberately): HBS_PROBE_DEPTH2/DEPTH3, which the
// depth-2 diagnostic re-reads per call (its zero-cost-when-unset gate), and
// the non-probe HIGHS_COMPL_PROBE_* family.
struct ProbeEnvConfig {
  bool trace;          // HBS_PROBE_TRACE: probe tracing/time-split diagnostics
  bool perturb;        // HBS_PROBE_PERTURB: probe-LP cost perturbation (dflt on)
  double futility_secs;  // HBS_PROBE_FUTILITY: futility-gate effort-seconds
  int witness_mode;    // HBS_PROBE_WITNESS: 0=off, 1=count-only, 2=skip the LP
  size_t witness_cap;  // HBS_PROBE_WITNESS_CAP: witness ring size (min 1)
  int frozen_base;     // HBS_PROBE_FROZEN_BASE: 1=rewind always, 2=refutes only
  int skip_dual_lp;    // HBS_PROBE_SKIP_DUAL_LP: 0=off, 1=frozen-gated, 2=all
  bool side_stats;     // HBS_PROBE_SIDE_STATS: per-block forced-solve stats
  int eval_prop_mode;  // HBS_PROBE_EVALPROP: 2=adaptive (dflt), 1=always, 0=off
  int dec_prop;        // HBS_PROBE_DECPROP: propagate every N-th decision
  bool adapt;          // HBS_PROBE_ADAPT: per-side explore-then-commit (dflt on)
  bool stream;         // HBS_PROBE_STREAM: bg probe streams fixings (dflt on)
  bool zorder;         // HBS_PROBE_ZORDER: z-history re-sweep order (dflt on)
  bool rootlb;         // HBS_PROBE_ROOTLB: improving-lb by-product (dflt on)
  bool dualproof;      // HBS_PROBE_DUALPROOF: dual-proof by-product (dflt on)
};
const ProbeEnvConfig& probeEnv() {
  static const ProbeEnvConfig cfg = [] {
    ProbeEnvConfig c;
    auto flagSet = [](const char* name) {  // set at all -> true
      return std::getenv(name) != nullptr;
    };
    auto flagDefaultOn = [](const char* name) {  // unset or nonzero -> true
      const char* p = std::getenv(name);
      return !p || std::atoi(p) != 0;
    };
    auto intKnob = [](const char* name, int dflt) {
      const char* p = std::getenv(name);
      return p ? std::atoi(p) : dflt;
    };
    c.trace = flagSet("HBS_PROBE_TRACE");
    c.perturb = flagDefaultOn("HBS_PROBE_PERTURB");
    {
      const char* p = std::getenv("HBS_PROBE_FUTILITY");
      c.futility_secs = p ? std::atof(p) : 30.0;
    }
    c.witness_mode = intKnob("HBS_PROBE_WITNESS", 0);
    {
      const char* p = std::getenv("HBS_PROBE_WITNESS_CAP");
      c.witness_cap = p ? (size_t)std::max(1L, std::atol(p)) : (size_t)48;
    }
    c.frozen_base = intKnob("HBS_PROBE_FROZEN_BASE", 0);
    c.skip_dual_lp = intKnob("HBS_PROBE_SKIP_DUAL_LP", 0);
    c.side_stats = flagSet("HBS_PROBE_SIDE_STATS");
    c.eval_prop_mode = intKnob("HBS_PROBE_EVALPROP", 2);
    c.dec_prop = intKnob("HBS_PROBE_DECPROP", 8);
    c.adapt = flagDefaultOn("HBS_PROBE_ADAPT");
    c.stream = flagDefaultOn("HBS_PROBE_STREAM");
    c.zorder = flagDefaultOn("HBS_PROBE_ZORDER");
    c.rootlb = flagDefaultOn("HBS_PROBE_ROOTLB");
    c.dualproof = flagDefaultOn("HBS_PROBE_DUALPROOF");
    return c;
  }();
  return cfg;
}
}  // namespace

HighsMipSolverData::HighsMipSolverData(HighsMipSolver& mipsolver)
    : mipsolver(mipsolver),
      lps(1, HighsLpRelaxation(mipsolver)),
      domains(1, HighsDomain(mipsolver)),
      pseudocosts(1),
      parallel_lock(false),
      heuristics(mipsolver),
      cliquetable(mipsolver.numCol()),
      implications(mipsolver),
      objectiveFunction(mipsolver),
      presolve_status(HighsPresolveStatus::kNotSet),
      cliquesExtracted(false),
      rowMatrixSet(false),
      analyticCenterComputed(false),
      analyticCenterStatus(HighsModelStatus::kNotset),
      detectSymmetries(false),
      numRestarts(0),
      numRestartsRoot(0),
      numCliqueEntriesAfterPresolve(0),
      numCliqueEntriesAfterFirstPresolve(0),
      feastol(0.0),
      epsilon(0.0),
      heuristic_effort(0.0),
      dispfreq(0),
      firstlpsolobj(-kHighsInf),
      rootlpsolobj(-kHighsInf),
      complrootlpobj(-kHighsInf),
      complprobeupperlimit(kHighsInf),
      complprobetime(0.0),
      numintegercols(0),
      maxTreeSizeLog2(0),
      pruned_treeweight(0),
      avgrootlpiters(0.0),
      disptime(0.0),
      last_disptime(0.0),
      firstrootlpiters(0),
      num_nodes(0),
      num_leaves(0),
      num_leaves_before_run(0),
      num_nodes_before_run(0),
      total_repair_lp(0),
      total_repair_lp_feasible(0),
      total_repair_lp_iterations(0),
      total_lp_iterations(0),
      heuristic_lp_iterations(0),
      sepa_lp_iterations(0),
      sb_lp_iterations(0),
      total_lp_iterations_before_run(0),
      heuristic_lp_iterations_before_run(0),
      sepa_lp_iterations_before_run(0),
      sb_lp_iterations_before_run(0),
      num_disp_lines(0),
      numImprovingSols(0),
      lower_bound(-kHighsInf),
      upper_bound(kHighsInf),
      upper_limit(kHighsInf),
      optimality_limit(kHighsInf),
      debugSolution(mipsolver) {
  conflictpools.emplace_back(5 * mipsolver.options_mip_->mip_pool_age_limit,
                             mipsolver.options_mip_->mip_pool_soft_limit);
  cutpools.emplace_back(mipsolver.numCol(),
                        mipsolver.options_mip_->mip_pool_age_limit,
                        mipsolver.options_mip_->mip_pool_soft_limit, 0);
  getDomain().addCutpool(getCutPool());
  getDomain().addConflictPool(getConflictPool());
  cliquetable.setAllowParallel(!mipsolver.submip);
}

std::string HighsMipSolverData::solutionSourceToString(
    const int solution_source, const bool code) const {
  if (solution_source == kSolutionSourceNone) {
    if (code) return " ";
    return "None";
    //  } else if (solution_source == kSolutionSourceInitial) {
    //    if (code) return "0";
    //    return "Initial";
  } else if (solution_source == kSolutionSourceBranching) {
    if (code) return "B";
    return "Branching";
  } else if (solution_source == kSolutionSourceCentralRounding) {
    if (code) return "C";
    return "Central rounding";
  } else if (solution_source == kSolutionSourceFeasibilityPump) {
    if (code) return "F";
    return "Feasibility pump";
  } else if (solution_source == kSolutionSourceHeuristic) {
    if (code) return "H";
    return "Heuristic";
  } else if (solution_source == kSolutionSourceShifting) {
    if (code) return "I";
    return "Shifting";
  } else if (solution_source == kSolutionSourceFeasibilityJump) {
    if (code) return "J";
    return "Feasibility jump";
  } else if (solution_source == kSolutionSourceSubMip) {
    if (code) return "L";
    return "Sub-MIP";
  } else if (solution_source == kSolutionSourceEmptyMip) {
    if (code) return "P";
    return "Empty MIP";
  } else if (solution_source == kSolutionSourceRandomizedRounding) {
    if (code) return "R";
    return "Randomized rounding";
  } else if (solution_source == kSolutionSourceSolveLp) {
    if (code) return "S";
    return "Solve LP";
  } else if (solution_source == kSolutionSourceEvaluateNode) {
    if (code) return "T";
    return "Evaluate node";
  } else if (solution_source == kSolutionSourceUnbounded) {
    if (code) return "U";
    return "Unbounded";
  } else if (solution_source == kSolutionSourceUserSolution) {
    if (code) return "X";
    return "User solution";
  } else if (solution_source == kSolutionSourceHighsSolution) {
    if (code) return "Y";
    return "HiGHS solution";
  } else if (solution_source == kSolutionSourceZiRound) {
    if (code) return "Z";
    return "ZI Round";
  } else if (solution_source == kSolutionSourceTrivialZ) {
    if (code) return "z";
    return "Trivial zero";
  } else if (solution_source == kSolutionSourceTrivialL) {
    if (code) return "l";
    return "Trivial lower";
  } else if (solution_source == kSolutionSourceTrivialU) {
    if (code) return "u";
    return "Trivial upper";
  } else if (solution_source == kSolutionSourceTrivialP) {
    if (code) return "p";
    return "Trivial point";
  } else if (solution_source == kSolutionSourceCleanup) {
    if (code) return " ";
    return "";
  } else {
    printf("HighsMipSolverData::solutionSourceToString: Unknown source = %d\n",
           solution_source);
    assert(0 == 111);
    if (code) return "*";
    return "None";
  }
}

bool HighsMipSolverData::checkSolution(
    const std::vector<double>& solution) const {
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    if (solution[i] < mipsolver.model_->col_lower_[i] - feastol) return false;
    if (solution[i] > mipsolver.model_->col_upper_[i] + feastol) return false;
    if (mipsolver.isColInteger(i) && fractionality(solution[i]) > feastol)
      return false;
  }

  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    double rowactivity = 0.0;

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];

    for (HighsInt j = start; j != end; ++j)
      rowactivity += solution[ARindex_[j]] * ARvalue_[j];

    if (rowactivity > mipsolver.rowUpper(i) + feastol) return false;
    if (rowactivity < mipsolver.rowLower(i) - feastol) return false;
  }

  return true;
}

HighsMipSolverData::ComplementarityPairValue
HighsMipSolverData::complementarityPairValue(
    HighsInt index, const std::vector<double>& colvalue,
    const HighsDomain* clampdom) const {
  ComplementarityPairValue value;
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  const HighsInt numcol = static_cast<HighsInt>(colvalue.size());
  // See the header: with a clamp domain the point is first pushed back inside
  // that domain, so a value the node has already fixed cannot report a
  // violation.
  auto colVal = [&](HighsInt col) {
    const double v = colvalue[col];
    if (!clampdom || col >= (HighsInt)clampdom->col_lower_.size()) return v;
    return std::max(clampdom->col_lower_[col],
                    std::min(v, clampdom->col_upper_[col]));
  };

  if (index < (HighsInt)pairs.size()) {
    const auto& pair = pairs[index];
    value.primal_col = pair.first;
    value.dual_col = pair.second;
    if (pair.first < 0 || pair.second < 0 || pair.first >= numcol ||
        pair.second >= numcol)
      return value;
    // The primal side is the column's residual from the pair's reference
    // bound (see HighsComplementarityPair); bound_val == 0 with lower side
    // reproduces the historic "residual = value" exactly.  The pin the
    // primal-tight child imposes is recorded alongside, mirroring the
    // row-pair fields below.
    value.col_value = colVal(pair.first);
    value.primal = pair.at_upper ? pair.bound_val - value.col_value
                                 : value.col_value - pair.bound_val;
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
    double activity = 0.0;
    for (HighsInt k = ARstart_[row]; k < ARstart_[row + 1]; ++k)
      activity += ARvalue_[k] * colVal(ARindex_[k]);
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
    // HighsComplementarityRowPair): the primal-tight child must make the
    // ORIGINAL row active AT THAT BOUND.  An upper-side pair's child raises
    // row_lower to it, a lower-side pair's child lowers row_upper.
    value.row_activity = activity;
    value.primal = pair.at_upper ? pair.bound_val - activity
                                 : activity - pair.bound_val;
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

  bool feasible = true;
  const HighsInt numpairs = numComplementarityPairs();
  for (HighsInt i = 0; i < numpairs; ++i) {
    const ComplementarityPairValue value = complementarityPairValue(i, colvalue);
    if (!value.valid) continue;
    if (max_violation) *max_violation = std::max(*max_violation, value.violation);
    if (value.violation > feastol) {
      feasible = false;
      if (num_violated) ++*num_violated;
      if (!full_sweep) return false;
    }
  }
  return feasible;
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
  const HighsSolution& sol = lp.getLpSolver().getSolution();
  for (const auto& pair : pairs) {
    // s side violated when its RESIDUAL from the pair's reference bound is
    // positive (== value for the historic lower-side-at-zero pairs)
    const double s_res = pair.at_upper
                             ? pair.bound_val - sol.col_value[pair.first]
                             : sol.col_value[pair.first] - pair.bound_val;
    if (s_res > feastol && sol.col_value[pair.second] > feastol) return true;
  }
  const HighsLp& lplp = lp.getLpSolver().getLp();
  if ((HighsInt)sol.row_value.size() == lplp.num_row_) {
    for (const auto& pair : row_pairs) {
      if (pair.first < 0 || pair.first >= lplp.num_row_) continue;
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

std::vector<std::tuple<HighsInt, HighsInt, double>>
HighsMipSolverData::getInfeasibleRows(
    const std::vector<double>& solution) const {
  std::vector<std::tuple<HighsInt, HighsInt, double>> infeasibleRows;
  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];

    HighsCDouble row_activity_quad = 0.0;
    for (HighsInt j = start; j != end; ++j)
      row_activity_quad +=
          static_cast<HighsCDouble>(solution[ARindex_[j]]) * ARvalue_[j];

    double row_activity = static_cast<double>(row_activity_quad);
    if (row_activity > mipsolver.rowUpper(i) + feastol) {
      double difference = std::abs(row_activity - mipsolver.rowUpper(i));
      infeasibleRows.push_back({i, +1, difference});
    }
    if (row_activity < mipsolver.rowLower(i) - feastol) {
      double difference = std::abs(mipsolver.rowLower(i) - row_activity);
      infeasibleRows.push_back({i, -1, difference});
    }
  }
  return infeasibleRows;
}

bool HighsMipSolverData::trySolution(const std::vector<double>& solution,
                                     const int solution_source) {
  if (int(solution.size()) != mipsolver.numCol()) return false;

  HighsCDouble obj = 0;

  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    if (solution[i] < mipsolver.model_->col_lower_[i] - feastol) return false;
    if (solution[i] > mipsolver.model_->col_upper_[i] + feastol) return false;
    if (mipsolver.isColInteger(i) && fractionality(solution[i]) > feastol)
      return false;

    obj += mipsolver.colCost(i) * solution[i];
  }

  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    double rowactivity = 0.0;

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];

    for (HighsInt j = start; j != end; ++j)
      rowactivity += solution[ARindex_[j]] * ARvalue_[j];

    if (rowactivity > mipsolver.rowUpper(i) + feastol) return false;
    if (rowactivity < mipsolver.rowLower(i) - feastol) return false;
  }

  return addIncumbent(solution, double(obj), solution_source);
}

bool HighsMipSolverData::solutionRowFeasible(
    const std::vector<double>& solution) const {
  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    HighsCDouble c_double_rowactivity = HighsCDouble(0.0);

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];

    for (HighsInt j = start; j != end; ++j)
      c_double_rowactivity +=
          static_cast<HighsCDouble>(solution[ARindex_[j]]) * ARvalue_[j];

    double rowactivity = double(c_double_rowactivity);
    if (rowactivity > mipsolver.rowUpper(i) + feastol) return false;
    if (rowactivity < mipsolver.rowLower(i) - feastol) return false;
  }
  return true;
}

HighsModelStatus HighsMipSolverData::trivialHeuristics() {
  //  printf("\nHighsMipSolverData::trivialHeuristics() Number of continuous
  //  columns is %d\n",
  //	 int(continuous_cols.size()));
  if (continuous_cols.size() > 0) return HighsModelStatus::kNotset;
  const HighsInt num_try_heuristic = 4;
  const std::vector<int> heuristic_source = {
      kSolutionSourceTrivialZ, kSolutionSourceTrivialL, kSolutionSourceTrivialU,
      kSolutionSourceTrivialP};

  std::vector<double> col_lower = mipsolver.model_->col_lower_;
  std::vector<double> col_upper = mipsolver.model_->col_upper_;
  const std::vector<double>& row_lower = mipsolver.model_->row_lower_;
  const std::vector<double>& row_upper = mipsolver.model_->row_upper_;
  const HighsSparseMatrix& matrix = mipsolver.model_->a_matrix_;
  // Determine the following properties, according to which some
  // trivial heuristics are duplicated or fail immediately
  bool all_integer_lower_non_positive = true;
  bool all_integer_lower_zero = true;
  bool all_integer_lower_finite = true;
  bool all_integer_upper_finite = true;
  for (HighsInt integer_col = 0; integer_col < numintegercols; integer_col++) {
    HighsInt iCol = integer_cols[integer_col];
    // Round bounds in to nearest integer
    col_lower[iCol] = std::ceil(col_lower[iCol]);
    col_upper[iCol] = std::floor(col_upper[iCol]);
    const bool legal_bounds =
        col_lower[iCol] <= col_upper[iCol] && col_lower[iCol] < kHighsInf &&
        col_upper[iCol] > -kHighsInf && !std::isnan(col_lower[iCol]) &&
        !std::isnan(col_upper[iCol]);
    if (!legal_bounds) {
      assert(legal_bounds);
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "HighsMipSolverData::trivialHeuristics() has detected "
                   "infeasible/illegal bounds [%g, %g] for column %d: MIP is "
                   "infeasible\n",
                   col_lower[iCol], col_upper[iCol], int(iCol));
      return HighsModelStatus::kInfeasible;
    }
    // If bounds are inconsistent then MIP is infeasible
    if (col_lower[iCol] > col_upper[iCol]) return HighsModelStatus::kInfeasible;

    if (col_lower[iCol] > 0) all_integer_lower_non_positive = false;
    if (col_lower[iCol]) all_integer_lower_zero = false;
    if (col_lower[iCol] <= -kHighsInf) all_integer_lower_finite = false;
    if (col_upper[iCol] >= kHighsInf) all_integer_upper_finite = false;
    // Only continue if one of the properties still holds
    if (!(all_integer_lower_non_positive || all_integer_lower_zero ||
          all_integer_upper_finite))
      break;
  }
  const bool all_integer_boxed =
      all_integer_lower_finite && all_integer_upper_finite;
  //  printf(
  //      "Trying trivial heuristics\n"
  //      "   all_integer_lower_non_positive = %d\n"
  //      "   all_integer_lower_zero = %d\n"
  //      "   all_integer_upper_finite = %d\n"
  //      "   all_integer_boxed = %d\n",
  //      all_integer_lower_non_positive, all_integer_lower_zero,
  //      all_integer_upper_finite, all_integer_boxed);
  const double feasibility_tolerance =
      mipsolver.options_mip_->mip_feasibility_tolerance;
  // Loop through the trivial heuristics
  std::vector<double> solution(mipsolver.numCol());
  for (HighsInt try_heuristic = 0; try_heuristic < num_try_heuristic;
       try_heuristic++) {
    if (try_heuristic == 0) {
      // First heuristic is to see whether all-zero for integer
      // variables is feasible
      //
      // If there is a positive lower bound then the heuristic fails
      if (!all_integer_lower_non_positive) continue;
      // Determine whether a zero row activity is feasible
      bool heuristic_failed = false;
      for (HighsInt iRow = 0; iRow < mipsolver.numRow(); iRow++) {
        if (row_lower[iRow] > feasibility_tolerance ||
            row_upper[iRow] < -feasibility_tolerance) {
          heuristic_failed = true;
          break;
        }
      }
      if (heuristic_failed) continue;
      solution.assign(mipsolver.numCol(), 0);
    } else if (try_heuristic == 1) {
      // Second heuristic is to see whether all-lower for integer
      // variables (if distinct from all-zero) is feasible
      if (all_integer_lower_zero) continue;
      // Trivially feasible for columns
      if (!solutionRowFeasible(col_lower)) continue;
      solution = col_lower;
    } else if (try_heuristic == 2) {
      // Third heuristic is to see whether all-upper for integer
      // variables is feasible
      //
      // If there is an infinite upper bound then the heuristic fails
      if (!all_integer_upper_finite) continue;
      // Trivially feasible for columns
      if (!solutionRowFeasible(col_upper)) continue;
      solution = col_upper;
    } else if (try_heuristic == 3) {
      // Fourth heuristic is to see whether the "lock point" is feasible
      if (!all_integer_boxed) continue;
      for (HighsInt integer_col = 0; integer_col < numintegercols;
           integer_col++) {
        HighsInt iCol = integer_cols[integer_col];
        HighsInt num_positive_values = 0;
        HighsInt num_negative_values = 0;
        for (HighsInt iEl = matrix.start_[iCol]; iEl < matrix.start_[iCol + 1];
             iEl++) {
          if (matrix.value_[iEl] > 0)
            num_positive_values++;
          else
            num_negative_values++;
        }
        solution[iCol] = num_positive_values > num_negative_values
                             ? col_lower[iCol]
                             : col_upper[iCol];
      }
      // Trivially feasible for columns
      if (!solutionRowFeasible(solution)) continue;
    }

    HighsCDouble cdouble_obj = 0.0;
    for (HighsInt iCol = 0; iCol < mipsolver.numCol(); iCol++)
      cdouble_obj += mipsolver.colCost(iCol) * solution[iCol];
    double obj = double(cdouble_obj);
    const double save_upper_bound = upper_bound;
    const bool new_incumbent =
        addIncumbent(solution, obj, heuristic_source[try_heuristic]);
    const bool lc_report = false;
    if (lc_report) {
      printf("Trivial heuristic %d has succeeded: objective = %g",
             int(try_heuristic), obj);
      if (new_incumbent) {
        printf("; upper bound from %g to %g\n", save_upper_bound, upper_bound);
      } else {
        printf("\n");
      }
    }
  }
  return HighsModelStatus::kNotset;
}

void HighsMipSolverData::startAnalyticCenterComputation(
    const highs::parallel::TaskGroup& taskGroup) {
  taskGroup.spawn([&]() {
    // first check if the analytic centre computation should be cancelled, e.g.
    // due to early return in the root node evaluation
    //
    // Highs instantiation
    Highs ipm;
    ipm.setProfiling(mipsolver.profiling_);
    ipm.setOptionValue("output_flag", false);
    const std::vector<double>& sol = ipm.getSolution().col_value;
    // Don't use presolve - because this can lead to postsolve putting
    // integer variables onto bounds. This is not just a "less good"
    // AC. It can have implications leading to erroneous fixing of
    // variables and a suboptimal solution declared as optimal.
    ipm.setOptionValue("presolve", kHighsOffString);
    // Determine the solver
    const std::string mip_ipm_solver = mipsolver.options_mip_->mip_ipm_solver;
    // Currently use IPX by default and take action on failure here if
    // using HiPO.
    bool use_hipo =
        /*
  #ifdef HIPO
        // Later use HiPO by default
        mip_ipm_solver == kHighsChooseString ||
  #endif
        */
        mip_ipm_solver == kHipoString;
    // Later still, pass mip_ipm_solver and take action on failure in
    // solveLp
    const std::string ipm_solver = use_hipo ? kHipoString : kIpxString;
    ipm.setOptionValue("solver", ipm_solver);
    ipm.setOptionValue("ipm_iteration_limit", 200);
    ipm.setOptionValue("run_crossover", kHighsOffString);
    ipm.setOptionValue("run_centring", true);
    HighsLp lpmodel(*mipsolver.model_);
    lpmodel.col_cost_.assign(lpmodel.num_col_, 0.0);
    lpmodel.integrality_.clear();
    lpmodel.bilevel_.pairs.clear();
    lpmodel.bilevel_.row_pairs.clear();
    ipm.passModel(std::move(lpmodel));
    const bool dump_ipm_lp = false;
    if (dump_ipm_lp && !mipsolver.submip) {
      const std::string file_name = mipsolver.model_->model_name_ + "_ac.mps";
      printf(
          "HighsMipSolverData::startAnalyticCenterComputation: Calling "
          "ipm.writeModel(%s)\n",
          file_name.c_str());
      ipm.writeModel(file_name);
      fflush(stdout);
      exit(1);
    }
    const bool ipm_logging = false;
    if (ipm_logging) {
      bool output_flag;
      ipm.getOptionValue("output_flag", output_flag);
      assert(output_flag == false);
      (void)output_flag;
      ipm.setOptionValue("output_flag", !mipsolver.submip);
    }
    const HighsInt profiling_clock =
        use_hipo ? kSubSolverHipoAc : kSubSolverIpxAc;
    if (mipsolver.profiling_) mipsolver.profiling_->start(profiling_clock);
    ipm.optimizeLp();
    if (mipsolver.profiling_) mipsolver.profiling_->stop(profiling_clock);
    if (ipm_logging) ipm.setOptionValue("output_flag", false);
    if (use_hipo && mip_ipm_solver == kHighsChooseString &&
        HighsInt(sol.size()) != mipsolver.numCol()) {
      printf(
          "In HighsMipSolverData::startAnalyticCenterComputation HiPO has "
          "failed to get a solution: status = %s Try IPX\n",
          ipm.modelStatusToString(ipm.getModelStatus()).c_str());
      // HiPO has failed to get a solution, so try IPX
      ipm.setOptionValue("solver", kIpxString);
      ipm.optimizeLp();
    }
    if (HighsInt(sol.size()) != mipsolver.numCol()) return;
    analyticCenterStatus = ipm.getModelStatus();
    analyticCenter = sol;
  });
}

void HighsMipSolverData::finishAnalyticCenterComputation(
    const highs::parallel::TaskGroup& taskGroup) {
  if (mipsolver.profiling_->mip_) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - starting  analytic centre synch\n",
                 mipsolver.timer_.read());
    fflush(stdout);
  }
  taskGroup.sync();
  if (mipsolver.profiling_->mip_) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed analytic centre synch\n",
                 mipsolver.timer_.read());
    fflush(stdout);
  }
  analyticCenterComputed = true;
  if (analyticCenterStatus == HighsModelStatus::kOptimal) {
    HighsInt nfixed = 0;
    HighsInt nintfixed = 0;
    for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
      double boundRange = mipsolver.mipdata_->getDomain().col_upper_[i] -
                          mipsolver.mipdata_->getDomain().col_lower_[i];
      if (boundRange == 0.0) continue;

      double tolerance =
          mipsolver.mipdata_->feastol * std::min(boundRange, 1.0);

      if (analyticCenter[i] <= mipsolver.model_->col_lower_[i] + tolerance) {
        mipsolver.mipdata_->getDomain().changeBound(
            HighsBoundType::kUpper, i, mipsolver.model_->col_lower_[i],
            HighsDomain::Reason::unspecified());
        if (mipsolver.mipdata_->getDomain().infeasible()) return;
        ++nfixed;
        if (mipsolver.isColInteger(i)) ++nintfixed;
      } else if (analyticCenter[i] >=
                 mipsolver.model_->col_upper_[i] - tolerance) {
        mipsolver.mipdata_->getDomain().changeBound(
            HighsBoundType::kLower, i, mipsolver.model_->col_upper_[i],
            HighsDomain::Reason::unspecified());
        if (mipsolver.mipdata_->getDomain().infeasible()) return;
        ++nfixed;
        if (mipsolver.isColInteger(i)) ++nintfixed;
      }
    }
    if (nfixed > 0)
      highsLogDev(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                  "Fixing %d columns (%d integers) sitting at bound at "
                  "analytic center\n",
                  int(nfixed), int(nintfixed));
    mipsolver.mipdata_->getDomain().propagate();
    if (mipsolver.mipdata_->getDomain().infeasible()) return;
  }
}

void HighsMipSolverData::startSymmetryDetection(
    const highs::parallel::TaskGroup& taskGroup,
    std::unique_ptr<SymmetryDetectionData>& symData) {
  symData = std::unique_ptr<SymmetryDetectionData>(new SymmetryDetectionData());
  symData->symDetection.loadModelAsGraph(
      mipsolver.mipdata_->presolvedModel,
      mipsolver.options_mip_->small_matrix_value);
  detectSymmetries = symData->symDetection.initializeDetection();

  if (detectSymmetries) {
    taskGroup.spawn([&]() {
      double startTime = mipsolver.timer_.getWallTime();
      symData->symDetection.run(symData->symmetries);
      symData->detectionTime = mipsolver.timer_.getWallTime() - startTime;
    });
  } else
    symData.reset();
}

void HighsMipSolverData::finishSymmetryDetection(
    const highs::parallel::TaskGroup& taskGroup,
    std::unique_ptr<SymmetryDetectionData>& symData) {
  taskGroup.sync();

  symmetries = std::move(symData->symmetries);
  std::string symmetry_time =
      mipsolver.options_mip_->timeless_log
          ? ""
          : highsFormatToString(" %.1fs", symData->detectionTime);
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "\nSymmetry detection completed in%s\n", symmetry_time.c_str());

  if (symmetries.numGenerators == 0) {
    detectSymmetries = false;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "No symmetry present\n\n");
  } else if (symmetries.orbitopes.size() == 0) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Found %d generator(s)\n\n", int(symmetries.numGenerators));

  } else {
    if (symmetries.numPerms != 0) {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "Found %d generator(s) and %d full orbitope(s) acting on %d "
                   "columns\n\n",
                   int(symmetries.numPerms), int(symmetries.orbitopes.size()),
                   int(symmetries.columnToOrbitope.size()));
    } else {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "Found %d full orbitope(s) acting on %d columns\n\n",
                   int(symmetries.orbitopes.size()),
                   int(symmetries.columnToOrbitope.size()));
    }
  }
  symData.reset();

  for (HighsOrbitopeMatrix& orbitope : symmetries.orbitopes)
    orbitope.determineOrbitopeType(cliquetable);

  if (symmetries.numPerms != 0) {
    StabilizerOrbitWorkspace workspace;
    globalOrbits = symmetries.computeStabilizerOrbits(getDomain(), workspace);
  }
}

double HighsMipSolverData::limitsToGap(const double use_lower_bound,
                                       const double use_upper_bound, double& lb,
                                       double& ub) const {
  double offset = mipsolver.model_->offset_;
  lb = use_lower_bound + offset;
  if (std::abs(lb) <= epsilon) lb = 0;
  ub = kHighsInf;
  double gap = kHighsInf;
  if (use_upper_bound != kHighsInf) {
    ub = use_upper_bound + offset;
    if (std::fabs(ub) <= epsilon) ub = 0;
    lb = std::min(ub, lb);
    if (ub == 0.0)
      gap = lb == 0.0 ? 0.0 : kHighsInf;
    else
      gap = (ub - lb) / fabs(ub);
  }
  return gap;
}

double HighsMipSolverData::computeNewUpperLimit(double ub, double mip_abs_gap,
                                                double mip_rel_gap) const {
  double new_upper_limit;
  if (objectiveFunction.isIntegral()) {
    new_upper_limit =
        (std::floor(objectiveFunction.integralScale() * ub - 0.5) /
         objectiveFunction.integralScale());

    if (mip_rel_gap != 0.0)
      new_upper_limit = std::min(
          new_upper_limit,
          ub - std::ceil(mip_rel_gap * fabs(ub + mipsolver.model_->offset_) *
                             objectiveFunction.integralScale() -
                         mipsolver.mipdata_->epsilon) /
                   objectiveFunction.integralScale());

    if (mip_abs_gap != 0.0)
      new_upper_limit = std::min(
          new_upper_limit,
          ub - std::ceil(mip_abs_gap * objectiveFunction.integralScale() -
                         mipsolver.mipdata_->epsilon) /
                   objectiveFunction.integralScale());

    // add feasibility tolerance so that the next best integer feasible solution
    // is definitely included in the remaining search
    new_upper_limit += feastol;
  } else {
    new_upper_limit = std::min(ub - feastol, std::nextafter(ub, -kHighsInf));

    if (mip_rel_gap != 0.0)
      new_upper_limit =
          std::min(new_upper_limit,
                   ub - mip_rel_gap * fabs(ub + mipsolver.model_->offset_));

    if (mip_abs_gap != 0.0)
      new_upper_limit = std::min(new_upper_limit, ub - mip_abs_gap);
  }

  return new_upper_limit;
}

bool HighsMipSolverData::moreHeuristicsAllowed() const {
  // in the beginning of the search and in sub-MIP heuristics we only allow
  // what is proportionally for the currently spent effort plus an initial
  // offset. This is because in a sub-MIP we usually do a truncated search and
  // therefore should not extrapolate the time we spent for heuristics as in
  // the other case. Moreover, since we estimate the total effort for
  // exploring the tree based on the weight of the already pruned nodes, the
  // estimated effort the is not expected to be a good prediction in the
  // beginning.
  if (mipsolver.submip) {
    return heuristic_lp_iterations < total_lp_iterations * heuristic_effort;
  } else if (pruned_treeweight < 1e-3 &&
             num_leaves - num_leaves_before_run < 10 &&
             num_nodes - num_nodes_before_run < 1000) {
    // in the main MIP solver allow an initial offset of 10000 heuristic LP
    // iterations
    if (heuristic_lp_iterations <
        total_lp_iterations * heuristic_effort + 10000)
      return true;
  } else if (heuristic_lp_iterations <
             100000 + ((total_lp_iterations - heuristic_lp_iterations -
                        sb_lp_iterations) >>
                       1)) {
    // compute the node LP iterations in the current run as only those should be
    // used when estimating the total required LP iterations to complete the
    // search
    int64_t heur_iters_curr_run =
        heuristic_lp_iterations - heuristic_lp_iterations_before_run;
    int64_t sb_iters_curr_run = sb_lp_iterations - sb_lp_iterations_before_run;
    int64_t node_iters_curr_run = total_lp_iterations -
                                  total_lp_iterations_before_run -
                                  heur_iters_curr_run - sb_iters_curr_run;
    // now estimate the total fraction of LP iterations that we have spent on
    // heuristics by assuming the node iterations of the current run will
    // grow proportional to the pruned weight of the current tree and the
    // iterations spent for anything else are just added as an offset
    double total_heuristic_effort_estim =
        heuristic_lp_iterations /
        ((total_lp_iterations - node_iters_curr_run) +
         node_iters_curr_run / std::max(0.01, double(pruned_treeweight)));
    // since heuristics help most in the beginning of the search, we want to
    // spent the time we have for heuristics in the first 80% of the tree
    // exploration. Additionally we want to spent the proportional effort
    // of heuristics that is allowed in the first 30% of tree exploration as
    // fast as possible, which is why we have the max(0.3/0.8,...).
    // Hence, in the first 30% of the tree exploration we allow to spent all
    // effort available for heuristics in that part of the search as early as
    // possible, whereas after that we allow the part that is proportionally
    // adequate when we want to spent all available time in the first 80%.
    if (total_heuristic_effort_estim <
        std::max(0.3 / 0.8, std::min(double(pruned_treeweight), 0.8) / 0.8) *
            heuristic_effort) {
      // printf(
      //     "heuristic lp iterations: %ld, total_lp_iterations: %ld, "
      //     "total_heur_effort_estim = %.3f%%\n",
      //     heuristic_lp_iterations, total_lp_iterations,
      //     total_heuristic_effort_estim);
      return true;
    }
  }

  return false;
}

// (temporary env overrides for A/B experiments, matching the
// HIGHS_COMPL_* hooks in HighsComplementarityCuts.cpp)
// HIGHS_COMPL_REDCOST is a bitmask: bit 0 = root replay (global bound
// changes), bit 1 = node-level tightening (local domain), bit 2 =
// also accept weak infinite->finite flips (see strength filter in
// complementarityRedcostTighten), bit 3 = degenerate-duals pass on the
// root LP before the snapshot.  Default 3.
static int complRedcostMode() {
  static const int v = [] {
    const char* p = std::getenv("HIGHS_COMPL_REDCOST");
    return p ? std::atoi(p) : 3;
  }();
  return v;
}
static bool complRedcostLog() {
  static const bool v = [] {
    const char* p = std::getenv("HIGHS_COMPL_REDCOST_LOG");
    return p && std::atoi(p) != 0;
  }();
  return v;
}

HighsInt HighsMipSolverData::complementarityRedcostTighten(
    const std::vector<double>& redcost, const std::vector<double>& value,
    const std::vector<double>& lower, double lpobj, HighsDomain& dom) {
  // For a dual-feasible LP with objective z and reduced costs d, every
  // solution x within the bounds the LP was solved over satisfies
  //   obj(x) >= z + sum_{d_j > 0} d_j (x_j - v_j),
  // so with a cutoff z* any improving solution obeys, per column with
  // d_j > 0,
  //   x_j <= v_j + (z* - z) / d_j.
  // The reference point v_j is the LP value: for nonbasic-at-lower
  // columns it equals lb_j, but computeBasicDegenerateDuals also
  // produces reduced costs for BASIC columns, whose valid bound is
  // anchored at their (possibly large) LP value -- using lb_j there
  // would be an unsound cut.  v_j is clamped from below by lb_j since
  // the LP value can dip below the bound when the solve ended
  // kUnscaledPrimalInfeasible.
  // For complementarity pair members -- continuous, lower bound 0,
  // typically without finite upper bounds -- this creates the finite
  // dual bounds that complementarity propagation needs, and decides
  // pairs outright when the bound collapses to (tolerance) zero.
  // Negative reduced costs would analogously raise lower bounds off a
  // finite upper bound, but pair members rarely have one; left out.
  if (dom.infeasible()) return 0;
  if (upper_limit == kHighsInf) return 0;
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return 0;
  const double gap = upper_limit - lpobj;
  if (!(gap > 0) || gap >= kHighsInf) return 0;
  const double tolerance = std::max(10 * feastol, epsilon * gap);
  const HighsInt num_col = mipsolver.numCol();
  if ((HighsInt)redcost.size() < num_col ||
      (HighsInt)value.size() < num_col || (HighsInt)lower.size() < num_col)
    return 0;
  HighsInt num_changes = 0;
  auto tightenCol = [&](HighsInt col) {
    if (dom.infeasible()) return;
    if (col < 0 || col >= num_col) return;
    const double d = redcost[col];
    if (d <= tolerance) return;
    const double lb = lower[col];
    if (lb == -kHighsInf) return;
    const double base = std::max(value[col], lb);
    if (base >= kHighsInf) return;
    const double oldub = dom.col_upper_[col];
    const double newub = base + gap / d;
    // Strength filter.  Finite bounds are not free: every finite upper
    // bound makes all subsequent domain propagation more expensive
    // (dense row-activity updates), so a weak infinite -> finite flip
    // (newub = lb + gap/d with small d) can cost far more than it
    // prunes.  Accept a tightening only when it does real work:
    //  - it decides the member (newub ~ lb, forcing the column to its
    //    bound and thereby settling the pair), or
    //  - it clearly cuts an already-finite bound, or
    //  - bit 2 of HIGHS_COMPL_REDCOST allows weak flips (experiments).
    // A newub below dom's current lower bound is applied as-is; the
    // domain flags the infeasibility.
    const bool decides = newub <= lb + feastol;
    const bool tightens =
        oldub >= kHighsInf
            ? decides || ((complRedcostMode() & 4) && newub < kHighsInf)
            : newub < oldub - feastol * std::max(1.0, std::fabs(oldub));
    if (!tightens) return;
    dom.changeBound(HighsBoundType::kUpper, col, newub,
                    HighsDomain::Reason::unspecified());
    ++num_changes;
  };
  for (const auto& pair : model->bilevel_.pairs) {
    tightenCol(pair.first);
    tightenCol(pair.second);
    if (dom.infeasible()) break;
  }
  if (!dom.infeasible())
    for (const auto& pair : model->bilevel_.row_pairs) {
      tightenCol(pair.second);
      if (dom.infeasible()) break;
    }
  return num_changes;
}

HighsInt HighsMipSolverData::complementarityRedcostTighten(
    HighsLpRelaxation& lprelax, HighsDomain& dom) {
  if (!(complRedcostMode() & 2)) return 0;
  if (!lprelax.unscaledDualFeasible(lprelax.getStatus())) return 0;
  const HighsSolution& sol = lprelax.getLpSolver().getSolution();
  if (!sol.dual_valid || !sol.value_valid) return 0;
  HighsInt num_changes = complementarityRedcostTighten(
      sol.col_dual, sol.col_value, dom.col_lower_, lprelax.getObjective(),
      dom);
  if (num_changes && complRedcostLog())
    printf("[compl-redcost] node: %d tightenings (gap=%g%s)\n",
           (int)num_changes, upper_limit - lprelax.getObjective(),
           dom.infeasible() ? ", infeasible" : "");
  return num_changes;
}

void HighsMipSolverData::complementarityAddRootRedcost(
    HighsLpRelaxation& lprelax) {
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return;
  const HighsSolution& sol = lprelax.getLpSolver().getSolution();
  if (!sol.dual_valid || !sol.value_valid) return;
  // Latest root LP wins: each successive root LP carries more cuts,
  // hence the tightest objective and the smallest gap at replay time
  complrootredcost = sol.col_dual;
  complrootvalue = sol.col_value;
  complrootlower = getDomain().col_lower_;
  complrootlpobj = lprelax.getObjective();
  if (complRedcostLog()) {
    double maxd = 0.0;
    const HighsInt num_col = mipsolver.numCol();
    auto upd = [&](HighsInt c) {
      if (c >= 0 && c < num_col) maxd = std::max(maxd, sol.col_dual[c]);
    };
    for (const auto& pair : model->bilevel_.pairs) {
      upd(pair.first);
      upd(pair.second);
    }
    for (const auto& pair : model->bilevel_.row_pairs) upd(pair.second);
    printf("[compl-redcost] root snapshot: obj=%g max pair redcost=%g\n",
           complrootlpobj, maxd);
  }
}

// HIGHS_COMPL_PROBE bitmask: bit 0 = column-pair decisions, bit 1 =
// row-pin decisions, bit 2 = LP-backed probes, bit 3 = also probe
// mid-search (per incumbent improvement); 0 disables.  Default 7:
// mid-search passes are opt-in -- their cutoff-valid decisions reshape
// the tree with instance-dependent sign. (measurements: docs/compl_probe.md)
static int complProbeMode() {
  static const int v = [] {
    const char* p = std::getenv("HIGHS_COMPL_PROBE");
    return p ? std::atoi(p) : 7;
  }();
  return v;
}

void HighsMipSolverData::complementarityProbeSeedLp(
    HighsLpRelaxation& lprelax) {
  if (!(complProbeMode() & 4) || !(complProbeMode() & 3)) return;
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty() &&
      model->bilevel_.row_pairs.empty())
    return;
  // Refresh the seed on every root LP until the first probe consumed it,
  // so the probe LP carries the latest root cuts; keep it stable after.
  if (complprobelp && complprobeupperlimit != kHighsInf) return;
  complprobelp =
      std::unique_ptr<HighsLpRelaxation>(new HighsLpRelaxation(lprelax));
  // The copy constructor does not propagate the profiling pointer to the
  // inner LP solver; HiGHS 1.15's solveLp dereferences it unconditionally,
  // so it must be re-attached on every copied relaxation (matches the
  // setProfiling calls upstream makes for feasibilityPump/shifting copies).
  complprobelp->setProfiling(mipsolver.profiling_);
  complprobelp->setIterationLimit(1000);
  // A probe re-solve that limits out must return "no valid bound" (kError ->
  // z=-inf, no decision), NOT enter run()'s IPM / from-scratch-presolve
  // recovery: that recovery costs orders of magnitude more than the probe LP
  // and replaces the warm basis wholesale.
  complprobelp->setNoRecoveryResolve();
  // Cost perturbation stays ON for probe LPs -- it is LOAD-BEARING, not just
  // anti-cycling: the PERTURBED dual objective crossing the cutoff triggers
  // the objective-bound bailout (confirmed by the exact Lagrangian check).
  // HBS_PROBE_PERTURB=0 disables it (experiments only).
  // (measurements: docs/compl_probe.md)
  const bool probe_perturb = probeEnv().perturb;
  if (!probe_perturb)
    complprobelp->getLpSolver().setOptionValue(
        "dual_simplex_cost_perturbation_multiplier", 0.0);
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe] seed complprobelp: lp_rows=%d model_rows=%d cuts_in_pool=%d "
            "cuts_in_lp=%d cuts_available(not-in-lp)=%d\n",
            (int)complprobelp->getLpSolver().getNumRow(),
            (int)mipsolver.model_->num_row_, (int)getCutPool().getNumCuts(),
            (int)(getCutPool().getNumCuts() - getCutPool().getNumAvailableCuts()),
            (int)getCutPool().getNumAvailableCuts());
}

// Apply the root reduced-cost caps to `dom` under `cutoff`. Shared by the serial
// root probe (complementarityRootProbe) and the background side-probe so the
// latter cascades identically (the caps are what make refutations appear --
// without them the probe finds ~nothing). Reads only root snapshots, so it is
// safe to call from the side thread.
void HighsMipSolverData::applyRootRedcostCaps(HighsDomain& dom, double cutoff) {
  const HighsLp* model = mipsolver.model_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& row_pairs = model->bilevel_.row_pairs;
  const HighsInt num_col = mipsolver.numCol();
  if (dom.infeasible() || (HighsInt)complrootredcost.size() < num_col ||
      (HighsInt)complrootvalue.size() < num_col ||
      (HighsInt)complrootlower.size() < num_col)
    return;
  const double gap = cutoff - complrootlpobj;
  if (!(gap > 0 && gap < kHighsInf)) return;
  const double tolerance = std::max(10 * feastol, epsilon * gap);
  auto capCol = [&](HighsInt col) {
    if (dom.infeasible() || col < 0 || col >= num_col) return;
    const double d = complrootredcost[col];
    if (d <= tolerance) return;
    const double base = std::max(complrootvalue[col], complrootlower[col]);
    if (base >= kHighsInf) return;
    const double newub = base + gap / d;
    const double oldub = dom.col_upper_[col];
    if (newub >= oldub - feastol * std::max(1.0, std::fabs(oldub))) return;
    dom.changeBound({newub, col, HighsBoundType::kUpper},
                    HighsDomain::Reason::unspecified());
  };
  for (const auto& pair : pairs) {
    capCol(pair.first);
    capCol(pair.second);
  }
  for (const auto& pair : row_pairs) capCol(pair.second);
  if (!dom.infeasible()) dom.propagate();
}

// One-shot FBBT of a harvested probe dual proof (sum vals*x <= rhs, valid
// for every improving solution) against the global domain. Standard single-
// row activity argument with the 0/1-infinite-contributor cases; the same
// strength filter as complementarityRedcostTighten (weak infinite->finite
// flips cost more dense propagation than they prune, so accept them only
// when they decide the column). Main thread only. minact stays valid across
// applied changes: a>0 terms tighten uppers but contribute lowers, a<0
// vice versa.
HighsInt HighsMipSolverData::applyProbeProofFBBT(const ProbeProof& proof) {
  HighsDomain& dom = getDomain();
  if (dom.infeasible()) return 0;
  const HighsInt num_col = mipsolver.numCol();
  const size_t len = proof.inds.size();
  HighsCDouble minact = 0.0;
  HighsInt num_inf = 0;
  for (size_t k = 0; k < len; ++k) {
    const HighsInt col = proof.inds[k];
    if (col < 0 || col >= num_col) return 0;  // stale proof: never apply
    const double a = proof.vals[k];
    const double b = a > 0 ? dom.col_lower_[col] : dom.col_upper_[col];
    if (b == -kHighsInf || b == kHighsInf) {
      if (++num_inf > 1) return 0;  // no finite residual for any column
    } else {
      minact += a * b;
    }
  }
  HighsInt num_changes = 0;
  for (size_t k = 0; k < len; ++k) {
    if (dom.infeasible()) break;
    const HighsInt col = proof.inds[k];
    const double a = proof.vals[k];
    const double b = a > 0 ? dom.col_lower_[col] : dom.col_upper_[col];
    const bool contributes_inf = (b == -kHighsInf || b == kHighsInf);
    // With one infinite contributor only that column has a finite residual.
    if (num_inf == 1 && !contributes_inf) continue;
    HighsCDouble residual = HighsCDouble(proof.rhs) - minact;
    if (!contributes_inf) residual += a * b;  // remove own contribution
    const double newb = double(residual) / a;
    if (a > 0) {
      const double oldub = dom.col_upper_[col];
      const bool decides = newb <= dom.col_lower_[col] + feastol;
      const bool tightens =
          oldub >= kHighsInf
              ? decides
              : newb < oldub - feastol * std::max(1.0, std::fabs(oldub));
      if (!tightens) continue;
      dom.changeBound({newb, col, HighsBoundType::kUpper},
                      HighsDomain::Reason::unspecified());
    } else {
      const double oldlb = dom.col_lower_[col];
      const bool decides = newb >= dom.col_upper_[col] - feastol;
      const bool tightens =
          oldlb <= -kHighsInf
              ? decides
              : newb > oldlb + feastol * std::max(1.0, std::fabs(oldlb));
      if (!tightens) continue;
      dom.changeBound({newb, col, HighsBoundType::kLower},
                      HighsDomain::Reason::unspecified());
    }
    ++num_changes;
  }
  return num_changes;
}

// Column-pair scan order: largest |root-LP value| first (stable), falling back
// to index order when the root snapshot is not yet available. See the header.
std::vector<size_t> HighsMipSolverData::complementarityProbeOrder() const {
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const HighsInt num_col = mipsolver.numCol();
  std::vector<size_t> order(pairs.size());
  for (size_t i = 0; i < pairs.size(); ++i) order[i] = i;
  if ((HighsInt)complrootvalue.size() < num_col) return order;
  auto prio = [&](size_t k) -> double {
    auto v = [&](HighsInt c) {
      return (c >= 0 && c < num_col) ? std::fabs(complrootvalue[c]) : 0.0;
    };
    // s side ranked by |residual from its reference bound|, not |value|
    // (they coincide for the historic lower-side-at-zero pairs)
    const HighsInt s = pairs[k].first;
    const double s_res =
        (s >= 0 && s < num_col)
            ? std::fabs(pairs[k].at_upper
                            ? pairs[k].bound_val - complrootvalue[s]
                            : complrootvalue[s] - pairs[k].bound_val)
            : 0.0;
    return std::max(s_res, v(pairs[k].second));
  };
  std::stable_sort(order.begin(), order.end(),
                   [&](size_t a, size_t b) { return prio(a) > prio(b); });
  return order;
}

// Multi-literal probing diagnostic (HBS_PROBE_DEPTH2). Reuses the seeded probe
// LP + reduced-cost caps and forces SETS of complementarity sides on a scratch
// domain, reporting the max LP objective reached vs the cutoff:
//   * single: force one side (baseline -- should match the ordinary probe),
//   * double: force pairs of sides over the top-K pairs (C(K,2) combos),
//   * full-commit: force EVERY pair's lambda=0 side, then every s=0 side.
// If even the full commit stays far below the cutoff, no side-combination can
// refute and multi-literal dual-proof cuts are dead on the instance; if a
// combination jumps toward the cutoff there is a cut to harvest. HBS_PROBE_DEPTH2
// = K (top pairs to scan; default 40); HBS_PROBE_DEPTH3=K3 adds a subsumption-
// pruned triple scan (irreducible 3-conflicts only). No-op when unset.
// WARNING: this runs O(K^2)/O(K3^3) LP solves at the root PER root restart, so
// it consumes root wall-time and distorts solve timing/node counts -- use it for
// the structure signal (refuted counts), NOT for measuring how fast an instance
// solves. Time instances cleanly with the env unset.
void HighsMipSolverData::complementarityProbeDepth2Diag(HighsLpRelaxation* lp,
                                                        double cutoff) {
  const char* e = std::getenv("HBS_PROBE_DEPTH2");
  if (!e || std::atoi(e) == 0) return;
  if (!lp) {
    fprintf(stderr, "[depth2] no LP (need LP-backed probing, bit 2)\n");
    return;
  }
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const HighsInt num_col = mipsolver.numCol();
  if (pairs.empty() || cutoff >= kHighsInf) return;
  const std::vector<size_t> order = complementarityProbeOrder();
  const size_t K = std::min<size_t>(std::max(2, std::atoi(e)), order.size());

  HighsDomain dom(getDomain());
  dom.propagate();
  if (dom.infeasible()) {
    fprintf(stderr, "[depth2] base domain infeasible\n");
    return;
  }
  applyRootRedcostCaps(dom, cutoff);
  lp->setObjectiveLimit(cutoff);
  lp->resolveLp(&dom);

  // Force the listed columns to 0 (branching bounds), propagate, solve, return
  // the LP objective (+inf if infeasible/LP-infeasible, -inf if not dual
  // feasible), then backtrack all forces so `dom` is restored.
  auto forceAndSolveChanges =
      [&](const std::vector<HighsDomainChange>& changes) -> double {
    int applied = 0;
    bool infeas = false;
    for (const HighsDomainChange& chg : changes) {
      if (chg.column < 0 || chg.column >= num_col) continue;
      dom.changeBound(chg, HighsDomain::Reason::branching());
      ++applied;
      if (dom.infeasible()) {
        infeas = true;
        break;
      }
    }
    double z;
    if (infeas) {
      z = kHighsInf;
    } else {
      dom.propagate();
      if (dom.infeasible()) {
        z = kHighsInf;
      } else {
        HighsLpRelaxation::Status st = lp->resolveLp(&dom);
        z = lp->unscaledDualFeasible(st)
                ? lp->getObjective()
                : (st == HighsLpRelaxation::Status::kInfeasible ? kHighsInf
                                                                : -kHighsInf);
      }
    }
    for (int i = 0; i < applied; ++i) dom.backtrack();
    lp->flushDomain(dom);
    return z;
  };
  // Historic column-list shape: fix the listed columns to 0 (used for the
  // dual sides, whose pin is always ub = 0).
  auto forceAndSolve = [&](const std::vector<HighsInt>& cols) -> double {
    std::vector<HighsDomainChange> changes;
    changes.reserve(cols.size());
    for (HighsInt c : cols)
      changes.push_back({0.0, c, HighsBoundType::kUpper});
    return forceAndSolveChanges(changes);
  };

  auto finite = [](double v) {
    return v < kHighsInf && v > -kHighsInf;
  };
  // Single-side max (lambda=0 side of each top-K pair).
  double best1 = -kHighsInf;
  size_t inf1 = 0;
  for (size_t a = 0; a < K; ++a) {
    const double z = forceAndSolve({pairs[order[a]].second});
    if (z >= kHighsInf) ++inf1;
    else if (finite(z)) best1 = std::max(best1, z);
  }
  // Double-side max over pairs of top-K pairs. Record which pairs (a,b) are
  // jointly infeasible so depth-3 can skip triples already subsumed by a
  // 2-literal conflict.
  double best2 = -kHighsInf;
  size_t inf2 = 0, combos = 0;
  std::vector<char> bad2(K * K, 0);
  for (size_t a = 0; a < K; ++a)
    for (size_t b = a + 1; b < K; ++b) {
      ++combos;
      const double z =
          forceAndSolve({pairs[order[a]].second, pairs[order[b]].second});
      if (z >= kHighsInf) {
        ++inf2;
        bad2[a * K + b] = bad2[b * K + a] = 1;
      } else if (finite(z))
        best2 = std::max(best2, z);
    }
  // Depth-3 (HBS_PROBE_DEPTH3=K3, default min(K,25)): count IRREDUCIBLE
  // 3-literal conflicts -- triples jointly infeasible whose every sub-pair is
  // NOT already a 2-literal conflict. Only these add pruning power beyond the
  // depth-2 clique. Skipped unless the env is set.
  size_t inf3 = 0, tried3 = 0, subsumed3 = 0;
  size_t K3 = 0;
  if (const char* e3 = std::getenv("HBS_PROBE_DEPTH3")) {
    K3 = std::min<size_t>(std::atoi(e3) > 1 ? std::atoi(e3) : 25, K);
    for (size_t a = 0; a < K3; ++a)
      for (size_t b = a + 1; b < K3; ++b) {
        if (bad2[a * K + b]) continue;  // (a,b) already a 2-conflict
        for (size_t c = b + 1; c < K3; ++c) {
          if (bad2[a * K + c] || bad2[b * K + c]) {
            ++subsumed3;
            continue;
          }
          ++tried3;
          const double z = forceAndSolve({pairs[order[a]].second,
                                          pairs[order[b]].second,
                                          pairs[order[c]].second});
          if (z >= kHighsInf) ++inf3;
        }
      }
  }
  // Full-commit ceilings: force every pair to one side, then the other.
  // The s side of an upper-side pair is pinned AT its reference bound (a
  // raised lower bound), so the s commit goes through the change-based
  // overload; duals are plain ub=0 fixes.
  std::vector<HighsInt> all_lam;
  std::vector<HighsDomainChange> all_s;
  for (const auto& p : pairs) {
    all_lam.push_back(p.second);
    all_s.push_back({p.bound_val, p.first,
                     p.at_upper ? HighsBoundType::kLower
                                : HighsBoundType::kUpper});
  }
  const double commit_lam = forceAndSolve(all_lam);
  const double commit_s = forceAndSolveChanges(all_s);

  auto fmt = [&](double v) -> std::string {
    if (v >= kHighsInf) return "INFEAS(>=cutoff)";
    if (v <= -kHighsInf) return "n/a";
    char buf[64];
    snprintf(buf, sizeof(buf), "%.6g", v);
    return std::string(buf);
  };
  fprintf(stderr,
          "[depth2] pairs=%zu topK=%zu cutoff=%.6g\n"
          "[depth2]   single: max=%s  refuted=%zu/%zu\n"
          "[depth2]   double: max=%s  refuted=%zu/%zu combos\n"
          "[depth2]   full-commit lambda=0(all): %s   s=0(all): %s\n",
          pairs.size(), K, cutoff, fmt(best1).c_str(), inf1, K,
          fmt(best2).c_str(), inf2, combos, fmt(commit_lam).c_str(),
          fmt(commit_s).c_str());
  if (K3)
    fprintf(stderr,
            "[depth2]   triple: irreducible refuted=%zu/%zu tried (topK3=%zu, "
            "%zu subsumed by a 2-conflict)\n",
            inf3, tried3, K3, subsumed3);
}

namespace {
// HBS_PROBE_SIDE_STATS: per-process aggregation of probe forced-solve cost,
// split by which BLOCK the forced bound lives in -- dual (lambda=0 -> D block)
// vs primal (s=0 / row-pin -> P block).  Answers: (Q1) are dual-side solves
// actually cheap under warm start (iters), and (free-lunch size) how many
// dual-side solves are OBJECTIVE-NEUTRAL (LP-feasible with objective == base
// root objective -> the objective solve was provably wasted; only D-feasibility
// mattered) vs how many refute by infeasibility (the useful signal) or moved
// the objective (propagation bridged into P).
struct ProbeSideStatsAgg {
  std::mutex mu;
  bool active = false;
  std::vector<char> is_lambda;
  bool lambda_built = false;
  struct Side {
    int64_t n = 0;            // forced LP solves on this side
    int64_t iters = 0;        // total simplex iterations
    double wall = 0.0;        // total wall seconds in the forced LP solves
    int64_t cap_hits = 0;     // solves at/over the 1000-iter cap
    // Refuting = produces a fixing (prop-infeasible, LP-infeasible, or a
    // dual-feasible bound >= cutoff).  Non-refuting = feasible below cutoff or
    // no valid bound: the objective-proving solve yielded no decision.
    int64_t refute_n = 0, refute_iters = 0;
    int64_t nonref_n = 0, nonref_iters = 0;
    double nonref_wall = 0.0;
    int64_t prop_infeas = 0, lp_infeas = 0, cutoff_ref = 0;  // refute breakdown
  } dual, primal;
  // Dual-skip gate outcomes (atomic; incremented without the struct mutex).
  std::atomic<int64_t> gate_frozen_skip{0};   // objective frozen -> LP skipped
  std::atomic<int64_t> gate_kept_coupled{0};  // kept: coupling cut on lambda
  std::atomic<int64_t> gate_kept_bridge{0};   // kept: propagation reached P
  ~ProbeSideStatsAgg() {
    if (!active) return;
    const int64_t all_iters = dual.iters + primal.iters;
    const double all_wall = dual.wall + primal.wall;
    auto dump = [&](const char* tag, const Side& s) {
      const double avg = s.n ? (double)s.iters / (double)s.n : 0.0;
      const double ra = s.refute_n ? (double)s.refute_iters / (double)s.refute_n
                                   : 0.0;
      const double na = s.nonref_n ? (double)s.nonref_iters / (double)s.nonref_n
                                   : 0.0;
      std::fprintf(stderr,
                   "[probe-side] %-6s solves=%lld avg_iters=%.1f wall=%.3fs "
                   "cap_hits=%lld\n"
                   "[probe-side]   REFUTE (fixing): n=%lld avg_iters=%.1f "
                   "(prop=%lld lp_infeas=%lld cutoff=%lld)\n"
                   "[probe-side]   NON-REFUTE (no fixing): n=%lld avg_iters=%.1f "
                   "iters=%lld (%.1f%% of all probe iters) wall=%.3fs "
                   "(%.1f%% of all probe wall)\n",
                   tag, (long long)s.n, avg, s.wall, (long long)s.cap_hits,
                   (long long)s.refute_n, ra, (long long)s.prop_infeas,
                   (long long)s.lp_infeas, (long long)s.cutoff_ref,
                   (long long)s.nonref_n, na, (long long)s.nonref_iters,
                   all_iters ? 100.0 * (double)s.nonref_iters / (double)all_iters
                             : 0.0,
                   s.nonref_wall,
                   all_wall > 0 ? 100.0 * s.nonref_wall / all_wall : 0.0);
    };
    std::fprintf(stderr, "\n[probe-side] === forced-solve cost by block ===\n");
    dump("DUAL", dual);
    dump("PRIMAL", primal);
    std::fprintf(stderr,
                 "[probe-side] free-lunch: dual-side NON-REFUTE solves burn "
                 "%lld iters (%.1f%% of probe iters) = %.3fs (%.1f%% of probe "
                 "wall) -- a D-only feasibility check would replace those\n",
                 (long long)dual.nonref_iters,
                 all_iters ? 100.0 * (double)dual.nonref_iters /
                                 (double)all_iters
                           : 0.0,
                 dual.nonref_wall,
                 all_wall > 0 ? 100.0 * dual.nonref_wall / all_wall : 0.0);
    const int64_t fs = gate_frozen_skip.load(), kc = gate_kept_coupled.load(),
                  kb = gate_kept_bridge.load();
    if (fs || kc || kb)
      std::fprintf(stderr,
                   "[probe-side] dual-skip gate: frozen->SKIP=%lld  kept: "
                   "coupled-cut=%lld  prop-bridged-to-primal=%lld (these two "
                   "are the objective-refute cases the gate preserves)\n",
                   (long long)fs, (long long)kc, (long long)kb);
  }
};
ProbeSideStatsAgg g_probe_side_stats;

// HBS_PROBE_SIDE_STATS recorder (probePass): classify one forced-solve
// outcome by block and fold it into the per-process aggregate above.
// `cutoff` is the pass cutoff the objective-refute test runs against.
void recordProbeSide(double cutoff, bool dual_side, bool ran_lp,
                     bool prop_infeas, HighsLpRelaxation::Status st, bool dfeas,
                     double o, int64_t iters, double wall) {
  if (!probeEnv().side_stats) return;
  auto& S = g_probe_side_stats;
  std::lock_guard<std::mutex> g(S.mu);
  S.active = true;
  auto& side = dual_side ? S.dual : S.primal;
  ++side.n;
  side.iters += iters;
  side.wall += wall;
  if (iters >= 999) ++side.cap_hits;
  auto refute = [&](int which) {
    ++side.refute_n;
    side.refute_iters += iters;
    if (which == 0) ++side.prop_infeas;
    else if (which == 1) ++side.lp_infeas;
    else ++side.cutoff_ref;
  };
  auto nonrefute = [&]() {
    ++side.nonref_n;
    side.nonref_iters += iters;
    side.nonref_wall += wall;
  };
  if (prop_infeas) return refute(0);
  if (!ran_lp) return nonrefute();
  if (st == HighsLpRelaxation::Status::kInfeasible) return refute(1);
  if (dfeas && o < kHighsInf && o >= cutoff) return refute(2);
  nonrefute();  // dual-feasible below cutoff, or no valid bound
}

// --- Primal witness cache (HBS_PROBE_WITNESS, experiment; probePass). A
// stored primal-feasible LP solution with obj < cutoff certifies, for every
// side it already satisfies (under the CURRENT probe domain), that forcing the
// side cannot be refuted: the forced LP's min <= witness obj < cutoff. That
// makes the full-optimality "prove obj<cutoff then discard" solve skippable at
// a vector-compare cost (measurements: docs/compl_probe.md). The pool is
// pass-local and screened newest-first (recent solutions match the drifted
// domain best). mode 1 = count-only (solve anyway, verify the prediction),
// 2 = skip the LP.
struct ProbeWitnessPool {
  struct ProbeWitness {
    std::vector<double> col, row;
    double obj;
  };
  const int mode;   // HBS_PROBE_WITNESS
  const size_t cap; // HBS_PROBE_WITNESS_CAP
  // Ring buffer of the newest `cap` witnesses: only the newest entries are
  // ever scanned (drift locality), so storing more than that -- previously
  // every optimal solve, ~2*(n+m) doubles each -- was unbounded dead memory
  // on long passes. Overwriting reuses the vectors' capacity. `pos` counts
  // total inserts; the j-th newest lives at (pos-1-j) % pool.size().
  std::vector<ProbeWitness> pool;
  size_t pos = 0;
  size_t dbg_lp_evals = 0, dbg_hits = 0, dbg_wrong = 0, dbg_checks = 0;
  int64_t dbg_iters_hit = 0, dbg_iters_miss = 0;  // count mode only
  ProbeWitnessPool(int mode, size_t cap) : mode(mode), cap(cap) {}
  void harvest(HighsLpRelaxation& lp, HighsLpRelaxation::Status st,
               double cutoff, HighsInt num_col) {
    if (mode == 0) return;
    if (st != HighsLpRelaxation::Status::kOptimal) return;  // need primal feas
    const double o = lp.getObjective();
    if (!(o < cutoff)) return;
    const auto& sol = lp.getSolution();
    if ((HighsInt)sol.col_value.size() < num_col) return;
    if (pool.size() < cap) {
      pool.push_back({sol.col_value, sol.row_value, o});
    } else {
      ProbeWitness& w = pool[pos % cap];
      w.col = sol.col_value;
      w.row = sol.row_value;
      w.obj = o;
    }
    ++pos;
  }
  // Called with the force applied + propagated on `dom`: true iff some cached
  // solution lies inside the current domain box (cols AND model rows), i.e. it
  // is feasible for the exact LP about to be solved, proving min < cutoff.
  // Scan newest-first (drift locality -- recent solutions match the current
  // domain best); the pool itself is capped at `cap` entries (ring above).
  bool find(const HighsDomain& dom, double cutoff, double feastol,
            HighsInt num_col) {
    const HighsInt nrow = (HighsInt)dom.row_lower_.size();
    const size_t n = pool.size();
    for (size_t j = 0; j < n; ++j) {
      const auto& w = pool[(pos - 1 - j) % n];
      ++dbg_checks;
      bool ok = w.obj < cutoff;
      for (HighsInt c = 0; ok && c < num_col; ++c) {
        const double tol = feastol * std::max(1.0, std::fabs(w.col[c]));
        ok = w.col[c] >= dom.col_lower_[c] - tol &&
             w.col[c] <= dom.col_upper_[c] + tol;
      }
      const HighsInt rlim = std::min(nrow, (HighsInt)w.row.size());
      for (HighsInt r = 0; ok && r < rlim; ++r) {
        const double tol = feastol * std::max(1.0, std::fabs(w.row[r]));
        ok = w.row[r] >= dom.row_lower_[r] - tol &&
             w.row[r] <= dom.row_upper_[r] + tol;
      }
      if (ok) return true;
    }
    return false;
  }
};

// Dual-skip gate (HBS_PROBE_SKIP_DUAL_LP) stack scan: did propagating a dual
// (lambda=0) force stay entirely inside the dual block? Any row pin or
// non-lambda column change from stack position `nstack0` on touches the
// PRIMAL block (the propagation "bridged into P"), which would let the
// P-only objective move -- so the force is not frozen.
bool probeForceStayedInDualBlock(const HighsDomain& dom, HighsInt nstack0,
                                 HighsInt num_col,
                                 const std::vector<char>& is_lambda) {
  const auto& stack = dom.getDomainChangeStack();
  for (HighsInt i = nstack0; i < (HighsInt)stack.size(); ++i) {
    const HighsDomainChange& c = stack[i];
    // A row pin or any non-lambda column change touches the primal block.
    if (c.isRow || c.column < 0 || c.column >= num_col ||
        !is_lambda[c.column])
      return false;
  }
  return true;
}
}  // namespace

// THE one complementarity probe pass, shared by the serial root probe and the
// background side-probe. On CALLER-OWNED copies under `cutoff`: applies the
// reduced-cost caps, warms the LP against the capped base domain (so forced
// re-solves terminate at the objective bound instead of solving cold to the
// true optimum), then evaluates BOTH sides of each column pair (and row pin) on
// the base domain. Every solution takes one side, so opt >= min(zA, zB): if
// both sides price out at >= cutoff the pass proves root closure (no improving
// solution) -- caught even when neither fixing propagates to infeasibility,
// which single-sided probing misses; if exactly one side is cutoff-dominated,
// its opposite is decided into `out` and cascaded via `dom`. A decided side is
// globally valid against the root domain regardless of order and under any
// tighter cutoff (so a stale `cutoff` only costs aggressiveness). Stops on
// `cancel` or the yield-stall. `seed_pseudocost` harvests one-sided bounds into
// compl_force0_degradation_ (serial only -- member write, not thread-safe).
// Returns true iff root closure was proved.
bool HighsMipSolverData::probePass(HighsDomain& dom, HighsLpRelaxation* lp,
                                   double cutoff,
                                   const std::vector<size_t>& order,
                                   size_t stall_limit, std::atomic<bool>& cancel,
                                   std::vector<HighsDomainChange>& out,
                                   const ProbePassConfig& config,
                                   const ProbePassOutputs& outputs) {
  // Unpack the knob/sink blocks (names preserved from the historical flat
  // parameter list; per-field semantics documented on the structs in the
  // header).
  const bool seed_pseudocost = config.seed_pseudocost;
  const bool force_row_pins = config.force_row_pins;
  const bool stream_live = config.stream_live;
  const bool do_row_pairs = config.do_row_pairs;
  const double deadline = config.deadline;
  double* const improving_lb = outputs.improving_lb;
  std::vector<ProbeProof>* const proofs = outputs.proofs;
  std::vector<double>* const pair_z = outputs.pair_z;
  std::vector<double>* const pair_minz = outputs.pair_minz;
  ProbeShare* const share = outputs.share;
  // Wall-clock stop for the pass (see the header comment): checked at the
  // same granularity as `cancel`, i.e. between forced-LP evaluations.
  auto pastDeadline = [&]() {
    return deadline < kHighsInf && mipsolver.timer_.read() >= deadline;
  };
  // Cap on harvested dual proofs per pass (memory bound for the bg queue;
  // each proof is one FBBT row on the main thread, so the cap is generous).
  constexpr size_t kProbeProofCap = 256;
  const int mode = complProbeMode();
  const HighsLp* model = mipsolver.model_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& row_pairs = model->bilevel_.row_pairs;
  const HighsInt num_col = mipsolver.numCol();
  if ((pairs.empty() && row_pairs.empty()) || cutoff == kHighsInf) return false;
  dom.propagate();
  if (dom.infeasible()) return true;
  applyRootRedcostCaps(dom, cutoff);
  if (dom.infeasible()) return true;
  const bool use_lp = lp != nullptr;
  HighsLpRelaxation::Status warm_status = HighsLpRelaxation::Status::kNotSet;
  if (use_lp) {
    lp->setObjectiveLimit(cutoff);
    HighsLpRelaxation::Status wst =
        lp->resolveLp(&dom);  // warm the LP against the capped base domain
    warm_status = wst;
    if (probeEnv().trace)
      fprintf(stderr,
              "[probe] warm: rows=%d st=%d dualfeas=%d obj=%.6g cutoff=%.6g\n",
              (int)lp->getLpSolver().getNumRow(), (int)wst,
              (int)lp->unscaledDualFeasible(wst), lp->getObjective(), cutoff);
  }
  bool proved = false;
  size_t dbg_scanned = 0, dbg_prop = 0, dbg_lpref = 0;
  double dbg_minobj = kHighsInf, dbg_maxobj = -kHighsInf;
  // Futility-gate effort meter (used by futileAbort below). Deterministic by
  // default: elapsed effort is denominated in the probe LP's synthetic ticks
  // converted at det_ticks_per_sec(), so the abort point is a fixed amount of
  // WORK (HBS_DETERMINISTIC=0 restores wall clock).  Default 30
  // effort-seconds, set by calibration 2026-08-06.
  // (calibration + neos futility analysis: docs/compl_probe.md)
  const double futility_secs = probeEnv().futility_secs;
  const bool futility_det = ::highs::bilevel::core::det_effort();
  const double futility_effort0 =
      !use_lp ? 0.0
      : futility_det ? lp->getLpSolver().cumulativeSyntheticTick()
                     : mipsolver.timer_.read();
  auto futilityElapsed = [&]() -> double {
    if (!use_lp) return 0.0;
    return futility_det ? (lp->getLpSolver().cumulativeSyntheticTick() -
                           futility_effort0) /
                              ::highs::bilevel::core::det_ticks_per_sec()
                        : mipsolver.timer_.read() - futility_effort0;
  };
  // --- Primal witness cache (HBS_PROBE_WITNESS, experiment): pass-local pool
  // of primal-feasible below-cutoff LP solutions; see ProbeWitnessPool above
  // for the rationale, ring-buffer memory bound, and mode semantics. Every
  // harvest/find call below happens under use_lp (lp is valid there).
  const int witness_mode = probeEnv().witness_mode;
  ProbeWitnessPool witness(witness_mode, probeEnv().witness_cap);
  if (use_lp)  // the base solution is a witness
    witness.harvest(*lp, warm_status, cutoff, num_col);
  // --- Frozen-base probing (HBS_PROBE_FROZEN_BASE, experiment). Anchor the
  // warm base iterate; each probe re-solve warm-starts from the BASE basis
  // (not the previous forced basis) via an O(n+m) rewind. Purely a warm-start
  // change: solve results (and thus decisions) stay valid either way; restore
  // failure falls back to chaining. (measurements: docs/compl_probe.md)
  const int frozen_base =
      probeEnv().frozen_base;  // 1 = rewind always, 2 = after refutes only
  bool anchor_on = frozen_base && use_lp &&
                   lp->getLpSolver().probeAnchorStore() == HighsStatus::kOk;
  bool anchor_dirty = false;    // base domain tightened since the anchor
  size_t dbg_reanchors = 0;
  // Pass-level wall split (HBS_PROBE_TRACE): where the probe time actually
  // goes -- forced-domain propagation vs LP solves vs everything else.
  const bool trace_time = probeEnv().trace;
  double dbg_t_prop = 0.0, dbg_t_lp = 0.0;
  // Decomposition of the non-LP pass wall (measured 53% on xu800/xu1000):
  // force changeBound, backtrack+flushDomain, decision cascades.
  double dbg_t_chg = 0.0, dbg_t_back = 0.0, dbg_t_dec = 0.0;
  const double dbg_pass_t0 = trace_time ? mipsolver.timer_.read() : 0.0;
  // Block classification of a forced bound, shared by the side-stats recorder
  // and the dual-skip experiment: a column pair's .second (lambda) lives in the
  // dual block; s / row-pins live in the primal block.
  std::vector<char> probe_is_lambda((size_t)num_col, 0);
  for (const auto& p : mipsolver.model_->bilevel_.pairs)
    if (p.second >= 0 && p.second < num_col) probe_is_lambda[p.second] = 1;
  for (const auto& p : mipsolver.model_->bilevel_.row_pairs)
    if (p.second >= 0 && p.second < num_col) probe_is_lambda[p.second] = 1;
  auto isDualForce = [&](const HighsDomainChange& f) {
    return !f.isRow && f.column >= 0 && f.column < num_col &&
           probe_is_lambda[f.column];
  };
  // HBS_PROBE_SKIP_DUAL_LP: skip the full-monolith LP solve for dual-side
  // (lambda=0) forces, but ONLY when the objective is provably frozen -- so the
  // skip can never miss an objective (cutoff) refute.  Frozen requires BOTH:
  //   (a) no coupling cut in the probe LP ties lambda to the objective, and
  //   (b) propagating lambda=0 changed no primal-block bound (no bridge into P).
  // When frozen, forcing lambda=0 leaves the P-only objective unchanged, so the
  // only refute it could ever produce is D-infeasibility (measured ~never); a
  // non-frozen dual force (coupled, or propagation bridged into P as on
  // neos-1109824) falls through to the full solve.  Mode 2 = unconditional skip
  // (the old ceiling experiment) for A/B.
  const int skip_dual_lp =
      probeEnv().skip_dual_lp;  // 0=off, 1=frozen-gated, 2=unconditional
  // Probe LP coupling flag: does any cut in the (copied) probe LP re-couple the
  // blocks?  Scanned once per pass -- when false, no lambda is objective-coupled
  // through a cut, so gate (a) is satisfied for every dual force.
  const bool probe_lp_coupled =
      (skip_dual_lp && use_lp) ? lp->hasCouplingCut(probe_is_lambda) : false;
  // HBS_PROBE_SIDE_STATS: recordProbeSide (namespace above) classifies each
  // forced-solve outcome by block; this flag gates the per-solve iteration
  // and wall snapshots that feed it.
  const bool side_stats_on = probeEnv().side_stats;
  // Evaluate one forced side on the base domain and return a VALID lower bound
  // on the objective over {improving solutions with this side forced}: +inf if
  // the side is refuted (propagation-infeasible, LP-infeasible, or a
  // dual-feasible LP bound >= cutoff), the LP objective when dual-feasible and
  // below the cutoff, or -inf when no valid bound is available (LP not
  // dual-feasible / propagation-only mode). Leaves `dom` unchanged -- the force
  // is backtracked. A returned bound >= cutoff means the side is refuted.
  auto evalSide = [&](const HighsDomainChange& force,
                      bool lp_allowed = true) -> double {
    ++dbg_scanned;
    // Re-anchor at the tightened base before probing: CHAIN from the current
    // basis to the new base optimum and anchor there (dom holds the base
    // domain here; the force is applied below).  Near-free after a decision.
    // (rationale + measurements: docs/compl_probe.md)
    if (anchor_on && anchor_dirty && use_lp && lp_allowed) {
      anchor_dirty = false;
      HighsLpRelaxation::Status st = lp->resolveLp(&dom);
      witness.harvest(*lp, st, cutoff, num_col);
      ++dbg_reanchors;
      if (lp->getLpSolver().probeAnchorStore() != HighsStatus::kOk)
        anchor_on = false;
    }
    // Per-eval propagation of the force (HBS_PROBE_EVALPROP: 2 = adaptive,
    // the default; 1 = always; 0 = never).  Skipping is VALID: the LP solves
    // a weaker relaxation, so z can only be weaker -- fewer decisions at
    // worst, never a wrong one.  Adaptive propagates for a warm-up window and
    // drops it if it refuted nothing. (measurements: docs/compl_probe.md)
    const int eval_prop_mode = probeEnv().eval_prop_mode;
    const bool eval_prop =
        eval_prop_mode == 1 ||
        (eval_prop_mode == 2 && (dbg_scanned <= 50 || dbg_prop > 0));
    // Dual-side (lambda=0) force?  Drives the skip gate and side stats.
    const bool dual_force = isDualForce(force);
    // Snapshot the change stack so we can tell whether propagating lambda=0
    // bridges into a PRIMAL bound (which would let the P-only objective move).
    const HighsInt nstack0 =
        (skip_dual_lp && dual_force) ? dom.getNumDomainChanges() : 0;
    {
      const double tc0 = trace_time ? mipsolver.timer_.read() : 0.0;
      dom.changeBound(force, HighsDomain::Reason::branching());
      if (trace_time) dbg_t_chg += mipsolver.timer_.read() - tc0;
    }
    if (!dom.infeasible() && eval_prop) {
      const double t0 = trace_time ? mipsolver.timer_.read() : 0.0;
      dom.propagate();
      if (trace_time) dbg_t_prop += mipsolver.timer_.read() - t0;
    }
    double z;
    bool wit_hit = false;
    bool ran_lp = false;
    // Frozen dual force => objective provably cannot move, so a full solve can
    // only ever return the base bound (non-refuting) or D-infeasibility; skip
    // it.  Frozen requires no coupling cut on lambda AND no primal bound
    // touched by propagation.  Mode 2 forces frozen=true (ceiling experiment).
    bool frozen = false;
    if (skip_dual_lp && dual_force && !dom.infeasible()) {
      if (skip_dual_lp >= 2) {
        frozen = true;
      } else if (!probe_lp_coupled) {
        frozen = probeForceStayedInDualBlock(dom, nstack0, num_col,
                                             probe_is_lambda);
      }
      if (frozen)
        g_probe_side_stats.gate_frozen_skip.fetch_add(1);
      else if (probe_lp_coupled)
        g_probe_side_stats.gate_kept_coupled.fetch_add(1);
      else
        g_probe_side_stats.gate_kept_bridge.fetch_add(1);
    }
    const bool lp_ok = lp_allowed && !(skip_dual_lp && dual_force && frozen);
    // HBS_PROBE_SIDE_STATS: snapshot iters + wall before the forced solve.
    int64_t side_it0 = 0;
    double side_wall0 = 0.0;
    if (side_stats_on && !dom.infeasible() && use_lp && lp_ok) {
      side_it0 = lp->getNumLpIterations();
      side_wall0 = mipsolver.timer_.read();
    }
    if (!dom.infeasible() && use_lp && lp_ok && witness_mode) {
      ++witness.dbg_lp_evals;
      wit_hit = witness.find(dom, cutoff, feastol, num_col);
      if (wit_hit) ++witness.dbg_hits;
    }
    if (dom.infeasible()) {
      ++dbg_prop;
      z = kHighsInf;
      recordProbeSide(cutoff, dual_force, /*ran_lp=*/false, /*prop_infeas=*/true,
                      HighsLpRelaxation::Status::kInfeasible, false, 0.0, 0, 0.0);
    } else if (use_lp && lp_ok && !(wit_hit && witness_mode >= 2)) {
      ran_lp = true;
      const int64_t it0 = witness_mode ? lp->getNumLpIterations() : 0;
      const double lp_t0 = trace_time ? mipsolver.timer_.read() : 0.0;
      HighsLpRelaxation::Status st = lp->resolveLp(&dom);
      if (trace_time) dbg_t_lp += mipsolver.timer_.read() - lp_t0;
      if (witness_mode)
        (wit_hit ? witness.dbg_iters_hit : witness.dbg_iters_miss) +=
            lp->getNumLpIterations() - it0;
      const double o = lp->getObjective();
      const bool dfeas = lp->unscaledDualFeasible(st);
      if (dfeas && o < kHighsInf) {
        dbg_minobj = std::min(dbg_minobj, o);
        dbg_maxobj = std::max(dbg_maxobj, o);
      }
      if (st == HighsLpRelaxation::Status::kInfeasible) {
        z = kHighsInf;
        ++dbg_lpref;
        // Harvest the refutation's dual proof (built by run() for the
        // Farkas-infeasible and objective-bound exits): sum vals*x <= rhs,
        // globalized against a pristine baseline domain, valid for every
        // improving solution. computeDualProof already declined (no
        // hasDualProof) whenever globalization failed -- locally pinned
        // rows, unfoldable infinite bounds, local-origin rows.
        if (proofs && proofs->size() < kProbeProofCap && lp->hasDualProof()) {
          const HighsInt* pinds;
          const double* pvals;
          double prhs;
          HighsInt plen;
          lp->getDualProof(pinds, pvals, prhs, plen);
          if (plen > 0)
            proofs->push_back({std::vector<HighsInt>(pinds, pinds + plen),
                               std::vector<double>(pvals, pvals + plen), prhs});
        }
      } else if (dfeas) {
        z = o;
        if (o >= cutoff)
          ++dbg_lpref;
        else if (seed_pseudocost && !force.isRow && force.column >= 0 &&
                 force.column < num_col) {
          compl_force0_degradation_[force.column] =
              std::max(0.0, o - complrootlpobj);
          // record WHERE the force pinned the column (0 for duals and
          // lower-side members; an upper-side member pins UP at its
          // reference bound), so the seeding computes a signed move
          compl_force0_target_[force.column] = force.boundval;
        }
      } else {
        z = -kHighsInf;  // no valid bound
      }
      // Count-mode soundness check: a witnessed side must never refute.
      if (wit_hit && z >= cutoff) ++witness.dbg_wrong;
      witness.harvest(*lp, st, cutoff, num_col);
      if (side_stats_on)
        recordProbeSide(cutoff, dual_force, /*ran_lp=*/true,
                        /*prop_infeas=*/false, st, dfeas, o,
                        lp->getNumLpIterations() - side_it0,
                        mipsolver.timer_.read() - side_wall0);
    } else {
      // LP skipped: witnessed (mode 2, cannot refute), aborted direction, or
      // unavailable. No valid lower bound either way.
      z = -kHighsInf;
    }
    {
      const double tb0 = trace_time ? mipsolver.timer_.read() : 0.0;
      dom.backtrack();
      if (use_lp && lp_allowed) lp->flushDomain(dom);
      if (trace_time) dbg_t_back += mipsolver.timer_.read() - tb0;
    }
    // Frozen-base rewind: drop this probe's pivots so the next solve
    // warm-starts from the anchored base basis.  Mode 1 rewinds after every
    // solve (measured net loss); mode 2 only after refuted evals, whose
    // objective-limit exit leaves a poor warm start.  On failure fall back
    // to chaining (correctness unaffected either way).
    // (measurements: docs/compl_probe.md)
    if (anchor_on && ran_lp && (frozen_base == 1 || z >= cutoff) &&
        lp->getLpSolver().probeAnchorRestore() != HighsStatus::kOk)
      anchor_on = false;
    return z;
  };
  // Apply a decided side globally (record it + cascade its propagation). Sets
  // `proved` if the decision makes the domain infeasible (root closure).
  // Decision-cascade propagation policy (HBS_PROBE_DECPROP): 1 = propagate
  // every decision, N>1 = batch every N-th, 0 = never.  Skipping is VALID
  // (the LP still gets the fixing itself via flushDomain; a weaker domain
  // only weakens later z bounds -- fewer decisions at worst, never wrong
  // ones), it only risks thinning the cascade.
  // (measurements: docs/compl_probe.md)
  const int dec_prop = probeEnv().dec_prop;
  int dec_since_prop = 0;
  auto applyDecision = [&](const HighsDomainChange& side) {
    const double td0 = trace_time ? mipsolver.timer_.read() : 0.0;
    // Futility-budget calibration datum: where the first fixing lands.
    if (out.empty() && probeEnv().trace)
      fprintf(stderr,
              "[probe] first decision after %zu evals / %.2f effort-secs\n",
              dbg_scanned, futilityElapsed());
    out.push_back(side);
    // Live streaming (HBS_PROBE_STREAM): the background side-probe publishes each
    // fixing to bgprobe_queue_ the moment it is found, so the main tree thread
    // applies it at its next coordination point instead of waiting for the whole
    // pass to finish. Globally valid + cutoff-monotone, so safe to inject anytime.
    if (stream_live) {
      std::lock_guard<std::mutex> lk(bgprobe_mutex_);
      bgprobe_queue_.push_back(side);
    }
    // Parallel root pass: publish to the cross-worker bus (peers drain at
    // their pair boundaries; our own push comes back and is skipped by the
    // already-tight guard).
    if (share) {
      std::lock_guard<std::mutex> lk(share->m);
      share->decisions.push_back(side);
    }
    dom.changeBound(side, HighsDomain::Reason::unspecified());
    if (!dom.infeasible() && dec_prop > 0 && ++dec_since_prop >= dec_prop) {
      dec_since_prop = 0;
      dom.propagate();
    }
    if (dom.infeasible()) proved = true;
    // The decision tightened the BASE domain, so the frozen anchor no longer
    // sits at the base optimum: probes rewinding to it would re-pivot through
    // every accumulated fixing.  Re-anchor at the new base before the next
    // probe.
    anchor_dirty = true;
    if (trace_time) dbg_t_dec += mipsolver.timer_.read() - td0;
  };
  // Cross-worker bus drain (parallel root pass): apply the decisions other
  // workers found since the last drain to this worker's private domain --
  // the cascade coupling across slices. Skips bounds already at least as
  // tight (own pushes come back through the bus). An infeasibility here is
  // a genuine closure proof: the domain holds only cutoff-valid decisions.
  size_t share_cursor = 0;
  std::vector<HighsDomainChange> share_fresh;
  bool seen_peer_decision = false;  // a parallel peer found a fixing
  auto drainShare = [&]() {
    if (!share || dom.infeasible()) return;
    share_fresh.clear();
    {
      std::lock_guard<std::mutex> lk(share->m);
      for (size_t k = share_cursor; k < share->decisions.size(); ++k)
        share_fresh.push_back(share->decisions[k]);
      share_cursor = share->decisions.size();
    }
    for (const HighsDomainChange& d : share_fresh) {
      // Any fresh bus item is proof the probe is productive SOMEWHERE, even
      // when this worker's domain already implies it (the tightness filters
      // below skip it) -- the futility gate must see that.
      seen_peer_decision = true;
      if (dom.infeasible()) break;
      if (!d.isRow) {
        if (d.column < 0 || d.column >= num_col) continue;
        if (d.boundtype == HighsBoundType::kUpper &&
            dom.col_upper_[d.column] <= d.boundval + feastol)
          continue;
        if (d.boundtype == HighsBoundType::kLower &&
            dom.col_lower_[d.column] >= d.boundval - feastol)
          continue;
      } else {
        if (d.column < 0 || d.column >= (HighsInt)dom.row_upper_.size())
          continue;
        if (d.boundtype == HighsBoundType::kUpper &&
            dom.row_upper_[d.column] <= d.boundval + feastol)
          continue;
        if (d.boundtype == HighsBoundType::kLower &&
            dom.row_lower_[d.column] >= d.boundval - feastol)
          continue;
      }
      dom.changeBound(d, HighsDomain::Reason::unspecified());
      if (!dom.infeasible() && dec_prop > 0 && ++dec_since_prop >= dec_prop) {
        dec_since_prop = 0;
        dom.propagate();
      }
      anchor_dirty = true;
    }
    if (dom.infeasible()) {
      proved = true;
      share->proved.store(true, std::memory_order_relaxed);
    }
  };
  size_t since_dec = 0, dec_hwm = out.size();
  bool seen_decision = false;
  auto stallCheck = [&]() -> bool {
    // Yield-stall, counted only after the first decision (a warm-up before the
    // first refutation is not a stall). Returns true to stop the pass.
    if (out.size() > dec_hwm) {
      dec_hwm = out.size();
      since_dec = 0;
      seen_decision = true;
    } else if (seen_decision && ++since_dec >= stall_limit) {
      return true;
    }
    return false;
  };
  // Value-ordered explore-then-commit (HBS_PROBE_ADAPT, default on): each
  // forced side -- A (dual lambda=0) and B (primal s=0/row active) -- runs an
  // INDEPENDENT yield-stall armed from the FIRST probe; stall_limit
  // consecutive misses on the highest-value pairs aborts that side (fall back
  // to propagation-only), a refutation revives it, both sides aborted breaks
  // the loop.  Skipping only ever forgoes a valid fixing (larger tree), never
  // emits a wrong one, so correctness holds regardless of stall_limit.
  const bool adapt = probeEnv().adapt;
  size_t missA_c = 0, missB_c = 0;      // column-loop per-side consecutive misses
  bool abortA_c = false, abortB_c = false;
  auto updateSide = [&](bool refuted, bool did_lp, size_t& miss, bool& aborted) {
    if (refuted) { miss = 0; aborted = false; }
    else if (did_lp && ++miss >= stall_limit) aborted = true;
  };
  // Futility gate (HBS_PROBE_FUTILITY = effort-seconds, default 30, 0
  // disables): abort a pass that has produced NO decision anywhere -- own,
  // peer, or closure -- after this much effort; once a pass finds any fixing
  // the gate is off (dry-up after productivity is stallCheck's job).  Like
  // the adapt/stall aborts above, stopping only ever forgoes potential
  // fixings, never emits a wrong one.  WALL-based on purpose:
  // objective-quality signals are family-dependent dead ends.
  // (dead-end catalog + measurements: docs/compl_probe.md)
  auto futileAbort = [&]() -> bool {
    if (futility_secs <= 0.0 || !use_lp) return false;
    if (!out.empty() || seen_peer_decision || proved) return false;
    if (futilityElapsed() < futility_secs) return false;
    if (probeEnv().trace)
      fprintf(stderr,
              "[probe-futility] abort: no decisions after %zu evals / %.1f "
              "effort-secs (%s; max forced obj %.6g, cutoff %.6g)\n",
              dbg_scanned, futilityElapsed(),
              futility_det ? "ticks" : "wall", dbg_maxobj, cutoff);
    return true;
  };
  for (size_t ii = 0; ii < order.size() && !proved; ++ii) {
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    drainShare();
    if (proved) break;
    // After the drain, so a peer decision published since the last pair
    // disarms the gate before it can fire.
    if (futileAbort()) break;
    const size_t i = order[ii];
    if (i >= pairs.size()) continue;
    const HighsInt s = pairs[i].first, lam = pairs[i].second;
    if (s < 0 || s >= num_col || lam < 0 || lam >= num_col) continue;
    // The s-side pin moves the column ONTO the pair's reference bound (see
    // HighsComplementarityPair); skip when the s side is already pinned
    // there or the dual is already zero.  bound_val == 0 with lower side
    // reproduces the historic "col_upper <= feastol" skip exactly.
    const double bv_i = pairs[i].bound_val;
    const HighsDomainChange s_pin{bv_i, s,
                                  pairs[i].at_upper ? HighsBoundType::kLower
                                                    : HighsBoundType::kUpper};
    const bool s_pinned = pairs[i].at_upper
                              ? dom.col_lower_[s] >= bv_i - feastol
                              : dom.col_upper_[s] <= bv_i + feastol;
    if (s_pinned || dom.col_upper_[lam] <= feastol) continue;
    // Evaluate BOTH sides on the base domain: side A forces lambda=0
    // (opposite: s pinned at its reference bound), side B pins s (opposite
    // lambda=0). Every solution takes one side, so opt >= min(zA, zB); both
    // >= cutoff proves no improving solution (root closure) even when
    // neither fixing propagates to infeasibility -- the case single-sided
    // probing misses. Exactly one side >= cutoff refutes it, so its
    // opposite is decided.
    const bool doA = !adapt || !abortA_c;   // LP-probe A unless that side aborted
    const bool doB = !adapt || !abortB_c;
    const double zA = evalSide({0.0, lam, HighsBoundType::kUpper}, doA);
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    const double zB = evalSide(s_pin, doB);
    const bool rA = zA >= cutoff, rB = zB >= cutoff;
    // Every improving solution takes one side of this pair, so its
    // objective is >= min(zA, zB); the pass-wide max over pairs is a valid
    // improving-solution lower bound. -inf sides (aborted / no LP bound)
    // contribute nothing; min >= cutoff is the closure case below.
    if (improving_lb) {
      const double pairV = std::min(zA, zB);
      if (pairV > *improving_lb && pairV < cutoff) *improving_lb = pairV;
    }
    // Re-sweep ordering signal: the pair's best finite forced objective.
    // Decided pairs are re-scan-guarded anyway; +inf (refuted) not stored.
    if (pair_z && i < pair_z->size()) {
      const double zbest = std::max(zA, zB);
      if (zbest > -kHighsInf && zbest < kHighsInf && zbest > (*pair_z)[i])
        (*pair_z)[i] = zbest;
    }
    // Two-sided branching value of this pair.  Only meaningful when BOTH
    // sides produced a finite bound (an aborted / witness-skipped side is
    // -inf and says nothing); a refuted side (+inf) means the pair is being
    // DECIDED right below, not branched on, so it is excluded too.
    if (pair_minz && i < pair_minz->size() && zA > -kHighsInf &&
        zB > -kHighsInf && zA < kHighsInf && zB < kHighsInf) {
      const double pairV = std::min(zA, zB);
      if (pairV > (*pair_minz)[i]) (*pair_minz)[i] = pairV;
    }
    if (rA && rB) {
      proved = true;
      break;
    }
    if (rA)
      applyDecision(s_pin);
    else if (rB)
      applyDecision({0.0, lam, HighsBoundType::kUpper});
    if (proved) break;
    if (adapt) {
      // Witness-skips count as misses: a hit means the LP would have returned
      // z<cutoff (a miss), so this reproduces the baseline scan/abort behavior
      // exactly -- the scan itself is not free (dense propagation per eval).
      updateSide(rA, doA, missA_c, abortA_c);
      updateSide(rB, doB, missB_c, abortB_c);
      if (abortA_c && abortB_c) break;   // both column-loop sides unproductive
    } else if (stallCheck()) {
      break;
    }
  }
  // Row-pin decisions change global ROW bounds. The serial root probe applies
  // them directly to the live domain, so it only pins while the tree is empty
  // (num_nodes guard; bit 4 overrides). The background side-probe (force_row_pins)
  // instead queues every decision for application at the sync barrier -- the same
  // safe global point as its column fixings -- so it may pin mid-search too. On
  // instances whose refutations come entirely from row pins (e.g. bmilplib_460_5),
  // this is what makes the side-probe productive at all.
  const bool allow_row_pins =
      do_row_pairs && (mode & 2) &&
      (force_row_pins || num_nodes == num_nodes_before_run || (mode & 16));
  size_t missA_r = 0, missB_r = 0;      // row-loop per-side consecutive misses
  bool abortA_r = false, abortB_r = false;
  for (size_t i = 0; i < row_pairs.size() && allow_row_pins && !proved; ++i) {
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    drainShare();
    if (proved) break;
    if (futileAbort()) break;
    const HighsInt row = row_pairs[i].first;
    const HighsInt lam = row_pairs[i].second;
    if (lam < 0 || lam >= num_col) continue;
    if (row < 0 || row >= (HighsInt)dom.row_upper_.size()) continue;
    if (dom.col_upper_[lam] <= feastol) continue;
    // The pin is the pair's stored side/reference bound; resolved when the
    // domain has already pinned the row active there (opposite-side bound at
    // bound_val) -- the per-pair form of the old collapsed-interval test.
    const double bv = row_pairs[i].bound_val;
    if (row_pairs[i].at_upper ? dom.row_lower_[row] >= bv - feastol
                              : dom.row_upper_[row] <= bv + feastol)
      continue;
    const HighsDomainChange pin =
        row_pairs[i].at_upper
            ? HighsDomainChange{bv, row, HighsBoundType::kLower, true}
            : HighsDomainChange{bv, row, HighsBoundType::kUpper, true};
    // side A forces lambda=0 (opposite = the row pin), side B forces the pin
    // (opposite lambda=0); closure/decision logic mirrors the column pairs.
    const bool doA = !adapt || !abortA_r;
    const bool doB = !adapt || !abortB_r;
    const double zA = evalSide({0.0, lam, HighsBoundType::kUpper}, doA);
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    const double zB = evalSide(pin, doB);
    const bool rA = zA >= cutoff, rB = zB >= cutoff;
    // Same improving-bound harvest as the column loop: residual-0 OR
    // lambda=0 covers every solution of a row pair.
    if (improving_lb) {
      const double pairV = std::min(zA, zB);
      if (pairV > *improving_lb && pairV < cutoff) *improving_lb = pairV;
    }
    if (rA && rB) {
      proved = true;
      break;
    }
    if (rA)
      applyDecision(pin);
    else if (rB)
      applyDecision({0.0, lam, HighsBoundType::kUpper});
    if (proved) break;
    if (adapt) {
      updateSide(rA, doA, missA_r, abortA_r);
      updateSide(rB, doB, missB_r, abortB_r);
      if (abortA_r && abortB_r) break;   // both row-loop sides unproductive
    } else if (stallCheck()) {
      break;
    }
  }
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe] pass done: scanned=%zu refuted=%zu (prop=%zu lp=%zu) "
            "decided=%zu stall_limit=%zu forced-obj[min=%.6g max=%.6g] "
            "cutoff=%.6g\n",
            dbg_scanned, dbg_prop + dbg_lpref, dbg_prop, dbg_lpref, out.size(),
            stall_limit, dbg_minobj, dbg_maxobj, cutoff);
  // Drop the frozen-base anchor: the LP object outlives the pass (bg sweeps,
  // depth-2 diag, -R bound LPs) and must go back to in-place factor updates.
  if (frozen_base && use_lp) {
    lp->getLpSolver().probeAnchorClear();
    if (probeEnv().trace)
      fprintf(stderr, "[probe-fb] anchor=%d reanchors=%zu\n", (int)anchor_on,
              dbg_reanchors);
  }
  if (trace_time) {
    const double pass_dt = mipsolver.timer_.read() - dbg_pass_t0;
    const double rest =
        pass_dt - dbg_t_lp - dbg_t_prop - dbg_t_chg - dbg_t_back - dbg_t_dec;
    fprintf(stderr,
            "[probe-time] pass=%.2fs lp=%.2fs (%.0f%%) prop=%.2fs (%.0f%%) "
            "chg=%.2fs (%.0f%%) back+flush=%.2fs (%.0f%%) dec=%.2fs (%.0f%%) "
            "rest=%.2fs (%.0f%%)\n",
            pass_dt, dbg_t_lp, 100.0 * dbg_t_lp / std::max(1e-9, pass_dt),
            dbg_t_prop, 100.0 * dbg_t_prop / std::max(1e-9, pass_dt),
            dbg_t_chg, 100.0 * dbg_t_chg / std::max(1e-9, pass_dt),
            dbg_t_back, 100.0 * dbg_t_back / std::max(1e-9, pass_dt),
            dbg_t_dec, 100.0 * dbg_t_dec / std::max(1e-9, pass_dt),
            rest, 100.0 * rest / std::max(1e-9, pass_dt));
  }
  // Signal closure to the peer workers of a parallel pass (their drains and
  // the shared cancel pick it up).
  if (share && proved) share->proved.store(true, std::memory_order_relaxed);
  if (witness_mode && witness.dbg_lp_evals) {
    fprintf(stderr,
            "[probe-wit] mode=%d lp_evals=%zu hits=%zu (%.1f%%) wrong=%zu "
            "pool=%zu checks=%zu\n",
            witness_mode, witness.dbg_lp_evals, witness.dbg_hits,
            100.0 * (double)witness.dbg_hits / (double)witness.dbg_lp_evals,
            witness.dbg_wrong, witness.pool.size(), witness.dbg_checks);
    if (witness_mode == 1)
      fprintf(stderr,
              "[probe-wit] iters/solve: witnessed=%.1f (n=%zu) "
              "unwitnessed=%.1f (n=%zu)\n",
              witness.dbg_hits
                  ? (double)witness.dbg_iters_hit / (double)witness.dbg_hits
                  : 0.0,
              witness.dbg_hits,
              witness.dbg_lp_evals > witness.dbg_hits
                  ? (double)witness.dbg_iters_miss /
                        (double)(witness.dbg_lp_evals - witness.dbg_hits)
                  : 0.0,
              witness.dbg_lp_evals - witness.dbg_hits);
  }
  return proved;
}

// Background side-probe thread body. FIRST initialises this thread's own
// thread-local HiGHS scheduler (a private 1-worker executor, no extra threads):
// resolveLp needs a worker deque, and a raw thread has none until this runs --
// that was the earlier crash. Then it keeps probing the private (root snapshot)
// domain+LP under the latest incumbent cutoff, re-arming when the tree tightens
// it, until cancelled or root closure is proved. Fully independent of the tree
// (no plunge/barrier coupling); fixings go to bgprobe_queue_ for the main thread
// to apply at the sync barrier.
void HighsMipSolverData::backgroundProbeLoop(HighsDomain& dom,
                                             HighsLpRelaxation& lp,
                                             const std::vector<size_t>& order,
                                             size_t stall_limit,
                                             const HighsDomain* proof_baseline) {
  // resolveLp needs a worker deque; a raw std::thread has none until it gets its
  // own thread-local executor. One private worker is enough (the LP solve itself
  // is serial and produces identical results to the main scheduler).
  highs::parallel::initialize_scheduler(1);
  double last_cutoff = kHighsInf;
  bool sweep_again = false;  // last sweep at the current cutoff landed fixings
  // Z-history re-sweep ordering (HBS_PROBE_ZORDER, default on): each pair's
  // best forced-LP objective from prior sweeps is monotone under a
  // tightening domain, so descending-z order front-loads the pairs a tighter
  // cutoff refutes next; -inf (never bounded) sorts last (stable sort).
  // Pure aggressiveness knob, thread-private.
  // (measurements: docs/compl_probe.md)
  const bool zorder_on = probeEnv().zorder;
  std::vector<double> pair_z(
      mipsolver.model_->bilevel_.pairs.size(), -kHighsInf);
  std::vector<size_t> zorder;
  size_t sweeps_done = 0;
  while (!bgprobe_cancel_.load(std::memory_order_relaxed)) {
    const double cutoff = bgprobe_cutoff_.load(std::memory_order_relaxed);
    // Sweep when the cutoff just tightened (fresh work) OR the previous sweep at
    // this cutoff landed fixings. One sweep is NOT the fixpoint: the yield-stall
    // truncates its dead tail, and a fixing recorded late in `order` tightens
    // columns an earlier sweep already passed -- so re-sweeping the (now tighter)
    // `dom` at the same cutoff can only refute more. Idle only once a sweep adds
    // nothing new. Terminates: each fixing collapses a pair column to its bound
    // (re-probe guarded), so total fixings <= #pair-columns and `found` empties
    // out. The side thread is otherwise asleep, so iterating to the fixpoint is
    // free wall-clock. Accumulated `dom` tightenings from a looser cutoff stay
    // valid, so a later tighter-cutoff sweep just finds still more.
    if (cutoff < last_cutoff || sweep_again) {
      last_cutoff = cutoff;
      std::vector<HighsDomainChange> found;
      // Publish each fixing live (inside probePass) as it is found rather than
      // batching the whole sweep to the queue at pass-end, so the main tree
      // thread prunes on them during search instead of after the pass. Default
      // ON for the background probe (j>=2); HBS_PROBE_STREAM=0 reverts to batch.
      const bool stream = probeEnv().stream;
      // By-product gates (shared with the serial probe): the improving-
      // solution bound and the refutation dual proofs.
      const bool rootlb_on = probeEnv().rootlb;
      const bool dualproof_on = probeEnv().dualproof;
      // Proof context: pristine spawn snapshot as baseline + this sweep's
      // cutoff (the objective limit the forced solves run under).
      if (dualproof_on && proof_baseline)
        lp.setSideThreadProofContext(proof_baseline, cutoff);
      double sweep_lb = -kHighsInf;
      std::vector<ProbeProof> sweep_proofs;
      // First sweep: spawn-time value order. Re-sweeps: descending best-z.
      const std::vector<size_t>* use_order = &order;
      if (zorder_on && sweeps_done > 0) {
        zorder = order;
        std::stable_sort(zorder.begin(), zorder.end(),
                         [&](size_t a, size_t b) {
                           return pair_z[a] > pair_z[b];
                         });
        use_order = &zorder;
      }
      ProbePassConfig cfg;
      cfg.force_row_pins = true;  // decisions queue to the sync barrier
      cfg.stream_live = stream;
      ProbePassOutputs sinks;
      sinks.improving_lb = rootlb_on ? &sweep_lb : nullptr;
      sinks.proofs = (dualproof_on && proof_baseline) ? &sweep_proofs : nullptr;
      sinks.pair_z = zorder_on ? &pair_z : nullptr;
      const bool proved = probePass(dom, &lp, cutoff, *use_order, stall_limit,
                                    bgprobe_cancel_, found, cfg, sinks);
      ++sweeps_done;
      // Publish the by-products: monotone atomic max for the bound, the
      // shared queue (with a total cap) for the proofs.
      if (sweep_lb > -kHighsInf) {
        double cur = bgprobe_improving_lb_.load(std::memory_order_relaxed);
        while (sweep_lb > cur &&
               !bgprobe_improving_lb_.compare_exchange_weak(
                   cur, sweep_lb, std::memory_order_relaxed)) {
        }
      }
      if (!sweep_proofs.empty()) {
        std::lock_guard<std::mutex> lk(bgprobe_mutex_);
        constexpr size_t kProofQueueCap = 1024;
        for (auto& p : sweep_proofs) {
          if (bgprobe_proofs_.size() >= kProofQueueCap) break;
          bgprobe_proofs_.push_back(std::move(p));
        }
      }
      sweep_again = !found.empty();
      if (!found.empty()) {
        if (probeEnv().trace)
          fprintf(stderr, "[probe-bg] sweep found %zu fixings (cutoff=%g)%s\n",
                  found.size(), cutoff, stream ? " [streamed live]" : "");
        if (!stream) {  // streaming already pushed each fixing as it was found
          std::lock_guard<std::mutex> lk(bgprobe_mutex_);
          for (const auto& d : found) bgprobe_queue_.push_back(d);
        }
      }
      if (proved) {
        bgprobe_proved_.store(true, std::memory_order_relaxed);
        return;
      }
    } else {
      // Idle until the cutoff is re-armed or the probe is torn down. The
      // timeout is only a safety net against a lost notify; the notify from
      // backgroundProbeSetCutoff/stopBackgroundProbe is the wake path.
      std::unique_lock<std::mutex> lk(bgprobe_mutex_);
      bgprobe_cv_.wait_for(lk, std::chrono::milliseconds(200), [&] {
        return bgprobe_cancel_.load(std::memory_order_relaxed) ||
               bgprobe_cutoff_.load(std::memory_order_relaxed) < last_cutoff;
      });
    }
  }
}

// Yield-stall limit for ONE complementarity probe pass -- the number of
// consecutive probes without a recorded decision that ends the pass. Single
// source of truth for the serial root probe and the background side-probe
// (the two formulas used to be duplicated, and the side-probe's copy ignored
// the env knobs even though the comment claimed otherwise).
//
//   stall_limit = max(_STALL_MIN, min(_STALL_MAX, _STALL_FRAC * total_pairs))
//
// The _FRAC term scales the tolerated dead tail with the model size. That is
// reasonable while the limit stays small, but it degenerates on large-pair
// models: the abort must be REACHABLE inside the wall budget, and the pass
// budget does not grow with the pair count. nw04-0.100000 has 17496 pairs =>
// limit 350, and the pass could only afford 345 consecutive misses in 53.7s
// before the global deadline hit -- so the abort never fired and the pass
// burned the entire budget for nothing. _STALL_MAX bounds the _FRAC term from
// above so that cannot happen. It only ever bites where _FRAC*pairs had
// already pushed the limit past it, so it is an EXACT no-op on every model
// whose limit was at the floor. _STALL_MIN stays the authoritative floor and
// wins if _STALL_MAX is set below it.
//
// The default 160 = 2 x _STALL_MIN is the measured knee, and it is NOT the
// smallest workable value: a flat 80 is cheaper wherever the cap bites, but
// nursesched-sprint02_0_100 (11040 pairs, uncapped limit 215) is SOLVED at
// -t 60 with _MAX >= 160 (37.4s, faster than the 45.8s uncapped run) and
// TIMES OUT at _MAX <= 120, losing 90 of its 934 fixings. Both reps, load ~1.
// So the tolerated dead tail cannot simply collapse to the floor.
// (sweeps + the full bite-set A/B: docs/compl_probe.md)
//
// _STALL_MAX <= 0 disables the cap (pre-2026-08-22 behaviour); _FRAC <= 0
// disables the stall abort entirely.
size_t HighsMipSolverData::complProbeStallLimit(size_t total_pairs) {
  static const double stall_frac = [] {
    const char* p = std::getenv("HIGHS_COMPL_PROBE_STALL_FRAC");
    return p ? std::atof(p) : 0.02;
  }();
  static const size_t stall_floor = [] {
    const char* p = std::getenv("HIGHS_COMPL_PROBE_STALL_MIN");
    return p ? (size_t)std::max(1L, std::atol(p)) : (size_t)80;
  }();
  static const size_t stall_cap = [] {
    const char* p = std::getenv("HIGHS_COMPL_PROBE_STALL_MAX");
    const long v = p ? std::atol(p) : 160L;
    return v > 0 ? (size_t)v : ~size_t(0);
  }();
  if (!(stall_frac > 0.0)) return ~size_t(0);
  const size_t scaled =
      std::min((size_t)(stall_frac * (double)total_pairs), stall_cap);
  return std::max(stall_floor, scaled);
}

// Default-on for j>=2 (HIGHS_COMPL_PROBE_BACKGROUND=0/1 overrides): the side
// probe owns complementarity probing so the serial root probe can be skipped.
bool HighsMipSolverData::complementarityBackgroundEnabled() const {
  if (highs::parallel::num_threads() < 2) return false;  // needs a spare thread
  if (const char* e = std::getenv("HIGHS_COMPL_PROBE_BACKGROUND"))
    return std::atoi(e) != 0;
  return true;
}

// Spawn the fully independent background side-probe thread. No-op unless enabled
// (complementarityBackgroundEnabled: default-on for j>=2), complementarity pairs
// exist, and an incumbent is available (probing needs a finite cutoff -- for
// LP-LP it comes from the root heuristics, which have run by now).
void HighsMipSolverData::startBackgroundProbe(HighsLpRelaxation& rootlp) {
  if (bgprobe_active_) return;
  if (!complementarityBackgroundEnabled()) return;
  const HighsLp* model = mipsolver.model_;
  if (model->bilevel_.pairs.empty()) return;
  if (upper_limit == kHighsInf || getDomain().infeasible()) return;

  const auto& pairs = model->bilevel_.pairs;
  // Private copies owned by the thread (kept alive via shared_ptr capture).
  auto dom = std::make_shared<HighsDomain>(getDomain());
  // Copying a domain silently re-registered the copy with the SHARED
  // cut/conflict pools, so main-thread pool callbacks (addCut/deleteCutNow/
  // performAging) mutated this domain cross-thread -- and its destructor
  // unregistered from the shared list on the bg thread. Detach on the main
  // thread, before the hand-over: the probe loses only cut/conflict-row
  // propagation (measured ~zero refutations from propagation anyway; the LP
  // copy still carries the cut rows for the LP-backed refutations).
  dom->detachFromPools();
  // Prefer the seeded probe LP (complprobelp: dual-feasible root basis + cuts,
  // the same the serial probe refutes from) over a raw getLp() copy.
  auto lp = complprobelp
                ? std::make_shared<HighsLpRelaxation>(*complprobelp)
                : std::make_shared<HighsLpRelaxation>(rootlp);
  // Side-thread hardening: never touch shared MIP state from run/resolveLp
  // (addIncumbent/trySolution, cliquetable, live global domain, shared
  // profiling) and never enter the IPM/presolve recovery re-solves.
  lp->setSideThreadMode();
  lp->setNoRecoveryResolve();
  // Private single-threaded profiling: solveLp dereferences the profiling
  // pointer unconditionally, but the shared mipsolver.profiling_ must not be
  // mutated from the side thread. Kept alive via the shared_ptr capture.
  auto prof = std::make_shared<HighsProfiling>();
  lp->getLpSolver().initializeSingleThreadedProfiling(prof.get());
  lp->setIterationLimit(1000);
  // Same probe-LP tuning as complementarityProbeSeedLp: perturbation stays
  // ON (load-bearing bailout trigger -- see the comment there);
  // HBS_PROBE_PERTURB=0 disables for experiments.
  const bool bg_probe_perturb = probeEnv().perturb;
  if (!bg_probe_perturb)
    lp->getLpSolver().setOptionValue(
        "dual_simplex_cost_perturbation_multiplier", 0.0);
  // Value-ordered scan (largest |root-LP value| first): shared with the serial
  // root probe -- free upside on the side.
  auto order =
      std::make_shared<std::vector<size_t>>(complementarityProbeOrder());
  const size_t stall_limit = complProbeStallLimit(pairs.size());
  // Pristine spawn-time snapshot: the dual-proof baseline (computeDualProof
  // folds the forced side and sweep-local decisions against it, globalizing
  // the proof). Detached like the working copy -- a registered copy would
  // re-open the shared-pool race -- and never propagated, only read.
  auto proof_baseline = std::make_shared<HighsDomain>(getDomain());
  proof_baseline->detachFromPools();

  bgprobe_cancel_.store(false);
  bgprobe_proved_.store(false);
  bgprobe_cutoff_.store(upper_limit, std::memory_order_relaxed);
  bgprobe_improving_lb_.store(-kHighsInf, std::memory_order_relaxed);
  bgprobe_active_ = true;
  bgprobe_thread_ = std::thread(
      [this, dom, lp, prof, order, stall_limit, proof_baseline]() {
        backgroundProbeLoop(*dom, *lp, *order, stall_limit,
                            proof_baseline.get());
      });
  if (probeEnv().trace)
    fprintf(stderr, "[probe-bg] started (%zu pairs, cutoff=%g)\n", pairs.size(),
            upper_limit);
}

// Stop and join the fully independent background side-probe (tree termination or
// restart). Sets cancel first so the loop exits promptly, then joins.
void HighsMipSolverData::stopBackgroundProbe() {
  if (!bgprobe_active_) return;
  bgprobe_cancel_.store(true, std::memory_order_relaxed);
  {
    // Empty lock: pairs the atomic store with the waiter's locked predicate
    // check so the notify cannot land in the check-then-wait window.
    std::lock_guard<std::mutex> lk(bgprobe_mutex_);
  }
  bgprobe_cv_.notify_all();
  if (bgprobe_thread_.joinable()) bgprobe_thread_.join();
  bgprobe_active_ = false;
  // The improving bound is a pure objective value -- keep it across the
  // teardown (it offset-round-trips through any following restart). Queued
  // fixings/proofs hold presolved-space indices and must be dropped.
  updateProbeImprovingLb(
      bgprobe_improving_lb_.load(std::memory_order_relaxed));
  bgprobe_improving_lb_.store(-kHighsInf, std::memory_order_relaxed);
  std::lock_guard<std::mutex> lk(bgprobe_mutex_);
  bgprobe_queue_.clear();
  bgprobe_proofs_.clear();
}

// Re-arm the side probe with a tightened cutoff (called on incumbent
// improvement). Monotone: only ever lowers the stored cutoff.
void HighsMipSolverData::backgroundProbeSetCutoff(double cutoff) {
  if (!bgprobe_active_) return;
  double cur = bgprobe_cutoff_.load(std::memory_order_relaxed);
  bool lowered = false;
  while (cutoff < cur) {
    if (bgprobe_cutoff_.compare_exchange_weak(cur, cutoff,
                                              std::memory_order_relaxed)) {
      lowered = true;
      break;
    }
  }
  if (lowered) {
    {
      // Empty lock: see stopBackgroundProbe -- prevents the lost-wakeup
      // window between the waiter's predicate check and its wait.
      std::lock_guard<std::mutex> lk(bgprobe_mutex_);
    }
    bgprobe_cv_.notify_all();
  }
}

// Move any queued fixings to `out` (main thread, at the sync barrier). Returns
// whether the side probe proved root closure.
bool HighsMipSolverData::backgroundProbeDrain(
    std::vector<HighsDomainChange>& out) {
  {
    std::lock_guard<std::mutex> lk(bgprobe_mutex_);
    out.swap(bgprobe_queue_);
    bgprobe_queue_.clear();
  }
  return bgprobe_proved_.load(std::memory_order_relaxed);
}

double HighsMipSolverData::backgroundProbeDrainByproducts(
    std::vector<ProbeProof>& proofs) {
  {
    std::lock_guard<std::mutex> lk(bgprobe_mutex_);
    proofs.swap(bgprobe_proofs_);
    bgprobe_proofs_.clear();
  }
  return bgprobe_improving_lb_.load(std::memory_order_relaxed);
}

HighsInt HighsMipSolverData::complementarityRootProbe(
    HighsLpRelaxation* rootlp) {
  const int mode = complProbeMode();
  // SERIAL-FIRST (default since 2026-07-17): the serial root probe runs at
  // every thread count; at j>=2 the background side-probe then owns the
  // mid-search re-sweeps (it sees the serial fixings in its spawn snapshot
  // and re-arms on incumbent improvement).  HIGHS_COMPL_PROBE_SERIAL=0
  // restores bg-only probing (A/B).
  // (decision rationale + measurements: docs/compl_probe.md)
  static const bool serial_first = [] {
    const char* p = std::getenv("HIGHS_COMPL_PROBE_SERIAL");
    return !p || std::atoi(p) != 0;
  }();
  if (complementarityBackgroundEnabled() && !serial_first) return 0;
  // Cumulative wall-clock budget (seconds) across all probe passes of a
  // run: probing re-fires on every incumbent improvement, and a single
  // pass is O(pairs) domain propagations plus warm-started LP re-solves.
  static const double budget = [] {
    const char* p = std::getenv("HIGHS_COMPL_PROBE_TIME");
    return p ? std::atof(p) : 5.0;
  }();
  // Per-pass budget: the first pass (numRestarts==0) gets the full limit;
  // each post-restart pass gets what is left of the cumulative limit,
  // floored at a small follow-up (HIGHS_COMPL_PROBE_MIN_FOLLOWUP, default
  // max(1, limit/5)) because the post-restart pass is load-bearing -- it
  // re-drives the complementarity separation to a fixpoint (see runSetup).
  // root_probe_time_ - complprobetime = time spent in PRIOR passes.
  double pass_budget = budget;
  if (numRestarts > 0 && budget > 0) {
    static const double min_followup = [] {
      const char* p = std::getenv("HIGHS_COMPL_PROBE_MIN_FOLLOWUP");
      return p ? std::atof(p) : std::max(1.0, budget / 5.0);
    }();
    const double prior = std::max(0.0, root_probe_time_ - complprobetime);
    pass_budget = std::max(budget - prior, min_followup);
  }
  if (!(mode & 3) || budget <= 0 || complprobetime >= pass_budget) return 0;
  if (upper_limit == kHighsInf || getDomain().infeasible()) return 0;
  // Probe passes run while the tree is empty (initial root processing,
  // post-restart); mid-search passes are opt-in via bit 3.
  if (num_nodes != num_nodes_before_run && !(mode & 8)) return 0;
  const HighsLp* model = mipsolver.model_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& row_pairs = model->bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) return 0;
  // With LP-backed probing requested but no root LP seen yet (incumbent
  // loaded before root processing), wait: evaluateRootLp probes moments
  // later with the LP available.
  if ((mode & 4) && !complprobelp && !rootlp) return 0;
  // one probing pass per incumbent improvement
  if (upper_limit >= complprobeupperlimit) return 0;
  complprobeupperlimit = upper_limit;

  getDomain().propagate();
  if (getDomain().infeasible()) return 0;

  const double probe_t0 = mipsolver.timer_.read();

  // The serial root probe blocks root processing, so a single pass must not
  // overrun the global time limit: pass it into probePass as an absolute
  // deadline (timer_ value; kHighsInf when no limit is set). Without this a
  // pass on a large pairs model ran to its yield-stall regardless of -t.
  //
  // NOTE this is the GLOBAL limit, deliberately -- `pass_budget` above gates
  // whether a pass STARTS, and does not cap one that has. A started pass runs
  // to its yield-stall, so HIGHS_COMPL_PROBE_TIME=5 routinely produces an 8.7s
  // pass. Tightening this to min(time_limit, probe_t0 + remaining) is a
  // one-liner and was measured: xuLarge800-4 -37..-48% and xuLarge600-10
  // -16..-18%, but interKP +16..+22%,
  // because interKP's fixing yield is back-loaded (3 fixings in the first 190
  // evals, 269 in the full 1190) and a truncated pass lands in a middle where
  // node LPs cost 2.2x the iterations per node of either extreme. Do not
  // "fix" this into a per-pass cap; the futile-pass case needs a yield-based
  // abort. See docs/compl_probe.md.
  const double probe_deadline = mipsolver.options_mip_->time_limit;

  // The private LP copy is taken from the root relaxation (with all cuts
  // added so far) the first time it is available and kept for the whole
  // run: later global bound changes reach it only through the probe
  // domain's changed columns, so its remaining bounds can be stale ==
  // looser -- which only weakens probes, never their validity.
  if ((mode & 4) && !complprobelp && rootlp) complementarityProbeSeedLp(*rootlp);
  const bool use_lp = (mode & 4) && complprobelp != nullptr;
  if (use_lp) complprobelp->setObjectiveLimit(upper_limit);

  const HighsInt num_col = mipsolver.numCol();

  // Only harvest per-side bounds for pseudocost seeding when the probe-seeded
  // pseudocost branching rule is selected; otherwise the store is never built.
  const bool leverage_on = complLeverageMax() > 0;
  const bool seed_pseudocost =
      mipsolver.options_mip_->mip_complementarity_branching_rule == 2;
  compl_leverage_pairs_.clear();
  if (seed_pseudocost) {
    compl_force0_degradation_.assign(num_col, -1.0);
    compl_force0_target_.assign(num_col, 0.0);
  }
  // Two-sided per-pair branching value for the leverage promotion below.
  std::vector<double> pair_minz;
  if (leverage_on) pair_minz.assign(pairs.size(), -kHighsInf);

  // All probing happens on a private copy of the global domain; only the
  // recorded decisions are applied back to the global domain at the end.
  HighsDomain probedom(getDomain());
  // Value-ordered scan (shared with the background side-probe): finds more
  // decisions on some instances, never fewer -- ordering is aggressiveness, not
  // validity.
  const std::vector<size_t> order = complementarityProbeOrder();
  // Yield-stall limit (HIGHS_COMPL_PROBE_STALL_FRAC / _MIN / _MAX) -- shared
  // with the background side-probe via complProbeStallLimit.
  const size_t total_pairs = pairs.size() + row_pairs.size();
  const size_t stall_limit = complProbeStallLimit(total_pairs);
  std::atomic<bool> no_cancel{false};
  std::vector<HighsDomainChange> decisions;
  // Multi-literal (depth-2) probing DIAGNOSTIC, env-gated -- measures whether
  // forcing COMBINATIONS of complementarity sides reaches the cutoff where
  // single sides do not. Run with `-j 1 HBS_PROBE_DEPTH2=1` (needs the serial
  // path + LP-backed probing). Zero cost when the env is unset.
  complementarityProbeDepth2Diag(use_lp ? complprobelp.get() : nullptr,
                                 upper_limit);
  // By-product gates (shared with the background side-probe).
  const bool rootlb_on = probeEnv().rootlb;
  const bool dualproof_on = probeEnv().dualproof;
  double improving_lb = -kHighsInf;
  std::vector<ProbeProof> proofs;
  // Parallel root pass (HIGHS_COMPL_PROBE_PAR = N workers; DEFAULT OFF):
  // fan the value-ordered scan out round-robin across k workers (private
  // detached domains + hardened LP copies, coupled through the decision bus).
  // Measured net-neutral-to-loss on the 4-core dev box (bandwidth-bound);
  // opt-in only for hardware whose bandwidth scales with cores.
  // (measurements: docs/compl_probe.md)
  static const int par_env = [] {
    const char* p = std::getenv("HIGHS_COMPL_PROBE_PAR");
    return p ? std::atoi(p) : 0;
  }();
  int num_workers = 1;
  if (par_env != 0 && !seed_pseudocost && use_lp && pairs.size() >= 64) {
    const int nt = (int)highs::parallel::num_threads();
    if (nt >= 2)
      num_workers = std::min(nt, par_env > 0 ? par_env : 4);
  }
  bool proved_no_improvement = false;
  if (num_workers > 1) {
    ProbeShare share;
    std::vector<std::vector<size_t>> slices(num_workers);
    for (size_t ii = 0; ii < order.size(); ++ii)
      slices[ii % num_workers].push_back(order[ii]);
    // Pristine proof baseline shared read-only by the side workers (worker 0
    // runs on this thread and globalizes against the live domain as before).
    HighsDomain par_proof_baseline(getDomain());
    par_proof_baseline.detachFromPools();
    struct ParWorker {
      std::unique_ptr<HighsDomain> dom;
      std::unique_ptr<HighsLpRelaxation> lp;
      std::unique_ptr<HighsProfiling> prof;
      std::vector<HighsDomainChange> dec;
      std::vector<ProbeProof> proofs;
      double lb = -kHighsInf;
      bool proved = false;
    };
    std::vector<ParWorker> workers(num_workers);
    for (int w = 1; w < num_workers; ++w) {
      workers[w].dom.reset(new HighsDomain(probedom));
      workers[w].dom->detachFromPools();
      workers[w].lp.reset(new HighsLpRelaxation(*complprobelp));
      workers[w].lp->setSideThreadMode();
      workers[w].lp->setNoRecoveryResolve();
      workers[w].prof.reset(new HighsProfiling());
      workers[w].lp->getLpSolver().initializeSingleThreadedProfiling(
          workers[w].prof.get());
      if (dualproof_on)
        workers[w].lp->setSideThreadProofContext(&par_proof_baseline,
                                                 upper_limit);
    }
    {
      std::vector<std::thread> threads;
      for (int w = 1; w < num_workers; ++w) {
        threads.emplace_back([&, w]() {
          highs::parallel::initialize_scheduler(1);
          ProbePassConfig cfg;
          cfg.do_row_pairs = false;  // side workers slice the column pairs only
          cfg.deadline = probe_deadline;
          ProbePassOutputs sinks;
          sinks.improving_lb = rootlb_on ? &workers[w].lb : nullptr;
          sinks.proofs = dualproof_on ? &workers[w].proofs : nullptr;
          sinks.share = &share;
          workers[w].proved =
              probePass(*workers[w].dom, workers[w].lp.get(), upper_limit,
                        slices[w], stall_limit, share.proved, workers[w].dec,
                        cfg, sinks);
        });
      }
      // Worker 0: this thread, on probedom/complprobelp as in the serial
      // path (live-domain proofs, row pairs allowed).
      ProbePassConfig cfg0;
      cfg0.deadline = probe_deadline;
      ProbePassOutputs sinks0;
      sinks0.improving_lb = rootlb_on ? &workers[0].lb : nullptr;
      sinks0.proofs = dualproof_on ? &workers[0].proofs : nullptr;
      sinks0.share = &share;
      workers[0].proved =
          probePass(probedom, use_lp ? complprobelp.get() : nullptr,
                    upper_limit, slices[0], stall_limit, share.proved,
                    workers[0].dec, cfg0, sinks0);
      for (std::thread& t : threads) t.join();
    }
    // The bus holds every decision exactly once (each pushed by its finder).
    decisions = std::move(share.decisions);
    for (const ParWorker& w : workers) {
      proved_no_improvement |= w.proved;
      if (w.lb > improving_lb) improving_lb = w.lb;
      for (const ProbeProof& p : w.proofs)
        if (proofs.size() < 256) proofs.push_back(p);
    }
    proved_no_improvement |= share.proved.load(std::memory_order_relaxed);
    if (probeEnv().trace)
      fprintf(stderr, "[probe-par] %d workers, %zu decisions merged\n",
              num_workers, decisions.size());
  } else {
    // THE shared probe pass -- identical code to the background side-probe.
    // The serial root probe applies its decisions directly to the live
    // domain, so it keeps the num_nodes guard on row pins
    // (force_row_pins=false). On this path run() builds refutation proofs
    // against the LIVE global domain (main thread), so they are already
    // globalized.
    ProbePassConfig cfg;
    cfg.seed_pseudocost = seed_pseudocost;
    cfg.deadline = probe_deadline;
    ProbePassOutputs sinks;
    sinks.improving_lb = rootlb_on ? &improving_lb : nullptr;
    sinks.proofs = dualproof_on ? &proofs : nullptr;
    sinks.pair_minz = leverage_on ? &pair_minz : nullptr;
    proved_no_improvement =
        probePass(probedom, use_lp ? complprobelp.get() : nullptr, upper_limit,
                  order, stall_limit, no_cancel, decisions, cfg, sinks);
  }

  // Seed pseudocosts from the harvested one-sided bounds (rule 2 only): each
  // forced column moved from its root LP value down to 0 with the observed
  // objective degradation -- exactly a down-branch pseudocost observation. Done
  // serially here (after any parallel merge), so the addObservation calls on
  // the shared pseudocost are single-threaded.
  if (seed_pseudocost && (HighsInt)complrootvalue.size() >= num_col) {
    HighsPseudocost& ps = getPseudoCost();
    for (HighsInt col = 0; col < num_col; ++col) {
      const double deg = compl_force0_degradation_[col];
      if (deg < 0.0) continue;              // unprobed / no LP bound
      // signed move from the root LP value to the recorded pin target
      // (target 0 for duals and lower-side members reproduces the historic
      // "down to 0"; an upper-side member seeds an UP observation)
      const double delta = compl_force0_target_[col] - complrootvalue[col];
      if (std::fabs(delta) <= feastol) continue;  // need a nonzero move
      ps.addObservation(col, delta, deg);   // delta<0 down, delta>0 up
    }
  }

  // LEVERAGE PROMOTION.  A pair whose TWO-SIDED probe value min(zA, zB)
  // covers a large slice of the root gap is a high-value branching dichotomy
  // -- but such a pair is usually SATISFIED by the node LP (its dual sits at 0
  // there), so HighsSearch's violation filter never offers it as a candidate
  // and the search grinds through the unit-leverage pairs instead.  Publish
  // the top few so selectBranchingCandidate can branch on them anyway.
  //
  // Why min and not the one-sided degradation: zeroing a dual can look
  // spectacular on its own (on mushroom-best 4230 of the error pairs report a
  // 4208 dual-side jump) while the sibling child stays at the root value, so
  // the branch is worth nothing.  min(zA, zB) is what the dichotomy actually
  // guarantees.
  //
  // The gate is deliberately narrow: at least `complLeverageFrac()` of the
  // root gap the probe measured against, and at most `complLeverageMax()`
  // pairs.  PRIORITY only, never a correctness input.
  // (mechanism + measurements: docs/compl_probe.md)
  if (leverage_on && upper_limit < kHighsInf && complrootlpobj > -kHighsInf) {
    const double root_gap = upper_limit - complrootlpobj;
    if (root_gap > feastol) {
      const double thresh = complrootlpobj + complLeverageFrac() * root_gap;
      std::vector<std::pair<double, HighsInt>> cand;
      for (size_t i = 0; i < pair_minz.size(); ++i)
        if (pair_minz[i] >= thresh) cand.emplace_back(pair_minz[i], (HighsInt)i);
      std::sort(cand.begin(), cand.end(),
                [](const std::pair<double, HighsInt>& a,
                   const std::pair<double, HighsInt>& b) {
                  return a.first > b.first;
                });
      const size_t keep = std::min<size_t>(cand.size(), complLeverageMax());
      compl_leverage_pairs_.reserve(keep);
      for (size_t k = 0; k < keep; ++k)
        compl_leverage_pairs_.push_back(cand[k].second);
      if (probeEnv().trace && !compl_leverage_pairs_.empty()) {
        fprintf(stderr,
                "[probe-lev] %zu/%zu promoted pair(s), rootlp=%.6g gap=%.6g "
                "thr=%.6g:",
                compl_leverage_pairs_.size(), cand.size(), complrootlpobj,
                root_gap, thresh);
        for (HighsInt p : compl_leverage_pairs_)
          fprintf(stderr, " %d(%.6g)", (int)p, pair_minz[p]);
        fprintf(stderr, "\n");
      }
    }
  }

  {
    const double _probe_dt = mipsolver.timer_.read() - probe_t0;
    complprobetime += _probe_dt;    // budget tracker (reset per runSetup)
    root_probe_time_ += _probe_dt;  // cumulative timing (never reset)
    if (probeEnv().trace)
      fprintf(stderr,
              "[probe-ser] pass #%d found %zu fixings in %.3fs "
              "(cutoff=%.6g, lp=%d)\n",
              (int)numRestarts, decisions.size(), _probe_dt, upper_limit,
              (int)use_lp);
  }
  if (proved_no_improvement) {
    // Valid under the cutoff: no solution below upper_limit exists.
    getDomain().markInfeasible();
    if (complRedcostLog())
      printf("[compl-probe] proved no improvement below cutoff\n");
    return (HighsInt)decisions.size();
  }
  for (const auto& d : decisions) {
    if (getDomain().infeasible()) break;
    getDomain().changeBound(d, HighsDomain::Reason::unspecified());
  }
  if (!decisions.empty() && !getDomain().infeasible()) getDomain().propagate();
  // Non-fixing by-products: fold the improving-solution bound into the
  // persistent max (consumed by every updateLowerBound call) and give the
  // harvested dual proofs their one-shot FBBT against the global domain.
  if (improving_lb > -kHighsInf) updateProbeImprovingLb(improving_lb);
  if (!proofs.empty() && !getDomain().infeasible()) {
    HighsInt proof_changes = 0;
    for (const auto& proof : proofs) {
      if (getDomain().infeasible()) break;
      proof_changes += applyProbeProofFBBT(proof);
    }
    if (proof_changes && !getDomain().infeasible()) getDomain().propagate();
    if (complRedcostLog() || probeEnv().trace)
      fprintf(stderr,
              "[compl-probe] %zu dual proofs harvested, %d global bounds "
              "tightened%s\n",
              proofs.size(), (int)proof_changes,
              getDomain().infeasible() ? " (domain infeasible)" : "");
  }
  if ((complRedcostLog() || probeEnv().trace) &&
      improving_lb > -kHighsInf)
    fprintf(stderr, "[compl-probe] improving-solution LB harvested: %.10g\n",
            improving_lb);
  if (complRedcostLog() && !decisions.empty())
    printf("[compl-probe] %d sides decided (%s%s)\n", (int)decisions.size(),
           use_lp ? "lp-backed" : "propagation-only",
           getDomain().infeasible() ? ", domain infeasible" : "");
  return (HighsInt)decisions.size();
}

HighsInt HighsMipSolverData::complementarityPropagateRootRedcost() {
  if (!(complRedcostMode() & 1)) return 0;
  if (complrootredcost.empty()) return 0;
  HighsInt num_changes = complementarityRedcostTighten(
      complrootredcost, complrootvalue, complrootlower, complrootlpobj,
      getDomain());
  if (num_changes && complRedcostLog())
    printf("[compl-redcost] root: %d tightenings (gap=%g%s)\n",
           (int)num_changes, upper_limit - complrootlpobj,
           getDomain().infeasible() ? ", infeasible" : "");
  if (num_changes && !getDomain().infeasible()) getDomain().propagate();
  return num_changes;
}

void HighsMipSolverData::removeFixedIndices() {
  integral_cols.erase(
      std::remove_if(integral_cols.begin(), integral_cols.end(),
                     [&](HighsInt col) { return getDomain().isFixed(col); }),
      integral_cols.end());
  integer_cols.erase(
      std::remove_if(integer_cols.begin(), integer_cols.end(),
                     [&](HighsInt col) { return getDomain().isFixed(col); }),
      integer_cols.end());
  implint_cols.erase(
      std::remove_if(implint_cols.begin(), implint_cols.end(),
                     [&](HighsInt col) { return getDomain().isFixed(col); }),
      implint_cols.end());
  continuous_cols.erase(
      std::remove_if(continuous_cols.begin(), continuous_cols.end(),
                     [&](HighsInt col) { return getDomain().isFixed(col); }),
      continuous_cols.end());
}

void HighsMipSolverData::init() {
  postSolveStack.initializeIndexMaps(mipsolver.numRow(), mipsolver.numCol());
  mipsolver.orig_model_ = mipsolver.model_;
  feastol = mipsolver.options_mip_->mip_feasibility_tolerance;
  epsilon = mipsolver.options_mip_->small_matrix_value;
  if (mipsolver.clqtableinit)
    cliquetable.buildFrom(mipsolver.orig_model_, *mipsolver.clqtableinit);
  cliquetable.setMinEntriesForParallelism(
      highs::parallel::num_threads() > 1
          ? mipsolver.options_mip_->mip_min_cliquetable_entries_for_parallelism
          : kHighsIInf);
  if (mipsolver.implicinit) implications.buildFrom(*mipsolver.implicinit);
  heuristic_effort = mipsolver.options_mip_->mip_heuristic_effort;
  detectSymmetries = mipsolver.options_mip_->mip_detect_symmetry;

  firstlpsolobj = -kHighsInf;
  rootlpsolobj = -kHighsInf;
  analyticCenterComputed = false;
  analyticCenterStatus = HighsModelStatus::kNotset;
  maxTreeSizeLog2 = 0;
  numRestarts = 0;
  numRestartsRoot = 0;
  numImprovingSols = 0;
  pruned_treeweight = 0;
  avgrootlpiters = 0;
  num_nodes = 0;
  num_nodes_before_run = 0;
  num_leaves = 0;
  num_leaves_before_run = 0;
  total_repair_lp = 0;
  total_repair_lp_feasible = 0;
  total_repair_lp_iterations = 0;
  total_lp_iterations = 0;
  heuristic_lp_iterations = 0;
  sepa_lp_iterations = 0;
  sb_lp_iterations = 0;
  total_lp_iterations_before_run = 0;
  heuristic_lp_iterations_before_run = 0;
  sepa_lp_iterations_before_run = 0;
  sb_lp_iterations_before_run = 0;
  num_disp_lines = 0;
  numCliqueEntriesAfterPresolve = 0;
  numCliqueEntriesAfterFirstPresolve = 0;
  cliquesExtracted = false;
  rowMatrixSet = false;
  lower_bound = -kHighsInf;
  upper_bound = kHighsInf;
  upper_limit = mipsolver.options_mip_->objective_bound;
  optimality_limit = mipsolver.options_mip_->objective_bound;
  primal_dual_integral.initialise();

  if (mipsolver.options_mip_->mip_report_level == 0)
    dispfreq = 0;
  else if (mipsolver.options_mip_->mip_report_level == 1)
    dispfreq = 2000;
  else
    dispfreq = 100;
}

void HighsMipSolverData::runMipPresolve(
    const HighsInt presolve_reduction_limit) {
  mipsolver.timer_.start(mipsolver.timer_.presolve_clock);
  presolve::HPresolve presolve;
  if (!presolve.okSetInput(mipsolver, presolve_reduction_limit)) {
    mipsolver.modelstatus_ = HighsModelStatus::kMemoryLimit;
    presolve_status = HighsPresolveStatus::kOutOfMemory;
  } else {
    // Presolve runs even when complementarity pairs are present.
    // HPresolve::complementarityBoundTighten (called inside fastPresolveLoop)
    // fixes dual variables whose slack is provably positive.  After presolve,
    // pair indices are remapped from original to presolved column space.
    mipsolver.modelstatus_ = presolve.run(postSolveStack);
    presolve_status = presolve.getPresolveStatus();
    remapComplementarityPairs();
    // Row-carried SD templates survive presolve (protected carrier rows,
    // pure index remap); mapped column-list templates are pushed through
    // the affine postsolve map.  Both keep the template usable WITH
    // presolve on, at the root and at tree nodes.  Legacy column-list
    // templates are only CLEARED off the presolve copy: presolve transforms
    // away ~half the SD base-form columns, so that representation cannot
    // survive (measured); its path runs presolve off and reads
    // orig_model_'s template directly.
    if (mipsolver.orig_model_->bilevel_.sd_template.base_row >= 0 ||
        !mipsolver.orig_model_->bilevel_.sd_template.links.empty())
      remapSdTemplate();
    // Same treatment for the capacity-bound links, so HighsSdCapBoundCuts
    // runs with presolve and restarts ON. This single hook covers the root
    // presolve, every restart, and the presolve-only path.
    if (!mipsolver.orig_model_->bilevel_.sd_capbound.links.empty())
      remapCapBoundLinks();
  }
  mipsolver.timer_.stop(mipsolver.timer_.presolve_clock);

  // Report the final presolve reductions unless this is a restart
  if (mipsolver.options_mip_->presolve != kHighsOffString && numRestarts == 0)
    reportPresolveReductions(mipsolver.options_mip_->log_options,
                             presolve_status, *mipsolver.orig_model_,
                             *mipsolver.model_);

  finalizeRootModel();
}

// SD/EF finalization phase (see the header comment): the explicit tail of
// runMipPresolve, so the pipeline reads presolve -> SD/EF finalization ->
// root.
void HighsMipSolverData::finalizeRootModel() {
  // Root SD aggregation, permanent-row delivery (the -R default, with
  // HBS_SD_AGGREGATE_ROWS=1): derive on the freshly presolved model and
  // append the rows BEFORE runSetup builds any row-indexed structure, so
  // they are ordinary model rows everywhere (node LPs, propagation,
  // conflicts).  Self-gates on the aggregate_root template and fires once
  // per solve (sd_root_agg_rows_done); the root cut-path delivery in
  // evaluateRootNode is the fallback when this did not run.
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
    addSdRootAggregateModelRows(*this);
}

// Shared inverse-map builder for the four remap/seed sites (see the header
// declaration): origColIndex[presolved_col] = original_col, inverted with
// the bounds guard on the original index.
HighsMipSolverData::PresolvedColMap HighsMipSolverData::buildPresolvedColMap(
    HighsInt n_pres) const {
  PresolvedColMap map;
  map.n_orig = mipsolver.orig_model_->num_col_;
  map.orig_col = postSolveStack.getOrigColsIndex();
  map.stack = &postSolveStack;
  map.presolved_of.assign(map.n_orig, -1);
  for (HighsInt j = 0; j < n_pres; ++j) {
    const HighsInt oc = map.orig_col[j];
    if (oc >= 0 && oc < map.n_orig) map.presolved_of[oc] = j;
  }
  return map;
}

void HighsMipSolverData::remapComplementarityPairs() {
  // The postsolve stack is cumulative: it is initialised once in init() with
  // the original dimensions, and getOrigColsIndex()[j] maps presolved column j
  // back to the *original* model column across all (restart) presolve rounds.
  //
  // Therefore we must always remap from the immutable original pairs (which
  // presolve never modifies) rather than from presolvedModel's pairs.  The
  // latter get overwritten with presolved indices here, and on a restart round
  // re-mapping them as if they were original indices would corrupt the result.
  const auto& orig_pairs = mipsolver.orig_model_->bilevel_.pairs;
  const auto& orig_row_pairs =
      mipsolver.orig_model_->bilevel_.row_pairs;
  if (orig_pairs.empty() && orig_row_pairs.empty()) return;

  // origColIndex[presolved_col] = original_col.  Build the inverse (shared
  // helper; carries the bounds guard).
  const HighsInt n_orig = mipsolver.orig_model_->num_col_;
  const PresolvedColMap cmap = buildPresolvedColMap(presolvedModel.num_col_);
  const std::vector<HighsInt>& presolved_of = cmap.presolved_of;

  // Keep only pairs where both sides survive presolve.  A side that was fixed
  // (necessarily to 0, since member columns are protected from substitution)
  // satisfies complementarity trivially, so dropping that pair is correct.
  // While remapping, categorise how presolve resolved each pair for reporting:
  // did it fix the primal lower-level variable, or the dual lower-level column?
  const double eps = feastol;
  // "fixed" counters mean VERIFIED here (bounds inspected in the presolved
  // model); "removed" means the side no longer exists so nothing could be
  // checked.  Keeping them apart matters: on OR30x100-0.75_4.dat-0 all 100
  // releases land in the removed bucket while the pre-presolve dual upper
  // bound was +inf, and reporting those as "dual fixed" hid that entirely.
  HighsInt col_kept = 0, col_primal_fixed = 0, col_dual_fixed = 0;
  HighsInt col_primal_removed = 0, col_dual_removed = 0;
  HighsInt zero_set_changed = 0;
  auto& pairs = presolvedModel.bilevel_.pairs;
  pairs.clear();
  pairs.reserve(orig_pairs.size());
  for (const auto& orig_pair : orig_pairs) {
    const HighsInt s = orig_pair.first, lam = orig_pair.second;
    const HighsInt ps = (s >= 0 && s < n_orig) ? presolved_of[s] : -1;
    const HighsInt pl = (lam >= 0 && lam < n_orig) ? presolved_of[lam] : -1;
    // A member whose ZERO SET presolve changed (shifting linear transform or
    // duplicate-column absorption) no longer encodes s*lambda = 0 under its
    // presolved identity: keeping the pair would enforce the WRONG product,
    // e.g. (s - lb)*lambda = 0 after an implied-integer bound shift.  All
    // such reductions are guarded off for members (convertImpliedInteger,
    // dup-col merge), so this should never fire -- it is the last line of
    // defence the sibling remaps (remapSdTemplate etc.) already have via
    // origColTransformed and this remap historically lacked.  Dropping the
    // pair relaxes the model; the final solve re-checks all pairs in the
    // original space and reports any residual violation.
    if ((ps >= 0 && postSolveStack.origColZeroSetChanged(s)) ||
        (pl >= 0 && postSolveStack.origColZeroSetChanged(lam))) {
      ++zero_set_changed;
      continue;
    }
    // A BOUND-AWARE pair's reference bound is a snapshot in the member's
    // original units, so ANY linear transform of the member invalidates it
    // -- including pure scalings, which the zero-set defence above ignores
    // by design (they preserve x == 0 but not x == bound_val).  HPresolve
    // skips scaling such members (colBoundPairPrimal), so this is the
    // last-line defence the zero-set check is for the historic pairs.
    // Dropping the pair relaxes the model; the final solve re-checks all
    // pairs in the original space.
    if ((orig_pair.at_upper || orig_pair.bound_val != 0.0) && ps >= 0 &&
        postSolveStack.origColTransformed(s)) {
      ++zero_set_changed;
      continue;
    }
    if (ps >= 0 && pl >= 0) {
      // both sides survive; a side pinned by bounds (fixed but not removed,
      // e.g. at a reduction limit) still satisfies the pair trivially -- do
      // not register it for branching.  "Pinned" for the primal side means
      // AT the pair's reference bound (bound_val == 0 with lower side
      // reduces to the historic at-zero test); for the dual side it stays
      // at zero.  A primal member whose presolved bound moved STRICTLY
      // INSIDE the reference bound can never be tight, which forces the
      // dual to zero -- commit that instead of keeping a pair whose
      // primal-tight child would be infeasible.
      const double bv = orig_pair.bound_val;
      const bool primal_pinned = presolvedModel.col_upper_[ps] <= bv + eps &&
                                 presolvedModel.col_lower_[ps] >= bv - eps;
      if (presolvedModel.col_upper_[pl] <= eps) {
        ++col_dual_fixed;
      } else if (primal_pinned) {
        ++col_primal_fixed;
      } else {
        // Keep the pair even when the presolved primal bound moved strictly
        // inside the reference bound (the primal-tight child is then
        // infeasible): node propagation's residual rule fixes the dual to
        // zero at the root, and mutating presolvedModel bounds here would
        // race the domain construction inside presolve.
        pairs.push_back({ps, pl, orig_pair.at_upper, bv});
        ++col_kept;
      }
    } else if (pl < 0) {
      // The dual column is GONE from the presolved model, so unlike the
      // branch above we cannot check that it was pinned at zero -- its bounds
      // no longer exist here, and HPresolve's complColFixValue (which does
      // carry the fix value) is private and cleared in shrinkProblem.  The
      // reduction is expected to be sound: dropResolvedComplementarityPairs
      // only releases a pair once complSideFixedAtZero() holds, and member
      // columns are protected from substitution.  But that is an invariant
      // maintained elsewhere, NOT something verified at this site, so count
      // it separately instead of asserting "fixed" the way this line used to.
      ++col_dual_removed;
    } else {
      ++col_primal_removed;  // primal side gone; same caveat as above
    }
  }

  // Row-based pairs: remap the row via origRowIndex and the dual column via
  // origColIndex.  The row and dual column are both protected from presolve
  // removal (rowComplMember / colComplMember), so surviving pairs keep both.
  HighsInt row_kept = 0, row_primal_active = 0, row_dual_fixed = 0;
  HighsInt row_dual_removed = 0;
  auto& row_pairs = presolvedModel.bilevel_.row_pairs;
  row_pairs.clear();
  if (!orig_row_pairs.empty()) {
    const HighsInt n_orig_row = mipsolver.orig_model_->num_row_;
    const HighsInt n_pres_row = presolvedModel.num_row_;
    const HighsInt* orig_row = postSolveStack.getOrigRowsIndex();
    std::vector<HighsInt> presolved_row_of(n_orig_row, -1);
    for (HighsInt i = 0; i < n_pres_row; ++i)
      presolved_row_of[orig_row[i]] = i;
    row_pairs.reserve(orig_row_pairs.size());
    for (const auto& orig_rpair : orig_row_pairs) {
      const HighsInt row = orig_rpair.first, lam = orig_rpair.second;
      const HighsInt pr =
          (row >= 0 && row < n_orig_row) ? presolved_row_of[row] : -1;
      const HighsInt pl = (lam >= 0 && lam < n_orig) ? presolved_of[lam] : -1;
      // Same zero-set defence as for column pairs above.
      if (pl >= 0 && postSolveStack.origColZeroSetChanged(lam)) {
        ++zero_set_changed;
        continue;
      }
      if (pr >= 0 && pl >= 0) {
        // A surviving row pinned to equality has its residual identically
        // zero -- the pair is trivially satisfied and must not be branched
        // on; likewise a dual pinned at zero by bounds.
        const double prl = presolvedModel.row_lower_[pr];
        const double pru = presolvedModel.row_upper_[pr];
        if (prl >= pru - eps) {
          ++row_primal_active;
        } else if (presolvedModel.col_upper_[pl] <= eps) {
          ++row_dual_fixed;
        } else {
          // Re-derive the pair's side metadata FROM THE PRESOLVED ROW rather
          // than carrying the original snapshot: unlike member columns,
          // member rows are legitimately rewritten by presolve (substitution
          // shifts, fixed-column removal, scaleMIP scaling including sense
          // flips), so the original-frame bound_val does not describe the
          // presolved row.  A surviving non-equality row is one-sided today
          // (ranged rows never reach the pipeline), which identifies the
          // side unambiguously; ranged-row support needs presolve to hand
          // its flip-maintained side through this boundary (see
          // HighsComplementarityRowPair).  This also subsumes the
          // "registration bound tightened strictly inside" deduction the
          // column pairs make from their frozen snapshot: for rows that
          // deduction lives where it is decidable, in HPresolve's
          // row-nonbinding certificate against the live reference bound.
          bool at_upper;
          if (prl <= -kHighsInf && pru < kHighsInf)
            at_upper = true;
          else if (pru >= kHighsInf && prl > -kHighsInf)
            at_upper = false;
          else {
            // Ranged survivor: cannot tell which side the original pair
            // bound.  Unreachable today (see above); dropping relaxes the
            // model, and the final solve re-checks all pairs in the
            // original space.
            ++zero_set_changed;
            continue;
          }
          row_pairs.push_back({pr, pl, at_upper, at_upper ? pru : prl});
          ++row_kept;
        }
      } else {
        // Row and/or dual column gone.  A "model may be relaxed" warning
        // here was retired: once the row is gone, the sound equality-pin
        // case is indistinguishable from a genuine relaxation, so it fired
        // on sound reductions.  The check now lives in
        // HPresolve::dropResolvedComplementarityPairs, which sees all three
        // release reasons at the moment of release.  What is left here is
        // bookkeeping. (retired-warning history: docs/misc.md)
        if (pl >= 0) {
          // Dual column survives and is pinned at zero: verified.
          ++row_dual_fixed;
        } else {
          // Dual column is GONE, so nothing here can check that it was pinned
          // at zero -- same situation as the column-pair path.  Count it as
          // unverified rather than asserting "fixed"; on co-100_0_100 all 201
          // releases land here, and reporting them as verified hid that.
          ++row_dual_removed;
        }
      }
    }
  }

  if (!mipsolver.submip &&
      (!orig_pairs.empty() || !orig_row_pairs.empty()))
    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        "Complementarity presolve\n"
        "  pair type       total     kept   primal fixed    dual fixed"
        "   removed (unverified)\n"
        "  column pairs   %6d   %6d         %6d        %6d"
        "         %6d/%6d\n"
        "  row pairs      %6d   %6d         %6d        %6d"
        "         %6d\n",
        (int)orig_pairs.size(), (int)col_kept, (int)col_primal_fixed,
        (int)col_dual_fixed, (int)col_primal_removed, (int)col_dual_removed,
        (int)orig_row_pairs.size(), (int)row_kept, (int)row_primal_active,
        (int)row_dual_fixed, (int)row_dual_removed);
  // Should-never-fire (see the zero-set comment in the loop): every
  // zero-set-changing reduction is guarded off for pair members, so a
  // nonzero count means a guard is missing and the model just got RELAXED.
  // Warn loudly rather than assert -- the relaxation is caught again by the
  // original-space complementarity re-check after the final solve.
  if (zero_set_changed > 0)
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                 "%d complementarity pair(s) dropped: presolve changed a "
                 "member's zero set despite member guards; model may be "
                 "relaxed\n",
                 (int)zero_set_changed);
}

void HighsMipSolverData::runSetup() {
  const HighsLp& model = *mipsolver.model_;

  // node cadence for publishing LP points to the user-solution callback
  if (const char* p = std::getenv("HIGHS_USERSOL_NODE_FREQ"))
    usersol_node_freq_ = std::atoll(p);
  if (const char* p = std::getenv("HIGHS_USERSOL_MIN_DEPTH"))
    usersol_min_depth_ = std::atoll(p);

  // Indicate that the first LP has not been solved
  this->getLp().setSolvedFirstLp(false);

  // Leverage-promoted branching pairs are indices into the PREVIOUS epoch's
  // pair list; a restart re-presolves and remaps.  Drop them here rather than
  // rely on complementarityRootProbe running again (it may be budget-skipped),
  // which would otherwise leave the search preferring an unrelated pair.
  compl_leverage_pairs_.clear();

  last_disptime = -kHighsInf;
  disptime = 0;

  // Transform the reference of the objective limit and lower/upper
  // bounds from the original model to the current model, undoing the
  // transformation done before restart so that the offset change due
  // to presolve is incorporated. Bound changes are transitory, so no
  // real gap change, and no update to P-D integral is necessary
  upper_limit -= mipsolver.model_->offset_;
  optimality_limit -= mipsolver.model_->offset_;

  lower_bound -= mipsolver.model_->offset_;
  upper_bound -= mipsolver.model_->offset_;
  // Same offset round-trip as lower_bound: the probe-derived improving
  // bound is a pure objective value and survives restarts (-inf stays -inf).
  if (compl_probe_improving_lb_ != -kHighsInf)
    compl_probe_improving_lb_ -= mipsolver.model_->offset_;

  if (mipsolver.solution_objective_ != kHighsInf) {
    // Assigning new incumbent
    incumbent = postSolveStack.getReducedPrimalSolution(mipsolver.solution_);
    // return the objective value in the transformed space
    double solobj =
        mipsolver.solution_objective_ * (int)mipsolver.orig_model_->sense_ -
        mipsolver.model_->offset_;
    // The complementarity term must be part of this check: a MIP start that
    // violates only s*lambda=0 is infeasible for the true problem, and
    // accepting it below would set upper_bound/upper_limit from it and could
    // prune the true optimum.  Mirrors the four-term check used when
    // transformed incumbents are re-validated (see currentFeasible in
    // transformNewIntegerFeasibleSolution).
    bool feasible = mipsolver.bound_violation_ <=
                        mipsolver.options_mip_->mip_feasibility_tolerance &&
                    mipsolver.integrality_violation_ <=
                        mipsolver.options_mip_->mip_feasibility_tolerance &&
                    mipsolver.row_violation_ <=
                        mipsolver.options_mip_->mip_feasibility_tolerance &&
                    mipsolver.complementarity_violation_ <=
                        mipsolver.options_mip_->mip_feasibility_tolerance;
    if (numRestarts == 0) {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "\nMIP start solution is %s, objective value is %.12g\n",
                   feasible ? "feasible" : "infeasible",
                   mipsolver.solution_objective_);
    }
    if (feasible && solobj < upper_bound) {
      double prev_upper_bound = upper_bound;

      upper_bound = solobj;

      bool bound_change = upper_bound != prev_upper_bound;
      if (!mipsolver.submip && bound_change)
        updatePrimalDualIntegral(lower_bound, lower_bound, prev_upper_bound,
                                 upper_bound);

      double new_upper_limit = computeNewUpperLimit(solobj, 0.0, 0.0);

      saveReportMipSolution(new_upper_limit);
      if (new_upper_limit < upper_limit) {
        upper_limit = new_upper_limit;
        optimality_limit =
            computeNewUpperLimit(solobj, mipsolver.options_mip_->mip_abs_gap,
                                 mipsolver.options_mip_->mip_rel_gap);
        nodequeue.setOptimalityLimit(optimality_limit);
      }
    }
    if (!mipsolver.submip && feasible && mipsolver.callback_->user_callback &&
        mipsolver.callback_->active[kCallbackMipSolution]) {
      assert(!mipsolver.submip);
      mipsolver.callback_->clearHighsCallbackOutput();
      mipsolver.callback_->data_out.mip_solution = mipsolver.solution_;
      const bool interrupt = interruptFromCallbackWithData(
          kCallbackMipSolution, mipsolver.solution_objective_,
          "Feasible solution");
      assert(!interrupt);
    }
  }

  if (mipsolver.numCol() == 0)
    addIncumbent(std::vector<double>(), 0, kSolutionSourceEmptyMip);

  redcostfixing = HighsRedcostFixing();
  // Fresh globalization kill-switch regime for this search phase (see
  // HighsMipSolverData.h / HighsComplementarityCuts). Matches the old
  // per-separator lifetime, which reset on each restart.
  globalize_attempts_.store(0);
  globalize_margin_dead_.store(0);
  globalize_phase_.store(0);
  cutuse_rounds_.store(0);
  cutuse_improving_.store(0);
  cutuse_phase_.store(0);
  complrootredcost.clear();
  complrootvalue.clear();
  complrootlower.clear();
  complrootlpobj = -kHighsInf;
  // Re-arm the probe only when the last restart actually changed the model
  // (compl_probe_rearm_, set by performRestart; true on the first setup).
  // An unchanged rebuild leaves cutoff and domain as the previous pass saw
  // them, so re-probing is provably dry. (measurements: docs/restart_policy.md)
  if (compl_probe_rearm_) complprobeupperlimit = kHighsInf;
  complprobetime = 0.0;  // probe budget tracker; reset per setup by design.
  // CONTRACT: do NOT make this budget cumulative (never-reset).  The
  // post-restart probe pass is load-bearing -- it drives the root
  // complementarity separation to a fixpoint; skipping it leaves the LP at a
  // degenerate vertex where root separation grinds all maxSepaRounds without
  // lifting the bound. (eil33 history: docs/compl_probe.md)
  // The *_time_ timing accumulators are NOT reset here -- they are read via
  // deltas in the [root-timing] block and a mid-eval reset would clobber a
  // live delta.
  complprobelp.reset();
  getPseudoCost() = HighsPseudocost(mipsolver);
  nodequeue.setNumCol(mipsolver.numCol());
  nodequeue.setOptimalityLimit(optimality_limit);

  continuous_cols.clear();
  integer_cols.clear();
  implint_cols.clear();
  integral_cols.clear();

  rowMatrixSet = false;
  if (!rowMatrixSet) {
    rowMatrixSet = true;
    highsSparseTranspose(model.num_row_, model.num_col_, model.a_matrix_.start_,
                         model.a_matrix_.index_, model.a_matrix_.value_,
                         ARstart_, ARindex_, ARvalue_);
    // (re-)initialize number of uplocks and downlocks
    uplocks.assign(model.num_col_, 0);
    downlocks.assign(model.num_col_, 0);
    for (HighsInt i = 0; i != model.num_col_; ++i) {
      HighsInt start = model.a_matrix_.start_[i];
      HighsInt end = model.a_matrix_.start_[i + 1];
      for (HighsInt j = start; j != end; ++j) {
        HighsInt row = model.a_matrix_.index_[j];

        if (model.row_lower_[row] != -kHighsInf) {
          if (model.a_matrix_.value_[j] < 0)
            ++uplocks[i];
          else
            ++downlocks[i];
        }
        if (model.row_upper_[row] != kHighsInf) {
          if (model.a_matrix_.value_[j] < 0)
            ++downlocks[i];
          else
            ++uplocks[i];
        }
      }
    }
  }

  rowintegral.resize(mipsolver.numRow());

  // compute the maximal absolute coefficients to filter propagation
  maxAbsRowCoef.resize(mipsolver.numRow());
  minAbsRowCoef.resize(mipsolver.numRow());
  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    double maxabsval = 0.0;
    double minabsval = 0.0;

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];
    bool integral = true;
    for (HighsInt j = start; j != end; ++j) {
      integral = integral && mipsolver.isColIntegral(ARindex_[j]) &&
                 fractionality(ARvalue_[j]) <= epsilon;

      const double absval = std::abs(ARvalue_[j]);
      maxabsval = std::max(maxabsval, absval);
      if (absval > 0.0)
        minabsval = minabsval == 0.0 ? absval : std::min(minabsval, absval);
    }

    if (integral) {
      if (presolvedModel.row_lower_[i] != -kHighsInf)
        presolvedModel.row_lower_[i] =
            std::ceil(presolvedModel.row_lower_[i] - feastol);

      if (presolvedModel.row_upper_[i] != kHighsInf)
        presolvedModel.row_upper_[i] =
            std::floor(presolvedModel.row_upper_[i] + feastol);
    }

    rowintegral[i] = integral;
    maxAbsRowCoef[i] = maxabsval;
    minAbsRowCoef[i] = minabsval;
  }

  // λ-cleanup structure for the current (re)presolved model.  Placed after
  // the row-wise matrix transpose and the integral row-bound rounding above
  // so the stored rows match what the tree solves; a restart lands here again
  // and the generation bump invalidates every worker's persistent cleanup LP.
  if (lambdaCleanupEnabled())
    lambda_cleanup_.build(*this);
  else
    // build() is what records why it did not build, so the one path that
    // never calls it has to record its own reason.
    lambda_cleanup_.build_status = HighsLambdaCleanup::BuildStatus::kDisabled;

  // compute row activities and propagate all rows once
  objectiveFunction.setupCliquePartition(getDomain(), cliquetable);
  getDomain().setupObjectivePropagation();
  getDomain().computeRowActivities();
  getDomain().propagate();
  if (getDomain().infeasible()) {
    if (std::getenv("HBS_SD_ROOT_AGG_DEBUG")) {
      std::printf("[sd-root-agg] debug: runSetup DOMAIN PROPAGATION proved "
                  "infeasibility (reason type %d index %d, stack pos %d)\n",
                  (int)getDomain().infeasibleReason().type,
                  (int)getDomain().infeasibleReason().index,
                  (int)getDomain().infeasiblePos());
      const auto& stk = getDomain().getDomainChangeStack();
      for (size_t k = 0; k < stk.size() && k < 8; ++k)
        std::printf("[sd-root-agg] debug: domchg[%zu] col %d %s %.12g "
                    "(reason type %d index %d)\n",
                    k, (int)stk[k].column,
                    stk[k].boundtype == HighsBoundType::kLower ? "lb" : "ub",
                    stk[k].boundval,
                    (int)getDomain().domchgReason((HighsInt)k).type,
                    (int)getDomain().domchgReason((HighsInt)k).index);
      if (getDomain().infeasibleReason().type >= -4 &&
          getDomain().infeasibleReason().type <= -3) {
      } else if (!stk.empty()) {
        const auto rsn = getDomain().domchgReason(0);
        if (rsn.type == -3 || rsn.type == -4) {
          const HighsInt row = rsn.index;
          std::printf("[sd-root-agg] debug: row %d domain minact %.12g "
                      "maxact %.12g, model lo %.12g up %.12g\n",
                      (int)row, getDomain().getMinActivity(row),
                      getDomain().getMaxActivity(row),
                      mipsolver.model_->row_lower_[row],
                      mipsolver.model_->row_upper_[row]);
          const HighsInt col = stk[0].column;
          std::printf("[sd-root-agg] debug: col %d model bounds [%.12g, "
                      "%.12g] domain [%.12g, %.12g]\n",
                      (int)col, mipsolver.model_->col_lower_[col],
                      mipsolver.model_->col_upper_[col],
                      getDomain().col_lower_[col],
                      getDomain().col_upper_[col]);
        }
      }
    }
    mipsolver.modelstatus_ = HighsModelStatus::kInfeasible;

    updateLowerBound(kHighsInf);

    pruned_treeweight = 1.0;
    return;
  }

  if (model.num_col_ == 0) {
    mipsolver.modelstatus_ = HighsModelStatus::kOptimal;
    return;
  }

  if (checkLimits()) return;
  // extract cliques if they have not been extracted before

  for (HighsInt col : getDomain().getChangedCols())
    implications.cleanupVarbounds(col);
  getDomain().clearChangedCols();

  getLp().getLpSolver().setOptionValue("presolve", kHighsOffString);

  checkObjIntegrality();
  rootlpsol.clear();
  firstlpsol.clear();
  HighsInt num_binary = 0;
  HighsInt num_domain_fixed = 0;
  maxTreeSizeLog2 = 0;
  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    switch (mipsolver.variableType(i)) {
      case HighsVarType::kContinuous:
        if (getDomain().isFixed(i)) {
          num_domain_fixed++;
          continue;
        }
        continuous_cols.push_back(i);
        break;
      case HighsVarType::kImplicitInteger:
        if (getDomain().isFixed(i)) {
          num_domain_fixed++;
          continue;
        }
        implint_cols.push_back(i);
        integral_cols.push_back(i);
        break;
      case HighsVarType::kInteger:
        if (getDomain().isFixed(i)) {
          num_domain_fixed++;
          if (fractionality(getDomain().col_lower_[i]) > feastol) {
            // integer variable is fixed to a fractional value -> infeasible
            if (std::getenv("HBS_SD_ROOT_AGG_DEBUG"))
              std::printf("[sd-root-agg] debug: runSetup FRACTIONAL-FIXED "
                          "integer col %d at %.12g\n",
                          (int)i, getDomain().col_lower_[i]);
            mipsolver.modelstatus_ = HighsModelStatus::kInfeasible;

            updateLowerBound(kHighsInf);

            pruned_treeweight = 1.0;
            return;
          }
          continue;
        }
        integer_cols.push_back(i);
        integral_cols.push_back(i);
        maxTreeSizeLog2 += (HighsInt)std::ceil(
            std::log2(std::min(1024.0, 1.0 + mipsolver.model_->col_upper_[i] -
                                           mipsolver.model_->col_lower_[i])));
        // NB Since this is for counting the number of times the
        // condition is true using the bitwise operator avoids having
        // any conditional branch whereas using the logical operator
        // would require a branch due to short circuit
        // evaluation. Semantically both is equivalent and correct. If
        // there was any code to be executed for the condition being
        // true then there would be a conditional branch in any case
        // and I would have used the logical to begin with.
        //
        // Hence any compiler warning can be ignored safely
        num_binary +=
            (static_cast<HighsInt>(mipsolver.model_->col_lower_[i] == 0.0) &
             static_cast<HighsInt>(mipsolver.model_->col_upper_[i] == 1.0));
        break;
      case HighsVarType::kSemiContinuous:
      case HighsVarType::kSemiInteger:
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kError,
                     "Semicontinuous or semiinteger variables should have been "
                     "reformulated away before HighsMipSolverData::runSetup() "
                     "is called.");
        throw std::logic_error("Unexpected variable type");
    }
  }

  basisTransfer();

  numintegercols = integer_cols.size();
  // Also gate on complementarity: the symmetry graph does not encode
  // (s,lambda) pairs, so detected generators need not map pairs to pairs --
  // orbital fixing derived from them is invalid for the true problem.  The
  // stabilizer machinery additionally cannot represent compl branchings
  // (continuous-column assert in computeStabilizerOrbits, row indices
  // misread as columns for row-active branches).  Pure LP-LP models never
  // reach this anyway (no binaries), but a mixed model with binaries AND
  // pairs must not run pair-blind symmetry.
  detectSymmetries = detectSymmetries && num_binary > 0 &&
                     mipsolver.model_->bilevel_.pairs.empty() &&
                     mipsolver.model_->bilevel_.row_pairs.empty();
  numCliqueEntriesAfterPresolve = cliquetable.getNumEntries();
  HighsInt num_col = mipsolver.numCol();
  HighsInt num_general_integer = numintegercols - num_binary;
  HighsInt num_implied_integer = implint_cols.size();
  HighsInt num_continuous = continuous_cols.size();
  assert(num_col == num_continuous + num_binary + num_general_integer +
                        num_implied_integer + num_domain_fixed);
  if (numRestarts == 0) {
    numCliqueEntriesAfterFirstPresolve = cliquetable.getNumEntries();
    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        // clang-format off
		 "\nSolving MIP model with:\n"
		 "   %" HIGHSINT_FORMAT " row%s\n"
		 "   %" HIGHSINT_FORMAT " col%s ("
		 "%" HIGHSINT_FORMAT" binary, "
		 "%" HIGHSINT_FORMAT " integer, "
		 "%" HIGHSINT_FORMAT" implied int., "
		 "%" HIGHSINT_FORMAT " continuous, "
		 "%" HIGHSINT_FORMAT " domain fixed)\n"
		 "   %" HIGHSINT_FORMAT " nonzero%s\n"
		 "   %" HIGHSINT_FORMAT " complementarity pair%s\n"
		 "   Thread count %" HIGHSINT_FORMAT " (of "
		 "%" HIGHSINT_FORMAT " threads). "
		 "Using %" HIGHSINT_FORMAT " max workers. "
		 "Parallel search %s\n",
        // clang-format on
        mipsolver.numRow(), mipsolver.numRow() == 1 ? "" : "s", num_col,
        num_col == 1 ? "" : "s", num_binary, num_general_integer,
        num_implied_integer, num_continuous, num_domain_fixed,
        mipsolver.numNonzero(), mipsolver.numNonzero() == 1 ? "" : "s",
        static_cast<HighsInt>(mipsolver.model_->bilevel_.pairs.size() +
                              mipsolver.model_->bilevel_.row_pairs.size()),
        (mipsolver.model_->bilevel_.pairs.size() +
         mipsolver.model_->bilevel_.row_pairs.size()) == 1
            ? ""
            : "s",
        HighsInt{highs::parallel::num_threads()},
        HighsInt{static_cast<int>(std::thread::hardware_concurrency())},
        mipsolver.getMaxNumWorkers(),
        mipsolver.getMaxNumWorkers() > 1 ? "on" : "off");
  } else {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Model after restart has "
                 // clang-format off
		 "%" HIGHSINT_FORMAT " row%s, "
		 "%" HIGHSINT_FORMAT " col%s ("
		 "%" HIGHSINT_FORMAT " bin., "
		 "%" HIGHSINT_FORMAT " int., "
		 "%" HIGHSINT_FORMAT " impl., "
		 "%" HIGHSINT_FORMAT " cont., "
		 "%" HIGHSINT_FORMAT " dom.fix.), "
		 "%" HIGHSINT_FORMAT " nonzero%s, and "
		 "%" HIGHSINT_FORMAT " complementarity pair%s\n",
                 // clang-format on
                 mipsolver.numRow(), mipsolver.numRow() == 1 ? "" : "s",
                 num_col, num_col == 1 ? "" : "s", num_binary,
                 num_general_integer, num_implied_integer, num_continuous,
                 num_domain_fixed, mipsolver.numNonzero(),
                 mipsolver.numNonzero() == 1 ? "" : "s",
                 static_cast<HighsInt>(
                     mipsolver.model_->bilevel_.pairs.size() +
                     mipsolver.model_->bilevel_.row_pairs.size()),
                 (mipsolver.model_->bilevel_.pairs.size() +
                  mipsolver.model_->bilevel_.row_pairs.size()) == 1
                     ? ""
                     : "s");
  }

  heuristics.setupIntCols();

#ifdef HIGHS_DEBUGSOL
  if (debugSolution.debugSolActive) {
    debugSolution.debugSolution.clear();
    debugSolution.debugSolution = postSolveStack.getReducedPrimalSolution(
        debugSolution.debugOrigSolution);
    debugSolution.debugSolObjective = 0;
    HighsCDouble debugsolobj = 0.0;
    for (HighsInt i = 0; i != mipsolver.numCol(); ++i)
      debugsolobj +=
          mipsolver.colCost(i) * HighsCDouble(debugSolution.debugSolution[i]);
    debugSolution.debugSolObjective = static_cast<double>(debugsolobj);
    debugSolution.registerDomain(getDomain());
    assert(checkSolution(debugSolution.debugSolution));
  }
#endif

  if (upper_limit == kHighsInf) analyticCenterComputed = false;
  analyticCenterStatus = HighsModelStatus::kNotset;
  analyticCenter.clear();

  symmetries.clear();

  if (numRestarts != 0)
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "\n");
}

double HighsMipSolverData::transformNewIntegerFeasibleSolution(
    const std::vector<double>& sol,
    const bool possibly_store_as_new_incumbent) {
  HighsSolution solution;
  solution.col_value = sol;
  solution.value_valid = true;
  // Perform primal postsolve to get the original column values
  postSolveStack.undoPrimal(*mipsolver.options_mip_, solution);
  // Determine the row values, as they aren't computed in primal
  // postsolve
  HighsStatus return_status =
      calculateRowValuesQuad(*mipsolver.orig_model_, solution);
  if (kAllowDeveloperAssert) assert(return_status == HighsStatus::kOk);
  bool allow_try_again = true;
try_again:

  // compute the objective value in the original space
  double bound_violation_ = 0;
  double row_violation_ = 0;
  double integrality_violation_ = 0;
  double complementarity_violation_ = 0;
  HighsCDouble mipsolver_quad_objective_value = 0;
  bool feasible = mipsolver.solutionFeasible(
      mipsolver.orig_model_, solution.col_value, &solution.row_value,
      bound_violation_, row_violation_, integrality_violation_,
      complementarity_violation_, mipsolver_quad_objective_value);
  double mipsolver_objective_value = double(mipsolver_quad_objective_value);
  if (!feasible && allow_try_again) {
    HighsLp fixedModel = *mipsolver.orig_model_;
    fixedModel.integrality_.clear();
    // Fix one side of each complementarity pair to zero in the repair LP,
    // rather than just clearing the pairs and letting the LP land wherever
    // it likes: clearing them (below) means nothing thereafter enforces
    // complementarity, so the repair could easily "succeed" with a point
    // that solutionFeasible then rejects anyway. Which side to pin is a
    // choice -- fixing either one to zero is sufficient for min(|a|,|b|)=0
    // -- so pick the side already closer to zero in the raw candidate, as
    // that is the side a consistent B&B branching decision would have
    // pinned. If that choice is incompatible with the integer fixing
    // below, the repair LP simply comes back infeasible and the original
    // (still-violating) solution falls through to be rejected as before.
    // A column fixed to [0,0] below is enforced only up to the LP's own
    // primal feasibility tolerance, so the repair LP can come back with e.g.
    // 3.8e-6 instead of exactly 0 -- close enough for the LP, but potentially
    // outside mip_feasibility_tolerance and so still rejected by
    // solutionFeasible. Since we deliberately fixed the column's bounds, its
    // true intended value is exactly 0; snap it after the solve (below)
    // instead of leaving that residual in.
    // (col, pin value) so the post-solve snap restores the intended value:
    // 0 for a dual victim or a lower-side primal at its zero bound, the
    // pair's reference bound for a bound-aware primal victim.
    std::vector<std::pair<HighsInt, double>> complementarity_zero_cols;
    for (const auto& pair : mipsolver.orig_model_->bilevel_.pairs) {
      if (pair.first < 0 || pair.first >= fixedModel.num_col_ ||
          pair.second < 0 || pair.second >= fixedModel.num_col_)
        continue;
      // compare RESIDUALS: the s side's distance from its reference bound
      // against the dual's distance from zero
      const double s_resid =
          pair.at_upper ? pair.bound_val - solution.col_value[pair.first]
                        : solution.col_value[pair.first] - pair.bound_val;
      HighsInt victim;
      double pin;
      if (std::fabs(s_resid) <= std::fabs(solution.col_value[pair.second])) {
        victim = pair.first;
        pin = pair.bound_val;
      } else {
        victim = pair.second;
        pin = 0.0;
      }
      fixedModel.col_lower_[victim] =
          std::max(fixedModel.col_lower_[victim], pin);
      fixedModel.col_upper_[victim] =
          std::min(fixedModel.col_upper_[victim], pin);
      complementarity_zero_cols.push_back({victim, pin});
    }
    for (const auto& pair : mipsolver.orig_model_->bilevel_.row_pairs) {
      const HighsInt row = pair.first;
      const HighsInt col = pair.second;
      if (row < 0 || row >= fixedModel.num_row_ || col < 0 ||
          col >= fixedModel.num_col_)
        continue;
      // Residual from the pair's stored reference bound (this loop runs in
      // the ORIGINAL model space, where the registration snapshot is
      // authoritative) -- no bound-structure/nearest-side reconstruction.
      const double a = solution.row_value[row];
      const double rowResid = pair.at_upper ? pair.bound_val - a
                                            : a - pair.bound_val;
      if (std::fabs(rowResid) <= std::fabs(solution.col_value[col])) {
        // Force the row active at the pair's reference bound.  Unlike a
        // fixed column, there is no single value to snap after the solve --
        // the row bound only constrains a combination of columns -- so this
        // side's residual is whatever the LP's own tolerance leaves it at;
        // if that's still too much, solutionFeasible correctly rejects the
        // repair rather than accepting a fabricated pass.
        if (pair.at_upper)
          fixedModel.row_lower_[row] = pair.bound_val;
        else
          fixedModel.row_upper_[row] = pair.bound_val;
      } else {
        fixedModel.col_lower_[col] = std::max(fixedModel.col_lower_[col], 0.0);
        fixedModel.col_upper_[col] = std::min(fixedModel.col_upper_[col], 0.0);
        complementarity_zero_cols.push_back({col, 0.0});
      }
    }
    fixedModel.bilevel_.pairs.clear();
    fixedModel.bilevel_.row_pairs.clear();
    for (HighsInt i = 0; i != mipsolver.orig_model_->num_col_; ++i) {
      if (!mipsolver.orig_model_->integrality_.empty() &&
          mipsolver.orig_model_->integrality_[i] == HighsVarType::kInteger) {
        double solval = std::round(solution.col_value[i]);
        fixedModel.col_lower_[i] = std::max(fixedModel.col_lower_[i], solval);
        fixedModel.col_upper_[i] = std::min(fixedModel.col_upper_[i], solval);
      }
    }
    this->total_repair_lp++;
    double time_available = std::max(
        mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.1);
    // Highs instantiation
    Highs tmpSolver;
    tmpSolver.setProfiling(mipsolver.profiling_);
    const bool debug_report = false;
    if (debug_report) {
      tmpSolver.setOptionValue("log_dev_level", 2);
      tmpSolver.setOptionValue("highs_analysis_level", 4);
    } else {
      tmpSolver.setOptionValue("output_flag", false);
    }
    // tmpSolver.setOptionValue("simplex_scale_strategy", 0);
    // tmpSolver.setOptionValue("presolve", kHighsOffString);
    tmpSolver.setOptionValue("time_limit", time_available);
    // Set primal feasibility tolerance for LP solves according to
    // mip_feasibility_tolerance. Interestingly, dual feasibility
    // tolerance not set to smaller tolerance as in
    // HighsLpRelaxationconstructor.
    double mip_primal_feasibility_tolerance =
        mipsolver.options_mip_->mip_feasibility_tolerance;
    if (!mipsolver.orig_model_->bilevel_.row_pairs.empty())
      // A row forced active for a complementarity pair (above) has no single
      // column to snap to an exact value afterward, unlike a fixed column --
      // its residual is whatever slack the LP's own tolerance allows. Give
      // it headroom under mip_feasibility_tolerance by keeping HiGHS's own
      // (tighter) default here instead of loosening to match, so the
      // residual lands well clear of the edge instead of right on it.
      mip_primal_feasibility_tolerance =
          std::min(mip_primal_feasibility_tolerance, 1e-7);
    tmpSolver.setOptionValue("primal_feasibility_tolerance",
                             mip_primal_feasibility_tolerance);
    // check if only root presolve is allowed
    const bool use_presolve = !mipsolver.options_mip_->mip_root_presolve_only;
    const std::string presolve =
        use_presolve ? kHighsChooseString : kHighsOffString;
    tmpSolver.setOptionValue("presolve", presolve);
    tmpSolver.passModel(std::move(fixedModel));
    // Until a good decision can be made on whether to use simplex,
    // HiPO or IPX to solve an LP without a basis, use simplex
    tmpSolver.setOptionValue("solver", kSimplexString);
    tmpSolver.optimizeLp();
    this->total_repair_lp_iterations +=
        tmpSolver.getInfo().simplex_iteration_count;
    if (tmpSolver.getInfo().primal_solution_status == kSolutionStatusFeasible) {
      this->total_repair_lp_feasible++;
      solution = tmpSolver.getSolution();
      // Snapping a forced-zero column is exact: we hard-fixed its bounds to
      // [0,0], so its true value is 0 and any nonzero the LP reports is pure
      // solve-tolerance noise. A forced-active row is different -- the row
      // bound only constrains a *combination* of columns, not any one of
      // them, so there is no single value to snap; the row's residual is
      // whatever it is once its (unsnapped) columns are fixed. Recompute row
      // values from the snapped columns instead of trusting the LP's own
      // row_value, since that's what solutionFeasible and the final
      // complementarity check both use.
      for (const auto& cp : complementarity_zero_cols)
        if (cp.first >= 0 && cp.first < (HighsInt)solution.col_value.size())
          solution.col_value[cp.first] = cp.second;
      if (!complementarity_zero_cols.empty())
        calculateRowValuesQuad(*mipsolver.orig_model_, solution);
      allow_try_again = false;
      goto try_again;
    }
  }

  const double transformed_solobj =
      static_cast<double>(static_cast<HighsInt>(mipsolver.orig_model_->sense_) *
                              mipsolver_quad_objective_value -
                          mipsolver.model_->offset_);

  // Possible MIP solution callback
  if (!mipsolver.submip && feasible && mipsolver.callback_->user_callback &&
      mipsolver.callback_->active[kCallbackMipSolution]) {
    mipsolver.callback_->clearHighsCallbackOutput();
    mipsolver.callback_->data_out.mip_solution = solution.col_value;
    const bool interrupt = interruptFromCallbackWithData(
        kCallbackMipSolution, mipsolver_objective_value, "Feasible solution");
    assert(!interrupt);
  }

  // Catch the case where the repaired solution now has worse objective
  // than the current stored solution
  if (transformed_solobj >= upper_bound && !sol.empty()) {
    return transformed_solobj;
  }

  if (possibly_store_as_new_incumbent) {
    // Store the solution as incumbent in the original space if there
    // is no solution or if it is feasible
    if (feasible) {
      // if (!allow_try_again)
      //   printf("repaired solution with value %g\n",
      //   mipsolver_objective_value);
      // store
      mipsolver.row_violation_ = row_violation_;
      mipsolver.bound_violation_ = bound_violation_;
      mipsolver.integrality_violation_ = integrality_violation_;
      mipsolver.complementarity_violation_ = complementarity_violation_;
      mipsolver.solution_ = std::move(solution.col_value);
      mipsolver.solution_objective_ = mipsolver_objective_value;
    } else {
      bool currentFeasible =
          mipsolver.solution_objective_ != kHighsInf &&
          mipsolver.bound_violation_ <=
              mipsolver.options_mip_->mip_feasibility_tolerance &&
          mipsolver.integrality_violation_ <=
              mipsolver.options_mip_->mip_feasibility_tolerance &&
          mipsolver.row_violation_ <=
              mipsolver.options_mip_->mip_feasibility_tolerance &&
          mipsolver.complementarity_violation_ <=
              mipsolver.options_mip_->mip_feasibility_tolerance;
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                   "Solution with objective %g has untransformed violations: "
                   "bound = %.4g; integrality = %.4g; row = %.4g; "
                   "complementarity = %.4g\n",
                   mipsolver_objective_value, bound_violation_,
                   integrality_violation_, row_violation_,
                   complementarity_violation_);
      if (!currentFeasible) {
        // if the current incumbent is non existent or also not feasible we
        // still store the new one
        mipsolver.row_violation_ = row_violation_;
        mipsolver.bound_violation_ = bound_violation_;
        mipsolver.integrality_violation_ = integrality_violation_;
        mipsolver.complementarity_violation_ = complementarity_violation_;
        mipsolver.solution_ = std::move(solution.col_value);
        mipsolver.solution_objective_ = mipsolver_objective_value;
      }

      // return infinity so that it is not used for bounding
      return kHighsInf;
    }
  }

  // return the objective value in the transformed space
  return transformed_solobj;
}

bool HighsMipSolverData::isPurePairModel() const {
  return numintegercols == 0 &&
         (!mipsolver.model_->bilevel_.pairs.empty() ||
          !mipsolver.model_->bilevel_.row_pairs.empty());
}

bool HighsMipSolverData::restartAllowed() const {
  if (!mipsolver.options_mip_->mip_allow_restart) return false;
  // A previous restart's rebuild came back byte-identical (pair-carrying
  // models only): further restarts from this state are provably dry and
  // the level-based trigger would re-fire them forever.  See
  // restart_sig_stalled_ in the header.
  if (restart_sig_stalled_) return false;
  // Pure complementarity model: restarts are disabled outright, for every
  // pair-branching rule -- pair branching depends on the basis lineage of
  // the incremental root process, and the dose-response measurement showed
  // every rule degrades per rebuild.  MIP-LP models (numintegercols > 0)
  // keep stock behavior. (dose-response measurements: docs/restart_policy.md)
  if (isPurePairModel()) return false;
  // The former bound-pair soundness quarantine (no restarts while bound-aware
  // column pairs are present) is retired: its trigger was root-caused to
  // implication RECORDING (row-bound stack entries harvested as column
  // bounds, now filtered in computeImplications), not the restart machinery.
  // (incident history: docs/restart_policy.md)
  return true;
}

double HighsMipSolverData::percentageInactiveIntegers() const {
  if (numintegercols == 0) {
    // Both pair types count: this percentage is the restart machinery's
    // yield predictor (root gate, checkRestart thresholds), and row-pin
    // resolutions are baked into a rebuild exactly like column fixings.
    // Counting only column pairs made a mostly-rows probe pass look like
    // ~0 yield. (measurements: docs/restart_policy.md)
    const HighsInt n_pairs =
        (HighsInt)(mipsolver.model_->bilevel_.pairs.size() +
                   mipsolver.model_->bilevel_.row_pairs.size());
    if (n_pairs == 0) return 0.0;
    const double feastol = mipsolver.options_mip_->mip_feasibility_tolerance;
    HighsInt n_resolved = 0;
    for (const auto& pair : mipsolver.model_->bilevel_.pairs) {
      // s side resolved when the domain pins it AT the pair's reference
      // bound (bound_val 0 with lower side reduces to the historic
      // col_upper <= feastol); dual side when pinned at zero.
      const bool s_resolved =
          pair.at_upper
              ? getDomain().col_lower_[pair.first] >=
                    pair.bound_val - feastol
              : getDomain().col_upper_[pair.first] <=
                    pair.bound_val + feastol;
      if (s_resolved || getDomain().col_upper_[pair.second] <= feastol)
        ++n_resolved;
    }
    // A row pair is resolved when its dual column is pinned to 0, or when
    // the domain pinned the row active at the pair's reference bound (the
    // primal-tight pin: the opposite side raised/lowered to bound_val).
    // Registration rejects equality rows, and the remap drops pairs whose
    // presolved row is an equality, so a pinned interval here is always the
    // domain's doing -- the historic model-open guard is subsumed by
    // testing the pin against bound_val.
    const HighsLp* model = mipsolver.model_;
    for (const auto& pair : model->bilevel_.row_pairs) {
      if (getDomain().col_upper_[pair.second] <= feastol) {
        ++n_resolved;
        continue;
      }
      const HighsInt row = pair.first;
      if (row < 0 || row >= (HighsInt)getDomain().row_lower_.size()) continue;
      const bool pinned_at_bound =
          pair.at_upper
              ? getDomain().row_lower_[row] >= pair.bound_val - feastol
              : getDomain().row_upper_[row] <= pair.bound_val + feastol;
      if (pinned_at_bound) ++n_resolved;
    }
    return 100.0 * static_cast<double>(n_resolved) / n_pairs;
  }
  return 100.0 *
         (1.0 - static_cast<double>(integer_cols.size() -
                                    cliquetable.getSubstitutions().size()) /
                    numintegercols);
}

void HighsMipSolverData::performRestart() {
  HighsBasis root_basis;
  HighsPseudocostInitialization pscostinit(
      getPseudoCost(), mipsolver.options_mip_->mip_pscost_minreliable,
      postSolveStack);

  mipsolver.pscostinit = &pscostinit;
  ++numRestarts;
  num_leaves_before_run = num_leaves;
  num_nodes_before_run = num_nodes;
  total_lp_iterations_before_run = total_lp_iterations;
  heuristic_lp_iterations_before_run = heuristic_lp_iterations;
  sepa_lp_iterations_before_run = sepa_lp_iterations;
  sb_lp_iterations_before_run = sb_lp_iterations;
  HighsInt numLpRows = getLp().getLp().num_row_;
  HighsInt numModelRows = mipsolver.numRow();
  HighsInt numCuts = numLpRows - numModelRows;
  // Signature of the model this restart replaces, compared after the
  // re-presolve below to decide whether the follow-up probe pass may
  // re-arm (compl_probe_rearm_): an unchanged rebuild means an unchanged
  // domain and cutoff, so the pass would be provably dry. Bounds and
  // matrix values are part of the signature (by copy) because a rebuild
  // can tighten a bound without touching any dimension or pair count --
  // dims alone classified such a rebuild as "unchanged" and wrongly
  // suppressed a probe pass that had new material to chew on. A spurious
  // "changed" (e.g. from a permuted but equal matrix) merely re-arms the
  // probe, which is the pre-change behavior -- safe direction.
  const auto model_signature = [](const HighsLp& lp) {
    return std::make_tuple(lp.num_row_, lp.num_col_, lp.a_matrix_.numNz(),
                           lp.bilevel_.pairs.size(),
                           lp.bilevel_.row_pairs.size(), lp.col_lower_,
                           lp.col_upper_, lp.row_lower_, lp.row_upper_,
                           lp.a_matrix_.value_);
  };
  // Both signature consumers (compl_probe_rearm_, restart_sig_stalled_) are
  // pair-model machinery; skip the O(nnz) bound/value deep copies on
  // pair-free models entirely.
  const bool signature_needed = !presolvedModel.bilevel_.pairs.empty() ||
                                !presolvedModel.bilevel_.row_pairs.empty();
  const auto prev_signature =
      signature_needed ? model_signature(presolvedModel)
                       : decltype(model_signature(presolvedModel))();
  if (numCuts > 0) postSolveStack.appendCutsToModel(numCuts);
  auto integrality = std::move(presolvedModel.integrality_);
  auto complementarity_pairs =
      std::move(presolvedModel.bilevel_.pairs);
  auto complementarity_row_pairs =
      std::move(presolvedModel.bilevel_.row_pairs);
  auto sd_template = std::move(presolvedModel.bilevel_.sd_template);
  double offset = presolvedModel.offset_;
  presolvedModel = getLp().getLp();
  presolvedModel.offset_ = offset;
  presolvedModel.integrality_ = std::move(integrality);
  // The B&B LP relaxation clears bilevel_.pairs and
  // bilevel_.row_pairs (it only stores LP structure). Restore both so
  // runMipPresolve() continues to skip presolve, preventing it from treating
  // this as a plain LP, and so the restarted presolve round keeps protecting
  // pair members (without the row pairs it would drop LL rows as redundant
  // and silently lose their complementarity).  Cut rows are appended after
  // the model rows, so the row indices stay valid.
  presolvedModel.bilevel_.pairs = std::move(complementarity_pairs);
  presolvedModel.bilevel_.row_pairs =
      std::move(complementarity_row_pairs);
  // Restore the SD template for the same reason.  The row-carried form
  // (base_row >= 0) lives in carrier rows of the presolved model: without
  // this restore the restart presolve round sees no carrier protection
  // (HPresolve::okSetInput reads it from bilevel_.sd_template), deletes the
  // carrier rows as free rows, and remapSdTemplate's validate-only
  // row-carried branch then resets the template -- silently disabling SD
  // projected cuts for the rest of the solve.  Its row indices survive the
  // LP copy by the same argument as row_pairs above.  The column-list form
  // is re-derived from the original model by remapSdTemplate either way;
  // restoring it here is harmless.
  presolvedModel.bilevel_.sd_template = std::move(sd_template);
#ifdef HIGHS_DEBUGSOL
  bool debugSolActive = false;
  std::swap(debugSolution.debugSolActive, debugSolActive);
#endif

  const HighsBasis& basis = firstrootbasis;
  if (basis.valid) {
    // if we have a basis after solving the root LP, we expand it to the
    // original space so that it can be used for constructing a starting basis
    // for the presolved model after the restart
    root_basis.col_status.resize(postSolveStack.getOrigNumCol());
    root_basis.row_status.resize(postSolveStack.getOrigNumRow(),
                                 HighsBasisStatus::kBasic);
    root_basis.valid = true;
    root_basis.useful = true;

    for (HighsInt i = 0; i < mipsolver.numCol(); ++i)
      root_basis.col_status[postSolveStack.getOrigColIndex(i)] =
          basis.col_status[i];

    HighsInt numRow = basis.row_status.size();
    for (HighsInt i = 0; i < numRow; ++i)
      root_basis.row_status[postSolveStack.getOrigRowIndex(i)] =
          basis.row_status[i];

    mipsolver.rootbasis = &root_basis;
  }

  // Transform the reference of the objective limit and lower/upper
  // bounds to the original model, since offset will generally change
  // in presolve. Bound changes are transitory, so no real gap change,
  // and no update to P-D integral is necessary
  upper_limit += mipsolver.model_->offset_;
  optimality_limit += mipsolver.model_->offset_;

  upper_bound += mipsolver.model_->offset_;
  lower_bound += mipsolver.model_->offset_;
  // -inf stays -inf (IEEE); pairs with the subtraction in runSetup.
  compl_probe_improving_lb_ += mipsolver.model_->offset_;

  // remove the current incumbent. Any incumbent is already transformed into the
  // original space and kept there
  incumbent.clear();
  pruned_treeweight = 0;
  nodequeue.clear();
  globalOrbits.reset();

  // Need to be able to set presolve reduction limit separately when
  // restarting - so that bugs in presolve restart can be investigated
  // independently (see #1553)
  //
  // However, when restarting, presolve is (naturally) applied to the
  // presolved problem, so have to control the number of _further_
  // presolve reductions
  //
  // The number of further presolve reductions must be positive,
  // otherwise the MIP solver cycles, hence
  // restart_presolve_reduction_limit cannot be zero
  //
  // Although postSolveStack.numReductions() is size_t, it makes no
  // sense to use presolve_reduction_limit when the number of
  // reductions is vast
  HighsInt num_reductions = HighsInt(postSolveStack.numReductions());
  HighsInt restart_presolve_reduction_limit =
      mipsolver.options_mip_->restart_presolve_reduction_limit;
  assert(restart_presolve_reduction_limit);
  HighsInt further_presolve_reduction_limit =
      restart_presolve_reduction_limit >= 0
          ? num_reductions + restart_presolve_reduction_limit
          : -1;
  runMipPresolve(further_presolve_reduction_limit);

  // Unchanged rebuild -> the post-restart probe pass would re-probe the
  // same pairs at the same cutoff and find nothing; tell runSetup not to
  // re-arm it. Any change (dims, nonzeros, pair counts) keeps the re-arm.
  const bool rebuild_unchanged =
      signature_needed && model_signature(presolvedModel) == prev_signature;
  compl_probe_rearm_ = !rebuild_unchanged;
  // An unchanged rebuild also stalls the restart trigger itself: the
  // fixing-rate level that fired this restart is untouched by a no-op
  // rebuild, so the next check re-fires on the same state, forever (see
  // restart_sig_stalled_ in the header).  Scoped to pair-carrying models:
  // the churn is driven by pair machinery (pair resolutions and pinned
  // members that presolve cannot bake into the rebuild), and stock MIP
  // behavior must not change on pair-free models.
  if (rebuild_unchanged && (!mipsolver.model_->bilevel_.pairs.empty() ||
                            !mipsolver.model_->bilevel_.row_pairs.empty()))
    restart_sig_stalled_ = true;

  if (mipsolver.modelstatus_ != HighsModelStatus::kNotset) {
    // transform the objective limit to the current model
    upper_limit -= mipsolver.model_->offset_;
    optimality_limit -= mipsolver.model_->offset_;

    if (mipsolver.modelstatus_ == HighsModelStatus::kOptimal) {
      mipsolver.mipdata_->upper_bound = 0;
      mipsolver.mipdata_->transformNewIntegerFeasibleSolution(
          std::vector<double>());
    } else {
      upper_bound -= mipsolver.model_->offset_;
    }

    // lower_bound still relates to the original model, and the offset
    // is never applied, since MIP solving is complete, and
    // lower_bound is set to upper_bound, so apply the offset now, so
    // that housekeeping in updatePrimalDualIntegral is correct
    lower_bound -= mipsolver.model_->offset_;

    // There must be a gap change, since it's now zero, so always call
    // updatePrimalDualIntegral (unless solving a sub-MIP)
    //
    // Surely there must be a lower bound change
    updateLowerBound(upper_bound, true,
                     mipsolver.modelstatus_ != HighsModelStatus::kOptimal);
    if (mipsolver.solution_objective_ != kHighsInf &&
        mipsolver.modelstatus_ == HighsModelStatus::kInfeasible)
      mipsolver.modelstatus_ = HighsModelStatus::kOptimal;
    return;
  }
  // Bounds are currently in the original space since presolve will have
  // changed offset_
#ifdef HIGHS_DEBUGSOL
  debugSolution.debugSolActive = debugSolActive;
#endif
  runSetup();
  if (mipsolver.terminate()) return;

  postSolveStack.removeCutsFromModel(numCuts);

  // HighsNodeQueue oldNodeQueue;
  // std::swap(nodequeue, oldNodeQueue);

  // Ensure master worker is pointing to the correct cut and conflict pools
  if (!workers.empty()) {
    workers[0].setCutPool(&getCutPool());
    workers[0].setConflictPool(&getConflictPool());
    workers[0].setGlobalDomain(&getDomain());
    workers[0].setPseudocost(&getPseudoCost());
    workers[0].upper_bound = upper_bound;
    workers[0].upper_limit = upper_limit;
    workers[0].optimality_limit = optimality_limit;
  }

  // remove the pointer into the stack-space of this function
  if (mipsolver.rootbasis == &root_basis) mipsolver.rootbasis = nullptr;
  mipsolver.pscostinit = nullptr;
}

void HighsMipSolverData::basisTransfer() {
  // if a root basis is given, construct a basis for the root LP from
  // in the reduced problem space after presolving
  if (mipsolver.rootbasis) {
    const HighsInt numRow = mipsolver.numRow();
    const HighsInt numCol = mipsolver.numCol();
    firstrootbasis.col_status.assign(numCol, HighsBasisStatus::kNonbasic);
    firstrootbasis.row_status.assign(numRow, HighsBasisStatus::kNonbasic);
    firstrootbasis.valid = true;
    firstrootbasis.alien = true;
    firstrootbasis.useful = true;

    for (HighsInt i = 0; i < numRow; ++i) {
      HighsBasisStatus status =
          mipsolver.rootbasis->row_status[postSolveStack.getOrigRowIndex(i)];
      firstrootbasis.row_status[i] = status;
    }

    for (HighsInt i = 0; i < numCol; ++i) {
      HighsBasisStatus status =
          mipsolver.rootbasis->col_status[postSolveStack.getOrigColIndex(i)];
      firstrootbasis.col_status[i] = status;
    }
  }
}

const std::vector<double>& HighsMipSolverData::getSolution() const {
  return incumbent;
}

bool HighsMipSolverData::addIncumbent(const std::vector<double>& sol,
                                      double solobj, const int solution_source,
                                      const bool print_display_line,
                                      const bool is_user_solution) {
  assert(!parallelLockActive());
  // Reject solutions that violate complementarity, column pairs and row pairs
  // alike (for a row pair the residual of the inequality row must be
  // complementary to its dual column).
  if (!complementarityFeasible(sol)) return false;
  const bool execute_mip_solution_callback =
      !is_user_solution && !mipsolver.submip &&
      (mipsolver.callback_->user_callback
           ? mipsolver.callback_->active[kCallbackMipSolution]
           : false);
  // Determine whether the potential new incumbent should be
  // transformed
  //
  // Happens if solobj improves on the upper bound or the MIP solution
  // callback is active
  const bool possibly_store_as_new_incumbent = solobj < upper_bound;
  const bool get_transformed_solution =
      possibly_store_as_new_incumbent || execute_mip_solution_callback;
  // Get the transformed objective and solution if required
  const double transformed_solobj =
      get_transformed_solution ? transformNewIntegerFeasibleSolution(
                                     sol, possibly_store_as_new_incumbent)
                               : 0;
  const bool highs_solution_report = false;
  if (solution_source == kSolutionSourceHighsSolution && highs_solution_report
      //&& possibly_store_as_new_incumbent
  ) {
    std::stringstream ss;
    ss.str(std::string());
    ss << highsFormatToString(
        "HighsMipSolverData::addIncumbent HiGHS solution Obj "
        "= %15.8g; UB = %15.8g; Obj-UB = %11.4g; PossAdd = %s",
        solobj, upper_bound, solobj - upper_bound,
        possibly_store_as_new_incumbent ? "T" : "F");
    if (possibly_store_as_new_incumbent)
      ss << highsFormatToString(
          "; TransObj = %15.8g; TransObj-UB = %11.4g; TransSolobj < UB %s",
          transformed_solobj, transformed_solobj - upper_bound,
          transformed_solobj < upper_bound ? "T" : "F");
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s\n", ss.str().c_str());
    fflush(stdout);
  }
  if (possibly_store_as_new_incumbent) {
    solobj = transformed_solobj;
    if (solobj >= upper_bound) return false;

    double prev_upper_bound = upper_bound;

    upper_bound = solobj;
    for (HighsMipWorker& worker : workers) {
      worker.upper_bound = upper_bound;
    }

    bool bound_change = upper_bound != prev_upper_bound;
    if (!mipsolver.submip && bound_change)
      updatePrimalDualIntegral(lower_bound, lower_bound, prev_upper_bound,
                               upper_bound);

    // Assigning new incumbent
    incumbent = sol;
    double new_upper_limit = computeNewUpperLimit(solobj, 0.0, 0.0);

    if (!is_user_solution && !mipsolver.submip)
      saveReportMipSolution(new_upper_limit);
    if (new_upper_limit < upper_limit) {
      ++numImprovingSols;
      upper_limit = new_upper_limit;
      optimality_limit =
          computeNewUpperLimit(solobj, mipsolver.options_mip_->mip_abs_gap,
                               mipsolver.options_mip_->mip_rel_gap);
      nodequeue.setOptimalityLimit(optimality_limit);
      for (HighsMipWorker& worker : workers) {
        worker.upper_limit = upper_limit;
        worker.optimality_limit = optimality_limit;
      }
      debugSolution.newIncumbentFound();
      getDomain().propagate();
      if (!getDomain().infeasible())
        redcostfixing.propagateRootRedcost(mipsolver);
      if (!getDomain().infeasible()) {
        const double _rc_t0 = mipsolver.timer_.read();
        complementarityPropagateRootRedcost();
        compl_redcost_time_ += mipsolver.timer_.read() - _rc_t0;
      }
      // The probe's only product is complementarity pair fixings, which serve
      // the tree.  Once `lower_bound > optimality_limit` the bound certifies
      // this incumbent optimal and there is no tree left to serve, so the pass
      // cannot change any outcome.  (measurements: docs/compl_probe.md)
      if (!getDomain().infeasible() && lower_bound <= optimality_limit)
        complementarityRootProbe();

      // Two calls to printDisplayLine added for completeness,
      // ensuring that when the root node has an integer solution, a
      // logging line is issued

      if (getDomain().infeasible()) {
        pruned_treeweight = 1.0;
        nodequeue.clear();
        if (print_display_line)
          printDisplayLine(solution_source);  // Added for completeness
        return true;
      }
      cliquetable.extractObjCliques(mipsolver);
      if (getDomain().infeasible()) {
        pruned_treeweight = 1.0;
        nodequeue.clear();
        if (print_display_line)
          printDisplayLine(solution_source);  // Added for completeness
        return true;
      }
      pruned_treeweight += nodequeue.performBounding(upper_limit);
      printDisplayLine(solution_source);
    }
  } else if (incumbent.empty())
    // Assigning new incumbent
    incumbent = sol;

  return true;
}

static std::array<char, 22> convertToPrintString(int64_t val) {
  decltype(convertToPrintString(std::declval<int64_t>())) printString = {};
  double l = std::log10(std::max(1.0, double(val)));
  switch (int(l)) {
    case 0:
    case 1:
    case 2:
    case 3:
    case 4:
    case 5:
      std::snprintf(printString.data(), printString.size(), "%" PRId64, val);
      break;
    case 6:
    case 7:
    case 8:
      std::snprintf(printString.data(), printString.size(), "%" PRId64 "k",
                    val / 1000);
      break;
    default:
      std::snprintf(printString.data(), printString.size(), "%" PRId64 "m",
                    val / 1000000);
  }

  return printString;
}

static std::array<char, 22> convertToPrintString(double val,
                                                 const char* trailingStr = "") {
  decltype(convertToPrintString(std::declval<double>(),
                                std::declval<char*>())) printString = {};
  double l = std::abs(val) == kHighsInf
                 ? 0.0
                 : std::log10(std::max(1e-6, std::abs(val)));
  switch (int(l)) {
    case 0:
    case 1:
    case 2:
    case 3:
      std::snprintf(printString.data(), printString.size(), "%.10g%s", val,
                    trailingStr);
      break;
    case 4:
      std::snprintf(printString.data(), printString.size(), "%.11g%s", val,
                    trailingStr);
      break;
    case 5:
      std::snprintf(printString.data(), printString.size(), "%.12g%s", val,
                    trailingStr);
      break;
    case 6:
    case 7:
    case 8:
    case 9:
    case 10:
      std::snprintf(printString.data(), printString.size(), "%.13g%s", val,
                    trailingStr);
      break;
    default:
      std::snprintf(printString.data(), printString.size(), "%.9g%s", val,
                    trailingStr);
  }

  return printString;
}

void HighsMipSolverData::printSolutionSourceKey() const {
  std::stringstream ss;
  // Last MipSolutionSource enum is kSolutionSourceCleanup - which is
  // not a solution source, but used to force the last logging line to
  // be printed
  const int last_enum = kSolutionSourceCount - 1;
  // Set the index of the last solution source to be printed in each
  // line of the key. Four or five can be printed, depending on the
  // lengths of the solution source strings in that line
  std::vector<int> limits = {4, 9, 14, last_enum};
  assert(last_enum > limits[limits.size() - 2]);

  ss.str(std::string());
  for (int k = 0; k < limits[0]; k++) {
    if (k == 0) {
      ss << "\nSrc: ";
    } else {
      ss << "; ";
    }
    ss << solutionSourceToString(k) << " => "
       << solutionSourceToString(k, false);
  }
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "%s;\n", ss.str().c_str());
  int to_line = limits.size() - 1;
  for (int line = 0; line < to_line; line++) {
    ss.str(std::string());
    for (int k = limits[line]; k < limits[line + 1]; k++) {
      if (k == limits[line]) {
        ss << "     ";
      } else {
        ss << "; ";
      }
      ss << solutionSourceToString(k) << " => "
         << solutionSourceToString(k, false);
    }
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s%s\n", ss.str().c_str(), line < to_line - 1 ? ";" : "");
  }
}

void HighsMipSolverData::printDisplayLine(const int solution_source) {
  // MIP logging method
  //
  // Note that if the original problem is a maximization, the cost
  // coefficients are negated so that the MIP solver only solves a
  // minimization. Hence, in preparing to print the display line, the
  // dual bound (lb) is always less than the primal bound (ub). When
  // printed, the sense of the optimization is applied so that the
  // values printed correspond to the original objective.

  // No point in computing all the logging values if logging is off
  bool output_flag = *mipsolver.options_mip_->log_options.output_flag;
  if (!output_flag) return;

  bool timeless_log = mipsolver.options_mip_->timeless_log;
  disptime = timeless_log ? disptime + 1 : mipsolver.timer_.read();
  if (solution_source == kSolutionSourceNone &&
      disptime - last_disptime <
          mipsolver.options_mip_->mip_min_logging_interval)
    return;
  last_disptime = disptime;

  // Bilevel (complementarity pairs present): the root phase is reported as
  // plain sentences instead (root relaxation / cut separation, printed from
  // evaluateRootNode), so the B&B table starts only after the end-of-root
  // heuristics query -- during root evaluation the tree columns carry no
  // information (0 nodes, static bounds). Plain MIP output is unchanged.
  // Placed AFTER the min-interval gate so the MIP-logging callback below
  // keeps its stock cadence: monitoring must not go dark for the whole root
  // phase just because the table row is suppressed.
  if (root_eval_active_ && (!mipsolver.model_->bilevel_.pairs.empty() ||
                            !mipsolver.model_->bilevel_.row_pairs.empty())) {
    mipsolver.callback_->clearHighsCallbackOutput();
    const bool interrupt = interruptFromCallbackWithData(
        kCallbackMipLogging, mipsolver.solution_objective_, "MIP logging");
    assert(!interrupt);
    return;
  }
  std::string time_string =
      timeless_log ? "" : highsFormatToString(" %7.1fs", disptime);

  // Bilevel: an extra table section reporting complementarity violation of the
  // current relaxation point (only when the model carries complementarity
  // pairs, so plain MIP output is unchanged).
  const bool has_compl =
      !mipsolver.model_->bilevel_.pairs.empty() ||
      !mipsolver.model_->bilevel_.row_pairs.empty();
  const std::string compl_hdr0 = has_compl ? " Complementarity |" : "";
  const std::string compl_hdr1 = has_compl ? "  #Viol   MaxViol |" : "";

  if (num_disp_lines % 20 == 0) {
    // The "Src:" legend is verbose reference material; show it only under -V.
    if (num_disp_lines == 0 && std::getenv("HBS_VERBOSE")) printSolutionSourceKey();
    std::string work_string0 = timeless_log ? "   Work" : "      Work      ";
    std::string work_string1 = timeless_log ? "LpIters" : "LpIters     Time";
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 // clang-format off
	"\n        Nodes      |    B&B Tree     |            Objective Bounds              |  Dynamic Constraints |%s %s\n"
	  "Src  Proc. InQueue |  Leaves   Expl. | BestBound       BestSol              Gap |   Cuts   InLp Confl. |%s %s\n\n",
                 // clang-format on
                 compl_hdr0.c_str(), work_string0.c_str(), compl_hdr1.c_str(),
                 work_string1.c_str());

    //"   %7s | %10s | %10s | %10s | %10s | %-15s | %-15s | %7s | %7s "
    //"| %8s | %8s\n",
    //"time", "open nodes", "nodes", "leaves", "lpiters", "dual bound",
    //"primal bound", "cutpool", "confl.", "gap", "explored");
  }

  ++num_disp_lines;

  // Complementarity violation of the current relaxation point: for each pair
  // the residual is min(|a|, |b|) -- column pairs use the two column values,
  // row pairs use (row slack to the active bound, dual value) -- matching the
  // leaf-feasibility / branching test. #Viol counts pairs above feastol.
  std::string compl_val;
  if (has_compl) {
    const std::vector<double>& sol =
        getLp().getLpSolver().getSolution().col_value;
    char buf[64];
    if (sol.empty()) {
      std::snprintf(buf, sizeof(buf), " %6s %9s", "-", "-");
    } else {
      HighsInt num_viol = 0;
      double max_viol = 0.0;
      complementarityFeasible(sol, &num_viol, &max_viol);
      std::snprintf(buf, sizeof(buf), " %6" HIGHSINT_FORMAT " %9.2e", num_viol,
                    max_viol);
    }
    compl_val = buf;
  }

  auto print_nodes = convertToPrintString(num_nodes);
  auto queue_nodes = convertToPrintString(nodequeue.numActiveNodes());
  auto print_leaves = convertToPrintString(num_leaves - num_leaves_before_run);

  double explored = 100 * double(pruned_treeweight);

  double lb;
  double ub;
  double gap = limitsToGap(lower_bound, upper_bound, lb, ub);
  gap *= 1e2;
  if (mipsolver.options_mip_->objective_bound < ub)
    ub = mipsolver.options_mip_->objective_bound;

  auto print_lp_iters = convertToPrintString(total_lp_iterations);
  HighsInt dynamic_constraints_in_lp =
      getLp().numRows() > 0 ? getLp().numRows() - getLp().getNumModelRows() : 0;
  if (upper_bound != kHighsInf) {
    std::array<char, 22> gap_string = {};
    if (gap >= 9999.)
      std::strcpy(gap_string.data(), "Large");
    else
      std::snprintf(gap_string.data(), gap_string.size(), "%.2f%%", gap);

    std::array<char, 22> ub_string;
    if (mipsolver.options_mip_->objective_bound < ub) {
      ub_string =
          convertToPrintString((int)mipsolver.orig_model_->sense_ * ub, "*");
    } else
      ub_string = convertToPrintString((int)mipsolver.orig_model_->sense_ * ub);

    auto lb_string =
        convertToPrintString((int)mipsolver.orig_model_->sense_ * lb);

    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        // clang-format off
                 " %s %7s %7s   %7s %6.2f%%   %-15s %-15s %8s   %6" HIGHSINT_FORMAT " %6" HIGHSINT_FORMAT " %6" HIGHSINT_FORMAT "%s   %7s%s\n",
        // clang-format on
        solutionSourceToString(solution_source).c_str(), print_nodes.data(),
        queue_nodes.data(), print_leaves.data(), explored, lb_string.data(),
        ub_string.data(), gap_string.data(), getCutPool().getNumCuts(),
        dynamic_constraints_in_lp, getConflictPool().getNumConflicts(),
        compl_val.c_str(), print_lp_iters.data(), time_string.c_str());
  } else {
    std::array<char, 22> ub_string;
    if (mipsolver.options_mip_->objective_bound < ub) {
      ub_string =
          convertToPrintString((int)mipsolver.orig_model_->sense_ * ub, "*");
    } else
      ub_string = convertToPrintString((int)mipsolver.orig_model_->sense_ * ub);

    auto lb_string =
        convertToPrintString((int)mipsolver.orig_model_->sense_ * lb);

    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        // clang-format off
        " %s %7s %7s   %7s %6.2f%%   %-15s %-15s %8.2f   %6" HIGHSINT_FORMAT " %6" HIGHSINT_FORMAT " %6" HIGHSINT_FORMAT "%s   %7s%s\n",
        // clang-format on
        solutionSourceToString(solution_source).c_str(), print_nodes.data(),
        queue_nodes.data(), print_leaves.data(), explored, lb_string.data(),
        ub_string.data(), gap, getCutPool().getNumCuts(),
        dynamic_constraints_in_lp, getConflictPool().getNumConflicts(),
        compl_val.c_str(), print_lp_iters.data(), time_string.c_str());
  }
  // Check that limitsToBounds yields the same values for the
  // dual_bound, primal_bound (modulo optimization sense) and
  // mip_rel_gap
  double dual_bound;
  double primal_bound;
  double mip_rel_gap;
  limitsToBounds(dual_bound, primal_bound, mip_rel_gap);
  mip_rel_gap *= 1e2;
  assert(dual_bound == (int)mipsolver.orig_model_->sense_ * lb);
  assert(primal_bound == (int)mipsolver.orig_model_->sense_ * ub);
  assert(gap == mip_rel_gap);

  // Possibly interrupt from MIP logging callback
  mipsolver.callback_->clearHighsCallbackOutput();
  const bool interrupt = interruptFromCallbackWithData(
      kCallbackMipLogging, mipsolver.solution_objective_, "MIP logging");
  assert(!interrupt);
}

bool HighsMipSolverData::rootSeparationRound(
    HighsMipWorker& worker, HighsSeparation& sepa, HighsInt& ncuts,
    HighsLpRelaxation::Status& status) {
  int64_t tmpLpIters = -getLp().getNumLpIterations();
  const double _sep_t0 = mipsolver.timer_.read();
  ncuts = sepa.separationRound(getDomain(), status);
  root_sep_time_ += mipsolver.timer_.read() - _sep_t0;
  tmpLpIters += getLp().getNumLpIterations();
  avgrootlpiters = getLp().getAvgSolveIters();
  total_lp_iterations += tmpLpIters;
  sepa_lp_iterations += tmpLpIters;

  status = evaluateRootLp(worker);
  if (status == HighsLpRelaxation::Status::kInfeasible) return true;

  const std::vector<double>& solvals =
      getLp().getLpSolver().getSolution().col_value;

  if (mipsolver.submip || incumbent.empty()) {
    heuristics.randomizedRounding(worker, solvals);
    if (mipsolver.options_mip_->mip_heuristic_run_shifting)
      heuristics.shifting(worker, solvals);
    heuristics.flushStatistics(mipsolver, worker);
    // External heuristics on the round's re-solved LP point, mirroring the
    // native per-round rounding/shifting above: fired only while no
    // incumbent exists -- the gate is the throttle, there is no cadence.
    if (!mipsolver.submip && incumbent.empty())
      queryExternalSolution(mipsolver.solution_objective_,
                            kExternalMipSolutionQueryOriginRootSepaRound);
    status = evaluateRootLp(worker);
    if (status == HighsLpRelaxation::Status::kInfeasible) return true;
  }

  return false;
}

HighsLpRelaxation::Status HighsMipSolverData::evaluateRootLp(
    HighsMipWorker& worker) {
  // Accumulate wall time of the whole root LP-evaluation phase on every return
  // path (for the [root-timing] block). The compl redcost/probe calls made
  // within are tracked separately and subtracted at display time.
  struct LpTimeAccum {
    HighsTimer& t;
    double& acc;
    double t0;
    ~LpTimeAccum() { acc += t.read() - t0; }
  } _lp_accum{mipsolver.timer_, root_lp_time_, mipsolver.timer_.read()};
  do {
    getDomain().propagate();

    if (globalOrbits && !getDomain().infeasible())
      globalOrbits->orbitalFixing(getDomain());

    if (getDomain().infeasible()) {
      updateLowerBound(std::min(kHighsInf, upper_bound));
      pruned_treeweight = 1.0;
      num_nodes += 1;
      num_leaves += 1;
      return HighsLpRelaxation::Status::kInfeasible;
    }

    bool lpBoundsChanged = false;
    if (!getDomain().getChangedCols().empty()) {
      lpBoundsChanged = true;
      removeFixedIndices();
      getLp().flushDomain(getDomain());
    }

    bool lpWasSolved = false;
    HighsLpRelaxation::Status status;
    if (lpBoundsChanged ||
        getLp().getLpSolver().getModelStatus() == HighsModelStatus::kNotset) {
      int64_t lpIters = -getLp().getNumLpIterations();
      status = getLp().resolveLp(&getDomain());
      lpIters += getLp().getNumLpIterations();
      total_lp_iterations += lpIters;
      avgrootlpiters = getLp().getAvgSolveIters();
      lpWasSolved = true;

      if (status == HighsLpRelaxation::Status::kUnbounded) {
        if (mipsolver.solution_.empty())
          mipsolver.modelstatus_ = HighsModelStatus::kUnboundedOrInfeasible;
        else
          mipsolver.modelstatus_ = HighsModelStatus::kUnbounded;

        pruned_treeweight = 1.0;
        num_nodes += 1;
        num_leaves += 1;
        return status;
      }

      if (status == HighsLpRelaxation::Status::kOptimal &&
          getLp().getFractionalIntegers().empty() &&
          addIncumbent(getLp().getLpSolver().getSolution().col_value,
                       getLp().getObjective(), kSolutionSourceEvaluateNode)) {
        mipsolver.modelstatus_ = HighsModelStatus::kOptimal;
        updateLowerBound(upper_bound);
        pruned_treeweight = 1.0;
        num_nodes += 1;
        num_leaves += 1;
        return HighsLpRelaxation::Status::kInfeasible;
      }

      if (status == HighsLpRelaxation::Status::kOptimal &&
          mipsolver.options_mip_->mip_heuristic_run_zi_round)
        heuristics.ziRound(worker,
                           getLp().getLpSolver().getSolution().col_value);

    } else
      status = getLp().getStatus();

    if (status == HighsLpRelaxation::Status::kInfeasible) {
      updateLowerBound(std::min(kHighsInf, upper_bound));
      pruned_treeweight = 1.0;
      num_nodes += 1;
      num_leaves += 1;
      return status;
    }

    if (getLp().unscaledDualFeasible(getLp().getStatus())) {
      updateLowerBound(std::max(getLp().getObjective(), lower_bound));

      if (lpWasSolved) {
        redcostfixing.addRootRedcost(
            mipsolver, getLp().getLpSolver().getSolution().col_dual,
            getLp().getObjective());
        // The root LP vertex is typically degenerate: pair members sit at
        // zero reduced cost, so cutoff-driven tightening finds nothing.
        // Price basic columns via alternative optimal bases first (same
        // pass HighsSearch runs before node-level reduced-cost fixing),
        // so the snapshot below carries usable duals (bit 3 of
        // HIGHS_COMPL_REDCOST).
        if ((complRedcostMode() & 8) && upper_limit != kHighsInf) {
          double gap = upper_limit - getLp().getObjective();
          if (gap > 0 && gap < kHighsInf)
            getLp().computeBasicDegenerateDuals(
                gap + std::max(10 * feastol, epsilon * gap), getDomain(),
                getDomain(), getConflictPool(), getPseudoCost(), true);
        }
        {
          const double _rc_t0 = mipsolver.timer_.read();
          complementarityAddRootRedcost(getLp());
          compl_redcost_time_ += mipsolver.timer_.read() - _rc_t0;
        }
        complementarityProbeSeedLp(getLp());
        if (upper_limit != kHighsInf) {
          redcostfixing.propagateRootRedcost(mipsolver);
          {
            const double _rc_t0 = mipsolver.timer_.read();
            complementarityPropagateRootRedcost();
            compl_redcost_time_ += mipsolver.timer_.read() - _rc_t0;
          }
          // Same root-closed guard as in addIncumbent: the `lower_bound >
          // optimality_limit` prune below is the very next statement, so
          // probing here can only produce fixings for a tree that is about to
          // be discarded.  (measurements: docs/compl_probe.md)
          if (!getDomain().infeasible() && lower_bound <= optimality_limit)
            complementarityRootProbe(&getLp());
        }
      }
    }

    if (lower_bound > optimality_limit) {
      pruned_treeweight = 1.0;
      num_nodes += 1;
      num_leaves += 1;
      return HighsLpRelaxation::Status::kInfeasible;
    }

    if (getDomain().getChangedCols().empty()) return status;
  } while (true);
}

static void clockOff(HighsProfiling* profiling) {
  if (!profiling->mip_) return;
  if (profiling->isSubMip()) return;
  // Make sure that exactly one of the following clocks is running
  const int clock0_running =
      profiling->running(kMipClockEvaluateRootNode0) ? 1 : 0;
  const int clock1_running =
      profiling->running(kMipClockEvaluateRootNode1) ? 1 : 0;
  const int clock2_running =
      profiling->running(kMipClockEvaluateRootNode2) ? 1 : 0;
  const bool one_running = clock0_running + clock1_running + clock2_running;
  if (!one_running)
    printf("HighsMipSolverData::clockOff Clocks running are (%d; %d; %d)\n",
           clock0_running, clock1_running, clock2_running);
  assert(one_running);
  if (clock0_running) profiling->stop(kMipClockEvaluateRootNode0);
  if (clock1_running) profiling->stop(kMipClockEvaluateRootNode1);
  if (clock2_running) profiling->stop(kMipClockEvaluateRootNode2);
}

void HighsMipSolverData::evaluateRootNode(HighsMipWorker& worker) {
  // The analytic centre only feeds central rounding (a heuristic that cannot
  // produce complementarity-feasible points) and bound fixing; skip the IPM
  // solve entirely when complementarity pairs are present.
  const bool compute_analytic_centre =
      mipsolver.model_->bilevel_.pairs.empty() &&
      mipsolver.model_->bilevel_.row_pairs.empty();
  HighsInt maxSepaRounds = mipsolver.submip ? 5 : kHighsIInf;
  if (numRestarts == 0) {
    // For LP-LP bilevel (no integer vars, only complementarity pairs),
    // maxTreeSizeLog2 == 0 → 2*sqrt(0) == 0 → no root separation rounds.
    // Use the number of complementarity pairs to bound the tree size instead.
    const HighsInt effectiveLog2 =
        maxTreeSizeLog2 > 0
            ? maxTreeSizeLog2
            : (HighsInt)(mipsolver.model_->bilevel_.pairs.size() +
                         mipsolver.model_->bilevel_.row_pairs.size());
    maxSepaRounds =
        std::min(HighsInt(2 * std::sqrt(effectiveLog2)), maxSepaRounds);
  }
  std::unique_ptr<SymmetryDetectionData> symData;
  highs::parallel::TaskGroup tg;
  HighsProfiling* profiling = mipsolver.profiling_;
restart:
  profiling->start(kMipClockEvaluateRootNode0);

  // Sentence-style root logging (bilevel models with complementarity pairs,
  // matching the display suppression in printDisplayLine): the root LP and
  // the cut loop are reported as one sentence each instead of tree display
  // lines. Baselines are per root pass -- an in-root restart jumps back here
  // and re-takes them.
  const bool sentence_root_log =
      !mipsolver.submip && (!mipsolver.model_->bilevel_.pairs.empty() ||
                            !mipsolver.model_->bilevel_.row_pairs.empty());
  const double sentence_sep_time0 = root_sep_time_;

  if (detectSymmetries) {
    profiling->start(kMipClockStartSymmetryDetection);
    startSymmetryDetection(tg, symData);
    profiling->stop(kMipClockStartSymmetryDetection);
  }
  if (compute_analytic_centre && !analyticCenterComputed) {
    if (profiling->mip_)
      highsLogUser(
          mipsolver.options_mip_->log_options, HighsLogType::kInfo,
          "MIP-Timing: %11.2g - starting analytic centre calculation\n",
          mipsolver.timer_.read());
    profiling->start(kMipClockStartAnalyticCentreComputation);
    startAnalyticCenterComputation(tg);
    profiling->stop(kMipClockStartAnalyticCentreComputation);
  }

  // lp.getLpSolver().setOptionValue(
  //     "dual_simplex_cost_perturbation_multiplier", 10.0);
  getLp().setIterationLimit();
  getLp().loadModel();
  getDomain().clearChangedCols();
  getLp().setObjectiveLimit(upper_limit);

  updateLowerBound(std::max(lower_bound, getDomain().getObjectiveLowerBound()));

  printDisplayLine();

  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode0);

  // check if only root presolve is allowed
  if (firstrootbasis.valid)
    getLp().getLpSolver().setBasis(firstrootbasis,
                                   "HighsMipSolverData::evaluateRootNode");
  else if (mipsolver.options_mip_->mip_root_presolve_only)
    getLp().getLpSolver().setOptionValue("presolve", kHighsOffString);
  else
    getLp().getLpSolver().setOptionValue("presolve", kHighsOnString);
  if (mipsolver.options_mip_->highs_debug_level)
    getLp().getLpSolver().setOptionValue("output_flag",
                                         mipsolver.options_mip_->output_flag);
  //  lp.getLpSolver().setOptionValue("log_dev_level", kHighsLogDevLevelInfo);
  //  lp.getLpSolver().setOptionValue("log_file",
  //  mipsolver.options_mip_->log_file);

  const double sentence_lp_t0 = mipsolver.timer_.read();
  const int64_t sentence_lp_iters0 = total_lp_iterations;
  profiling->start(kMipClockEvaluateRootLp);
  HighsLpRelaxation::Status status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (numRestarts == 0) firstrootlpiters = total_lp_iterations;

  getLp().getLpSolver().setOptionValue("output_flag", false);
  getLp().getLpSolver().setOptionValue("presolve", kHighsOffString);
  getLp().getLpSolver().setOptionValue("parallel", kHighsOffString);

  if (status == HighsLpRelaxation::Status::kInfeasible ||
      status == HighsLpRelaxation::Status::kUnbounded)
    return clockOff(profiling);

  firstlpsol = getLp().getSolution().col_value;
  firstlpsolobj = getLp().getObjective();
  rootlpsolobj = firstlpsolobj;

  if (sentence_root_log) {
    // Objective reported with the same offset/sense treatment as the tree
    // display's BestBound column.
    double lb, ub;
    limitsToGap(lower_bound, upper_bound, lb, ub);
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "\nRoot relaxation: objective %.6g, %lld simplex iterations, "
                 "%.2fs\n",
                 (int)mipsolver.orig_model_->sense_ * lb,
                 (long long)(total_lp_iterations - sentence_lp_iters0),
                 mipsolver.timer_.read() - sentence_lp_t0);
  }

  if (getLp().getLpSolver().getBasis().valid &&
      getLp().numRows() == mipsolver.numRow())
    firstrootbasis = getLp().getLpSolver().getBasis();
  else {
    // the root basis is later expected to be consistent for the model without
    // cuts so set it to the slack basis if the current basis already includes
    // cuts, e.g. due to a restart
    firstrootbasis.col_status.assign(mipsolver.numCol(),
                                     HighsBasisStatus::kNonbasic);
    firstrootbasis.row_status.assign(mipsolver.numRow(),
                                     HighsBasisStatus::kBasic);
    firstrootbasis.valid = true;
    firstrootbasis.useful = true;
  }

  if (getCutPool().getNumCuts() != 0) {
    assert(numRestarts != 0);
    HighsCutSet cutset;
    profiling->start(kMipClockSeparateLpCuts);
    getCutPool().separateLpCutsAfterRestart(cutset);
    profiling->stop(kMipClockSeparateLpCuts);
#ifdef HIGHS_DEBUGSOL
    for (HighsInt i = 0; i < cutset.numCuts(); ++i) {
      debugSolution.checkCut(cutset.ARindex_.data() + cutset.ARstart_[i],
                             cutset.ARvalue_.data() + cutset.ARstart_[i],
                             cutset.ARstart_[i + 1] - cutset.ARstart_[i],
                             cutset.upper_[i]);
    }
#endif
    getLp().addCuts(cutset);
    profiling->start(kMipClockEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockEvaluateRootLp);
    getLp().removeObsoleteRows();
    if (status == HighsLpRelaxation::Status::kInfeasible)
      return clockOff(profiling);
  }

  getLp().setIterationLimit(std::max(10000, int(10 * avgrootlpiters)));

  // make sure first line after solving root LP is printed
  last_disptime = -kHighsInf;
  disptime = 0;

  if (mipsolver.options_mip_->mip_heuristic_run_zi_round)
    heuristics.ziRound(worker, firstlpsol);
  profiling->start(kMipClockRandomizedRounding);
  heuristics.randomizedRounding(worker, firstlpsol);
  profiling->stop(kMipClockRandomizedRounding);
  if (mipsolver.options_mip_->mip_heuristic_run_shifting)
    heuristics.shifting(worker, firstlpsol);

  heuristics.flushStatistics(mipsolver, worker);

  // External heuristics on the FIRST root LP solution, before any root cut
  // separation -- the same timing as the native heuristics above.  This is
  // the hook call point that guarantees the (bilevel) heuristics their root
  // shot even when the separation loop goes on to consume the whole budget:
  // the legacy end-of-root query only fires after the loop terminates.
  if (!mipsolver.submip)
    queryExternalSolution(mipsolver.solution_objective_,
                          kExternalMipSolutionQueryOriginRootFirstLp);

  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return clockOff(profiling);

  rootlpsolobj = firstlpsolobj;
  removeFixedIndices();
  if (restartAllowed() &&
      mipsolver.options_mip_->presolve != kHighsOffString) {
    double fixingRate = percentageInactiveIntegers();
    if (fixingRate >= 10.0) {
      tg.cancel();
      // With no integer columns, percentageInactiveIntegers() reports the
      // fraction of complementarity pairs resolved by root propagation, so the
      // stock "integer columns" wording would be misleading -- name it.
      const bool compl_mode = isPurePairModel();
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "\n%.1f%% %s, restarting\n", fixingRate,
                   compl_mode ? "complementarities resolved"
                              : "inactive integer columns");
      tg.taskWait();
      profiling->start(kMipClockPerformRestart);
      performRestart();
      profiling->stop(kMipClockPerformRestart);
      ++numRestartsRoot;
      if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
        clockOff(profiling);
        goto restart;
      }

      return clockOff(profiling);
    }
  }

  // begin separation
  if (profiling->mip_) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - starting  separation\n",
                 mipsolver.timer_.read());
    fflush(stdout);
  }
  profiling->start(kMipClockRootSeparation);
  std::vector<double> avgdirection;
  std::vector<double> curdirection;
  avgdirection.resize(mipsolver.numCol());
  curdirection.resize(mipsolver.numCol());

  HighsInt stall = 0;
  HighsInt bound_stall = 0;  // consecutive rounds with an unmoved LP objective
  double smoothprogress = 0.0;
  HighsInt nseparounds = 0;
  HighsSeparation sepa(worker);
  sepa.setLpRelaxation(&getLp());

  // For LP-LP bilevel: no integer vars → getFractionalIntegers() is always empty.
  // Also trigger root separation when complementarity pairs are violated.
  // Root separation only fires when mip_complementarity_root_cuts=true
  // (mip_complementarity_root_cuts=true also raises the stall limit to 25).
  auto hasViolatedComplementarityPairs = [&]() -> bool {
    if (!mipsolver.options_mip_->mip_complementarity_root_cuts) return false;
    if (!mipsolver.options_mip_->mip_complementarity_cuts) return false;
    // The scan itself (signed residual-vs-dual test on the LP solution) is
    // the canonical member; see its header comment for the semantics.
    return hasViolatedComplementarityPair(getLp());
  };

  // mip_complementarity_root_cuts=true:  25 rounds (aggressive root cutting).
  // mip_complementarity_root_cuts=false:  3 rounds (standard, but complementarity
  //   root separation is disabled via hasViolatedComplementarityPairs anyway).
  const HighsInt rootStallLimit =
      mipsolver.options_mip_->mip_complementarity_root_cuts ? 25 : 3;
  // An installed SD projected-cut template also demands root rounds: the
  // separator lives in the generic separators vector and self-gates by
  // violation, but the loop gate below knows nothing about it -- without
  // this clause an LP-LP model (no fractional integers) whose
  // complementarity pairs happen to be root-satisfied (or with
  // mip_complementarity_root_cuts off, e.g. the lazy-SD default) never
  // enters the loop and the SD cut never gets its root shot, though a
  // single root cut can close the gap outright (clique family).  The
  // intersection/Balas separator still self-gates at the root on
  // mip_complementarity_root_cuts (HighsComplementarityCuts.cpp), so this
  // does not re-enable root intersection cuts.
  const bool hasSdTemplate = !mipsolver.orig_model_->bilevel_.sd_template.links.empty();
  while (getLp().scaledOptimal(status) &&
         (!getLp().getFractionalIntegers().empty() ||
          hasViolatedComplementarityPairs() || hasSdTemplate) &&
         stall < rootStallLimit) {
    printDisplayLine();

    if (checkLimits()) {
      profiling->stop(kMipClockRootSeparation);
      return clockOff(profiling);
    }

    if (nseparounds == maxSepaRounds) break;

    removeFixedIndices();

    if (!mipsolver.submip && restartAllowed() &&
        mipsolver.options_mip_->presolve != kHighsOffString) {
      // Early separation exit to go restart -- pointless (and wasteful of
      // cut rounds) when the restart below is disabled, hence the gate.
      double fixingRate = percentageInactiveIntegers();
      if (fixingRate >= 10.0) {
        stall = -1;
        break;
      }
    }

    ++nseparounds;

    HighsInt ncuts;

    const HighsInt pool_cuts_before_round = getCutPool().getNumCuts();
    profiling->start(kMipClockRootSeparationRound);
    const bool root_separation_round_result =
        rootSeparationRound(worker, sepa, ncuts, status);
    profiling->stop(kMipClockRootSeparationRound);
    if (root_separation_round_result) {
      profiling->stop(kMipClockRootSeparation);
      return clockOff(profiling);
    }
    // Round-exit for template-only rounds: when the SD template is the SOLE
    // reason this loop is running (no fractional integers, no flag-enabled
    // complementarity root cuts) and the round added no CUT, exit instead
    // of spending the stall allowance.  The check is on cut-pool growth,
    // not on rootSeparationRound's ncuts, which also counts propagation
    // bound changes -- the root redcost fixpoint yields those every round
    // on some instances (xuLarge) and would keep an SD-slack loop spinning.
    // Node separation is unaffected: a root-slack template still separates
    // in the tree (hp1/K5030 win via node cuts with zero root cuts), and
    // default mode never entered this loop at all, so exiting early only
    // converges to default behavior.
    if (hasSdTemplate && getCutPool().getNumCuts() == pool_cuts_before_round &&
        getLp().getFractionalIntegers().empty() &&
        !hasViolatedComplementarityPairs())
      break;
    if (nseparounds >= 5 && !mipsolver.submip && !analyticCenterComputed &&
        compute_analytic_centre) {
      if (checkLimits()) {
        profiling->stop(kMipClockRootSeparation);
        return clockOff(profiling);
      }
      profiling->start(kMipClockRootSeparationFinishAnalyticCentreComputation);
      finishAnalyticCenterComputation(tg);
      profiling->stop(kMipClockRootSeparationFinishAnalyticCentreComputation);

      profiling->start(kMipClockRootSeparationCentralRounding);
      heuristics.centralRounding(worker);
      profiling->stop(kMipClockRootSeparationCentralRounding);

      heuristics.flushStatistics(mipsolver, worker);

      if (checkLimits()) {
        profiling->stop(kMipClockRootSeparation);
        return clockOff(profiling);
      }
      profiling->start(kMipClockRootSeparationEvaluateRootLp);
      status = evaluateRootLp(worker);
      profiling->stop(kMipClockRootSeparationEvaluateRootLp);
      if (status == HighsLpRelaxation::Status::kInfeasible) {
        profiling->stop(kMipClockRootSeparation);
        return clockOff(profiling);
      }
    }

    HighsCDouble sqrnorm = 0.0;
    const auto& solvals = getLp().getSolution().col_value;

    for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
      curdirection[i] = firstlpsol[i] - solvals[i];

      // if (mip.integrality_[i] == 2 && lp.getObjective() > firstobj &&
      //    std::abs(curdirection[i]) > 1e-6)
      //  pseudocost.addObservation(i, -curdirection[i],
      //                            lp.getObjective() - firstobj);

      sqrnorm += curdirection[i] * curdirection[i];
    }
#if 1
    double scale = double(1.0 / sqrt(sqrnorm));
    sqrnorm = 0.0;
    HighsCDouble dotproduct = 0.0;
    for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
      avgdirection[i] =
          (scale * curdirection[i] - avgdirection[i]) / nseparounds;
      sqrnorm += avgdirection[i] * avgdirection[i];
      dotproduct += avgdirection[i] * curdirection[i];
    }
#endif

    double progress = double(dotproduct / sqrt(sqrnorm));

    if (nseparounds == 1) {
      smoothprogress = progress;
    } else {
      double alpha = 1.0 / 3.0;
      double nextprogress = (1.0 - alpha) * smoothprogress + alpha * progress;

      if (nextprogress < smoothprogress * 1.01 &&
          (getLp().getObjective() - firstlpsolobj) <=
              (rootlpsolobj - firstlpsolobj) * 1.001)
        ++stall;
      else {
        stall = 0;
      }
      smoothprogress = nextprogress;
    }

    // Bound-based tailing-off exit for the COMPLEMENTARITY root-cut
    // configuration (HBS_SEP_BOUND_STALL_K, default 5; 0 disables): k
    // consecutive rounds without LP OBJECTIVE improvement end root
    // separation, regardless of whether separators still produce cuts.
    // The stock stall test above requires the smoothed DIRECTION progress
    // to stagnate as well, and a loop whose cuts keep displacing the
    // vertex without lifting the bound resets it every round -- on
    // xuLarge under -C root that ran 34-60 rounds with the bound frozen
    // bit-for-bit from round 1 (76s over 23 instances for zero tree
    // change).  Objective-stagnation ALONE being sufficient is standard
    // practice (SCIP separating/maxstallroundsroot, default 1; the classic
    // Padberg-Rinaldi tailing-off rule); k = 5 is deliberately more
    // patient than SCIP because ncuts here also counts propagation bound
    // changes and the SD-template rounds deliver their content late on
    // some families.
    //
    // SCOPE: armed only under mip_complementarity_root_cuts (-C root /
    // both) -- the configuration the win was measured in.  Everything
    // else (the native separators on integer-carrying models, the
    // SD-template fallback rounds) keeps the stock exit criteria
    // unchanged.  Measured on the curated 434 at defaults no instance
    // even reaches 6 rounds, so this gate changes nothing there today;
    // it guarantees the default path stays stock-identical by
    // construction rather than empirically.
    static const HighsInt bound_stall_k = [] {
      const char* p = std::getenv("HBS_SEP_BOUND_STALL_K");
      return p ? (HighsInt)std::atoi(p) : (HighsInt)5;
    }();
    // A clamped or quasi-infinite LP objective carries no improvement
    // signal: on biella1_0_100 the root objective sits pinned at 1e+10 for
    // the whole separation phase while the loop's real payoff (propagation
    // and conflict content that close the root at ONE node) never touches
    // it -- counting those rounds as stalled turned an 8.5s solve into a
    // timeout.  Leave the counter untouched there: neither progress nor
    // stagnation is observable.
    const double bound_improve_tol =
        1e-6 * std::max(1.0, std::fabs(getLp().getObjective()));
    if (std::fabs(getLp().getObjective()) >= 1e9 ||
        std::fabs(rootlpsolobj) >= 1e9)
      ;  // no signal
    else if (getLp().getObjective() > rootlpsolobj + bound_improve_tol)
      bound_stall = 0;
    else
      ++bound_stall;

    rootlpsolobj = getLp().getObjective();
    getLp().setIterationLimit(std::max(10000, int(10 * avgrootlpiters)));
    if (ncuts == 0) break;
    if (mipsolver.options_mip_->mip_complementarity_root_cuts &&
        bound_stall_k > 0 && bound_stall >= bound_stall_k)
      break;

    // Possibly query existence of an external solution
    if (!mipsolver.submip)
      mipsolver.mipdata_->queryExternalSolution(
          mipsolver.solution_objective_,
          kExternalMipSolutionQueryOriginEvaluateRootNode1);
  }
  profiling->stop(kMipClockRootSeparation);
  if (profiling->mip_) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - completed separation\n",
                 mipsolver.timer_.read());
    fflush(stdout);
  }

  getLp().setIterationLimit();
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return clockOff(profiling);

  rootlpsol = getLp().getLpSolver().getSolution().col_value;
  rootlpsolobj = getLp().getObjective();
  getLp().setIterationLimit(std::max(10000, int(10 * avgrootlpiters)));

  if (mipsolver.options_mip_->mip_heuristic_run_zi_round) {
    heuristics.ziRound(worker, firstlpsol);
    heuristics.flushStatistics(mipsolver, worker);
  }
  if (mipsolver.options_mip_->mip_heuristic_run_shifting) {
    heuristics.shifting(worker, rootlpsol);
    heuristics.flushStatistics(mipsolver, worker);
  }

  if (!analyticCenterComputed && compute_analytic_centre) {
    if (checkLimits()) return clockOff(profiling);

    profiling->start(kMipClockFinishAnalyticCentreComputation);
    finishAnalyticCenterComputation(tg);
    profiling->stop(kMipClockFinishAnalyticCentreComputation);

    profiling->start(kMipClockRootCentralRounding);
    heuristics.centralRounding(worker);
    profiling->stop(kMipClockRootCentralRounding);

    heuristics.flushStatistics(mipsolver, worker);

    // if there are new global bound changes we re-evaluate the LP and do one
    // more separation round
    if (checkLimits()) return clockOff(profiling);
    bool separate = !getDomain().getChangedCols().empty();
    profiling->start(kMipClockEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockEvaluateRootLp);
    if (status == HighsLpRelaxation::Status::kInfeasible)
      return clockOff(profiling);
    if (separate && getLp().scaledOptimal(status)) {
      HighsInt ncuts;
      profiling->start(kMipClockRootSeparationRound0);
      const bool root_separation_round_result =
          rootSeparationRound(worker, sepa, ncuts, status);
      profiling->stop(kMipClockRootSeparationRound0);
      if (root_separation_round_result) return clockOff(profiling);
      ++nseparounds;
      printDisplayLine();
    }
  }

  printDisplayLine();
  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode2);

  // Possible cut extraction callback
  if (!mipsolver.submip && mipsolver.callback_->user_callback &&
      mipsolver.callback_->callbackActive(kCallbackMipGetCutPool))
    mipsolver.callbackGetCutPool();
  if (checkLimits()) return clockOff(profiling);

  profiling->stop(kMipClockEvaluateRootNode0);
  profiling->start(kMipClockEvaluateRootNode1);
  do {
    if (rootlpsol.empty()) break;
    if (upper_limit != kHighsInf && !moreHeuristicsAllowed()) break;

    if (mipsolver.options_mip_->mip_heuristic_run_root_reduced_cost) {
      profiling->start(kMipClockRootHeuristicsReducedCost);
      heuristics.rootReducedCost(worker);
      profiling->stop(kMipClockRootHeuristicsReducedCost);
      heuristics.flushStatistics(mipsolver, worker);
    }

    if (checkLimits()) return clockOff(profiling);

    // if there are new global bound changes we re-evaluate the LP and do one
    // more separation round
    bool separate = !getDomain().getChangedCols().empty();
    profiling->start(kMipClockEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockEvaluateRootLp);
    if (status == HighsLpRelaxation::Status::kInfeasible)
      return clockOff(profiling);
    if (separate && getLp().scaledOptimal(status)) {
      HighsInt ncuts;
      profiling->start(kMipClockRootSeparationRound1);
      const bool root_separation_round_result =
          rootSeparationRound(worker, sepa, ncuts, status);
      profiling->stop(kMipClockRootSeparationRound1);
      if (root_separation_round_result) return clockOff(profiling);
      ++nseparounds;
      printDisplayLine();
    }

    if (upper_limit != kHighsInf && !moreHeuristicsAllowed()) break;

    if (checkLimits()) return clockOff(profiling);
    if (mipsolver.options_mip_->mip_heuristic_run_rens) {
      profiling->start(kMipClockRootHeuristicsRens);
      heuristics.RENS(worker, rootlpsol);
      profiling->stop(kMipClockRootHeuristicsRens);
      heuristics.flushStatistics(mipsolver, worker);
    }

    if (checkLimits()) return clockOff(profiling);
    // if there are new global bound changes we re-evaluate the LP and do one
    // more separation round
    separate = !getDomain().getChangedCols().empty();
    profiling->start(kMipClockEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockEvaluateRootLp);
    if (status == HighsLpRelaxation::Status::kInfeasible)
      return clockOff(profiling);
    if (separate && getLp().scaledOptimal(status)) {
      HighsInt ncuts;
      profiling->start(kMipClockRootSeparationRound2);
      const bool root_separation_round_result =
          rootSeparationRound(worker, sepa, ncuts, status);
      profiling->stop(kMipClockRootSeparationRound2);
      if (root_separation_round_result) return clockOff(profiling);
      ++nseparounds;

      printDisplayLine();
      // Possibly query existence of an external solution
      if (!mipsolver.submip)
        mipsolver.mipdata_->queryExternalSolution(
            mipsolver.solution_objective_,
            kExternalMipSolutionQueryOriginEvaluateRootNode3);
    }

    if (upper_limit != kHighsInf || mipsolver.submip) break;

    if (checkLimits()) return clockOff(profiling);
    profiling->start(kMipClockRootFeasibilityPump);
    heuristics.feasibilityPump(worker);
    profiling->stop(kMipClockRootFeasibilityPump);
    heuristics.flushStatistics(mipsolver, worker);

    if (checkLimits()) return clockOff(profiling);
    profiling->start(kMipClockEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockEvaluateRootLp);
    if (status == HighsLpRelaxation::Status::kInfeasible)
      return clockOff(profiling);
  } while (false);

  profiling->stop(kMipClockEvaluateRootNode1);
  profiling->start(kMipClockEvaluateRootNode2);
  if (lower_bound > upper_limit) {
    mipsolver.modelstatus_ = HighsModelStatus::kOptimal;
    pruned_treeweight = 1.0;
    num_nodes += 1;
    num_leaves += 1;
    return clockOff(profiling);
  }

  // if there are new global bound changes we re-evaluate the LP and do one
  // more separation round
  bool separate = !getDomain().getChangedCols().empty();
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return clockOff(profiling);
  if (separate && getLp().scaledOptimal(status)) {
    HighsInt ncuts;
    profiling->start(kMipClockRootSeparationRound3);
    const bool root_separation_round_result =
        rootSeparationRound(worker, sepa, ncuts, status);
    profiling->stop(kMipClockRootSeparationRound3);
    if (root_separation_round_result) return clockOff(profiling);
    ++nseparounds;
    printDisplayLine();
  }

  if (sentence_root_log && nseparounds > 0) {
    double lb, ub;
    limitsToGap(lower_bound, upper_bound, lb, ub);
    const HighsInt cuts_in_lp =
        getLp().numRows() > 0 ? getLp().numRows() - getLp().getNumModelRows()
                              : 0;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Root cut separation: %" HIGHSINT_FORMAT
                 " round%s, %" HIGHSINT_FORMAT
                 " cuts in LP model, objective %.6g, %.2fs\n",
                 nseparounds, nseparounds == 1 ? "" : "s", cuts_in_lp,
                 (int)mipsolver.orig_model_->sense_ * lb,
                 root_sep_time_ - sentence_sep_time0);
  }

  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode4);

  removeFixedIndices();
  if (getLp().getLpSolver().getBasis().valid) getLp().removeObsoleteRows();
  rootlpsolobj = getLp().getObjective();

  printDisplayLine();

  if (lower_bound <= upper_limit) {
    if (!mipsolver.submip && restartAllowed() &&
        mipsolver.options_mip_->presolve != kHighsOffString) {
      if (!analyticCenterComputed && compute_analytic_centre) {
        profiling->start(kMipClockFinishAnalyticCentreComputation);
        finishAnalyticCenterComputation(tg);
        profiling->stop(kMipClockFinishAnalyticCentreComputation);
      }
      double fixingRate = percentageInactiveIntegers();
      if (fixingRate >= 2.5 + 7.5 * mipsolver.submip ||
          (!mipsolver.submip && fixingRate > 0 && numRestarts == 0)) {
        tg.cancel();
        const bool compl_mode = isPurePairModel();
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                     "\n%.1f%% %s, restarting\n", fixingRate,
                     compl_mode ? "complementarities resolved"
                                : "inactive integer columns");
        if (stall != -1) maxSepaRounds = std::min(maxSepaRounds, nseparounds);
        tg.taskWait();
        profiling->start(kMipClockPerformRestart);
        performRestart();
        profiling->stop(kMipClockPerformRestart);
        if (mipsolver.terminate()) return;
        ++numRestartsRoot;
        if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
          clockOff(profiling);
          goto restart;
        }
        return clockOff(profiling);
      }
    }

    if (detectSymmetries) {
      finishSymmetryDetection(tg, symData);
      profiling->start(kMipClockEvaluateRootLp);
      status = evaluateRootLp(worker);
      profiling->stop(kMipClockEvaluateRootLp);
      if (status == HighsLpRelaxation::Status::kInfeasible)
        return clockOff(profiling);
    }

    // add the root node to the nodequeue to initialize the search
    nodequeue.emplaceNode(
        std::vector<HighsDomainChange>(), std::vector<HighsInt>(), lower_bound,
        getLp().computeBestEstimate(worker.getPseudocost()), 1);
  }
  // End of HighsMipSolverData::evaluateRootNode()
  clockOff(profiling);
}

bool HighsMipSolverData::checkLimits(int64_t nodeOffset) const {
  const HighsOptions& options = *mipsolver.options_mip_;

  // This MIP instance may have been terminated
  if (terminatorActive())
    if (this->terminatorTerminated()) return true;

  // Possible user interrupt
  if (!mipsolver.submip && !parallelLockActive() &&
      mipsolver.callback_->user_callback) {
    mipsolver.callback_->clearHighsCallbackOutput();
    if (interruptFromCallbackWithData(kCallbackMipInterrupt,
                                      mipsolver.solution_objective_,
                                      "MIP check limits")) {
      if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
        highsLogDev(options.log_options, HighsLogType::kInfo,
                    "User interrupt\n");
        mipsolver.modelstatus_ = HighsModelStatus::kInterrupt;
      }
      return true;
    }
  }
  // Possible termination due to objective being at least as good as
  // the target value
  if (!mipsolver.submip && mipsolver.solution_objective_ < kHighsInf &&
      options.objective_target > -kHighsInf) {
    // Note:
    //
    // Whether the sense is ObjSense::kMinimize or
    // ObjSense::kMaximize, the undefined value of
    // mipsolver.solution_objective_ is kHighsInf, and the default
    // target value is -kHighsInf, so had to rule out these cases in
    // the conditional statement above.
    //
    // mipsolver.solution_objective_ is the actual objective of the
    // MIP - including the offset, and independent of objective sense
    //
    // The target is reached if the objective is below (above) the
    // target value when minimizing (maximizing).
    const int int_sense = int(this->mipsolver.orig_model_->sense_);
    const bool reached_objective_target =
        int_sense * mipsolver.solution_objective_ <
        int_sense * options.objective_target;
    if (reached_objective_target) {
      if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
        highsLogDev(options.log_options, HighsLogType::kInfo,
                    "Reached objective target\n");
        mipsolver.modelstatus_ = HighsModelStatus::kObjectiveTarget;
      }
      return true;
    }
  }

  if (options.mip_max_nodes != kHighsIInf &&
      num_nodes + nodeOffset >= options.mip_max_nodes) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached node limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kSolutionLimit;
    }
    return true;
  }

  if (options.mip_max_leaves != kHighsIInf &&
      num_leaves >= options.mip_max_leaves) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached leaf node limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kSolutionLimit;
    }
    return true;
  }

  if (options.mip_max_improving_sols != kHighsIInf &&
      numImprovingSols >= options.mip_max_improving_sols) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached improving solution limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kSolutionLimit;
    }
    return true;
  }

  //  const double time = mipsolver.timer_.read();
  //  printf("checkLimits: time = %g\n", time);
  if (options.time_limit < kHighsInf &&
      mipsolver.timer_.read() >= options.time_limit) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached time limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kTimeLimit;
    }
    return true;
  }

  return false;
}

void HighsMipSolverData::checkObjIntegrality() {
  objectiveFunction.checkIntegrality(epsilon);
  if (objectiveFunction.isIntegral() && numRestarts == 0) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Objective function is integral with scale %g\n",
                 objectiveFunction.integralScale());
  }
}

void HighsMipSolverData::setupDomainPropagation() {
  const HighsLp& model = *mipsolver.model_;
  highsSparseTranspose(model.num_row_, model.num_col_, model.a_matrix_.start_,
                       model.a_matrix_.index_, model.a_matrix_.value_, ARstart_,
                       ARindex_, ARvalue_);

  getPseudoCost() = HighsPseudocost(mipsolver);

  // compute the maximal absolute coefficients to filter propagation
  maxAbsRowCoef.resize(mipsolver.numRow());
  minAbsRowCoef.resize(mipsolver.numRow());
  for (HighsInt i = 0; i != mipsolver.numRow(); ++i) {
    double maxabsval = 0.0;
    double minabsval = 0.0;

    HighsInt start = ARstart_[i];
    HighsInt end = ARstart_[i + 1];
    for (HighsInt j = start; j != end; ++j) {
      const double absval = std::abs(ARvalue_[j]);
      maxabsval = std::max(maxabsval, absval);
      if (absval > 0.0)
        minabsval = minabsval == 0.0 ? absval : std::min(minabsval, absval);
    }

    maxAbsRowCoef[i] = maxabsval;
    minAbsRowCoef[i] = minabsval;
  }

  getDomain() = HighsDomain(mipsolver);
  getDomain().computeRowActivities();

}

void HighsMipSolverData::remapCapBoundLinks() {
  // ALWAYS transform FROM the immutable original -- postSolveStack is
  // cumulative; same rule as remapComplementarityPairs.
  const auto& src = mipsolver.orig_model_->bilevel_.sd_capbound;
  auto& dst = presolvedModel.bilevel_.sd_capbound;
  // Copy-then-overwrite: naming the carried fields one by one silently
  // dropped obj_ratio when that field was added later, making M' tighter
  // than justified -- which could remove the optimum.  A full copy makes a
  // newly added field carry by default; every field HOLDING AN INDEX must be
  // cleared and rebuilt below -- here exactly `links`.
  // (incident history: docs/presolve_raw_index_contract.md)
  dst = src;
  dst.links.clear();
  if (src.links.empty()) {
    dst.clear();
    return;
  }

  const HighsInt n_pres = presolvedModel.num_col_;
  const PresolvedColMap cmap = buildPresolvedColMap(n_pres);

  // Identity-only mapping: a column presolve merely RENUMBERED is safe to
  // follow; one it substituted, aggregated, complemented or dup-merged is not
  // representable as a single index, and origColTransformed flags exactly
  // those (BOTH members of a duplicate merge included).  Conservative by
  // construction: dropping a link costs strength, following a transformed one
  // would be silently wrong.  The round trip (orig_col[pc] == oc, see
  // PresolvedColMap::identityMapped) is checked HERE and enforced by dropping
  // (release builds are -DNDEBUG; dropping is unconditionally sound for this
  // family).
  auto map1 = [&](HighsInt oc) -> HighsInt { return cmap.identityMapped(oc); };

  HighsInt kept = 0, dropped = 0;
  for (const auto& lk : src.links) {
    const HighsInt pu = map1(lk.u_col);
    const HighsInt ph = map1(lk.h_col);
    const HighsInt py = map1(lk.y_col);
    if (pu < 0 || ph < 0 || py < 0) {
      ++dropped;
      continue;
    }
    HighsLp::HighsSdCapBoundLink out = lk;
    out.u_col = pu;
    out.h_col = ph;
    out.y_col = py;
    dst.links.push_back(out);
    ++kept;
  }

  dst.mapped_generation = numRestarts + 1;
  dst.published_num_col = n_pres;
  if (std::getenv("HBS_SD_CAPBOUND_DEBUG"))
    std::fprintf(stderr,
                 "[sd-capbound-remap] %d/%d links survive presolve "
                 "(%d dropped as transformed/removed), gen %d, "
                 "lambda %g obj_ratio %g\n",
                 (int)kept, (int)src.links.size(), (int)dropped,
                 (int)dst.mapped_generation, dst.lambda, dst.obj_ratio);
}

void HighsMipSolverData::remapSdTemplate() {
  const auto& src = mipsolver.orig_model_->bilevel_.sd_template;
  auto& dst = presolvedModel.bilevel_.sd_template;

  // Row-carried template: maintained IN presolve -- carrier rows are
  // protected (rowComplMember, unconditional), their indices are remapped
  // at every shrink and their constant shifts are accumulated at every
  // constant-moving reduction (sdCarrierShift hooks in HPresolve).  So
  // presolvedModel.bilevel_.sd_template already IS the correct presolved-space
  // template when this runs (and cumulative across restarts, since restart
  // presolve starts from the previous presolved template).  Validate only;
  // do NOT rebuild from src -- that would discard the accumulated shifts.
  if (src.base_row >= 0) {
    bool ok = dst.base_row >= 0 && dst.base_row < presolvedModel.num_row_ &&
              !dst.links.empty();
    if (ok) {
      for (const auto& lk : dst.links) {
        if (lk.expr_row < 0 || lk.expr_row >= presolvedModel.num_row_ ||
            lk.u_col < 0 || lk.u_col >= presolvedModel.num_col_) {
          ok = false;
          break;
        }
      }
    }
    if (!ok) dst = HighsLp::HighsSdTemplate();
    if (std::getenv("HBS_SEEDED_CUTS_LOG") ||
        std::getenv("HIGHS_SD_PROJ_STATS"))
      std::fprintf(stderr,
                   "[sd-remap] row-carried template %s under presolve "
                   "(%d links)\n",
                   ok ? "USABLE" : "DISABLED", (int)dst.links.size());
    return;
  }

  // Mapped column-list template (presolve_transform): push the ORIGINAL
  // forms through the affine postsolve map into presolved-space column
  // lists.  x_orig = P(z) is affine per column (except ForcingColumn /
  // DuplicateColumn recoveries -- poisoned, dropped conservatively), so
  //   a'x_orig = (composed)'z + constant
  // is exact at every feasible point.  Expr constants fold into base_const /
  // expr_shift; multiplier constants ride on the link as u_shift (kept
  // links) or fold into the base (fully fixed lambda, links_folded).
  // Always transforms FROM the immutable original template via
  // the cumulative stack, so restarts compose (same rule as the pairs).
  //
  // NOTE this deliberately builds `out` FRESH rather than using the
  // copy-then-overwrite idiom that remapCapBoundLinks
  // adopted after the obj_ratio omission. The trade is opposite here. Those
  // two carry exactly ONE index-bearing field, so a full copy is safe and
  // protects the scalar metadata. This template carries index-bearing data in
  // base_index/base_value, links, col_links AND pair_links, several of which
  // are conditionally dropped when their transform fails (pair_links below
  // are kept only `if (pair_ok)`). Starting from a copy would leave the
  // ORIGINAL-space version of any such field in place on the failure path --
  // trading a missing-scalar bug for a stale-index bug, which is the far worse
  // of the two. Fresh-build plus explicit assignment of every scalar
  // (presolve_transform, refiner, base_const) is the right idiom for this one.
  if (src.base_row < 0 && src.presolve_transform && !src.links.empty()) {
    dst = HighsLp::HighsSdTemplate();
    std::vector<HighsInt> support;
    for (HighsInt c : src.base_index) support.push_back(c);
    for (const auto& lk : src.links) {
      support.push_back(lk.u_col);
      for (HighsInt c : lk.expr_index) support.push_back(c);
      for (HighsInt c : lk.expr2_index) support.push_back(c);
    }
    for (const auto& lk : src.col_links) {
      support.push_back(lk.u_col);
      for (HighsInt c : lk.expr_index) support.push_back(c);
    }
    presolve::HighsPostsolveStack::AffinePrimalMap amap;
    if (!postSolveStack.buildAffinePrimalMap(support, amap)) {
      if (src.aggregate_root)
        std::printf("[sd-root-agg] template DISABLED by presolve (affine map "
                    "unavailable); no root aggregation\n");
      return;
    }

    // Compose a linear form; returns false if any support column is
    // poisoned.  Result written as (index, value) lists + constant.
    //
    // DUPLICATE-COLUMN PAIR REWRITE: a merged pair's individual recoveries
    // are piecewise (poisoned), but when the FORM contains both members
    // with coefficients proportional by the merge scale,
    //   c_col*x_col + c_dup*x_dup = c_col*(x_col + scale*x_dup) = c_col*z
    // is an exact identity at every feasible point, and z (the merged
    // variable) recovers affinely -- substitute c_col * z-expression.
    // The proportionality is CHECKED per form, never assumed: template
    // forms drawn from model rows satisfy it automatically (that is what
    // made the columns mergeable), while forms with private coefficients
    // (the base form's d_l on follower duplicates with differing costs)
    // fail the check and correctly keep the form unmappable.  Single-
    // column uses (u_col, pair/col channels) never see this path: they
    // read amap.expr directly and stay disabled on poisoned entries.
    // Precise disable diagnostics (item: sound template mapping).  Records
    // the FIRST mechanism that fails a form: which poison type bound and the
    // first offending ORIGINAL column.  transformForm fills kind/col; the
    // call sites fill where/link.  Diagnostic only -- every soundness
    // decision still keys on the boolean failure itself.
    struct RemapFail {
      const char* where = nullptr;  // "base" / "link-expr" / "u_col" / ...
      HighsInt link = -1;           // ordinal in the ORIGINAL link list
      const char* kind = nullptr;   // mechanism name
      HighsInt col = -1;            // first offending original column
    } fail;
    auto poisonKind =
        [](const presolve::HighsPostsolveStack::AffinePrimalMap::Expr& e)
        -> const char* {
      return presolve::HighsPostsolveStack::AffinePrimalMap::poisonCauseName(
          e.cause);
    };
    auto transformForm = [&](const std::vector<HighsInt>& idx,
                             const std::vector<double>& val,
                             std::vector<HighsInt>& out_idx,
                             std::vector<double>& out_val,
                             double& out_const) -> bool {
      std::map<HighsInt, double> acc;
      double cst = 0.0;
      // Pass A: raw per-original-column coefficients (a column may repeat).
      std::map<HighsInt, double> raw;
      for (size_t k = 0; k < idx.size(); ++k) raw[idx[k]] += val[k];
      // Per-form failure slots; call sites decide whether the form failure
      // disables anything before promoting them into `fail`.
      fail.kind = nullptr;
      fail.col = -1;
      for (const auto& kv : raw) {
        const HighsInt oc = kv.first;
        const double c = kv.second;
        auto it = amap.expr.find(oc);
        if (it == amap.expr.end()) {
          fail.kind = "no-amap-entry";
          fail.col = oc;
          return false;
        }
        if (!it->second.poisoned) {
          cst += c * it->second.constant;
          for (const auto& t : it->second.lin) acc[t.first] += c * t.second;
          continue;
        }
        auto dit = amap.dup.find(oc);
        if (dit == amap.dup.end() || !dit->second.z_ok) {
          if (dit == amap.dup.end()) {
            fail.kind = poisonKind(it->second);
          } else {
            // Name what poisoned the MERGED variable's recovery: chained
            // DuplicateColumn merges vs a ForcingColumn on the merged slot.
            using PC =
                presolve::HighsPostsolveStack::AffinePrimalMap::PoisonCause;
            switch (dit->second.z_cause) {
              case PC::kDuplicateColumn:
                fail.kind = "dup-chained-merge";
                break;
              case PC::kForcingColumn:
                fail.kind = "dup-then-forcing-column";
                break;
              default:
                fail.kind = "dup-merged-var-nonaffine";
                break;
            }
          }
          fail.col = it->second.cause_col >= 0 ? it->second.cause_col : oc;
          return false;
        }
        const auto& di = dit->second;
        // Process each pair once, from its `col` member; the partner's
        // entry is consumed here and skipped when its own turn comes.
        if (!di.is_col) {
          auto pit = raw.find(di.partner);
          if (pit == raw.end()) {  // dup present, col absent
            fail.kind = "dup-partner-absent-from-form";
            fail.col = oc;
            return false;
          }
          continue;  // handled from the col side
        }
        auto pit = raw.find(di.partner);
        if (pit == raw.end()) {  // col present, dup absent
          fail.kind = "dup-partner-absent-from-form";
          fail.col = oc;
          return false;
        }
        const double c_col = c;
        const double c_dup = pit->second;
        // Proportionality check: c_dup == scale * c_col, relative tol.
        const double ref =
            std::max({std::abs(c_dup), std::abs(di.scale * c_col), 1.0});
        if (std::abs(c_dup - di.scale * c_col) > 1e-9 * ref) {
          fail.kind = "dup-nonproportional-coeffs";
          fail.col = oc;
          return false;
        }
        cst += c_col * di.zconst;
        for (const auto& t : di.zlin) acc[t.first] += c_col * t.second;
      }
      out_idx.clear();
      out_val.clear();
      for (const auto& t : acc) {
        // Keep every nonzero: the composed form is an exact affine identity
        // used for both cut assembly and box computation, and dropping even
        // cancellation noise without bound-aware rhs compensation breaks
        // exactness.  (The separator's assembly does the sound, compensated
        // drop of tiny coefficients.)
        if (t.second == 0.0) continue;
        out_idx.push_back(t.first);
        out_val.push_back(t.second);
      }
      out_const = cst;
      return true;
    };

    // SOUNDNESS: the SD identity needs EVERY bilinear term, so a link may
    // only be dropped when its term provably vanishes (lambda fixed to 0).
    // A lambda fixed at nonzero c, or recovered as an affine c + s*z, has
    // its constant part  c * expr  folded into the base form; the scaled
    // part rides as u_scale.  Any link that fits none of these disables the
    // WHOLE template -- an incomplete sum is not a valid inequality.
    HighsLp::HighsSdTemplate out;
    out.presolve_transform = true;
    out.aggregate_root = src.aggregate_root;
    out.refiner = src.refiner;  // bounds are original-space scalars: valid
    double base_cst = 0.0;
    HighsInt links_kept = 0, links_zero = 0, links_folded = 0,
             links_merged = 0;
    bool usable = transformForm(src.base_index, src.base_value,
                                out.base_index, out.base_value, base_cst);
    if (!usable) fail.where = "base";
    std::map<HighsInt, double> base_acc;

    // ---- LAMBDA-DUPLICATE LINK MERGING support (row channel).  When the
    // u_cols of two links p, q were merged by DuplicateColumn into
    //   zeta = lambda_p + s*lambda_q   (affine recovery, amap.dup),
    // the two bilinear terms merge EXACTLY into one, PROVIDED the expr
    // forms close the algebra:
    //   z_p + z_q = lambda_p*(C_p x) + lambda_q*(C_q x) = zeta*(C_p x)
    // requires  C_q == s * C_p  (then lambda_p*C_p x + lambda_q*s*C_p x
    // = (lambda_p + s*lambda_q)*(C_p x), an identity at every point --
    // no selection involved).  The condition is CHECKED per pair; any
    // miss fails closed with an instrument line.  Compl candidates merge
    // only under the additional checked conditions  b_q == s*b_p  and
    // D_q == s*D_p  (then b_p*zeta - zeta*(D_p y) = z_p + z_q at every
    // bilevel-feasible point); otherwise they are DROPPED for the merged
    // link -- candidate-dropping is sound, term-dropping is not. ----
    std::map<HighsInt, HighsInt> link_of_ucol;
    bool ucol_unique = true;
    for (size_t li2 = 0; li2 < src.links.size(); ++li2)
      if (!link_of_ucol.emplace(src.links[li2].u_col, (HighsInt)li2).second)
        ucol_unique = false;
    std::vector<uint8_t> link_consumed(src.links.size(), 0);
    // form2 == s * form1, per aggregated original coefficient over the
    // union of supports (same relative tolerance as the pair rewrite).
    auto formsProportional = [](const std::vector<HighsInt>& i1,
                                const std::vector<double>& v1,
                                const std::vector<HighsInt>& i2,
                                const std::vector<double>& v2,
                                double s) -> bool {
      std::map<HighsInt, double> r1, r2;
      for (size_t k = 0; k < i1.size(); ++k) r1[i1[k]] += v1[k];
      for (size_t k = 0; k < i2.size(); ++k) r2[i2[k]] += v2[k];
      for (const auto& kv1 : r1) {
        const HighsInt c = kv1.first;
        const double a1 = kv1.second;
        auto it2 = r2.find(c);
        const double a2 = it2 == r2.end() ? 0.0 : it2->second;
        const double ref = std::max({std::abs(a2), std::abs(s * a1), 1.0});
        if (std::abs(a2 - s * a1) > 1e-9 * ref) return false;
      }
      for (const auto& kv2 : r2) {
        const HighsInt c = kv2.first;
        const double a2 = kv2.second;
        if (r1.count(c)) continue;  // checked above
        if (std::abs(a2) > 1e-9 * std::max(std::abs(a2), 1.0)) return false;
      }
      return true;
    };
    // Interval of x from valid bounds [lb, ub] on s*x (sign- and inf-safe).
    auto divBounds = [](double lb, double ub, double s, double& olb,
                        double& oub) {
      if (s > 0) {
        olb = lb <= -kHighsInf ? -kHighsInf : lb / s;
        oub = ub >= kHighsInf ? kHighsInf : ub / s;
      } else {
        olb = ub >= kHighsInf ? -kHighsInf : ub / s;
        oub = lb <= -kHighsInf ? kHighsInf : lb / s;
      }
    };
    // Bounds on a + s*b from boxes of a and b (inf-safe).
    auto sumScaledBounds = [](double alb, double aub, double blb, double bub,
                              double s, double& olb, double& oub) {
      double sblb, sbub;
      if (s > 0) {
        sblb = blb <= -kHighsInf ? -kHighsInf : s * blb;
        sbub = bub >= kHighsInf ? kHighsInf : s * bub;
      } else {
        sblb = bub >= kHighsInf ? -kHighsInf : s * bub;
        sbub = blb <= -kHighsInf ? kHighsInf : s * blb;
      }
      olb = (alb <= -kHighsInf || sblb <= -kHighsInf) ? -kHighsInf
                                                      : alb + sblb;
      oub = (aub >= kHighsInf || sbub >= kHighsInf) ? kHighsInf : aub + sbub;
    };
    // Intersect two valid intervals for the same quantity; on a numerically
    // crossed result keep the first (same convention as intersectBox in the
    // aggregate-root consumer).
    auto safeIntersect = [](double plb, double pub, double qlb, double qub,
                            double& olb, double& oub) {
      olb = std::max(plb, qlb);
      oub = std::min(pub, qub);
      if (olb > oub + 1e-9) {
        olb = plb;
        oub = pub;
      }
    };

    if (usable) {
      for (size_t k = 0; k < out.base_index.size(); ++k)
        base_acc[out.base_index[k]] += out.base_value[k];
      for (size_t li = 0; li < src.links.size(); ++li) {
        if (link_consumed[li]) continue;  // merged from its partner link
        const auto& lk = src.links[li];
        auto uit = amap.expr.find(lk.u_col);
        if (uit != amap.expr.end() && uit->second.poisoned) {
          // Poisoned multiplier: the only sound rescue is the link merge
          // above -- attempt it, else fail closed with the mechanism.
          auto dit = amap.dup.find(lk.u_col);
          if (dit != amap.dup.end() && dit->second.z_ok && ucol_unique &&
              dit->second.scale != 0.0) {
            const auto& di = dit->second;
            auto pit2 = link_of_ucol.find(di.partner);
            if (pit2 == link_of_ucol.end() || (size_t)pit2->second == li) {
              fail.where = "u_col";
              fail.link = (HighsInt)li;
              fail.kind = "dup-u-partner-not-a-link";
              fail.col = lk.u_col;
              usable = false;
              break;
            }
            const size_t lj = (size_t)pit2->second;
            const size_t lp = di.is_col ? li : lj;  // z = lam_p + s*lam_q
            const size_t lq = di.is_col ? lj : li;
            const auto& L_p = src.links[lp];
            const auto& L_q = src.links[lq];
            const double s = di.scale;
            if (!formsProportional(L_p.expr_index, L_p.expr_value,
                                   L_q.expr_index, L_q.expr_value, s)) {
              fail.where = "u_col";
              fail.link = (HighsInt)li;
              fail.kind = "dup-u-links-nonproportional-exprs";
              fail.col = lk.u_col;
              usable = false;
              break;
            }
            HighsLp::HighsSdLink m;
            double cstm = 0.0;
            if (!transformForm(L_p.expr_index, L_p.expr_value, m.expr_index,
                               m.expr_value, cstm)) {
              fail.where = "link-expr";
              fail.link = (HighsInt)lp;
              usable = false;
              break;
            }
            if (di.zlin.empty()) {
              // zeta fixed at zconst: the merged term is purely linear,
              // zconst * (C_p x) -- fold into the base (or vanish at 0).
              if (di.zconst == 0.0) {
                links_zero += 2;
              } else {
                for (size_t k = 0; k < m.expr_index.size(); ++k)
                  base_acc[m.expr_index[k]] += di.zconst * m.expr_value[k];
                base_cst += di.zconst * cstm;
                links_folded += 2;
              }
              link_consumed[lj] = 1;
              continue;
            }
            if (di.zlin.size() == 1) {
              m.u_col = di.zlin[0].first;
              m.u_scale = di.zlin[0].second;
              m.u_shift = di.zconst;
            } else if (src.aggregate_root) {
              m.u_col = -1;
              m.u_scale = 0.0;
              m.u_form_index.reserve(di.zlin.size());
              m.u_form_value.reserve(di.zlin.size());
              for (const auto& t : di.zlin) {
                m.u_form_index.push_back(t.first);
                m.u_form_value.push_back(t.second);
              }
              m.u_shift = di.zconst;
            } else {
              fail.where = "u_col";
              fail.link = (HighsInt)li;
              fail.kind = "multi-column-u-recovery";
              fail.col = lk.u_col;
              usable = false;
              break;
            }
            m.expr_shift = cstm;
            // expr bounds describe C_p x; q's stored bounds describe
            // C_q x = s*(C_p x) and rescale into the same space.
            double qelb, qeub;
            divBounds(L_q.expr_lb, L_q.expr_ub, s, qelb, qeub);
            safeIntersect(L_p.expr_lb, L_p.expr_ub, qelb, qeub, m.expr_lb,
                          m.expr_ub);
            // u bounds on zeta = lambda_p + s*lambda_q.
            sumScaledBounds(L_p.u_lb, L_p.u_ub, L_q.u_lb, L_q.u_ub, s,
                            m.u_lb, m.u_ub);
            // Refiner slots hold bounds for the ORIGINAL per-link lambdas;
            // zeta is neither, so the merged link opts out of refinement.
            m.refiner_key = -1;
            if (L_p.has_compl_form && L_q.has_compl_form) {
              const double bref = std::max(
                  {std::abs(L_q.compl_b), std::abs(s * L_p.compl_b), 1.0});
              if (std::abs(L_q.compl_b - s * L_p.compl_b) <= 1e-9 * bref &&
                  formsProportional(L_p.expr2_index, L_p.expr2_value,
                                    L_q.expr2_index, L_q.expr2_value, s)) {
                double cst2 = 0.0;
                if (transformForm(L_p.expr2_index, L_p.expr2_value,
                                  m.expr2_index, m.expr2_value, cst2)) {
                  m.has_compl_form = true;
                  m.compl_b = L_p.compl_b;
                  m.expr2_shift = cst2;
                  double q2lb, q2ub;
                  divBounds(L_q.expr2_lb, L_q.expr2_ub, s, q2lb, q2ub);
                  safeIntersect(L_p.expr2_lb, L_p.expr2_ub, q2lb, q2ub,
                                m.expr2_lb, m.expr2_ub);
                }
              }
              // else: compl candidates dropped for the merged link (sound).
            }
            out.links.push_back(std::move(m));
            ++links_kept;
            ++links_merged;
            link_consumed[lj] = 1;
            continue;
          }
        }
        if (uit == amap.expr.end() || uit->second.poisoned) {
          fail.where = "u_col";
          fail.link = (HighsInt)li;
          if (uit == amap.expr.end()) {
            fail.kind = "no-amap-entry";
            fail.col = lk.u_col;
          } else {
            auto dit = amap.dup.find(lk.u_col);
            if (dit != amap.dup.end() && !dit->second.z_ok) {
              using PC =
                  presolve::HighsPostsolveStack::AffinePrimalMap::PoisonCause;
              fail.kind = dit->second.z_cause == PC::kDuplicateColumn
                              ? "dup-chained-merge"
                          : dit->second.z_cause == PC::kForcingColumn
                              ? "dup-then-forcing-column"
                              : "dup-merged-var-nonaffine";
            } else if (dit != amap.dup.end() && !ucol_unique) {
              fail.kind = "dup-u-ambiguous-links";
            } else {
              fail.kind = poisonKind(uit->second);
            }
            fail.col = uit->second.cause_col >= 0 ? uit->second.cause_col
                                                  : lk.u_col;
          }
          usable = false;
          break;
        }
        const auto& ue = uit->second;
        HighsLp::HighsSdLink out_lk;
        double cst = 0.0;
        if (!transformForm(lk.expr_index, lk.expr_value, out_lk.expr_index,
                           out_lk.expr_value, cst)) {
          // Expr unmappable: sound only if the term vanishes anyway.
          if (ue.lin.empty() && std::abs(ue.constant) <= 1e-12) {
            ++links_zero;
            continue;
          }
          fail.where = "link-expr";
          fail.link = (HighsInt)li;
          usable = false;
          break;
        }
        if (ue.lin.empty()) {
          // lambda fully fixed at c: the whole term is the linear base
          // contribution  c * expr_orig  (= c * (form + shift)), or zero.
          if (ue.constant == 0.0) {
            ++links_zero;
          } else {
            for (size_t k = 0; k < out_lk.expr_index.size(); ++k)
              base_acc[out_lk.expr_index[k]] +=
                  ue.constant * out_lk.expr_value[k];
            base_cst += ue.constant * cst;
            ++links_folded;
          }
          continue;
        }
        if (ue.lin.size() != 1) {
          // Multi-column affine lambda recovery: exactly representable via
          // the link's u-form vectors, but only the aggregate-root consumer
          // (HighsSdRootAggregate) reads them -- the projected-cuts
          // separator is single-column.  The separator is never armed for
          // aggregate_root templates (HighsSeparation/HighsMipSolver gate),
          // so store the composed form there and fail closed elsewhere.
          if (!src.aggregate_root) {
            fail.where = "u_col";
            fail.link = (HighsInt)li;
            fail.kind = "multi-column-u-recovery";
            fail.col = lk.u_col;
            usable = false;
            break;
          }
          out_lk.u_col = -1;    // sentinel: single-column consumers bail
          out_lk.u_scale = 0.0;
          out_lk.u_form_index.reserve(ue.lin.size());
          out_lk.u_form_value.reserve(ue.lin.size());
          for (const auto& t : ue.lin) {
            out_lk.u_form_index.push_back(t.first);
            out_lk.u_form_value.push_back(t.second);
          }
          out_lk.u_shift = ue.constant;
        } else {
        out_lk.u_col = ue.lin[0].first;
        out_lk.u_scale = ue.lin[0].second;
        // Affine recovery lambda = c + s*z keeps its constant ON the link
        // (u_shift), so u remains the ORIGINAL lambda and the lambda-space
        // bounds below merge without offset.  (Folding c*expr into the base
        // and merging unshifted bounds into the (lambda - c) box was
        // inconsistent -- an invalid McCormick box whenever c != 0.)
        out_lk.u_shift = ue.constant;
        }
        out_lk.expr_shift = cst;
        out_lk.expr_lb = lk.expr_lb;
        out_lk.expr_ub = lk.expr_ub;
        out_lk.u_lb = lk.u_lb;
        out_lk.u_ub = lk.u_ub;
        // The refiner is shared unchanged (out.refiner = src.refiner), so
        // its slots must be addressed by the ORIGINAL install position:
        // dropped links (links_zero/links_folded above) shift positions in
        // out.links, and positional keying would refine the WRONG link's
        // bound -- an invalid McCormick box.
        out_lk.refiner_key = lk.refiner_key;
        // Compl-substituted estimator data: OPTIONAL candidates, so an
        // unmappable D_i y form just drops them for this link (sound --
        // unlike term-dropping).
        if (lk.has_compl_form) {
          double cst2 = 0.0;
          if (transformForm(lk.expr2_index, lk.expr2_value,
                            out_lk.expr2_index, out_lk.expr2_value, cst2)) {
            out_lk.has_compl_form = true;
            out_lk.compl_b = lk.compl_b;
            out_lk.expr2_shift = cst2;
            out_lk.expr2_lb = lk.expr2_lb;
            out_lk.expr2_ub = lk.expr2_ub;
          }
        }
        out.links.push_back(std::move(out_lk));
        ++links_kept;
      }
    }
    // Channel B (column slicing): a different partition of the SAME sum,
    // so dropping one column term is as unsound as dropping a row term --
    // any unmappable piece disables the whole channel (channel A survives
    // independently).  A leader column fixed by presolve contributes
    // c * (dual form) to this channel's cut only; since the channel shares
    // the base with channel A, fold-ins cannot be shared -- keep it simple
    // and require plain affine recoveries, disable otherwise.
    if (usable && !src.col_links.empty()) {
      bool col_ok = true;
      std::vector<HighsLp::HighsSdLink> col_out;
      double col_base_cst = 0.0;
      std::map<HighsInt, double> col_base_acc;
      for (const auto& lk : src.col_links) {
        auto uit = amap.expr.find(lk.u_col);
        if (uit == amap.expr.end() || uit->second.poisoned) {
          col_ok = false;
          break;
        }
        const auto& ue = uit->second;
        HighsLp::HighsSdLink out_lk;
        double cst = 0.0;
        if (!transformForm(lk.expr_index, lk.expr_value, out_lk.expr_index,
                           out_lk.expr_value, cst)) {
          col_ok = false;
          break;
        }
        if (ue.lin.empty()) {
          // x_j fixed at a constant: term = c * (dual form) -- a linear
          // base contribution PRIVATE to this channel (c == 0: the term
          // vanishes, drop the link without poisoning the channel).
          if (ue.constant != 0.0) {
            for (size_t k = 0; k < out_lk.expr_index.size(); ++k)
              col_base_acc[out_lk.expr_index[k]] +=
                  ue.constant * out_lk.expr_value[k];
            col_base_cst += ue.constant * cst;
          }
          continue;
        }
        if (ue.lin.size() != 1) {
          col_ok = false;
          break;
        }
        out_lk.u_col = ue.lin[0].first;
        out_lk.u_scale = ue.lin[0].second;
        // affine x_j recovery: constant rides on the link (u_shift), same
        // consistency rule as the row channel
        out_lk.u_shift = ue.constant;
        out_lk.expr_shift = cst;
        out_lk.expr_lb = lk.expr_lb;
        out_lk.expr_ub = lk.expr_ub;
        out_lk.u_lb = lk.u_lb;
        out_lk.u_ub = lk.u_ub;
        out_lk.refiner_key = lk.refiner_key;
        col_out.push_back(std::move(out_lk));
      }
      // Channel-private base contributions cannot be represented with the
      // shared base -- fold them into one designated link's expr shift?
      // No: they are LINEAR terms.  Attach them by adding a pseudo-link
      // with u fixed... simplest sound route: if any fold-in was needed,
      // disable the channel (rare: leader columns are branching/domain
      // variables and rarely fixed by ROOT presolve on these models).
      if (col_ok && col_base_acc.empty() && col_base_cst == 0.0)
        out.col_links = std::move(col_out);
    }
    // Channel C (pair slicing): also a partition, same all-or-nothing rule.
    // A lambda fixed at 0 vanishes its term (drop the link, sound); a
    // lambda fixed at NONZERO leaves a linear term needing a
    // channel-private base -- disable the channel (channels A/B survive).
    // A fixed x_j needs nothing special: transformForm folds it into
    // expr_shift and the term evaluates exactly (zero-width w box).
    if (usable && !src.pair_links.empty()) {
      bool pair_ok = true;
      std::vector<HighsLp::HighsSdLink> pair_out;
      for (const auto& lk : src.pair_links) {
        auto uit = amap.expr.find(lk.u_col);
        if (uit == amap.expr.end() || uit->second.poisoned) {
          pair_ok = false;
          break;
        }
        const auto& ue = uit->second;
        if (ue.lin.empty()) {
          if (std::abs(ue.constant) <= 1e-12) continue;  // term vanishes
          pair_ok = false;
          break;
        }
        if (ue.lin.size() != 1) {
          pair_ok = false;
          break;
        }
        HighsLp::HighsSdLink out_lk;
        double cst = 0.0;
        if (!transformForm(lk.expr_index, lk.expr_value, out_lk.expr_index,
                           out_lk.expr_value, cst)) {
          pair_ok = false;
          break;
        }
        out_lk.u_col = ue.lin[0].first;
        out_lk.u_scale = ue.lin[0].second;
        out_lk.u_shift = ue.constant;
        out_lk.expr_shift = cst;
        out_lk.expr_lb = lk.expr_lb;
        out_lk.expr_ub = lk.expr_ub;
        out_lk.u_lb = lk.u_lb;
        out_lk.u_ub = lk.u_ub;
        out_lk.refiner_key = lk.refiner_key;
        pair_out.push_back(std::move(out_lk));
      }
      if (pair_ok) out.pair_links = std::move(pair_out);
    }
    // links_kept == 0 with every link accounted for (zero/folded) is NOT a
    // failure: all bilinear terms provably vanished (lambda fixed at 0) or
    // folded into the base, so lin_sd DEGENERATES TO THE PURELY LINEAR ROW
    //   base(v) >= -base_const
    // over presolved columns -- valid outright, no z, no block, no EF.
    // Keep the template with EMPTY links as the carrier; the rows delivery
    // appends the base row and nothing else arms (separator and gate both
    // key on links).  Measured population: most of the 21 formerly
    // DISABLED instances (neos-1109824 809/809 zero, sorrell3 126k/126k).
    if (usable && (links_kept > 0 ||
                   (src.aggregate_root && links_zero + links_folded > 0))) {
      out.base_index.clear();
      out.base_value.clear();
      for (const auto& t : base_acc) {
        // Same rule as transformForm: exact identity, keep every nonzero.
        if (t.second == 0.0) continue;
        out.base_index.push_back(t.first);
        out.base_value.push_back(t.second);
      }
      out.base_const = src.base_const + base_cst;
      dst = std::move(out);
    }
    // Always-on disable report for the root-aggregation carrier: the user
    // decision on this path is "no SD rows at all when presolve breaks the
    // template, but MEASURE how often that happens" (docs/sd_aggregation.md).
    if (src.aggregate_root && !usable)
      std::printf("[sd-root-agg] template DISABLED by presolve: form %s "
                  "(link %d) mechanism %s first-offending-origcol %d; no "
                  "root aggregation\n",
                  fail.where ? fail.where : "unknown", (int)fail.link,
                  fail.kind ? fail.kind : "unknown", (int)fail.col);
    else if (src.aggregate_root && links_kept == 0 &&
             links_zero + links_folded > 0)
      std::printf("[sd-root-agg] all %d link(s) vanished under presolve "
                  "(%d zero, %d folded); lin_sd degenerates to a LINEAR "
                  "row\n",
                  (int)(links_zero + links_folded), (int)links_zero,
                  (int)links_folded);
    if (std::getenv("HBS_SEEDED_CUTS_LOG") ||
        std::getenv("HIGHS_SD_PROJ_STATS"))
      // Report ALL THREE channels, not just A. Channels B and C are
      // all-or-nothing and are silently disabled by several conditions here,
      // so reporting only `links` made "the extra channels changed nothing"
      // ambiguous between "their cuts never bind" and "they never ran" --
      // and those two answers point opposite ways on whether to build more
      // of them.
      std::fprintf(stderr,
                   "[sd-remap] mapped template: links kept %d (%d merged "
                   "pairs) zero %d folded %d -> %s under presolve; "
                   "col-channel %d/%d %s, "
                   "pair-channel %d/%d %s%s%s\n",
                   (int)links_kept, (int)links_merged, (int)links_zero,
                   (int)links_folded,
                   !usable ? "DISABLED"
                   : links_kept > 0
                       ? "USABLE"
                       : (links_zero + links_folded > 0 ? "DEGENERATE-LINEAR"
                                                        : "DISABLED"),
                   (int)dst.col_links.size(), (int)src.col_links.size(),
                   dst.col_links.empty() ? "DISABLED" : "USABLE",
                   (int)dst.pair_links.size(), (int)src.pair_links.size(),
                   dst.pair_links.empty() ? "DISABLED" : "USABLE",
                   !usable ? "; reason " : "",
                   !usable ? (fail.kind ? fail.kind : "unknown") : "");
    return;
  }

  // Fell through: a column-list template that is not presolve_transform, or
  // one whose affine transform above bailed out.  Nothing sound can be
  // salvaged per-link -- dropping a link whose columns were transformed drops
  // a bilinear TERM, and an incomplete sum is not a valid inequality -- so
  // clear the presolved copy and consume nothing.  Template consumers
  // read the SOLVING model only and have no fallback to orig_model_, so an
  // empty template here means they stay silent rather than reverting to
  // original-space indices.
  dst = HighsLp::HighsSdTemplate();
}

void HighsMipSolverData::saveReportMipSolution(const double new_upper_limit) {
  const bool non_improving = new_upper_limit >= upper_limit;
  if (mipsolver.submip) return;
  if (non_improving) return;

  if (mipsolver.callback_->user_callback) {
    if (mipsolver.callback_->active[kCallbackMipImprovingSolution]) {
      mipsolver.callback_->clearHighsCallbackOutput();
      mipsolver.callback_->data_out.mip_solution = mipsolver.solution_;
      const bool interrupt = interruptFromCallbackWithData(
          kCallbackMipImprovingSolution, mipsolver.solution_objective_,
          "Improving solution");
      assert(!interrupt);
    }
  }

  if (mipsolver.options_mip_->mip_improving_solution_save) {
    HighsObjectiveSolution record;
    record.objective = mipsolver.solution_objective_;
    record.col_value = mipsolver.solution_;
    mipsolver.saved_objective_and_solution_.push_back(record);
  }
  FILE* file = mipsolver.improving_solution_file_;
  if (file) {
    writeLpObjective(file, mipsolver.options_mip_->log_options,
                     *(mipsolver.orig_model_), mipsolver.solution_);
    writePrimalSolution(
        file, mipsolver.options_mip_->log_options, *(mipsolver.orig_model_),
        mipsolver.solution_,
        mipsolver.options_mip_->mip_improving_solution_report_sparse);
  }
}

void HighsMipSolverData::limitsToBounds(double& dual_bound,
                                        double& primal_bound,
                                        double& mip_rel_gap) const {
  mip_rel_gap = limitsToGap(lower_bound, upper_bound, dual_bound, primal_bound);
  primal_bound =
      std::min(mipsolver.options_mip_->objective_bound, primal_bound);
  // Adjust objective sense in case of maximization problem
  if (this->mipsolver.orig_model_->sense_ == ObjSense::kMaximize) {
    dual_bound = -dual_bound;
    primal_bound = -primal_bound;
  }
}

void HighsMipSolverData::updateLowerBound(double new_lower_bound,
                                          const bool check_bound_change,
                                          const bool check_prev_data) {
  // Fold in the probe-derived improving-solution bound: valid as a global
  // lower bound (non-improving solutions are >= cutoff > this value by
  // construction), and always <= upper_bound since only values below the
  // probe cutoff are recorded. Callers overwrite lower_bound from the node
  // queue each iteration, so the fold must happen here, not at harvest time.
  if (compl_probe_improving_lb_ > new_lower_bound)
    new_lower_bound = compl_probe_improving_lb_;
  // Update lower bound
  double prev_lower_bound = lower_bound;
  lower_bound = new_lower_bound;
  if (!mipsolver.submip && lower_bound != prev_lower_bound)
    updatePrimalDualIntegral(prev_lower_bound, lower_bound, upper_bound,
                             upper_bound, check_bound_change, check_prev_data);
}

// Interface to callbackAction, with mipsolver_objective_value since
// incumbent value (mipsolver.solution_objective_) is not right for
// callback_type = kCallbackMipSolution

void HighsMipSolverData::setCallbackDataOut(
    const double mipsolver_objective_value) const {
  double dual_bound;
  double primal_bound;
  double mip_rel_gap;
  limitsToBounds(dual_bound, primal_bound, mip_rel_gap);
  mipsolver.callback_->data_out.running_time = mipsolver.timer_.read();
  mipsolver.callback_->data_out.synthetic_ticks =
      mipsolver.mipdata_->getLp().getLpSolver().cumulativeSyntheticTick();
  mipsolver.callback_->data_out.objective_function_value =
      mipsolver_objective_value;
  mipsolver.callback_->data_out.mip_node_count = mipsolver.mipdata_->num_nodes;
  mipsolver.callback_->data_out.mip_total_lp_iterations =
      mipsolver.mipdata_->total_lp_iterations;
  mipsolver.callback_->data_out.mip_primal_bound = primal_bound;
  mipsolver.callback_->data_out.mip_dual_bound = dual_bound;
  mipsolver.callback_->data_out.mip_gap = mip_rel_gap;
}

bool HighsMipSolverData::interruptFromCallbackWithData(
    const int callback_type, const double mipsolver_objective_value,
    const std::string message) const {
  if (!mipsolver.callback_->callbackActive(callback_type)) return false;
  assert(!mipsolver.submip);
  setCallbackDataOut(mipsolver_objective_value);
  return mipsolver.callback_->callbackAction(callback_type, message);
}

void HighsMipSolverData::possiblyQueryExternalSolutionAtNode(
    const HighsInt depth) {
  if (usersol_node_freq_ <= 0) return;
  if (depth < usersol_min_depth_) return;
  // The callback machinery is main-thread-only (addIncumbent asserts
  // !parallelLockActive()); dive() also runs on parallel workers, so skip
  // the query there rather than mutating callback data_out concurrently.
  if (parallelLockActive()) return;
  if ((usersol_node_count_.fetch_add(1, std::memory_order_relaxed) + 1) %
          usersol_node_freq_ !=
      0)
    return;
  queryExternalSolution(mipsolver.solution_objective_,
                        kExternalMipSolutionQueryOriginDive);
}

void HighsMipSolverData::queryExternalSolution(
    const double mipsolver_objective_value,
    const ExternalMipSolutionQueryOrigin external_solution_query_origin) {
  assert(!mipsolver.submip);
  HighsCallback* callback = mipsolver.callback_;
  // Two consumers share this dispatcher.  The solver-driven heuristic hook
  // (mip/HighsMipHeuristicHook.h) is invoked at the four seed-publishing
  // origins -- mapped onto its call points below -- and takes precedence;
  // the kCallbackMipUserSolution user callback remains the external-API
  // channel and fires at every origin when no hook is installed.
  bool is_hook_point = true;
  HighsMipHeuristicCallPoint call_point;
  switch (external_solution_query_origin) {
    case kExternalMipSolutionQueryOriginRootFirstLp:
      call_point = HighsMipHeuristicCallPoint::kFirstRootLp;
      break;
    case kExternalMipSolutionQueryOriginRootSepaRound:
      call_point = HighsMipHeuristicCallPoint::kRootSepaRound;
      break;
    case kExternalMipSolutionQueryOriginEvaluateRootNode4:
      call_point = HighsMipHeuristicCallPoint::kRootDone;
      break;
    case kExternalMipSolutionQueryOriginDive:
      call_point = HighsMipHeuristicCallPoint::kNode;
      break;
    default:
      is_hook_point = false;
      call_point = HighsMipHeuristicCallPoint::kRootDone;  // unused
      break;
  }
  const bool use_hook = callback->mip_heuristic_hook && is_hook_point;
  const bool use_callback =
      !use_hook && callback->user_callback &&
      callback->active[kCallbackMipUserSolution];
  if (use_hook || use_callback) {
    setCallbackDataOut(mipsolver_objective_value);
    callback->data_out.external_solution_query_origin =
        external_solution_query_origin;
    // Publish an LP relaxation point, postsolved to the original model
    // space, so an external heuristic can warm-start from it: the PLAIN
    // root LP optimum at the first-root-LP call point, the current LP
    // point at each incumbent-less root separation round, the
    // cut-strengthened root point at the end-of-root origin, and -- with
    // HIGHS_USERSOL_NODE_FREQ = K > 0 -- the node LP point at every K-th
    // evaluated open node (the Dive origin, fired from HighsSearch::dive).
    // undoPrimal replays the whole reduction stack, so the per-node
    // publishing stays off unless requested.
    callback->data_out.mip_solution.clear();
    callback->data_out.mip_solution_alt.clear();
    const std::vector<double>* publish_src = nullptr;
    const std::vector<double>* publish_alt_src = nullptr;
    const bool publish_alt_seed =
        external_solution_query_origin ==
            kExternalMipSolutionQueryOriginEvaluateRootNode4 ||
        external_solution_query_origin ==
            kExternalMipSolutionQueryOriginRootFirstLp;
    if (external_solution_query_origin ==
            kExternalMipSolutionQueryOriginRootFirstLp &&
        firstlpsol.size() == static_cast<size_t>(mipsolver.numCol())) {
      publish_src = &firstlpsol;
    } else if (external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginEvaluateRootNode4 &&
               rootlpsol.size() == static_cast<size_t>(mipsolver.numCol())) {
      publish_src = &rootlpsol;
    } else if (external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginDive ||
               external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginRootSepaRound) {
      // node cadence already applied by possiblyQueryExternalSolutionAtNode;
      // the root separation round publishes the round's re-solved LP point
      const std::vector<double>& lpsol =
          getLp().getLpSolver().getSolution().col_value;
      if (lpsol.size() == static_cast<size_t>(mipsolver.numCol()))
        publish_src = &lpsol;
    }
    if (publish_alt_seed && publish_src) {
      // Second root point (HBS_SD_DUAL_SEED, default on): the PLAIN
      // presolved-LP optimum the SD vacuity gate already solved, in the
      // same column space.  Weaker bound -- the appended SD rows are
      // exactly what lifts it -- but a vertex those dense rows have NOT
      // displaced, and vertex (not bound) is what the root heuristics
      // warm-start from.  Published alongside, never instead of, the
      // primary root point; the bilevel side runs its seed-dependent
      // producers from both and keeps the better OBJECTIVE.
      publish_alt_src =
          sd_plain_rootlpsol.size() == static_cast<size_t>(mipsolver.numCol())
              ? &sd_plain_rootlpsol
              : nullptr;
    }
    if (publish_src) {
      HighsSolution publish_solution;
      publish_solution.col_value = *publish_src;
      publish_solution.value_valid = true;
      postSolveStack.undoPrimal(*mipsolver.options_mip_, publish_solution);
      callback->data_out.mip_solution = std::move(publish_solution.col_value);
    }
    if (publish_alt_src && !callback->data_out.mip_solution.empty()) {
      HighsSolution alt_solution;
      alt_solution.col_value = *publish_alt_src;
      alt_solution.value_valid = true;
      postSolveStack.undoPrimal(*mipsolver.options_mip_, alt_solution);
      // Only publish a point that actually DIFFERS: an identical vector
      // would buy a duplicate heuristic pass and nothing else.  Compared
      // in the published (original) space at the MIP feasibility
      // tolerance, against the primary point only, so the test is
      // deterministic.
      const double tol = mipsolver.options_mip_->mip_feasibility_tolerance;
      bool differs = alt_solution.col_value.size() !=
                     callback->data_out.mip_solution.size();
      for (size_t i = 0; !differs && i < alt_solution.col_value.size(); ++i)
        differs = std::fabs(alt_solution.col_value[i] -
                            callback->data_out.mip_solution[i]) > tol;
      if (differs)
        callback->data_out.mip_solution_alt = std::move(alt_solution.col_value);
    }
    callback->clearHighsCallbackInput();
    // Let the callback ask for the real verdict on a candidate while it can
    // still act on it (HighsCallbackInput::trySolution): without that, one
    // candidate that this handler goes on to reject consumes the single
    // injection and every better candidate behind it is lost.  Installed
    // after the reset above, taken down again as soon as the callback
    // returns, so no other callback type can reach it.
    callback->data_in.user_solution_certifier = &userSolutionCertifierCallback;
    callback->data_in.user_solution_certifier_data = this;
    user_solution_cert_.valid = false;

    const double _cb_t0 = mipsolver.timer_.read();
    bool interrupt = false;
    if (use_hook)
      callback->mip_heuristic_hook->runHeuristics(
          call_point, callback->data_out, callback->data_in);
    else
      interrupt = callback->callbackAction(kCallbackMipUserSolution,
                                           "MIP User solution");
    const double _cb_dt = mipsolver.timer_.read() - _cb_t0;
    callback->data_in.user_solution_certifier = nullptr;
    callback->data_in.user_solution_certifier_data = nullptr;
    user_solution_cb_time_ += _cb_dt;
    // Split the callback wall time by origin so the solving report can charge
    // the root heuristics (root call points) separately from the node-level
    // heuristics (Dive origin, fired every K-th open node).  Lumping both into
    // one "root heuristics" counter mis-attributed several seconds of NODE
    // heuristic work to the root -- see the solving-report accounting in
    // HighsMipSolver::cleanupSolve.
    if (external_solution_query_origin == kExternalMipSolutionQueryOriginDive)
      user_solution_cb_node_time_ += _cb_dt;
    // A root-call-point invocation may write its own log block (the bilevel
    // root heuristics table) between two tree display lines. When it says so
    // (user_printed_log), re-print the display header afterwards so the block
    // reads as a section break -- like a restart does -- instead of stray
    // rows inside the tree table. Gated on the invocation's own signal, not
    // on the origin alone: an invocation that printed nothing (plain MIP with
    // a user-solution callback) must leave the log untouched.
    if (is_hook_point &&
        external_solution_query_origin !=
            kExternalMipSolutionQueryOriginDive &&
        callback->data_in.user_printed_log)
      num_disp_lines = 0;
    assert(!interrupt);
    if (callback->data_in.user_has_solution) {
      // The armed point still has to be certified -- but if the callback
      // already certified this very point through trySolution, the cached
      // verdict answers for it and the repair LP is not solved twice.
      if (!certifyUserSolution(callback->data_in.user_solution)) return;
      const bool print_display_line = true;
      const bool is_user_solution = true;
      const double user_solution_objective_value = user_solution_cert_.objective;
      const double repair_residual = user_solution_cert_.repair_residual;
      const bool added = addIncumbent(
          user_solution_cert_.reduced, user_solution_objective_value,
          kSolutionSourceUserSolution, print_display_line, is_user_solution);
      // A repaired candidate must never disappear without a word: it reached
      // this point only because its duals were discarded and re-solved for,
      // and whether the incumbent gate then took it is exactly the fact this
      // path exists to establish.  kInfo, not kWarning, on the accepting
      // branch -- and neither line is reachable for a candidate that
      // certified on its own, so a healthy solve stays silent.
      if (user_solution_cert_.repaired) {
        if (added) {
          ++lambda_cleanup_.repair_accepted_;
          highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                       "User-supplied solution with objective %g accepted "
                       "after re-deriving its duals at the fixed primal point "
                       "(stationarity residual %.4g)\n",
                       user_solution_objective_value, repair_residual);
        } else {
          highsLogUser(mipsolver.options_mip_->log_options,
                       HighsLogType::kWarning,
                       "User-supplied solution with objective %g had its duals "
                       "re-derived (stationarity residual %.4g) but was not "
                       "taken by the incumbent gate (not improving, or its "
                       "complementarity re-check failed)\n",
                       user_solution_objective_value, repair_residual);
        }
      }
    }
  }
}

bool HighsMipSolverData::userSolutionCertifierCallback(
    void* mipdata, const std::vector<double>& sol) {
  return static_cast<HighsMipSolverData*>(mipdata)->certifyUserSolution(sol);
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
    // re-certify.  See HighsLambdaCleanup::repairAtFixedPrimal.
    // Re-deriving duals can only fix violations in the DUAL block -- bound
    // violations on pinned duals, stationarity rows, complementarity.  An
    // INTEGRALITY violation is on an integer, hence primal, column and is
    // out of reach, so do not pay for the LP there.
    //
    // The tolerance is read from mipsolver.options_mip_ rather than
    // mipdata's feastol mirror, because it is the CERTIFICATION gate's
    // tolerance that has to govern here -- the same one
    // repairAtFixedPrimal builds its fixings and its residual test
    // against (see the contract in HighsLambdaCleanup.h).
    const double certtol = mipsolver.options_mip_->mip_feasibility_tolerance;
    // Provisional: the reasons it could not even be attempted.  If it does
    // run, the note is replaced by what the LP actually said, so an
    // iteration-limit-out is never reported as a proof about the point.
    repair_note = !userSolutionDualRepairEnabled() ? "disabled"
                  : !lambda_cleanup_.built
                      ? lambda_cleanup_.notBuiltReason()
                  : integrality_violation_ > certtol
                      ? "integrality violation is out of its reach"
                      : "not attempted";
    if (userSolutionDualRepairEnabled() && lambda_cleanup_.built &&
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
          highsLogUser(mipsolver.options_mip_->log_options,
                       HighsLogType::kWarning,
                       "User-supplied solution: re-derived duals (stationarity "
                       "residual %.4g) still violate the original model: bound "
                       "= %.4g; row = %.4g; complementarity = %.4g\n",
                       repair_residual, repaired_bound_violation,
                       repaired_row_violation,
                       repaired_complementarity_violation);
        }
      }
    }
    if (!repaired) {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                   "User-supplied solution has with objective %g has "
                   "violations: bound = %.4g; integrality = %.4g; row = "
                   "%.4g; complementarity = %.4g (dual re-derivation: "
                   "%s)\n",
                   user_solution_objective_value, bound_violation_,
                   integrality_violation_, row_violation_,
                   complementarity_violation_, repair_note);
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

HighsInt HighsMipSolverData::terminatorConcurrency() const {
  return mipsolver.terminator_.num_instance;
}

HighsInt HighsMipSolverData::terminatorMyInstance() const {
  return mipsolver.terminator_.my_instance;
}

void HighsMipSolverData::terminatorTerminate() {
  assert(terminatorActive());
  mipsolver.terminator_.terminate();
}

bool HighsMipSolverData::terminatorTerminated() const {
  if (this->terminatorActive())
    mipsolver.termination_status_ = mipsolver.terminator_.terminationStatus();
  return mipsolver.termination_status_ != HighsModelStatus::kNotset;
}

void HighsMipSolverData::terminatorReport() const {
  if (this->terminatorActive())
    mipsolver.terminator_.report(mipsolver.options_mip_->log_options);
}

static double possInfRelDiff(const double v0, const double v1,
                             const double den) {
  double rel_diff;
  if (std::fabs(v0) == kHighsInf) {
    if (std::fabs(v1) == kHighsInf) {
      rel_diff = 0;
    } else {
      rel_diff = kHighsInf;
    }
  } else {
    if (std::fabs(v1) == kHighsInf) {
      rel_diff = kHighsInf;
    } else {
      rel_diff = std::fabs(v1 - v0) / std::max(1.0, std::fabs(den));
    }
  }
  return rel_diff;
}

void HighsMipSolverData::updatePrimalDualIntegral(const double from_lower_bound,
                                                  const double to_lower_bound,
                                                  const double from_upper_bound,
                                                  const double to_upper_bound,
                                                  const bool check_bound_change,
                                                  const bool check_prev_data) {
  // Parameters to updatePrimalDualIntegral are lower and upper bounds
  // before/after a change
  //
  // updatePrimalDualIntegral should only be called when there is a
  // change in one of the bounds, except when the final update is
  // made, in which case the bounds must NOT have changed. By default,
  // a check for some bound change is made, unless check_bound_change
  // is false, in which case there is a check for unchanged bounds.
  //
  HighsPrimaDualIntegral& pdi = this->primal_dual_integral;
  // HighsPrimaDualIntegral struct contains the following data
  //
  // * value: Current value of the P-D integral
  //
  // * prev_lb: Value of lb that was computed from to_lower_bound in
  //   the previous call. Used as a check that the value of lb
  //   computed from from_lower_bound in this call is equal - to
  //   within bound_change_tolerance. If not true, then a change in lb
  //   has been missed. Only for checking/debugging
  //
  // * prev_ub: Ditto for upper_bound. Only for checking/debugging
  //
  // * prev_gap: Ditto for gap. Only for checking/debugging
  //
  // * prev_time: Used to determine the time spent at the previous gap

  double from_lb;
  double from_ub;
  const double from_gap =
      this->limitsToGap(from_lower_bound, from_upper_bound, from_lb, from_ub);
  double to_lb;
  double to_ub;
  const double to_gap =
      this->limitsToGap(to_lower_bound, to_upper_bound, to_lb, to_ub);

  const double lb_difference = possInfRelDiff(from_lb, to_lb, to_lb);
  const double ub_difference = possInfRelDiff(from_ub, to_ub, to_ub);
  const double bound_change_tolerance = 0;
  const bool bound_change = lb_difference > bound_change_tolerance ||
                            ub_difference > bound_change_tolerance;

  if (check_bound_change) {
    if (!bound_change) {
      if (from_lower_bound == to_lower_bound &&
          from_upper_bound == to_upper_bound) {
        const double lower_bound_difference =
            possInfRelDiff(from_lower_bound, to_lower_bound, to_lower_bound);
        const double upper_bound_difference =
            possInfRelDiff(from_upper_bound, to_upper_bound, to_upper_bound);
        assert(bound_change);
      }
    }
  } else {
    if (bound_change) {
      if (from_lower_bound != to_lower_bound ||
          from_upper_bound != to_upper_bound) {
        const double lower_bound_difference =
            possInfRelDiff(from_lower_bound, to_lower_bound, to_lower_bound);
        const double upper_bound_difference =
            possInfRelDiff(from_upper_bound, to_upper_bound, to_upper_bound);
        assert(!bound_change);
      }
    }
  }
  if (pdi.value > -kHighsInf) {
    // updatePrimalDualIntegral has been called previously, so can
    // usually test housekeeping, even if gap is still inf
    //
    // The one case where the checking can't be done comes after restart, where
    // the
    //
    if (check_prev_data) {
      // These housekeeping tests check that the previous saved
      // lower/upper bounds and gap are very close to the "from"
      // lower/upper bounds and corresponding gap. They are usually
      // identical, but rounding error can occur when passing through
      // reset, when the old/new offsets are added/subtracted from the
      // bounds due to changes in offset during presolve.
      const double lb_inconsistency =
          possInfRelDiff(from_lb, pdi.prev_lb, pdi.prev_lb);
      const bool lb_consistent = lb_inconsistency < 1e-12;
      const double ub_inconsistency =
          possInfRelDiff(from_ub, pdi.prev_ub, pdi.prev_ub);
      const bool ub_consistent = ub_inconsistency < 1e-12;
      const double gap_inconsistency =
          possInfRelDiff(from_gap, pdi.prev_gap, 1.0);
      const bool gap_consistent = gap_inconsistency < 1e-12;
      assert(lb_consistent);
      assert(ub_consistent);
      assert(gap_consistent);
    }
    if (to_gap < kHighsInf) {
      double time = mipsolver.timer_.read();
      if (from_gap < kHighsInf) {
        // Need to update the P-D integral
        double time_diff = time - pdi.prev_time;
        assert(time_diff >= 0);
        pdi.value += time_diff * pdi.prev_gap;
      }
      pdi.prev_time = time;
    }
  } else {
    pdi.value = 0;
  }
  pdi.prev_lb = to_lb;
  pdi.prev_ub = to_ub;
  pdi.prev_gap = to_gap;
}

void HighsPrimaDualIntegral::initialise() { this->value = -kHighsInf; }

void HighsTerminator::clear() {
  this->num_instance = 0;
  this->my_instance = kNoThreadInstance;
  this->record = nullptr;
}

void HighsTerminator::initialise(HighsInt num_instance_, HighsInt my_instance_,
                                 HighsModelStatus* record_) {
  this->clear();
  this->num_instance = num_instance_;
  this->my_instance = my_instance_;
  this->record = record_;
}

HighsInt HighsTerminator::concurrency() const { return this->num_instance; }

void HighsTerminator::terminate() {
  assert(this->record);
  assert(this->my_instance < this->num_instance);
  this->record[this->my_instance] = HighsModelStatus::kHighsInterrupt;
}

HighsModelStatus HighsTerminator::terminationStatus() const {
  assert(this->record);
  for (HighsInt instance = 0; instance < this->num_instance; instance++) {
    if (this->record[instance] != HighsModelStatus::kNotset)
      return this->record[instance];
  }
  return HighsModelStatus::kNotset;
}

void HighsTerminator::report(const HighsLogOptions log_options) const {
  highsLogUser(log_options, HighsLogType::kInfo, "\nTerminator:        ");
  for (HighsInt instance = 0; instance < this->num_instance; instance++)
    highsLogUser(log_options, HighsLogType::kInfo, " %20d",
                 int(this->record[instance]));
  highsLogUser(log_options, HighsLogType::kInfo, "\n");
}
