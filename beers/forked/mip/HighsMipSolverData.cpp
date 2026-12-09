/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsMipSolverData.h"

#include "beers/util/HighsMemoryProbe.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <unordered_map>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <string>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/core/det_effort.hpp"
#include "beers/core/root_primal.hpp"
#include "beers/data/env_flag.hpp"
#include "beers/data/log_layout.hpp"
#include "lp_data/HighsModelUtils.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/HighsComplementarityBranching.h"
#include "mip/HighsCutSafety.h"
#include "beers/mip/HighsMipHeuristicHook.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "beers/mip/HighsSdRootAggregate.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "presolve/HPresolve.h"
#include "util/HighsIntegers.h"

thread_local bool tl_probe_side_thread = false;
static std::atomic<int64_t> g_probe_side_thread_hits{0};

void probeSideThreadHit(const char* what) {
  g_probe_side_thread_hits.fetch_add(1, std::memory_order_relaxed);
  static std::atomic<int> printed{0};
  if (std::getenv("BEERS_PROBE_TRACE") != nullptr &&
      printed.fetch_add(1, std::memory_order_relaxed) < 8)
    fprintf(stderr, "[probe-par] shared state touched on a side thread: %s\n",
            what);
  assert(!"shared MIP state touched from a parallel root-probe side thread");
}

int64_t probeSideThreadHits() {
  return g_probe_side_thread_hits.load(std::memory_order_relaxed);
}

namespace {
// The certification hook is also used by Beers' own heuristics. Their
// routine rejected candidates are diagnostics; an external user's rejection
// remains visible without verbose logging.
bool internalHeuristicCandidate(const HighsMipSolver& solver) {
  if (!solver.callback_) return false;
  const int src = solver.callback_->data_in.user_solution_source;
  return src == kSolutionSourceBilevelCompletion ||
         src == kSolutionSourceBilevelPolish ||
         src == kSolutionSourceBilevelPadm ||
         src == kSolutionSourceBilevelVertex;
}

bool reportCandidate(const HighsMipSolver& solver) {
  return !internalHeuristicCandidate(solver) || beers::util::beers_verbose();
}

// LEVERAGE-PROMOTED BRANCHING (see the promotion block at the end of
// complementarityRootProbe): at most this many pairs are promoted.  The
// option bilevel_leverage_branching=off turns the feature off entirely (and
// with it the per-pair min(zA,zB) harvest).
constexpr size_t kLeverageMax = 8;
double complLeverageFrac() {
  static const double v = [] {
    // 0.3, not 0.1: measured on the full curated sweep (leverage-300).  A pair
    // that only just clears the gate is not a leverage pair, it is noise, and
    // branching on it costs a worse tree.  The separation is wide and was
    // measured per instance -- the harmful lseu-0.900000 pair drops out between
    // 0.1 and 0.2, while both useful pairs (mushroom-best, neos-2978193-inde)
    // survive to 0.5 and only drop between 0.5 and 0.8.  Anything in [0.2, 0.5]
    // keeps every win and sheds the loss; 0.3 is the midpoint.
    return beers::util::beers_env_number("BEERS_BRANCH_LEVERAGE_FRAC",
                                                 0.3);
  }();
  return v;
}
// Backstop on the propagation sweep's eval count.  Not a knob: the work and
// stall budgets always fire first, so this has never bound in practice.
constexpr int kPropsweepEvals = 50000;
// Pre-sniff length: the top (largest-value) pairs evaluated on a copy before
// the main ascending scan.  Formerly an environment setting; only the
// default was used.
constexpr size_t kPresniffLen = 4;
// Per-solve iteration cap of the pre-sniff copy (see its use site).
constexpr HighsInt kPresniffIterLimit = 1000;
// Parameters of the probe pass that were knobs but were never varied in any
// recorded run (2026-09-17 cleanup; each keeps its measurement in
// docs/compl_probe.md).  Per-eval propagation is the adaptive policy (warm-up
// of 50 evals, kept only if it refuted something) and the decision cascade
// propagates every 8th decision -- both were environment settings, whose
// non-default modes measured worse or never ran.  Cost perturbation
// stays ON for probe LPs: it is load-bearing for the objective-bound bailout
// (formerly switchable).  The per-side explore-then-commit stall is
// unconditional (formerly switchable); the improving-solution bound and the
// dual proofs are always harvested (formerly switchable).
// diagnostic (BEERS_LP_PROBE_LOG=<path>): the probe LP census -- one
// PROBELP line per LP solve of a probe pass (warm base solve, forced side,
// base re-solve, pre-sniff copy), one PROBEPASS line per pass and one
// PROBEDEC line with the pass's decided sides.  nullptr when off.
static FILE* probeCensusFile() {
  static FILE* f = [] {
    const char* path = std::getenv("BEERS_LP_PROBE_LOG");
    return path ? std::fopen(path, "w") : nullptr;
  }();
  return f;
}
constexpr double kProbeFutilitySecs = 30.0;
constexpr int kProbeDecPropBatch = 8;
constexpr double kProbeTailFrac = 1.0;
constexpr double kProbeCapoutSecs = 2.0;
constexpr int kPropsweepStall = 400;
constexpr double kFallbackFrac = 0.02;
constexpr double kFallbackMinSecs = 5.0;
constexpr double kFallbackEffortFrac = 1.0;
constexpr double kFallbackFutileSecs = 2.0;
// Decision-value gate of the engine route's rebase policy (native passes,
// without rebase, are unchanged): the base re-solve that follows a batch of
// decisions tells whether the batch moved the base LP: a re-solve that ends Optimal after <= value_idle_it
// iterations with the checkpoint's objective found the decided sides
// already satisfied by the base optimum.  Such a batch is IDLE only if it
// is also uninformative to the domain: no LP-free (propagation)
// refutation in it and no bound change from its decisions' propagation
// cascade.  The cascade runs every kProbeDecPropBatch decisions, so the
// verdict waits for the group's propagation (its refutations stay
// pending).  An idle refutation does not revive its side's yield stall:
// it counts as a miss, so a side that only refutes idly stops after
// stall_limit evals.  The gate stands down for the rest of a pass once
// one of its verdicts was moving.  The bit set: stall rule 1,
// informative-batch rule 4; see solver_options.md for the measurements
// and the removed modes.
constexpr int kProbeValueGate = 5;
// Abort a pass once the effort since its last decision exceeds
// max(kProbeTailMin, kProbeTailFrac x effort spent up to that decision)
// (effort-secs).
constexpr double kProbeTailMin = 2.0;
// After this many CONSECUTIVE forced solves that hit the per-solve iteration
// cap (and have burnt at least kProbeCapoutSecs effort-secs), PAUSE the LP
// (propagation-only evals) for 8 evals; a retry that caps again doubles the
// pause, a converging retry resets it.  Probe time -39 %, outcomes unchanged.
constexpr int kProbeCapout = 3;
// Per-solve simplex iteration cap of EVERY probe LP (serial, parallel
// workers); the best of five measured values.
constexpr int kProbeIterLimit = 200;
// Work budget of the propagation-only sweep over ALL pairs that runs before
// any LP work (classic probing), in HighsDomain::getPropWork units,
// deterministic (~2-7 s of sweep at the 70-240 M units/s calibrated
// 2026-09-14).  Its per-eval cost is propagation, which the LP-tick effort
// meter does not see: neos-4722843-widden spent 111 s on 50k evals at 2 ms
// each for 162 fixings.  (A first cut used wall-clock seconds; that made the
// sweep's decision set load-dependent and was withdrawn.)  The sweep is also
// bounded by kPropsweepEvals (never binds) and the kPropsweepStall yield
// stall.
constexpr double kPropsweepWork = 5e8;
// Every pass sweeps (formerly switchable) and runs reduced-cost fixing
// from the duals of every new base optimum (the decided side's own solve),
// not only the root's; both are part of the measured probe configuration.
// Snapshot of the probe's remaining environment setting (diagnostics only),
// latched per process on first use.
struct ProbeEnvConfig {
  bool trace;          // BEERS_PROBE_TRACE: probe tracing/time-split diagnostics
  // max(10 x kProbeIterLimit, 1000): the per-solve iteration cap of the
  // engine route's base re-solve (rebase).  A capped-out re-solve keeps
  // its end state as the checkpoint and continues at the next LP-backed
  // eval, so its work accumulates instead of being redone from the old
  // checkpoint (with every re-solve capped the sides start from a state
  // hundreds of decisions behind, cap out too, and the fixings are lost).
  int rebase_cap;
  // Iteration bound of an idle re-solve of the value gate
  // (kProbeValueGate; 0: no pivot).
  int value_idle_it = 0;
};
const ProbeEnvConfig& probeEnv() {
  static const ProbeEnvConfig cfg = [] {
    ProbeEnvConfig c;
    c.trace = std::getenv("BEERS_PROBE_TRACE") != nullptr;
    c.rebase_cap = std::max(10 * kProbeIterLimit, 1000);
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
  } else if (solution_source == kSolutionSourceBilevelCompletion) {
    if (code) return "G";
    return "Completion";
  } else if (solution_source == kSolutionSourceBilevelPolish) {
    if (code) return "O";
    return "Polish";
  } else if (solution_source == kSolutionSourceBilevelPadm) {
    if (code) return "A";
    return "PADM";
  } else if (solution_source == kSolutionSourceBilevelLambdaOverlay) {
    if (code) return "D";
    return "Lambda overlay";
  } else if (solution_source == kSolutionSourceBilevelVertex) {
    if (code) return "W";
    return "Dual vertex search";
  } else if (solution_source == kSolutionSourceBilevelComplRins) {
    if (code) return "N";
    return "Complementarity RINS";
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
  } else if (solution_source == kSolutionSourceBilevelUser) {
    if (code) return std::string(1, user_source_letter_);
    return "User heuristic";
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
// from the pair's reference bound (see HighsComplementarityPair /
// HighsComplementarityRowPair).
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
    // bound (see HighsComplementarityPair); bound_val == 0 with lower side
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
    // HighsComplementarityRowPair): the primal-tight child must make the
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

void HighsMipSolverData::notePresolveRowScale(HighsInt orig_row,
                                              double scale) {
  const HighsInt num_orig_row = mipsolver.orig_model_->num_row_;
  if (orig_row < 0 || orig_row >= num_orig_row) return;
  if (orig_row_scale_.empty()) orig_row_scale_.assign(num_orig_row, 1.0);
  orig_row_scale_[orig_row] *= scale;
}

double HighsMipSolverData::presolvedRowScale(HighsInt row) const {
  if (orig_row_scale_.empty() || row < 0 ||
      row >= postSolveStack.getNumRowIndex())
    return 1.0;
  const HighsInt orow = postSolveStack.getOrigRowIndex(row);
  if (orow < 0 || orow >= (HighsInt)orig_row_scale_.size()) return 1.0;
  return std::fabs(orig_row_scale_[orow]);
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
  probeSideThreadNote("trySolution");
  if (int(solution.size()) != mipsolver.numCol()) return false;

  HighsCDouble obj = 0;

  for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
    if (solution[i] < mipsolver.model_->col_lower_[i] - feastol) return false;
    if (solution[i] > mipsolver.model_->col_upper_[i] + feastol) return false;
    if (mipsolver.isColInteger(i) && fractionality(solution[i]) > feastol)
      return false;

    obj += static_cast<HighsCDouble>(mipsolver.colCost(i)) * solution[i];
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
      cdouble_obj +=
          static_cast<HighsCDouble>(mipsolver.colCost(iCol)) * solution[iCol];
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
    // The host's simplex solver (the analytic centre never reaches one,
    // but every solver object of a run takes the run's)
    ipm.setOptionValue("bilevel_simplex_solver",
                       mipsolver.options_mip_->bilevel_simplex_solver);
    const std::vector<double>& sol = ipm.getSolution().col_value;
    // Don't use presolve - because this can lead to postsolve putting
    // integer variables onto bounds. This is not just a "less good"
    // AC. It can have implications leading to erroneous fixing of
    // variables and a suboptimal solution declared as optimal.
    ipm.setOptionValue("presolve", kHighsOffString);
    ipm.setOptionValue("solver", kIpxString);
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
    const HighsInt profiling_clock = kSubSolverIpxAc;
    if (mipsolver.profiling_) mipsolver.profiling_->start(profiling_clock);
    ipm.optimizeLp();
    if (mipsolver.profiling_) mipsolver.profiling_->stop(profiling_clock);
    if (ipm_logging) ipm.setOptionValue("output_flag", false);
    if (HighsInt(sol.size()) != mipsolver.numCol()) return;
    analyticCenterStatus = ipm.getModelStatus();
    // The model status only indicates that the LP is solved, which is
    // true for any feasible point since the costs are zero. Fixing
    // variables in finishAnalyticCenterComputation requires the point to
    // be centred, so only accept an optimal status if centring succeeded
    if (ipm.getInfo().centring_status != kCentringStatusSuccess)
      analyticCenterStatus = HighsModelStatus::kUnknown;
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
  // Disable fixings if presolve=off as it possible to produce valid analytic
  // centers close to a bound when adding sets of equalities and redundant
  // constraints
  if (analyticCenterStatus == HighsModelStatus::kOptimal &&
      mipsolver.options_mip_->presolve != kHighsOffString) {
    HighsInt nfixed = 0;
    HighsInt nintfixed = 0;
    for (HighsInt i = 0; i != mipsolver.numCol(); ++i) {
      double boundRange = mipsolver.mipdata_->getDomain().col_upper_[i] -
                          mipsolver.mipdata_->getDomain().col_lower_[i];
      if (boundRange == 0.0) continue;

      const double tolerance =
          (mipsolver.mipdata_->feastol / 10) * std::min(boundRange, 1.0);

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
  // The refinement, here and in the task below, stops at the time limit
  // (issue #127), the same wall-clock check as checkLimits; the clock is read
  // only when a limit is set.  A stopped detection counts as no symmetry.
  if (mipsolver.options_mip_->time_limit < kHighsInf) {
    const HighsMipSolver* mip = &mipsolver;
    symData->symDetection.setStopCheck([mip]() {
      return mip->timer_.read() >= mip->options_mip_->time_limit;
    });
  }
  detectSymmetries = symData->symDetection.initializeDetection();
  if (symData->symDetection.wasStopped())
    // the same separators as the lines of finishSymmetryDetection
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "\nSymmetry detection stopped at the time limit%s",
                 mipsolver.model_->bilevel_.from_bilevel_driver() ? "\n"
                                                                  : "\n\n");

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
  if (symData->symDetection.wasStopped()) {
    // run() stopped at the time limit and returned no symmetries
    detectSymmetries = false;
    symData.reset();
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "\nSymmetry detection stopped at the time limit%s",
                 mipsolver.model_->bilevel_.from_bilevel_driver() ? "\n"
                                                                  : "\n\n");
    return;
  }
  std::string symmetry_time =
      mipsolver.options_mip_->timeless_log
          ? ""
          : highsFormatToString(" %.1fs", symData->detectionTime);
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "\nSymmetry detection completed in%s\n", symmetry_time.c_str());

  // Upstream closes this block with a blank line because a tree display ROW
  // follows it.  In a bilevel run the next thing is the tree HEADER, which
  // opens with its own blank line -- so the block closes with a single
  // newline and the reader gets one separator, not two.
  const char* sym_tail =
      mipsolver.model_->bilevel_.from_bilevel_driver() ? "\n" : "\n\n";
  if (symmetries.numGenerators == 0) {
    detectSymmetries = false;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "No symmetry present%s", sym_tail);
  } else if (symmetries.orbitopes.size() == 0) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Found %d generator(s)%s", int(symmetries.numGenerators),
                 sym_tail);

  } else {
    if (symmetries.numPerms != 0) {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "Found %d generator(s) and %d full orbitope(s) acting on %d "
                   "columns%s",
                   int(symmetries.numPerms), int(symmetries.orbitopes.size()),
                   int(symmetries.columnToOrbitope.size()), sym_tail);
    } else {
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "Found %d full orbitope(s) acting on %d columns%s",
                   int(symmetries.orbitopes.size()),
                   int(symmetries.columnToOrbitope.size()), sym_tail);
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

// The option bilevel_reduced_cost_tightening is a bit mask: 1 = at the root
// (the root replay of global bound changes and the root probe's reduced-cost
// fixing), 2 = node-level tightening (local domain).  Default 3; 0 turns the
// feature off.
static bool complRedcostLog() {
  static const bool v = [] {
    const char* p = std::getenv("BEERS_COMPL_REDCOST_LOG");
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
    //  - it clearly cuts an already-finite bound.
    // Accepting weak flips too was measured: about 10 ms per node for no
    // pruning.  A newub below dom's current lower bound is applied as-is;
    // the domain flags the infeasibility.
    const bool decides = newub <= lb + feastol;
    const bool tightens =
        oldub >= kHighsInf
            ? decides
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
  if (!(mipsolver.options_mip_->bilevel_reduced_cost_tightening & 2))
    return 0;
  if (!lprelax.unscaledDualFeasible(lprelax.getStatus())) return 0;
  const HighsLpRelaxation::Solution sol = lprelax.getSolution();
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
  const HighsLpRelaxation::Solution sol = lprelax.getSolution();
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

// The root probe (option bilevel_root_probing) probes the column pairs (the
// column loop, its pre-sniff, its fallback and its share of the propagation
// sweep) and the row pins, LP-backed.  Its former bit mask selected subsets
// of these; they were parameterizations of the one feature and are gone.
// Passes run only while the tree is empty (the mid-search bits 3/4 and the
// background side-probe were removed 2026-09-29, measured neutral).
// (measurements: docs/compl_probe.md)

void HighsMipSolverData::complementarityProbeSeedLp(
    HighsLpRelaxation& lprelax) {
  if (!mipsolver.options_mip_->bilevel_root_probing) return;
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
  // Per-solve simplex iteration cap of the probe LP (a limited-out solve
  // returns no bound: kError -> z=-inf, no decision); kProbeIterLimit
  // replaces the historical 1000.
  complprobelp->setIterationLimit(kProbeIterLimit);
  if (probeEnv().trace)
    fprintf(stderr, "[probe] per-solve iteration limit %d\n",
            kProbeIterLimit);
  // A probe re-solve that limits out must return "no valid bound" (kError ->
  // z=-inf, no decision), NOT enter run()'s IPM / from-scratch-presolve
  // recovery: that recovery costs orders of magnitude more than the probe LP
  // and replaces the warm basis wholesale.
  complprobelp->setNoRecoveryResolve();
  // Its solves may run on the engine (the probe route), the first
  // one from the basis the copy inherited.
  complprobelp->setBeersLpProbeContext(true);
  // Cost perturbation stays ON for probe LPs -- it is LOAD-BEARING, not just
  // anti-cycling: the PERTURBED dual objective crossing the cutoff triggers
  // the objective-bound bailout (confirmed by the exact Lagrangian check).
  // (measurements: docs/compl_probe.md; the perturbation used to have an
  // off switch)
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe] seed complprobelp: lp_rows=%d model_rows=%d cuts_in_pool=%d "
            "cuts_in_lp=%d cuts_available(not-in-lp)=%d\n",
            (int)complprobelp->numRows(),
            (int)mipsolver.model_->num_row_, (int)getCutPool().getNumCuts(),
            (int)(getCutPool().getNumCuts() - getCutPool().getNumAvailableCuts()),
            (int)getCutPool().getNumAvailableCuts());
}

// Apply the root reduced-cost caps to `dom` under `cutoff`. Shared by the serial
// root probe (complementarityRootProbe) and the parallel pass's workers so they
// cascade identically (the caps are what make refutations appear -- without
// them the probe finds ~nothing). Reads only root snapshots, so it is safe to
// call from a worker thread.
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
  // Ascending |value| order.  The historical largest-first order put the
  // refuting pairs LAST on the xu / bmilplib / interKP families (half the
  // fixings only after 76-97 % of the pass effort).  Scan-order experiments
  // 1-11 were measured and dropped; their yield curves are in
  // docs/compl_probe.md.
  std::stable_sort(order.begin(), order.end(),
                   [&](size_t a, size_t b) { return prio(a) < prio(b); });
  return order;
}

// THE one complementarity probe pass, shared by the serial root probe and the
// parallel pass's workers. On CALLER-OWNED copies under `cutoff`: applies the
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
  const bool do_row_pairs = config.do_row_pairs;
  const std::vector<size_t>* const row_order = config.row_order;
  const double deadline = config.deadline;
  double* const improving_lb = outputs.improving_lb;
  std::vector<ProbeProof>* const proofs = outputs.proofs;
  std::vector<double>* const pair_minz = outputs.pair_minz;
  ProbeShare* const share = outputs.share;
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe-enter] %zu of %zu column pairs, %zu of %zu row pairs%s\n",
            order.size(), mipsolver.model_->bilevel_.pairs.size(),
            row_order ? row_order->size()
                      : mipsolver.model_->bilevel_.row_pairs.size(),
            mipsolver.model_->bilevel_.row_pairs.size(),
            share ? " (parallel worker)" : "");
  // Wall-clock stop for the pass (see the header comment): checked at the
  // same granularity as `cancel`, i.e. between forced-LP evaluations.  In a
  // sub-MIP that the asynchronous tree runs inline (a guessed-cutoff call),
  // the tree's stop flag ends the pass as well: the pass is where such a
  // call spends its root (on mod010 about 1.8 s of a call), and no limit
  // check of the sub-MIP runs inside it.  The main MIP has no stop flag.
  auto pastDeadline = [&]() {
    return (deadline < kHighsInf && mipsolver.timer_.read() >= deadline) ||
           (mipsolver.tree_stop &&
            mipsolver.tree_stop->load(std::memory_order_relaxed));
  };
  // Cap on harvested dual proofs per pass (memory bound for the bg queue;
  // each proof is one FBBT row on the main thread, so the cap is generous).
  constexpr size_t kProbeProofCap = 256;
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
  FILE* const census = probeCensusFile();
  static std::atomic<int> census_pass_seq{0};
  const int census_pass = census ? ++census_pass_seq : 0;
  const double census_pass_t0 = census ? mipsolver.timer_.read() : 0.0;
  size_t census_solves = 0;
  int64_t census_iters = 0;
  double census_lp_s = 0.0;
  double census_e0 = 0.0;  // effort() at the start of the solve being logged
  // Position of the solve in the pass (eval count, scan phase, loop
  // 0 column / 1 row, side 'A' / 'B') and the pass's LP effort so far.
  size_t census_ev = 0;
  int census_ph = 0, census_loop = -1;
  char census_side = '-';
  double census_pass_e0 = (census && lp) ? lp->effort() : 0.0;
  // One PROBELP line: kind, HighsLpRelaxation status, LP status, iterations,
  // wall, the bound it gave (z), refuted, dual proof harvested, engine
  // outcome (0 native, 1 engine, -1 declined, 2 routed but not shaped).
  // Sides continued from the previous capped state (beersLpProbeRestore).
  size_t chained_sides = 0;
  auto censusSolve = [&](HighsLpRelaxation* l, const char* kind,
                         HighsLpRelaxation::Status st, int64_t iters,
                         double secs, double z, bool proof) {
    if (!census) return;
    ++census_solves;
    census_iters += iters;
    census_lp_s += secs;
    std::fprintf(census,
                 "PROBELP pass=%d par=%d kind=%s st=%d lpst=%d it=%lld "
                 "ms=%.3f z=%.10g ref=%d proof=%d eng=%d dfeas=%d tk=%.0f "
                 "ev=%zu ph=%d loop=%d side=%c etot=%.0f chain=%d\n",
                 census_pass, share ? 1 : 0, kind, int(st),
                 int(l->currentLpStatus()), (long long)iters, 1e3 * secs, z,
                 int(z >= cutoff), int(proof), l->lastProbeEngineOutcome(),
                 int(l->unscaledDualFeasible(st)), l->effort() - census_e0,
                 census_ev, census_ph, census_loop, census_side,
                 l->effort() - census_pass_e0, int(l->lastProbeChained()));
  };
  if (use_lp) {
    lp->setObjectiveLimit(cutoff);
    const int64_t census_it0 = lp->getNumLpIterations();
    const auto census_t0 = std::chrono::steady_clock::now();
    census_e0 = lp->effort();
    HighsLpRelaxation::Status wst =
        lp->resolveLp(&dom);  // warm the LP against the capped base domain
    warm_status = wst;
    if (census)
      censusSolve(lp, "warm", wst, lp->getNumLpIterations() - census_it0,
                  std::chrono::duration<double>(
                      std::chrono::steady_clock::now() - census_t0)
                      .count(),
                  lp->unscaledDualFeasible(wst) ? lp->getObjective() : -kHighsInf,
                  false);
    // The probe route: the pass base becomes the engine checkpoint
    // every forced side starts from.
    lp->beersLpProbeResetCheckpoint();
    if (wst == HighsLpRelaxation::Status::kOptimal) lp->beersLpProbeCheckpoint();
    if (probeEnv().trace)
      fprintf(stderr,
              "[probe] warm: rows=%d st=%d dualfeas=%d obj=%.6g cutoff=%.6g\n",
              (int)lp->numRows(), (int)wst,
              (int)lp->unscaledDualFeasible(wst), lp->getObjective(), cutoff);
  }
  bool proved = false;
  size_t dbg_scanned = 0, dbg_prop = 0, dbg_lpref = 0;
  double dbg_minobj = kHighsInf, dbg_maxobj = -kHighsInf;
  // Futility-gate effort meter (used by futileAbort below). Deterministic by
  // default: elapsed effort is denominated in the probe LP's synthetic ticks
  // converted at det_ticks_per_sec(), so the abort point is a fixed amount of
  // WORK (BEERS_DETERMINISTIC=0 restores wall clock).  Default 30
  // effort-seconds, set by calibration 2026-08-06.
  // (calibration + neos futility analysis: docs/compl_probe.md)
  const double futility_secs = kProbeFutilitySecs;
  const bool futility_det = ::beers::core::det_effort();
  const double futility_effort0 =
      !use_lp ? 0.0
      : futility_det ? lp->effort()
                     : mipsolver.timer_.read();
  auto futilityElapsed = [&]() -> double {
    if (!use_lp) return 0.0;
    return futility_det ? (lp->effort() -
                           futility_effort0) /
                              ::beers::core::det_ticks_per_sec()
                        : mipsolver.timer_.read() - futility_effort0;
  };
  // Clock of the two effort gates (futility, dead tail): the meter above
  // minus the re-optimisation that applying PEER decisions forces on this
  // worker's LP.  The gates' thresholds were tuned on the serial pass, which
  // re-optimises only after its own decisions; a parallel worker also absorbs
  // every peer's, so on the raw meter its futile stretches cost several times
  // the serial effort and the gates fired mid-slice (xu1000, 4 workers: three
  // workers stopped after one decision each).  The first LP solve after a
  // drain that applied a peer decision is charged to the drain, not to the
  // gates.  A serial pass never drains, so there this is the meter itself.
  double gate_excluded_effort = 0.0;
  bool gate_drain_pending = false;
  auto gateElapsed = [&]() -> double {
    return futilityElapsed() - gate_excluded_effort;
  };
  // Pass-level wall split (BEERS_PROBE_TRACE): where the probe time actually
  // goes -- forced-domain propagation vs LP solves vs everything else.
  const bool trace_time = probeEnv().trace;
  double dbg_t_prop = 0.0, dbg_t_lp = 0.0;
  // Decomposition of the non-LP pass wall (measured 53% on xu800/xu1000):
  // force changeBound, backtrack+flushDomain, decision cascades.
  double dbg_t_chg = 0.0, dbg_t_back = 0.0, dbg_t_dec = 0.0;
  const double dbg_pass_t0 = trace_time ? mipsolver.timer_.read() : 0.0;
  size_t dbg_lp_solves = 0;
  int64_t dbg_it_total = 0, dbg_it_ref = 0;
  // Per-solve iteration counts, split by outcome, for the cap analysis; and
  // the pass position (evals, LP wall) of the last decision for the
  // dead-tail analysis.
  std::vector<int64_t> dbg_it_refuted, dbg_it_open;
  // Totals: iterations on the first solve after a drain that applied a peer
  // decision vs all others, and solves that hit the iteration cap.
  int64_t dbg_it_after_drain = 0, dbg_it_other = 0, dbg_n_after_drain = 0,
          dbg_n_capped = 0;
  bool dbg_drain_pending = false;
  size_t dbg_last_dec_eval = 0;
  double dbg_last_dec_lpwall = 0.0;
  // Yield curve: one point per own decision -- (evals so far, effort so far,
  // LP wall so far).  Printed downsampled at pass end ([probe-yield]); the
  // slope is fixings per effort-second, its flattening is where a pass
  // stops paying for itself, and two orderings on the same instance compare
  // as two curves over the same pairs.
  struct YieldPt {
    size_t eval;
    double effort, lpwall;
  };
  std::vector<YieldPt> dbg_yield;
  // Base objective bookkeeping and the per-eval LP-result scratch.
  double base_lb = (use_lp && lp->unscaledDualFeasible(warm_status))
                       ? lp->getObjective()
                       : -kHighsInf;
  bool last_eval_extra_changes = false;  // propagation tightened beyond the force
  double cur_base_obj = base_lb > -kHighsInf ? base_lb : complrootlpobj;
  bool last_ran_lp = false;              // the last evalSide actually solved the LP
  bool force_eval_prop = false;          // pre-sniff / prop sweep: propagate every eval
  bool in_presniff = false;              // pre-sniff in progress
  // The probe's own reduced-cost fixing belongs to the root part (bit 1) of
  // bilevel_reduced_cost_tightening: with 0 or 2 neither the root replay
  // nor this fixing runs.
  const bool redcost_on =
      use_lp && (mipsolver.options_mip_->bilevel_reduced_cost_tightening & 1);
  size_t redcost_fixes = 0, sweep_decisions = 0, sweep_evals = 0;
  int64_t last_lp_iters = 0;             // simplex iterations of that solve (0 if none)
  bool last_lp_genuine = false;          // see lpGenuineOptimal
  auto lpGenuineOptimal = [&](HighsLpRelaxation::Status st) -> bool {
    if (st != HighsLpRelaxation::Status::kOptimal) return false;
    LpSolveResult info;
    return lp->currentSolveState(info) &&
           info.max_primal_infeasibility <= feastol &&
           info.max_dual_infeasibility <= feastol;
  };
  const bool warm_genuine = use_lp && lpGenuineOptimal(warm_status);
  HighsLpRelaxation::Status last_lp_status = HighsLpRelaxation::Status::kNotSet;
  // --- Effort-aware dead-tail abort (kProbeTailMin / kProbeTailFrac, experiment
  // 2026-09-11).  The yield-stall counts MISSES and is blind to what a miss
  // costs: on nw04-0.100000 the 4 fixings land in the first ~20 evals and
  // the 320-miss floor then burns 29 s of 90 ms solves.  This bounds the
  // effort since the last decision (own or peer) by
  // max(_MIN, _FRAC x effort spent up to that decision) in the same
  // deterministic effort units as the futility gate.
  const double tail_min = kProbeTailMin;
  const double tail_frac = kProbeTailFrac;
  const bool tail_on = tail_min > 0.0 && use_lp && config.effort_gates;
  bool tail_seen = false;
  double tail_last_dec = 0.0;
  // Per-loop datum: the allowance is _FRAC x the effort THIS loop spent up
  // to its last decision (the row loop starts a fresh window at its entry
  // rather than inheriting the column loop's total, dead tail included).
  double tail_loop_start = 0.0;
  // --- Cap-out fallback (kProbeCapout, experiment 2026-09-11).  On
  // co-100_0_100 (26k rows, 3.0M nz) EVERY forced solve ground to the
  // 1000-iteration cap: 51 solves, ~2 s each, 100 s of a 120 s run, z=-inf
  // throughout, while all 50 decisions came from propagation.  A limited-out
  // solve carries no information, so once k consecutive solves cap out the
  // LP is switched off and the pass continues propagation-only.  (A first
  // cut additionally required that no solve in the pass had returned a
  // bound; co-100's no-op sides return the base objective in 0 iterations,
  // which disarmed it.)  Sound: the LP is an information source
  // only; dropping it forgoes bounds, never emits a wrong one.
  // Permanent switch-off was measured too blunt: nw04-0.100000 caps out on
  // its first (largest-value) pairs and then loses its 4 LP refutations, so
  // the LP is PAUSED instead -- k consecutive cap-outs skip the LP for the
  // next `capout_pause` evals, a capping retry doubles the pause, a
  // converging solve resets it.  co-100 keeps ~all of the gain (retries are
  // exponentially sparse).  nw04 still loses its 4 fixings under every
  // variant tried (its refuting pairs sit right behind the capping ones and
  // every retry lands on another capping pair); see the doc.
  const int capout_k = kProbeCapout;
  int capout_run = 0;
  bool lp_off = false;
  size_t capout_pause = 8, capout_resume_at = 0;
  size_t capout_pauses = 0, capout_miss_repauses = 0;
  const double capout_secs = kProbeCapoutSecs;
  double capout_run_effort0 = 0.0;  // effort at the start of the current run
  // The LP holds un-flushed state (the last eval's force, or a decision's
  // bound change) that must reach it before its next solve; only while this
  // is false may a paused eval drop its change lists instead of flushing.
  bool lp_dirty = false;
  // Evaluate one forced side on the base domain and return a VALID lower bound
  // on the objective over {improving solutions with this side forced}: +inf if
  // the side is refuted (propagation-infeasible, LP-infeasible, or a
  // dual-feasible LP bound >= cutoff), the LP objective when dual-feasible and
  // below the cutoff, or -inf when no valid bound is available (LP not
  // dual-feasible / propagation-only mode). Leaves `dom` unchanged -- the force
  // is backtracked. A returned bound >= cutoff means the side is refuted.
  // Rebase (the route's restore policy): decided sides since
  // the engine checkpoint of the pass base; the next LP-backed eval first
  // re-solves the base (from the checkpoint) and checkpoints it again, so
  // forced sides do not replay a growing list of decisions.  The re-solve's effort is kept off the gate
  // clock (it is checkpoint upkeep, not a probe).
  const bool rebase_mode = use_lp && lp->beersLpProbeEnabled();
  // Cap-out miss run (rebase mode only,
  // native passes unchanged): the cap-out run is a run of MISSES, not of
  // consecutive cap-outs.  A forced side that converges without refuting
  // neither ends the run nor (as a retry) lifts the pause -- it re-pauses at
  // the same length; only an LP refutation resets both.  Native's chained
  // sides start from the previous capped state, so after the first cap-out
  // its retries cap again and the pause doubles to the end of the loop; the
  // engine restores every side from the base checkpoint, its sides
  // alternate converged misses and cap-outs, and the consecutive-cap-out
  // run never reached the effort floor, so the pass ran long without a
  // decision.
  const bool capout_missrun = rebase_mode;
  size_t dec_since_ckpt = 0;
  // a base re-solve that hit its cap; its end state is the checkpoint
  // and the next LP-backed eval continues it (see ProbeEnvConfig::rebase_cap).
  bool rebase_open = false;
  const int rebase_cap = probeEnv().rebase_cap;
  // Consecutive base re-solves that hit rebase_cap.  At
  // kRebaseCapoutStop the base of this pass is out of the re-solve's reach
  // (native solves no base at all): the re-solves stop for the rest of
  // the pass and the sides restore the last (carried) checkpoint.  A
  // continuation that converges resets the count.
  int rebase_capouts = 0;
  constexpr int kRebaseCapoutStop = 2;
  // Decision-value gate (kProbeValueGate): verdict of the
  // base re-solves since the loops last consumed one (-1 none, 0 idle, 1
  // moved the base), and the tail clock's last decision that moved it.
  const int value_gate = rebase_mode ? kProbeValueGate : 0;
  int rebase_verdict = -1;
  // Informative-batch rule (value_gate bit 4): a batch is idle only if, besides leaving the
  // base LP where it was, its decisions added no bound change through
  // propagation (batch_cascade) and every one of them was an LP refutation
  // (batch_nonlp: a propagation refutation is information by itself).
  // The decision cascade propagates every kProbeDecPropBatch decisions, so
  // the cascade of a decision is known only once that group of decisions
  // has been propagated: the verdict is withheld (its refutations stay
  // pending) until the first base re-solve after the group closes, and
  // judges the whole group (group_lp_idle: every re-solve in it was idle).
  // dec_cascade: the pass total (census).
  const int dec_prop = kProbeDecPropBatch;  // see applyDecision
  int dec_since_prop = 0;
  size_t dec_cascade = 0, batch_cascade = 0, value_cascade_batches = 0;
  size_t value_disarmed = 0;  // idle groups judged moving after a moving one
  bool batch_nonlp = false, group_lp_idle = true;
  size_t value_idle_batches = 0, value_eff_batches = 0;
  // Trace: sides the gate aborted at a verdict, and the largest miss count
  // a side reached only because idle refutations counted as misses (its
  // margin to stall_limit; 0 = the gate never held a count up).
  size_t value_aborts = 0, value_max_run = 0;
  // Objective of the base the checkpoint holds (warm solve, base re-solve,
  // last Optimal re-solve): an idle re-solve must also leave it unchanged.
  double value_base_z = base_lb;
  auto evalSide = [&](const HighsDomainChange& force,
                      bool lp_allowed = true) -> double {
    ++dbg_scanned;
    if (census) {
      census_ev = dbg_scanned;
    }
    if (rebase_mode && (dec_since_ckpt > 0 || rebase_open) && lp_allowed &&
        rebase_capouts < kRebaseCapoutStop &&
        !in_presniff && !(lp_off && dbg_scanned < capout_resume_at) &&
        !dom.infeasible() && lp->beersLpProbeHasCheckpoint()) {
      dec_since_ckpt = 0;
      const double e0 = futilityElapsed();
      const int64_t rebase_it0 = lp->getNumLpIterations();
      const int64_t census_it0 = rebase_it0;
      const auto census_t0 = std::chrono::steady_clock::now();
      census_e0 = lp->effort();
      lp->beersLpProbeRestore();
      const HighsInt pass_cap = lp->iterationLimit();
      lp->setIterationLimit(std::max<HighsInt>(rebase_cap, pass_cap));
      const HighsLpRelaxation::Status st = lp->resolveLp(&dom);
      lp->setIterationLimit(pass_cap);
      lp_dirty = false;
      if (census)
        censusSolve(lp, "rebase", st, lp->getNumLpIterations() - census_it0,
                    std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - census_t0)
                        .count(),
                    lp->unscaledDualFeasible(st) ? lp->getObjective()
                                                 : -kHighsInf,
                    false);
      gate_excluded_effort += futilityElapsed() - e0;
      rebase_open = false;
      if (value_gate) {
        const double z = lp->getObjective();
        const bool lp_idle =
            st == HighsLpRelaxation::Status::kOptimal &&
            lp->getNumLpIterations() - rebase_it0 <=
                (int64_t)probeEnv().value_idle_it &&
            std::fabs(z - value_base_z) <=
                1e-9 * std::max(1.0, std::fabs(z));
        bool idle = lp_idle, verdict = true;
        if (value_gate & 4) {
          group_lp_idle = group_lp_idle && lp_idle;
          verdict = dec_since_prop == 0;  // the group's cascade is known
          if (verdict) {
            const bool informative = batch_cascade > 0 || batch_nonlp;
            if (group_lp_idle && informative) ++value_cascade_batches;
            idle = group_lp_idle && !informative;
            // Once a batch of this pass has moved the base, the pass's
            // decisions are not worthless as a whole: the gate stands down.
            if (idle && value_eff_batches > 0) {
              idle = false;
              ++value_disarmed;
            }
            group_lp_idle = true;
            batch_cascade = 0;
            batch_nonlp = false;
          }
        }
        if (st == HighsLpRelaxation::Status::kOptimal) value_base_z = z;
        if (verdict) {
          rebase_verdict = std::max(rebase_verdict, idle ? 0 : 1);
          ++(idle ? value_idle_batches : value_eff_batches);
        }
      }
      if (st == HighsLpRelaxation::Status::kOptimal) {
        rebase_capouts = 0;
        lp->beersLpProbeCheckpoint();
      } else if (lp->currentLpStatus() == LpStatus::kIterationLimit) {
        ++rebase_capouts;
        // Keep the progress: the capped state becomes the checkpoint (any
        // basis is a valid warm start; bounds come from the domain) and
        // the re-solve resumes from it next time.
        rebase_open = lp->beersLpProbeCheckpoint();
      }
    }
    // Per-eval propagation of the force is adaptive (the former always/never
    // settings are gone).  Skipping is VALID: the LP solves a weaker
    // relaxation, so z can only be weaker -- fewer decisions at worst, never
    // a wrong one.  Adaptive propagates for a warm-up window and drops it if
    // it refuted nothing. (measurements: docs/compl_probe.md)
    const bool eval_prop =
        force_eval_prop || dbg_scanned <= 50 || dbg_prop > 0;
    const size_t stack0 = dom.getDomainChangeStack().size();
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
    bool ran_lp = false;
    const bool lp_ok = lp_allowed;
    // The force is one stack entry; anything beyond it is propagation.
    last_eval_extra_changes = dom.getDomainChangeStack().size() > stack0 + 1;
    if (dom.infeasible()) {
      ++dbg_prop;
      z = kHighsInf;
    } else if (use_lp && lp_ok && lp_off && dbg_scanned < capout_resume_at) {
      z = -kHighsInf;  // LP paused after consecutive cap-outs
    } else if (use_lp && lp_ok) {
      ran_lp = true;
      const double lp_t0 = trace_time ? mipsolver.timer_.read() : 0.0;
      const int64_t dbg_it0 = trace_time ? lp->getNumLpIterations() : 0;
      const double capout_e0 = capout_k > 0 ? futilityElapsed() : 0.0;
      const int64_t it_before = lp->getNumLpIterations();
      const double gate_e0 = gate_drain_pending ? futilityElapsed() : 0.0;
      const auto census_t0 = census ? std::chrono::steady_clock::now()
                                    : std::chrono::steady_clock::time_point();
      if (census) census_e0 = lp->effort();
      lp->beersLpProbeRestore(&dom);
      if (lp->lastProbeChained()) ++chained_sides;
      HighsLpRelaxation::Status st = lp->resolveLp(&dom);
      lp->beersLpProbeAfterSolve(st);
      const double census_secs =
          census ? std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - census_t0)
                       .count()
                 : 0.0;
      const size_t census_proofs0 = proofs ? proofs->size() : 0;
      if (gate_drain_pending) {
        gate_excluded_effort += futilityElapsed() - gate_e0;
        gate_drain_pending = false;
      }
      last_lp_iters = lp->getNumLpIterations() - it_before;
      last_lp_status = st;
      last_lp_genuine = lpGenuineOptimal(st);
      lp_dirty = true;  // the force is in the LP until the next flush
      if (capout_k > 0) {
        const bool capped =
            st == HighsLpRelaxation::Status::kError &&
            lp->currentLpStatus() == LpStatus::kIterationLimit;
        const bool lp_refuted =
            st == HighsLpRelaxation::Status::kInfeasible ||
            (lp->unscaledDualFeasible(st) && lp->getObjective() >= cutoff);
        if (capped) {
          // A retry that caps again (lp_off still set) doubles the pause.
          const bool retry_failed = lp_off;
          if (capout_run == 0) capout_run_effort0 = capout_e0;
          ++capout_run;
          const double run_effort = futilityElapsed() - capout_run_effort0;
          if (retry_failed ||
              (capout_run >= capout_k && run_effort >= capout_secs)) {
            if (retry_failed) capout_pause = std::min<size_t>(capout_pause * 2, 1u << 16);
            lp_off = true;
            capout_resume_at = dbg_scanned + capout_pause;
            ++capout_pauses;
            if (probeEnv().trace && capout_pauses <= 8)
              fprintf(stderr,
                      "[probe-capout] LP paused for %zu evals after %s "
                      "(%zu evals, %zu decisions)\n",
                      capout_pause, retry_failed ? "a capping retry" : "consecutive cap-outs",
                      dbg_scanned, out.size());
          }
        } else if (!lp_refuted && last_lp_iters <= 1 &&
                   lp->lastProbeEngineOutcome() == 1) {
          // An engine side restored from the pass-base checkpoint
          // that needed no pivot (a no-op force) is neither a cap-out nor a
          // converging solve.  Native's warm chain starts such a side from
          // the previous capped state and caps again; counting the no-op as
          // convergence disarms the pause.  One pivot is the same no-op --
          // the forced basic column leaves and the rest of the checkpoint
          // basis stays optimal.  A side the LP refutes is no no-op, however
          // few pivots it took: the refutation is tested first and resets
          // the run and the pause below (issue #170).
        } else if (capout_missrun && capout_run > 0 && !lp_refuted) {
          // The cap-out miss run (capout_missrun): a converged miss keeps
          // the run (and its effort) going; as a retry it pauses again.
          if (lp_off) {
            capout_resume_at = dbg_scanned + capout_pause;
            ++capout_pauses;
            ++capout_miss_repauses;
            if (probeEnv().trace && capout_miss_repauses <= 4)
              fprintf(stderr,
                      "[probe-capout] LP paused again for %zu evals after a "
                      "converged miss (%zu evals, %zu decisions)\n",
                      capout_pause, dbg_scanned, out.size());
          }
        } else {
          capout_run = 0;
          if (lp_off) {
            lp_off = false;  // retry converged: LP back on, pause reset
            capout_pause = 8;
          }
        }
      }
      if (trace_time) dbg_t_lp += mipsolver.timer_.read() - lp_t0;
      if (trace_time) {
        const int64_t dit = lp->getNumLpIterations() - dbg_it0;
        ++dbg_lp_solves;
        dbg_it_total += dit;
        const double o_now = lp->getObjective();
        const bool refuted_now =
            st == HighsLpRelaxation::Status::kInfeasible ||
            (lp->unscaledDualFeasible(st) && o_now >= cutoff);
        if (refuted_now) dbg_it_ref += dit;
        (refuted_now ? dbg_it_refuted : dbg_it_open).push_back(dit);
        if (dbg_drain_pending) { dbg_it_after_drain += dit; ++dbg_n_after_drain; dbg_drain_pending = false; }
        else dbg_it_other += dit;
        if (st == HighsLpRelaxation::Status::kError &&
            lp->currentLpStatus() == LpStatus::kIterationLimit)
          ++dbg_n_capped;
      }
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
      if (census)
        censusSolve(lp,
                    in_presniff ? "sniff"
                    : force.isRow
                        ? (force.boundtype == HighsBoundType::kUpper ? "rowU"
                                                                      : "rowL")
                        : (force.boundtype == HighsBoundType::kUpper ? "colU"
                                                                      : "colL"),
                    st, last_lp_iters, census_secs, z,
                    proofs && proofs->size() > census_proofs0);
    } else {
      // LP skipped: aborted direction, or unavailable.  No valid lower bound
      // either way.
      z = -kHighsInf;
    }
    {
      const double tb0 = trace_time ? mipsolver.timer_.read() : 0.0;
      dom.backtrack();
      // While the LP is paused (cap-out fallback) its next solve is many
      // evals away, so the per-eval changeColsBounds round trip (measured
      // 48 % of a propagation-only pass on co-100) can be skipped -- but ONLY
      // when the LP is clean, i.e. holds exactly the base bounds.  With
      // un-flushed state (the last solved eval's force, a decision, a peer
      // drain) the lists are either flushed now or kept for the next flush,
      // never dropped: the first cut cleared them unconditionally, so every
      // retry solved a wrongly restricted LP, and a stall-aborted side
      // (lp_allowed == false) could drop a decision's bound for good.
      const bool lp_paused = lp_off && dbg_scanned < capout_resume_at;
      if (use_lp && lp_allowed && (!lp_paused || lp_dirty)) {
        lp->flushDomain(dom);
        lp_dirty = false;
      } else if (use_lp && lp_paused && !lp_dirty) {
        dom.clearChangedCols();
        dom.clearChangedRows();
      }
      if (trace_time) dbg_t_back += mipsolver.timer_.read() - tb0;
    }
    last_ran_lp = ran_lp;
    if (!ran_lp) last_lp_iters = 0;
    return z;
  };
  // Apply a decided side globally (record it + cascade its propagation). Sets
  // `proved` if the decision makes the domain infeasible (root closure).
  // Decision-cascade propagation runs every kProbeDecPropBatch-th decision
  // (8).  Skipping is VALID
  // (the LP still gets the fixing itself via flushDomain; a weaker domain
  // only weakens later z bounds -- fewer decisions at worst, never wrong
  // ones), it only risks thinning the cascade.
  // (measurements: docs/compl_probe.md)
  auto applyDecision = [&](const HighsDomainChange& side) {
    const double td0 = trace_time ? mipsolver.timer_.read() : 0.0;
    // Futility-budget calibration datum: where the first fixing lands.
    if (out.empty() && probeEnv().trace)
      fprintf(stderr,
              "[probe] first decision after %zu evals / %.2f effort-secs\n",
              dbg_scanned, futilityElapsed());
    out.push_back(side);
    ++dec_since_ckpt;
    if (trace_time) {
      dbg_last_dec_eval = dbg_scanned;
      dbg_last_dec_lpwall = dbg_t_lp;
      dbg_yield.push_back({dbg_scanned, futilityElapsed(), dbg_t_lp});
    }
    if (tail_on) {
      tail_seen = true;
      tail_last_dec = gateElapsed();
    }
    // Parallel root pass: publish to the cross-worker bus (peers drain at
    // their pair boundaries; our own push comes back and is skipped by the
    // already-tight guard).
    if (share) {
      std::lock_guard<std::mutex> lk(share->m);
      share->decisions.push_back(side);
    }
    const size_t dec_stack0 = dom.getDomainChangeStack().size();
    dom.changeBound(side, HighsDomain::Reason::unspecified());
    lp_dirty = true;
    if (!dom.infeasible() && dec_prop > 0 && ++dec_since_prop >= dec_prop) {
      dec_since_prop = 0;
      dom.propagate();
    }
    if (dom.infeasible()) proved = true;
    // Bound changes the decisions' cascades added beyond the
    // decisions themselves.
    {
      const size_t grown = dom.getDomainChangeStack().size() - dec_stack0;
      const size_t extra = grown > 0 ? grown - 1 : 0;
      dec_cascade += extra;
      batch_cascade += extra;
    }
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
      if (tail_on) {
        tail_seen = true;
        tail_last_dec = gateElapsed();
      }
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
      lp_dirty = true;
      ++dec_since_ckpt;
      dbg_drain_pending = true;
      gate_drain_pending = true;
      if (!dom.infeasible() && dec_prop > 0 && ++dec_since_prop >= dec_prop) {
        dec_since_prop = 0;
        dom.propagate();
      }
    }
    if (dom.infeasible()) {
      proved = true;
      share->proved.store(true, std::memory_order_relaxed);
    }
  };
  // Per-side explore-then-commit (always on): each
  // forced side -- A (dual lambda=0) and B (primal s=0/row active) -- runs an
  // INDEPENDENT yield-stall armed from the FIRST probe; stall_limit
  // consecutive misses aborts that side (fall back to propagation-only), a
  // refutation revives it, both sides aborted breaks the loop.  Skipping only
  // ever forgoes a valid fixing (larger tree), never emits a wrong one, so
  // correctness holds regardless of stall_limit.
  size_t missA_c = 0, missB_c = 0;      // column-loop per-side consecutive misses
  bool abortA_c = false, abortB_c = false;
  // Stall rule (value_gate bit 1): `shadow` counts the side's misses as if its
  // refutations still awaiting a re-solve verdict were misses; an idle
  // verdict makes it the side's miss count, a moving one resets it.
  struct IdleShadow {
    size_t shadow = 0;
    bool pend = false;
    size_t raw = 0;  // trace: the miss count without the gate
  };
  IdleShadow shA_c, shB_c;
  auto updateSide = [&](bool refuted, bool did_lp, size_t& miss, bool& aborted,
                        IdleShadow& sh) {
    if (refuted) {
      miss = 0;
      aborted = false;
      sh.raw = 0;
      if (value_gate & 1) {
        if (did_lp) ++sh.shadow;
        sh.pend = true;
      }
    } else if (did_lp) {
      ++sh.shadow;
      ++sh.raw;
      if (++miss >= stall_limit) aborted = true;
      if (miss > sh.raw) value_max_run = std::max(value_max_run, miss);
    }
  };
  auto consumeVerdict = [&](size_t& missA, bool& abortA, IdleShadow& shA,
                            size_t& missB, bool& abortB, IdleShadow& shB) {
    if (!(value_gate & 1) || rebase_verdict < 0) return;
    for (int k = 0; k < 2; ++k) {
      size_t& miss = k ? missB : missA;
      bool& aborted = k ? abortB : abortA;
      IdleShadow& sh = k ? shB : shA;
      if (!sh.pend) continue;
      sh.pend = false;
      if (rebase_verdict == 0) {
        miss = sh.shadow;
        if (miss > sh.raw) value_max_run = std::max(value_max_run, miss);
        if (miss >= stall_limit && !aborted) {
          aborted = true;
          ++value_aborts;
        }
      } else {
        sh.shadow = miss;
      }
    }
    rebase_verdict = -1;
  };
  // Futility gate (kProbeFutilitySecs = 30 effort-seconds): abort a pass
  // that has produced NO decision anywhere -- own, peer, or closure -- after
  // this much effort; once a pass finds any fixing the gate is off (dry-up
  // after productivity is the per-side stall's job).  Like the per-side
  // stall aborts above, stopping only ever forgoes potential fixings, never
  // emits a wrong one.  WALL-based on purpose: objective-quality signals are
  // family-dependent dead ends.
  // (dead-end catalog + measurements: docs/compl_probe.md)
  auto futileAbort = [&](bool report) -> bool {
    if (futility_secs <= 0.0 || !use_lp || !config.effort_gates) return false;
    if (!out.empty() || seen_peer_decision || proved) return false;
    if (gateElapsed() < futility_secs) return false;
    if (report && probeEnv().trace)
      fprintf(stderr,
              "[probe-futility] abort: no decisions after %zu evals / %.1f "
              "effort-secs (%s; max forced obj %.6g, cutoff %.6g)\n",
              dbg_scanned, gateElapsed(),
              futility_det ? "ticks" : "wall", dbg_maxobj, cutoff);
    return true;
  };
  auto tailAbort = [&](bool report) -> bool {
    if (!tail_on || !tail_seen) return false;
    const double e = gateElapsed();
    const double allow =
        std::max(tail_min, tail_frac * (tail_last_dec - tail_loop_start));
    if (e - tail_last_dec < allow) return false;
    if (report && probeEnv().trace)
      fprintf(stderr,
              "[probe-tail] abort: %.2f effort-secs since the last decision "
              "(at %.2f, loop start %.2f), allowance %.2f, %zu evals, "
              "%zu decisions\n",
              e - tail_last_dec, tail_last_dec, tail_loop_start, allow,
              dbg_scanned, out.size());
    return true;
  };
  // The gates as the loops apply them.  Serial pass: stop when this pass's
  // gate trips.  Parallel worker: stop once every worker is idle in this loop
  // (ProbeShare::gate_idle), latched so a worker moving on to its next loop
  // cannot un-trip the count under the others.
  int gate_inv[2] = {-1, -1};  // invocation number of each loop kind
  int gate_kind = -1;          // loop kind this worker is in, -1 = none
  bool gate_idle_self = false;
  auto gateSlot = [&]() {
    return std::min(gate_inv[gate_kind], ProbeShare::kGateSlots - 1);
  };
  auto gatesStop = [&]() -> bool {
    const bool fut = futileAbort(false);
    const bool tripped = fut || tailAbort(false);
    if (!share || gate_kind < 0) {
      if (tripped) fut ? futileAbort(true) : tailAbort(true);
      return tripped;
    }
    std::atomic<int>& idle = share->gate_idle[gate_kind][gateSlot()];
    std::atomic<bool>& stop = share->gate_stop[gate_kind][gateSlot()];
    if (tripped != gate_idle_self) {
      idle.fetch_add(tripped ? 1 : -1, std::memory_order_acq_rel);
      gate_idle_self = tripped;
    }
    if (tripped && idle.load(std::memory_order_acquire) >= share->num_workers)
      stop.store(true, std::memory_order_release);
    if (!stop.load(std::memory_order_acquire)) return false;
    if (tripped)
      fut ? futileAbort(true) : tailAbort(true);
    else if (probeEnv().trace)
      fprintf(stderr, "[probe-gates] %s loop stopped: every worker idle\n",
              gate_kind == 0 ? "column" : "row");
    return true;
  };
  // Entry / exit of one loop; a worker past a loop stays idle in it for good.
  auto gateEnter = [&](int kind) {
    gate_kind = kind;
    ++gate_inv[kind];
    gate_idle_self = false;
  };
  auto gateLeave = [&]() {
    if (gate_kind < 0) return;
    if (share && !gate_idle_self)
      share->gate_idle[gate_kind][gateSlot()].fetch_add(
          1, std::memory_order_acq_rel);
    gate_kind = -1;
  };
  struct GateLoopScope {
    std::function<void()> leave;
    ~GateLoopScope() { leave(); }
  };
  // A worker that leaves the pass is idle in every loop it has not reached.
  struct GatePassScope {
    ProbeShare* share;
    const int* inv;
    ~GatePassScope() {
      if (!share) return;
      for (int k = 0; k < 2; ++k)
        for (int sl = inv[k] + 1; sl < ProbeShare::kGateSlots; ++sl)
          share->gate_idle[k][sl].fetch_add(1, std::memory_order_acq_rel);
    }
  } gate_pass_scope{share, gate_inv};
  // Witness bookkeeping shared by the column and row loops.  Side A's
  // optimal solution is stashed only when side B will actually solve the LP
  // (otherwise the LP still holds A's solution when the pair is decided).
  std::vector<double> stashA_col, stashA_row, stashA_cdual, stashA_rdual;
  std::vector<LpBasisStatus> stashA_cstat, stashA_rstat;
  double stashA_obj = -kHighsInf;
  bool stashA_genuine = false;
  bool ranA = false, ranB = false, exactA = false, exactB = false;
  int64_t itersA = 0, itersB = 0;
  const bool stash_on = redcost_on;
  auto afterSideA = [&](double zA, bool doB) {
    ranA = last_ran_lp;
    itersA = last_lp_iters;
    exactA = !last_eval_extra_changes;
    stashA_genuine = false;
    if (!stash_on || !ranA || !(zA < cutoff) || !doB) return;
    stashA_genuine = last_lp_genuine;
    if (!stashA_genuine) return;
    stashA_obj = lp->getObjective();
    stashA_col = lp->getSolution().col_value;
    stashA_row = lp->getSolution().row_value;
    if (redcost_on) {
      stashA_cdual = lp->getSolution().col_dual;
      stashA_rdual = lp->getSolution().row_dual;
      lp->getBasisStatuses(stashA_cstat, stashA_rstat);
    }
  };
  auto afterSideB = [&]() {
    ranB = last_ran_lp;
    itersB = last_lp_iters;
    exactB = !last_eval_extra_changes;
  };
  // --- Option 1: reduced-cost fixing from a genuine optimum of the current
  // base (duals + basis statuses + objective z*).  For an open pair, forcing
  // a nonbasic column away from its bound by distance t costs at least
  // |d| x t, so z* + |d| x t >= cutoff refutes that side without an LP.
  // Valid for any restriction of the LP the duals came from -- the forced
  // LPs are restrictions of it.
  const bool allow_row_pins_rc =
      do_row_pairs &&
      (num_nodes == num_nodes_before_run || config.count_only);
  auto redcostFix = [&](const std::vector<LpBasisStatus>& cst,
                        const std::vector<double>& cval,
                        const std::vector<double>& cdual,
                        const std::vector<LpBasisStatus>& rst,
                        const std::vector<double>& rval,
                        const std::vector<double>& rdual, double zstar) {
    if (!redcost_on || proved || dom.infeasible()) return;
    if (!(zstar > -kHighsInf) || (HighsInt)cst.size() < num_col ||
        (HighsInt)cval.size() < num_col || (HighsInt)cdual.size() < num_col)
      return;
    const double need = cutoff - zstar;
    if (!(need > 0)) return;
    const double margin = 1e-9 * std::max(1.0, std::fabs(cutoff));
    auto sideCost = [&](HighsInt j, bool move_up, double target) -> double {
      // cost of moving nonbasic column j from its bound to `target`
      if (move_up && cst[j] == LpBasisStatus::kLower)
        return std::fabs(cdual[j]) * std::max(0.0, target - cval[j]);
      if (!move_up && cst[j] == LpBasisStatus::kUpper)
        return std::fabs(cdual[j]) * std::max(0.0, cval[j] - target);
      return 0.0;
    };
    for (size_t i = 0; i < pairs.size() && !proved && !dom.infeasible(); ++i) {
      const HighsInt sc = pairs[i].first, lam = pairs[i].second;
      if (sc < 0 || sc >= num_col || lam < 0 || lam >= num_col) continue;
      const double bv = pairs[i].bound_val;
      const bool s_pinned = pairs[i].at_upper ? dom.col_lower_[sc] >= bv - feastol
                                              : dom.col_upper_[sc] <= bv + feastol;
      if (s_pinned || dom.col_upper_[lam] <= feastol) continue;
      const double cA = sideCost(lam, /*move_up=*/false, 0.0);       // lambda -> 0
      const double cB = sideCost(sc, pairs[i].at_upper, bv);          // s -> bound
      const bool rA = cA >= need + margin, rB = cB >= need + margin;
      if (rA && rB) { proved = true; break; }
      const HighsDomainChange s_pin{bv, sc, pairs[i].at_upper ? HighsBoundType::kLower
                                                              : HighsBoundType::kUpper};
      if (rA) { applyDecision(s_pin); ++redcost_fixes; }
      else if (rB) { applyDecision({0.0, lam, HighsBoundType::kUpper}); ++redcost_fixes; }
    }
    if (!allow_row_pins_rc) return;
    const HighsInt nrow = (HighsInt)dom.row_upper_.size();
    if ((HighsInt)rst.size() < nrow || (HighsInt)rval.size() < nrow ||
        (HighsInt)rdual.size() < nrow)
      return;
    for (size_t i = 0; i < row_pairs.size() && !proved && !dom.infeasible(); ++i) {
      const HighsInt row = row_pairs[i].first, lam = row_pairs[i].second;
      if (lam < 0 || lam >= num_col || row < 0 || row >= nrow) continue;
      if (dom.col_upper_[lam] <= feastol) continue;
      const double bv = row_pairs[i].bound_val;
      if (row_pairs[i].at_upper ? dom.row_lower_[row] >= bv - feastol
                                : dom.row_upper_[row] <= bv + feastol)
        continue;
      const double cA = sideCost(lam, false, 0.0);
      double cB = 0.0;
      if (row_pairs[i].at_upper && rst[row] == LpBasisStatus::kLower)
        cB = std::fabs(rdual[row]) * std::max(0.0, bv - rval[row]);
      else if (!row_pairs[i].at_upper && rst[row] == LpBasisStatus::kUpper)
        cB = std::fabs(rdual[row]) * std::max(0.0, rval[row] - bv);
      const bool rA = cA >= need + margin, rB = cB >= need + margin;
      if (rA && rB) { proved = true; break; }
      const HighsDomainChange pin =
          row_pairs[i].at_upper ? HighsDomainChange{bv, row, HighsBoundType::kLower, true}
                                : HighsDomainChange{bv, row, HighsBoundType::kUpper, true};
      if (rA) { applyDecision(pin); ++redcost_fixes; }
      else if (rB) { applyDecision({0.0, lam, HighsBoundType::kUpper}); ++redcost_fixes; }
    }
  };
  std::vector<LpBasisStatus> live_cstat, live_rstat;
  auto redcostFixFromLp = [&]() {
    if (!redcost_on || !last_lp_genuine) return;
    const auto sol = lp->getSolution();
    lp->getBasisStatuses(live_cstat, live_rstat);
    redcostFix(live_cstat, sol.col_value, sol.col_dual, live_rstat,
               sol.row_value, sol.row_dual, lp->getObjective());
  };
  // After the pair's decision was applied: dom ∩ decided-side is the new
  // base, and the decided side's own optimal solution is its optimum.  `v0`
  // is the change-stack size before the decision.  A witnessed (skipped)
  // decided side leaves the existing witness in place -- it satisfies the
  // decision already and verifyWitness re-checks the cascade.
  auto harvestPairDecision = [&](bool rA, bool rB, size_t v0) {
    // New base objective from the decided side's genuine optimum.
    if (rA && ranB && last_lp_genuine)
      cur_base_obj = std::max(cur_base_obj, lp->getObjective());
    else if (rB && ranA && stashA_genuine)
      cur_base_obj = std::max(cur_base_obj, stashA_obj);
    // Reduced-cost fixing (option 1) from the decided side's own optimum:
    // B's is the LP's current solution when B ran; A's is the stash.
    if (redcost_on) {
      if (rA && ranB) redcostFixFromLp();
      else if (rB && ranA && stashA_genuine) {
        if (ranB)
          redcostFix(stashA_cstat, stashA_col, stashA_cdual, stashA_rstat,
                     stashA_row, stashA_rdual, stashA_obj);
        else
          redcostFixFromLp();
      }
    }
  };
  // Ascending scan with a descending fallback and a pre-sniff (the former
  // scan mode 12).  Its one failure mode (eil33, nursesched: the refuting
  // pairs are the large-value ones and the ascending scan stalls with
  // nothing) is detected AT the stall: if the ascending phase decided fewer
  // than kFallbackFrac (0.02) of the pairs it
  // scanned, the unscanned remainder is rescanned from the large end with
  // fresh counters.
  size_t presniff_decisions = 0;
  // The top pairs (LAST in the ascending `order`) the scan never reached.
  std::vector<char> scanned(order.size(), 0);
  size_t epilogue_pos = order.size();
  size_t sweep_pos = 0;
  size_t sweep_last_dec_out = 0, sweep_last_dec_eval = 0;
  double sweep_t0 = 0.0;
  int64_t sweep_work0 = 0;
  // The descending fallback fires when the ascending phase decided fewer
  // than kFallbackFrac of the pairs it evaluated.  Its effort budget is
  // max(kFallbackMinSecs, kFallbackEffortFrac x the effort spent before it):
  // unbounded, the rescan on nursesched kept finding fixings (1943 vs the
  // default's 933) at 3x the pivots (+20 % total wall); bounded, eil33 (whose
  // ascending phase is ~free) keeps the floor.  A fallback that has decided
  // NOTHING after kFallbackFutileSecs stops early: eil33's and nursesched's
  // fallbacks decide within their first pairs, neos-950242's (nothing
  // refutes anywhere) ran its whole floor for zero decisions (+8 % total).
  const double fallback_frac = kFallbackFrac;
  size_t phase1_pairs = 0;  // pairs actually evaluated in the ascending phase
  const double fallback_min_secs = kFallbackMinSecs;
  const double fallback_effort_frac = kFallbackEffortFrac;
  const double fallback_futile_secs = kFallbackFutileSecs;
  size_t fallback_dec0 = 0;
  double fallback_start = 0.0, fallback_budget = kHighsInf;
  int scan_phase = 1;
  size_t phase2_pos = order.size();  // walks down to seq_ii in phase 2
  size_t seq_ii = 0;                 // sequential modes
  auto pickNext = [&](size_t& i) -> bool {
    {
      if (scan_phase == 5) {  // propagation-only sweep over every pair
        if (sweep_pos >= order.size()) return false;
        // Largest values first: warm-start locality is irrelevant without
        // an LP, and the propagation refutations sit at the large end
        // (co-100 in ascending order: 1 decision in 53k evals; in default
        // order 17959).  `order` is ascending in the mode-7 family.
        i = order[order.size() - 1 - sweep_pos];
        ++sweep_pos;
        return true;
      }
      if (scan_phase == 4) {  // top pairs: the pre-sniff
        while (epilogue_pos > 0 && order.size() - epilogue_pos < kPresniffLen) {
          --epilogue_pos;
          if (!scanned[epilogue_pos]) {
            scanned[epilogue_pos] = 1;
            i = order[epilogue_pos];
            return true;
          }
        }
        return false;
      }
      if (scan_phase == 2) {
        if (phase2_pos <= seq_ii) return false;
        scanned[--phase2_pos] = 1;
        i = order[phase2_pos];
        return true;
      }
      while (seq_ii < order.size() && scanned[seq_ii]) ++seq_ii;
      if (seq_ii >= order.size()) return false;
      scanned[seq_ii] = 1;
      i = order[seq_ii++];
      return true;
    }
  };
  // Each loop owns its tail window (datum = effort at its entry) so a tail
  // abort in one loop cannot pre-empt the other -- on xu / bmilplib_460_5 the
  // row pins are the only refutation source.
  auto openTailWindow = [&]() {
    if (!tail_on) return;
    tail_loop_start = gateElapsed();
    tail_last_dec = std::max(tail_last_dec, tail_loop_start);
  };
  auto columnLoop = [&]() {
  gateEnter(0);
  GateLoopScope gate_scope{gateLeave};
  openTailWindow();
  while (!proved) {
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    drainShare();
    if (proved) break;
    // After the drain, so a peer decision published since the last pair
    // disarms the gate before it can fire.
    // The mode-10 epilogue is at most a handful of pairs: exempt from the
    // futility and tail gates (the tail has typically fired already).
    if (scan_phase < 3 && gatesStop()) break;
    if (scan_phase == 5) {
      if (dbg_scanned - sweep_evals >= (size_t)kPropsweepEvals)
        break;
      if ((double)(dom.getPropWork() - sweep_work0) >= kPropsweepWork)
        break;
      // Yield stall of the sweep: evals since its last decision.
      if (out.size() > sweep_last_dec_out) {
        sweep_last_dec_out = out.size();
        sweep_last_dec_eval = dbg_scanned;
      } else if (dbg_scanned - sweep_last_dec_eval >= (size_t)kPropsweepStall) {
        break;
      }
    }
    if (scan_phase == 2) {
      const double spent = futilityElapsed() - fallback_start;
      if (spent >= fallback_budget) {
        if (probeEnv().trace)
          fprintf(stderr,
                  "[probe-order] fallback budget %.2f effort-secs exhausted "
                  "(%zu decisions)\n",
                  fallback_budget, out.size());
        break;
      }
      if (fallback_futile_secs > 0.0 && spent >= fallback_futile_secs &&
          out.size() == fallback_dec0 && !seen_peer_decision) {
        if (probeEnv().trace)
          fprintf(stderr,
                  "[probe-order] fallback futile: no decision after %.2f "
                  "effort-secs\n",
                  spent);
        break;
      }
    }
    size_t i;
    if (!pickNext(i)) break;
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
    const bool doA = scan_phase != 5 && !abortA_c;  // LP-probe A unless aborted / sweep
    const bool doB = scan_phase != 5 && !abortB_c;
    census_side = 'A';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zA = evalSide({0.0, lam, HighsBoundType::kUpper}, doA);
    afterSideA(zA, doB);
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    // Option 5: A refuted -> B is the decision; skip its LP (propagation
    // only, so a propagation closure is still caught).  Not in the sniff.
    census_side = 'B';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zB = evalSide(s_pin, doB);
    afterSideB();
    if (scan_phase == 1) ++phase1_pairs;
    const bool rA = zA >= cutoff, rB = zB >= cutoff;
    if ((rA && !ranA) || (rB && !ranB)) batch_nonlp = true;
    // Every improving solution takes one side of this pair, so its
    // objective is >= min(zA, zB); the pass-wide max over pairs is a valid
    // improving-solution lower bound. -inf sides (aborted / no LP bound)
    // contribute nothing; min >= cutoff is the closure case below.
    if (improving_lb) {
      const double pairV = std::min(zA, zB);
      if (pairV > *improving_lb && pairV < cutoff) *improving_lb = pairV;
    }
    // Two-sided branching value of this pair.  Only meaningful when BOTH
    // sides produced a finite bound (an aborted / witness-skipped side is
    // -inf and says nothing); a refuted side (+inf) means the pair is being
    // DECIDED right below, not branched on, so it is excluded too.
    if (pair_minz && i < pair_minz->size() && zA > -kHighsInf &&
        zB > -kHighsInf && zA < kHighsInf && zB < kHighsInf) {
      // Expressed in the root frame: the pair's gain over the CURRENT base,
      // added to the root objective, so the root-relative threshold in
      // complementarityRootProbe measures leverage, not base drift.
      const double pairV =
          std::min(zA, zB) - (cur_base_obj - complrootlpobj);
      if (pairV > (*pair_minz)[i]) (*pair_minz)[i] = pairV;
    }
    if (rA && rB) {
      proved = true;
      break;
    }
    const size_t v0 = dom.getDomainChangeStack().size();
    if (rA)
      applyDecision(s_pin);
    else if (rB)
      applyDecision({0.0, lam, HighsBoundType::kUpper});
    if (rA || rB) harvestPairDecision(rA, rB, v0);
    if (proved) break;
    // A side's miss counts whenever its LP was asked (doA / doB).
    consumeVerdict(missA_c, abortA_c, shA_c, missB_c, abortB_c, shB_c);
    updateSide(rA, doA, missA_c, abortA_c, shA_c);
    updateSide(rB, doB, missB_c, abortB_c, shB_c);
    if (abortA_c && abortB_c) break;   // both column-loop sides unproductive
  }
  };  // columnLoop
  auto rowLoop = [&]() {
  gateEnter(1);
  GateLoopScope gate_scope{gateLeave};
  openTailWindow();
  // Row-pin decisions change global ROW bounds and are applied directly to
  // the live domain, so they are only made while the tree is empty (every
  // probe pass runs then; the guard states the invariant), or in a
  // count_only pass, whose row pins stay in the caller's copy of the domain.
  const bool allow_row_pins =
      do_row_pairs &&
      (num_nodes == num_nodes_before_run || config.count_only);
  size_t missA_r = 0, missB_r = 0;      // row-loop per-side consecutive misses
  bool abortA_r = false, abortB_r = false;
  IdleShadow shA_r, shB_r;
  const size_t num_row_iter = row_order ? row_order->size() : row_pairs.size();
  for (size_t k = 0; k < num_row_iter && allow_row_pins && !proved; ++k) {
    const size_t i = row_order ? (*row_order)[k] : k;
    if (i >= row_pairs.size()) continue;
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    drainShare();
    if (proved) break;
    if (scan_phase < 3 && gatesStop()) break;
    if (scan_phase == 5) {
      // The sweep's caps apply to the row loop too (widden: 107k row pairs,
      // 105 s of an otherwise 5e8-bounded sweep were spent here).
      if (dbg_scanned - sweep_evals >= (size_t)kPropsweepEvals)
        break;
      if ((double)(dom.getPropWork() - sweep_work0) >= kPropsweepWork)
        break;
      if (out.size() > sweep_last_dec_out) {
        sweep_last_dec_out = out.size();
        sweep_last_dec_eval = dbg_scanned;
      } else if (dbg_scanned - sweep_last_dec_eval >= (size_t)kPropsweepStall) {
        break;
      }
    }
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
    const bool doA = scan_phase != 5 && !abortA_r;
    const bool doB = scan_phase != 5 && !abortB_r;
    census_side = 'A';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zA = evalSide({0.0, lam, HighsBoundType::kUpper}, doA);
    afterSideA(zA, doB);
    if (cancel.load(std::memory_order_relaxed) || pastDeadline()) break;
    census_side = 'B';
    census_ph = scan_phase;
    census_loop = gate_kind;
    const double zB = evalSide(pin, doB);
    afterSideB();
    const bool rA = zA >= cutoff, rB = zB >= cutoff;
    if ((rA && !ranA) || (rB && !ranB)) batch_nonlp = true;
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
    const size_t v0 = dom.getDomainChangeStack().size();
    if (rA)
      applyDecision(pin);
    else if (rB)
      applyDecision({0.0, lam, HighsBoundType::kUpper});
    if (rA || rB) harvestPairDecision(rA, rB, v0);
    if (proved) break;
    consumeVerdict(missA_r, abortA_r, shA_r, missB_r, abortB_r, shB_r);
    updateSide(rA, doA, missA_r, abortA_r, shA_r);
    updateSide(rB, doB, missB_r, abortB_r, shB_r);
    if (abortA_r && abortB_r) break;   // both row-loop sides unproductive
  }
  };  // rowLoop
  // Loop sequencing per scan mode (docs/compl_probe.md, "Yield curves and
  // scan order").  Default and modes 1-6: columns then rows.  Mode 8: rows
  // first (on the xu family the column loop is a futile stall run in both
  // orders and every fixing is a row pin).  Mode 7: ascending columns, rows,
  // then -- if the pass as a whole decided fewer than fallback_frac of the
  // column pairs it evaluated -- the unscanned column remainder in
  // descending order with fresh stall counters.
  {
    if (!proved) {
      // Option 2: classic probing -- propagate every side of every pair with
      // no LP at all, harvesting the free refutations and their cascades
      // before any LP work.  Exempt from the stall (no LP misses), the
      // futility gate and the tail; capped at kPropsweepEvals evals.
      scan_phase = 5;
      force_eval_prop = true;
      sweep_evals = dbg_scanned;
      sweep_last_dec_out = out.size();
      sweep_last_dec_eval = dbg_scanned;
      sweep_t0 = mipsolver.timer_.read();
      sweep_work0 = dom.getPropWork();
      const size_t dec0 = out.size();
      columnLoop();
      if (!proved) rowLoop();
      force_eval_prop = false;
      sweep_decisions = out.size() - dec0;
      sweep_evals = dbg_scanned - sweep_evals;
      scan_phase = 1;
      abortA_c = abortB_c = false;
      missA_c = missB_c = 0;
      shA_c = shB_c = IdleShadow();
      if (probeEnv().trace)
        fprintf(stderr,
                "[probe-sweep] propagation-only sweep: %zu evals, %zu decisions, "
                "%lld prop-work, %.2fs\n",
                sweep_evals, sweep_decisions,
                (long long)(dom.getPropWork() - sweep_work0),
                mipsolver.timer_.read() - sweep_t0);
    }
    // Option 1 at the pass base: the warm solve's duals (the root caps used
    // the root's; after the sweep the base may already be tighter).
    if (redcost_on && !proved && use_lp) {
      if (sweep_decisions > 0 || !lp->solveInfoCurrent()) {
        // Re-solve the base so the duals describe the swept domain.
        const int64_t census_it0 = lp->getNumLpIterations();
        const auto census_t0 = std::chrono::steady_clock::now();
        census_e0 = lp->effort();
        HighsLpRelaxation::Status st = lp->resolveLp(&dom);
        if (census)
          censusSolve(lp, "base", st, lp->getNumLpIterations() - census_it0,
                      std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - census_t0)
                          .count(),
                      lp->unscaledDualFeasible(st) ? lp->getObjective()
                                                   : -kHighsInf,
                      false);
        if (st == HighsLpRelaxation::Status::kOptimal) {
          lp->beersLpProbeCheckpoint();
          value_base_z = lp->getObjective();
        }
        last_lp_genuine = lpGenuineOptimal(st);
        lp_dirty = false;
      } else {
        last_lp_genuine = lpGenuineOptimal(warm_status);
      }
      redcostFixFromLp();
    }
    if (use_lp && !proved) {
      // Pre-sniff: the top pairs with propagation forced, solved on a
      // private COPY so the main LP's warm-start state is untouched; the
      // main LP's column bounds are then re-synced from the domain (the
      // copy's flushDomain consumed the change lists, including the sniff's
      // decisions).
      HighsLpRelaxation* main_lp = lp;
      // Declared before sniff_lp so it outlives the copy that uses it.
      std::unique_ptr<HighsProfiling> sniff_prof;
      std::unique_ptr<HighsLpRelaxation> sniff_lp;
      {
        sniff_lp.reset(new HighsLpRelaxation(*lp));
        // A side worker's copy inherits side-thread mode (copy constructor)
        // and gets a private profiler: binding a profiler to a Highs object
        // re-initializes it against that object's timer, so the worker's own
        // one cannot be shared with a copy that dies first, and the MIP's
        // shared one is main-thread state (issue #125).
        if (sniff_lp->sideThreadMode()) {
          sniff_prof.reset(new HighsProfiling());
          sniff_lp->setSingleThreadedProfiling(sniff_prof.get());
        } else {
          probeSideThreadNote("shared profiler (pre-sniff copy)");
          sniff_lp->setProfiling(mipsolver.profiling_);
        }
        // Parallel pass: the copy's incumbent candidates are buffered.
        sniff_lp->setDeferredSharedWrites(outputs.solutions);
        sniff_lp->setNoRecoveryResolve();
        sniff_lp->setObjectiveLimit(cutoff);
        // The sniff exists to measure the top pairs' two-sided value for
        // the leverage promotion, which needs BOTH sides solved to
        // optimality: run it at the historical 1000-iteration cap rather
        // than the pass's kProbeIterLimit (200 since 2026-09-16).  At
        // 200 mushroom's aggregate pair capped out on the copy, lost its
        // promotion and the tree went 5 -> 1257 nodes (7.2 -> 11.0 s).
        sniff_lp->setIterationLimit(kPresniffIterLimit);
        lp = sniff_lp.get();
        // The probe route on the copy's own engine.  Its first
        // solve (warm, against the pass base) starts the engine from the
        // basis the copy inherited; its optimum becomes the checkpoint
        // every sniff side starts from.  Without that checkpoint (the
        // solve ended at the copy's iteration cap or declined) the sides
        // stay on the engine and chain warm, as the native sides do.
        if (lp->beersLpProbeEnabled()) {
          const int64_t census_it0 = lp->getNumLpIterations();
          const auto census_t0 = std::chrono::steady_clock::now();
          census_e0 = lp->effort();
          lp->setBeersLpProbeContext(true);
          const HighsLpRelaxation::Status st = lp->resolveLp(&dom);
          if (census)
            censusSolve(lp, "sniffwarm", st,
                        lp->getNumLpIterations() - census_it0,
                        std::chrono::duration<double>(
                            std::chrono::steady_clock::now() - census_t0)
                            .count(),
                        lp->unscaledDualFeasible(st) ? lp->getObjective()
                                                     : -kHighsInf,
                        false);
          lp->beersLpProbeResetCheckpoint();
          if (st == HighsLpRelaxation::Status::kOptimal)
            lp->beersLpProbeCheckpoint();
        }
      }
      scan_phase = 4;
      force_eval_prop = true;
      in_presniff = true;
      columnLoop();
      in_presniff = false;
      force_eval_prop = false;
      presniff_decisions = out.size();
      {
        lp = main_lp;
        main_lp->absorbDeferredProofs(*sniff_lp);
        if (!proved) {
          const HighsInt ncol = (HighsInt)dom.col_lower_.size();
          lp->changeColBoundsRange(0, ncol - 1, dom.col_lower_.data(),
                                             dom.col_upper_.data());
          dom.clearChangedCols();
        }
      }
      scan_phase = 1;
      abortA_c = abortB_c = false;
      missA_c = missB_c = 0;
      shA_c = shB_c = IdleShadow();
      if (probeEnv().trace)
        fprintf(stderr, "[probe-order] pre-sniff of the top %zu pairs decided %zu\n",
                kPresniffLen, presniff_decisions);
    }
    columnLoop();
    rowLoop();
    // Gated on THIS pass's own yield, not on peer decisions: the fallback
    // answers an instance-level scan-order failure (the refuting pairs sit
    // at the large end), and every slice of a parallel pass inherits it.
    // Gated on peers, the workers of a 4-way air04 pass all skipped it and
    // lost the 59 of 69 decisions the serial fallback finds.
    if (!proved && scan_phase == 1 &&
        seq_ii < order.size() &&
        (double)(out.size() - presniff_decisions) <
            fallback_frac * (double)phase1_pairs) {
      scan_phase = 2;
      abortA_c = abortB_c = false;
      missA_c = missB_c = 0;
      shA_c = shB_c = IdleShadow();
      fallback_start = futilityElapsed();
      fallback_dec0 = out.size();
      fallback_budget =
          std::max(fallback_min_secs, fallback_effort_frac * fallback_start);
      if (probeEnv().trace)
        fprintf(stderr,
                "[probe-order] ascending columns + rows decided %zu in %zu "
                "column pairs; descending fallback over %zu pairs\n",
                out.size(), phase1_pairs, order.size() - seq_ii);
      columnLoop();
    }
  }
  if (probeEnv().trace)
    fprintf(stderr,
            "[probe] pass done: scanned=%zu refuted=%zu (prop=%zu lp=%zu) "
            "decided=%zu stall_limit=%zu forced-obj[min=%.6g max=%.6g] "
            "cutoff=%.6g value-gate=%d idle/moving batches=%zu/%zu "
            "gate-aborts=%zu gate-max-run=%zu cascade=%zu "
            "informative-idle=%zu disarmed=%zu capout-pauses=%zu "
            "miss-repauses=%zu\n",
            dbg_scanned, dbg_prop + dbg_lpref, dbg_prop, dbg_lpref, out.size(),
            stall_limit, dbg_minobj, dbg_maxobj, cutoff, value_gate,
            value_idle_batches, value_eff_batches, value_aborts,
            value_max_run, dec_cascade, value_cascade_batches,
            value_disarmed, capout_pauses, capout_miss_repauses);
  if (probeEnv().trace)
    fprintf(stderr, "[probe-opts] sweep-decisions=%zu redcost-fixes=%zu\n",
            sweep_decisions, redcost_fixes);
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
    fprintf(stderr,
            "[probe-lp] solves=%zu iters=%lld (%.1f/solve) refuted-iters=%lld\n",
            dbg_lp_solves, (long long)dbg_it_total,
            dbg_lp_solves ? (double)dbg_it_total / dbg_lp_solves : 0.0,
            (long long)dbg_it_ref);
    auto pct = [](std::vector<int64_t>& v, double q) -> long long {
      if (v.empty()) return 0;
      std::sort(v.begin(), v.end());
      size_t k = std::min(v.size() - 1, (size_t)(q * v.size()));
      return (long long)v[k];
    };
    fprintf(stderr,
            "[probe-hist] refuted n=%zu p50=%lld p90=%lld p99=%lld max=%lld | "
            "open n=%zu p50=%lld p90=%lld p99=%lld max=%lld\n",
            dbg_it_refuted.size(), pct(dbg_it_refuted, 0.5),
            pct(dbg_it_refuted, 0.9), pct(dbg_it_refuted, 0.99),
            pct(dbg_it_refuted, 1.0), dbg_it_open.size(), pct(dbg_it_open, 0.5),
            pct(dbg_it_open, 0.9), pct(dbg_it_open, 0.99), pct(dbg_it_open, 1.0));
    fprintf(stderr,
            "[probe-iters] after-drain solves=%lld iters=%lld | other solves=%zu "
            "iters=%lld | capped=%lld | lpwall=%.2fs\n",
            (long long)dbg_n_after_drain, (long long)dbg_it_after_drain,
            dbg_it_refuted.size() + dbg_it_open.size() - (size_t)dbg_n_after_drain,
            (long long)dbg_it_other, (long long)dbg_n_capped, dbg_t_lp);
    fprintf(stderr,
            "[probe-tail] last decision at eval %zu/%zu, lp-wall %.2fs/%.2fs "
            "(dead tail %.0f%% of lp wall)\n",
            dbg_last_dec_eval, dbg_scanned, dbg_last_dec_lpwall, dbg_t_lp,
            dbg_t_lp > 0 ? 100.0 * (dbg_t_lp - dbg_last_dec_lpwall) / dbg_t_lp
                         : 0.0);
    // Downsampled to <= 40 points (every k-th decision plus the last), each
    // as decisions@eval/effort-secs/lp-wall-secs; the pass end is appended
    // as a final point with the same fields so the dead tail is visible.
    {
      const size_t n = dbg_yield.size();
      const size_t step = n <= 40 ? 1 : (n + 39) / 40;
      fprintf(stderr, "[probe-yield] decisions=%zu evals=%zu effort=%.2f "
                      "lpwall=%.2f pts(dec@eval/effort/lpwall):",
              n, dbg_scanned, futilityElapsed(), dbg_t_lp);
      for (size_t k = 0; k < n; ++k) {
        if (k % step != 0 && k + 1 != n) continue;
        fprintf(stderr, " %zu@%zu/%.2f/%.2f", k + 1, dbg_yield[k].eval,
                dbg_yield[k].effort, dbg_yield[k].lpwall);
      }
      fprintf(stderr, " end@%zu/%.2f/%.2f\n", dbg_scanned, futilityElapsed(),
              dbg_t_lp);
    }
  }
  if (census)
    std::fprintf(census,
                 "PROBEPASS pass=%d par=%d evals=%zu lp_solves=%zu iters=%lld "
                 "lp_s=%.6f pass_s=%.6f prop_ref=%zu lp_ref=%zu decisions=%zu "
                 "proved=%d cutoff=%.10g idle_batches=%zu moving_batches=%zu "
                 "cascade=%zu capout_pauses=%zu miss_repauses=%zu "
                 "chained=%zu\n",
                 census_pass, share ? 1 : 0, dbg_scanned, census_solves,
                 (long long)census_iters, census_lp_s,
                 mipsolver.timer_.read() - census_pass_t0, dbg_prop, dbg_lpref,
                 out.size(), int(proved), cutoff, value_idle_batches,
                 value_eff_batches, dec_cascade, capout_pauses,
                 capout_miss_repauses, chained_sides);
  // Signal closure to the peer workers of a parallel pass (their drains and
  // the shared cancel pick it up).
  if (share && proved) share->proved.store(true, std::memory_order_relaxed);
  return proved;
}

// Yield-stall limit for ONE complementarity probe pass -- the number of
// consecutive probes without a recorded decision that ends the pass. Single
// source of truth for every probe pass.
//
//   stall_limit = max(kStallMin, min(kStallMax, kStallFrac * total_pairs))
//
// The kStallFrac term scales the tolerated dead tail with the model size. That is
// reasonable while the limit stays small, but it degenerates on large-pair
// models: the abort must be REACHABLE inside the wall budget, and the pass
// budget does not grow with the pair count. nw04-0.100000 has 17496 pairs =>
// limit 350, and the pass could only afford 345 consecutive misses in 53.7s
// before the global deadline hit -- so the abort never fired and the pass
// burned the entire budget for nothing. kStallMax bounds the kStallFrac term from
// above so that cannot happen. It only ever bites where kStallFrac*pairs had
// already pushed the limit past it, so it is an EXACT no-op on every model
// whose limit was at the floor. kStallMin stays the authoritative floor and
// would win if kStallMax were set below it.
//
// kStallMax = 160 = 2 x kStallMin is the measured knee, and it is NOT the
// smallest workable value: a flat 80 is cheaper wherever the cap bites, but
// nursesched-sprint02_0_100 (11040 pairs, uncapped limit 215) is SOLVED at
// -t 60 with kStallMax >= 160 (37.4s, faster than the 45.8s uncapped run) and
// TIMES OUT at kStallMax <= 120, losing 90 of its 934 fixings. Both reps, load ~1.
// So the tolerated dead tail cannot simply collapse to the floor.
// (sweeps + the full bite-set A/B: docs/compl_probe.md)
size_t HighsMipSolverData::complProbeStallLimit(size_t total_pairs) {
  constexpr double kStallFrac = 0.02;
  constexpr size_t kStallMin = 80;
  constexpr size_t kStallMax = 160;  // the knee; 120 loses nursesched-sprint02
  const size_t scaled =
      std::min((size_t)(kStallFrac * (double)total_pairs), kStallMax);
  return std::max(kStallMin, scaled);
}

HighsInt HighsMipSolverData::complementarityRootProbe(
    HighsLpRelaxation* rootlp) {
  probeSideThreadNote("complementarityRootProbe");
  // CLNS publishes through addIncumbent, whose improved-incumbent branch
  // re-enters here; that nested pass must be a no-op (see clns_active_).
  if (clns_active_) return 0;
  const bool probe_on = mipsolver.options_mip_->bilevel_root_probing;
  const bool det_budget = ::beers::core::det_effort() &&
                         mipsolver.model_->bilevel_.from_bilevel_driver();
  const double pass_spent = det_budget ? complprobeeffort_ : complprobetime;
  const double total_spent =
      det_budget ? root_probe_effort_ : root_probe_time_ + cutoff_check_wall_;
  // Cumulative admission budget across probe passes: deterministic LP and
  // propagation work for bilevel Det1, wall seconds otherwise. Probing re-fires on incumbent improvements while the
  // tree is empty (root processing, post-restart), and a single
  // pass is O(pairs) domain propagations plus warm-started LP re-solves.
  // A capping alternative to this entry gate was measured and rejected.
  constexpr double budget = kComplProbeBudget;
  // Per-pass budget: the first pass (numRestarts==0) gets the full limit;
  // each post-restart pass gets what is left of the cumulative limit,
  // floored at a small follow-up (max(1, limit/5)) because the post-restart
  // pass is load-bearing -- it re-drives the complementarity separation to
  // a fixpoint (see runSetup).
  // root_probe_time_ - complprobetime = time spent in PRIOR passes.
  double pass_budget = budget;
  if (numRestarts > 0) {
    const double min_followup = std::max(1.0, budget / 5.0);
    const double prior = std::max(0.0, total_spent - pass_spent);
    pass_budget = std::max(budget - prior, min_followup);
  }
  if (!probe_on || pass_spent >= pass_budget) return 0;
  if (upper_limit == kHighsInf || getDomain().infeasible()) return 0;
  // Probe passes run only while the tree is empty (initial root
  // processing, post-restart).
  if (num_nodes != num_nodes_before_run) return 0;
  const HighsLp* model = mipsolver.model_;
  const auto& pairs = model->bilevel_.pairs;
  const auto& row_pairs = model->bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) return 0;
  // With LP-backed probing requested but no root LP seen yet (incumbent
  // loaded before root processing), wait: evaluateRootLp probes moments
  // later with the LP available.
  if (!complprobelp && !rootlp) return 0;
  // one probing pass per incumbent improvement
  if (upper_limit >= complprobeupperlimit) return 0;
  complprobeupperlimit = upper_limit;

  getDomain().propagate();
  if (getDomain().infeasible()) return 0;

  const double probe_t0 = mipsolver.timer_.read();
  // The serial probe blocks root processing, often for seconds: live row on
  // an interactive terminal (see LiveRow), erased when the pass returns.
  std::unique_ptr<beers::util::LiveRow> probe_live;
  if (!mipsolver.submip && mipsolver.model_->bilevel_.from_bilevel_driver() &&
      mipsolver.options_mip_->output_flag &&
      mipsolver.options_mip_->log_to_console &&
      beers::util::live_rows_enabled()) {
    const auto& bl = mipsolver.model_->bilevel_;
    const std::string what = "probing " +
                             std::to_string(bl.pairs.size() +
                                            bl.row_pairs.size()) +
                             " complementarity pairs";
    probe_live.reset(new beers::util::LiveRow(
        "Compl. probe", [what] { return what; }));
  }

  // The serial root probe blocks root processing, so a single pass must not
  // overrun the global time limit: pass it into probePass as an absolute
  // deadline (timer_ value; kHighsInf when no limit is set). Without this a
  // pass on a large pairs model ran to its yield-stall regardless of -t.
  //
  // NOTE this is the GLOBAL limit, deliberately -- `pass_budget` above gates
  // whether a pass STARTS, and does not cap one that has. A started pass runs
  // to its yield-stall, so the 5 s entry budget routinely produces an 8.7s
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
  if (!complprobelp && rootlp) complementarityProbeSeedLp(*rootlp);
  const bool use_lp = complprobelp != nullptr;
  if (use_lp) complprobelp->setObjectiveLimit(upper_limit);

  const HighsInt num_col = mipsolver.numCol();

  // Only harvest per-side bounds for pseudocost seeding when the probe-seeded
  // pseudocost branching rule is selected; otherwise the store is never built.
  const bool leverage_on = mipsolver.options_mip_->bilevel_leverage_branching;
  const bool seed_pseudocost =
      complementarityBranchingSeedsPseudocost(*mipsolver.options_mip_);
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
  const auto probe_prop0 = probedom.getPropWork();
  const double probe_work0 = use_lp ? complprobelp->effort() : 0.0;
  // Value-ordered scan: finds more decisions on some instances, never fewer
  // -- ordering is aggressiveness, not validity.
  const std::vector<size_t> order = complementarityProbeOrder();
  // Yield-stall limit, see complProbeStallLimit.
  const size_t total_pairs = pairs.size() + row_pairs.size();
  const size_t stall_limit = complProbeStallLimit(total_pairs);
  std::atomic<bool> no_cancel{false};
  std::vector<HighsDomainChange> decisions;
  // By-products, always harvested.
  double improving_lb = -kHighsInf;
  std::vector<ProbeProof> proofs;
  // Incumbent candidates the parallel pass buffered (always empty on the
  // serial path, whose LPs add them at once); added at the end.
  std::vector<HighsDeferredSolution> deferred_sols;
  // Parallel root pass at j>=2: fan the value-ordered scan out round-robin
  // across all j threads (private detached domains + hardened LP copies,
  // coupled through the decision bus).  (measurements: docs/compl_probe.md)
  int num_workers = 1;
  if (mipsolver.options_mip_->bilevel_parallel_root_probe &&
      !seed_pseudocost && use_lp && pairs.size() >= 64)
    num_workers = std::max(1, (int)highs::parallel::num_threads());
  bool proved_no_improvement = false;
  if (num_workers > 1) {
    ProbeShare share;
    share.num_workers = num_workers;
    // Round-robin slices of BOTH pair families.  The row pairs must be
    // sliced too: on the xu / interKP / bmilplib families every refutation
    // is a row pin, so a column-only fan-out leaves the whole productive
    // loop on worker 0 (measured 2026-09-22: kp500 266/0, xu1000 347/0
    // decisions worker 0 / side workers, pass wall unchanged).
    std::vector<std::vector<size_t>> slices(num_workers);
    std::vector<std::vector<size_t>> row_slices(num_workers);
    for (size_t ii = 0; ii < order.size(); ++ii)
      slices[ii % num_workers].push_back(order[ii]);
    for (size_t ii = 0; ii < row_pairs.size(); ++ii)
      row_slices[ii % num_workers].push_back(ii);
    if (probeEnv().trace)
      for (int w = 0; w < num_workers; ++w)
        fprintf(stderr, "[probe-par] slice %d: %zu column pairs, %zu row pairs\n",
                w, slices[w].size(), row_slices[w].size());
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
      std::vector<HighsDeferredSolution> sols;
      double lb = -kHighsInf;
      bool proved = false;
    };
    std::vector<ParWorker> workers(num_workers);
    // Per-solve iteration cap scaled by the worker count: a worker's LP is
    // re-optimised after every drained peer decision, so its open-side
    // solves need more iterations than the serial pass's (xu1000, 4
    // workers: open p90 200 vs 42 serial); at the serial cap they limit out,
    // return no bound and the decision is lost (238 of 349 found), at 4x
    // the cap all 349 come back in the same wall.  complprobelp (worker 0)
    // gets the scaled cap for the pass and the serial cap back after it.
    const HighsInt par_iter_limit = kProbeIterLimit * num_workers;
    complprobelp->setIterationLimit(par_iter_limit);
    for (int w = 1; w < num_workers; ++w) {
      workers[w].dom.reset(new HighsDomain(probedom));
      workers[w].dom->detachFromPools();
      workers[w].lp.reset(new HighsLpRelaxation(*complprobelp));
      workers[w].lp->setSideThreadMode();
      // Each side worker's copy on its own engine (own LP), as
      // worker 0's complprobelp; its warm solve in probePass stays native.
      if (complprobelp->beersLpProbeEnabled())
        workers[w].lp->setBeersLpProbeContext(true);
      workers[w].lp->setNoRecoveryResolve();
      workers[w].prof.reset(new HighsProfiling());
      workers[w].lp->setSingleThreadedProfiling(workers[w].prof.get());
      workers[w].lp->setSideThreadProofContext(&par_proof_baseline,
                                               upper_limit);
    }
    // While the workers run, no LP of the pass writes shared MIP state, the
    // main thread's worker 0 included: the side workers read the clique table
    // (propagation, the pre-sniff's rounding scan) and upper_limit
    // (objective propagation), and an incumbent added mid-pass would
    // propagate the global domain and re-enter this function.  So every
    // pass LP defers: candidates are buffered per worker, proofs skip the
    // clique extraction (issue #125; docs/compl_probe.md).
    complprobelp->setDeferredSharedWrites(&workers[0].sols);
    const int64_t side_hits0 = probeSideThreadHits();
    {
      std::vector<std::thread> threads;
      for (int w = 1; w < num_workers; ++w) {
        threads.emplace_back([&, w]() {
          ProbeSideThreadScope side_scope;
          highs::parallel::initialize_scheduler(1);
          ProbePassConfig cfg;
          cfg.row_order = &row_slices[w];
          cfg.deadline = probe_deadline;
          ProbePassOutputs sinks;
          sinks.improving_lb = &workers[w].lb;
          sinks.proofs = &workers[w].proofs;
          sinks.share = &share;
          sinks.solutions = &workers[w].sols;
          workers[w].proved =
              probePass(*workers[w].dom, workers[w].lp.get(), upper_limit,
                        slices[w], stall_limit, share.proved, workers[w].dec,
                        cfg, sinks);
        });
      }
      // Worker 0: this thread, on probedom/complprobelp as in the serial
      // path (live-domain proofs, row pairs allowed).
      ProbePassConfig cfg0;
      cfg0.row_order = &row_slices[0];
      cfg0.deadline = probe_deadline;
      ProbePassOutputs sinks0;
      sinks0.improving_lb = &workers[0].lb;
      sinks0.proofs = &workers[0].proofs;
      sinks0.share = &share;
      sinks0.solutions = &workers[0].sols;
      workers[0].proved =
          probePass(probedom, use_lp ? complprobelp.get() : nullptr,
                    upper_limit, slices[0], stall_limit, share.proved,
                    workers[0].dec, cfg0, sinks0);
      for (std::thread& t : threads) t.join();
    }
    complprobelp->setDeferredSharedWrites(nullptr);
    const int64_t side_hits = probeSideThreadHits() - side_hits0;
    complprobelp->setIterationLimit(kProbeIterLimit);
    // The bus holds every decision exactly once (each pushed by its finder).
    decisions = std::move(share.decisions);
    size_t num_deferred_sols = 0;
    for (ParWorker& w : workers) {
      proved_no_improvement |= w.proved;
      if (w.lb > improving_lb) improving_lb = w.lb;
      for (const ProbeProof& p : w.proofs)
        if (proofs.size() < 256) proofs.push_back(p);
      num_deferred_sols += w.sols.size();
      for (HighsDeferredSolution& sol : w.sols)
        deferred_sols.push_back(std::move(sol));
    }
    // The clique extraction the pass's proofs skipped, now on the main
    // thread, for the harvested ones (globalized, at most 256; the serial
    // pass extracts from every proof as it is built).
    for (const ProbeProof& p : proofs) {
      if (getDomain().infeasible()) break;
      cliquetable.extractCliquesFromCut(mipsolver, p.inds.data(),
                                        p.vals.data(), (HighsInt)p.inds.size(),
                                        p.rhs);
    }
    proved_no_improvement |= share.proved.load(std::memory_order_relaxed);
    if (probeEnv().trace) {
      // Dual proofs the side workers' LPs (pre-sniff copies included)
      // built: each skipped the clique extraction, which writes shared state
      // (issue #125); the ctest reads this count to show that path ran.
      // Side-thread shared accesses: probeSideThreadNote hits on the side
      // threads during the pass; must be 0.
      long long side_proofs = 0;
      for (int w = 1; w < num_workers; ++w)
        side_proofs += workers[w].lp->deferredProofs();
      fprintf(stderr,
              "[probe-par] %d workers, %zu decisions merged, %lld side-worker "
              "proofs, %lld side-thread shared accesses, %zu deferred "
              "solutions\n",
              num_workers, decisions.size(), side_proofs,
              (long long)side_hits, num_deferred_sols);
    }
  } else {
    // THE shared probe pass, serially.  On this path run() builds
    // refutation proofs against the LIVE global domain (main thread), so
    // they are already globalized.
    ProbePassConfig cfg;
    cfg.seed_pseudocost = seed_pseudocost;
    cfg.deadline = probe_deadline;
    ProbePassOutputs sinks;
    sinks.improving_lb = &improving_lb;
    sinks.proofs = &proofs;
    sinks.pair_minz = leverage_on ? &pair_minz : nullptr;
    proved_no_improvement =
        probePass(probedom, use_lp ? complprobelp.get() : nullptr, upper_limit,
                  order, stall_limit, no_cancel, decisions, cfg, sinks);
  }

  // Census: the decided sides of this root probe (sorted, so two runs
  // compare as sets).
  if (FILE* census = probeCensusFile()) {
    std::vector<std::string> keys;
    keys.reserve(decisions.size());
    for (const HighsDomainChange& d : decisions) {
      char buf[96];
      std::snprintf(buf, sizeof buf, "%c%d%c%.9g", d.isRow ? 'r' : 'c',
                    int(d.column),
                    d.boundtype == HighsBoundType::kUpper ? 'U' : 'L',
                    d.boundval);
      keys.emplace_back(buf);
    }
    std::sort(keys.begin(), keys.end());
    std::fprintf(census, "PROBEDEC t=%.3f cutoff=%.10g proved=%d n=%zu",
                 mipsolver.timer_.read(), upper_limit,
                 int(proved_no_improvement), keys.size());
    for (const std::string& k : keys) std::fprintf(census, " %s", k.c_str());
    std::fprintf(census, "\n");
    std::fflush(census);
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
  // root gap the probe measured against, and at most `kLeverageMax`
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
      const size_t keep = std::min<size_t>(cand.size(), kLeverageMax);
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
    if (det_budget) {
      // One propagation work unit is one LP policy work unit here.
      // This is a deterministic admission proxy, not a wall calibration.
      const double work = (use_lp ? complprobelp->effort() - probe_work0 : 0.0) +
                          double(probedom.getPropWork() - probe_prop0);
      const double spent = work / ::beers::core::det_ticks_per_sec();
      complprobeeffort_ += spent;
      root_probe_effort_ += spent;
    }
    complprobetime += _probe_dt;    // timing tracker (reset per runSetup)
    root_probe_time_ += _probe_dt;  // cumulative timing (never reset)
    if (in_root_lp_eval_ > 0) root_probe_time_in_lp_ += _probe_dt;
    root_probe_decisions_ += (int64_t)decisions.size();
    if (probeEnv().trace)
      fprintf(stderr,
              "[probe-ser] pass #%d found %zu fixings in %.3fs "
              "(cutoff=%.6g, lp=%d)\n",
              (int)numRestarts, decisions.size(), _probe_dt, upper_limit,
              (int)use_lp);
  }
  if (proved_no_improvement) {
    // Valid under the cutoff: no solution below upper_limit exists, so no
    // buffered candidate can improve the incumbent; they are dropped.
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
  // The parallel pass's buffered candidates, on the main thread, after its
  // decisions: an improving one may start the next pass from addIncumbent,
  // as a candidate found by the serial pass does.  An infeasible domain
  // means no improving solution exists.
  for (const HighsDeferredSolution& sol : deferred_sols) {
    if (getDomain().infeasible()) break;
    if (sol.checked)
      addIncumbent(sol.x, sol.objective, sol.source);
    else
      trySolution(sol.x, sol.source);
  }
  return (HighsInt)decisions.size();
}

HighsInt HighsMipSolverData::complementarityPropagateRootRedcost() {
  if (!(mipsolver.options_mip_->bilevel_reduced_cost_tightening & 1))
    return 0;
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
  pair_inc_restarts_ = 0;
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
  num_rejected_points_ = 0;
  max_rejected_violation_ = 0.0;
  rejected_leaves_retried_ = 0;
  rejected_leaves_rescued_ = 0;
  rejected_leaves_branched_ = 0;
  rejected_leaves_pruned_ = 0;
  node_lambda_completions_ = 0;
  node_lambda_completion_failures_ = 0;
  node_recoveries_ = 0;
  node_pool_separations_ = 0;
  node_refused_cut_rows_ = 0;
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
    // The free-dual scope list is read from orig_model_ through the
    // postsolve stack only (HighsFollowerFreeDuals); the copy okSetInput
    // carried onto presolvedModel holds ORIGINAL indices, so drop it rather
    // than leave stale indices on the presolved model.
    presolvedModel.bilevel_.follower_free_duals.clear();
    // The template is pushed through the affine postsolve map, which keeps
    // it usable WITH presolve on, at the root and at tree nodes.
    // LIVENESS, NOT LINK COUNT.  This gate used to read
    //   !links.empty()
    // which silently skipped the remap for a template that is live but has
    // ZERO links -- and a 0-link template is legitimate, not degenerate:
    // setup_sd_aggregate_root_template emits one link per lower-level row
    // that contains a leader variable, so a model whose lower level has no
    // coupling row installs a template with a full base form and no links at
    // all.  Skipping the remap leaves presolvedModel's template holding
    // ORIGINAL KKT column indices, which the root delivery then applies to
    // the PRESOLVED model: either rejected outright, or -- when presolve
    // removed few enough columns that the stale indices stay in range --
    // silently attached to the wrong columns.
    // So key it on the template being PRESENT: a base form is the thing the
    // consumers actually read, and `aggregate_root` marks the -R carrier
    // even before anything else is filled in.
    const HighsLp::HighsSdTemplate& orig_sd_template =
        mipsolver.orig_model_->bilevel_.sd_template;
    if (!orig_sd_template.links.empty() ||
        !orig_sd_template.base_index.empty() ||
        orig_sd_template.aggregate_root) {
      const double t_remap = mipsolver.timer_.read();
      remapSdTemplate();
      sd_remap_secs = mipsolver.timer_.read() - t_remap;
    }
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
  // finalizeRootModel() is NOT called here: the caller invokes it after it has
  // printed the presolve wall-clock line, so the log reads presolve (with its
  // total) -> extended formulation, and the SD/EF solve is no longer charged
  // to the presolve figure it printed underneath itself.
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
    // pairs in the original space.  Only a pair whose dual column SURVIVES
    // can be relaxed: a member's pair vanishes from the presolve only
    // through dropResolvedComplementarityPairs, i.e. once one side is
    // resolved (the dual pinned at zero, or the primal side resolved), and
    // then it is satisfied whatever happened to the primal's units (the
    // pl < 0 branch below counts it).  Without this test the
    // sibling bound pair of a column that shares both a lower- and an
    // upper-side pair (atlanta-ip: 301 of them) was reported as relaxed
    // after the column's other pair let scaleMIP scale it.
    if ((orig_pair.at_upper || orig_pair.bound_val != 0.0) && ps >= 0 &&
        pl >= 0 && postSolveStack.origColTransformed(s)) {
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
    for (HighsInt i = 0; i < n_pres_row; ++i) {
      // Only original model rows can be members of original row pairs.
      const HighsInt orow = orig_row[i];
      if (orow >= 0 && orow < n_orig_row) presolved_row_of[orow] = i;
    }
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
        // bookkeeping. (retired-warning history: docs/internal/misc.md)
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

  // Record the census for the KKT model block's Compl. presolve row, which
  // HighsMipSolver::run prints after the Presolve row.  The five-column table
  // below (what was primal- or dual-fixed, what was released unverified) is
  // the -V detail behind that row.
  compl_col_total_ = (int)orig_pairs.size();
  compl_col_kept_ = (int)col_kept;
  compl_row_total_ = (int)orig_row_pairs.size();
  compl_row_kept_ = (int)row_kept;
  if (!mipsolver.submip && (!orig_pairs.empty() || !orig_row_pairs.empty()) &&
      beers::util::beers_verbose())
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

// The stored solution (a MIP start, or the incumbent kept over a restart)
// becomes the incumbent of the current model if it is feasible.  Run when
// the search (re-)starts, and when presolve settled the model before any
// setup, so that a feasible start still gives the solve's bounds.
void HighsMipSolverData::checkAddSolution() {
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
      // The supplied solution need not be the postsolve of the incumbent
      // taken from it (upstream HiGHS #3510), so the bounds use the
      // objective of the incumbent in the current model, and the stored
      // objective follows it.
      const double previous_solution_objective = mipsolver.solution_objective_;
      const double incumbent_objective =
          double(mipsolver.model_->objectiveCDoubleValue(incumbent));
      mipsolver.solution_objective_ =
          int(mipsolver.orig_model_->sense_) * incumbent_objective;
      solobj = incumbent_objective - mipsolver.model_->offset_;
      if (std::fabs(mipsolver.solution_objective_ -
                    previous_solution_objective) /
              (1 + std::fabs(previous_solution_objective)) >
          mipsolver.options_mip_->mip_feasibility_tolerance)
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                     "MIP start solution is %s%s: objective value is %.12g\n",
                     feasible ? "feasible" : "infeasible",
                     postSolveStack.numReductions() > 0
                         ? " in the reduced space"
                         : "",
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
}

void HighsMipSolverData::runSetup() {
  const HighsLp& model = *mipsolver.model_;

  // node cadence for publishing LP points to the user-solution callback
  if (const char* p = std::getenv("BEERS_USERSOL_NODE_FREQ"))
    usersol_node_freq_ = std::atoll(p);
  // A restart re-presolves: points deferred in the old column space are void.
  {
    std::lock_guard<std::mutex> lk(deferred_node_mx_);
    deferred_node_discarded_ += deferred_node_queries_.size();
    deferred_node_queries_.clear();
  }

  // Indicate that the first LP has not been solved
  this->getLp().setSolvedFirstLp(false);

  // Leverage-promoted branching pairs are indices into the PREVIOUS epoch's
  // pair list; a restart re-presolves and remaps.  Drop them here rather than
  // rely on complementarityRootProbe running again (it may be budget-skipped),
  // which would otherwise leave the search preferring an unrelated pair.
  compl_leverage_pairs_.clear();
  setupCandidateOneOpt();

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

  checkAddSolution();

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
  complprobeeffort_ = 0.0;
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
  // Built whenever one of its three consumers is on: the clean-up at
  // branching, the root lambda overlay and the user-solution dual repair
  // each use it as a tool, and none needs the others.
  const HighsOptions& lc_options = *mipsolver.options_mip_;
  if (lc_options.bilevel_dual_cleanup ||
      lc_options.bilevel_root_dual_overlay ||
      lc_options.bilevel_user_solution_dual_repair)
    lambda_cleanup_.build(*this);
  else
    // build() is what records why it did not build, so the one path that
    // never calls it has to record its own reason.
    lambda_cleanup_.build_status = HighsLambdaCleanup::BuildStatus::kDisabled;
  if (mipsolver.options_mip_->bilevel_lambda_probing &&
      numComplementarityPairs() > 0)
    lambda_probe_.build(*this);

  // compute row activities and propagate all rows once
  objectiveFunction.setupCliquePartition(getDomain(), cliquetable);
  getDomain().setupObjectivePropagation();
  getDomain().computeRowActivities();
  getDomain().propagate();
  if (getDomain().infeasible()) {
    if (beers::util::beers_env_on("BEERS_SD_ROOT_AGG_DEBUG", false)) {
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

  getLp().setPresolve(false);

  checkObjIntegrality();
  rootlpsol.clear();
  firstlpsol.clear();
  firstlp_solved_ = false;
  rootlp_solved_ = false;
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
            if (beers::util::beers_env_on("BEERS_SD_ROOT_AGG_DEBUG", false))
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
  // Also off under the capacity-cut guard (issue #182; HPresolve::
  // capacityGuard is the presolve side): orbital fixing keeps only some
  // optimal points, and its composition with the lazy capacity cuts, which
  // hold only at one representative follower dual, is not proven
  // (docs/sd_capacity_bound.md, "The capacity cut composed with HiGHS
  // reductions").
  const bool capacityGuard =
      !mipsolver.submip &&
      !mipsolver.orig_model_->bilevel_.sd_capbound.links.empty();
  detectSymmetries = detectSymmetries && num_binary > 0 &&
                     mipsolver.model_->bilevel_.pairs.empty() &&
                     mipsolver.model_->bilevel_.row_pairs.empty() &&
                     !capacityGuard;
  if (capacityGuard && numRestarts == 0 && beers::util::beers_verbose())
    std::printf("[sd-capbound-guard] on: presolve without existence-based "
                "reductions, symmetry detection off\n");
  numCliqueEntriesAfterPresolve = cliquetable.getNumEntries();
  // A restart whose presolve removed every complementarity pair leaves a
  // pairless MIP: from here on this solve, and the sub-MIPs it starts, plunge
  // depth-first like a solve that never had pairs (see
  // HighsSearch::backtrackPlunge).  Solves that never reach such a restart
  // keep the plunge postponement.
  if (numRestarts > 0 && mipsolver.model_->bilevel_.pairs.empty() &&
      mipsolver.model_->bilevel_.row_pairs.empty())
    mipsolver.pair_lineage = false;
  HighsInt num_col = mipsolver.numCol();
  HighsInt num_general_integer = numintegercols - num_binary;
  HighsInt num_implied_integer = implint_cols.size();
  HighsInt num_continuous = continuous_cols.size();
  assert(num_col == num_continuous + num_binary + num_general_integer +
                        num_implied_integer + num_domain_fixed);
  if (numRestarts == 0 && mipsolver.model_->bilevel_.from_bilevel_driver() &&
      !beers::util::beers_verbose()) {
    // Suppressed for a bilevel model: the Presolve row of the KKT model block
    // already reported exactly this model, in the log's one geometry, and
    // this block reports it a third time (after "LP has ..." and the presolve
    // progress lines).  The thread/worker sentence it also carried is
    // configuration -- the Configuration block states the thread count.
    numCliqueEntriesAfterFirstPresolve = cliquetable.getNumEntries();
  } else if (numRestarts == 0) {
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
        mipsolver.getNumTreeWorkers(),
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
    // The presolved space was just rebuilt, so any cached row activity is
    // stale even when the row count is unchanged; registerDomain recomputes.
    debugSolution.debugSolRowActivity.clear();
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

// One persistent certification repair LP per HighsMipSolverData, re-solved
// warm (the CLNS budget relies on it).  A cold solve presolves unless mip_root_presolve_only: HiGHS
// skips presolve whenever the LP holds a basis, so the warm re-solves of the
// persistent LP never presolve.  An unpresolved cold solve is cheaper on
// xuLarge1000-1 (0.14 vs 0.77 s) but fails supportcase12_0_100's repair
// after 101 863 iterations at -t 300, where the presolved solve certifies in
// 64 491 (2026-09-30).
// A warm repair solve may spend this many times the persistent LP's last
// optimal cold solve's ticks, and at least the floor (see
// transformNewIntegerFeasibleSolution).
static const double kRepairWarmTickFactor = 2.0;
static const double kRepairWarmTickFloor = 1e6;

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
static std::unique_ptr<BeersObjectLp> newRepairLp(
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

double HighsMipSolverData::transformNewIntegerFeasibleSolution(
    const std::vector<double>& sol, const bool possibly_store_as_new_incumbent,
    bool* rejected) {
  // A caller's repair tick cap (rootLambdaOverlay) applies to THIS
  // transform only: consume it here, before anything below can recurse.
  // The improving addIncumbent that follows fires complementarityRootProbe,
  // whose own publishes come back through here -- they must get the
  // ordinary (uncapped) repair, not the
  // overlay's small clamp.
  const double repair_tick_cap = repair_tick_cap_;
  repair_tick_cap_ = kHighsInf;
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
  // -V: one [repair] line per repair LP, printed once the result is checked
  char repair_trace[256] = "";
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
  if (!feasible && allow_try_again && rejected) *rejected = true;
  if (!feasible && allow_try_again) {
    const HighsLp& orig_lp = *mipsolver.orig_model_;
    // The repair LP is orig_model_ as a pure LP (see newRepairLp) with
    // these bounds: orig_model_'s, tightened below.
    std::vector<double> col_lower = orig_lp.col_lower_;
    std::vector<double> col_upper = orig_lp.col_upper_;
    std::vector<double> row_lower = orig_lp.row_lower_;
    std::vector<double> row_upper = orig_lp.row_upper_;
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
      if (pair.first < 0 || pair.first >= orig_lp.num_col_ ||
          pair.second < 0 || pair.second >= orig_lp.num_col_)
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
      col_lower[victim] = std::max(col_lower[victim], pin);
      col_upper[victim] = std::min(col_upper[victim], pin);
      complementarity_zero_cols.push_back({victim, pin});
    }
    for (const auto& pair : mipsolver.orig_model_->bilevel_.row_pairs) {
      const HighsInt row = pair.first;
      const HighsInt col = pair.second;
      if (row < 0 || row >= orig_lp.num_row_ || col < 0 ||
          col >= orig_lp.num_col_)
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
          row_lower[row] = pair.bound_val;
        else
          row_upper[row] = pair.bound_val;
      } else {
        col_lower[col] = std::max(col_lower[col], 0.0);
        col_upper[col] = std::min(col_upper[col], 0.0);
        complementarity_zero_cols.push_back({col, 0.0});
      }
    }
    for (HighsInt i = 0; i != mipsolver.orig_model_->num_col_; ++i) {
      if (!mipsolver.orig_model_->integrality_.empty() &&
          mipsolver.orig_model_->integrality_[i] == HighsVarType::kInteger) {
        double solval = std::round(solution.col_value[i]);
        col_lower[i] = std::max(col_lower[i], solval);
        col_upper[i] = std::min(col_upper[i], solval);
      }
    }
    this->total_repair_lp++;
    const double repair_t0 = mipsolver.timer_.read();
    double repair_ticks = 0.0;
    HighsInt repair_iters = 0;
    // One solve of `lp` under a work cap (kHighsInf = none) and the MIP's
    // remaining wall time (at least 0.1 s); returns its result.
    auto solve_repair = [&](BeersObjectLp& lp, const double tick_cap) {
      LpSolveRequest request;
      request.time_limit = std::max(
          mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.1);
      request.work_limit = tick_cap;
      // The first solve of a new repair LP without a work cap: the cold
      // route.  Every other solve (a warm re-solve from the held basis
      // after the bound edits, a cold redo under the remaining tick cap):
      // the repair route, the engine's auxiliary route under the cap as
      // its work limit.
      if (!lp.highs().basisValid() && tick_cap == kHighsInf) {
        if (mipsolver.options_mip_->bilevel_node_lp_cold_solves &&
            lp.routesHints(kLpHintColdStart))
          request.hints = kLpHintColdStart;
      } else if (lp.routesHints(kLpHintAuxiliary)) {
        request.hints = kLpHintAuxiliary;
      }
      LpSolveResult result;
      lp.solve(request, result);
      repair_ticks += result.work;
      // a failed solve reports -1 iterations
      repair_iters += (HighsInt)std::max<LpCount>(0, result.simplex_iterations);
      return result;
    };
    bool warm_lost = false;
    double cold_tick_cap = repair_tick_cap;
    // A held LP without a basis (a presolved solve that ends infeasible,
    // interrupted or at the time limit clears it) would only presolve
    // again under the warm cap: rebuild it for a cold solve.
    if (repair_lp_ && !repair_lp_->highs().basisValid()) {
      repair_lp_.reset();
      ++repair_no_basis_;
    }
    if (repair_lp_) {
      assert(repair_lp_->highs().getNumCol() == orig_lp.num_col_ &&
             repair_lp_->highs().getNumRow() == orig_lp.num_row_);
      const bool bounds_ok =
          repair_lp_->highs().changeColsBounds(0, orig_lp.num_col_ - 1,
                                               col_lower.data(),
                                               col_upper.data()) ==
              HighsStatus::kOk &&
          (orig_lp.num_row_ == 0 ||
           repair_lp_->highs().changeRowsBounds(0, orig_lp.num_row_ - 1,
                                                row_lower.data(),
                                                row_upper.data()) ==
               HighsStatus::kOk);
      if (!bounds_ok) repair_lp_.reset();
    }
    if (repair_lp_) {
      // The warm solve may spend kRepairWarmTickFactor x the last optimal
      // cold solve's ticks (floor kRepairWarmTickFloor).  Beyond that the
      // new point is far from the held basis and the unpresolved warm
      // solve loses to a presolved cold one: neos-4722843-widden_0_100's
      // warm repairs ran 40-84x the cold solve's ticks (3.1 s against
      // 1.4 s cold), while every other warm repair over xu6 / real28 /
      // hitdvs stayed within 0.64x of its cold solve or under 1.1e5
      // ticks.  A lost warm solve (capped, or an outcome other than
      // optimal / infeasible / time limit) is redone cold on a rebuilt
      // LP, which becomes the next warm start -- unless the caller's tick
      // cap is used up, in which case the warm result stands and goes
      // through the same check as any repair result.
      const double warm_tick_cap =
          std::min(repair_tick_cap,
                   std::max(kRepairWarmTickFloor,
                            kRepairWarmTickFactor * repair_cold_ticks_));
      const LpSolveResult result = solve_repair(*repair_lp_, warm_tick_cap);
      const LpStatus st = result.status;
      // Stopped by the work cap (nothing else can interrupt this LP):
      // lost only when the warm cap, not the caller's, was the binding one.
      warm_lost = st == LpStatus::kWorkLimit || st == LpStatus::kInterrupted
                      ? warm_tick_cap < repair_tick_cap
                      : st != LpStatus::kOptimal &&
                            st != LpStatus::kInfeasible &&
                            st != LpStatus::kTimeLimit;
      if (warm_lost && repair_tick_cap - result.work > 0.0) {
        repair_lp_.reset();
        ++repair_cold_redo_;
        cold_tick_cap = repair_tick_cap - result.work;
      }
    }
    if (!repair_lp_) {
      repair_lp_ = newRepairLp(mipsolver, col_lower, col_upper, row_lower,
                               row_upper);
      if (repair_lp_) {
        const LpSolveResult result = solve_repair(*repair_lp_, cold_tick_cap);
        if (result.status == LpStatus::kOptimal)
          repair_cold_ticks_ = result.work;
      }
    }
    BeersObjectLp* repair = repair_lp_.get();
    repair_ticks_ += repair_ticks;
    this->total_repair_lp_iterations += repair_iters;
    if (beers::util::beers_verbose())
      snprintf(repair_trace, sizeof(repair_trace),
               "[repair] n=%d warm_lost=%d no_basis=%lld "
               "cold_redo=%lld status=%s iters=%d ticks=%.4g time=%.3f",
               int(total_repair_lp), int(warm_lost),
               (long long)repair_no_basis_, (long long)repair_cold_redo_,
               repair ? lpStatusToString(repair->lastResult().status)
                      : "no-lp",
               int(repair_iters), repair_ticks,
               mipsolver.timer_.read() - repair_t0);
    if (repair && repair->lastResult().primal_status ==
                      LpSolutionStatus::kFeasible) {
      this->total_repair_lp_feasible++;
      solution.value_valid = repair->highs().primalValuesValid();
      solution.dual_valid = repair->highs().dualValuesValid();
      solution.col_value = repair->colValues();
      solution.col_dual = repair->colDuals();
      solution.row_value = repair->rowValues();
      solution.row_dual = repair->rowDuals();
      // Snapping a forced-zero column is exact: we hard-fixed its bounds to
      // [0,0], so its true value is 0 and any nonzero the LP reports is pure
      // solve-tolerance noise. A forced-active row is different -- the row
      // bound only constrains a *combination* of columns, not any one of
      // them, so there is no single value to snap; the row's residual is
      // whatever it is once its (unsnapped) columns are fixed. Recompute row
      // values from the snapped columns instead of trusting the LP's own
      // row_value, since that's what solutionFeasible and the final
      // complementarity check both use.
      // Recomputed for every pair model, not only after a snap: the LP's
      // row_value differs from calculateRowValuesQuad by ulps on long rows,
      // and verifyComplementarityInOriginalSpace re-judges the stored point
      // on calculateRowValuesQuad activities (issue #38).  Plain MIP keeps
      // the LP's row values.
      for (const auto& cp : complementarity_zero_cols)
        if (cp.first >= 0 && cp.first < (HighsInt)solution.col_value.size())
          solution.col_value[cp.first] = cp.second;
      if (!mipsolver.orig_model_->bilevel_.pairs.empty() ||
          !mipsolver.orig_model_->bilevel_.row_pairs.empty())
        calculateRowValuesQuad(*mipsolver.orig_model_, solution);
      allow_try_again = false;
      goto try_again;
    }
  }

  const double transformed_solobj =
      static_cast<double>(static_cast<HighsInt>(mipsolver.orig_model_->sense_) *
                              mipsolver_quad_objective_value -
                          mipsolver.model_->offset_);
  if (repair_trace[0])
    printf("%s certified=%d objective=%.17g\n", repair_trace, int(feasible),
           transformed_solobj);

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
      // Bilevel: the follower's objective at this incumbent, for the log.
      // Here and not in saveReportMipSolution, which user solutions (every
      // bilevel heuristic's) skip.  The wrapper publishes it over the
      // original columns, solution_'s space.
      const auto& fo = mipsolver.orig_model_->bilevel_.follower_obj;
      if (!mipsolver.submip && !fo.empty()) {
        follower_obj_ = fo.value(mipsolver.solution_);
        has_follower_obj_ = true;
        beers::util::log_follower_value(follower_obj_,
                                                 !fo.mirrors_leader);
      }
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
      ++num_rejected_points_;
      max_rejected_violation_ = std::max(
          {max_rejected_violation_, bound_violation_, integrality_violation_,
           row_violation_, complementarity_violation_});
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

double HighsMipSolverData::percentageInactiveIntegers() const {
  // No integer columns: nothing to fix.  A pure-pair model never reaches
  // here from a restart trigger (restartAllowed() bans the stock triggers
  // on it); a model without integer columns and without pairs (the last
  // pair removed by a restart's presolve) reports 0 rather than 0 / 0.
  if (numintegercols == 0) return 0.0;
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
  // Any restart hands the current cutoff to the rebuilt root, so a pending
  // guessed-cutoff request is spent.
  guessed_cutoff_restart_ub_.store(kHighsInf, std::memory_order_relaxed);
  // [pair-restart] rebuild line: model size before and after every rebuild
  // of a pair-carrying model (whichever trigger fired); pair-free models skip
  // the bookkeeping entirely.
  const bool pair_diag = !mipsolver.submip &&
                         (!mipsolver.model_->bilevel_.pairs.empty() ||
                          !mipsolver.model_->bilevel_.row_pairs.empty());
  HighsInt diag_cols0 = 0, diag_rows0 = 0, diag_nnz0 = 0;
  size_t diag_pairs0 = 0, diag_rpairs0 = 0;
  const int64_t diag_nodes = num_nodes;
  if (pair_diag) {
    diag_cols0 = presolvedModel.num_col_;
    diag_rows0 = presolvedModel.num_row_;
    diag_nnz0 = presolvedModel.a_matrix_.numNz();
    diag_pairs0 = mipsolver.model_->bilevel_.pairs.size();
    diag_rpairs0 = mipsolver.model_->bilevel_.row_pairs.size();
  }
  num_leaves_before_run = num_leaves;
  num_nodes_before_run = num_nodes;
  total_lp_iterations_before_run = total_lp_iterations;
  heuristic_lp_iterations_before_run = heuristic_lp_iterations;
  sepa_lp_iterations_before_run = sepa_lp_iterations;
  sb_lp_iterations_before_run = sb_lp_iterations;
  HighsInt numLpRows = getLp().numRows();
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
  // The driver marker rides along for the same reason as the pairs below: the
  // rebuild takes the LP relaxation, which carries no bilevel annotations, so
  // anything not restored here is lost for the rest of the solve.  Losing
  // this one would flip the log back to stock HiGHS shape mid-run on exactly
  // the models that restart most -- the binarized exact-SD ones.
  const bool from_driver = presolvedModel.bilevel_.from_driver;
  double offset = presolvedModel.offset_;
  {
    // The LP relaxation with its cuts, as the HighsLp it was loaded from.
    HighsLp relaxation_lp;
    getLp().exportLp(relaxation_lp);
    presolvedModel = std::move(relaxation_lp);
  }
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
  // Restore the SD template for the same reason.  It is re-derived from the
  // original model by remapSdTemplate either way, so restoring it here is
  // harmless.
  presolvedModel.bilevel_.sd_template = std::move(sd_template);
  presolvedModel.bilevel_.from_driver = from_driver;
  // A restart re-evaluates the root, so the Root block opens again: its rows
  // would otherwise arrive under the title of the pass before the rebuild.
  bnb_block_open_ = false;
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
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
    // Presolve has returned the temporary cuts to the pool. Synchronize the
    // row map before finalization can append permanent rows to the model.
    postSolveStack.removeCutsFromModel();
    assert(postSolveStack.getNumRowIndex() == presolvedModel.num_row_);
  }
  // Restart rebuild: same finalization tail the first presolve gets (it moved
  // out of runMipPresolve so the solve path can print the presolve line
  // first).  Self-gates, so a restart after the rows were already delivered
  // is a no-op.
  finalizeRootModel();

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
  if (pair_diag)
    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        "[pair-restart] #%d at node %lld: cols %d->%d "
        "rows %d->%d nnz %d->%d pairs %zu->%zu row-pairs %zu->%zu%s\n",
        (int)numRestarts, (long long)diag_nodes, (int)diag_cols0,
        (int)presolvedModel.num_col_, (int)diag_rows0,
        (int)presolvedModel.num_row_, (int)diag_nnz0,
        (int)presolvedModel.a_matrix_.numNz(), diag_pairs0,
        mipsolver.model_->bilevel_.pairs.size(), diag_rpairs0,
        mipsolver.model_->bilevel_.row_pairs.size(),
        mipsolver.modelstatus_ != HighsModelStatus::kNotset
            ? " (solved by the restart presolve)"
            : (rebuild_unchanged ? " (unchanged)" : ""));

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
    firstrootbasis.row_status.assign(numRow, HighsBasisStatus::kBasic);
    firstrootbasis.valid = true;
    firstrootbasis.alien = true;
    firstrootbasis.useful = true;

    // A row first appended during this restart has a basic slack.
    const auto& originalRowStatus = mipsolver.rootbasis->row_status;
    for (HighsInt i = 0; i < numRow; ++i) {
      const HighsInt origRow = postSolveStack.getOrigRowIndex(i);
      if (origRow < static_cast<HighsInt>(originalRowStatus.size()))
        firstrootbasis.row_status[i] = originalRowStatus[origRow];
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
                                      const bool is_user_solution,
                                      bool* rejected) {
  probeSideThreadNote("addIncumbent");
  assert(!parallelLockActive());
  // The offer of a moved point (candidate one-opt, below) is part of this
  // call.
  const bool moved_offer = in_one_opt_;
  in_one_opt_ = false;
  // profile for the [clns] cost line (cheap; no behaviour depends on it)
  if (!moved_offer) ++addinc_calls_;
  struct AddIncTimer {
    HighsMipSolverData& md;
    double t0;
    bool on;
    ~AddIncTimer() {
      if (on) md.addinc_time_ += md.mipsolver.timer_.read() - t0;
    }
  } addinc_timer{*this, mipsolver.timer_.read(), !moved_offer};
  // Reject solutions that violate complementarity, column pairs and row pairs
  // alike (for a row pair the residual of the inequality row must be
  // complementary to its dual column).
  if (!complementarityFeasible(sol)) return false;
  // Candidate one-opt: the point with its costed columns outside the
  // follower's structure moved to where its rows allow is offered first;
  // the point as given follows when that one is not taken.
  std::vector<double> moved;
  double moved_obj;
  if (!moved_offer && !one_opt_cols_.empty() &&
      candidateOneOpt(sol, solobj, upper_bound, moved, moved_obj)) {
    // The repair tick cap a caller set (rootLambdaOverlay) holds for the
    // point as given as well.
    const double cap = repair_tick_cap_;
    bool moved_rejected = false;
    in_one_opt_ = true;
    const bool taken =
        addIncumbent(moved, moved_obj, solution_source, print_display_line,
                     is_user_solution, &moved_rejected);
    in_one_opt_ = false;
    const bool log = ::beers::core::root_primal_config().log;
    if (taken) {
      if (log)
        printf("[one-opt] objective %.10g -> %.10g at node %lld\n", solobj,
               moved_obj, (long long)num_nodes);
      return true;
    }
    repair_tick_cap_ = cap;
    if (moved_rejected && log)
      printf("[one-opt] objective %.10g rejected by the acceptance, the "
             "point as given (%.10g) follows\n",
             moved_obj, solobj);
  }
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
  const double t_transform0 = mipsolver.timer_.read();
  const double transformed_solobj =
      get_transformed_solution
          ? transformNewIntegerFeasibleSolution(
                sol, possibly_store_as_new_incumbent,
                // A transform run only for the solution callback (point not
                // improving) is not a rejected candidate.
                possibly_store_as_new_incumbent ? rejected : nullptr)
          : 0;
  transform_time_ += mipsolver.timer_.read() - t_transform0;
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
    incumbent_source_ = solution_source;
    double new_upper_limit = computeNewUpperLimit(solobj, 0.0, 0.0);

    if (!is_user_solution && !mipsolver.submip)
      saveReportMipSolution(new_upper_limit);
    if (new_upper_limit < upper_limit) {
      ++addinc_improving_;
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
        if (in_root_lp_eval_ > 0)
          compl_redcost_time_in_lp_ += mipsolver.timer_.read() - _rc_t0;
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
  } else if (incumbent.empty()) {
    // Assigning new incumbent
    incumbent = sol;
    incumbent_source_ = solution_source;
  }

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
  // kSolutionSourceCleanup - which is not a solution source, but used to
  // force the last logging line to be printed - ends the key.  The fork's
  // kSolutionSourceBilevelUser sits after it on purpose: its letter belongs
  // to a user heuristic, not to the solver, so the key does not list it.
  const int last_enum = kSolutionSourceCleanup;
  // Set the index of the last solution source to be printed in each
  // line of the key. Four or five can be printed, depending on the
  // lengths of the solution source strings in that line.
  //
  // GENERATED, not written out: upstream's {4, 9, 14, last_enum} put every
  // source past the 14th on one line, so each letter the fork adds made that
  // line longer -- with G/O/A/D it ran to four times the width of the others.
  std::vector<int> limits;
  for (int k = 4; k < last_enum; k += 5) limits.push_back(k);
  if (limits.empty() || limits.back() != last_enum) limits.push_back(last_enum);
  assert(limits.size() >= 2 && last_enum > limits[limits.size() - 2]);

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
  publishTreeSnapshot(solution_source, 0);
  if (solution_source == kSolutionSourceNone &&
      disptime - last_disptime <
          mipsolver.options_mip_->mip_min_logging_interval)
    return;
  // Bilevel (EITHER shape -- complementarity pairs, or the binarized
  // exact-SD form that has none): the root phase is reported as plain
  // sentences instead (root relaxation / cut separation, printed from
  // evaluateRootNode), so the B&B table starts only after the end-of-root
  // heuristics query -- during root evaluation the tree columns carry no
  // information (0 nodes, static bounds). Plain MIP output is unchanged.
  // Placed AFTER the min-interval gate so the MIP-logging callback below
  // keeps its stock cadence: monitoring must not go dark for the whole root
  // phase just because the table row is suppressed.
  if (root_eval_active_ && mipsolver.model_->bilevel_.from_bilevel_driver()) {
    mipsolver.callback_->clearHighsCallbackOutput();
    const bool interrupt = interruptFromCallbackWithData(
        kCallbackMipLogging, mipsolver.solution_objective_, "MIP logging");
    assert(!interrupt);
    return;
  }
  // Consumed only by a line that is actually PRINTED.  While this sat above
  // the root suppression, every suppressed root-phase call reset the clock,
  // so the first tree line -- the node-0 row, which carries no solution
  // source and is therefore interval-gated -- was throttled away: 2AP05-21
  // opened its table at node 920.
  last_disptime = disptime;
  std::string time_string =
      timeless_log ? "" : highsFormatToString(" %7.1fs", disptime);

  // Bilevel: an extra table section reporting complementarity violation of the
  // current relaxation point (only when the model carries complementarity
  // pairs, so plain MIP output is unchanged).
  const bool has_compl =
      !mipsolver.model_->bilevel_.pairs.empty() ||
      !mipsolver.model_->bilevel_.row_pairs.empty();
  const std::string compl_hdr0 = has_compl ? "  Complementarity |" : "";
  // The tree view's table replaces this one while it records (every log
  // but -V's, from the Branch-and-bound handover on): pinned and live on a
  // terminal, printed final at the report.  Gated on the recording itself,
  // not on the mode: a solve that never reaches the handover (an early
  // limit, a timeless log) keeps this table rather than losing both.
  const bool plot_view = beers::util::log_tree_recording() &&
                         !mipsolver.submip &&
                         mipsolver.model_->bilevel_.from_bilevel_driver();
  const std::string compl_hdr1 = has_compl ? "  #Viol   MaxViol |" : "";

  if (num_disp_lines % 20 == 0 && !plot_view) {
    // The "Src:" legend is verbose reference material; show it only under -V.
    if (num_disp_lines == 0 &&
        beers::util::beers_env_on("BEERS_VERBOSE", false))
      printSolutionSourceKey();
    std::string work_string0 = timeless_log ? "   Work" : "      Work      ";
    std::string work_string1 = timeless_log ? "LpIters" : "LpIters     Time";
    const std::string hdr0 = highsFormatToString(
        "        Nodes      |    B&B Tree     |            Objective Bounds              |  Dynamic Constraints |%s %s",
        compl_hdr0.c_str(), work_string0.c_str());
    const std::string hdr1 = highsFormatToString(
        "Src  Proc. InQueue |  Leaves   Expl. | BestBound       BestSol              Gap |   Cuts   InLp Confl. |%s %s",
        compl_hdr1.c_str(), work_string1.c_str());
    // The first header of a bilevel run sits right under the
    // Branch-and-bound title, as every block's rows do under theirs.
    const bool under_title =
        num_disp_lines == 0 && mipsolver.model_->bilevel_.from_bilevel_driver();
    // On a terminal: the group line dimmed and the '|' borders as dim thin
    // rules, so the column names are what the eye reads.  Same columns,
    // same widths ("│" is one column); piped output keeps the ASCII form.
    const bool styled_hdr = beers::util::log_styled() &&
                            mipsolver.model_->bilevel_.from_bilevel_driver();
    auto rules = [](const std::string& h, bool dim_rule) {
      std::string out;
      for (char c : h)
        out += c != '|'  ? std::string(1, c)
               : dim_rule ? beers::util::log_dim("\u2502")
                          : std::string("\u2502");
      return out;
    };
    const std::string h0 =
        styled_hdr ? beers::util::log_dim(rules(hdr0, false)) : hdr0;
    const std::string h1 = styled_hdr ? rules(hdr1, true) : hdr1;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s%s\n%s\n\n", under_title ? "" : "\n", h0.c_str(),
                 h1.c_str());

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
        getLp().colValues();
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
  auto queue_nodes = convertToPrintString(
      display_open_nodes_override_ >= 0 ? display_open_nodes_override_
                                        : nodequeue.numActiveNodes());
  auto print_leaves = convertToPrintString(num_leaves - num_leaves_before_run);

  double explored = 100 * double(pruned_treeweight);

  double lb;
  double ub;
  double gap = limitsToGap(lower_bound, upper_bound, lb, ub);
  gap *= 1e2;
  if (mipsolver.options_mip_->objective_bound < ub)
    ub = mipsolver.options_mip_->objective_bound;

  auto print_lp_iters = convertToPrintString(total_lp_iterations);

  // On an interactive terminal, bilevel runs only (log_bold is a no-op when
  // piped, so logs are byte-identical): a row that brings a new incumbent
  // shows its source letter and BestSol in bold.  Fields are padded BEFORE
  // they are wrapped, so the columns stay aligned.
  namespace lgc = beers::util;
  const bool styled =
      lgc::log_styled() && mipsolver.model_->bilevel_.from_bilevel_driver();
  // A row brings an incumbent when it has a source letter; the closing row
  // is printed with a source whose letter is blank.
  const std::string src_letter = solutionSourceToString(solution_source);
  const bool new_incumbent =
      src_letter.find_first_not_of(' ') != std::string::npos;
  auto field = [](const char* v, int w) {
    return highsFormatToString("%-*s", w, v);
  };
  auto src_field = [&]() {
    return styled && new_incumbent ? lgc::log_bold(src_letter) : src_letter;
  };
  auto ub_field = [&](const char* v) {
    const std::string f = field(v, 15);
    return styled && new_incumbent ? lgc::log_bold(f) : f;
  };
  HighsInt dynamic_constraints_in_lp =
      getLp().numRows() > 0 ? getLp().numRows() - getLp().getNumModelRows() : 0;
  // The diagnostic columns (Cuts .. LpIters) as one field, dimmed on a
  // terminal: the progress columns are what the eye should land on, and
  // nothing is dropped.  Same text as the plain format, so the columns stay
  // where they were.
  std::string diag = highsFormatToString(
      "%6" HIGHSINT_FORMAT " %6" HIGHSINT_FORMAT " %6" HIGHSINT_FORMAT "%s   %7s",
      getCutPool().getNumCuts(), dynamic_constraints_in_lp,
      getConflictPool().getNumConflicts(), compl_val.c_str(),
      print_lp_iters.data());
  if (styled) diag = lgc::log_dim(diag);
  if (plot_view) {
    // Nothing to print: every incumbent is a row of the chart's own table
    // (the final one, with all of them, stays in the scrollback).
  } else {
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
                   " %s %7s %7s   %7s %6.2f%%   %-15s %s %8s   %s%s\n",
          // clang-format on
          src_field().c_str(), print_nodes.data(),
          queue_nodes.data(), print_leaves.data(), explored, lb_string.data(),
          ub_field(ub_string.data()).c_str(), gap_string.data(), diag.c_str(),
          time_string.c_str());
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
          " %s %7s %7s   %7s %6.2f%%   %-15s %-15s %8.2f   %s%s\n",
          // clang-format on
          src_field().c_str(), print_nodes.data(),
          queue_nodes.data(), print_leaves.data(), explored, lb_string.data(),
          ub_string.data(), gap, diag.c_str(), time_string.c_str());
    }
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
      getLp().colValues();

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
  // Mark the region root_lp_time_ covers, so the probe / redcost passes that
  // run from inside it can be told from the ones that do not (see the
  // *_in_lp_ members).
  struct RootLpEvalScope {
    int& depth;
    explicit RootLpEvalScope(int& d) : depth(d) { ++depth; }
    ~RootLpEvalScope() { --depth; }
  } _root_lp_scope{in_root_lp_eval_};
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
        getLp().currentLpStatus() == LpStatus::kNotSolved) {
      int64_t lpIters = -getLp().getNumLpIterations();
      status = getLp().resolveLp(&getDomain());
      lpIters += getLp().getNumLpIterations();
      total_lp_iterations += lpIters;
      avgrootlpiters = getLp().getAvgSolveIters();
      lpWasSolved = true;

      // The LP keeps some free sides that the domain bounds
      // (HighsLpRelaxation::keepModelFreeSides).  An unbounded answer of
      // that looser LP is checked once with the domain's bounds before a
      // status is claimed; the relaxation keeps the domain's bounds from
      // then on.
      if (status == HighsLpRelaxation::Status::kUnbounded &&
          getLp().passDomainBoundsExactly(getDomain())) {
        int64_t lpIters2 = -getLp().getNumLpIterations();
        status = getLp().resolveLp(&getDomain());
        lpIters2 += getLp().getNumLpIterations();
        total_lp_iterations += lpIters2;
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kInfo,
                     "[lp-free-sides] root LP unbounded with free sides kept; "
                     "with the domain's bounds: %s\n",
                     status == HighsLpRelaxation::Status::kUnbounded
                         ? "unbounded"
                         : "bounded");
      }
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
          addIncumbent(getLp().colValues(),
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
                           getLp().colValues());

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
            mipsolver, getLp().colDuals(),
            getLp().getObjective());
        {
          const double _rc_t0 = mipsolver.timer_.read();
          complementarityAddRootRedcost(getLp());
          compl_redcost_time_ += mipsolver.timer_.read() - _rc_t0;
          if (in_root_lp_eval_ > 0)
            compl_redcost_time_in_lp_ += mipsolver.timer_.read() - _rc_t0;
        }
        complementarityProbeSeedLp(getLp());
        if (upper_limit != kHighsInf) {
          redcostfixing.propagateRootRedcost(mipsolver);
          {
            const double _rc_t0 = mipsolver.timer_.read();
            complementarityPropagateRootRedcost();
            compl_redcost_time_ += mipsolver.timer_.read() - _rc_t0;
            if (in_root_lp_eval_ > 0)
              compl_redcost_time_in_lp_ += mipsolver.timer_.read() - _rc_t0;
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

// The root heuristics pass of evaluateRootNode: root reduced-cost fixing,
// RENS and the feasibility pump, each followed by a re-solve of the root LP
// and -- when global bounds moved -- one more separation round.  It was
// written as a `do { ... } while (false)` whose `break`s are early exits from
// the pass, so those become `return false` (carry on with the root
// evaluation) and the infeasible/limit exits become `return true` (the caller
// must stop the root clock and return).
bool HighsMipSolverData::runRootHeuristicsPass(
    HighsMipWorker& worker, HighsSeparation& sepa, HighsProfiling* profiling,
    HighsLpRelaxation::Status& status, HighsInt& nseparounds) {
  if (rootlpsol.empty()) return false;
  // Complementarity RINS (bilevel_clns, HighsRootPrimal.cpp)
  if (runComplementarityLnsLadder(worker)) return true;
  if (upper_limit != kHighsInf && !moreHeuristicsAllowed()) return false;

  if (mipsolver.options_mip_->mip_heuristic_run_root_reduced_cost) {
    profiling->start(kMipClockRootHeuristicsReducedCost);
    heuristics.rootReducedCost(worker);
    profiling->stop(kMipClockRootHeuristicsReducedCost);
    heuristics.flushStatistics(mipsolver, worker);
  }

  if (checkLimits()) return true;

  // if there are new global bound changes we re-evaluate the LP and do one
  // more separation round
  bool separate = !getDomain().getChangedCols().empty();
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return true;
  if (separate && getLp().scaledOptimal(status)) {
    HighsInt ncuts;
    profiling->start(kMipClockRootSeparationRound1);
    const bool root_separation_round_result =
        rootSeparationRound(worker, sepa, ncuts, status);
    profiling->stop(kMipClockRootSeparationRound1);
    if (root_separation_round_result) return true;
    ++nseparounds;
    printDisplayLine();
  }

  if (upper_limit != kHighsInf && !moreHeuristicsAllowed()) return false;

  if (checkLimits()) return true;
  if (mipsolver.options_mip_->mip_heuristic_run_rens) {
    profiling->start(kMipClockRootHeuristicsRens);
    heuristics.RENS(worker, rootlpsol);
    profiling->stop(kMipClockRootHeuristicsRens);
    heuristics.flushStatistics(mipsolver, worker);
  }

  if (checkLimits()) return true;
  // if there are new global bound changes we re-evaluate the LP and do one
  // more separation round
  separate = !getDomain().getChangedCols().empty();
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return true;
  if (separate && getLp().scaledOptimal(status)) {
    HighsInt ncuts;
    profiling->start(kMipClockRootSeparationRound2);
    const bool root_separation_round_result =
        rootSeparationRound(worker, sepa, ncuts, status);
    profiling->stop(kMipClockRootSeparationRound2);
    if (root_separation_round_result) return true;
    ++nseparounds;

    printDisplayLine();
    // Possibly query existence of an external solution
    if (!mipsolver.submip)
      mipsolver.mipdata_->queryExternalSolution(
          mipsolver.solution_objective_,
          kExternalMipSolutionQueryOriginEvaluateRootNode3);
  }

  if (upper_limit != kHighsInf || mipsolver.submip) return false;

  if (checkLimits()) return true;
  profiling->start(kMipClockRootFeasibilityPump);
  heuristics.feasibilityPump(worker);
  profiling->stop(kMipClockRootFeasibilityPump);
  heuristics.flushStatistics(mipsolver, worker);

  if (checkLimits()) return true;
  profiling->start(kMipClockEvaluateRootLp);
  status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (status == HighsLpRelaxation::Status::kInfeasible)
    return true;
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

// One round of the root separation loop of evaluateRootNode.  The loop
// condition, the surrounding kMipClockRootSeparation clock and the two exits
// that cannot cross a function boundary stay with the caller: this returns
// kContinue for a normal round, kBreak where the inline body used to `break`,
// and kReturn where it used to stop the separation clock and leave the root
// evaluation.  Every local below is an alias into the per-pass loop state, so
// the body is unchanged from when it was inline.
HighsMipSolverData::RootSepaStep HighsMipSolverData::rootSeparationLoopStep(
    HighsMipWorker& worker, HighsSeparation& sepa,
    highs::parallel::TaskGroup& tg, HighsProfiling* profiling,
    HighsLpRelaxation::Status& status, RootSepaLoop& loop,
    HighsInt maxSepaRounds, bool hasSdTemplate,
    bool compute_analytic_centre) {
  HighsInt& stall = loop.stall;
  HighsInt& bound_stall = loop.bound_stall;
  double& smoothprogress = loop.smoothprogress;
  HighsInt& nseparounds = loop.nseparounds;
  std::vector<double>& avgdirection = loop.avgdirection;
  std::vector<double>& curdirection = loop.curdirection;

  printDisplayLine();

  if (checkLimits()) {
    return RootSepaStep::kReturn;
  }

  if (nseparounds == maxSepaRounds) return RootSepaStep::kBreak;

  removeFixedIndices();

  if (!mipsolver.submip && restartAllowed() &&
      mipsolver.options_mip_->presolve != kHighsOffString) {
    // Early separation exit to go restart -- pointless (and wasteful of
    // cut rounds) when the restart below is disabled, hence the gate.
    double fixingRate = percentageInactiveIntegers();
    if (fixingRate >= 10.0) {
      stall = -1;
      return RootSepaStep::kBreak;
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
    return RootSepaStep::kReturn;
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
    return RootSepaStep::kBreak;
  if (nseparounds >= 5 && !mipsolver.submip && !analyticCenterComputed &&
      compute_analytic_centre) {
    if (checkLimits()) {
      return RootSepaStep::kReturn;
    }
    profiling->start(kMipClockRootSeparationFinishAnalyticCentreComputation);
    finishAnalyticCenterComputation(tg);
    profiling->stop(kMipClockRootSeparationFinishAnalyticCentreComputation);

    profiling->start(kMipClockRootSeparationCentralRounding);
    heuristics.centralRounding(worker);
    profiling->stop(kMipClockRootSeparationCentralRounding);

    heuristics.flushStatistics(mipsolver, worker);

    if (checkLimits()) {
      return RootSepaStep::kReturn;
    }
    profiling->start(kMipClockRootSeparationEvaluateRootLp);
    status = evaluateRootLp(worker);
    profiling->stop(kMipClockRootSeparationEvaluateRootLp);
    if (status == HighsLpRelaxation::Status::kInfeasible) {
      return RootSepaStep::kReturn;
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
  // configuration: k = 5 consecutive rounds without LP OBJECTIVE improvement end root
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
  // SCOPE: armed only under the root cut lane flag (-C root /
  // both) -- the configuration the win was measured in.  Everything
  // else (the native separators on integer-carrying models, the
  // SD-template fallback rounds) keeps the stock exit criteria
  // unchanged.  Measured on the curated 434 at defaults no instance
  // even reaches 6 rounds, so this gate changes nothing there today;
  // it guarantees the default path stays stock-identical by
  // construction rather than empirically.
  // 13-15 % faster, 0 flips.
  constexpr HighsInt bound_stall_k = 5;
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

  // BEERS_SEP_TRACE: one line per root separation round (diagnostic only).
  static const bool sep_trace = std::getenv("BEERS_SEP_TRACE") != nullptr;
  if (sep_trace)
    fprintf(stderr,
            "[sep] round=%d obj=%.9g prev=%.9g ncuts=%d stall=%d bound_stall=%d "
            "lpcuts=%d t=%.2f\n",
            (int)nseparounds, getLp().getObjective(), rootlpsolobj, (int)ncuts,
            (int)stall, (int)bound_stall, (int)getLp().numRows(),
            mipsolver.timer_.read());

  rootlpsolobj = getLp().getObjective();
  getLp().setIterationLimit(std::max(10000, int(10 * avgrootlpiters)));
  if (ncuts == 0) return RootSepaStep::kBreak;
  // The root cut lane is a bilevel setting: a plain MIP keeps the stock
  // exit (its default is the driver's, root cuts on).
  if (mipsolver.model_->bilevel_.from_bilevel_driver() &&
      beers::core::compl_root_cuts_lane(*mipsolver.options_mip_) &&
      bound_stall >= bound_stall_k)
    return RootSepaStep::kBreak;

  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode1);
  return RootSepaStep::kContinue;
}

HighsMipSolverData::RootRestartOutcome HighsMipSolverData::performRootRestart(
    highs::parallel::TaskGroup& tg, HighsProfiling* profiling,
    double fixingRate, bool check_terminate) {
  tg.cancel();
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "\n%.1f%% inactive integer columns, restarting\n", fixingRate);
  tg.taskWait();
  profiling->start(kMipClockPerformRestart);
  performRestart();
  profiling->stop(kMipClockPerformRestart);
  if (check_terminate && mipsolver.terminate())
    return RootRestartOutcome::kReturnBare;
  ++numRestartsRoot;
  if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
    return RootRestartOutcome::kRestartLoop;
  return RootRestartOutcome::kReturnClockOff;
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
  // The root LP's re-solves carry the root route's hint for the whole root
  // evaluation, in-root restarts included (HighsLpRelaxation::
  // setBeersLpRootContext); the tree search's solves of the same LP do not.
  struct RootRouteScope {
    HighsMipSolverData& data;
    explicit RootRouteScope(HighsMipSolverData& d) : data(d) {
      data.getLp().setBeersLpRootContext(true);
    }
    ~RootRouteScope() { data.getLp().setBeersLpRootContext(false); }
  } root_route_scope(*this);
restart:
  profiling->start(kMipClockEvaluateRootNode0);

  // Sentence-style root logging (bilevel models with complementarity pairs,
  // matching the display suppression in printDisplayLine): the root LP and
  // the cut loop are reported as one sentence each instead of tree display
  // lines. Baselines are per root pass -- an in-root restart jumps back here
  // and re-takes them.
  const bool sentence_root_log =
      !mipsolver.submip && mipsolver.model_->bilevel_.from_bilevel_driver();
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

  // (experiment) dual_simplex_cost_perturbation_multiplier 10.0 on the LP
  getLp().setIterationLimit();
  getLp().loadModel();
  // The LP keeps the model's free sides until the first restart only
  // (HighsLpRelaxation::keepModelFreeSides); a restart says how many
  // columns had them and how many have them now (none).
  if (numRestarts == 0) {
    lpFreeSideColsFirstRound_ = getLp().numFreeSideCols();
  } else if (!mipsolver.submip && (!mipsolver.model_->bilevel_.pairs.empty() ||
                                   !mipsolver.model_->bilevel_.row_pairs.empty())) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[lp-free-sides] restart #%d: LP columns with a free side "
                 "kept: %d (first round: %d)\n",
                 (int)numRestarts, (int)getLp().numFreeSideCols(),
                 (int)lpFreeSideColsFirstRound_);
  }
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
    getLp().setBasis(firstrootbasis);
  else if (seedRootLpFromFirstLp()) {
    // basis installed; the warm solve skips LP presolve as the
    // firstrootbasis path does
  } else if (mipsolver.options_mip_->mip_root_presolve_only)
    getLp().setPresolve(false);
  else
    getLp().setPresolve(true);
  if (mipsolver.options_mip_->highs_debug_level)
    getLp().setOutput(mipsolver.options_mip_->output_flag);
  //  (debug) the LP's log_dev_level / log_file

  getLp().resetRootLpMethod();
  std::unique_ptr<beers::util::LiveRow> root_lp_live;
  if (sentence_root_log && !bnb_block_open_) {
    // Opens the Root block ahead of the root LP, so a long root solve shows
    // where the run is while it runs and is charged to the Root block, not
    // to the Single-level Reformulation block above it (which closes here:
    // its rows came from three sites, none of which knows it is over).
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s\n%s", beers::util::log_phase_close().c_str(),
                 beers::util::log_title("Root").c_str());
    beers::util::log_phase_begin();
    bnb_block_open_ = true;
    const HighsOptions& mo = *mipsolver.options_mip_;
    if (beers::util::live_rows_enabled() && mo.output_flag &&
        mo.log_to_console) {
      std::string what;
      // "Concurrent Dual Simplex and IPX" / "Dual Simplex".
      std::vector<std::string> ms{"Dual Simplex"};
      if (getLp().rootRaceWillArm()) {
        const std::vector<std::string> all = HighsLpRelaxation::rootLpMethods(
            mo, mo.threads > 0 ? mo.threads
                           : (HighsInt)highs::parallel::num_threads());
        ms.insert(ms.end(), all.begin() + 1, all.end());
      } else if (getLp().rootLpMethod() != "dual simplex") {
        ms[0] = getLp().rootLpMethod();
      }
      for (size_t k = 0; k < ms.size(); ++k)
        what += (k == 0 ? "" : k + 1 < ms.size() ? ", "
                           : ms.size() > 2       ? ", and "
                                                 : " and ") +
                ms[k];
      if (ms.size() > 1) what = "Concurrent " + what;
      root_lp_live.reset(new beers::util::LiveRow(
          "Relaxation", [what] { return what; }));
      beers::util::LiveRow* live = root_lp_live.get();
      getLp().setRootLpDoneHook([live] { live->stop(); });
    }
  }
  const double sentence_lp_t0 = mipsolver.timer_.read();
  const int64_t sentence_lp_iters0 = total_lp_iterations;
  profiling->start(kMipClockEvaluateRootLp);
  HighsLpRelaxation::Status status = evaluateRootLp(worker);
  profiling->stop(kMipClockEvaluateRootLp);
  if (root_lp_live) {
    root_lp_live->stop();
    getLp().setRootLpDoneHook(nullptr);
  }
  if (numRestarts == 0) firstrootlpiters = total_lp_iterations;

  getLp().setOutput(false);
  getLp().setPresolve(false);
  getLp().setSerialNodeLps();

  if (status == HighsLpRelaxation::Status::kInfeasible ||
      status == HighsLpRelaxation::Status::kUnbounded)
    return clockOff(profiling);

  firstlpsol = getLp().getSolution().col_value;
  firstlp_solved_ =
      HighsLpRelaxation::scaledOptimal(status);
  // simplex ticks of the root LP up to its first optimum (root-primal-stack
  // budgets are scaled by it: bilevel_root_dual_overlay's clamp, the [clns] line).
  // First round only, like firstrootlpiters: the HEkk tick counter is never
  // reset, so after a restart it would add the whole pre-restart run, and
  // the restarted root LP starts from firstrootbasis (no cold solve), so
  // its own ticks would not measure the instance's root LP cost either.
  if (numRestarts == 0)
    firstlp_ticks_ = getLp().effort() + root_seed_ticks_;
  firstlpsolobj = getLp().getObjective();
  rootlpsolobj = firstlpsolobj;

  if (sentence_root_log) {
    // Objective reported with the same offset/sense treatment as the tree
    // display's BestBound column.
    double lb, ub;
    limitsToGap(lower_bound, upper_bound, lb, ub);
    char v[160];
    const HighsInt method_iters = getLp().rootLpMethodIters();
    std::snprintf(v, sizeof(v), "%.6g (%lld %s iterations)",
                  (int)mipsolver.orig_model_->sense_ * lb,
                  method_iters >= 0
                      ? (long long)method_iters
                      : (long long)(total_lp_iterations - sentence_lp_iters0),
                  getLp().rootLpMethod().c_str());
    const std::string value = std::string(v) + beers::util::log_paren(
        beers::util::log_secs(mipsolver.timer_.read() - sentence_lp_t0));
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s", beers::util::log_row("Relaxation", value).c_str());
    if (beers::util::beers_verbose() && getLp().rootLpCrossoverIters() >= 0)
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "%s", beers::util::log_row("LP timing",
                       "IPM " + beers::util::log_secs(getLp().rootLpIpmTime()) +
                       ", crossover " + beers::util::log_secs(
                           getLp().rootLpCrossoverTime())).c_str());

  }

  if (getLp().basisValid() && getLp().numRows() == mipsolver.numRow())
    getLp().getBasis(firstrootbasis);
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
      const RootRestartOutcome outcome =
          performRootRestart(tg, profiling, fixingRate,
                             /*check_terminate=*/false);
      if (outcome == RootRestartOutcome::kRestartLoop) {
        clockOff(profiling);
        goto restart;
      }
      if (outcome == RootRestartOutcome::kReturnBare) return;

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
  // Per-pass state of the root separation loop (see rootSeparationLoopStep).
  // `stall` and `nseparounds` are read again after the loop -- by the restart
  // block and the sentence-style root log -- hence the aliases, which keep
  // every later use spelled exactly as it was.
  RootSepaLoop loop;
  loop.avgdirection.resize(mipsolver.numCol());
  loop.curdirection.resize(mipsolver.numCol());
  HighsInt& stall = loop.stall;
  HighsInt& nseparounds = loop.nseparounds;
  HighsSeparation sepa(worker);
  sepa.setLpRelaxation(&getLp());

  // root cut lane flag set:    25 rounds (aggressive root cutting).
  // root cut lane flag clear:   3 rounds (standard, but complementarity
  //   root separation is disabled via hasViolatedComplementarityPairs anyway).
  // A plain MIP keeps the stock 3: the lane is a bilevel setting whose
  // default is the driver's (root cuts on).
  const HighsInt rootStallLimit =
      mipsolver.model_->bilevel_.from_bilevel_driver() &&
              beers::core::compl_root_cuts_lane(
                  *mipsolver.options_mip_)
          ? 25
          : 3;
  // HISTORY, and why this reads orig_model_ on purpose.  This clause was
  // added for the SD projected-cut separator, which lived in the generic
  // `separators` vector: without it an LP-LP model (no fractional integers)
  // whose complementarity pairs happen to be root-satisfied never entered
  // the loop and the SD cut never got its root shot.  That separator is
  // GONE -- `separators` now holds tableau / path / mod-k /
  // HighsComplementarityCuts / HighsSdCapBoundCuts, and the only remaining
  // sd_template consumer is addSdRootAggregateModelRows, which has already
  // run (inside finalizeRootModel) by the time we get here.  So this is no
  // longer a gate in front of a template consumer; it is a plain "take root
  // rounds on SD-template instances" knob, and the review finding that it
  // must therefore read the PRESOLVED template does not follow.
  //
  // The index spaces differ in COUNT -- remapSdTemplate can drop links
  // (measured e.g. orig=320 -> solving=59) and can clear the presolved copy
  // outright -- and the BOOLEAN DOES diverge.  (An earlier revision of this
  // comment claimed "0 divergences over ~90 root evaluations"; that was
  // measured without reaching a restart and is RETRACTED.)  Reproduced:
  // K5040W06.KNP under -r mip-lp restarts, and the restart's remapSdTemplate
  // reports "all 40 link(s) vanished under presolve (0 zero, 40 folded)", so
  // the presolved template is empty while orig_model_ still carries 40 links
  // and this gate reads TRUE with nothing left to serve.  Mode- AND
  // restart-dependent: 15 of 24 sampled mip-lp runs restart, 0 of the lp-lp
  // runs do -- which is why a single-mode sweep saw nothing.
  //
  // Left reading orig_model_ anyway: the consequence is COST ONLY (extra root
  // separation rounds plus the raised stall allowance), never a wrong answer,
  // and switching the read is not obviously better -- it would also stop
  // taking rounds on instances whose template survives. Backlog 6.3.
  //
  // Same PROTECTION POLICY as HPresolve's template veto: the extra rounds
  // are a cost spent only where the template's stored boxes already prove
  // the block derivable (sdTemplateCoveredOnStoredBoxes).  A template that
  // fails that test is still installed and still judged at the root -- it
  // just does not buy root rounds before the root has spoken.
  const HighsLp::HighsSdTemplate& orig_sdt =
      mipsolver.orig_model_->bilevel_.sd_template;
  const bool hasSdTemplate =
      !orig_sdt.links.empty() && sdTemplateCoveredOnStoredBoxes(orig_sdt);
  while (getLp().scaledOptimal(status) &&
         (!getLp().getFractionalIntegers().empty() ||
          hasViolatedComplementarityPairs() || hasSdTemplate) &&
         stall < rootStallLimit) {
    const RootSepaStep step =
        rootSeparationLoopStep(worker, sepa, tg, profiling, status, loop,
                               maxSepaRounds, hasSdTemplate,
                               compute_analytic_centre);
    if (step == RootSepaStep::kReturn) {
      profiling->stop(kMipClockRootSeparation);
      return clockOff(profiling);
    }
    if (step == RootSepaStep::kBreak) break;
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

  rootlpsol = getLp().colValues();
  rootlp_solved_ =
      HighsLpRelaxation::scaledOptimal(status);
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
  if (runRootHeuristicsPass(worker, sepa, profiling, status, nseparounds))
    return clockOff(profiling);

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
    char v[192];
    std::snprintf(v, sizeof(v),
                  "%d round%s, %d cuts in LP model, objective %.6g (%.2fs)",
                  (int)nseparounds, nseparounds == 1 ? "" : "s",
                  (int)cuts_in_lp, (int)mipsolver.orig_model_->sense_ * lb,
                  root_sep_time_ - sentence_sep_time0);
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s",
                 beers::util::log_row("Separation", v).c_str());
  }

  // Possibly query existence of an external solution
  if (!mipsolver.submip)
    mipsolver.mipdata_->queryExternalSolution(
        mipsolver.solution_objective_,
        kExternalMipSolutionQueryOriginEvaluateRootNode4);

  removeFixedIndices();
  if (getLp().basisValid()) getLp().removeObsoleteRows();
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
        // Hoisted ahead of the shared restart body below; nothing that body
        // does before this point reads stall, maxSepaRounds or nseparounds.
        if (stall != -1) maxSepaRounds = std::min(maxSepaRounds, nseparounds);
        const RootRestartOutcome outcome =
            performRootRestart(tg, profiling, fixingRate,
                               /*check_terminate=*/true);
        if (outcome == RootRestartOutcome::kReturnBare) return;
        if (outcome == RootRestartOutcome::kRestartLoop) {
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
  if (options.mip_max_tree_memory < kHighsInf) {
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
    if (reached || est_mb >= options.mip_max_tree_memory) {
      if (!memory_stop_.exchange(true) &&
          mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
        highsLogUser(options.log_options, HighsLogType::kWarning,
                     "Open-node storage estimate %g MB (of it LP solver "
                     "state %g MB) reached mip_max_tree_memory = %g MB: "
                     "stopping\n",
                     est_mb, retained / 1048576.0, options.mip_max_tree_memory);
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
  const double min_free_mb = mipsolver.options_mip_->mip_min_free_memory;
  if (min_free_mb == 0.0) return false;
  constexpr double kCheckIntervalSeconds = 0.25;
  constexpr double kMinOwnRssMb = 1024.0;
  const double now = mipsolver.timer_.read();
  double next = memory_next_check_.load(std::memory_order_relaxed);
  if (now < next ||
      !memory_next_check_.compare_exchange_strong(
          next, now + kCheckIntervalSeconds, std::memory_order_relaxed))
    return false;
  const highs_memory_probe::Reading r = highs_memory_probe::read();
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
  const double limit = mipsolver.options_mip_->mip_max_tree_memory;
  if (!(limit < kHighsInf)) return false;
  const int64_t bytes =
      async_queue_tally_.estimatedBytes.load(std::memory_order_relaxed) +
      async_retained_bytes_.load(std::memory_order_relaxed);
  if (double(bytes) / 1048576.0 < limit) return false;
  async_memory_reached_bytes_.store(bytes, std::memory_order_relaxed);
  async_memory_reached_.store(true, std::memory_order_relaxed);
  return true;
}

bool HighsMipSolverData::checkLimits(int64_t nodeOffset) const {
  const HighsOptions& options = *mipsolver.options_mip_;

  // This MIP instance may have been terminated
  if (terminatorActive())
    if (this->terminatorTerminated()) return true;

  // The asynchronous tree that runs this sub-MIP has stopped.
  if (mipsolver.tree_stop &&
      mipsolver.tree_stop->load(std::memory_order_relaxed)) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset)
      mipsolver.modelstatus_ = HighsModelStatus::kInterrupt;
    return true;
  }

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
  //
  // Bilevel models stop only on an ACCEPTED incumbent (finite upper_bound):
  // solution_objective_ can hold a rejected candidate or an infeasible
  // start, which cleanupSolve withholds from a pair model, and the run would
  // then report "Objective target reached" without a solution (issue #156).
  // Plain MIP keeps the stock test.
  const bool target_needs_incumbent =
      mipsolver.orig_model_->bilevel_.from_bilevel_driver();
  if (!mipsolver.submip && mipsolver.solution_objective_ < kHighsInf &&
      (!target_needs_incumbent || upper_bound < kHighsInf) &&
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

  if (mipsolver.submip &&
      total_lp_iterations >= mipsolver.submip_lp_iteration_limit) {
    if (mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
      highsLogDev(options.log_options, HighsLogType::kInfo,
                  "Reached LP iteration limit\n");
      mipsolver.modelstatus_ = HighsModelStatus::kIterationLimit;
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

  // Memory stop.  Sub-MIPs keep their own small queues and are exempt.
  if (!mipsolver.submip && memoryStop()) return true;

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
  dst.orig_first_dual_col = -1;  // original-space only, see HighsLp.h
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
  if (std::getenv("BEERS_SD_CAPBOUND_DEBUG"))
    std::fprintf(stderr,
                 "[sd-capbound-remap] %d/%d links survive presolve "
                 "(%d dropped as transformed/removed), gen %d, "
                 "lambda %g obj_ratio %g\n",
                 (int)kept, (int)src.links.size(), (int)dropped,
                 (int)dst.mapped_generation, dst.lambda, dst.obj_ratio);
}

namespace {
// True when the double-double value is exactly zero.
bool cdoubleIsZero(HighsCDouble x) {
  x.renormalize();
  return double(x) == 0.0;
}

// The double equal to the double-double value; false when it is not one.
bool cdoubleToDouble(HighsCDouble x, double& out) {
  x.renormalize();
  out = double(x);
  return double(x - out) == 0.0;
}

// Composition state for the mapped column-list branch of
// HighsMipSolverData::remapSdTemplate: the affine postsolve map `amap`, the
// disable diagnostics `fail`, the accumulating base form (base_acc/base_cst)
// and the per-channel counters are shared by the affine composer and all
// three channel mappers, so they live together here rather than as a long
// parameter list.  Every phase reads and writes `usable`; once it is false
// the later phases are no-ops, exactly as the original `if (usable && ...)`
// guards enforced.
struct SdTemplateRemapper {
  using AffinePrimalMap = presolve::HighsPostsolveStack::AffinePrimalMap;

  explicit SdTemplateRemapper(const HighsLp::HighsSdTemplate& src)
      : src(src) {}

  const HighsLp::HighsSdTemplate& src;
  AffinePrimalMap amap;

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

  HighsLp::HighsSdTemplate out;
  // The base form's coefficients and constant in double-double: publish()
  // rounds each coefficient once and pays its residual on base_const.
  HighsCDouble base_cst = 0.0;
  std::map<HighsInt, HighsCDouble> base_acc;
  HighsInt links_kept = 0, links_zero = 0, links_folded = 0, links_merged = 0;
  // Folded because the EXPR factor was constant (the mirror of
  // links_folded, which counts a constant LAMBDA factor).  Counted
  // separately so the report says WHICH factor collapsed.
  HighsInt links_expr_folded = 0;
  bool usable = false;

  static const char* poisonKind(const AffinePrimalMap::Expr& e) {
    return AffinePrimalMap::poisonCauseName(e.cause);
  }

  bool buildAffineMap(presolve::HighsPostsolveStack& postSolveStack);
  bool composeForm(const std::vector<HighsInt>& idx,
                   const std::vector<HighsCDouble>& val,
                   std::map<HighsInt, HighsCDouble>& acc, HighsCDouble& cst);
  bool transformForm(const std::vector<HighsInt>& idx,
                     const std::vector<HighsCDouble>& val,
                     std::vector<HighsInt>& out_idx,
                     std::vector<HighsCDouble>& out_val,
                     HighsCDouble& out_const);
  void mapBaseForm();
  void mapRowChannel();
  void publish(HighsLp::HighsSdTemplate& dst, const std::vector<double>& lower,
               const std::vector<double>& upper);
  void report(const HighsLogOptions& log_options,
              const HighsLp::HighsSdTemplate& dst) const;
};

// Collect the support of every original form the template references and ask
// the cumulative postsolve stack for the affine recovery of those columns.
bool SdTemplateRemapper::buildAffineMap(
    presolve::HighsPostsolveStack& postSolveStack) {
  std::vector<HighsInt> support;
  for (HighsInt c : src.base_index) support.push_back(c);
  for (const auto& lk : src.links) {
    support.push_back(lk.u_col);
    for (HighsInt c : lk.expr_index) support.push_back(c);
    for (HighsInt c : lk.expr2_index) support.push_back(c);
  }
  return postSolveStack.buildAffinePrimalMap(support, amap);
}

// Compose a linear form; returns false if any support column is
// poisoned.  The composed coefficients and constant are added to acc / cst,
// exact in double-double (products of doubles, and sums).
//
// DUPLICATE-COLUMN PAIR REWRITE: a merged pair's individual recoveries
// are piecewise (poisoned), but when the FORM contains both members
// with coefficients proportional by the merge scale,
//   c_col*x_col + c_dup*x_dup = c_col*(x_col + scale*x_dup) = c_col*z
// is an exact identity at every feasible point, and z (the merged
// variable) recovers affinely -- substitute c_col * z-expression.
// The proportionality is CHECKED per form, exactly, never assumed: template
// forms drawn from model rows satisfy it automatically (that is what
// made the columns mergeable), while forms with private coefficients
// (the base form's d_l on follower duplicates with differing costs)
// fail the check and correctly keep the form unmappable.  Single-
// column uses (u_col, pair/col channels) never see this path: they
// read amap.expr directly and stay disabled on poisoned entries.
bool SdTemplateRemapper::composeForm(const std::vector<HighsInt>& idx,
                                     const std::vector<HighsCDouble>& val,
                                     std::map<HighsInt, HighsCDouble>& acc,
                                     HighsCDouble& cst) {
  // Pass A: raw per-original-column coefficients (a column may repeat).
  std::map<HighsInt, HighsCDouble> raw;
  for (size_t k = 0; k < idx.size(); ++k) raw[idx[k]] += val[k];
  // Per-form failure slots; call sites decide whether the form failure
  // disables anything before promoting them into `fail`.
  fail.kind = nullptr;
  fail.col = -1;
  for (const auto& kv : raw) {
    const HighsInt oc = kv.first;
    const HighsCDouble c = kv.second;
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
        using PC = AffinePrimalMap::PoisonCause;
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
    // Proportionality check: c_dup == scale * c_col exactly; the rewrite is
    // an identity only then.  Both coefficients must be doubles, so the
    // product is a two-product and the test exact.
    double c_col = 0.0, c_dup = 0.0;
    if (!cdoubleToDouble(c, c_col) || !cdoubleToDouble(pit->second, c_dup) ||
        !cdoubleIsZero(HighsCDouble(c_col) * di.scale - c_dup)) {
      fail.kind = "dup-nonproportional-coeffs";
      fail.col = oc;
      return false;
    }
    cst += HighsCDouble(c_col) * di.zconst;
    for (const auto& t : di.zlin)
      acc[t.first] += HighsCDouble(c_col) * t.second;
  }
  return true;
}

// composeForm into sparse lists, in double-double.  A link form is an
// identity that every facet multiplies by a different bound, so a rounding of
// it could not be paid on one side; it stays unrounded, and each facet rounds
// its own coefficients once and pays the residuals over the column box.
bool SdTemplateRemapper::transformForm(const std::vector<HighsInt>& idx,
                                       const std::vector<HighsCDouble>& val,
                                       std::vector<HighsInt>& out_idx,
                                       std::vector<HighsCDouble>& out_val,
                                       HighsCDouble& out_const) {
  std::map<HighsInt, HighsCDouble> acc;
  HighsCDouble cst = 0.0;
  if (!composeForm(idx, val, acc, cst)) return false;
  out_idx.clear();
  out_val.clear();
  for (auto& t : acc) {
    // Keep every nonzero: the composed form is an exact affine identity
    // used for both cut assembly and box computation, and dropping even
    // cancellation noise without bound-aware rhs compensation breaks
    // exactness.  (The separator's assembly does the sound, compensated
    // drop of tiny coefficients.)
    t.second.renormalize();
    if (double(t.second) == 0.0) continue;
    out_idx.push_back(t.first);
    out_val.push_back(t.second);
  }
  cst.renormalize();
  out_const = cst;
  return true;
}

// form2 == s * form1 exactly, per aggregated original coefficient over the
// union of supports: the merged bilinear term is an identity only then.
bool formsProportional(const std::vector<HighsInt>& i1,
                       const std::vector<HighsCDouble>& v1,
                       const std::vector<HighsInt>& i2,
                       const std::vector<HighsCDouble>& v2, double s) {
  std::map<HighsInt, HighsCDouble> diff;
  for (size_t k = 0; k < i2.size(); ++k) diff[i2[k]] += v2[k];
  for (size_t k = 0; k < i1.size(); ++k)
    diff[i1[k]] -= v1[k] * s;
  for (const auto& t : diff)
    if (!cdoubleIsZero(t.second)) return false;
  return true;
}

// Interval of x from valid bounds [lb, ub] on s*x (sign- and inf-safe),
// rounded outward.
void divBounds(double lb, double ub, double s, double& olb, double& oub) {
  const double at_lo = s > 0 ? lb : ub;
  const double at_hi = s > 0 ? ub : lb;
  olb = std::abs(at_lo) >= kHighsInf
            ? -kHighsInf
            : highsRoundQuotient(at_lo, s, HighsCutSense::kGe);
  oub = std::abs(at_hi) >= kHighsInf
            ? kHighsInf
            : highsRoundQuotient(at_hi, s, HighsCutSense::kLe);
}

// Bounds on a + s*b from boxes of a and b (inf-safe), rounded outward.
void sumScaledBounds(double alb, double aub, double blb, double bub, double s,
                     double& olb, double& oub) {
  HighsBoxInterval box;
  box.add(1.0, alb, aub);
  box.add(s, blb, bub);
  olb = box.lower();
  oub = box.upper();
}

// Intersect two valid intervals for the same quantity; on a numerically
// crossed result keep the first (same convention as intersectBox in the
// aggregate-root consumer).
void safeIntersect(double plb, double pub, double qlb, double qub, double& olb,
                   double& oub) {
  olb = std::max(plb, qlb);
  oub = std::min(pub, qub);
  if (olb > oub + 1e-9) {
    olb = plb;
    oub = pub;
  }
}

// SOUNDNESS: the SD identity needs EVERY bilinear term, so a link may
// only be dropped when its term provably vanishes (lambda fixed to 0).
// A lambda fixed at nonzero c, or recovered as an affine c + s*z, has
// its constant part  c * expr  folded into the base form; the scaled
// part rides as u_scale.  Any link that fits none of these disables the
// WHOLE template -- an incomplete sum is not a valid inequality.
void SdTemplateRemapper::mapBaseForm() {
  out.aggregate_root = src.aggregate_root;
  // The base form is a >= row: its coefficients may stay in double-double
  // here, publish() rounds them and pays the residuals on base_const.
  const std::vector<HighsCDouble> base_value(src.base_value.begin(),
                                             src.base_value.end());
  usable = composeForm(src.base_index, base_value, base_acc, base_cst);
  if (!usable) fail.where = "base";
}

// Channel A (row slicing), plus the LAMBDA-DUPLICATE LINK MERGING support.
// When the u_cols of two links p, q were merged by DuplicateColumn into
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
// link -- candidate-dropping is sound, term-dropping is not.
void SdTemplateRemapper::mapRowChannel() {
  if (!usable) return;

  std::map<HighsInt, HighsInt> link_of_ucol;
  bool ucol_unique = true;
  for (size_t li2 = 0; li2 < src.links.size(); ++li2)
    if (!link_of_ucol.emplace(src.links[li2].u_col, (HighsInt)li2).second)
      ucol_unique = false;
  std::vector<uint8_t> link_consumed(src.links.size(), 0);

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
          return;
        }
        const size_t lj = (size_t)pit2->second;
        const size_t lp = di.is_col ? li : lj;  // z = lam_p + s*lam_q
        const size_t lq = di.is_col ? lj : li;
        const auto& L_p = src.links[lp];
        const auto& L_q = src.links[lq];
        const double s = di.scale;
        if (!formsProportional(L_p.expr_index, L_p.expr_value, L_q.expr_index,
                               L_q.expr_value, s)) {
          fail.where = "u_col";
          fail.link = (HighsInt)li;
          fail.kind = "dup-u-links-nonproportional-exprs";
          fail.col = lk.u_col;
          usable = false;
          return;
        }
        HighsLp::HighsSdLink m;
        HighsCDouble cstm = 0.0;
        if (!transformForm(L_p.expr_index, L_p.expr_value, m.expr_index,
                           m.expr_value, cstm)) {
          fail.where = "link-expr";
          fail.link = (HighsInt)lp;
          usable = false;
          return;
        }
        if (di.zlin.empty()) {
          // zeta fixed at zconst: the merged term is purely linear,
          // zconst * (C_p x) -- fold into the base (or vanish at 0).
          if (di.zconst == 0.0) {
            links_zero += 2;
          } else {
            for (size_t k = 0; k < m.expr_index.size(); ++k)
              base_acc[m.expr_index[k]] +=
                  HighsCDouble(di.zconst) * m.expr_value[k];
            base_cst += HighsCDouble(di.zconst) * cstm;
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
          return;
        }
        m.expr_shift = cstm;
        // expr bounds describe C_p x; q's stored bounds describe
        // C_q x = s*(C_p x) and rescale into the same space.
        double qelb, qeub;
        divBounds(L_q.expr_lb, L_q.expr_ub, s, qelb, qeub);
        safeIntersect(L_p.expr_lb, L_p.expr_ub, qelb, qeub, m.expr_lb,
                      m.expr_ub);
        // u bounds on zeta = lambda_p + s*lambda_q.
        sumScaledBounds(L_p.u_lb, L_p.u_ub, L_q.u_lb, L_q.u_ub, s, m.u_lb,
                        m.u_ub);
        // b_q == s * b_p exactly: with a b off by d the merged facets
        // C1/C2 would miss the term d * lambda_q.
        if (L_p.has_compl_form && L_q.has_compl_form) {
          if (cdoubleIsZero(HighsCDouble(L_q.compl_b) -
                            HighsCDouble(L_p.compl_b) * s) &&
              formsProportional(L_p.expr2_index, L_p.expr2_value,
                                L_q.expr2_index, L_q.expr2_value, s)) {
            HighsCDouble cst2 = 0.0;
            if (transformForm(L_p.expr2_index, L_p.expr2_value, m.expr2_index,
                              m.expr2_value, cst2)) {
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
          using PC = AffinePrimalMap::PoisonCause;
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
      return;
    }
    const auto& ue = uit->second;
    HighsLp::HighsSdLink out_lk;
    HighsCDouble cst = 0.0;
    if (!transformForm(lk.expr_index, lk.expr_value, out_lk.expr_index,
                       out_lk.expr_value, cst)) {
      // Expr unmappable: sound only if the term vanishes anyway.
      if (ue.lin.empty() && ue.constant == 0.0) {
        ++links_zero;
        continue;
      }
      fail.where = "link-expr";
      fail.link = (HighsInt)li;
      usable = false;
      return;
    }
    if (ue.lin.empty()) {
      // lambda fully fixed at c: the whole term is the linear base
      // contribution  c * expr_orig  (= c * (form + shift)), or zero.
      if (ue.constant == 0.0) {
        ++links_zero;
      } else {
        for (size_t k = 0; k < out_lk.expr_index.size(); ++k)
          base_acc[out_lk.expr_index[k]] +=
              HighsCDouble(ue.constant) * out_lk.expr_value[k];
        base_cst += HighsCDouble(ue.constant) * cst;
        ++links_folded;
      }
      continue;
    }
    // MIRROR OF THE lambda-FIXED BRANCH ABOVE, for the OTHER factor.
    //
    // z_p = lambda_p * (C_p x).  The branch above folds the term when the
    // LAMBDA factor recovers to a constant; this one folds it when the EXPR
    // factor does.  An empty transformed index list is exactly that condition
    // and not a proxy for it: transformForm pushes every column's affine
    // recovery through, a presolve-FIXED column recovers to a constant and so
    // lands in `cst` rather than in the index list.  (Equivalently, it is the
    // only way deriveSdBlockAndCorners can see e_lo == e_hi, since
    // formInterval derives a degenerate interval only when every column of
    // the form is individually fixed.)
    //
    // With the expr equal to the constant `cst`, z_p = cst * lambda_p is
    // LINEAR: it needs no McCormick estimator, no z column and no facet.
    // Compose with lambda's own affine recovery  lambda_p = ue.constant +
    // sum_k ue.lin[k].second * w_k  -- the exact mirror of what the branch
    // above does with the expr's form and shift.
    //
    // WHY THIS IS NOT TERM-DROPPING (the rule the coverage gate enforces):
    // the term is not discarded, it is MOVED into the base form, exactly and
    // at every feasible point.  Only a term we cannot ESTIMATE may not be
    // dropped; this one we can represent exactly.
    //
    // Leaving it un-folded was not unsound -- the resulting facets over a
    // degenerate box are exact -- but it spent a z column and two redundant
    // facets per link, and, because corners are assembled from the surviving
    // link list, put the pair into every corner row as well.
    if (out_lk.expr_index.empty()) {
      if (double(cst) == 0.0) {
        // z_p is identically zero whatever lambda does.
        ++links_zero;
      } else {
        base_cst += cst * ue.constant;
        for (const auto& t : ue.lin)
          base_acc[t.first] += cst * t.second;
        ++links_expr_folded;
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
        return;
      }
      out_lk.u_col = -1;  // sentinel: single-column consumers bail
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
    // Compl-substituted estimator data: OPTIONAL candidates, so an
    // unmappable D_i y form just drops them for this link (sound --
    // unlike term-dropping).
    if (lk.has_compl_form) {
      HighsCDouble cst2 = 0.0;
      if (transformForm(lk.expr2_index, lk.expr2_value, out_lk.expr2_index,
                        out_lk.expr2_value, cst2)) {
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

// links_kept == 0 with every link accounted for (zero/folded) is NOT a
// failure: all bilinear terms provably vanished (lambda fixed at 0) or
// folded into the base, so lin_sd DEGENERATES TO THE PURELY LINEAR ROW
//   base(v) >= -base_const
// over presolved columns -- valid outright, no z, no block, no EF.
// Keep the template with EMPTY links as the carrier; the rows delivery
// appends the base row and nothing else arms (separator and gate both
// key on links).  Measured population: most of the 21 formerly
// DISABLED instances (neos-1109824 809/809 zero, sorrell3 126k/126k).
// ... and the same case one more time: `src.links.empty()` means the template
// was BUILT with no bilinear terms (no lower-level row mentions a leader
// variable), so lin_sd is the purely linear base row from the outset --
// exactly the same delivered object as the all-links-vanished case above,
// reached without presolve having to remove anything.  Without that arm the
// mapped base form is computed and then dropped on the floor, and the root
// delivery sees an EMPTY presolved template.
//
// The base form is summed in double-double; lin_sd reads  base'w + sum_p z_p
// >= -base_const, so each coefficient is rounded with its residual paid on
// the side -base_const over the presolved column box [lower, upper]
// (highsRoundCoefficientOverBox), and base_const is rounded up.  A
// coefficient on a free column that is not a double disables the template.
void SdTemplateRemapper::publish(HighsLp::HighsSdTemplate& dst,
                                 const std::vector<double>& lower,
                                 const std::vector<double>& upper) {
  if (usable &&
      (links_kept > 0 ||
       (src.aggregate_root &&
        (links_zero + links_folded + links_expr_folded > 0 ||
         src.links.empty())))) {
    out.base_index.clear();
    out.base_value.clear();
    HighsCDouble side = -(base_cst + src.base_const);
    for (const auto& t : base_acc) {
      // Same rule as transformForm: keep every nonzero.
      double a = 0.0;
      if (!highsRoundCoefficientOverBox(t.second, lower[t.first],
                                        upper[t.first], HighsCutSense::kGe, a,
                                        side)) {
        usable = false;
        fail.where = "base";
        fail.kind = "inexact-on-free-column";
        fail.col = t.first;
        return;
      }
      if (a == 0.0) continue;
      out.base_index.push_back(t.first);
      out.base_value.push_back(a);
    }
    out.base_const = -highsRoundCutRhs(side, HighsCutSense::kGe);
    dst = std::move(out);
  }
}

void SdTemplateRemapper::report(const HighsLogOptions& log_options,
                               const HighsLp::HighsSdTemplate& dst) const {
  // Always-on disable report for the root-aggregation carrier: the user
  // decision on this path is "no SD rows at all when presolve breaks the
  // template, but MEASURE how often that happens" (docs/sd_aggregation.md).
  if (src.aggregate_root && !usable)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] template DISABLED by presolve: form %s "
                 "(link %d) mechanism %s first-offending-origcol %d; no "
                 "root aggregation\n",
                 fail.where ? fail.where : "unknown", (int)fail.link,
                 fail.kind ? fail.kind : "unknown", (int)fail.col);
  else if (src.aggregate_root && links_kept == 0 &&
           links_zero + links_folded + links_expr_folded > 0)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] all %d link(s) vanished under presolve "
                 "(%d zero, %d lambda-folded, %d expr-folded); lin_sd "
                 "degenerates to a LINEAR row\n",
                 (int)(links_zero + links_folded + links_expr_folded),
                 (int)links_zero, (int)links_folded, (int)links_expr_folded);
  // PARTIAL collapse was previously invisible: the line above fires only
  // when EVERY link vanishes (and the [sd-remap] stderr breakdown that once
  // showed it went with its log switch in the knob cull).
  // That is why a whole class of foldable links went unnoticed.  Report it
  // whenever anything collapsed.
  else if (src.aggregate_root && links_kept > 0 &&
           links_zero + links_folded + links_expr_folded > 0)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] %d of %d link(s) collapsed to linear "
                 "(%d zero, %d lambda-folded, %d expr-folded); %d bilinear "
                 "link(s) reach the EF\n",
                 (int)(links_zero + links_folded + links_expr_folded),
                 (int)src.links.size(), (int)links_zero, (int)links_folded,
                 (int)links_expr_folded, (int)links_kept);
}
}  // namespace


void HighsMipSolverData::remapSdTemplate() {
  const auto& src = mipsolver.orig_model_->bilevel_.sd_template;
  auto& dst = presolvedModel.bilevel_.sd_template;

  // Push the ORIGINAL template's forms through the affine postsolve map into presolved-space column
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
  // base_index/base_value and links, which are conditionally dropped when
  // their transform fails. Starting from a copy would leave the
  // ORIGINAL-space version of any such field in place on the failure path --
  // trading a missing-scalar bug for a stale-index bug, which is the far worse
  // of the two. Fresh-build plus explicit assignment of every scalar
  // (aggregate_root, base_const) is the right idiom for this one.
  // Same liveness rule as the call-site gate in runMipPresolve: a template
  // with a base form but no links still has to be pushed through the affine
  // map, because its base_index is exactly what the root delivery appends.
  // Guarding on `!src.links.empty()` here sent a base-only template to the
  // clear-everything fallback below -- sound (nothing is delivered) but it
  // threw away a perfectly mappable row, and it left the ACTUAL hazard in
  // place whenever the call-site gate had already let such a template
  // through unmapped.
  if (!src.links.empty() || !src.base_index.empty()) {
    dst = HighsLp::HighsSdTemplate();
    SdTemplateRemapper remap(src);
    if (!remap.buildAffineMap(postSolveStack)) {
      if (src.aggregate_root)
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                     "[sd-root-agg] template DISABLED by presolve (affine map "
                     "unavailable); no root aggregation\n");
      return;
    }
    remap.mapBaseForm();
    remap.mapRowChannel();
    remap.publish(dst, presolvedModel.col_lower_, presolvedModel.col_upper_);
    // The remap only ever DROPS links relative to the original template
    // (see the CONTRACT on HighsSdTemplate::links); a grown count would
    // mean a consumer-visible index-space invention.
    assert(dst.links.size() <= src.links.size());
    remap.report(mipsolver.options_mip_->log_options, dst);
    return;
  }

  // Fell through: a template with neither links nor a base form (the -R
  // carrier before anything is filled in).  There is nothing to map, so the
  // presolved copy is empty.  (A failed affine transform above also leaves
  // it empty: nothing sound can be salvaged per-link -- dropping a link
  // whose columns were transformed drops a bilinear TERM, and an incomplete
  // sum is not a valid inequality.)  Template consumers read the SOLVING
  // model only and have no fallback to orig_model_, so an empty template
  // means they stay silent rather than reverting to original-space indices.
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
  // A node closed without an LP answer keeps its bound (noteUnsolvedNode).
  const double unsolved_lb = unsolved_node_lb_.load(std::memory_order_relaxed);
  if (unsolved_lb < new_lower_bound) new_lower_bound = unsolved_lb;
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
  // The work of the master's joint LP: a node relaxation without one counts
  // its node work in its own cumulativeWork(), which is not included.
  mipsolver.callback_->data_out.synthetic_ticks =
      mipsolver.mipdata_->getLp().effort();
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

void HighsMipSolverData::queryExternalSolution(
    const double mipsolver_objective_value,
    const ExternalMipSolutionQueryOrigin external_solution_query_origin) {
  assert(!mipsolver.submip);
  HighsCallback* callback = mipsolver.callback_;
  // Two consumers share this dispatcher.  The solver-driven heuristic hook
  // (beers/mip/HighsMipHeuristicHook.h) is invoked at the four seed-publishing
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
  // Root lambda overlay (bilevel_root_dual_overlay, HighsRootPrimal.cpp)
  if (use_hook) rootLambdaOverlayAtHook(external_solution_query_origin);
  const bool use_callback =
      !use_hook && callback->user_callback &&
      callback->active[kCallbackMipUserSolution];
  if (use_hook || use_callback) {
    setCallbackDataOut(mipsolver_objective_value);
    callback->data_out.external_solution_query_origin =
        external_solution_query_origin;
    callback->data_out.mip_node_depth =
        external_solution_query_origin == kExternalMipSolutionQueryOriginDive
            ? usersol_query_depth_
            : 0;
    // Publish an LP relaxation point, postsolved to the original model
    // space, so an external heuristic can warm-start from it: the PLAIN
    // root LP optimum at the first-root-LP call point, the current LP
    // point at each incumbent-less root separation round, the
    // cut-strengthened root point at the end-of-root origin, and -- with
    // BEERS_USERSOL_NODE_FREQ = K > 0 -- the node LP point at every K-th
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
      // A seed from an LP that did not finish is an interrupted simplex
      // iterate, not a relaxation point (see firstlp_solved_): run the
      // heuristics without a seed instead.
      if (firstlp_solved_) publish_src = &firstlpsol;
    } else if (external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginEvaluateRootNode4 &&
               rootlpsol.size() == static_cast<size_t>(mipsolver.numCol())) {
      if (rootlp_solved_) publish_src = &rootlpsol;
    } else if (external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginDive ||
               external_solution_query_origin ==
                   kExternalMipSolutionQueryOriginRootSepaRound) {
      // node cadence already applied by possiblyQueryExternalSolutionAtNode;
      // the root separation round publishes the round's re-solved LP point
      const std::vector<double>& lpsol =
          usersol_node_point_ ? *usersol_node_point_ : getLp().colValues();
      if (lpsol.size() == static_cast<size_t>(mipsolver.numCol()))
        publish_src = &lpsol;
    }
    if (publish_alt_seed && publish_src) {
      // Second root point: the optimum of the SD root block's first LP
      // (presolved model + corner rows), in the same column space.  Weaker
      // bound -- the appended aggregated row is what lifts it -- but a
      // vertex that dense row has NOT displaced, and vertex (not bound) is what the root heuristics
      // warm-start from.  Published alongside, never instead of, the
      // primary root point; the bilevel side runs its seed-dependent
      // producers from both and keeps the better OBJECTIVE.
      publish_alt_src =
          sd_first_lp_sol.size() == static_cast<size_t>(mipsolver.numCol())
              ? &sd_first_lp_sol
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

    // Take the certifier down again, and charge the elapsed time, even if the
    // invocation leaves by exception.  The bilevel hook adapter catches its
    // own heuristics, but callbackAction runs arbitrary EXTERNAL user code
    // with no catch anywhere between here and the search.  A leaked certifier
    // pointer would stay armed for every later callback of any type, and the
    // uncharged time would silently un-account the heuristics in the solving
    // report.  Scoped tightly around the invocation so the charging boundary
    // is exactly what it was: the certification/addIncumbent tail below is
    // still outside it.
    //
    // Split the callback wall time by origin so the solving report can charge
    // the root heuristics (root call points) separately from the node-level
    // heuristics (Dive origin, fired every K-th open node).  Lumping both into
    // one "root heuristics" counter mis-attributed several seconds of NODE
    // heuristic work to the root -- see the solving-report accounting in
    // HighsMipSolver::cleanupSolve.
    struct CallbackInvocationScope {
      HighsMipSolverData& data;
      HighsCallback* cb;
      ExternalMipSolutionQueryOrigin origin;
      double t0;
      ~CallbackInvocationScope() {
        const double dt = data.mipsolver.timer_.read() - t0;
        cb->data_in.user_solution_certifier = nullptr;
        cb->data_in.user_solution_certifier_data = nullptr;
        data.user_solution_cb_time_ += dt;
        if (origin == kExternalMipSolutionQueryOriginDive)
          data.user_solution_cb_node_time_ += dt;
      }
    };
    bool interrupt = false;
    {
      CallbackInvocationScope _cb_scope{*this, callback,
                                        external_solution_query_origin,
                                        mipsolver.timer_.read()};
      if (use_hook) {
        // Effective original-column boxes (computeEffectiveOrigBounds):
        // computed once, at the first hook call of the solve (normally
        // kFirstRootLp) and only from the FIRST presolve -- never after a
        // restart, whose presolve has seen cutoff-driven fixings.  Published
        // only while the solving model still carries complementarity pairs:
        // once the last pair is gone, dual reductions are open again and the
        // boxes are no longer feasibility-valid for what follows.
        if (!eff_orig_bounds_computed_) {
          if (numRestarts == 0)
            computeEffectiveOrigBounds();
          else
            eff_orig_bounds_computed_ = true;  // too late: publish nothing
        }
        const bool pairs_alive = !mipsolver.model_->bilevel_.pairs.empty() ||
                                 !mipsolver.model_->bilevel_.row_pairs.empty();
        const bool publish_eff =
            pairs_alive && !eff_orig_col_lower_.empty() &&
            eff_orig_col_lower_.size() ==
                static_cast<size_t>(mipsolver.orig_model_->num_col_);
        callback->data_out.effective_col_lower =
            publish_eff ? &eff_orig_col_lower_ : nullptr;
        callback->data_out.effective_col_upper =
            publish_eff ? &eff_orig_col_upper_ : nullptr;
        callback->mip_heuristic_hook->runHeuristics(
            call_point, callback->data_out, callback->data_in);
        callback->data_out.effective_col_lower = nullptr;
        callback->data_out.effective_col_upper = nullptr;
      } else {
        interrupt = callback->callbackAction(kCallbackMipUserSolution,
                                             "MIP User solution");
      }
    }
    // NO header re-print here.  A root-call-point invocation may write its own
    // log block (the bilevel root heuristics table) between two tree display
    // lines, and this used to reset num_disp_lines so the header came back as
    // a section break.  In practice that is the ONLY thing that duplicated the
    // header -- a solve rarely reaches the 20-row cadence -- so the table
    // header appeared twice for no information gain.  The heuristics table is
    // self-labelling; the tree columns do not need re-announcing after it.
    // (user_printed_log still carries the signal for anything else that wants
    // to know the callback printed.)
    assert(!interrupt);
    if (callback->data_in.user_has_solution) {
      // The armed point still has to be certified -- but if the callback
      // already certified this very point through trySolution, the cached
      // verdict answers for it and the repair LP is not solved twice.
      if (!certifyUserSolution(callback->data_in.user_solution)) return;
      const bool print_display_line = true;
      const bool is_user_solution = true;
      // The certified objective is in the original space; the incumbent's
      // objective is in the current (presolved) model, without its offset.
      const double user_solution_objective_value =
          double(HighsInt(mipsolver.orig_model_->sense_)) *
              user_solution_cert_.objective -
          mipsolver.model_->offset_;
      const double repair_residual = user_solution_cert_.repair_residual;
      // The lane the callback named, or the generic user-solution source
      // when it named none (every non-bilevel callback, and any bilevel lane
      // that has no letter of its own).
      const int user_src = callback->data_in.user_solution_source;
      const int solution_source =
          (user_src > kSolutionSourceNone && user_src < kSolutionSourceCount)
              ? user_src
              : int(kSolutionSourceUserSolution);
      // A user bilevel heuristic names its own tree-table letter.
      if (solution_source == kSolutionSourceBilevelUser)
        user_source_letter_ = callback->data_in.user_solution_letter
                                  ? callback->data_in.user_solution_letter
                                  : 'E';
      const bool added = addIncumbent(
          user_solution_cert_.reduced, user_solution_objective_value,
          solution_source, print_display_line, is_user_solution);
      // A user-submitted repair reports whether the incumbent gate took it.
      // For built-in heuristic candidates that detail is verbose-only; the
      // tree table already shows the source of accepted incumbents.
      if (user_solution_cert_.repaired) {
        if (added) {
          ++lambda_cleanup_.repair_accepted_;
          if (reportCandidate(mipsolver)) {
            highsLogUser(mipsolver.options_mip_->log_options,
                         HighsLogType::kInfo,
                         "%s with objective %g accepted "
                         "after re-deriving its duals at the fixed primal point "
                         "(stationarity residual %.4g)\n",
                         internalHeuristicCandidate(mipsolver)
                             ? "Heuristic candidate" : "User-supplied solution",
                         user_solution_objective_value, repair_residual);
          }
        } else if (reportCandidate(mipsolver)) {
          highsLogUser(mipsolver.options_mip_->log_options,
                       HighsLogType::kWarning,
                       "%s with objective %g had its duals "
                       "re-derived (stationarity residual %.4g) but was not "
                       "taken by the incumbent gate (not improving, or its "
                       "complementarity re-check failed)\n",
                       internalHeuristicCandidate(mipsolver)
                           ? "Heuristic candidate" : "User-supplied solution",
                       user_solution_objective_value, repair_residual);
        }
      }
    }
  }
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
