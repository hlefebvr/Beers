/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsMipSolverData.h; modified for Beers.

#ifndef HIGHS_MIP_SOLVER_DATA_H_
#define HIGHS_MIP_SOLVER_DATA_H_

#include <array>
#include <atomic>
#include <cstdint>
#include <deque>
#include <map>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

#include "mip/HighsCliqueTable.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDebugSol.h"
#include "mip/HighsDomain.h"
#include "mip/HighsImplications.h"
#include "beers/mip/ComplProbeState.h"
#include "beers/mip/CutGlobalizeState.h"
#include "beers/mip/LambdaCleanup.h"
#include "beers/mip/LambdaProbe.h"
#include "beers/mip/Forward.h"
#include "beers/mip/PairRestartState.h"
#include "beers/mip/RootPrimalState.h"
#include "beers/mip/SdRootState.h"
#include "beers/mip/UserSolutionState.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsNodeQueue.h"
#include "mip/HighsObjectiveFunction.h"
#include "mip/HighsPrimalHeuristics.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "mip/HighsSearch.h"
#include "mip/HighsSeparation.h"
#include "parallel/HighsParallel.h"
#include "presolve/HighsPostsolveStack.h"
#include "presolve/HighsSymmetry.h"
#include "util/HighsTimer.h"

#include "beers/mip/ProbeSideThread.h"

struct HighsPrimaDualIntegral {
  double value;
  double prev_lb;
  double prev_ub;
  double prev_gap;
  double prev_time;
  void initialise();
};

enum MipSolutionSource : int {
  kSolutionSourceNone = -1,
  kSolutionSourceMin = kSolutionSourceNone,
  //  kSolutionSourceInitial, // 0
  kSolutionSourceBranching,           // B
  kSolutionSourceCentralRounding,     // C
  kSolutionSourceFeasibilityPump,     // F
  kSolutionSourceHeuristic,           // H
  kSolutionSourceShifting,            // I
  kSolutionSourceFeasibilityJump,     // J
  kSolutionSourceSubMip,              // L
  kSolutionSourceEmptyMip,            // P
  kSolutionSourceRandomizedRounding,  // R
  kSolutionSourceSolveLp,             // S
  kSolutionSourceEvaluateNode,        // T
  kSolutionSourceUnbounded,           // U
  kSolutionSourceUserSolution,        // X
  kSolutionSourceZiRound,             // Z
  kSolutionSourceTrivialL,            // l
  kSolutionSourceTrivialP,            // p
  kSolutionSourceTrivialU,            // u
  kSolutionSourceTrivialZ,            // z
  // Fork additions: the bilevel heuristic lanes.  Upstream routes every
  // injected point through kSolutionSourceUserSolution ("X"), which answers
  // "a callback supplied this" but not WHICH lane -- and the lanes are the
  // question a bilevel log has to answer.  Letters are chosen from the free
  // ones: "C" is taken by central rounding (and fires: 82 occurrences in the
  // 62k-log archive) and "P" by the empty-MIP source, so the mnemonic pair
  // was unavailable.  Root and node runs of a lane share a letter -- the
  // tree table's node count already separates them.
  kSolutionSourceBilevelCompletion,   // G -- greedy follower completion
  kSolutionSourceBilevelPolish,       // O -- polish of a completion point
  kSolutionSourceBilevelPadm,         // A -- PADM (ADM alternation)
  // Not a heuristic lane: the lambda-cleanup overlay accepted at a gap-zero
  // node (HighsSearch::branch, via LambdaCleanup).  It shared "B" with
  // upstream's strong-branching byproduct, which made the fork's own
  // contribution unmeasurable -- "B" owns the final primal on 76 of 434
  // instances and improves on the root by a median 6.3%, with no way to say
  // how much of that is ours.  "D" because lambda are the duals it repairs.
  kSolutionSourceBilevelLambdaOverlay,  // D
  // Dual-vertex search (bilevel_dvs_seeded, beers/core/dual_vertex_search): walks
  // pivots of the follower's dual polyhedron from a root point.
  kSolutionSourceBilevelVertex,  // W
  // Complementarity RINS (bilevel_clns, RootPrimal.cpp): pins the pairs the
  // incumbent and the root LP agree on and searches the restricted pair tree.
  // It publishes through a HighsSearch dive, so before this letter existed it
  // arrived as upstream's generic kSolutionSourceHeuristic ("H") and was
  // indistinguishable from a stock HiGHS heuristic -- on the 434-instance
  // rpv2-300 run "H" owned the node-0 incumbent on 45 instances, 33 of them
  // CLNS and 12 upstream, so neither the tree table nor a log parser could
  // attribute it.  "N" for LNS; every other bilevel lane already has a letter
  // (G/O/A/W/D) and this was the only one left sharing.
  kSolutionSourceBilevelComplRins,  // N
  kSolutionSourceCleanup,
  // A user-registered bilevel heuristic (beers/core/
  // bilevel_heuristic.h).  Its letter is chosen per heuristic
  // (HeuristicSchedule::source_letter, default "E" for external) and travels with the
  // armed point (HighsCallbackInput::user_solution_letter), so the code is
  // not a constant: see MipDisplay::user_source_letter_.  Placed AFTER
  // kSolutionSourceCleanup so the -V "Src:" key, which lists
  // [0, kSolutionSourceCleanup), is
  // unchanged -- the user letters are not built-in sources.
  kSolutionSourceBilevelUser,
  kSolutionSourceCount
};

// A node count as the MIP log prints it (defined in HighsMipSolverData.cpp,
// used by the tree snapshot of beers/mip/MipSolverDataTreeSnapshot.cpp).
std::array<char, 22> convertToPrintString(int64_t val);

#include "beers/mip/MipCounters.h"
#include "beers/mip/MipDisplay.h"
#include "beers/mip/MipLimits.h"
#include "beers/mip/MipSolverDataTypes.h"

static_assert(beers::mip::MipDisplay::kNoIncumbentSource ==
                  kSolutionSourceNone,
              "MipDisplay starts incumbent_source_ at kSolutionSourceNone");

struct HighsMipSolverData {
  HighsMipSolver& mipsolver;

  std::deque<HighsLpRelaxation> lps;
  std::deque<HighsCutPool> cutpools;
  std::deque<HighsConflictPool> conflictpools;
  std::deque<HighsDomain> domains;
  std::deque<HighsPseudocost> pseudocosts;
  // Beers tallies that are only incremented and reported (see MipCounters).
  // Declared BEFORE workers: worker destructors flush the separator totals
  // into it, so it must be destroyed after the workers deque.
  beers::mip::MipCounters counters_;
  std::deque<HighsMipWorker> workers;
  bool parallel_lock;

  // The shared regime of the complementarity node cuts: the globalization
  // kill-switch and the cut-usefulness detector (see CutGlobalizeState).
  beers::mip::CutGlobalizeState cut_globalize_;
  // True exactly while evaluateRootNode runs (set around the single call in
  // HighsMipSolver::run, so mid-eval restarts stay inside the window).  The
  // reliable root-vs-node signal for separators: num_nodes is only flushed
  // after a plunge completes and reads 0 for the entire first plunge.
  // Written serially before workers start; workers only read.
  bool root_eval_active_ = false;
  // State of the Beers log table and progress display (see MipDisplay).
  beers::mip::MipDisplay display_;
  void publishTreeSnapshot(int solution_source, int64_t unflushed_nodes);

  HighsPrimalHeuristics heuristics;
  HighsCliqueTable cliquetable;
  HighsImplications implications;
  HighsRedcostFixing redcostfixing;
  HighsObjectiveFunction objectiveFunction;
  presolve::HighsPostsolveStack postSolveStack;
  HighsPresolveStatus presolve_status;
  HighsLp presolvedModel;
  bool cliquesExtracted;
  bool rowMatrixSet;
  bool analyticCenterComputed;
  HighsModelStatus analyticCenterStatus;
  bool detectSymmetries;
  HighsInt numRestarts;
  HighsInt numRestartsRoot;
  HighsInt numCliqueEntriesAfterPresolve;
  HighsInt numCliqueEntriesAfterFirstPresolve;

  std::vector<HighsInt> ARstart_;
  std::vector<HighsInt> ARindex_;
  std::vector<double> ARvalue_;
  std::vector<double> maxAbsRowCoef;
  // Smallest nonzero |coefficient| per row, computed alongside maxAbsRowCoef.
  // 0.0 for an empty row (no coefficients at all); used only to form the
  // dynamism ratio max/min that guards the complementarity propagator against
  // numerically hostile big-M-style rows (propagation_hardening.md item 4).
  std::vector<double> minAbsRowCoef;
  std::vector<uint8_t> rowintegral;
  std::vector<HighsInt> uplocks;
  std::vector<HighsInt> downlocks;
  std::vector<HighsInt> integer_cols;
  std::vector<HighsInt> implint_cols;
  std::vector<HighsInt> integral_cols;
  std::vector<HighsInt> continuous_cols;

  HighsSymmetries symmetries;
  std::shared_ptr<const StabilizerOrbits> globalOrbits;

  double feastol;
  double epsilon;
  double heuristic_effort;
  int64_t dispfreq;
  std::vector<double> analyticCenter;
  std::vector<double> firstlpsol;
  std::vector<double> rootlpsol;
  // The state of the user-solution path: the node cadence of the query,
  // the node points deferred to the main thread, the effective boxes
  // published to the heuristic hook and the certification of user
  // solutions with its cleanup worker (see UserSolutionState).
  beers::mip::UserSolutionState user_solutions_;
  double firstlpsolobj;
  HighsBasis firstrootbasis;
  double rootlpsolobj;
  // The state of the strong-duality root rows between presolve and the
  // root: rows delivered, the plain LP's point, the first LP's basis and
  // cost that seed the root LP (see SdRootState).
  beers::mip::SdRootState sd_root_;
  // Root LP snapshot for complementarityPropagateRootRedcost and the
  // probe (see ComplRootSnapshot).
  beers::mip::ComplRootSnapshot compl_root_;
  // True while evaluateRootLp's clock is running (nesting counter: the root
  // LP loop re-enters through resolveLp).
  int in_root_lp_eval_ = 0;
  // The state of the Beers primal heuristics: the guessed-cutoff sub-MIP's
  // schedule and memory, the candidate one-opt's columns, the
  // complementarity LNS effort meter, offered-point count and flag (see
  // RootPrimalState).
  beers::mip::RootPrimalState root_primal_;
  // Fills user_solutions_.eff_orig_col_lower_ / _upper_: the effective
  // original-space column boxes for the heuristic hook.
  void computeEffectiveOrigBounds();
  // State of the complementarity pair probe (complementarityRootProbe and
  // its passes): gate, budgets, tallies, probe LP and the results carried
  // between passes.
  beers::mip::ComplProbeState compl_probe_;

  // λ-cleanup (bilevel_dual_cleanup): precomputed float-set/row-closure
  // structure plus cumulative stats. Rebuilt by runSetup after every
  // (re)presolve; each search's node relaxation owns its persistent cleanup
  // LP (see LambdaCleanupWorker), keyed to this structure's generation.
  beers::mip::LambdaCleanup lambda_cleanup_;
  // lambda-side node probing (bilevel_lambda_probing): the pair dual-column map,
  // rebuilt by runSetup after every (re)presolve.
  beers::mip::LambdaProbe lambda_probe_;
  // bilevel_root_dual_overlay (default on, root primal stack): the lambda overlay of
  // HighsSearch's node evaluation, run on the ROOT LP point (global domain)
  // right before the first-root-LP and end-of-root heuristic call points, so
  // an overlay incumbent -- the tree's node-0 "D" -- is in hand before the
  // root portfolio / fallback spend anything.  Own cleanup worker
  // (persistent LP, warm across the two calls).
  beers::mip::LambdaCleanupWorker root_overlay_worker_;
  // cost of the instance's root LP: the main LP's cumulative simplex ticks
  // at the end of the first round's root LP plus sd_root_.root_seed_ticks_
  // (a cold solve done elsewhere for a seeded root); kept across restarts
  double firstlp_ticks_ = 0.0;
  // The LP that produced firstlpsol / rootlpsol finished (scaledOptimal):
  // false when it stopped early (time limit, iteration limit, error) and
  // its column values are an interrupted simplex iterate, not a relaxation
  // point.  Gates the root lambda overlay and the root heuristic seeds.
  bool firstlp_solved_ = false;
  bool rootlp_solved_ = false;
  // Simplex ticks of the certification repair LPs (repair_lp_ and the cold
  // solves that rebuild it, transformNewIntegerFeasibleSolution), so a
  // heuristic that publishes can charge its certification
  // deterministically: complementarityLns charges the deltas to its effort
  // meter, the root lambda overlay prints them.  Cumulative; written on the
  // solving thread with the parallel lock off.
  double repair_ticks_ = 0.0;
  // tick cap of the next certification repair LP (kHighsInf = none); set
  // around rootLambdaOverlay's addIncumbent only, consumed (reset) at the
  // top of the next transformNewIntegerFeasibleSolution
  double repair_tick_cap_ = kHighsInf;
  // The certification repair LP of transformNewIntegerFeasibleSolution, kept
  // across repairs: orig_model_ with
  // integrality and bilevel_.pairs / row_pairs cleared, created on the first
  // repair and rebuilt when it holds no basis, a warm solve is lost, or a
  // bound change fails.  orig_model_ is fixed over this object's lifetime
  // (set once in init(), restarts re-presolve model_ only), so the LP never
  // goes stale; each repair sets its bounds and re-solves warm from the
  // held basis.
  // An LP on its own solver object (beers/lp_iface/BeersObjectLp.h).
  std::unique_ptr<BeersObjectLp> repair_lp_;
  // ticks of repair_lp_'s last optimal cold solve, the yardstick of its warm
  // solves
  double repair_cold_ticks_ = 0.0;
  void rootLambdaOverlay(const std::vector<double>& sol, const char* origin);
  // the overlay's dispatch at the heuristic hook call points
  void rootLambdaOverlayAtHook(ExternalMipSolutionQueryOrigin origin);
  // bilevel_clns ladder at the top of runRootHeuristicsPass; true = the
  // solver's limits were hit (the caller returns)
  bool runComplementarityLnsLadder(HighsMipWorker& worker);
  // The incumbent-triggered restart's yardstick: the share of the gap at
  // tree start the incumbent must close (pairIncumbentRestartDue); a
  // guessed-cutoff point asks for its restart on the same share of the gap
  // at its call.  0.10 fires on 13 instances and hurts.
  static constexpr double kIncumbentRestartGapShare = 0.25;
  // The guessed-cutoff sub-MIP (RootPrimal.cpp), called from the tree
  // search: on the serial tree's worker, and in the asynchronous tree on
  // worker 0 only, which passes the tree's stop flag (tree_stop).  It runs
  // when the solve's LP work (iterations outside heuristics) has reached
  // root_primal_.guessed_cutoff_next_work_, which each call moves on (-1:
  // the first milestone).
  void runGuessedCutoffSubMip(HighsMipWorker& worker,
                              const std::atomic<bool>* tree_stop = nullptr);
  // Serves the guessed-cutoff restart request
  // (pair_restart_.guessed_cutoff_ub) where the incumbent trigger is
  // checked; true when it is served, which drops the request.
  bool consumeGuessedCutoffRestart();
  // The guessed-cutoff sub-MIP applies: bilevel_guessed_cutoff_submip on, a
  // main MIP with integer columns and pairs.
  bool guessedCutoffApplies() const;
  // Candidate one-opt (bilevel_candidate_one_opt, RootPrimal.cpp):
  // before a candidate point is offered, every integer column with an
  // objective cost that no complementarity pair holds and that is in no row
  // of a row pair moves towards its cheaper bound as far as its rows allow.
  // The columns and the offer flag are in root_primal_; setupCandidateOneOpt
  // rebuilds the columns at every runSetup.
  void setupCandidateOneOpt();
  // The moved point of sol, when it is cheaper than sol and than upper.
  bool candidateOneOpt(const std::vector<double>& sol, double solobj,
                       double upper, std::vector<double>& moved,
                       double& moved_obj) const;
  // The ladder's row in the root Heuristics table, printed where the ladder
  // RUNS: after the chain's table, before the complementarity probe.
  void printComplementarityLnsRow(double ub_before, double secs) const;
  // Runs the certification gate on a candidate user solution and returns
  // whether it passed; a rejection is reported (once per candidate) exactly
  // where the old single-shot path reported it.  Result cached in
  // user_solutions_.user_solution_cert_ for the arming pass that follows.
  bool certifyUserSolution(const std::vector<double>& user_solution);
  // Trampoline for HighsCallbackInput::user_solution_certifier (the callback
  // header cannot see the MIP solver's types).
  static bool userSolutionCertifierCallback(void* mipdata,
                                            const std::vector<double>& sol);

  // --- Asynchronous tree search (pair models, bilevel_parallel_tree) ---
  // The incumbent objective is the ONE shared fact the enumeration tree
  // consumes at every node, so it travels lock-free and immediately: a
  // worker that accepts a solution publishes the tightened limits here
  // (HighsMipWorker::addIncumbent) and every worker's HighsSearch reads the
  // minimum of its own copy and these (getUpperLimit / getOptimalityLimit).
  // The solution itself, and everything the incumbent bookkeeping touches
  // (root reduced-cost tightenings, queue bounding), waits
  // for the next pause, where the usual serial addIncumbent runs.  Mutable:
  // workers hold a const reference to this object.
  // The tree memory limit and the free-memory floor with their latches
  // (see MipLimits).  memoryStop: the sticky stop of checkLimits;
  // freeMemoryFloorReached: the rate-limited free-memory reading;
  // asyncTreeMemoryReached: the worker-side half of the tree memory limit
  // in the asynchronous tree.
  beers::mip::MipLimits limits_;
  bool memoryStop() const;
  bool freeMemoryFloorReached() const;
  bool asyncTreeMemoryReached() const;
  mutable std::atomic<double> async_upper_limit_{kHighsInf};
  mutable std::atomic<double> async_optimality_limit_{kHighsInf};
  // Whether the atomics above are in use: only the ASYNCHRONOUS tree search
  // shares incumbent limits between workers mid-round.  The barrier loop
  // (models without pairs) keeps
  // upstream's semantics -- each worker prunes against its own copy until
  // the round's sync -- which is what makes its per-seed node counts
  // reproducible and equal to the simulated replay.  Set by the tree driver
  // before any worker runs.
  bool async_limits_live_ = false;
  void publishAsyncLimits(double upper_limit, double optimality_limit) const {
    if (!async_limits_live_) return;
    double cur = async_upper_limit_.load(std::memory_order_relaxed);
    while (upper_limit < cur &&
           !async_upper_limit_.compare_exchange_weak(cur, upper_limit)) {
    }
    cur = async_optimality_limit_.load(std::memory_order_relaxed);
    while (optimality_limit < cur &&
           !async_optimality_limit_.compare_exchange_weak(cur,
                                                          optimality_limit)) {
    }
  }
  // The smallest lower bound of a node the tree closed without an LP answer
  // (a fully fixed node that no LP solve answered, bilevel_simplex_solver
  // =beers-lp: HighsSearch::branch); the global lower bound never exceeds
  // it, and an exhausted tree with an incumbent above it does not end
  // Optimal (HighsMipSolver::cleanupSolve).  kHighsInf: none.
  std::atomic<double> unsolved_node_lb_{kHighsInf};
  void noteUnsolvedNode(double lb) {
    double cur = unsolved_node_lb_.load(std::memory_order_relaxed);
    while (lb < cur && !unsolved_node_lb_.compare_exchange_weak(
                           cur, lb, std::memory_order_relaxed)) {
    }
  }
  // The complementarity branching-point strategy's per-solve state (the
  // "auto" face-canonical decision; see ComplementarityBranching.h)
  // and the engine's statistics of the strategy points.
  beers::mip::ComplBranchPointSolveState compl_branch_point_;
  beers::mip::ComplBranchPointStats compl_branch_point_stats_;

  HighsInt numintegercols;
  HighsInt maxTreeSizeLog2;

  HighsCDouble pruned_treeweight;
  double avgrootlpiters;
  double disptime;
  double last_disptime;
  int64_t firstrootlpiters;
  // num_nodes, num_leaves and the total/heuristic/strong-branching LP
  // iteration counters are atomic: in the asynchronous tree a worker
  // flushes its statistics into them (HighsSearch::flushStatistics, under
  // the driver's stats lock) while the other workers read them unlocked for
  // their work budgets (strong branching, heuristic effort, node limits, the
  // cut-usefulness detector).  A plain int64_t there was a data race.
  std::atomic<int64_t> num_nodes;
  std::atomic<int64_t> num_leaves;
  int64_t num_leaves_before_run;
  int64_t num_nodes_before_run;
  int64_t total_repair_lp;
  int64_t total_repair_lp_feasible;
  int64_t total_repair_lp_iterations;
  std::atomic<int64_t> total_lp_iterations;
  std::atomic<int64_t> heuristic_lp_iterations;
  int64_t sepa_lp_iterations;
  std::atomic<int64_t> sb_lp_iterations;
  int64_t total_lp_iterations_before_run;
  int64_t heuristic_lp_iterations_before_run;
  int64_t sepa_lp_iterations_before_run;
  int64_t sb_lp_iterations_before_run;
  int64_t num_disp_lines;

  HighsInt numImprovingSols;
  double lower_bound;
  double upper_bound;
  double upper_limit;
  double optimality_limit;
  std::vector<double> incumbent;

  HighsNodeQueue nodequeue;

  HighsPrimaDualIntegral primal_dual_integral;

  HighsDebugSol debugSolution;

  HighsMipSolverData(HighsMipSolver& mipsolver);

  bool solutionRowFeasible(const std::vector<double>& solution) const;
  HighsModelStatus feasibilityJump();
  HighsModelStatus trivialHeuristics();

  void startAnalyticCenterComputation(
      const highs::parallel::TaskGroup& taskGroup);
  void finishAnalyticCenterComputation(
      const highs::parallel::TaskGroup& taskGroup);

  struct SymmetryDetectionData {
    HighsSymmetryDetection symDetection;
    HighsSymmetries symmetries;
    double detectionTime = 0.0;
  };

  void startSymmetryDetection(const highs::parallel::TaskGroup& taskGroup,
                              std::unique_ptr<SymmetryDetectionData>& symData);
  void finishSymmetryDetection(const highs::parallel::TaskGroup& taskGroup,
                               std::unique_ptr<SymmetryDetectionData>& symData);

  void updatePrimalDualIntegral(const double from_lower_bound,
                                const double to_lower_bound,
                                const double from_upper_bound,
                                const double to_upper_bound,
                                const bool check_bound_change = true,
                                const bool check_prev_data = true);
  double limitsToGap(const double use_lower_bound, const double use_upper_bound,
                     double& lb, double& ub) const;

  double computeNewUpperLimit(double upper_bound, double mip_abs_gap,
                              double mip_rel_gap) const;
  bool moreHeuristicsAllowed() const;
  void removeFixedIndices();
  // Cutoff-driven reduced-cost bound tightening for complementarity
  // pair members (continuous analogue of integer reduced-cost fixing):
  // for reduced costs d, values v, and objective z of a dual-feasible
  // LP solved over `lower`, any solution below the cutoff z* obeys
  // x_j <= max(v_j, lower_j) + (z* - z) / d_j for d_j > 0 (the LP
  // value anchors the bound; basic columns priced by
  // computeBasicDegenerateDuals sit above their lower bound).  Applies
  // upper-bound tightenings to dom and returns their number; does not
  // propagate.
  HighsInt complementarityRedcostTighten(const std::vector<double>& redcost,
                                         const std::vector<double>& value,
                                         const std::vector<double>& lower,
                                         double lpobj, HighsDomain& dom);
  // Overload reading reduced costs from a dual-feasible LP relaxation
  // solved over dom's bounds (node-level use with the local domain).
  HighsInt complementarityRedcostTighten(HighsLpRelaxation& lprelax,
                                         HighsDomain& dom);
  // Snapshot the root LP's reduced costs so the tightening can be
  // replayed whenever the incumbent improves (analogue of
  // HighsRedcostFixing::addRootRedcost).
  void complementarityAddRootRedcost(HighsLpRelaxation& lprelax);
  // Replay the snapshot against the current upper_limit on the global
  // domain and propagate (analogue of propagateRootRedcost).
  HighsInt complementarityPropagateRootRedcost();
  // Cutoff-driven probing on complementarity pairs: tentatively force one
  // side of each undecided pair on a private copy of the global domain
  // (under temporarily applied reduced-cost caps from the root snapshot),
  // propagate, optionally re-solve a private LP copy against the cutoff,
  // and when the probe is refuted apply the opposite side globally.
  // Marks the global domain infeasible when no improving solution exists.
  // Runs once per incumbent improvement while the tree is empty; rootlp
  // (when available) seeds
  // the private LP copy on first use.  Returns the number of decided
  // sides.
  HighsInt complementarityRootProbe(HighsLpRelaxation* rootlp = nullptr);
  // Apply the root reduced-cost caps to `dom` under `cutoff` (cap each pair
  // column with reduced cost d>tol at base + (cutoff-rootlpobj)/d). Valid under
  // the cutoff; lets probes cascade like a node presolve. Reads only root
  // snapshots -> safe off-thread. Shared by the serial root probe and the
  // parallel pass's workers (so they are not weaker copies).
  void applyRootRedcostCaps(HighsDomain& dom, double cutoff);
  // THE one complementarity probe pass -- shared by the serial root probe and
  // the parallel pass's workers (caps + LP warm-up + column/row probing +
  // yield-stall): constructs a beers::mip::ProbePass and runs it.  Knobs and
  // by-product sinks in the structs of ProbePass.h. Returns true iff root
  // closure was proved.
  bool probePass(HighsDomain& dom, HighsLpRelaxation* lp, double cutoff,
                 const std::vector<size_t>& order, size_t stall_limit,
                 std::atomic<bool>& cancel, std::vector<HighsDomainChange>& out,
                 const beers::mip::ProbePassConfig& config,
                 const beers::mip::ProbePassOutputs& outputs);
  // One-shot FBBT of a harvested probe proof against the global domain
  // (main thread only): derives bound tightenings from sum vals*x <= rhs
  // over the current global bounds. Returns the number of changes.
  HighsInt applyProbeProofFBBT(const beers::mip::ProbeProof& proof);
  // Column-pair scan order for a probe pass: pairs sorted by largest
  // |root-LP value| first (falls back to index order before the root snapshot
  // exists). Value-ordered scans find more total decisions on some instances
  // (eil33, bmilplib_460_5) and never fewer -- the ordering is a pure
  // aggressiveness knob, not a validity one.
  std::vector<size_t> complementarityProbeOrder() const;
  // Yield-stall limit of ONE probe pass (consecutive decision-free probes that
  // end it): max(kStallMin, min(kStallMax, kStallFrac * total_pairs)).
  // See the .cpp for why the limit needs an upper bound as well as a floor.
  static size_t complProbeStallLimit(size_t total_pairs);
  // Seed (or refresh, until first consumed) the private probing LP from a
  // dual-feasible root LP so incumbent-triggered probes can be LP-backed
  // even when the incumbent arrives after root processing.
  void complementarityProbeSeedLp(HighsLpRelaxation& lprelax);
  void init();
  void basisTransfer();
  void checkObjIntegrality();
  void runMipPresolve(const HighsInt presolve_reduction_limit);
  // SD/EF finalization phase, the tail of runMipPresolve: once HPresolve
  // is done and the templates are remapped, derive the strong-duality
  // rows on the freshly presolved model (probe LP -> vacuity gate -> EF
  // build+solve -> dual aggregation) and append them as permanent model
  // rows (addSdRootAggregateModelRows), so the pipeline reads
  // presolve -> SD/EF finalization -> root.
  void finalizeRootModel();

  // Inverse column map original -> presolved shared by the remap sites
  // below (remapComplementarityPairs, remapCapBoundLinks).  Built from the cumulative postsolve stack's
  // presolved -> original index array; entries whose original index is out
  // of range are skipped (the same bounds guard every site carried).
  struct PresolvedColMap {
    HighsInt n_orig = 0;
    // presolved -> original (postSolveStack.getOrigColsIndex()).
    const HighsInt* orig_col = nullptr;
    const presolve::HighsPostsolveStack* stack = nullptr;
    // original -> presolved; -1 when the column did not survive.
    std::vector<HighsInt> presolved_of;
    // Identity-only round trip: the original column oc is safe to follow iff
    // presolve merely RENUMBERED it -- never transformed it, and the inverse
    // lands back on oc.  Returns the presolved index, or -1 to drop.
    HighsInt identityMapped(HighsInt oc) const {
      if (oc < 0 || oc >= n_orig) return -1;
      if (stack->origColTransformed(oc)) return -1;
      const HighsInt pc = presolved_of[oc];
      if (pc < 0) return -1;
      if (orig_col[pc] != oc) return -1;  // inverse must land back on oc
      return pc;
    }
  };
  // n_pres is the caller's presolved column count (presolvedModel.num_col_).
  PresolvedColMap buildPresolvedColMap(HighsInt n_pres) const;

  // Remap bilevel_.pairs indices from original to presolved column
  // space after presolve.  Pairs where either side was eliminated are dropped.
  void remapComplementarityPairs();

  // Map the SD projected-cut template into the presolved column space so the
  // separator can run with presolve on; drops the template if presolve broke
  // the base form.  See remapSdTemplate.
  void remapSdTemplate();
  // Push the ORIGINAL-space capacity-bound links through the cumulative
  // postsolve map into presolved space, so SdCapBoundCuts can run WITH
  // presolve and restarts enabled. Unlike the SD template -- whose channels
  // partition a single summed identity, so losing one term invalidates the
  // whole inequality -- each capbound link is an INDEPENDENT strengthening
  // of a McCormick row that stays installed with its globally valid
  // M_reach. Dropping a link is therefore always sound: node v simply keeps
  // the weaker static row.
  void remapCapBoundLinks();
  void setupDomainPropagation();
  void saveReportMipSolution(const double new_upper_limit = -kHighsInf);
  void checkAddSolution();
  void runSetup();
  // `rejected`, when given, is set to true iff the point was transformed and
  // failed the original-space check AS IS (before any repair LP).
  double transformNewIntegerFeasibleSolution(
      const std::vector<double>& sol,
      const bool possibly_store_as_new_incumbent = true,
      bool* rejected = nullptr);
  // Postsolves a presolved point and returns the indices (in the
  // numComplementarityPairs() space) of the presolved pairs it violates in
  // the ORIGINAL space, by complPairBranchable: complPairViolation (the
  // residual judged in the bound-test form, as solutionFeasible does) >
  // feastol or lambda < -feastol, measured on the original pair's reference
  // bound.  Used to
  // branch on a leaf whose LP point passed the presolved test but was
  // rejected after postsolve (scaleMIP amplifies the tolerance, issue #36).
  // Thread-safe postsolve; rejection is rare, so the O(nnz) cost is
  // acceptable.
  void originalSpaceViolatedPairs(const std::vector<double>& sol,
                                  std::vector<HighsInt>& violated);
  double percentageInactiveIntegers() const;
  // Cumulative presolve scaling of each ORIGINAL row (HPresolve::
  // scaleStoredRow, all rounds; pair models only): for a row presolve only
  // scaled, a row residual in presolved units is |orig_row_scale_| times the
  // original one.  Aggregation and parallel-row merges make it an
  // approximation.  Empty until a row is scaled.
  std::vector<double> orig_row_scale_;
  void notePresolveRowScale(HighsInt orig_row, double scale);
  // |scale| of presolved row `row` (1 when unscaled or not an original row).
  double presolvedRowScale(HighsInt row) const;
  // No integer columns, complementarity pairs present: the regime where
  // restart policy diverges from stock MIP. One definition for the restart
  // gates.
  bool isPurePairModel() const;
  // Permission for the STOCK restart triggers: mip_allow_restart, minus
  // pure-pair models, which restart only via pairIncumbentRestartDue.
  bool restartAllowed() const;
  // bilevel_mixed_pair_restarts (default on): the restart policy of a pair
  // model WITH integer columns (`-r mip-lp`).  The incumbent trigger
  // (pairIncumbentRestartDue) fires on these models too, next to the stock
  // triggers, so the restarted root's complementarity probe runs under the
  // new cutoff.  Checked in the serial tree and in the asynchronous tree
  // (its single-worker pre-phase and each pause).
  // (measurements: docs/restart_policy.md, issue #87)
  bool mixedPairRestartsApply() const;
  // Restart a pure-pair model once the tree has improved the incumbent by a
  // large share of the gap since this tree started, so presolve and the
  // cutoff-driven root probe re-run under the new cutoff (bilevel_pair_restarts,
  // default on; serial tree only for pure-pair models).  A pair model with
  // integer columns takes the same trigger under mixedPairRestartsApply(), in
  // the serial and the asynchronous tree.
  // `ref_ub` / `ref_lb` = upper_bound / lower_bound when this tree started
  // (both frozen, so the yardstick does not shrink as the dual bound rises).
  bool pairIncumbentRestartDue(double ref_ub, double ref_lb) const;
  // Whether the incumbent's cutoff decides something on a pair model with
  // integer columns, checked before its incumbent or guessed-cutoff restart
  // when pair_restart_.cutoffCheckApplies: the pairs the model's bounds leave open that
  // are resolved -- in the global domain, or by one complementarity probe
  // pass under the cutoff on a copy of it -- make up
  // PairRestartState::kDecidedPercent of them, or the global domain has
  // fixed that share of the integer columns (percentageInactiveIntegers).
  // Sets the check results of pair_restart_.
  // (measurements: docs/restart_policy.md, issue #271)
  bool incumbentCutoffDecides();
  // Cumulative admission budget of the complementarity probe passes
  // (complementarityRootProbe) and of the check passes of
  // incumbentCutoffDecides: deterministic LP and propagation work units when
  // the deterministic effort clock runs a bilevel model, wall seconds
  // otherwise.
  static constexpr double kComplProbeBudget = 5.0;
  // The state of the restart policy of pair models (stall flag, incumbent
  // restart count, guessed-cutoff request, incumbent cutoff check results).
  beers::mip::PairRestartState pair_restart_;
  void performRestart();
  bool checkSolution(const std::vector<double>& solution) const;
  // One complementarity pair evaluated at a column solution (see
  // beers::mip::ComplementarityPairValue above).
  using ComplementarityPairValue = beers::mip::ComplementarityPairValue;
  // Flat index space over the complementarity pairs: [0, pairs.size()) are the
  // column pairs, the rest are the row pairs.  Callers that need to score or
  // branch on individual pairs iterate this; callers that only need a verdict
  // use complementarityFeasible below.
  HighsInt numComplementarityPairs() const {
    return static_cast<HighsInt>(mipsolver.model_->bilevel_.pairs.size() +
                                 mipsolver.model_->bilevel_.row_pairs.size());
  }
  // `clampdom`, when given, first clamps every value read out of `colvalue`
  // into that domain's column bounds, and the row activity into its row
  // bounds.  This is the complementarity analogue of what stock HiGHS does to
  // the integer branching point at `HighsLpRelaxation.cpp:2043` ("for the
  // fractionality we assume that LP bounds are not violated"): a node LP with
  // Status::kUnscaledDualFeasible returns a point that violates the node's own
  // bounds, and measuring a disjunction on such a point reports violations
  // that no feasible point of the node has.  Pass the local domain from a
  // BRANCHING context, where the question is "what is still open HERE".
  // Never pass one when certifying a candidate incumbent: `addIncumbent` and
  // the leaf test must see the true violation, and a clamp would hide it.
  //
  // The residual and the branching bound stay measured against the MODEL row
  // bounds even when clamping, because the child has to make the ORIGINAL
  // constraint active; a node-locally tightened row bound is not a value at
  // which the model row binds.  With the clamp in place, a violated pair
  // provably yields a strictly tightening child (for a row pair,
  // residual > feastol forces the model bound past the local one on the other
  // side; for a column pair, |value| > feastol forces col_upper > 0), which is
  // the same argument that makes integer branching safe on a bad point.
  ComplementarityPairValue complementarityPairValue(
      HighsInt index, const std::vector<double>& colvalue,
      const HighsDomain* clampdom = nullptr,
      const double* row_activity = nullptr) const;
  // The row-pair activity sum of complementarityPairValue (before the row
  // clamp): sum_k a_k * colVal(col_k) in row order.  `row_activity` above
  // passes a value computed by this function for the same (row, colvalue,
  // clampdom), e.g. cached because no input of the sum changed
  // (BEERS_LAMBDA_CLEANUP_PV_INCR); the result is then bitwise the same.
  double complementarityRowActivity(HighsInt row,
                                    const std::vector<double>& colvalue,
                                    const HighsDomain* clampdom) const;
  // True when no pair is violated by more than feastol.  Optionally reports
  // the number of violated pairs and the largest violation over all pairs (the
  // display line's #Viol / MaxViol); requesting either forces a full sweep,
  // otherwise the sweep stops at the first violation.
  bool complementarityFeasible(const std::vector<double>& colvalue,
                               HighsInt* num_violated = nullptr,
                               double* max_violation = nullptr) const;
  // complementarityFeasible's verdict when no count is requested:
  // the same pair tests, with a row pair's activity sum skipped when its
  // dual alone already rules out a violation.
  bool complementarityVerdict(const std::vector<double>& colvalue) const;
  // Separation-gate variant of the violated-pair test, canonical for the
  // "should we cut on this LP solution" question (HighsSeparation::separate
  // and the root-separation loop): a pair is violated when BOTH members
  // exceed feastol with their SIGNED values -- the s/row member by its signed
  // residual from the pair's reference bound, the dual by its signed value.
  // Deliberately distinct from complementarityFeasible above, which certifies
  // candidate points with |.|-based violations (min(|primal|, |dual|), so a
  // bound-side excursion also counts), supports a clamp domain, and recomputes
  // row activities from the model matrix because node-context LP row values
  // are not reliably populated.  Here the LP was just solved, so its own
  // row_value is authoritative (and includes nothing beyond lp's rows: pairs
  // referencing rows outside it are skipped, as is the whole row-pair scan
  // when row_value is not populated at the LP's full row count).
  bool hasViolatedComplementarityPair(const HighsLpRelaxation& lp) const;
  std::vector<std::tuple<HighsInt, HighsInt, double>> getInfeasibleRows(
      const std::vector<double>& solution) const;
  bool trySolution(const std::vector<double>& solution,
                   const int solution_source = kSolutionSourceNone);
  bool rootSeparationRound(HighsMipWorker& worker, HighsSeparation& sepa,
                           HighsInt& ncuts, HighsLpRelaxation::Status& status);
  HighsLpRelaxation::Status evaluateRootLp(HighsMipWorker& worker);

  void evaluateRootNode(HighsMipWorker& worker);
  // Install sd_root_.sd_first_lp_basis (extended by any later rows as
  // basic) on the root LP before its first solve when the SD root block
  // asked for it; returns true iff a basis was installed.
  bool seedRootLpFromFirstLp();

  // The root heuristics pass of evaluateRootNode (reduced-cost fixing, RENS,
  // feasibility pump, with the LP re-solves and extra separation rounds they
  // trigger).  Returns true when the caller must stop the root clock and
  // leave the root evaluation.
  bool runRootHeuristicsPass(HighsMipWorker& worker, HighsSeparation& sepa,
                             HighsProfiling* profiling,
                             HighsLpRelaxation::Status& status,
                             HighsInt& nseparounds);

  // Root-separation gate: are any complementarity pairs violated at the
  // current root LP solution, with root complementarity cutting enabled?
  bool hasViolatedComplementarityPairs();

  // Per-pass state of the root separation loop in evaluateRootNode.  Reset on
  // every root pass -- an in-root restart re-enters the pass from the top and
  // starts a fresh loop.
  struct RootSepaLoop {
    HighsInt stall = 0;
    // Consecutive rounds with an unmoved LP objective (the bound-based
    // tailing-off signal; see rootSeparationLoopStep).  Per-pass like the
    // rest of this struct: a restart re-enters with a fresh count.
    HighsInt bound_stall = 0;
    double smoothprogress = 0.0;
    HighsInt nseparounds = 0;
    std::vector<double> avgdirection;
    std::vector<double> curdirection;
  };
  // What the caller must do after one root separation round.
  enum class RootSepaStep {
    kContinue,  // next round
    kBreak,     // leave the separation loop
    kReturn     // stop the separation clock and leave the root evaluation
  };
  // One round of the root separation loop (see the definition).
  RootSepaStep rootSeparationLoopStep(HighsMipWorker& worker,
                                      HighsSeparation& sepa,
                                      highs::parallel::TaskGroup& tg,
                                      HighsProfiling* profiling,
                                      HighsLpRelaxation::Status& status,
                                      RootSepaLoop& loop,
                                      HighsInt maxSepaRounds,
                                      bool hasSdTemplate,
                                      bool compute_analytic_centre);

  // How the caller must leave the root pass after a restart was performed
  // (see performRootRestart).
  enum class RootRestartOutcome {
    kRestartLoop,     // re-enter the root pass from the top
    kReturnClockOff,  // stop the root clock and return
    kReturnBare       // return WITHOUT stopping the root clock
  };
  // The shared body of the two root restart sites in evaluateRootNode: cancel
  // and join the background task group, announce the fixing rate, perform the
  // restart and report how the caller must leave.  The two sites differ only
  // in their gate and threshold (kept at the call sites), in whether the
  // separation-round cap is clamped first (done by the caller), and in whether
  // a terminate() check sits between performRestart and the restart counter --
  // hence check_terminate.
  RootRestartOutcome performRootRestart(highs::parallel::TaskGroup& tg,
                                        HighsProfiling* profiling,
                                        double fixingRate,
                                        bool check_terminate);

  // `rejected`: see transformNewIntegerFeasibleSolution.
  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    const int solution_source,
                    const bool print_display_line = true,
                    const bool is_user_solution = false,
                    bool* rejected = nullptr);

  const std::vector<double>& getSolution() const;

  std::string solutionSourceToString(const int solution_source,
                                     const bool code = true) const;
  void printSolutionSourceKey() const;
  void printDisplayLine(const int solution_source = kSolutionSourceNone);

  void getRow(HighsInt row, HighsInt& rowlen, const HighsInt*& rowinds,
              const double*& rowvals) const {
    HighsInt start = ARstart_[row];
    rowlen = ARstart_[row + 1] - start;
    rowinds = ARindex_.data() + start;
    rowvals = ARvalue_.data() + start;
  }

  bool checkLimits(int64_t nodeOffset = 0) const;
  void limitsToBounds(double& dual_bound, double& primal_bound,
                      double& mip_rel_gap) const;
  void updateLowerBound(double new_lower_bound,
                        const bool check_bound_change = true,
                        const bool check_prev_data = true);
  void setCallbackDataOut(const double mipsolver_objective_value) const;
  bool interruptFromCallbackWithData(const int callback_type,
                                     const double mipsolver_objective_value,
                                     const std::string message = "") const;
  void queryExternalSolution(
      const double mipsolver_objective_value,
      const ExternalMipSolutionQueryOrigin external_solution_query_origin);
  // per-node cadence wrapper around queryExternalSolution, called from the
  // dive loop on every evaluated open node with the node's point (nullptr:
  // the LP point of getLp())
  // (own_lp_point: the calling search's own LP column values, published
  // for a heuristic dive under the parallel lock)
  void possiblyQueryExternalSolutionAtNode(
      const HighsInt depth, const std::vector<double>* node_point,
      const std::vector<double>* own_lp_point = nullptr);
  // Main thread, parallel lock off: run the heuristic hook on the node
  // points deferred while the lock was on
  // (user_solutions_.deferred_node_queries_), newest
  // first; stops early at a limit.
  void runDeferredNodeQueries();

  HighsInt terminatorConcurrency() const;
  bool terminatorActive() const { return terminatorConcurrency() > 0; }
  HighsInt terminatorMyInstance() const;
  void terminatorTerminate();
  bool terminatorTerminated() const;

  bool parallelLockActive() const {
    return (parallel_lock && hasMultipleWorkers());
  }

  bool hasMultipleWorkers() const { return workers.size() > 1; }

  // The solve's own work W by part, in LP work units (beers/mip/SolveWork.h;
  // beers/docs/determinism.md, "The solve's own work").  Read on the
  // solving thread: the master worker's tally and the solving thread's
  // accounts as they stand, every other tree worker's tally as of the last
  // syncSolveWork.  Single-threaded, every read is current and
  // deterministic.  Reads existing counters only: no search decision
  // depends on it.
  beers::mip::SolveWorkParts solveWork() const;
  // The sync point of the other tree workers' tallies: copies them for
  // solveWork.  Called on the solving thread while they are parked or
  // joined (a pause and the end of the asynchronous tree, the end of each
  // round of the parallel round loop, before workers are destroyed).
  void syncSolveWork();

  HighsDomain& getDomain() { return domains[0]; }
  HighsConflictPool& getConflictPool() { return conflictpools[0]; }
  HighsCutPool& getCutPool() { return cutpools[0]; }
  HighsLpRelaxation& getLp() { return lps[0]; }
  HighsPseudocost& getPseudoCost() { return pseudocosts[0]; }
  const HighsDomain& getDomain() const { return domains[0]; }
  const HighsConflictPool& getConflictPool() const { return conflictpools[0]; }
  const HighsCutPool& getCutPool() const { return cutpools[0]; }
  const HighsLpRelaxation& getLp() const { return lps[0]; }
  const HighsPseudocost& getPseudoCost() const { return pseudocosts[0]; }
};

#endif
