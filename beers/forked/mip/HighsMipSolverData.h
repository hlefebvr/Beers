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
#include "beers/mip/LambdaCleanup.h"
#include "beers/mip/LambdaProbe.h"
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

// Guard for the parallel root probe's side workers (issue #125).  A side
// worker runs probePass on its own std::thread beside the main thread; it
// must not touch shared MIP state (clique table, live global domain,
// incumbent, shared profiler).  ProbeSideThreadScope marks the thread for
// the worker's lifetime; probeSideThreadNote() at the shared-state entry
// points counts every access made on such a thread (Release) and asserts
// (Debug).  The parallel pass prints the count under BEERS_PROBE_TRACE.
extern thread_local bool tl_probe_side_thread;
void probeSideThreadHit(const char* what);
inline void probeSideThreadNote(const char* what) {
  if (tl_probe_side_thread) probeSideThreadHit(what);
}
// Process-wide count of probeSideThreadHit calls (monotone; callers diff it).
int64_t probeSideThreadHits();
struct ProbeSideThreadScope {
  ProbeSideThreadScope() { tl_probe_side_thread = true; }
  ~ProbeSideThreadScope() { tl_probe_side_thread = false; }
};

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
  // not a constant: see user_source_letter_.  Placed AFTER kSolutionSourceCleanup
  // so the -V "Src:" key, which lists [0, kSolutionSourceCleanup), is
  // unchanged -- the user letters are not built-in sources.
  kSolutionSourceBilevelUser,
  kSolutionSourceCount
};

// A node count as the MIP log prints it (defined in HighsMipSolverData.cpp,
// used by the tree snapshot of beers/mip/MipSolverDataMembers.cpp).
std::array<char, 22> convertToPrintString(int64_t val);

namespace beers {
namespace mip {

// One complementarity pair evaluated at a column solution.  The primal side
// is the column's RESIDUAL from the pair's reference bound (column pairs --
// value - bound_val for a lower-side pair, bound_val - value for an
// upper-side one; every historic pair has bound_val == 0 and lower side, so
// this is the plain column value there) or the residual of the inequality
// row to its active bound (row pairs); the dual side is always a column
// value.  The violation is min(|primal|, |dual|) -- a PER-PART test,
// deliberately not the product s*lambda, which is scale-sensitive: a tiny
// residual times a large dual falsely trips it and wrongly rejects the
// optimum.  Magnitudes are compared because LP tolerance can make either
// part slightly negative, which would otherwise dominate the min and hide
// a real violation.
struct ComplementarityPairValue {
  // false when an index does not address the given solution (out of range);
  // such a pair is skipped, not treated as feasible or violated.
  bool valid = false;
  bool is_row = false;
  HighsInt primal_col = -1;  // column pairs only
  HighsInt row = -1;         // row pairs only
  HighsInt dual_col = -1;
  double primal = 0.0;
  double dual = 0.0;
  double violation = 0.0;
  // Column pairs: the bound change the primal-tight child imposes to pin
  // primal_col AT the pair's reference bound (mirror of row_* below).  For
  // a lower-side pair that is {kUpper, bound_val} -- historically
  // {kUpper, 0} -- and for an upper-side pair {kLower, bound_val}.
  double col_boundval = 0.0;
  HighsBoundType col_boundtype = HighsBoundType::kUpper;
  // Column pairs: the (clamped) column VALUE of the primal member --
  // distinct from `primal`, which is its residual from the reference
  // bound.  Branching points and pseudocost deltas need the value (delta =
  // boundval - value is then automatically signed by side); violation
  // tests need the residual.  They coincided historically (bound_val 0).
  double col_value = 0.0;
  // Row pairs only: the row activity, and the bound that the primal-tight
  // child imposes to force the row to equality.
  double row_activity = 0.0;
  double row_boundval = 0.0;
  HighsBoundType row_boundtype = HighsBoundType::kLower;
};

// Per-solve state of the complementarity branching-point strategy
// (beers/mip/ComplementarityBranching.h,
// ComplementarityBranchingPointStrategy).
// Written only by the strategy; shared by every search (worker, dive) of one
// solve and kept across restarts, so a decision taken once holds for the
// whole solve.  The searches of the parallel tree (the default at -j >= 2)
// run concurrently: a strategy reads and writes this state only while
// holding `mutex`.
struct ComplBranchPointSolveState {
  std::mutex mutex;
  // Strategy-defined decision, -1 undecided.  The built-in "auto" strategy:
  // 0 node point, 1 face-canonical point.
  int decision = -1;
};

// Engine-side statistics of the branching-point strategies of one solve:
// the face LPs (HighsLpRelaxation::faceCanonicalPoint) and what the engine
// did with the strategy points.  Each search tallies a node locally and
// adds it here under `mutex`; printed at the end of the solve when
// BEERS_FACE_CANON_STATS is set.
struct ComplBranchPointStats {
  std::mutex mutex;
  HighsLpRelaxation::FaceCanonStats lp;
  long long used = 0, fallback = 0, incumbents = 0, prunes = 0, resolved = 0;
};

}  // namespace mip
}  // namespace beers

struct HighsMipSolverData {
  HighsMipSolver& mipsolver;

  std::deque<HighsLpRelaxation> lps;
  std::deque<HighsCutPool> cutpools;
  std::deque<HighsConflictPool> conflictpools;
  std::deque<HighsDomain> domains;
  std::deque<HighsPseudocost> pseudocosts;
  // Aggregate per-separator cut totals: name -> (cuts added, calls).
  // Filled by HighsSeparation::flushCutStats (root object + per-worker),
  // reported in HighsMipSolver::cleanupSolve.  Declared BEFORE workers:
  // worker destructors flush into these, so they must be destroyed after
  // the workers deque.
  std::mutex sepa_cut_totals_mutex;
  std::map<std::string, std::pair<int64_t, int64_t>> sepa_cut_totals;
  // Per-separator sub-family breakdown (separator name -> sub-family name ->
  // count), filled from HighsSeparator::cutBreakdown() by the same flush.
  // Sub-families do NOT sum to the family total: they report distinct
  // delivery stages (emitted vs pooled) of the families a separator mixes.
  std::map<std::string, std::map<std::string, int64_t>> sepa_cut_breakdown;
  std::deque<HighsMipWorker> workers;
  bool parallel_lock;

  // Shared complementarity node-cut globalization kill-switch state. The phase
  // decision (probing -> active/disabled once kGlobalizeMinAttempts shifted-apex
  // attempts have accrued and the margin-death rate is known) must be made on
  // the AGGREGATE cross-worker sample. Kept per-separator, each parallel worker
  // sees only its fragment of attempts, so some wrongly re-enable the general*-
  // family pathology that the single serial sample correctly disables -- which
  // freezes the bound. Aggregating here makes every worker decide as serial does.
  // phase: 0 = probing, 1 = active, 2 = disabled. Reset per search phase in
  // runSetup(). See ComplementarityCuts.
  std::atomic<HighsInt> globalize_attempts_{0};
  std::atomic<HighsInt> globalize_margin_dead_{0};
  std::atomic<int> globalize_phase_{0};

  // Cut-usefulness detector (extends the globalization kill-switch to ALL
  // complementarity cuts). On the general* family the cuts are "bound-neutral
  // churn": they add rows that shift the LP vertex without lifting the bound, so
  // they inflate the tree ~3x (measured, serial too). We measure per cut-round
  // LP-bound improvement (obj can only rise for a min LP when cuts are added);
  // if, over a probing window, too few rounds actually improve the bound, we
  // disable complementarity cut generation for the rest of the search. Aggregated
  // across workers (same rationale as globalize_*). Reset per phase in runSetup.
  // phase: 0 = probing, 1 = keep, 2 = disabled.
  std::atomic<HighsInt> cutuse_rounds_{0};
  std::atomic<HighsInt> cutuse_improving_{0};
  std::atomic<int> cutuse_phase_{0};
  // True exactly while evaluateRootNode runs (set around the single call in
  // HighsMipSolver::run, so mid-eval restarts stay inside the window).  The
  // reliable root-vs-node signal for separators: num_nodes is only flushed
  // after a plunge completes and reads 0 for the entire first plunge.
  // Written serially before workers start; workers only read.
  bool root_eval_active_ = false;
  // The search block's title is printed once per solve, ahead of the first
  // root row; a restart re-enters the root but does not re-open the block.
  bool bnb_block_open_ = false;
  // Last refresh of the terminal footer's tree snapshot (printDisplayLine).
  double last_footer_time_ = -1e9;
  // Incumbent (internal space) of the last row of the tree chart's table.
  double last_plot_ub_ = kHighsInf;
  void publishTreeSnapshot(int solution_source, int64_t unflushed_nodes);
  // Follower objective at the current incumbent (bilevel, for the log).
  double follower_obj_ = 0.0;
  bool has_follower_obj_ = false;
  // Source of the incumbent in hand, kept because a bilevel root suppresses
  // every display line the lanes would have printed: the node-0 row is the
  // first row that prints, and without this it would carry a blank Src even
  // though a named lane owns the value it reports.  Last write wins, which
  // is the winning lane -- addIncumbent only reaches here on ACCEPTANCE, so
  // the final write is the one that produced the incumbent being displayed.
  // DELIBERATELY survives a restart, which resets num_disp_lines next to it:
  // performRestart clears only the reduced-space `incumbent` vector, and the
  // solution is re-installed from the postsolve stack by assignment rather
  // than through addIncumbent.  The lane that produced the value still on
  // display is the one named here; clearing it would blank the letter on
  // every root point that survives a restart.
  int incumbent_source_ = kSolutionSourceNone;
  // Complementarity-presolve census, kept for the KKT model block's row.  It
  // is computed inside presolve but printed after it, so the block reads
  // Presolve -> Compl. presolve rather than the order the code runs in.
  int compl_col_total_ = 0, compl_col_kept_ = 0;
  int compl_row_total_ = 0, compl_row_kept_ = 0;

  // Per-worker cumulative time (seconds) spent inside processNode, to surface
  // worker idleness/imbalance in the [worker-profile] summary. Index = worker id;
  // each worker only writes its own slot (no race). Sized to max workers in run.
  std::vector<double> worker_busy_time_;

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
  // node cadence for publishing LP points to the user-solution callback
  // (BEERS_USERSOL_NODE_FREQ, read in runSetup; 0 = off).
  int64_t usersol_node_freq_ = 0;
  // Depth of the node whose LP point the Dive-origin query publishes
  // (possiblyQueryExternalSolutionAtNode), -1 at every other origin; copied
  // into HighsCallbackOutput::mip_node_depth.
  int64_t usersol_query_depth_ = -1;
  // The point the Dive-origin query publishes: the calling tree search's
  // node relaxation point (possiblyQueryExternalSolutionAtNode), nullptr at
  // every other origin and for heuristic dives, which publish getLp()'s.
  const std::vector<double>* usersol_node_point_ = nullptr;
  // Tree-table letter of the last kSolutionSourceBilevelUser incumbent (a
  // user bilevel heuristic's own HeuristicSchedule::source_letter).
  char user_source_letter_ = 'E';
  std::atomic<int64_t> usersol_node_count_{0};
  // Node points the cadence picked while the parallel lock was on.  The
  // heuristic hook is main-thread-only (it reads and writes the shared
  // solver data; its incumbents enter through the serial addIncumbent), so
  // possiblyQueryExternalSolutionAtNode copies the worker's node point here
  // and the main thread replays it through the Dive origin at the tree's
  // next sync (runDeferredNodeQueries: the top of each barrier-loop round,
  // each pause of the asynchronous loop).  Only with a hook installed; a
  // plain user callback keeps the serial-only query.  The queue keeps the
  // newest kMaxDeferredNodeQueries points (fewer when that many would
  // exceed kMaxDeferredNodeDoubles), so it also bounds the replay work of
  // one sync, during which every worker waits.  All fields under
  // deferred_node_mx_.
  struct DeferredNodeQuery {
    int64_t depth;
    std::vector<double> point;
  };
  static constexpr size_t kMaxDeferredNodeQueries = 16;
  static constexpr size_t kMaxDeferredNodeDoubles = size_t{1} << 22;
  std::mutex deferred_node_mx_;
  std::deque<DeferredNodeQuery> deferred_node_queries_;
  int64_t deferred_node_buffered_ = 0;   // cadence points copied
  int64_t deferred_node_evicted_ = 0;    // displaced by a newer point
  int64_t deferred_node_replayed_ = 0;   // replayed to the hook
  int64_t deferred_node_discarded_ = 0;  // left at a limit or a restart
  int64_t deferred_node_syncs_ = 0;      // syncs that replayed any
  int64_t deferred_node_max_per_sync_ = 0;
  double firstlpsolobj;
  HighsBasis firstrootbasis;
  double rootlpsolobj;
  // Root SD aggregation delivered as permanent model rows at the end of
  // presolve (addSdRootAggregateModelRows).  Never reset: one derivation
  // per solve, restart presolve reduces the rows with the rest of the model.
  bool sd_root_agg_rows_done = false;
  // The optimal point of the plain LP (the presolved model without the SD
  // corner rows and the aggregated row), solved by the SD root block where
  // it appends an aggregated row, in presolved-model column space.
  // Published at the first-root-LP and end-of-root origins ALONGSIDE the
  // root point (as `mip_solution_alt`) where it differs from it, so the
  // root heuristics also run from a point that does not depend on which
  // optimal vertex the root LP returned, and keep whichever incumbent is
  // better.  Empty without an aggregated row, when the plain LP did not
  // solve to optimality, or with the option off.  Sized in the PRESOLVED
  // column space of the moment it was captured; a restart drops it (its
  // presolve can shift or scale the columns it keeps), and the publish site
  // re-checks its size against mipsolver.numCol().
  std::vector<double> sd_plain_lp_sol;
  // The first root LP's optimal basis (docs/sd_architecture.md).  The root
  // LP is the first LP, plus the aggregated row when one was appended, so it
  // is seeded with this basis (that row basic) and re-solved warm.
  // Consumed once by seedRootLpFromFirstLp.
  HighsBasis sd_first_lp_basis;
  // The first LP's simplex iterations behind sd_first_lp_basis: credited
  // to the seeded root solve (HighsLpRelaxation::creditRootWork).
  HighsInt sd_first_lp_iters = 0;
  // ... and its simplex ticks (the first LP solves on its own LP object, so
  // the main LP's tick counter never sees them); moved into
  // root_seed_ticks_ by seedRootLpFromFirstLp.
  double sd_first_lp_ticks = 0.0;
  // Ticks of a cold root solve done elsewhere for the seeded first root LP
  // (the SD root block's first LP), added to firstlp_ticks_ (issue #46).
  double root_seed_ticks_ = 0.0;
  // Set by the SD root block when sd_first_lp_basis is to seed the root LP.
  bool sd_seed_root_lp = false;
  // Wall seconds of the latest remapSdTemplate, for the SD root block's
  // verdict row only (reporting; no decision reads it).
  double sd_remap_secs = 0.0;
  // Root LP snapshot for complementarityPropagateRootRedcost: reduced
  // costs, values, the lower bounds the LP was solved over, and its
  // objective
  std::vector<double> complrootredcost;
  std::vector<double> complrootvalue;
  std::vector<double> complrootlower;
  double complrootlpobj;
  // upper_limit at the last complementarityRootProbe run (probe only on
  // improvement), cumulative probing time against its budget, and the
  // private LP copy used for LP-backed probes (seeded from the root LP)
  double complprobeupperlimit;
  double complprobetime;
  double complprobeeffort_ = 0.0;
  double root_probe_effort_ = 0.0;
  // Whether runSetup may re-arm the probe (reset complprobeupperlimit).
  // performRestart clears it when the rebuilt presolved model came back
  // unchanged (same dims/nonzeros/pair counts): the follow-up probe pass
  // would then re-run with the same cutoff against the same domain and is
  // provably dry. Stays true when the rebuild changed anything -- the
  // post-restart pass is load-bearing there (see the runSetup NOTE).
  bool compl_probe_rearm_ = true;
  // Restart-churn guard, scoped to models WITH complementarity pairs: set by
  // performRestart when the rebuilt presolved model came back byte-identical
  // to the one it replaced.  Once set, restartAllowed() returns false --
  // further level-triggered rebuilds from this state are dry.  The incumbent
  // trigger and the guessed-cutoff restart of pair models with integer
  // columns restart past it when the better incumbent's cutoff decides
  // something (incumbentCutoffDecides, bilevel_mixed_pair_restarts).
  // Pair-free models keep stock behavior. (rationale + measurements:
  // docs/restart_policy.md)
  bool restart_sig_stalled_ = false;
  // Incumbent-triggered restarts this solve, pure-pair and (under
  // bilevel_mixed_pair_restarts) mixed models alike (pairIncumbentRestartDue
  // caps them at 2); reset in init(), not per restart.
  HighsInt pair_inc_restarts_ = 0;
  // Cumulative wall time spent in root reduced-cost tightening
  // (complementarityAddRootRedcost + complementarityPropagateRootRedcost),
  // reported per root evaluation via the [root-timing] block. complprobetime
  // already tracks the probing time.
  double compl_redcost_time_ = 0.0;
  // Cumulative wall time in evaluateRootLp (the root LP-evaluation phase, which
  // also contains the compl redcost/probe calls -- subtracted out for display)
  // and in the cut-generation call sepa.separationRound. Both feed the
  // [root-timing] block.
  double root_lp_time_ = 0.0;
  double root_sep_time_ = 0.0;
  // Cumulative wall time in complementarityRootProbe. Distinct from
  // complprobetime, which is the 5s *budget* tracker reset every runSetup;
  // this one is never reset so the [root-timing] delta stays valid across the
  // internal restarts that call runSetup mid-root.
  double root_probe_time_ = 0.0;
  // The part of compl_redcost_time_ / root_probe_time_ that was accrued
  // INSIDE evaluateRootLp, i.e. the part that root_lp_time_ contains.  The
  // report's pure root-LP figure subtracts exactly this, not the totals:
  // complementarityRootProbe also runs from addIncumbent, outside the root
  // LP clock, and subtracting that pass too drove the "(root LP)" row to
  // 0.00 on probe-heavy instances (neos-848589_0_100: probe 97.9 s, root LP
  // reported 0.00 while its first display line came at 229 s).
  double root_probe_time_in_lp_ = 0.0;
  double compl_redcost_time_in_lp_ = 0.0;
  // True while evaluateRootLp's clock is running (nesting counter: the root
  // LP loop re-enters through resolveLp).
  int in_root_lp_eval_ = 0;
  // Sides the serial root probe decided, summed over its passes -- the Root
  // block reports the probe next to what it cost (HighsMipSolver::run).
  int64_t root_probe_decisions_ = 0;
  // Complementarity LNS (bilevel_clns, HighsPrimalHeuristics::complementarityLns).
  // clns_active_ is set while its heuristic HighsSearch runs: that search
  // publishes through addIncumbent, whose improved-incumbent branch would
  // re-enter complementarityRootProbe (nested probe pass), and its nodes are
  // not tree nodes, so they must neither fire the node-cadence user-solution
  // query (the bilevel node heuristics and their dry-streak switch-off) nor
  // consume its cadence counter.  Both are skipped while the flag is set.
  bool clns_active_ = false;
  // Set while the serial root probe pass runs: its LPs add improving
  // candidates through addIncumbent at once, and the improved-incumbent
  // branch there must not start a nested pass on the same probe LP and
  // domain mid-solve (the nested pass re-solves and checkpoints
  // complprobelp while the outer resolveLp still reads its solution).
  bool compl_root_probe_running_ = false;
  double clns_time_ = 0.0;  // cumulative wall in complementarityLns
  double clns_effort_ = 0.0;  // cumulative budget units (see complementarityLns)
  // The running ladder's whole budget and wall start: the hard wall clamp
  // (kHeurWallFactor times the cap) is taken against the ladder, not against
  // one rung's leftover (a small leftover made the clamp fire under load).
  double clns_ladder_budget_ = 0.0;
  double clns_ladder_t0_ = 0.0;
  // Simplex ticks of the original-space repair LPs (transform), so a
  // heuristic that publishes can charge its certification deterministically.
  double repair_ticks_ = 0.0;
  // addIncumbent profile for the [clns] line: calls, improving calls, wall
  // in addIncumbent and in its original-space transform (postsolve,
  // feasibility check, repair LP).
  int64_t addinc_calls_ = 0;
  int64_t addinc_improving_ = 0;
  double addinc_time_ = 0.0;
  double transform_time_ = 0.0;
  // Cumulative wall time in the MIP user-solution callback (which in the
  // bilevel wrapper runs the PADM root heuristic); reported as "padm" and
  // subtracted from "other" in the [root-timing] block.
  double user_solution_cb_time_ = 0.0;
  // Of user_solution_cb_time_, the part spent in NODE-origin (Dive) callbacks
  // -- the node-level PADM/rounding heuristics fired every K-th open node.
  // The remainder (user_solution_cb_time_ - this) is the true root-heuristic
  // time.  Keeps the solving report from mislabelling node work as "root
  // heuristics".
  double user_solution_cb_node_time_ = 0.0;
  // Effective original-space column boxes for the heuristic hook
  // (computeEffectiveOrigBounds): computed once, at the first kFirstRootLp
  // hook call of the solve; empty when unavailable.
  bool eff_orig_bounds_computed_ = false;
  std::vector<double> eff_orig_col_lower_, eff_orig_col_upper_;
  void computeEffectiveOrigBounds();
  // NOTE: the *_time_ accumulators above are read via before/after deltas in
  // the [root-timing] block and must stay purely cumulative -- do NOT reset
  // them in runSetup (internal restarts call runSetup mid-root evaluation).
  std::unique_ptr<HighsLpRelaxation> complprobelp;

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
  // at the end of the first round's root LP plus root_seed_ticks_ (a cold
  // solve done elsewhere for a seeded root); kept across restarts
  double firstlp_ticks_ = 0.0;
  // The LP that produced firstlpsol / rootlpsol finished (scaledOptimal):
  // false when it stopped early (time limit, iteration limit, error) and
  // its column values are an interrupted simplex iterate, not a relaxation
  // point.  Gates the root lambda overlay and the root heuristic seeds.
  bool firstlp_solved_ = false;
  bool rootlp_solved_ = false;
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
  // -V counters: repairs that found repair_lp_ without a basis (solved cold
  // on a rebuilt LP), and warm solves redone cold
  int64_t repair_no_basis_ = 0;
  int64_t repair_cold_redo_ = 0;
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
  // guessed_cutoff_next_work_, which each call moves on (-1: the first
  // milestone).
  void runGuessedCutoffSubMip(HighsMipWorker& worker,
                              const std::atomic<bool>* tree_stop = nullptr);
  std::atomic<int64_t> guessed_cutoff_next_work_{-1};
  // Guessed-cutoff calls in a row that found no better point: each divides
  // the share of the next call by four.  A call that finds one resets it, and so
  // does a tree incumbent that has closed kIncumbentRestartGapShare of the
  // gap the last call ended with (guessed_cutoff_last_ub_ and
  // guessed_cutoff_last_lb_, with the model offset added).
  std::atomic<int> guessed_cutoff_misses_{0};
  std::atomic<double> guessed_cutoff_last_ub_{kHighsInf};
  std::atomic<double> guessed_cutoff_last_lb_{-kHighsInf};
  // The guess of the last guessed-cutoff call whose sub-MIP ended
  // Infeasible (no point below the guess), with the model offset added
  // (set in solveSubMip).  The next guess is formed above it while it lies
  // between the dual bound and the cutoff.
  std::atomic<double> guessed_cutoff_refuted_{-kHighsInf};
  // LP iterations of the guessed-cutoff sub-MIPs.  Kept out of
  // total_lp_iterations and heuristic_lp_iterations, so the stock heuristic
  // budget (moreHeuristicsAllowed) and every other reader of those counters
  // see the solve they would see without the calls.
  std::atomic<int64_t> guessed_cutoff_lp_iterations_{0};
  // A guessed-cutoff point that closes kIncumbentRestartGapShare of the gap
  // at its call asks for one restart: the objective it reached, kHighsInf
  // when there is no request.  consumeGuessedCutoffRestart serves it where
  // the incumbent trigger is checked, once the synced incumbent has reached
  // that objective; any restart drops it (performRestart).
  std::atomic<double> guessed_cutoff_restart_ub_{kHighsInf};
  bool consumeGuessedCutoffRestart();
  // The guessed-cutoff sub-MIP applies: bilevel_guessed_cutoff_submip on, a
  // main MIP with integer columns and pairs.
  bool guessedCutoffApplies() const;
  // Candidate one-opt (bilevel_candidate_one_opt, RootPrimal.cpp):
  // before a candidate point is offered, every integer column with an
  // objective cost that no complementarity pair holds and that is in no row
  // of a row pair moves towards its cheaper bound as far as its rows allow.
  // one_opt_cols_ lists those columns of the current presolved model (empty
  // in sub-MIPs and with the option off) and one_opt_pair_row_ marks the
  // rows of row pairs; setupCandidateOneOpt rebuilds both at every runSetup.
  // in_one_opt_ marks the offer of a moved point to addIncumbent, which
  // clears it on entry: that offer is not moved again or counted twice,
  // and the points published inside it are offered as usual.
  std::vector<HighsInt> one_opt_cols_;
  std::vector<uint8_t> one_opt_pair_row_;
  bool in_one_opt_ = false;
  void setupCandidateOneOpt();
  // The moved point of sol, when it is cheaper than sol and than upper.
  bool candidateOneOpt(const std::vector<double>& sol, double solobj,
                       double upper, std::vector<double>& moved,
                       double& moved_obj) const;
  // The ladder's row in the root Heuristics table, printed where the ladder
  // RUNS: after the chain's table, before the complementarity probe.
  void printComplementarityLnsRow(double ub_before, double secs) const;
  // Cleanup worker for the USER-SOLUTION path (candidate dual re-derivation
  // in repairAtFixedPrimal).  Deliberately NOT borrowed from a search:
  // those are per-search precisely so concurrent workers never share an LP,
  // and this path runs from the callback, off the search threads.  It also
  // carries a structurally different LP -- the elastic min-violation build,
  // exact row bounds plus slack columns -- which run() must never inherit.
  beers::mip::LambdaCleanupWorker user_solution_cleanup_worker_;
  // Outcome of the last user-solution CERTIFICATION (feasibility gate plus,
  // where it applies, the dual re-derivation).  A callback that holds several
  // candidates certifies them one by one through
  // HighsCallbackInput::trySolution while it can still act on the verdict; the
  // point it finally arms is then certified a second time by the deferred
  // handler below.  Caching the last verdict keeps that second pass free --
  // it is the same point, and certifying it again would re-solve the repair
  // LP.  Keyed by the point itself, so a stale entry can never be mistaken
  // for a fresh one.
  struct UserSolutionCertification {
    bool valid = false;
    std::vector<double> point;    // certified point, original space
    bool accepted = false;        // passed the certification gate
    std::vector<double> reduced;  // the (possibly repaired) reduced point
    double objective = 0;
    bool repaired = false;  // accepted only after re-deriving its duals
    double repair_residual = 0;
  };
  UserSolutionCertification user_solution_cert_;
  // Runs the certification gate on a candidate user solution and returns
  // whether it passed; a rejection is reported (once per candidate) exactly
  // where the old single-shot path reported it.  Result cached in
  // user_solution_cert_ for the arming pass that follows.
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
  // Memory stop (checkLimits): sticky once raised; the live reading is
  // rate-limited to one per memory_check_interval seconds of solve time.
  mutable std::atomic<bool> memory_stop_{false};
  mutable std::atomic<double> memory_next_check_{0.0};
  bool memoryStop() const;
  // The free-memory floor (bilevel_min_free_memory), read by memoryStop and by
  // every worker of the asynchronous tree at each pass of its loop.  Lock-
  // free: a reading below the floor latches floor_reached_ with the values
  // the warning prints; the status and the warning are memoryStop's.
  mutable std::atomic<bool> floor_reached_{false};
  mutable std::atomic<double> floor_available_mb_{0.0};
  mutable std::atomic<double> floor_mb_{0.0};
  mutable std::atomic<double> floor_rss_mb_{0.0};
  bool freeMemoryFloorReached() const;
  // The asynchronous tree's worker queues (live and public), which hold its
  // open nodes instead of `nodequeue`: the tree driver attaches them to
  // this tally for the loop's duration, so the tree memory limit sees them
  // while the workers run (asyncTreeMemoryReached, read by
  // HighsSearch::checkLocalLimits) and at every check of memoryStop.
  // async_retained_bytes_: the workers' LP solver state the limit adds,
  // recounted by the main thread at the loop's start and at every pause.
  // async_memory_reached_: a worker saw the estimate reach the limit; the
  // next memoryStop raises the stop even when the frontier the workers
  // dropped at the stop brought the estimate back below it.
  HighsNodeQueue::SharedTally async_queue_tally_;
  bool async_queue_tally_live_ = false;
  std::atomic<int64_t> async_retained_bytes_{0};
  mutable std::atomic<bool> async_memory_reached_{false};
  mutable std::atomic<int64_t> async_memory_reached_bytes_{0};
  bool asyncTreeMemoryReached() const;
  // The open nodes the asynchronous tree left in its worker queues at a
  // limit stop (the solving report's "Open nodes" line adds them to
  // `nodequeue`; nodes also counts the stacks the workers dropped at the
  // stop, which hold no storage), and the largest footprint of its queues.
  HighsNodeQueue::Footprint async_frontier_;
  double async_peak_footprint_bytes_ = 0.0;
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
  // Open-node count shown by printDisplayLine while the asynchronous search
  // owns the nodes (they live in per-worker queues, not in `nodequeue`);
  // -1 = show nodequeue.numActiveNodes() as usual.
  int64_t display_open_nodes_override_ = -1;
  // --- Probe by-products beyond fixings (root bound, dual proofs) ---
  // A dual proof harvested from a refuted probe LP: sum vals*x <= rhs, valid
  // for every improving solution (cutoff-conditional, the same class as the
  // probe fixings). Globalized by computeDualProof against a PRISTINE
  // baseline domain (the live global domain on the serial path; a pass-start
  // snapshot for the parallel pass's workers), so the forced side and
  // pass-local decisions are folded into the rhs.
  struct ProbeProof {
    std::vector<HighsInt> inds;
    std::vector<double> vals;
    double rhs;
  };
  // Cross-worker decision bus for the parallel root probe pass: each worker
  // pushes the decisions it finds and drains the others' at pair boundaries,
  // so the refutation cascade couples across slices. All decisions are globally cutoff-valid
  // regardless of discovery order (the preserved slice-fan-out validity
  // argument), so the bus is the only synchronization. `proved` is set on
  // root closure and doubles as the workers' cancel flag.
  struct ProbeShare {
    std::mutex m;
    std::vector<HighsDomainChange> decisions;
    std::atomic<bool> proved{false};
    // Pass-level effort gates.  A parallel pass lasts as long as its slowest
    // worker, so one worker stopping alone saves no wall time and only drops
    // the fixings the rest of its slice would find (nw04-0.100000, 4
    // workers, per-worker gates: same probe time, 1788 instead of 2018
    // decisions).  A loop therefore stops only once EVERY worker is idle in
    // it -- its gate tripped, or past the loop -- like the serial pass,
    // whose gates stop the whole pass.  Indexed by loop kind (0 = column,
    // 1 = row pairs) and the loop's invocation number within the pass
    // (every worker runs the same sequence); the stop latches.
    static constexpr int kGateSlots = 8;
    int num_workers = 1;
    std::atomic<int> gate_idle[2][kGateSlots];
    std::atomic<bool> gate_stop[2][kGateSlots];
    ProbeShare() {
      for (int k = 0; k < 2; ++k)
        for (int s = 0; s < kGateSlots; ++s) {
          gate_idle[k][s].store(0, std::memory_order_relaxed);
          gate_stop[k][s].store(false, std::memory_order_relaxed);
        }
    }
  };
  // Improving-solution lower bound harvested from probe passes: every
  // solution takes one side of each pair, so opt(improving) >= min(zA, zB)
  // per pair and the pass-wide max is a valid global lower bound once
  // combined with the incumbent (any non-improving solution is >= cutoff
  // > this value). Folded into every updateLowerBound call; offset
  // round-trips through runSetup like lower_bound itself.
  double compl_probe_improving_lb_ = -kHighsInf;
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
  // Strong-branching scores harvested from LP-backed probing: for each column,
  // the root-LP objective degradation from forcing that column to zero (a
  // free by-product of the probe LP solves, valid because a non-refuted probe
  // solved to optimality below the cutoff). Indexed by column; -1 = no score.
  // Consumed when the selected complementarity branching policy seeds
  // pseudocosts from the probe (rule 2 / "probe", see
  // complementarityBranchingSeedsPseudocost). Sized/filled in
  // complementarityRootProbe.
  std::vector<double> compl_force0_degradation_;
  // The pin value the probed force imposed on that column (0 for dual
  // columns and lower-side primal members; an upper-side primal member is
  // pinned UP at its reference bound).  Lets the pseudocost seeding compute
  // the signed move target - rootvalue instead of assuming "down to 0".
  std::vector<double> compl_force0_target_;

  // LEVERAGE-PROMOTED BRANCHING CANDIDATES (docs: compl_probe.md).
  // Column-pair indices whose root-probe TWO-SIDED value min(zA, zB) closes a
  // large fraction of the root gap, best first.  These are exactly the pairs
  // whose dual-zero child unlocks a mass FBBT cascade -- and, because the node
  // LP typically SATISFIES such a pair (its dual sits at 0 in the LP), the
  // ordinary violation filter in HighsSearch::complementarityBranch never
  // admits them as candidates.  The list lets complementarityBranch branch
  // on them anyway.  PRIORITY ONLY: a complementarity pair is a valid
  // dichotomy whether or not the node LP violates it, and both children are
  // still required to strictly tighten the local domain, so this can never
  // affect correctness.
  // Rebuilt by complementarityRootProbe (per restart, in the CURRENT index
  // space); empty when the probe did not run.
  std::vector<HighsInt> compl_leverage_pairs_;
  // The complementarity branching-point strategy's per-solve state (the
  // "auto" face-canonical decision; see ComplementarityBranching.h)
  // and the engine's statistics of the strategy points.
  beers::mip::ComplBranchPointSolveState compl_branch_point_;
  beers::mip::ComplBranchPointStats compl_branch_point_stats_;

  // BEERS_NODE_PROFILE diagnostic: cumulative wall time in the per-node entry
  // FBBT propagation (localdom.propagate() at evaluateNode entry -- the dense
  // KKT-row propagation) vs the node LP resolve, and the node count. Reported
  // once at cleanup. Serial only (the solver runs single-threaded).
  double node_prop_time_ = 0.0;
  double node_lp_time_ = 0.0;
  int64_t node_eval_count_ = 0;
  // Residual decomposition (BEERS_NODE_PROFILE): whole-evaluateNode() wall and
  // whole-branch() wall. in-eval bookkeeping = eval_total - lp - prop; the
  // branch wall covers branching-candidate selection + child-node open; the
  // remainder of tree time is pure search-loop overhead (stack/backtrack).
  double node_eval_total_time_ = 0.0;
  double node_branch_time_ = 0.0;
  // Driver-loop segments (serial, BEERS_NODE_PROFILE): where the ~search-loop
  // wall outside evaluateNode()/branch() goes.
  double drv_queue_time_ = 0.0;    // installNode: popBestNode/popBestBound + push
  double drv_sepa_time_ = 0.0;     // separate + storeBasis + isBasisConsistent
  double drv_prune_time_ = 0.0;    // currentNodePruned -> backtrack + gdom.propagate
  double drv_plunge_time_ = 0.0;   // backtrackPlunge + conflict aging
  double drv_sepa_separate_time_ = 0.0;  // just the sepa_ptr_->separate() call
  double drv_sepa_basis_time_ = 0.0;     // storeBasis + isBasisConsistent
  // separating-node counter (freq gate); atomic because every parallel
  // worker increments it on each separating node
  // In-eval bookkeeping sub-split (BEERS_NODE_PROFILE): non-LP, non-prop work
  // inside evaluateNode(). flush = lp->flushDomain + setObjectiveLimit; prelp =
  // symmetry + pseudocost inference before the LP; post = derived remainder
  // (storeBasis, computeBestEstimate, performAging, compl-feasibility check).
  double node_flush_time_ = 0.0;
  double node_prelp_other_time_ = 0.0;
  double node_commit_time_ = 0.0;      // NodeRelaxation::commitSolve()
  double node_estimate_time_ = 0.0;    // start handle + best estimate
  // Post-LP reduced-cost fixing block (gap branch): degenerate duals +
  // propagateRedCost + complementarityRedcostTighten + second propagate.
  double node_redcost_time_ = 0.0;
  int64_t node_redcost_boundchg_ = 0;
  int64_t node_redcost_infeas_ = 0;
  // Direct per-LP-call profiling (BEERS_NODE_PROFILE): number of node LP resolves
  // and the LP iterations they consumed, to report ms/call, iters/call, ms/iter.
  int64_t node_lp_calls_ = 0;
  int64_t node_lp_iters_ = 0;
  int64_t node_lp_iter_hist_[8] = {0, 0, 0, 0, 0, 0, 0, 0};  // 0,1,2,3,4-7,8-15,16-31,32+
  // Sub-split of resolveLp wall (BEERS_NODE_PROFILE): flushDomain, the raw
  // optimizeLp solve, and (by subtraction) post-solve extraction.
  double node_lp_flush_time_ = 0.0;
  double node_lp_solve_time_ = 0.0;
  // Yield of the entry propagation: bound changes it derives, and how often it
  // detects infeasibility (pruning the node before the LP solve). Low yield +
  // high time => the dense FBBT is mostly redundant re-derivation.
  int64_t node_prop_boundchg_ = 0;
  int64_t node_prop_infeas_ = 0;
  // Same yield split for the complementarity propagator alone (called inside
  // propagate()): its time, the bound changes it derives, how often it prunes,
  // and its call count. Lets us separate the compl-propagate yield from the
  // generic KKT FBBT yield. BEERS_NODE_PROFILE only.
  double compl_prop_time_ = 0.0;
  int64_t compl_prop_changes_ = 0;
  int64_t compl_prop_infeas_ = 0;
  int64_t compl_prop_calls_ = 0;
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
  // Candidate points rejected by the original-space check (after any repair
  // LP), and the largest violation among them, for the end-of-solve report.
  int64_t num_rejected_points_ = 0;
  double max_rejected_violation_ = 0.0;
  // Leaves whose LP point passed the presolved test but was rejected after
  // postsolve: re-solved once at a tighter LP tolerance (retried), accepted
  // after that re-solve (rescued), re-branched on the pairs violated in the
  // original space, or pruned as before because no such pair was
  // branchable.
  std::atomic<int64_t> rejected_leaves_retried_{0};
  std::atomic<int64_t> rejected_leaves_rescued_{0};
  std::atomic<int64_t> rejected_leaves_branched_{0};
  std::atomic<int64_t> rejected_leaves_pruned_{0};
  // The search rules that only a node relaxation other than the default
  // reaches (beers/node/node_relaxation.h): leaf points whose lambda the
  // search completed (or failed to), nodes re-evaluated with a temporary
  // default relaxation, node separations through the pools alone and the
  // rows they refused.
  std::atomic<int64_t> node_lambda_completions_{0};
  std::atomic<int64_t> node_lambda_completion_failures_{0};
  std::atomic<int64_t> node_recoveries_{0};
  std::atomic<int64_t> node_pool_separations_{0};
  std::atomic<int64_t> node_refused_cut_rows_{0};
  // Capacity cuts (SdCapBoundCuts) added while the parallel lock is on, in
  // total and by workers other than worker 0 (the main thread); the -V
  // [async-tree] line reports them, so a test can see that a worker
  // separated a capacity cut with its own incumbent bound.
  std::atomic<int64_t> sdcap_cuts_parallel_{0};
  std::atomic<int64_t> sdcap_cuts_side_workers_{0};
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
  // Knob block for one probePass call (the former flat bool/double tail).
  // Defaults reproduce the historical parameter defaults.
  struct ProbePassConfig {
    // Harvest one-sided bounds into compl_force0_degradation_/_target_
    // (serial only -- member write, not thread-safe).
    bool seed_pseudocost = false;
    // Scan the row-pair loop at all.
    bool do_row_pairs = true;
    // A pass on a copy of the global domain while the tree is open
    // (incumbentCutoffDecides): it makes row pins too, which stay in that
    // copy; the caller applies only the column decisions.
    bool count_only = false;
    // Row-pair indices this pass scans, in this order (nullptr = every row
    // pair in index order).  The parallel root probe hands each worker a
    // round-robin slice: on the xu / interKP / bmilplib families the row
    // pins are the only refutation source, so slicing only the column
    // pairs (the pre-2026-09-22 fan-out) left the whole productive loop on
    // worker 0 and the pass structurally serial.
    const std::vector<size_t>* row_order = nullptr;
    // Effort-clock gates (tail abort, futility abort), on for every pass.  A
    // parallel worker runs them on a clock that leaves out the
    // re-optimisation forced by applying peer decisions (gateElapsed in
    // probePass): on the raw meter its futile stretches accrued that effort
    // and the gates fired mid-slice (xu1000, 4 workers: three workers stopped
    // after one decision each, 80 fixings lost, tree 4x), which is why they
    // were once switched off for parallel passes altogether.
    bool effort_gates = true;
    // Absolute mipsolver.timer_ deadline: stops the pass once timer_.read()
    // reaches it -- the serial root probe passes the global time limit so a
    // single blocking pass cannot overrun -t.
    double deadline = kHighsInf;
  };
  // Optional by-product sinks of one probePass call (the former out-pointer
  // tail); nullptr = do not collect.
  struct ProbePassOutputs {
    // Max-over-pairs min(zA, zB): a valid improving-solution lower bound.
    double* improving_lb = nullptr;
    // Globalized dual proofs of refuted evals (built by the LP's run();
    // see ProbeProof).
    std::vector<ProbeProof>* proofs = nullptr;
    // Sized to the column-pair count, caller-initialized to -inf: each pair's
    // TWO-SIDED value min(zA, zB) -- what branching on that pair is actually
    // worth, as opposed to either side's one-sided bound.  Feeds the leverage
    // promotion (compl_leverage_pairs_).
    std::vector<double>* pair_minz = nullptr;
    // Cross-worker decision bus of the parallel root pass (in/out).
    ProbeShare* share = nullptr;
    // Parallel pass only: incumbent candidates the pass's LP copies found
    // (pre-sniff rounding).  Buffered, because no worker may write the
    // incumbent during the pass; the main thread adds them after the join.
    std::vector<DeferredSolution>* solutions = nullptr;
  };
  // THE one complementarity probe pass -- shared by the serial root probe and
  // the parallel pass's workers (caps + LP warm-up + column/row probing +
  // yield-stall). Knobs and by-product sinks in the structs above. Returns
  // true iff root closure was proved. See the .cpp.
  bool probePass(HighsDomain& dom, HighsLpRelaxation* lp, double cutoff,
                 const std::vector<size_t>& order, size_t stall_limit,
                 std::atomic<bool>& cancel, std::vector<HighsDomainChange>& out,
                 const ProbePassConfig& config,
                 const ProbePassOutputs& outputs);
  // One-shot FBBT of a harvested probe proof against the global domain
  // (main thread only): derives bound tightenings from sum vals*x <= rhs
  // over the current global bounds. Returns the number of changes.
  HighsInt applyProbeProofFBBT(const ProbeProof& proof);
  // Fold a probe-derived improving-solution bound into the persistent
  // maximum (see compl_probe_improving_lb_).
  void updateProbeImprovingLb(double lb) {
    if (lb > compl_probe_improving_lb_) compl_probe_improving_lb_ = lb;
  }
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
  // LP columns whose bounds the LP relaxation leaves looser than the
  // global domain's at the first model load (HighsLpRelaxation::
  // keepModelFreeSides), for the restart log line.
  HighsInt lpFreeSideColsFirstRound_ = 0;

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
  // the ORIGINAL space: complPairViolation (the residual judged in the
  // bound-test form, as solutionFeasible does) > feastol or lambda <
  // -feastol, measured on the original pair's reference bound.  Used to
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
  bool mixedPairRestartPolicy() const;
  // Restart a pure-pair model once the tree has improved the incumbent by a
  // large share of the gap since this tree started, so presolve and the
  // cutoff-driven root probe re-run under the new cutoff (bilevel_pair_restarts,
  // default on; serial tree only for pure-pair models).  A pair model with
  // integer columns takes the same trigger under mixedPairRestartPolicy(), in
  // the serial and the asynchronous tree.
  // `ref_ub` / `ref_lb` = upper_bound / lower_bound when this tree started
  // (both frozen, so the yardstick does not shrink as the dual bound rises).
  bool pairIncumbentRestartDue(double ref_ub, double ref_lb) const;
  // Whether the incumbent's cutoff decides something on a pair model with
  // integer columns, checked before its incumbent or guessed-cutoff restart
  // when cutoffCheckApplies: the pairs the model's bounds leave open that
  // are resolved -- in the global domain, or by one complementarity probe
  // pass under the cutoff on a copy of it -- make up kRestartDecidedPercent
  // of them, or the global domain has fixed that share of the integer
  // columns (percentageInactiveIntegers).  Sets cutoff_decided_pairs_,
  // cutoff_open_pairs_, cutoff_check_proved_ and cutoff_check_decisions_.
  // (measurements: docs/restart_policy.md, issue #271)
  bool incumbentCutoffDecides();
  // Whether the check applies: the stall flag is set, and the global domain
  // has tightened the bounds of fewer than kRestartDecidedPercent of the
  // columns past the model's (a rebuild with more of them is not
  // byte-identical).  Sets cutoff_tightened_cols_ (those columns).
  bool cutoffCheckApplies();
  HighsInt cutoff_tightened_cols_ = 0;
  // The stock root restart's fixing rate, in percent
  // (percentageInactiveIntegers), applied to the pairs as well.
  static constexpr double kRestartDecidedPercent = 10.0;
  // Cumulative admission budget of the complementarity probe passes
  // (complementarityRootProbe) and of the check passes of
  // incumbentCutoffDecides: deterministic LP and propagation work units when
  // the deterministic effort clock runs a bilevel model, wall seconds
  // otherwise.
  static constexpr double kComplProbeBudget = 5.0;
  // What the last incumbentCutoffDecides found: the open pairs it counted
  // resolved (in the global domain or by its probe pass), the open pairs
  // (-1: not counted, the integer columns decided),
  // those of the resolved ones that only the pass resolved, whether the pass
  // proved that no improving solution exists, and the pass's decisions.
  HighsInt cutoff_decided_pairs_ = 0;
  HighsInt cutoff_open_pairs_ = 0;
  HighsInt cutoff_probe_pairs_ = 0;  // of cutoff_decided_pairs_, by the pass
  bool cutoff_check_proved_ = false;
  double cutoff_check_time_ = -1.0;  // the pass's seconds, -1: no pass
  // Wall seconds of all check passes; charged to the wall budget beside
  // root_probe_time_, and reported in the tree's time.
  double cutoff_check_wall_ = 0.0;
  std::vector<HighsDomainChange> cutoff_check_decisions_;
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
  // Install sd_first_lp_basis (extended by any later rows as basic) on the
  // root LP before its first solve when the SD root block asked for it; returns
  // true iff a basis was installed.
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
  // points deferred while the lock was on (deferred_node_queries_), newest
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
