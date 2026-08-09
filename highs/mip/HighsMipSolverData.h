/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef HIGHS_MIP_SOLVER_DATA_H_
#define HIGHS_MIP_SOLVER_DATA_H_

#include <atomic>
#include <condition_variable>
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
  kSolutionSourceHighsSolution,       // Y
  kSolutionSourceZiRound,             // Z
  kSolutionSourceTrivialL,            // l
  kSolutionSourceTrivialP,            // p
  kSolutionSourceTrivialU,            // u
  kSolutionSourceTrivialZ,            // z
  kSolutionSourceCleanup,
  kSolutionSourceCount
};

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
  std::deque<HighsMipWorker> workers;
  bool parallel_lock;
  // Sticky per-worker subtree tree-search mode (HBS_TREE_SUBTREE). When on, each
  // worker refills from its OWN local node queue first and only pops from the
  // global queue to steal when idle, so nodes stay in the worker that created
  // them (warm basis, best-first LB progress per subtree). Off = upstream
  // synchronized-plunge shared-queue model. Set in HighsMipSolver::run.
  bool subtree_mode_ = false;

  // Shared complementarity node-cut globalization kill-switch state. The phase
  // decision (probing -> active/disabled once kGlobalizeMinAttempts shifted-apex
  // attempts have accrued and the margin-death rate is known) must be made on
  // the AGGREGATE cross-worker sample. Kept per-separator, each parallel worker
  // sees only its fragment of attempts, so some wrongly re-enable the general*-
  // family pathology that the single serial sample correctly disables -- which
  // freezes the bound. Aggregating here makes every worker decide as serial does.
  // phase: 0 = probing, 1 = active, 2 = disabled. Reset per search phase in
  // runSetup(). See HighsComplementarityCuts.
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
  // SD-cut dry-out: cuts added since the global dual bound last improved,
  // and the bound at that time.  When the counter passes the limit the SD
  // separator disables itself for the rest of the solve -- cut yield
  // without bound progress is churn (measured: xuLarge 44 root cuts/1409
  // refine LPs to a frozen bound; rndgraph 578 node cuts, bound 0.0).
  // Atomic (like globalize_*/cutuse_*): written from separation, which
  // parallel tree search would run in workers.  A racing double-reset of
  // the counter is benign; torn reads are what the atomics prevent.
  std::atomic<double> sd_dryout_ref_bound_{-kHighsInf};
  std::atomic<HighsInt> sd_cuts_since_gain_{0};
  // Refinement latch (HIGHS_SD_REFINE_BUDGET_MS): the cut-dryout above keys on
  // cuts ADDED since a bound gain, so on families that add zero cuts (xuLarge:
  // the true bilinear gap is violated but no McCormick box tightening can flip
  // a slack cut -- needs branching) it never trips, and phase-2 OBBT
  // refinement burns its full LP budget every separation round to no effect
  // (measured: xuLarge800-2 root separation 11.3s / 115 refine LPs / 0 wins).
  //
  // The latch budgets refinement by WALL TIME, not LP count: a refine LP is
  // ~66ms on xuLarge's 1600-col KKT relaxation but ~0.3ms on interdiction55-10
  // (166 cols), and an LP-count cap that stops xuLarge fast also starves
  // interdiction, whose cheap refinement tightens OBBT bounds that strengthen
  // its node cuts (measured: latching it cost 2633->3995 nodes at 0 wins). A
  // time budget self-scales -- 1s buys ~15 futile xuLarge LPs (fixes the 13s)
  // but thousands of interdiction LPs (never cuts its useful refinement).
  // micros: refinement wall spent since the last win; when it passes the
  // budget, phase-2 refinement (and its background prefetch) is skipped. lps:
  // a parallel diagnostic count (feeds the max-lps-to-win census stat). Both
  // reset on a refine win or any lower-bound gain so productive/branch-opened
  // phases re-arm. Atomic for the same reason as the cut-dryout counter.
  std::atomic<long> sd_refine_micros_since_win_{0};
  std::atomic<HighsInt> sd_refine_lps_since_win_{0};
  // Provisional root SD cuts (HighsSdProjectedCuts): pool indices of the
  // cuts added by the most recent ROOT separator call plus the root LP
  // objective at add time.  On the separator's next call (the round loop
  // resolved the LP in between) no objective lift means the cuts were
  // bound-neutral vertex churn -- measured on a single root cut to inflate
  // the tree ~4x on assignment interdiction -- and they are RETRACTED from
  // pool and LP; two retraction strikes latch root SD separation off for
  // this solve.  Purely bound-response-driven: no instance or family
  // knowledge.  Root eval is serial, so plain members; pending indices are
  // cleared in runSetup (pools are rebuilt across restarts), the strike
  // count and latch persist (instance-level evidence).
  // Pending entries carry the pool rhs recorded at add time: pool slots can
  // be aged out and reused between record and verdict (5x performAging after
  // root eval, OBBT pushes at nodes), so an index alone may point at an
  // unrelated cut by verdict time -- retract only when the rhs still matches.
  std::vector<std::pair<HighsInt, double>> sd_pending_cuts_;
  double sd_pending_obj_ = -kHighsInf;
  HighsInt sd_root_retract_strikes_ = 0;
  bool sd_root_churn_latch_ = false;
  // Root LP objective at the last retraction: while the root LP still sits
  // at this level the vertex is unchanged and re-deriving would reproduce
  // the very cut just retracted -- another pointless exposure round.  The
  // second strike (and the latch) is reserved for a genuinely moved vertex.
  double sd_retract_obj_ = -kHighsInf;
  // True exactly while evaluateRootNode runs (set around the single call in
  // HighsMipSolver::run, so mid-eval restarts stay inside the window).  The
  // reliable root-vs-node signal for separators: num_nodes is only flushed
  // after a plunge completes and reads 0 for the entire first plunge.
  // Written serially before workers start; workers only read.
  bool root_eval_active_ = false;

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
  // (HIGHS_USERSOL_NODE_FREQ, read in runSetup; 0 = off).  Nodes shallower
  // than HIGHS_USERSOL_MIN_DEPTH neither publish nor advance the cadence:
  // their LP points sit close to the root point and make poor re-seeds.
  int64_t usersol_node_freq_ = 0;
  int64_t usersol_min_depth_ = 0;
  int64_t usersol_node_count_ = 0;
  double firstlpsolobj;
  HighsBasis firstrootbasis;
  double rootlpsolobj;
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
  // Whether runSetup may re-arm the probe (reset complprobeupperlimit).
  // performRestart clears it when the rebuilt presolved model came back
  // unchanged (same dims/nonzeros/pair counts): the follow-up probe pass
  // would then re-run with the same cutoff against the same domain and is
  // provably dry. Stays true when the rebuild changed anything -- the
  // post-restart pass is load-bearing there (see the runSetup NOTE).
  bool compl_probe_rearm_ = true;
  // Restart-churn guard, scoped to models WITH complementarity pairs: set
  // by performRestart when the rebuilt presolved model came back
  // byte-identical to the one it replaced (the same signature the
  // compl_probe_rearm_ decision uses).  The restart triggers key on
  // percentageInactiveIntegers(), a level (not a delta): an unchanged
  // rebuild leaves that level exactly where it was, so the trigger re-fires
  // forever -- measured on cclw/interdiction45-1 -r mip-lp as 7
  // byte-identical restarts (same rows/cols/nz/pairs) straight into the
  // time limit.  Once set, restartAllowed() returns false: a restart that
  // provably changed nothing has demonstrated that further rebuilds from
  // this state are dry.  Pair-free models keep stock behavior.
  bool restart_sig_stalled_ = false;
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
  // Cumulative wall time in the MIP user-solution callback (which in the
  // bilevel wrapper runs the PADM root heuristic); reported as "padm" and
  // subtracted from "other" in the [root-timing] block.
  double user_solution_cb_time_ = 0.0;
  // Of user_solution_cb_time_, the part spent in NODE-origin (Dive) callbacks
  // -- the node-level PADM/rounding/FJ heuristics fired every K-th open node.
  // The remainder (user_solution_cb_time_ - this) is the true root-heuristic
  // time.  Keeps the solving report from mislabelling node work as "root
  // heuristics".
  double user_solution_cb_node_time_ = 0.0;
  // NOTE: the *_time_ accumulators above are read via before/after deltas in
  // the [root-timing] block and must stay purely cumulative -- do NOT reset
  // them in runSetup (internal restarts call runSetup mid-root evaluation).
  std::unique_ptr<HighsLpRelaxation> complprobelp;

  // --- Background side-probe (HIGHS_COMPL_PROBE_BACKGROUND, j>=2) ---
  // A fully independent side thread (its OWN thread-local HiGHS scheduler, so
  // its LP solves are safe -- see initialize_scheduler in backgroundProbeLoop)
  // probes private copies (root-domain snapshot + LP copy) under the latest
  // incumbent cutoff, appending globally-valid fixings to bgprobe_queue_ under
  // bgprobe_mutex_. It is NOT coupled to plunges/barriers. The MAIN tree thread
  // is the sole writer of getDomain()/the node queue: it drains + applies the
  // fixings at the sync barrier (required regardless). bgprobe_cancel_ tears the
  // probe down (tree done / restart); bgprobe_cutoff_ is re-armed on incumbent
  // improvement; bgprobe_active_ guards the spawn/join lifecycle.
  std::thread bgprobe_thread_;
  std::vector<HighsDomainChange> bgprobe_queue_;
  std::mutex bgprobe_mutex_;
  // Wakes the idle side-probe promptly on a cutoff re-arm or teardown
  // (instead of a fixed sleep poll). Guarded by bgprobe_mutex_.
  std::condition_variable bgprobe_cv_;
  std::atomic<bool> bgprobe_cancel_{false};
  std::atomic<double> bgprobe_cutoff_{kHighsInf};
  std::atomic<bool> bgprobe_proved_{false};
  bool bgprobe_active_ = false;
  // Cumulative side-probe impact, reported at solve end (main thread only).
  int64_t bgprobe_fixings_total = 0;
  int64_t bgprobe_nodes_killed = 0;
  // --- Probe by-products beyond fixings (HBS_PROBE_ROOTLB / _DUALPROOF) ---
  // A dual proof harvested from a refuted probe LP: sum vals*x <= rhs, valid
  // for every improving solution (cutoff-conditional, the same class as the
  // probe fixings). Globalized by computeDualProof against a PRISTINE
  // baseline domain (live global domain on the serial path; the spawn-time
  // snapshot on the bg path), so the forced side and pass-local decisions
  // are folded into the rhs.
  struct ProbeProof {
    std::vector<HighsInt> inds;
    std::vector<double> vals;
    double rhs;
  };
  // Cross-worker decision bus for the parallel root probe pass
  // (HIGHS_COMPL_PROBE_PAR): each worker pushes the decisions it finds and
  // drains the others' at pair boundaries, so the refutation cascade
  // couples across slices. All decisions are globally cutoff-valid
  // regardless of discovery order (the preserved slice-fan-out validity
  // argument), so the bus is the only synchronization. `proved` is set on
  // root closure and doubles as the workers' cancel flag.
  struct ProbeShare {
    std::mutex m;
    std::vector<HighsDomainChange> decisions;
    std::atomic<bool> proved{false};
  };
  // Improving-solution lower bound harvested from probe passes: every
  // solution takes one side of each pair, so opt(improving) >= min(zA, zB)
  // per pair and the pass-wide max is a valid global lower bound once
  // combined with the incumbent (any non-improving solution is >= cutoff
  // > this value). Folded into every updateLowerBound call; offset
  // round-trips through runSetup like lower_bound itself.
  double compl_probe_improving_lb_ = -kHighsInf;
  // Side-probe hand-off for the by-products (queue under bgprobe_mutex_;
  // atomic monotone max for the bound).
  std::vector<ProbeProof> bgprobe_proofs_;
  std::atomic<double> bgprobe_improving_lb_{-kHighsInf};
  // Strong-branching scores harvested from LP-backed probing: for each column,
  // the root-LP objective degradation from forcing that column to zero (a
  // free by-product of the probe LP solves, valid because a non-refuted probe
  // solved to optimality below the cutoff). Indexed by column; -1 = no score.
  // Consumed by mip_complementarity_branching_rule == 2. Sized/filled in
  // complementarityRootProbe.
  std::vector<double> compl_force0_degradation_;
  // The pin value the probed force imposed on that column (0 for dual
  // columns and lower-side primal members; an upper-side primal member is
  // pinned UP at its reference bound).  Lets the pseudocost seeding compute
  // the signed move target - rootvalue instead of assuming "down to 0".
  std::vector<double> compl_force0_target_;
  // HBS_NODE_PROFILE diagnostic: cumulative wall time in the per-node entry
  // FBBT propagation (localdom.propagate() at evaluateNode entry -- the dense
  // KKT-row propagation) vs the node LP resolve, and the node count. Reported
  // once at cleanup. Serial only (the solver runs single-threaded).
  double node_prop_time_ = 0.0;
  double node_lp_time_ = 0.0;
  int64_t node_eval_count_ = 0;
  // Residual decomposition (HBS_NODE_PROFILE): whole-evaluateNode() wall and
  // whole-branch() wall. in-eval bookkeeping = eval_total - lp - prop; the
  // branch wall covers branching-candidate selection + child-node open; the
  // remainder of tree time is pure search-loop overhead (stack/backtrack).
  double node_eval_total_time_ = 0.0;
  double node_branch_time_ = 0.0;
  // Driver-loop segments (serial, HBS_NODE_PROFILE): where the ~search-loop
  // wall outside evaluateNode()/branch() goes.
  double drv_queue_time_ = 0.0;    // installNode: popBestNode/popBestBound + push
  double drv_sepa_time_ = 0.0;     // separate + storeBasis + isBasisConsistent
  double drv_prune_time_ = 0.0;    // currentNodePruned -> backtrack + gdom.propagate
  double drv_plunge_time_ = 0.0;   // backtrackPlunge + conflict aging
  double drv_sepa_separate_time_ = 0.0;  // just the sepa_ptr_->separate() call
  double drv_sepa_basis_time_ = 0.0;     // storeBasis + isBasisConsistent
  int64_t drv_sepa_calls_ = 0;           // separating-node counter (freq gate)
  // In-eval bookkeeping sub-split (HBS_NODE_PROFILE): non-LP, non-prop work
  // inside evaluateNode(). flush = lp->flushDomain + setObjectiveLimit; prelp =
  // symmetry + pseudocost inference before the LP; post = derived remainder
  // (storeBasis, computeBestEstimate, performAging, compl-feasibility check).
  double node_flush_time_ = 0.0;
  double node_prelp_other_time_ = 0.0;
  double node_storebasis_time_ = 0.0;  // lp->storeBasis()
  double node_aging_time_ = 0.0;       // lp->performAging()
  double node_estimate_time_ = 0.0;    // getStoredBasis + computeBestEstimate + getObjective
  // Post-LP reduced-cost fixing block (gap branch): degenerate duals +
  // propagateRedCost + complementarityRedcostTighten + second propagate.
  double node_redcost_time_ = 0.0;
  int64_t node_redcost_boundchg_ = 0;
  int64_t node_redcost_infeas_ = 0;
  // Direct per-LP-call profiling (HBS_NODE_PROFILE): number of node LP resolves
  // and the LP iterations they consumed, to report ms/call, iters/call, ms/iter.
  int64_t node_lp_calls_ = 0;
  int64_t node_lp_iters_ = 0;
  int64_t node_lp_iter_hist_[8] = {0, 0, 0, 0, 0, 0, 0, 0};  // 0,1,2,3,4-7,8-15,16-31,32+
  // Sub-split of resolveLp wall (HBS_NODE_PROFILE): flushDomain, the raw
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
  // generic KKT FBBT yield. HBS_NODE_PROFILE only.
  double compl_prop_time_ = 0.0;
  int64_t compl_prop_changes_ = 0;
  int64_t compl_prop_infeas_ = 0;
  int64_t compl_prop_calls_ = 0;
  // 3-way complementarity branching (HBS_3WAY_BRANCH) fire-rate accounting,
  // reported at the end of the solve when the flag is on.  `compl3_col_`
  // counts every COLUMN-pair complementarity branch (the 2-way population the
  // rule can act on), `compl3_planned_` those where the winning pair's partner
  // qualified so a 3-way plan was recorded, and `compl3_fired_` those where
  // the plan still strictly tightened at second-stage install time and the
  // grandchild was actually pushed.  Atomic: tree workers share mipdata_.
  std::atomic<int64_t> compl3_col_{0};
  std::atomic<int64_t> compl3_planned_{0};
  std::atomic<int64_t> compl3_fired_{0};
  // Why a recorded plan did not fire: the dual-zero fix that creates the
  // second-stage node is propagated before the plan is installed, and that
  // propagation frequently resolves the partner pair by itself.
  std::atomic<int64_t> compl3_rej_infeas_{0};   // node already infeasible
  std::atomic<int64_t> compl3_rej_primal_{0};   // y already pinned/boxed out
  std::atomic<int64_t> compl3_rej_dual_{0};     // partner dual already zeroed
  HighsInt numintegercols;
  HighsInt maxTreeSizeLog2;

  HighsCDouble pruned_treeweight;
  double avgrootlpiters;
  double disptime;
  double last_disptime;
  int64_t firstrootlpiters;
  int64_t num_nodes;
  int64_t num_leaves;
  int64_t num_leaves_before_run;
  int64_t num_nodes_before_run;
  int64_t total_repair_lp;
  int64_t total_repair_lp_feasible;
  int64_t total_repair_lp_iterations;
  int64_t total_lp_iterations;
  int64_t heuristic_lp_iterations;
  int64_t sepa_lp_iterations;
  int64_t sb_lp_iterations;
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

  // Joins the background side-probe thread. Without this, any exception (or
  // missed exit path) between startBackgroundProbe and cleanupSolve would
  // destroy a joinable std::thread -> std::terminate, with the live thread
  // touching freed members in the interim. cleanupSolve remains the normal
  // teardown; this is the safety net.
  ~HighsMipSolverData() { stopBackgroundProbe(); }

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
  // Runs once per incumbent improvement; rootlp (when available) seeds
  // the private LP copy on first use.  Returns the number of decided
  // sides.
  HighsInt complementarityRootProbe(HighsLpRelaxation* rootlp = nullptr);
  // Self-contained, thread-safe single probe pass for the background side-probe
  // (HIGHS_COMPL_PROBE_BACKGROUND). Operates on caller-owned copies, emits
  // globally-valid fixings to `out`, touches no member mutable state. Returns
  // true iff it proved no improvement below `cutoff`. See the .cpp for the
  // validity argument.
  // Apply the root reduced-cost caps to `dom` under `cutoff` (cap each pair
  // column with reduced cost d>tol at base + (cutoff-rootlpobj)/d). Valid under
  // the cutoff; lets probes cascade like a node presolve. Reads only root
  // snapshots -> safe off-thread. Shared by the serial root probe and the
  // background side-probe (so the latter is not a weaker copy).
  void applyRootRedcostCaps(HighsDomain& dom, double cutoff);
  // THE one complementarity probe pass -- shared by the serial root probe and
  // the background side-probe (caps + LP warm-up + column/row probing +
  // yield-stall). `seed_pseudocost` harvests one-sided bounds (serial only,
  // member write). Returns true iff root closure was proved. See the .cpp.
  // `improving_lb`/`proofs` (optional) collect the pass by-products: the
  // max-over-pairs min(zA, zB) improving-solution bound, and globalized dual
  // proofs of refuted evals (built by the LP's run(); see ProbeProof).
  // `pair_z` (optional, sized to the column-pair count, caller-initialized
  // to -inf) accumulates each pair's best finite forced-LP objective -- the
  // re-sweep ordering signal: pairs that came closest to the cutoff are the
  // ones a tighter cutoff/domain refutes next.
  // `deadline` (optional, absolute value of mipsolver.timer_) stops the pass
  // once timer_.read() reaches it -- the serial root probe passes the global
  // time limit so a single blocking pass cannot overrun -t; the background
  // side-probe keeps the default (its cancel flag owns termination there).
  bool probePass(HighsDomain& dom, HighsLpRelaxation* lp, double cutoff,
                 const std::vector<size_t>& order, size_t stall_limit,
                 std::atomic<bool>& cancel, bool seed_pseudocost,
                 bool force_row_pins, std::vector<HighsDomainChange>& out,
                 bool stream_live = false, double* improving_lb = nullptr,
                 std::vector<ProbeProof>* proofs = nullptr,
                 std::vector<double>* pair_z = nullptr,
                 ProbeShare* share = nullptr, bool do_row_pairs = true,
                 double deadline = kHighsInf);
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
  // aggressiveness knob, not a validity one. Shared by the serial root probe
  // and the background side-probe.
  std::vector<size_t> complementarityProbeOrder() const;
  // DIAGNOSTIC (HBS_PROBE_DEPTH2): measure whether forcing combinations of
  // complementarity sides (depth-2 + full-commit ceilings) reaches the cutoff
  // where single sides do not -- the go/no-go for multi-literal dual-proof
  // cuts. No-op unless the env is set. See the .cpp.
  void complementarityProbeDepth2Diag(HighsLpRelaxation* lp, double cutoff);
  // Whether the background side-probe owns complementarity probing (default for
  // j>=2): the tree starts immediately and the bg probes concurrently instead of
  // the serial root probe blocking the root for ~5s. When true, the serial root
  // probe is skipped. Needs a spare thread (num_threads>=2);
  // HIGHS_COMPL_PROBE_BACKGROUND=0/1 overrides the default.
  bool complementarityBackgroundEnabled() const;
  // Background side-probe lifecycle (see the members above and the .cpp).
  void backgroundProbeLoop(HighsDomain& dom, HighsLpRelaxation& lp,
                           const std::vector<size_t>& order, size_t stall_limit,
                           const HighsDomain* proof_baseline = nullptr);
  void startBackgroundProbe(HighsLpRelaxation& rootlp);
  void stopBackgroundProbe();
  void backgroundProbeSetCutoff(double cutoff);
  bool backgroundProbeDrain(std::vector<HighsDomainChange>& out);
  // Drain the side-probe's non-fixing by-products at the same barrier:
  // moves queued dual proofs to `proofs` and returns the published
  // improving-solution bound (-inf if none).
  double backgroundProbeDrainByproducts(std::vector<ProbeProof>& proofs);
  // Seed (or refresh, until first consumed) the private probing LP from a
  // dual-feasible root LP so incumbent-triggered probes can be LP-backed
  // even when the incumbent arrives after root processing.
  void complementarityProbeSeedLp(HighsLpRelaxation& lprelax);
  void init();
  void basisTransfer();
  void checkObjIntegrality();
  void runMipPresolve(const HighsInt presolve_reduction_limit);
  // Remap bilevel_.pairs indices from original to presolved column
  // space after presolve.  Pairs where either side was eliminated are dropped.
  void remapComplementarityPairs();

  // Map the original model's seeded cuts (HighsLp::seeded_cuts_) into the
  // presolved column space and add them to the global cut pool; a cut is
  // dropped if any support column was removed or transformed by presolve.
  // Called once, at the end of the first runSetup (restart rounds carry
  // surviving pool cuts through the standard restart machinery).
  void seedCutPool();

  // Map the SD projected-cut template into the presolved column space so the
  // separator can run with presolve on; drops the template if presolve broke
  // the base form.  See remapSdTemplate / HighsSdProjectedCuts.
  void remapSdTemplate();
  // Push the ORIGINAL-space capacity-bound links through the cumulative
  // postsolve map into presolved space, so HighsSdCapBoundCuts can run WITH
  // presolve and restarts enabled. Unlike the SD template -- whose channels
  // partition a single summed identity, so losing one term invalidates the
  // whole inequality -- each capbound link is an INDEPENDENT strengthening
  // of a McCormick row that stays installed with its globally valid
  // M_reach. Dropping a link is therefore always sound: node v simply keeps
  // the weaker static row.
  void remapCapBoundLinks();
  // Push the ORIGINAL-space product links z = u * (a'x) through the
  // postsolve map into presolved space, so the propagator and the McCormick
  // separator run WITH presolve and restarts enabled. Identity-only, and
  // necessarily so: the triple asserts a NONLINEAR identity, which only a
  // pure column renaming preserves. Dropping a triple is always sound -- z
  // simply keeps its weaker static bounds.
  void remapProductTriples();
  void setupDomainPropagation();
  void saveReportMipSolution(const double new_upper_limit = -kHighsInf);
  void runSetup();
  double transformNewIntegerFeasibleSolution(
      const std::vector<double>& sol,
      const bool possibly_store_as_new_incumbent = true);
  double percentageInactiveIntegers() const;
  // No integer columns, complementarity pairs present: the regime where
  // percentageInactiveIntegers counts pairs and restart policy diverges
  // from stock MIP. One definition, so the restart gates and the log
  // wording that names the regime cannot drift apart.
  bool isPurePairModel() const;
  // Effective restart permission: mip_allow_restart, minus the pure-pair /
  // value-based-branching regime where restarts are net-harmful (see impl).
  bool restartAllowed() const;
  void performRestart();
  bool checkSolution(const std::vector<double>& solution) const;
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
    // Copied from HighsComplementarityPair::no_branch (column pairs; row
    // pairs are always branchable): the pair must not become a branching
    // candidate, but still counts in complementarityFeasible.
    bool no_branch = false;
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
  // Flat index space over the complementarity pairs: [0, pairs.size()) are the
  // column pairs, the rest are the row pairs.  Callers that need to score or
  // branch on individual pairs iterate this; callers that only need a verdict
  // use complementarityFeasible below.
  HighsInt numComplementarityPairs() const {
    return static_cast<HighsInt>(mipsolver.model_->bilevel_.pairs.size() +
                                 mipsolver.model_->bilevel_.row_pairs.size());
  }
  // Partner map over the COLUMN pairs (flat pair indices [0, pairs.size())):
  // compl_partner_[i] = j when pairs i and j share the same primal column
  // `first` on OPPOSITE sides — the lb-pair and ub-pair of one bounded
  // lower-level variable — and neither is no_branch (derived dual-dual
  // pairs never partner); -1 otherwise.  Consumed by HighsSearch's
  // partner-pair branching priority (HBS_PARTNER_PRIORITY): branching one
  // pair and then its partner in the child reaches the same leaves as the
  // sound 3-way disjunction {y=lb} u {y=ub} u {both lambdas 0}.
  //
  // Staleness: pair indices only change through a (re)presolve remap, and
  // every such remap is followed by runSetup() — initial solve and each
  // restart round — where the map is rebuilt before any tree worker runs.
  // Between rebuilds it is strictly read-only, so concurrent search
  // threads can read it without synchronization (same contract as the
  // pair vector itself).
  std::vector<HighsInt> compl_partner_;
  void complPartnerRebuild();
  // Partner of column pair `pairIdx`, or -1 (no partner / row pair index /
  // out of range).
  HighsInt complPairPartner(HighsInt pairIdx) const {
    return pairIdx >= 0 &&
                   pairIdx < static_cast<HighsInt>(compl_partner_.size())
               ? compl_partner_[pairIdx]
               : -1;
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
      const HighsDomain* clampdom = nullptr) const;
  // True when no pair is violated by more than feastol.  Optionally reports
  // the number of violated pairs and the largest violation over all pairs (the
  // display line's #Viol / MaxViol); requesting either forces a full sweep,
  // otherwise the sweep stops at the first violation.
  bool complementarityFeasible(const std::vector<double>& colvalue,
                               HighsInt* num_violated = nullptr,
                               double* max_violation = nullptr) const;
  std::vector<std::tuple<HighsInt, HighsInt, double>> getInfeasibleRows(
      const std::vector<double>& solution) const;
  bool trySolution(const std::vector<double>& solution,
                   const int solution_source = kSolutionSourceNone);
  bool rootSeparationRound(HighsMipWorker& worker, HighsSeparation& sepa,
                           HighsInt& ncuts, HighsLpRelaxation::Status& status);
  HighsLpRelaxation::Status evaluateRootLp(HighsMipWorker& worker);

  void evaluateRootNode(HighsMipWorker& worker);

  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    const int solution_source,
                    const bool print_display_line = true,
                    const bool is_user_solution = false);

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
  // dive loop on every evaluated open node
  void possiblyQueryExternalSolutionAtNode(const HighsInt depth);

  HighsInt terminatorConcurrency() const;
  bool terminatorActive() const { return terminatorConcurrency() > 0; }
  HighsInt terminatorMyInstance() const;
  void terminatorTerminate();
  bool terminatorTerminated() const;
  void terminatorReport() const;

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
