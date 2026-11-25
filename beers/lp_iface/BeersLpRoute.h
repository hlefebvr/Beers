// Private part of BeersLpBackend: the node-engine (Beers LP) route.
// MIT License.
//
// It names the engine and the conventions the engine is mapped to (the
// standard backend's basis statuses and logical columns, as the neutral
// interface defines them).  Included by the composite's own translation
// units and by tests of the route only; BeersLpBackend.h holds the route
// behind one pointer (BeersLpBackend::route_).
//
// The route answers the pair-tree node LPs, the root LP's re-solves and the
// complementarity probe re-solves (hints kLpHintBilevelPairTree,
// kLpHintBilevelRoot / kLpHintComplProbe) with the engine when a request is
// engine-shaped (warm, dual simplex, no presolve,
// no work limit except on heuristic-search node LPs (kLpHintDive), nothing
// that needs the standard solver): the live engine state (live), the
// state saved for restoreIterate (saved), the workspace the states share
// (ws), the bound edit log since the last engine solve (dirty, with the
// workspace's edit history for restored states), the checkpoint cache and
// kept starts (store, BeersLpStartStore.h) and the deterministic effort the
// engine's solves charge.  Declines fall back to the standard solver warm
// from the engine's basis (abandon).
#ifndef LP_IFACE_BEERS_LP_ROUTE_H_
#define LP_IFACE_BEERS_LP_ROUTE_H_

#include <chrono>
#include <cstdint>
#include <memory>
#include <mutex>
#include <vector>

#include "beers/lp_iface/BeersLpBackend.h"
#include "beers/lp_iface/BeersLpCleanupLane.h"
#include "beers/lp_iface/BeersLpEditLog.h"
#include "beers/lp_iface/BeersLpNodeState.h"
#include "beers/lp_iface/BeersLpStartStore.h"
#include "beers/lp_iface/LpRouteTally.h"

// Counters of the node route (the BEERS_LP_NODE_* report lines, BeersLpBackend
// ::reportRoutes).
struct BeersLpNodeStats {
  int64_t attempts = 0, accepted = 0, declined = 0;
  double synchronize_seconds = 0, fallback_seconds = 0;
  int64_t cache_hits = 0, cache_misses = 0;
  // Workspace builds refused by shape / infinite_bound, and by the engine's
  // load.
  int64_t seed_size_refusals = 0, load_refusals = 0;
  int64_t accepted_pivots[5] = {0, 0, 0, 0, 0};
  // Declines with no engine state loaded (the route's no-state slot).
  int64_t declined_no_state = 0;
  int64_t finite_iteration_attempts = 0;
  // The Beers LP node engine.
  int64_t loads = 0;          // workspace builds (model load)
  // ... on the table another backend of the model built (BeersLpSharedTable)
  int64_t shared_loads = 0;
  int64_t native_starts = 0;  // cold start from the native basis (no engine state)
  int64_t slack_starts = 0;   // cold start from the slack basis (no basis at all)
  int64_t status[beers::lp::kStatusCount] = {};      // by beers::lp::Status
  int64_t unreliable[beers::lp::kDeclineCount] = {};  // by beers::lp::Decline
  int64_t cold = 0, warm = 0, full_diffs = 0, zero_pivot = 0;
  int64_t log_replays = 0;  // restores served by the edit history
  int64_t hit_self = 0, hit_tag = 0, hit_same = 0, hit_hash = 0;
  int64_t cold_restores = 0;  // setBasis misses (pending cold start)
  // Parent start (BeersLpRoute::parentStart): node solves off the edit log whose
  // start would leave a dual phase 1 and their wrong-signed unfixes;
  // queued-node starts switched to the parent / parents named
  // (preferStart).  The store's own counters: BeersLpStartStore::Stats.
  int64_t parent_triggers = 0, parent_wrong = 0;
  int64_t parent_requests = 0, parent_starts = 0;
  // Factor epoch wakes and their giga-cycles (BEERS_LP_TIMERS=1 only).
  int64_t epoch_wakes = 0;
  double wake_gcycles = 0;
  int64_t decline_native[kLpStatusCount] = {};  // native LpStatus after a decline
  int64_t derives = 0;  // live engines derived (copy before mutate)
  int64_t iterations = 0, declined_iterations = 0;
  int64_t edits = 0;  // logged bound edits handed to warm solves
  double warm_seconds = 0, cold_seconds = 0, decline_seconds = 0;
  double derive_seconds = 0, load_seconds = 0;
  // Workspace totals, accumulated when a workspace is dropped.
  int64_t snapshots = 0, activations = 0, activation_failures = 0;
  double snapshot_seconds = 0, activation_seconds = 0, snapshot_mb = 0;
  int64_t shared_snapshots = 0;
  double shared_mb = 0;
  double ticks = 0;  // synthetic ticks charged for engine solves
  // Decline path (engine Unreliable -> native): native sync, native solve,
  // and the next engine solve after it (derive/activation included).
  double decline_sync_seconds = 0, decline_native_seconds = 0;
  int64_t decline_native_iterations = 0;
  int64_t post_decline = 0, post_decline_cold = 0, post_decline_refactors = 0;
  double post_decline_seconds = 0;
  // Native LpStatus of the solves declined as unproven_infeasible (no
  // claim by the absolute rule either: violation or ray gap within tolP),
  // tree / probe route.
  int64_t unproven_native[kLpStatusCount] = {};
  int64_t unproven_probe = 0;
  // Infeasible claims by the absolute rule whose ray fails the
  // tolP-relaxed Farkas test (declined before 2026-11-15), and failing rays the
  // absolute rule refused as well (engine counters, all workspaces).
  int64_t strict_failed = 0, absolute_refused = 0;
  // Infeasible answers of the recovery chain's tolerance claim (engine
  // counters, all workspaces; beers_lp.md, section 4.7).
  int64_t tolerance_claims = 0;
  int64_t refactors = 0, bound_flips = 0, shifts = 0;
  int64_t primal_cleanups = 0, stalls = 0, accuracy = 0, weight_seeds = 0;
  int64_t rejected_rows = 0;
  // The engine's recovery restarts (engine counters, all workspaces) by
  // step and by the decline reason of the solve's first attempt: tried,
  // answered, and the restarts' iterations by step.
  int64_t recovery_tried[beers::lp::kRecoveryCount][beers::lp::kDeclineCount] =
      {};
  int64_t recovery_answered[beers::lp::kRecoveryCount]
                           [beers::lp::kDeclineCount] = {};
  int64_t recovery_iterations[beers::lp::kRecoveryCount] = {};
  int64_t boxed_scans = 0, boxed_hits = 0, boxed_flips = 0;
  double boxed_cycles = 0;
  double cycles[beers::lp::kKernelCycleCount] = {};
  int64_t refactor_reasons[beers::lp::kRefactorReasonCount] = {
      0};  // by beers::lp::RefactorReason
  double extra_cycles[beers::lp::kExtraCycleCount] = {};
  double pass_cycles[beers::lp::kPassCycleCount] = {};
  double rprof_cycles[4] = {0};
  int64_t rprof_calls = 0;
  double minor[10] = {0};  // builds, dim, input, fill, singletons, markowitz,
                           // dense, denseBuilds, denseArea, schur
  // The structural epochs that drop a loaded engine workspace (the next
  // tree solve reloads and restarts the engine): rows added (cuts), rows deleted
  // (aging), and all drops (model loads, objective sense, raw access,
  // column events without a live state...).
  int64_t drops_all = 0, drops_row_add = 0, drops_row_delete = 0;
  // Row adds / deletes applied to the
  // loaded workspace in place instead of a drop: batches and rows, and
  // events that still dropped (engine refusal, active-row exchange failure).
  int64_t row_append_batches = 0, rows_appended = 0, row_delete_batches = 0,
          rows_deleted = 0;
  int64_t row_event_drops = 0;
  // Column and coefficient events on a loaded workspace that carried the
  // live basis instead of dropping it (carryBasis): column appends,
  // column deletes, coefficient changes; the columns appended and
  // deleted; deleted basic columns whose basis position went to a logical
  // chosen on the live factor (repairs) or, without a factor or a fitting
  // logical, to the first nonbasic logical in row order (fills).  Cost-edit
  // batches the loaded workspace took without a drop.
  int64_t col_add_events = 0, col_delete_events = 0, coef_events = 0;
  int64_t cols_appended = 0, cols_deleted = 0, col_repairs = 0,
          col_fills = 0;
  int64_t cost_edit_batches = 0;
  // ... engine side (DualSimplex counters): active deletes (exchanges),
  // refactors because a block slack had to leave, checkpoint activations
  // across row sets, rows they appended / dropped / exchanged.
  int64_t row_active_deletes = 0, row_block_refactors = 0, row_reconciles = 0;
  int64_t row_reconcile_appends = 0, row_reconcile_drops = 0,
          row_reconcile_active = 0;
  // ... factor translation (BasisFactor::LayoutStats): translated FTRANs,
  // BTRANs, block-row entries visited, layouts computed.
  int64_t row_layout_columns = 0, row_layout_rows = 0,
          row_layout_block_entries = 0, row_layout_builds = 0;
  int64_t row_compaction_refactors = 0;
  // The probe route: solves marked kLpHintComplProbe: all,
  // engine-shaped, accepted, declined; engine pivots of the accepted ones;
  // native starts among them; wall of the accepted ones and of the native
  // ones (declined or not shaped: the whole call); accepted solves by
  // engine status (0 optimal, 1 cutoff, 2 infeasible, 3 iteration / time
  // limit, 4 other).
  int64_t probe_solves = 0, probe_shaped = 0, probe_accepted = 0,
          probe_declined = 0;
  int64_t probe_iterations = 0, probe_native_starts = 0;
  double probe_engine_seconds = 0, probe_native_seconds = 0;
  int64_t probe_status[5] = {0, 0, 0, 0, 0};
  // The root route: solves marked kLpHintBilevelRoot: all, engine-shaped,
  // accepted, declined; engine pivots of the accepted ones; native starts
  // among them; workspace loads among them and by the cold first solve of
  // the root (more than one: the route was rebuilt after a model reload);
  // the declines by engine reason
  // (beers::lp::Decline); the unshaped ones by the first shape rule they
  // fail (0 presolve, 1 work limit or deadline, 2 method, 3 cold start,
  // 4 other).
  int64_t root_solves = 0, root_shaped = 0, root_accepted = 0,
          root_declined = 0;
  int64_t root_iterations = 0, root_native_starts = 0, root_loads = 0;
  // Hand-overs from the root's workspace to the tree (handOverFromRoot).
  int64_t root_handovers = 0;
  int64_t root_unreliable[beers::lp::kDeclineCount] = {};
  int64_t root_unshaped[5] = {0, 0, 0, 0, 0};
  // The integer-tree route: solves marked kLpHintMipTree: all,
  // engine-shaped, accepted, declined; engine pivots of the accepted ones;
  // native starts among them; the declines by engine reason; the unshaped
  // ones by the first shape rule they fail (as for the root route); wall of
  // the accepted ones and of the native ones (declined or not shaped: the
  // whole call).  The strong-branching trials among them (kLpHintTrial):
  // all, accepted, declined, engine pivots of the accepted ones.
  int64_t mip_solves = 0, mip_shaped = 0, mip_accepted = 0, mip_declined = 0;
  int64_t mip_iterations = 0, mip_native_starts = 0;
  int64_t mip_unreliable[beers::lp::kDeclineCount] = {};
  int64_t mip_unshaped[5] = {0, 0, 0, 0, 0};
  double mip_engine_seconds = 0, mip_native_seconds = 0;
  int64_t trial_solves = 0, trial_accepted = 0, trial_declined = 0;
  int64_t trial_iterations = 0;
  // The dive route: solves marked kLpHintDive (node LPs of heuristic
  // searches on LP copies): all, engine-shaped, accepted, declined; engine
  // pivots of the accepted ones; native starts among them; the declines by
  // engine reason; the unshaped ones by the first shape rule they fail (as
  // for the root route; a work limit is no shape failure here); wall of
  // the accepted ones and of the native ones.  Requests with a work limit
  // or deadline among the shaped ones, the ones the work stop ended, and
  // the ones that arrived with no work left (answered as a work stop
  // without a solve); the work the limited solves were allowed and the
  // work they were charged (native effort units).
  int64_t dive_solves = 0, dive_shaped = 0, dive_accepted = 0,
          dive_declined = 0;
  int64_t dive_iterations = 0, dive_native_starts = 0;
  int64_t dive_unreliable[beers::lp::kDeclineCount] = {};
  int64_t dive_unshaped[5] = {0, 0, 0, 0, 0};
  double dive_engine_seconds = 0, dive_native_seconds = 0;
  int64_t dive_work_limited = 0, dive_work_stops = 0, dive_no_work = 0;
  double dive_work_allowed = 0, dive_work_charged = 0;
  // Auxiliary LP answers whose basic primal values were refined
  // (DualSimplex::refinePrimal).
  int64_t aux_refines = 0;
  // The cold route: solves marked kLpHintColdStart (first solves without a
  // basis): all, engine-shaped, accepted, declined, answered without a
  // basis (a limit or the interrupt ended the reduced LP's solve or the
  // reduction).  Reductions run, the ones whose reduced LP the engine
  // solved to an optimal basis, and the ones skipped (nothing removed, the
  // LP decided by the reduction, a reduced LP the engine does not load).
  // Engine pivots on reduced LPs, of the clean-up solves from the
  // postsolved basis and of the solves of the original LP from the slack
  // basis; the walls of the reduction, the reduced solves, the postsolve
  // and the original-space solves.  Declines and failed stages by stage
  // (LpColdStage) and engine reason.
  int64_t cold_solves = 0, cold_shaped = 0, cold_accepted = 0,
          cold_declined = 0, cold_no_basis = 0;
  int64_t cold_reductions = 0, cold_reduced_optimal = 0,
          cold_reduction_skips = 0;
  int64_t cold_reduced_infeasible = 0;  // answered kInfeasible from the reduced LP
  int64_t cold_reduced_iterations = 0, cold_cleanup_iterations = 0,
          cold_direct_iterations = 0;
  double cold_reduce_seconds = 0, cold_reduced_seconds = 0,
         cold_expand_seconds = 0, cold_original_seconds = 0;
  int64_t cold_unreliable[kLpColdStageCount][beers::lp::kDeclineCount] = {};
};

// The engine's LP table of one model, offered to every backend that holds
// that model: a backend and the copies cloned from it while its matrix and
// costs stayed as they were.  A workspace load builds the table from the
// model (scaling, the row-wise copy: most of a load's time) unless the
// slot holds one already; the first load of the group fills it.  The table
// is immutable, so the holders share it across threads; the mutex guards
// the slot.  It only ever holds a table as a load of the model builds it
// (never one that went through a row event), so a workspace on a shared
// table is set up as one that loaded the model itself.
struct BeersLpSharedTable {
  std::mutex mutex;
  bool set = false;
  beers::lp::LpData table;
};

// The composite's environment settings (BEERS_LP_CACHE_MB,
// BEERS_LP_NODE_LP_REPORT), parsed once per process (thread-safe static
// initialisation) and copied into each backend at construction: a later
// setenv reaches no backend.  The routes' switches are solver options
// (the simplex solver selection, bilevel_node_lp_cleanup_lane), applied by
// the creator.
struct BeersLpAdapterConfig {
  bool report = false;     // BEERS_LP_NODE_LP_REPORT set
  size_t cache_bytes = 0;  // BEERS_LP_CACHE_MB (at least 1 MB; 0: scaled bound)
  static const BeersLpAdapterConfig& get();
};

class BeersLpBackend::BeersLpRoute {
 public:
  explicit BeersLpRoute(BeersLpBackend& backend)
      : b(backend), store(live, saved, ws) {}
  BeersLpRoute(const BeersLpRoute&) = delete;
  BeersLpRoute& operator=(const BeersLpRoute&) = delete;

  // The composite's standard backend (bootstrap, fallback, model views).
  LpSolverInterface& standard() const { return *b.standard_; }

  // ---- States ----
  // The live state's statuses back to the standard backend (when they
  // differ from its own basis), live state dropped.
  void abandon();
  // abandon, saved and cached states dropped, workspace dropped (its
  // counters accumulated); model loads, structural events the workspace
  // cannot follow, option or raw changes.
  void drop();
  // The first tree request after root re-solves: the tree starts from the
  // root's final basis on a fresh workspace (abandon, then the states and
  // the workspace dropped as in drop, not counted as a structural drop),
  // as it does when the root's re-solves ran natively.
  void handOverFromRoot();
  void accumulateWorkspace();
  // The workspace (built from the incumbent LP on first use); false if the
  // model is refused.
  bool workspace();
  // A clone of the backend holds the same model: it joins this route's
  // table slot, which first takes the loaded workspace's table when that
  // is still the table of a load (clone).
  void shareTableWith(BeersLpRoute& copy);
  // The model's matrix, costs, sense or offset change: the slot is left to
  // the backends that still hold the old model.
  void leaveSharedTable() { shared = std::make_shared<BeersLpSharedTable>(); }
  void invalidateResult() { current = false; }
  // Copy before mutate: a shared or snapshot live state becomes a live
  // engine of its own.
  void makeUnique();
  // The standard backend hands its native solver out (onDelegateEvent):
  // its basis becomes the live state's; true when the engine answered the
  // last solve (the standard backend then re-solves natively, so its
  // factors and statuses are truthful).
  bool synchronizeForRawAccess();

  // ---- Solves ----
  // One solveNative request on the route: whether it was engine-shaped and a
  // probe re-solve, whether the engine declined it (and its pivots), and
  // whether an accepted probe solve answered.
  struct Attempt {
    bool shape = false, probe = false, declined = false, probe_accepted = false;
    bool root = false, mip = false, trial = false, dive = false;
    bool cold = false;
    // An auxiliary LP of a primal heuristic (kLpHintAuxiliary) and the
    // tally class of its owner.
    bool aux = false;
    LpRouteClass aux_class = LpRouteClass::kDvs;
    LpCount attempted = 0;
  };
  // The tally class of a request on the route.
  static LpRouteClass routeClass(const Attempt& attempt) {
    return attempt.aux    ? attempt.aux_class
           : attempt.cold   ? LpRouteClass::kCold
           : attempt.probe  ? LpRouteClass::kProbe
           : attempt.root ? LpRouteClass::kRoot
           : attempt.dive ? LpRouteClass::kDive
           : attempt.mip  ? LpRouteClass::kMipTree
                          : LpRouteClass::kTree;
  }
  // Before the native path of solveNative: true if the engine answered
  // `result` (route kSpecialised).  Otherwise the live engine is abandoned
  // (its basis goes to the standard backend) and `attempt` says what the standard solve
  // follows.  `work_stop` is the request's work limit and deadline as a
  // stop on the backend's effort (kLpInf: none).
  bool trySolve(const LpSolveRequest& request, LpCount iteration_limit,
                double work_stop,
                std::chrono::steady_clock::time_point whole_start,
                LpSolveResult& result, Attempt& attempt);
  // The cold route: a first solve of the LP without a basis
  // (kLpHintColdStart).  With LP presolve on and a standard backend that
  // reduces models: the reduction, an engine of its own on the reduced LP
  // from the slack basis (the standalone configuration), the postsolved
  // basis installed in the standard backend, and the clean-up solve of the
  // original LP from that basis on the workspace.  Without a reduction (or
  // when the reduced LP gives no optimal basis): the original LP from the
  // slack basis on the workspace, and once more with the primal simplex
  // when the dual one declines.  true: the engine answered `result` (the
  // live state holds the answer; a limit that ended the reduced solve is
  // answered without a basis, see cold_current).  false: not the route's
  // shape, or declined (`attempt`); the standard solver then answers the
  // request from the postsolved basis, when the clean-up declined, or as
  // it stands.
  // The first solve of a heuristic's auxiliary LP (kLpHintAuxiliary on an
  // LP without a basis) takes the same path under its owner's tally class,
  // also with a work limit or deadline (`work_stop`, as for trySolve): the
  // reduced LP's solve and the original LP's solve then stop at what the
  // request may still be charged, and a stop inside the reduced LP is
  // answered kWorkLimit without a basis.
  bool coldSolve(const LpSolveRequest& request, LpCount iteration_limit,
                 double work_stop,
                 std::chrono::steady_clock::time_point whole_start,
                 LpSolveResult& result, Attempt& attempt);
  // An auxiliary request or a cold first solve on a model with a crossed
  // bound: when a column or row crosses by more than the primal
  // feasibility tolerance the LP is infeasible by the interface's bound
  // contract, and the route answers kInfeasible without a solve (no ray, no iterations, no work;
  // the engine state stays as it is, no longer current).  false: no such
  // crossing (a narrower one is the standard solver's to make consistent).
  // `cls`: the tally class of the request.
  bool crossedBoundAnswer(std::chrono::steady_clock::time_point whole_start,
                          LpRouteClass cls, LpSolveResult& result);
  // After the native solve (`seconds`, `native_ticks` of it): the native
  // ticks-per-iteration sample, the decline counters and the edit log
  // restart.  No engine state follows a native solve: the next shaped
  // request starts the engine from the native basis.
  void afterNative(const Attempt& attempt, const LpSolveResult& result,
                   double seconds, double native_ticks);
  // Engine solve of a shaped request: true if the engine answered `result`;
  // false with `attempted` = the declined pivots (the native solver
  // continues from the engine's basis).
  bool solve(const LpSolveRequest& request, LpCount iteration_limit,
             std::chrono::steady_clock::time_point whole_start,
             LpSolveResult& result, LpCount& attempted);
  // See BeersLpBackend::saveIterateForHints: true when the live engine
  // holds the current state (the probe pass base the engine solved).
  bool probeStateHeld() const;

  // setBasis on the node route (a workspace is loaded and the basis fits
  // it): the live state when the tag names it, a cached checkpoint by tag,
  // the live state with the same statuses, a cached checkpoint by status
  // hash, else a pending engine (cold start at the next solve).  false: not
  // the route's (the caller installs the basis natively).
  bool restore(const LpBasis& basis);

  // ---- Edit log: bound edits since the last solve ----
  void noteEdits(bool cols, LpIndex num, const LpIndex* set);
  void noteEditRange(bool cols, LpIndex from, LpIndex to);
  // Cost edits on the loaded workspace: every state keeps the costs it was
  // solved at, and the next solve of a state from before the edit (or of a
  // pending engine) hands the engine the current costs (see cost_epoch).
  void noteCostEdits();
  // keepHistory (after engine solves): the closing epoch's edit set joins
  // the workspace's edit history; otherwise the history restarts.
  void clearEditLog(bool keepHistory = false);

  // ---- Starts (LpSolverInterface::keepStart and friends) ----
  // The serial a start tag names, when it is this workspace generation's
  // (the store's kept states follow the generation).
  bool startSerial(const LpStartTag& tag, uint64_t& serial);

  // ---- Row events on the loaded workspace ----
  // The workspace's model, the live owner's state (in place) and the edit
  // log follow the event; snapshots keep their row set and are reconciled
  // at activation; a pending engine (a basis to install) is abandoned
  // first (its statuses go to the standard basis, which that backend extends /
  // shrinks itself).
  bool rowEventReady() const;
  void prepareRowEvent();
  bool appendRows(LpIndex num, const double* lower, const double* upper,
                  LpIndex num_nz, const LpIndex* start, const LpIndex* index,
                  const double* value);
  bool deleteRows(const std::vector<uint8_t>& del);
  // ---- Column and coefficient events ----
  // Appended or deleted columns and changed coefficients.  The engine's
  // state cannot follow them in place: its logical variables are numbered
  // after the structurals, and the factor, the checkpoints and the kept
  // starts belong to the old matrix.  The live basis is carried across
  // instead: before the event carryBasis / carryBasisWithout read it,
  // releaseForColumnEvent releases the workspace and its states (not
  // counted as a drop); after the standard backend applied the event,
  // installCarried hands the carried basis to the standard backend, and
  // the next engine solve reloads the workspace from the edited model and
  // cold starts from that basis (the route's start without a live state).
  // carryBasis reads the live state's basis, or the standard backend's
  // while it still holds a carried one (events in a row); false: neither
  // (the event drops).
  bool carryBasis(LpBasis& basis);
  // The carried basis without the columns del[j] != 0: a deleted basic
  // column's position goes to a logical (DualSimplex::
  // replacementLogicals on the live factor), and a basis still short of
  // basic variables takes the first nonbasic logicals in row order.
  bool carryBasisWithout(const std::vector<uint8_t>& del, LpBasis& basis);
  void releaseForColumnEvent();
  // `basis` (the carried statuses, appended columns included) to the
  // standard backend; the next engine solve enters it in primal phase 2
  // when it is primal feasible.  false: the standard backend refused it.
  bool installCarried(const LpBasis& basis);
  // Counts a structural drop of a loaded engine workspace.
  void noteStructuralDrop(int64_t BeersLpNodeStats::*counter) {
    if (ws) ++(stats.*counter);
  }

  BeersLpBackend& b;
  // The node route (on in a composite; enableNodeLp overrides);
  // BEERS_LP_NODE_LP_REPORT; the owning MIP's sub-MIP level of the report
  // lines (-1: not set).
  bool enabled = false;
  // The largest iteration work of the engine solves of the current request
  // (BasisFactor::iterationWork units; reset by the backend per request).
  double step_max = 0;
  bool report = false;
  int report_level = -1;
  std::shared_ptr<BeersLpNodeState> live;
  std::shared_ptr<BeersLpNodeState> saved;
  // The answer of the last engine solve holds (current) and is
  // last_result.
  bool current = false;
  LpSolveResult last_result;
  // The last solve was a cold-route answer without a basis (a limit ended
  // the reduced LP's solve): last_result holds it, no engine state does.
  bool cold_current = false;
  // The cold route's solve in progress asks for the primal simplex from
  // the slack basis, and takes a verified unbounded answer.
  bool cold_primal = false, cold_solve = false;
  // The solve in progress is a heuristic's auxiliary LP: a verified
  // unbounded answer of the primal simplex after cost edits is its answer.
  bool aux_solve = false;
  // The solve in progress is an auxiliary LP's warm request for the primal
  // simplex: the engine's primal simplex runs it.
  bool primal_request = false;
  // The tally class of this backend's auxiliary requests (the heuristic
  // that owns the LP; BeersLpBackend::setAuxiliaryClass).
  LpRouteClass aux_class = LpRouteClass::kDvs;
  // Test hook (fault injection): the cold-route stages (bit 1 <<
  // LpColdStage) whose solve is discarded as a rejected-pivot decline,
  // whatever it answered.
  int test_cold_fail = 0;
  // The resident workspace; refused for this model (shape, infinite_bound
  // or the engine's load).
  std::shared_ptr<beers::lp::Workspace> ws;
  bool ws_refused = false;
  // The table slot of this backend's model (never null), and whether the
  // loaded workspace's table is the one its load built or took (no row
  // event since).
  std::shared_ptr<BeersLpSharedTable> shared =
      std::make_shared<BeersLpSharedTable>();
  bool ws_table_loaded = false;
  // Fills the empty slot with the loaded workspace's table.
  void offerTable();
  // This backend's engine solves are root or probe re-solves without
  // the pair-tree hint (a model with integer columns or without pairs);
  // their workspace runs without the entry cost perturbation (see
  // workspace()).
  bool mip_lp = false;
  // This backend has served integer-tree requests (kLpHintMipTree): its
  // workspace has the settings of mip_lp, and the search's kept starts
  // apply to it.
  bool mip_tree = false;
  // The workspace has served root re-solves since it was loaded or handed
  // over (see handOverFromRoot).
  bool root_state = false;
  // Checkpoint cache and kept states; reads live, saved and ws by reference.
  BeersLpStartStore store;
  BeersLpNodeStats stats;
  std::vector<uint8_t> row_del;  // row-deletion mask scratch
  // The engine's deterministic effort charged for its solves, in native
  // synthetic ticks.  Without it the deterministic work clock (synthetic
  // ticks: heuristic warm-up and pools, tick budgets) would stand still
  // while the engine serves the tree.  Ticks = the engine's iteration solve
  // work (BasisFactor::iterationWork) since the last charge, capped at
  // kBeersLpTickCap times (iterations + 1) times the native ticks per simplex
  // iteration observed on this backend, once kBeersLpTickCapMinIterations
  // native iterations were seen; the result is scaled by kBeersLpTickScale
  // (BeersLpEditLog.h, all three) so that a charged tick costs about the wall
  // of a native tick (2026-11-15).
  double native_tick_sum = 0, native_iteration_sum = 0;
  double charge_uncapped = 0;  // diagnostics
  WorkMeter work;
  // The standard backend's primal feasibility tolerance changed since the
  // workspace last took it (BeersLpBackend::configure): the next engine
  // solve sets it on the workspace in place.  A workspace load reads the
  // current tolerances itself.
  bool primal_tolerance_moved = false;
  // Cost edits since the workspace was loaded (0: none): a state whose
  // costEpoch differs is solved with the current costs (Edits::colCost).
  uint64_t cost_epoch = 0;
  // The standard backend holds a basis carried across a column or
  // coefficient event and no solve ran since: a further event carries it
  // on (carryBasis), and the next engine solve starts from it with
  // Method::kPrimalIfFeasible.
  bool carried = false;
  // The work the request being solved may still be charged (native effort
  // units; kLpInf: no work limit), set by trySolve for a work-limited dive
  // request.  The engine gets it as a limit on its iteration work, at the
  // rate chargeEffort books that work (kBeersLpTickScale effort units per
  // work unit, or less where the charge cap binds), so the charge of the
  // solve exceeds it by at most the last iteration's work.
  double work_left = kLpInf;
  bool post_decline = false;      // the last pair-tree solve was a decline
  bool decline_optimal = false;   // ... and its native solve ended Optimal
  bool unproven_decline = false;  // last engine attempt: unproven_infeasible

 private:
  // The common part of drop and handOverFromRoot; `model_kept`: the
  // standard model is unchanged (the table slot stays).
  void release(bool model_kept = false);
  // after_decline: the first engine solve after a decline whose native
  // solve ended Optimal.
  bool solveOnce(const LpSolveRequest& request, LpCount iteration_limit,
                 std::chrono::steady_clock::time_point whole_start,
                 LpSolveResult& result, LpCount& attempted,
                 bool after_decline);
  void fillResult(const beers::lp::Result& res, LpSolveResult& result) const;
  void chargeEffort(LpCount iterations);
  // The tail of chargeEffort for `units` of iteration solve work.
  void chargeWork(double units, LpCount iterations);
  void buildEdits(bool incremental);
  // Edits since an older epoch from the edit history; false: not
  // covered (the caller builds a full diff).
  bool buildEditsSince(uint64_t epoch);
  // Before a node solve that does not continue the edit log, start from
  // the parent state the search named for the node (preferStart) when the
  // current start would leave a dual phase 1 (beers_lp.md, section
  // 5.2).
  void parentStart();
  // parentStart on an integer-tree workspace (mip_tree): the named parent
  // (serial `parent`, its state if held) against the current start.
  void integerTreeStart(uint64_t parent,
                        const std::shared_ptr<BeersLpNodeState>& parentState);
  void switchStart(const std::shared_ptr<BeersLpNodeState>& state);

  DirtySet dirty{2};  // 0 columns, 1 rows
  uint64_t log_epoch = 1;
  std::vector<LpIndex> since[2];  // buildEditsSince scratch
  beers::lp::Edits edits;
};

#endif
