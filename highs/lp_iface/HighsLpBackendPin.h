// Adapter-private part of HighsLpBackend: the node-engine (pinlp) route.
// MIT License.
//
// Not a neutral header: it names the engine and the HiGHS conventions the
// engine is mapped to.  Included by the adapter's own translation units
// and by tests of the route only; HighsLpBackend.h holds the route behind
// one pointer (HighsLpBackend::pin_).
//
// The route answers the pair-tree node LPs and the complementarity probe
// re-solves (hints kLpHintBilevelPairTree / kLpHintComplProbe) with the
// engine when a request is engine-shaped (warm, dual simplex, no presolve,
// no work limit, no crossed bound): the live engine state (live), the
// state saved for restoreIterate (saved), the workspace the states share
// (ws), the bound edit log since the last engine solve (dirty, with the
// workspace's edit history for restored states), the checkpoint cache and
// kept starts (store, PinStartStore.h) and the deterministic effort the
// engine's solves charge.  Declines fall back to the native solver warm
// from the engine's basis (abandon).
#ifndef LP_IFACE_HIGHS_LP_BACKEND_PIN_H_
#define LP_IFACE_HIGHS_LP_BACKEND_PIN_H_

#include <chrono>
#include <cstdint>
#include <memory>
#include <vector>

#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/PinCleanupLane.h"
#include "lp_iface/PinEditLog.h"
#include "lp_iface/PinNodeState.h"
#include "lp_iface/PinStartStore.h"

// Counters of the node route (the PIN_NODE_* report lines, HighsLpBackend
// ::reportPin).
struct PinNodeStats {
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
  // The pinlp node engine.
  int64_t loads = 0;          // workspace builds (model load)
  int64_t seeds = 0;          // eager seeds after a native optimum
  int64_t seed_failures = 0;  // seed not Optimal / objective mismatch
  int64_t native_starts = 0;  // cold start from the native basis (no pin)
  int64_t status[pinlp::kPinStatusCount] = {};      // by pinlp::PinStatus
  int64_t unreliable[pinlp::kPinDeclineCount] = {};  // by pinlp::PinDecline
  int64_t cold = 0, warm = 0, full_diffs = 0, zero_pivot = 0;
  int64_t log_replays = 0;  // restores served by the edit history
  int64_t hit_self = 0, hit_tag = 0, hit_same = 0, hit_hash = 0;
  int64_t cold_restores = 0;  // setBasis misses (pending cold start)
  // Parent start (PinRoute::parentStart): node solves off the edit log whose
  // start would leave a dual phase 1 and their wrong-signed unfixes;
  // queued-node starts switched to the parent / parents named
  // (preferStart).  The store's own counters: PinStartStore::Stats.
  int64_t parent_triggers = 0, parent_wrong = 0;
  int64_t parent_requests = 0, parent_starts = 0;
  // Factor epoch wakes and their giga-cycles (HBS_PIN_TIMERS=1 only).
  int64_t epoch_wakes = 0;
  double wake_gcycles = 0;
  int64_t decline_native[kLpStatusCount] = {};  // native LpStatus after a decline
  int64_t derives = 0;  // live engines derived (copy before mutate)
  int64_t iterations = 0, declined_iterations = 0;
  int64_t edits = 0;  // logged bound edits handed to warm solves
  double warm_seconds = 0, cold_seconds = 0, decline_seconds = 0;
  double derive_seconds = 0, seed_seconds = 0, load_seconds = 0;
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
  // Native LpStatus of the solves declined as unproven_infeasible
  // (ray failing the tolP-relaxed Farkas test), tree / probe route.
  int64_t unproven_native[kLpStatusCount] = {};
  int64_t unproven_probe = 0;
  int64_t refactors = 0, bound_flips = 0, shifts = 0;
  int64_t primal_cleanups = 0, stalls = 0, accuracy = 0, weight_seeds = 0;
  int64_t rejected_rows = 0;
  int64_t boxed_scans = 0, boxed_hits = 0, boxed_flips = 0;
  double boxed_cycles = 0;
  double cycles[pinlp::kKernelCycleCount] = {};
  int64_t refactor_reasons[pinlp::kRefactorReasonCount] = {
      0};  // by pinlp::RefactorReason
  double extra_cycles[pinlp::kExtraCycleCount] = {};
  double pass_cycles[pinlp::kPassCycleCount] = {};
  double rprof_cycles[4] = {0};
  int64_t rprof_calls = 0;
  double minor[10] = {0};  // builds, dim, input, fill, singletons, markowitz,
                           // dense, denseBuilds, denseArea, schur
  // The structural epochs that drop a loaded engine workspace (the next
  // tree solve reloads and reseeds): rows added (cuts), rows deleted
  // (aging), and all drops (column add, coefficient, raw access...).
  int64_t drops_all = 0, drops_row_add = 0, drops_row_delete = 0;
  // Row adds / deletes applied to the
  // loaded workspace in place instead of a drop: batches and rows, and
  // events that still dropped (engine refusal, active-row exchange failure).
  int64_t row_append_batches = 0, rows_appended = 0, row_delete_batches = 0,
          rows_deleted = 0;
  int64_t row_event_drops = 0;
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
  // HBS_PIN_PROBE_ROUTE: solves marked kLpHintComplProbe: all,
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
};

// The adapter's environment knobs (HBS_PIN_NODE_LP, HBS_PIN_CLEANUP*,
// HBS_PIN_CACHE_*, HBS_PIN_TICKS_*, HBS_PIN_NODE_LP_REPORT, HBS_LP_SLOW_LOG),
// parsed once per process (thread-safe static initialisation) and copied
// into each backend at construction: a later setenv reaches no backend;
// tests use enablePinNodeLp / enablePinCleanup.  Switches follow the shared
// rule of bilevel/data/env_flag.hpp (unset: the default; 0 / off / false /
// no: off; anything else: on).
struct PinAdapterConfig {
  bool node_lp = true, cleanup = true;
  bool report = false;          // HBS_PIN_NODE_LP_REPORT set
  PinCleanupLane::Config lane;  // HBS_PIN_CLEANUP_CAP, _CAP_MIN, _PERTURB_ROWS
  size_t cache_entries = 128;   // HBS_PIN_CACHE_ENTRIES (at least 1)
  size_t cache_bytes = 0;  // HBS_PIN_CACHE_MB (at least 1 MB; 0: scaled bound)
  double ticks_cap = 1.5;  // HBS_PIN_TICKS_CAP (at least 0)
  double ticks_cap_min_iters =
      2000;                  // HBS_PIN_TICKS_CAP_MIN_ITERS (at least 0)
  double ticks_floor = 0.7;  // HBS_PIN_TICKS_FLOOR (at least 0)
  // Wall calibration of the charge (R125): the clamped charge ran 1.03-2.41x
  // native ticks per wall second on the same tree over the lambda-probe
  // cells (median 1.70); each charge is scaled by 1 / 1.70 after the clamp.
  double ticks_scale = 0.59;  // HBS_PIN_TICKS_SCALE (above 0)
  double slow_log = -1.0;    // HBS_LP_SLOW_LOG=S[,bt]: S (-1: off)
  bool slow_bt = false;      // ... with ",bt"
  static const PinAdapterConfig& get();
};

class HighsLpBackend::PinRoute {
 public:
  explicit PinRoute(HighsLpBackend& backend)
      : b(backend), store(live, saved, ws) {}
  PinRoute(const PinRoute&) = delete;
  PinRoute& operator=(const PinRoute&) = delete;

  // ---- States ----
  // Native statuses back to HiGHS from the live state (when they differ
  // from HiGHS's own basis), live state dropped.
  void abandon();
  // abandon, saved and cached states dropped, workspace dropped (its
  // counters accumulated); structural, cost, option or raw changes.
  void drop();
  void accumulateWorkspace();
  // The workspace (built from the incumbent LP on first use); false if the
  // model is refused.
  bool workspace();
  void invalidateResult() { current = false; }
  // Copy before mutate: a shared or snapshot live state becomes a live
  // engine of its own.
  void makeUnique();
  // The raw Highs is handed out: native factors and statuses become
  // truthful (a warm native solve when the engine answered last).
  void synchronizeForRawAccess();

  // ---- Solves ----
  // One solveNative request on the route: whether it was engine-shaped and a
  // probe re-solve, whether the engine declined it (and its pivots), and
  // whether an accepted probe solve answered.
  struct Attempt {
    bool shape = false, probe = false, declined = false, probe_accepted = false;
    LpCount attempted = 0;
  };
  // Before the native path of solveNative: true if the engine answered
  // `result` (route kSpecialised).  Otherwise the live engine is abandoned
  // (its basis goes to HiGHS) and `attempt` says what the native solve
  // follows.
  bool trySolve(const LpSolveRequest& request, LpCount iteration_limit,
                std::chrono::steady_clock::time_point whole_start,
                LpSolveResult& result, Attempt& attempt);
  // After the native solve (`seconds`, `native_ticks` of it): the native
  // ticks-per-iteration sample, the decline counters, the edit log restart,
  // and the eager seed from a native optimum of a shaped request.
  void afterNative(const Attempt& attempt, const LpSolveRequest& request,
                   const LpSolveResult& result, double seconds,
                   double native_ticks,
                   std::chrono::steady_clock::time_point whole_start);
  // Engine solve of a shaped request: true if the engine answered `result`;
  // false with `attempted` = the declined pivots (the native solver
  // continues from the engine's basis).
  bool solve(const LpSolveRequest& request, LpCount iteration_limit,
             std::chrono::steady_clock::time_point whole_start,
             LpSolveResult& result, LpCount& attempted);
  // Seed from the native optimum just computed (eager, so getBasis tags it).
  void seed(const LpSolveResult& native, double seconds,
            const std::atomic<bool>* interrupt);
  // See HighsLpBackend::saveIterateForHints: with no engine loaded, seed the
  // engine from the last native Optimal solve (a zero-edit engine solve
  // from the native basis, kept only on the same objective); true when an
  // engine holds the current state afterwards.
  bool seedProbe(bool mip_workspace);

  // setBasis on the node route (a workspace is loaded and the basis fits
  // it): the live state when the tag names it, a cached checkpoint by tag,
  // the live state with the same statuses, a cached checkpoint by status
  // hash, else a pending engine (cold start at the next solve).  false: not
  // the route's (the caller installs the basis natively).
  bool restore(const LpBasis& basis);

  // ---- Edit log: bound edits since the last solve ----
  void noteEdits(bool cols, LpIndex num, const LpIndex* set);
  void noteEditRange(bool cols, LpIndex from, LpIndex to);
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
  // first (its statuses go to the native basis, which HiGHS then extends /
  // shrinks itself).
  bool rowEventReady() const;
  void prepareRowEvent();
  bool appendRows(LpIndex num, const double* lower, const double* upper,
                  LpIndex num_nz, const LpIndex* start, const LpIndex* index,
                  const double* value);
  bool deleteRows(const std::vector<uint8_t>& del);
  // Counts a structural drop of a loaded engine workspace.
  void noteStructuralDrop(int64_t PinNodeStats::*counter) {
    if (ws) ++(stats.*counter);
  }

  HighsLpBackend& b;
  // HBS_PIN_NODE_LP (enablePinNodeLp overrides); HBS_PIN_NODE_LP_REPORT; the
  // owning MIP's sub-MIP level of the report lines (-1: not set).
  bool enabled = false;
  bool report = false;
  int report_level = -1;
  std::shared_ptr<PinNodeState> live;
  std::shared_ptr<PinNodeState> saved;
  // The answer of the last engine solve or seed holds (current) and is
  // last_result.
  bool current = false;
  LpSolveResult last_result;
  // The resident workspace; refused for this model (shape, infinite_bound
  // or the engine's load).
  std::shared_ptr<pinlp::PinWorkspace> ws;
  bool ws_refused = false;
  // This backend's engine solves are root or probe re-solves without
  // the pair-tree hint (a model with integer columns or without pairs);
  // their workspace runs without the entry cost perturbation (see
  // workspace()).
  bool mip_lp = false;
  // Checkpoint cache and kept states; reads live, saved and ws by reference.
  PinStartStore store;
  PinNodeStats stats;
  std::vector<uint8_t> row_del;  // row-deletion mask scratch
  // The engine's deterministic effort charged for its solves, in native
  // synthetic ticks.  Without it the deterministic work clock (synthetic
  // ticks: heuristic warm-up and pools, tick budgets) would stand still
  // while the engine serves the tree.  Ticks = the engine's iteration solve
  // work (BasisFactor::iterationWork) since the last charge, capped at
  // tick_cap and floored at tick_floor times (iterations + 1) times the
  // native ticks per simplex iteration observed on this backend, once
  // tick_cap_min_iters native iterations were seen; the result is scaled
  // by tick_scale so that a charged tick costs about the wall of a native
  // tick (R125).
  double native_tick_sum = 0, native_iteration_sum = 0;
  double tick_cap_min_iters = 0;  // PinAdapterConfig
  double tick_cap = 0;            // ... (0 = off)
  double tick_floor = 0;          // ... (0 = off)
  double tick_scale = 1;          // ... wall calibration of the charge
  double charge_uncapped = 0;     // diagnostics
  WorkMeter work;
  bool post_decline = false;      // the last pair-tree solve was a decline
  bool unproven_decline = false;  // last engine attempt: unproven_infeasible

 private:
  bool solveOnce(const LpSolveRequest& request, LpCount iteration_limit,
                 std::chrono::steady_clock::time_point whole_start,
                 LpSolveResult& result, LpCount& attempted);
  void fillResult(const pinlp::PinResult& res, LpSolveResult& result) const;
  void chargeEffort(LpCount iterations);
  void buildEdits(bool incremental);
  // Edits since an older epoch from the edit history; false: not
  // covered (the caller builds a full diff).
  bool buildEditsSince(uint64_t epoch);
  // Before a node solve that does not continue the edit log, start from
  // the parent state the search named for the node (preferStart) when the
  // current start would leave a dual phase 1 (pin_node_lp.md, section
  // 5.2).
  void parentStart();
  void switchStart(const std::shared_ptr<PinNodeState>& state);

  DirtySet dirty{2};  // 0 columns, 1 rows
  uint64_t log_epoch = 1;
  std::vector<LpIndex> since[2];  // buildEditsSince scratch
  pinlp::PinEdits edits;
};

#endif
