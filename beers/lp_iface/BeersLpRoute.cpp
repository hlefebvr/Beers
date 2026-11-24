/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/BeersLpRoute.cpp
 * @brief The composite's node-engine route (BeersLpRoute.h): the
 * engine states, the edit log, engine solves and starts, the effort charge
 * and row events on the loaded workspace.
 */
#include "beers/lp_iface/BeersLpRoute.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>

#include "beers/data/env_flag.hpp"
#include "beers/lp_iface/LpRouteTally.h"

const BeersLpAdapterConfig& BeersLpAdapterConfig::get() {
  static const BeersLpAdapterConfig config = [] {
    BeersLpAdapterConfig c;
    c.report = std::getenv("BEERS_LP_NODE_LP_REPORT") != nullptr;
    // A number of MB, parsed strictly (env_flag.hpp); a value that is not
    // a number warns and keeps the scaled bound.
    if (std::getenv("BEERS_LP_CACHE_MB")) {
      const double mb = beers::util::beers_env_number(
          "BEERS_LP_CACHE_MB", std::numeric_limits<double>::quiet_NaN());
      if (!std::isnan(mb))
        c.cache_bytes = size_t(std::max(1.0, mb) * 1048576.0);
    }
    return c;
  }();
  return config;
}

void BeersLpBackend::BeersLpRoute::parentStart() {
  // A solve that continues the edit log starts where the tree left the
  // state.  Any other one (a restored checkpoint, a cold restore, a state
  // older than the log) diffs its bounds against the node in full: on pair
  // trees a node taken from the queue is solved from the plunge start that
  // openNodesToQueue reinstalled (queued nodes keep no basis), an unrelated
  // state whose pair fixings the node does not have.  Unfixing a variable
  // gives it a fresh reduced cost, often far on the wrong side of a now
  // infinite bound, and the dual phase 1 / cost-shift path that follows
  // dominates the node's iterations.  When the start would leave such a wrong
  // sign and the search named the node's parent state (preferStart) that
  // is still held, the parent is the start: it carries no fixing the node
  // lacks, and its basis continues the node's lineage.  (Choosing any
  // cached checkpoint with fewer wrong signs instead lands on other bases of
  // degenerate optimal faces, and the plunges below them branch worse.)
  // Without a held parent the start stays.
  uint64_t parent = 0;
  const std::shared_ptr<BeersLpNodeState> parentState = store.takeParent(parent);
  beers::lp::Engine* e0 = live->engine();
  if (!ws || (e0->kind() != beers::lp::Engine::kPending &&
              live->logEpoch() == log_epoch && !dirty.overflow()))
    return;
  const LpSolverInterface& lp = standard();
  if (int(lp.numCols()) != ws->ds.numCol() ||
      int(lp.numRows()) != ws->ds.numRow())
    return;
  if (mip_tree) {
    integerTreeStart(parent, parentState);
    return;
  }
  // A cold restore installs the basis the tree asked for at the node's own
  // bounds: it keeps it.
  int64_t wrong = 0;
  if (!e0->wrongSignedUnfixes(lp.colLowerData(), lp.colUpperData(),
                              lp.rowLowerData(), lp.rowUpperData(),
                              wrong) ||
      wrong == 0)
    return;
  ++stats.parent_triggers;
  store.noteTrigger();
  stats.parent_wrong += wrong;
  if (!parentState || parentState == live) return;
  // Also on another row set: the activation reconciles the rows.
  ++stats.parent_starts;
  switchStart(parentState);
}

void BeersLpBackend::BeersLpRoute::integerTreeStart(
    uint64_t parent, const std::shared_ptr<BeersLpNodeState>& parentState) {
  // On an integer tree the branchings are bound changes on boxed columns:
  // unfixing a boxed column places it at the bound its reduced cost
  // points to, so no start leaves a dual phase 1 there, and the node is
  // dual feasible from any start of the tree.  What differs is the primal
  // side: every bound the start has and the node has not is an edit that
  // moves the basic values.  A node taken from the queue (the search named
  // its parent) starts from the parent state when that state differs from
  // the node's bounds in fewer variables than the start the tree
  // reinstalled (the bottom of the last plunge's stack): the parent
  // differs by the node's own branching and the propagation below it.  A
  // cold restore installs the basis the tree asked for: it keeps it.
  beers::lp::Engine* e0 = live->engine();
  if (parent == 0 || e0->kind() == beers::lp::Engine::kPending) return;
  ++stats.parent_triggers;
  store.noteTrigger();
  if (!parentState || parentState == live) return;
  const LpSolverInterface& lp = standard();
  int64_t start_edits = 0, parent_edits = 0;
  if (!e0->boundDifferences(lp.colLowerData(), lp.colUpperData(),
                            lp.rowLowerData(), lp.rowUpperData(),
                            start_edits) ||
      !parentState->engine()->boundDifferences(
          lp.colLowerData(), lp.colUpperData(), lp.rowLowerData(),
          lp.rowUpperData(), parent_edits))
    return;
  stats.parent_wrong += start_edits - parent_edits;
  if (parent_edits >= start_edits) return;
  ++stats.parent_starts;
  switchStart(parentState);
}

void BeersLpBackend::BeersLpRoute::switchStart(
    const std::shared_ptr<BeersLpNodeState>& state) {
  // As a tag hit of setBasis: the next record starts a plunge when the state
  // is far back (or held outside the cache).
  live = state;
  invalidateResult();
  live->engine()->invalidateExports();
  store.switchTo(state);
}

void BeersLpBackend::BeersLpRoute::makeUnique() {
  if (!live) return;
  // Copy before mutate: a shared or snapshot engine is replaced
  // by a live engine with its state; a live source that is still
  // referenced keeps a snapshot copy, a snapshot source is activated.
  beers::lp::Engine* engine = live->engine();
  if (live.unique() && engine->kind() != beers::lp::Engine::kSnapshot) return;
  const auto start = std::chrono::steady_clock::now();
  // The source's epoch before the derivation detaches it; the derived
  // state has the source's bounds.
  const uint64_t epoch = live->logEpoch();
  const uint64_t costs = live->costEpoch();
  std::unique_ptr<beers::lp::Engine> next(
      new beers::lp::Engine(engine->workspace(), *engine));
  live = std::make_shared<BeersLpNodeState>(std::move(next));
  live->setLogEpoch(epoch);
  live->setCostEpoch(costs);
  ++stats.derives;
  stats.derive_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
}

bool BeersLpBackend::BeersLpRoute::startSerial(const LpStartTag& tag,
                                           uint64_t& serial) {
  if (!enabled || (mip_lp && !mip_tree) || !ws ||
      !b.ownsPayload(tag.backend) ||
      tag.tags[0] > -2 ||
      tag.tags[1] != static_cast<int64_t>(ws->ds.generation()))
    return false;
  serial = static_cast<uint64_t>(-2 - tag.tags[0]);
  store.syncGeneration(ws->ds.generation());
  return true;
}

void BeersLpBackend::BeersLpRoute::abandon() {
  if (!live) return;
  const auto start = std::chrono::steady_clock::now();
  LpBasis basis;
  live->getBasis(basis, b.payloadKind());
  LpBasis native_basis;
  standard().getBasis(native_basis);
  // A prepared-but-unmodified tableau must not invalidate a native invert
  // or alter its warm-start trajectory merely because a caller reconfigures.
  if (!live->sameBasis(native_basis)) {
    // The engine tag rides on under the standard backend's payload kind
    // (a pending engine's inexact statuses go over square,
    // engineBasisForStandard).
    basis.payload_backend = standard().kind();
    b.rememberHanded(basis);
    standard().setBasis(b.engineBasisForStandard(basis));
  }
  live.reset();
  current = false;
  stats.synchronize_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
}

void BeersLpBackend::BeersLpRoute::accumulateWorkspace() {
  if (!ws) return;
  BeersLpNodeStats& t = stats;
  const beers::lp::Workspace& w = *ws;
  t.snapshots += w.snapshots;
  t.activations += w.activations;
  t.activation_failures += w.activationFailures;
  t.snapshot_seconds += w.snapshotSeconds;
  t.activation_seconds += w.activationSeconds;
  t.snapshot_mb += w.snapshotBytes / 1048576.0;
  t.shared_snapshots += w.sharedSnapshots;
  t.shared_mb += w.sharedBytes / 1048576.0;
  const beers::lp::Counters& c = w.ds.counters();
  t.refactors += c.refactors;
  t.bound_flips += c.boundFlips;
  t.shifts += c.costShifts;
  t.primal_cleanups += c.primalCleanups;
  t.boxed_scans += c.boxedScans;
  t.boxed_hits += c.boxedScanHits;
  t.boxed_flips += c.boxedScanFlips;
  t.boxed_cycles += double(c.boxedScanCycles);
  t.stalls += c.stalls;
  t.accuracy += c.accuracyFailures;
  t.rejected_rows += c.rejectedRows;
  for (int a = 1; a < beers::lp::kRecoveryCount; ++a) {
    for (int k = 0; k < beers::lp::kDeclineCount; ++k) {
      t.recovery_tried[a][k] += c.recoveryTried[a][k];
      t.recovery_answered[a][k] += c.recoveryAnswered[a][k];
    }
    t.recovery_iterations[a] += c.recoveryIterations[a];
  }
  t.strict_failed += c.absoluteClaims;
  t.absolute_refused += c.absoluteRefused;
  t.tolerance_claims += c.toleranceClaims;
  t.weight_seeds += c.weightSeeds;
  t.row_active_deletes += c.activeDeletes;
  t.row_block_refactors += c.blockRefactors;
  t.row_reconciles += c.reconciles;
  t.row_reconcile_appends += c.reconcileAppends;
  t.row_reconcile_drops += c.reconcileDrops;
  t.row_reconcile_active += c.reconcileActive;
  {
    const beers::lp::BasisFactor::LayoutStats& ls = w.ds.factor().layoutStats();
    t.row_layout_columns += ls.columnSolves;
    t.row_layout_rows += ls.rowSolves;
    t.row_layout_block_entries += ls.blockEntries;
    t.row_layout_builds += ls.builds;
    t.row_compaction_refactors += c.compactionRefactors;
  }
  for (int k = 0; k < beers::lp::kKernelCycleCount; ++k) t.cycles[k] += double(c.cycles[k]);
  for (int k = 0; k < beers::lp::kRefactorReasonCount; ++k)
    t.refactor_reasons[k] += c.refactorReasons[k];
  for (int k = 0; k < beers::lp::kExtraCycleCount; ++k) t.extra_cycles[k] += double(c.extraCycles[k]);
  for (int k = 0; k < beers::lp::kPassCycleCount; ++k) t.pass_cycles[k] += double(c.passCycles[k]);
  {
    const beers::lp::BasisFactor::RefactorProfile& rp =
        w.ds.factor().refactorProfile();
    for (int k = 0; k < 4; ++k) t.rprof_cycles[k] += double(rp.cycles[k]);
    t.rprof_calls += rp.calls;
    const beers::lp::MinorWorkspace::BuildProfile& mp =
        w.ds.factor().minorProfile();
    const double v[10] = {double(mp.builds),      double(mp.dim),
                          double(mp.inputNnz),    double(mp.fill),
                          double(mp.singletons),  double(mp.markowitz),
                          double(mp.densePivots), double(mp.denseBuilds),
                          double(mp.denseArea),   double(mp.schurUpdates)};
    for (int k = 0; k < 10; ++k) t.minor[k] += v[k];
    const beers::lp::BasisFactor::SleepStats& ss = w.ds.factor().sleepStats();
    t.epoch_wakes += ss.wakes;
    t.wake_gcycles += double(ss.wakeCycles) / 1e9;
  }
}

void BeersLpBackend::BeersLpRoute::drop() {
  if (ws) lpRouteTallyState(LpRouteStateEvent::kDrop);
  noteStructuralDrop(&BeersLpNodeStats::drops_all);
  release();
}

void BeersLpBackend::BeersLpRoute::handOverFromRoot() {
  // The engine state the root's re-solves leave behind (edge weights, the
  // in-place cut rows, the adaptive choices of the solves) is not the state
  // a tree starting from that basis would build: continuing from it, the
  // tree's engine solves take other pivots and decline more often (on
  // degenerate, badly scaled pair models several times as often), which
  // changes the trees.  The basis goes to the standard backend; the tree's
  // first solve reloads the workspace and starts from it.
  if (ws) ++stats.root_handovers;
  release(true);
}

void BeersLpBackend::BeersLpRoute::shareTableWith(BeersLpRoute& copy) {
  offerTable();
  copy.shared = shared;
}

void BeersLpBackend::BeersLpRoute::offerTable() {
  // Only the table of a load, with the costs it was loaded with: a table
  // rebuilt by a row event scales the new rows by another rule than a load
  // does, and a later load reads the table's costs.
  if (!ws || !ws_table_loaded || cost_epoch != 0 || !ws->ds.loaded()) return;
  std::lock_guard<std::mutex> lock(shared->mutex);
  if (shared->set) return;
  shared->table = ws->ds.data();
  shared->set = true;
}

void BeersLpBackend::BeersLpRoute::release(bool model_kept) {
  // Every structural change of the model drops or releases the workspace
  // (or goes through prepareRowEvent): the slot's table is no longer this
  // backend's.
  if (!model_kept) leaveSharedTable();
  ws_table_loaded = false;
  root_state = false;
  cold_current = false;
  abandon();
  saved.reset();
  store.clear();
  accumulateWorkspace();
  ws.reset();
  store.resetRetained();
  ws_refused = false;
  cost_epoch = 0;
  carried = false;
  clearEditLog();
}

void BeersLpBackend::BeersLpRoute::noteEdits(bool cols, LpIndex num,
                                         const LpIndex* set) {
  if (!enabled || !ws) return;
  dirty.note(cols ? 0 : 1, num, set, cols ? b.numCols() : b.numRows(),
             size_t(b.numCols() + b.numRows()));
}

void BeersLpBackend::BeersLpRoute::noteEditRange(bool cols, LpIndex from,
                                             LpIndex to) {
  if (!enabled || !ws) return;
  dirty.noteRange(cols ? 0 : 1, from, to, cols ? b.numCols() : b.numRows(),
                  size_t(b.numCols() + b.numRows()));
}

void BeersLpBackend::BeersLpRoute::noteCostEdits() {
  // A workspace load reads the table's costs.
  leaveSharedTable();
  if (!ws) return;
  invalidateResult();
  ++cost_epoch;
  ++stats.cost_edit_batches;
}

void BeersLpBackend::BeersLpRoute::clearEditLog(bool keepHistory) {
  if (ws) {
    if (keepHistory)
      ws->editHistory.push(log_epoch, dirty.list(0), dirty.list(1),
                           dirty.overflow(),
                           size_t(b.numCols() + b.numRows()) / 4);
    else
      ws->editHistory.reset(log_epoch + 1);
  }
  dirty.clear();
  ++log_epoch;
}

void BeersLpBackend::BeersLpRoute::buildEdits(bool incremental) {
  // The standard backend's model views (no copy; valid until its next
  // mutating call, which comes after the engine solve).
  const LpSolverInterface& lp = standard();
  const double* col_lower = lp.colLowerData();
  const double* col_upper = lp.colUpperData();
  const double* row_lower = lp.rowLowerData();
  const double* row_upper = lp.rowUpperData();
  edits.clear();
  edits.colLower = col_lower;
  edits.colUpper = col_upper;
  edits.rowLower = row_lower;
  edits.rowUpper = row_upper;
  if (!incremental) {
    edits.full = true;
    return;
  }
  for (LpIndex j : dirty.list(0))
    edits.cols.push_back({j, col_lower[size_t(j)], col_upper[size_t(j)]});
  for (LpIndex i : dirty.list(1))
    edits.rows.push_back({i, row_lower[size_t(i)], row_upper[size_t(i)]});
}

bool BeersLpBackend::BeersLpRoute::buildEditsSince(uint64_t epoch) {
  if (!ws || epoch == 0 || dirty.overflow()) return false;
  std::vector<LpIndex>& cols = since[0];
  std::vector<LpIndex>& rows = since[1];
  if (!ws->editHistory.collect(
          epoch, log_epoch, dirty.list(0), dirty.list(1), b.numCols(),
          b.numRows(), size_t(b.numCols() + b.numRows()) / 4, cols, rows))
    return false;
  buildEdits(true);
  edits.cols.clear();
  edits.rows.clear();
  for (LpIndex j : cols)
    edits.cols.push_back({j, edits.colLower[size_t(j)], edits.colUpper[size_t(j)]});
  for (LpIndex i : rows)
    edits.rows.push_back({i, edits.rowLower[size_t(i)], edits.rowUpper[size_t(i)]});
  return true;
}

bool BeersLpBackend::BeersLpRoute::workspace() {
  if (ws) return true;
  if (ws_refused) return false;
  const auto start = std::chrono::steady_clock::now();
  const LpSolverInterface& lp = standard();
  const int64_t num_col = lp.numCols(), num_row = lp.numRows();
  // An auxiliary LP may have no rows (a direction LP over bounds alone):
  // the engine solves it with an empty basis matrix.  The routes of the
  // tree keep their rule of at least one row.
  const int64_t min_rows = aux_solve ? 0 : 1;
  if (num_col <= 0 || num_row < min_rows || num_col + num_row >= (1 << 30)) {
    ws_refused = true;
    ++stats.seed_size_refusals;
    return false;
  }
  // The engine reads |bound| >= kLpInfiniteBound as infinite (normBound),
  // the interface's bound contract.  It needs the standard backend's
  // feasibility tolerances; a backend that cannot tell gets no engine.
  const LpSolveDefaults defaults = lp.solveDefaults();
  if (defaults.primal_feasibility_tolerance < 0 ||
      defaults.dual_feasibility_tolerance < 0) {
    ws_refused = true;
    ++stats.seed_size_refusals;
    return false;
  }
  std::shared_ptr<beers::lp::Workspace> fresh =
      std::make_shared<beers::lp::Workspace>();
  fresh->ds.tolerances().primal = defaults.primal_feasibility_tolerance;
  fresh->ds.tolerances().dual = defaults.dual_feasibility_tolerance;
  // The run's seed salts the engine's random choices (seed 0: the fixed
  // ones), so a seed panel samples the engine's vertex choice too.
  fresh->ds.config().seed = uint64_t(uint32_t(defaults.random_seed));
  // The table another backend of this model built, when the slot holds
  // one; else one copy of the standard model per workspace build (the
  // engine keeps its own matrix).  Solves read bounds through the views.
  beers::lp::LpData table;
  bool taken = false;
  {
    std::lock_guard<std::mutex> lock(shared->mutex);
    if (shared->set) {
      table = shared->table;
      taken = true;
    }
  }
  taken = taken && table.numCol() == num_col && table.numRow() == num_row &&
          table.numNz() <= int64_t(lp.numNonzeros()) &&
          table.maximize() == (lp.objectiveSense() == LpSense::kMaximize) &&
          fresh->ds.load(table, lp.colLowerData(), lp.colUpperData());
  if (taken) {
    ++stats.shared_loads;
  } else {
    LpModel model;
    lp.getModel(model);
    if (!fresh->ds.load(model)) {
      ws_refused = true;
      ++stats.load_refusals;
      return false;
    }
  }
  // LPs of models outside the pair-tree route (integer branching, sub-MIP
  // trees) run without the zero-cost entry perturbation.  It is tuned for
  // the pair trees' vertex choice; on integer-branching trees it moves the
  // trees off the reference solver's.  The users of these settings are the
  // probe re-solves of such models.
  if (mip_lp) fresh->ds.config().entryPerturb = false;
  // Pair-tree node LPs take the artificial box as mode 3's phase-1
  // side (see DualSimplex::phase1ArtificialBox).
  else
    fresh->ds.config().phase1ArtificialBox = true;
  // A decline costs a native re-solve and the engine's next start: the
  // engine restarts by itself first (DualSimplex::recover).
  fresh->ds.config().recoverDeclines = true;
  ws = std::move(fresh);
  primal_tolerance_moved = false;
  work.seen = 0;
  cost_epoch = 0;
  ws_table_loaded = true;
  offerTable();
  clearEditLog();
  ++stats.loads;
  lpRouteTallyState(LpRouteStateEvent::kWorkspaceLoad);
  stats.load_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  return true;
}

void BeersLpBackend::BeersLpRoute::fillResult(const beers::lp::Result& res,
                                          LpSolveResult& result) const {
  const beers::lp::Engine& engine = *live->engine();
  result.call_status = LpReturn::kOk;
  result.objective = res.objective;
  result.basis_valid = true;
  result.simplex_iterations = res.iterations;
  result.ipm_iterations = 0;
  result.crossover_iterations = 0;
  result.primal_status = LpSolutionStatus::kNone;
  result.dual_status = LpSolutionStatus::kFeasible;
  result.max_primal_infeasibility = kLpInf;
  result.max_dual_infeasibility = engine.maxDualInfeasibility();
  switch (res.status) {
    case beers::lp::Status::kOptimal:
      result.status = LpStatus::kOptimal;
      result.native_status = standard().nativeStatusCode(LpStatus::kOptimal);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.max_primal_infeasibility = engine.maxPrimalInfeasibility();
      break;
    case beers::lp::Status::kCutoff:
      result.status = LpStatus::kObjectiveCutoff;
      result.native_status =
          standard().nativeStatusCode(LpStatus::kObjectiveCutoff);
      break;
    case beers::lp::Status::kInfeasible:
      result.status = LpStatus::kInfeasible;
      result.native_status = standard().nativeStatusCode(LpStatus::kInfeasible);
      result.primal_status = LpSolutionStatus::kInfeasible;
      break;
    case beers::lp::Status::kIterationLimit:
      result.status = LpStatus::kIterationLimit;
      result.native_status =
          standard().nativeStatusCode(LpStatus::kIterationLimit);
      break;
    case beers::lp::Status::kTimeLimit:
      result.status = LpStatus::kTimeLimit;
      result.native_status = standard().nativeStatusCode(LpStatus::kTimeLimit);
      break;
    case beers::lp::Status::kInterrupted:
      result.status = LpStatus::kInterrupted;
      result.native_status =
          standard().nativeStatusCode(LpStatus::kInterrupted);
      break;
    case beers::lp::Status::kUnbounded:
      // The cold route only: a verified primal feasible point with a
      // verified improving ray.
      result.status = LpStatus::kUnbounded;
      result.native_status = standard().nativeStatusCode(LpStatus::kUnbounded);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.dual_status = LpSolutionStatus::kNone;
      result.max_primal_infeasibility = engine.maxPrimalInfeasibility();
      break;
    default:
      result.status = LpStatus::kError;
      result.native_status = -1;
      break;
  }
  if (res.status != beers::lp::Status::kOptimal)
    result.max_dual_infeasibility = kLpInf;
  // The engine's objective is the node's dual bound only when it says so
  // (Cutoff: verified L(y); limits: L(y) with original costs when finite);
  // otherwise the trivial bound of the model's sense.
  if (!res.objectiveIsBound)
    result.objective = ws->ds.maximize() ? kLpInf : -kLpInf;
}

bool BeersLpBackend::BeersLpRoute::solve(
    const LpSolveRequest& request, LpCount iteration_limit,
    std::chrono::steady_clock::time_point whole_start, LpSolveResult& result,
    LpCount& attempted) {
  if (!post_decline)
    return solveOnce(request, iteration_limit, whole_start, result, attempted,
                     false);
  // The first engine solve after a decline: what it costs to get going again.
  post_decline = false;
  const bool after_optimum = decline_optimal;
  decline_optimal = false;
  const bool cold =
      !live || live->engine()->kind() == beers::lp::Engine::kPending;
  const int64_t refactors = ws ? ws->ds.counters().activationRefactors : 0;
  const auto start = std::chrono::steady_clock::now();
  const bool ok = solveOnce(request, iteration_limit, whole_start, result,
                            attempted, after_optimum);
  ++stats.post_decline;
  if (cold) ++stats.post_decline_cold;
  if (ws)
    stats.post_decline_refactors +=
        ws->ds.counters().activationRefactors - refactors;
  stats.post_decline_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  return ok;
}

bool BeersLpBackend::BeersLpRoute::solveOnce(
    const LpSolveRequest& request, LpCount iteration_limit,
    std::chrono::steady_clock::time_point whole_start, LpSolveResult& result,
    LpCount& attempted, bool after_decline) {
  // The engine starts from the slack basis, or from the native optimum a
  // decline's native solve left (see perturbColdEntry below).
  bool perturb_start = false;
  if (!live) {
    // No engine (the first solve of the LP, or after a decline or another
    // native solve): cold start from the standard backend's basis, or from
    // the slack basis when it has none.  The engine answers on its own; the
    // standard solver stands behind it only through a decline.
    if (!workspace()) return false;
    LpBasis basis;
    if (standard().basisValid()) {
      standard().getBasis(basis);
      ++stats.native_starts;
    } else {
      ++stats.slack_starts;
      lpRouteTallyState(LpRouteStateEvent::kSlackStart);
    }
    perturb_start = after_decline || !basis.valid;
    live = std::make_shared<BeersLpNodeState>(
        std::unique_ptr<beers::lp::Engine>(new beers::lp::Engine(ws, basis)));
    lpRouteTallyState(LpRouteStateEvent::kColdStart);
  }
  // A primal tolerance the caller changed since the workspace took it: set
  // in place before any state is restored or solved (a restored checkpoint
  // then follows the workspace's tolerance, DualSimplex::activate).
  if (primal_tolerance_moved) {
    primal_tolerance_moved = false;
    const double tolerance = standard().solveDefaults().primal_feasibility_tolerance;
    if (tolerance >= 0) ws->ds.setPrimalTolerance(tolerance);
  }
  // Probe sides and strong-branching trials start from the checkpoint
  // their caller restored.
  if (!(request.hints & (kLpHintComplProbe | kLpHintTrial))) parentStart();
  makeUnique();
  beers::lp::Engine& engine = *live->engine();
  const bool cold = engine.kind() == beers::lp::Engine::kPending;
  const bool incremental =
      !cold && live->logEpoch() == log_epoch && !dirty.overflow();
  if (incremental) {
    buildEdits(true);
  } else if (!cold && buildEditsSince(live->logEpoch())) {
    // A restored state: the edits since its epoch from the history.
    ++stats.log_replays;
  } else {
    buildEdits(false);
    if (!cold) ++stats.full_diffs;
  }
  stats.edits += LpCount(edits.cols.size() + edits.rows.size());
  // A state solved before the last cost edit, or a pending engine (it
  // takes the workspace's costs as the previous owner left them), gets the
  // current costs; the engine applies the columns whose cost differs.
  if (cost_epoch != 0 && (cold || live->costEpoch() != cost_epoch))
    edits.colCost = standard().colCostData();
  beers::lp::Request engine_request;
  engine_request.cutoff = request.objective_cutoff;
  engine_request.iterationLimit = iteration_limit;
  engine_request.timeLimit =
      request.time_limit < kLpInf
          ? std::max(0.0,
                     request.time_limit -
                         std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - whole_start)
                             .count())
          : kLpInf;
  engine_request.interrupt = request.interrupt;
  // A work-limited request: the engine stops at the first iteration that
  // starts with the remaining work spent, at the rate chargeEffort books
  // its work.
  if (work_left < kLpInf)
    engine_request.workLimit = std::max(0.0, work_left) / kBeersLpTickScale;
  // Root requests, a start from the slack basis and the first start after
  // a decline whose native solve ended Optimal take the entry perturbation
  // of the warm solves also on their cold entry.  Unperturbed, the dual
  // ratio test lets the zero-cost multipliers of a KKT model enter on ties,
  // and the vertex it returns carries several times the multiplier mass of
  // the native solver's at the same objective (more violated pairs, other
  // branching, larger trees).  Root re-solves continue the root LP's solve
  // sequence: the first one after a load is a cold entry after the root's
  // reduced-cost fixing and propagation, typically the largest re-solve of
  // the root.  The start after a decline stands for the native optimum's
  // basis followed by a warm solve of the next request's edits, which is
  // perturbed.  The other starts from the native basis (the first solve of
  // a workspace, of a probe copy, the tree's first node after the root)
  // stay unperturbed, as do cold restores of the tree's own bases
  // (Config::perturbColdSolves): they need few pivots and end at the
  // native solver's vertex.
  engine_request.perturbColdEntry =
      (cold && perturb_start) || (request.hints & kLpHintBilevelRoot) != 0;
  // The first start from a basis carried across a column or coefficient
  // event: appended columns enter nonbasic at a bound, so a basis that was
  // optimal stays primal feasible and only the new or changed columns can
  // price out; primal phase 2 continues from that vertex.  Where the event
  // broke primal feasibility (a deleted basic column, a changed basic
  // column, a column entering at a nonzero bound) the dual path runs as
  // for any cold start.
  if (cold && carried)
    engine_request.method = beers::lp::Method::kPrimalIfFeasible;
  carried = false;
  // The cold route's primal solve from the slack basis.
  if (cold && cold_primal) engine_request.method = beers::lp::Method::kPrimal;
  // Two solves on a workspace with the integer-tree settings take the
  // entry perturbation all the same, for that solve only; the tree's
  // solves stay unperturbed.
  // - A root re-solve: the root's vertex decides its cuts and the tree's
  //   first branchings as on a pure-pair model, and the unperturbed vertex
  //   grew the trees of models with integer columns and pairs (mod010-0.1
  //   under -r mip-lp, five seeds: about three times the nodes; with the
  //   perturbation the range of the standard solver's roots).
  // - The cold route's solve from the slack basis: it gives the first
  //   vertex of a root LP or of an SD root block LP (neither carries the
  //   root hint), which the standard solver and the cold route's
  //   reduced-LP solve choose under a cost perturbation (see
  //   perturbColdEntry above).
  const bool solve_perturb =
      mip_lp && ((request.hints & kLpHintBilevelRoot) != 0 ||
                 (cold_solve && cold && perturb_start));
  if (solve_perturb) ws->ds.config().entryPerturb = true;
  // The cold route's solve of an auxiliary LP from the slack basis (its
  // first solve without LP presolve, or with a reduction that removed
  // nothing) takes the standalone engine's entry perturbation: every
  // structural, the costed ones as well, at every size, as the reduced
  // LP's standalone solve and the standard solver perturb.  The workspace
  // perturbation leaves costed columns alone, so a heuristic LP whose
  // costed columns tie (unit costs on unit rows: ex9's completion LP,
  // 40962 rows) ran unperturbed: 20.5k iterations, 8.6k of them
  // degenerate, 22 s, against 6.4k iterations, 3.3 s with every
  // structural perturbed (the standard solver: 5.9k, 8.9 s).
  const bool aux_slack = aux_solve && cold_solve && cold && perturb_start;
  if (aux_slack) ws->ds.config().perturbCosted = true;
  // An auxiliary LP's primal request: primal phase 2 from a primal
  // feasible state (after cost edits), primal phase 1 first from any other.
  if (primal_request) engine_request.method = beers::lp::Method::kPrimal;
  const auto start = std::chrono::steady_clock::now();
  beers::lp::Result res = engine.solve(edits, engine_request);
  if (solve_perturb) ws->ds.config().entryPerturb = false;
  if (aux_slack) ws->ds.config().perturbCosted = false;
  if (ws) step_max = std::max(step_max, ws->ds.maxStepWork());
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  clearEditLog(true);
  live->setLogEpoch(log_epoch);
  live->setCostEpoch(cost_epoch);
  chargeEffort(res.iterations);
  // The engine's own iteration cap (not the request's limit) goes to the
  // native solver as a stall decline: the node route answers only the
  // limits its caller set.
  if (res.status == beers::lp::Status::kIterationLimit && res.internalCap) {
    res.status = beers::lp::Status::kUnreliable;
    res.reason = beers::lp::Decline::kStall;
  }
  ++stats.status[int(res.status)];
  if (cold)
    ++stats.cold;
  else
    ++stats.warm;
  if (res.zeroPivot) ++stats.zero_pivot;
  if (res.recovery != beers::lp::Recovery::kNone)
    lpRouteTallyRecovered(int(res.recovery));
  // Unbounded (primal phase 2 after cost edits or from a carried basis)
  // and any other status the node route does not map go to the native
  // solver, not to kError.
  if ((res.status == beers::lp::Status::kUnbounded && !cold_solve &&
       !aux_solve) ||
      res.status == beers::lp::Status::kNotSolved) {
    res.status = beers::lp::Status::kUnreliable;
    res.reason = beers::lp::Decline::kUnprovenUnbounded;
  }
  if (res.status == beers::lp::Status::kUnreliable) {
    ++stats.unreliable[int(res.reason)];
    unproven_decline = res.reason == beers::lp::Decline::kUnprovenInfeasible;
    stats.declined_iterations += res.iterations;
    stats.decline_seconds += seconds;
    attempted = res.iterations;
    return false;
  }
  stats.iterations += res.iterations;
  if (cold)
    stats.cold_seconds += seconds;
  else
    stats.warm_seconds += seconds;
  // An auxiliary LP's optimum is a heuristic's point, which the incumbent
  // gate checks against absolute tolerances in original units: one step
  // of iterative refinement of the basic values first.  On an equality
  // row of magnitude 1e10 (trento1, biella1: terms up to 9e9) the solve's
  // own residual, 1e-10 in the engine's units, was 2e-5 there, and the
  // root completion's point was refused at 1e-6; refined, it is accepted.
  if (aux_solve && res.status == beers::lp::Status::kOptimal && ws &&
      ws->ds.refinePrimal())
    ++stats.aux_refines;
  ++stats.accepted;
  ++stats.accepted_pivots[res.iterations == 0    ? 0
                          : res.iterations == 1  ? 1
                          : res.iterations <= 4  ? 2
                          : res.iterations <= 16 ? 3
                                                 : 4];
  fillResult(res, result);
  // The request's work limit ended the solve: the interface's work-limit
  // status, as the standard backend reports it.
  if (res.status == beers::lp::Status::kIterationLimit && res.workStop) {
    result.status = LpStatus::kWorkLimit;
    result.native_status = standard().nativeStatusCode(LpStatus::kInterrupted);
  }
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - whole_start)
                       .count();
  current = true;
  last_result = result;
  return true;
}

void BeersLpBackend::BeersLpRoute::chargeEffort(LpCount iterations) {
  // The engine's own iteration solve work since the last charge
  // (work units of BasisFactor::iterationWork, calibrated to native
  // synthetic ticks).
  chargeWork(work.charge(ws ? ws->ds.factor().iterationWork() : work.seen),
             iterations);
}

void BeersLpBackend::BeersLpRoute::chargeWork(double ticks,
                                              LpCount iterations) {
  // Cap at kBeersLpTickCap x the running native ticks-per-iteration mean (the
  // native solves on this backend) once kBeersLpTickCapMinIterations
  // native iterations were sampled; no estimate, no cap.  No floor (dropped
  // 2026-11-15).
  charge_uncapped += ticks;
  if (native_iteration_sum > 0 &&
      native_iteration_sum >= kBeersLpTickCapMinIterations) {
    const double unit =
        (native_tick_sum / native_iteration_sum) * double(iterations + 1);
    ticks = std::min(ticks, kBeersLpTickCap * unit);
  }
  // Wall calibration (kBeersLpTickScale): every tick budget sees the
  // wall it was tuned for on native.
  ticks *= kBeersLpTickScale;
  b.chargeEngine(ticks);
  stats.ticks += ticks;
}

bool BeersLpBackend::BeersLpRoute::synchronizeForRawAccess() {
  const bool solved = live && current;
  abandon();
  // Native factors and scalar statuses must be truthful on the raw escape
  // hatch too: this uncommon path pays for a native warm solve, which the
  // standard backend runs when it is told so (onDelegateEvent).
  if (solved) b.native_engine_iterations_ = 0;
  return solved;
}

bool BeersLpBackend::BeersLpRoute::rowEventReady() const {
  return enabled && ws && ws->ds.loaded() && ws->ds.numRow() == b.numRows() &&
         ws->ds.numCol() == b.numCols();
}

void BeersLpBackend::BeersLpRoute::prepareRowEvent() {
  // The rows change: the workspace's table is rebuilt, and the slot's
  // table is no longer this backend's.
  leaveSharedTable();
  ws_table_loaded = false;
  invalidateResult();
  if (live && live->engine()->kind() == beers::lp::Engine::kPending) abandon();
  // The cleanup lane runs on its own model (dropped as before).
  b.clean_->drop();
}

bool BeersLpBackend::BeersLpRoute::appendRows(LpIndex num, const double* lower,
                                          const double* upper, LpIndex num_nz,
                                          const LpIndex* start,
                                          const LpIndex* index,
                                          const double* value) {
  beers::lp::DualSimplex& ds = ws->ds;
  // Row-wise with an end entry; entries the standard backend drops as
  // small are dropped.
  const double small = standard().solveDefaults().small_matrix_value;
  std::vector<LpIndex> st(size_t(num) + 1, 0), idx;
  std::vector<double> val;
  idx.reserve(size_t(num_nz));
  val.reserve(size_t(num_nz));
  for (LpIndex a = 0; a < num; ++a) {
    const LpIndex end = a + 1 < num ? start[a + 1] : num_nz;
    for (LpIndex q = start[a]; q < end; ++q)
      if (std::fabs(value[q]) > small) {
        idx.push_back(index[q]);
        val.push_back(value[q]);
      }
    st[size_t(a) + 1] = LpIndex(idx.size());
  }
  if (!ds.appendRows(int(num), lower, upper, st.data(), idx.data(), val.data()))
    return false;
  if (ds.numRow() != b.numRows()) return false;
  if (ws->owner) ws->owner->noteRowEvent();
  ++stats.row_append_batches;
  stats.rows_appended += num;
  return true;
}

bool BeersLpBackend::BeersLpRoute::deleteRows(const std::vector<uint8_t>& del) {
  beers::lp::DualSimplex& ds = ws->ds;
  const bool ok = ds.deleteRows(del.data());
  if (ds.numRow() != b.numRows() || !ok) return false;
  if (ws->owner) ws->owner->noteRowEvent();
  // Edit log: row indices shift (the current epoch's set is remapped; the
  // history of older epochs is no longer covered: their restores diff).
  {
    std::vector<LpIndex> newIndex(del.size());
    LpIndex next = 0;
    for (size_t i = 0; i < del.size(); ++i) newIndex[i] = del[i] ? -1 : next++;
    dirty.remap(1, newIndex, b.numRows());
    ws->editHistory.reset(log_epoch);
  }
  int64_t count = 0;
  for (uint8_t d : del) count += d != 0;
  ++stats.row_delete_batches;
  stats.rows_deleted += count;
  return true;
}

bool BeersLpBackend::BeersLpRoute::carryBasis(LpBasis& basis) {
  if (live && rowEventReady())
    live->getBasis(basis, b.payloadKind());
  else if (enabled && carried && !ws && standard().basisValid())
    standard().getBasis(basis);
  else
    return false;
  // Plain statuses: the carried basis names no engine state.
  basis.payload_backend = LpBackendKind::kNone;
  basis.payload_values.clear();
  basis.payload_tags[0] = basis.payload_tags[1] = -1;
  return basis.valid;
}

bool BeersLpBackend::BeersLpRoute::carryBasisWithout(
    const std::vector<uint8_t>& del, LpBasis& basis) {
  if (!carryBasis(basis) || del.size() != basis.col_status.size())
    return false;
  // Possibly singular: the engine's factor repairs it when it installs
  // the basis.
  basis.exact = false;
  std::vector<int32_t> cols;
  for (size_t j = 0; j < del.size(); ++j)
    if (del[j] && basis.col_status[j] == LpBasisStatus::kBasic)
      cols.push_back(int32_t(j));
  int64_t missing = int64_t(cols.size());
  if (!cols.empty()) {
    std::vector<int32_t> rows(cols.size(), -1);
    beers::lp::Engine* engine = live ? live->engine() : nullptr;
    if (engine && engine->kind() != beers::lp::Engine::kPending &&
        engine->hasState() && engine->claim() &&
        ws->ds.replacementLogicals(cols.data(), int(cols.size()),
                                   rows.data())) {
      for (int32_t i : rows)
        if (i >= 0) {
          basis.row_status[size_t(i)] = LpBasisStatus::kBasic;
          ++stats.col_repairs;
          --missing;
        }
    }
  }
  size_t next = 0;
  for (size_t j = 0; j < del.size(); ++j)
    if (!del[j]) basis.col_status[next++] = basis.col_status[j];
  basis.col_status.resize(next);
  // Exactly one basic variable per row, as the standard backend takes a
  // basis: the positions still open go to the first nonbasic logicals.
  for (size_t i = 0; i < basis.row_status.size() && missing > 0; ++i)
    if (basis.row_status[i] != LpBasisStatus::kBasic) {
      basis.row_status[i] = LpBasisStatus::kBasic;
      ++stats.col_fills;
      --missing;
    }
  return true;
}

void BeersLpBackend::BeersLpRoute::releaseForColumnEvent() {
  invalidateResult();
  release();
  // The cleanup lane runs on its own model (dropped as before).
  b.clean_->drop();
}

bool BeersLpBackend::BeersLpRoute::installCarried(const LpBasis& basis) {
  if (!basis.valid || basis.col_status.size() != size_t(b.numCols()) ||
      basis.row_status.size() != size_t(b.numRows()) ||
      standard().setBasis(b.engineBasisForStandard(basis)) == LpReturn::kError ||
      !standard().basisValid())
    return false;
  carried = true;
  return true;
}

bool BeersLpBackend::BeersLpRoute::probeStateHeld() const {
  return enabled && live && current && !standard().nativeSolveRequired();
}

bool BeersLpBackend::BeersLpRoute::trySolve(
    const LpSolveRequest& request, LpCount iteration_limit, double work_stop,
    std::chrono::steady_clock::time_point whole_start, LpSolveResult& result,
    Attempt& attempt) {
  const uint32_t routed = kLpHintBilevelPairTree | kLpHintComplProbe |
                          kLpHintBilevelRoot | kLpHintMipTree |
                          kLpHintAuxiliary;
  // an auxiliary LP of a primal heuristic that holds a basis: a warm
  // solve, whatever the request's presolve field says (a solver with a
  // basis runs no presolve either).
  attempt.aux = enabled && (request.hints & kLpHintAuxiliary) != 0;
  attempt.aux_class = aux_class;
  // a node LP of a heuristic search on an LP copy.
  attempt.dive = (request.hints & kLpHintDive) != 0 &&
                 !(request.hints & (kLpHintComplProbe | kLpHintBilevelRoot));
  const bool work_limited =
      request.work_limit < kLpInf || request.work_deadline < kLpInf;
  // An auxiliary LP may ask for the primal simplex (the block LPs of the
  // alternating-direction heuristic re-solve with it after their cost
  // edits): the engine's primal simplex answers it.
  const LpMethod resolved_method = standard().resolvedMethod(request.method);
  const bool aux_primal =
      attempt.aux && resolved_method == LpMethod::kPrimalSimplex;
  attempt.shape =
      enabled && (request.hints & routed) &&
      request.start == LpStart::kWarm && !standard().nativeSolveRequired() &&
      (resolved_method == LpMethod::kDualSimplex || aux_primal) &&
      (attempt.aux || request.presolve != LpToggle::kOn) &&
      iteration_limit > 0 &&
      // (a request whose time is used up is the engine's as well: it
      // answers the time limit, or the optimum it reaches before its
      // first time check)
      (request.time_limit < kLpInf ||
       standard().solveDefaults().time_limit == kLpInf) &&
      (!request.interrupt ||
       !request.interrupt->load(std::memory_order_relaxed));
  // a complementarity probe re-solve (its own LP object); without the
  // pair-tree hint it runs with the MIP workspace settings.
  attempt.probe = (request.hints & kLpHintComplProbe) != 0;
  const bool mip_workspace = attempt.shape && attempt.probe &&
                             !(request.hints & kLpHintBilevelPairTree);
  if (attempt.probe) {
    ++stats.probe_solves;
    if (attempt.shape) ++stats.probe_shaped;
  }
  // a root LP re-solve (a root LP past its first solve); with the
  // integer-tree hint it runs with the MIP workspace settings.
  attempt.root = !attempt.probe && (request.hints & kLpHintBilevelRoot) != 0;
  const bool mip_root =
      attempt.root && (request.hints & kLpHintMipTree) != 0;
  // an integer-tree or sub-MIP-tree node LP, or one of its trials.
  // (a dive of such a model counts as a dive.)
  const bool mip_hint = !attempt.probe && !attempt.root &&
                        (request.hints & kLpHintMipTree) != 0;
  attempt.mip = mip_hint && !attempt.dive;
  attempt.trial = attempt.mip && (request.hints & kLpHintTrial) != 0;
  if (root_state && !attempt.root && !attempt.probe &&
      (request.hints & (kLpHintBilevelPairTree | kLpHintMipTree)))
    handOverFromRoot();
  if (attempt.root && enabled) {
    ++stats.root_solves;
    if (attempt.shape) {
      ++stats.root_shaped;
    } else {
      const int k =
          request.presolve == LpToggle::kOn ? 0
          : standard().resolvedMethod(request.method) != LpMethod::kDualSimplex
              ? 2
          : request.start != LpStart::kWarm ? 3
                                            : 4;
      ++stats.root_unshaped[k];
    }
  }
  if (attempt.mip && enabled) {
    ++stats.mip_solves;
    if (attempt.trial) ++stats.trial_solves;
    if (attempt.shape) {
      ++stats.mip_shaped;
    } else {
      const int k =
          request.presolve == LpToggle::kOn ? 0
          : standard().resolvedMethod(request.method) != LpMethod::kDualSimplex
              ? 2
          : request.start != LpStart::kWarm ? 3
                                            : 4;
      ++stats.mip_unshaped[k];
    }
  }
  if (attempt.dive && enabled) {
    ++stats.dive_solves;
    if (attempt.shape) {
      ++stats.dive_shaped;
    } else {
      const int k =
          request.presolve == LpToggle::kOn ? 0
          : standard().resolvedMethod(request.method) != LpMethod::kDualSimplex
              ? 2
          : request.start != LpStart::kWarm ? 3
                                            : 4;
      ++stats.dive_unshaped[k];
    }
  }
  const LpRouteClass route_class = routeClass(attempt);
  if (enabled && (request.hints & routed)) {
    lpRouteTallyEvent(route_class, LpRouteEvent::kOffered);
    if (!attempt.shape) {
      lpRouteTallyEvent(route_class, LpRouteEvent::kUnshaped);
      // The first rule of the shape test the request fails.
      const LpRouteRefusal rule =
          request.start != LpStart::kWarm ? LpRouteRefusal::kStart
          : standard().nativeSolveRequired() ? LpRouteRefusal::kBackend
          : resolved_method != LpMethod::kDualSimplex && !aux_primal
              ? LpRouteRefusal::kMethod
          : request.presolve == LpToggle::kOn && !attempt.aux
              ? LpRouteRefusal::kPresolve
          : iteration_limit <= 0 ? LpRouteRefusal::kIterationLimit
          : request.interrupt &&
                  request.interrupt->load(std::memory_order_relaxed)
              ? LpRouteRefusal::kInterrupt
              : LpRouteRefusal::kTimeLimit;
      lpRouteTallyRefused(route_class, rule);
    }
  }
  // A heuristic's auxiliary LP runs with the settings of an LP outside
  // the pair-tree route, that is without the zero-cost entry perturbation:
  // the perturbation returns the optimal vertex with the least multiplier
  // mass, and the vertex search starts from the support of the vertex its
  // dual LP returns (with the perturbation its root lane lost the start on
  // 3 of 15 instances, without it on 1).
  if (attempt.aux && attempt.shape && !mip_lp) {
    mip_lp = true;
    if (ws) drop();
  }
  if (mip_workspace || ((mip_hint || mip_root) && attempt.shape)) {
    // The routing of a backend does not change (a relaxation is either a
    // pair model or not); a workspace built before the first such request
    // is rebuilt with the MIP workspace settings.
    if (mip_hint) mip_tree = true;
    if (!mip_lp) {
      mip_lp = true;
      if (ws) drop();
    }
  }
  if (attempt.shape) {
    if (attempt.root) root_state = true;
    ++stats.attempts;
    if (iteration_limit < kLpCountInf) ++stats.finite_iteration_attempts;
    const int64_t native_starts_before = stats.native_starts;
    const int64_t loads_before = stats.loads;
    unproven_decline = false;
    int64_t unreliable_before[beers::lp::kDeclineCount];
    if (attempt.root || attempt.mip || attempt.dive || attempt.aux)
      std::copy(stats.unreliable, stats.unreliable + beers::lp::kDeclineCount,
                unreliable_before);
    // A work-limited request: what the solve may still be charged.
    const bool dive_limited = attempt.dive && work_limited;
    const double effort_before = work_limited ? b.effort() : 0.0;
    work_left = work_limited ? work_stop - effort_before : kLpInf;
    const auto engine_start = std::chrono::steady_clock::now();
    aux_solve = attempt.aux;
    primal_request = aux_primal;
    bool ok =
        solve(request, iteration_limit, whole_start, result, attempt.attempted);
    primal_request = false;
    if (!ok && attempt.aux && ws &&
        (iteration_limit == kLpCountInf ||
         attempt.attempted < iteration_limit)) {
      // The engine's own second attempt on a heuristic's LP, as on the
      // cold route: the primal simplex from the basis the declined solve
      // reached (from the standard basis or the slack basis when it left
      // none), which answers what the dual path gave up on after a cost
      // edit of every column.
      LpBasis reached;
      if (live) live->getBasis(reached, b.payloadKind());
      live.reset();
      current = false;
      if (reached.valid &&
          reached.col_status.size() == size_t(b.numCols()) &&
          reached.row_status.size() == size_t(b.numRows())) {
        reached.exact = false;
        live = std::make_shared<BeersLpNodeState>(
            std::unique_ptr<beers::lp::Engine>(
                new beers::lp::Engine(ws, reached)));
      }
      std::copy(stats.unreliable, stats.unreliable + beers::lp::kDeclineCount,
                unreliable_before);
      const LpCount first = attempt.attempted;
      const LpCount left =
          iteration_limit < kLpCountInf ? iteration_limit - first : kLpCountInf;
      if (work_limited) work_left = work_stop - b.effort();
      cold_primal = cold_solve = true;
      LpCount second = 0;
      ok = solve(request, left, whole_start, result, second);
      cold_primal = cold_solve = false;
      lpRouteTallyHeuristicRetry(route_class, ok);
      if (ok) {
        if (result.simplex_iterations >= 0) result.simplex_iterations += first;
        last_result = result;
        attempt.attempted = 0;
      } else {
        attempt.attempted = first + second;
      }
    }
    aux_solve = false;
    work_left = kLpInf;
    const double engine_seconds = std::chrono::duration<double>(
                                      std::chrono::steady_clock::now() -
                                      engine_start)
                                      .count();
    if (ok) {
      lpRouteTallyEvent(route_class, LpRouteEvent::kAnswered);
      lpRouteTallyIterations(route_class,
                             std::max<LpCount>(0, result.simplex_iterations),
                             0, 0);
    } else {
      lpRouteTallyEvent(route_class, LpRouteEvent::kDeclined);
      lpRouteTallyIterations(route_class, 0, attempt.attempted, 0);
    }
    lpRouteTallySeconds(route_class, engine_seconds, 0);
    if (attempt.aux && !ok) {
      // The engine's reason; none recorded: the engine does not load the
      // model.
      bool any = false;
      for (int k = 0; k < beers::lp::kDeclineCount; ++k)
        for (int64_t n = stats.unreliable[k] - unreliable_before[k]; n > 0;
             --n) {
          lpRouteTallyHeuristicDecline(route_class, k);
          any = true;
        }
      if (!any)
        lpRouteTallyHeuristicDecline(route_class,
                                     int(beers::lp::Decline::kNoModel));
    }
    if (attempt.root) {
      stats.root_native_starts += stats.native_starts - native_starts_before;
      stats.root_loads += stats.loads - loads_before;
      if (ok) {
        ++stats.root_accepted;
        stats.root_iterations +=
            std::max<LpCount>(0, result.simplex_iterations);
      } else {
        ++stats.root_declined;
        for (int k = 0; k < beers::lp::kDeclineCount; ++k)
          stats.root_unreliable[k] += stats.unreliable[k] - unreliable_before[k];
      }
    }
    if (attempt.mip) {
      stats.mip_native_starts += stats.native_starts - native_starts_before;
      if (ok) {
        ++stats.mip_accepted;
        stats.mip_iterations += std::max<LpCount>(0, result.simplex_iterations);
        stats.mip_engine_seconds += engine_seconds;
        if (attempt.trial) {
          ++stats.trial_accepted;
          stats.trial_iterations +=
              std::max<LpCount>(0, result.simplex_iterations);
        }
      } else {
        ++stats.mip_declined;
        if (attempt.trial) ++stats.trial_declined;
        for (int k = 0; k < beers::lp::kDeclineCount; ++k)
          stats.mip_unreliable[k] += stats.unreliable[k] - unreliable_before[k];
      }
    }
    if (attempt.dive) {
      stats.dive_native_starts += stats.native_starts - native_starts_before;
      if (dive_limited) {
        ++stats.dive_work_limited;
        stats.dive_work_allowed += std::max(0.0, work_stop - effort_before);
        stats.dive_work_charged += b.effort() - effort_before;
        if (work_stop <= effort_before) ++stats.dive_no_work;
      }
      if (ok) {
        ++stats.dive_accepted;
        stats.dive_iterations +=
            std::max<LpCount>(0, result.simplex_iterations);
        stats.dive_engine_seconds += engine_seconds;
        if (result.status == LpStatus::kWorkLimit) ++stats.dive_work_stops;
      } else {
        ++stats.dive_declined;
        for (int k = 0; k < beers::lp::kDeclineCount; ++k)
          stats.dive_unreliable[k] +=
              stats.unreliable[k] - unreliable_before[k];
      }
    }
    if (attempt.probe) {
      stats.probe_native_starts += stats.native_starts - native_starts_before;
      if (ok) {
        attempt.probe_accepted = true;
        ++stats.probe_accepted;
        stats.probe_iterations +=
            std::max<LpCount>(0, result.simplex_iterations);
        const int k = result.status == LpStatus::kOptimal           ? 0
                      : result.status == LpStatus::kObjectiveCutoff ? 1
                      : result.status == LpStatus::kInfeasible      ? 2
                      : (result.status == LpStatus::kIterationLimit ||
                         result.status == LpStatus::kTimeLimit)
                          ? 3
                          : 4;
        ++stats.probe_status[k];
      } else {
        ++stats.probe_declined;
      }
    }
    if (ok) {
      result.route = LpSolveRoute::kSpecialised;
      return true;
    }
    if (!live) ++stats.declined_no_state;
    ++stats.declined;
    attempt.declined = true;
  }
  {
    const double sync_before = stats.synchronize_seconds;
    abandon();
    if (attempt.declined)
      stats.decline_sync_seconds += stats.synchronize_seconds - sync_before;
  }
  return false;
}

bool BeersLpBackend::BeersLpRoute::coldSolve(
    const LpSolveRequest& request, LpCount iteration_limit, double work_stop,
    std::chrono::steady_clock::time_point whole_start, LpSolveResult& result,
    Attempt& attempt) {
  // The first solve of a heuristic's auxiliary LP counts under its owner.
  const bool aux = (request.hints & kLpHintAuxiliary) != 0;
  const LpRouteClass cls = aux ? aux_class : LpRouteClass::kCold;
  attempt.cold = true;
  attempt.aux = aux;
  attempt.aux_class = aux_class;
  ++stats.cold_solves;
  lpRouteTallyEvent(cls, LpRouteEvent::kOffered);
  const LpMethod method = standard().resolvedMethod(request.method);
  const LpSolveDefaults defaults = standard().solveDefaults();
  // ---- Shape ----
  // No basis anywhere (a request with one is a warm solve, whatever its
  // start field says), a simplex method, limits left, nothing that needs
  // the standard solver.
  bool refused = true;
  LpRouteRefusal rule = LpRouteRefusal::kBackend;
  if (standard().nativeSolveRequired() ||
      defaults.primal_feasibility_tolerance < 0 ||
      defaults.dual_feasibility_tolerance < 0)
    rule = LpRouteRefusal::kBackend;
  else if (method != LpMethod::kDualSimplex &&
           method != LpMethod::kPrimalSimplex)
    rule = LpRouteRefusal::kMethod;
  else if (b.basisValid())
    rule = LpRouteRefusal::kStart;
  else if (iteration_limit <= 0)
    rule = LpRouteRefusal::kIterationLimit;
  else if (request.interrupt &&
           request.interrupt->load(std::memory_order_relaxed))
    rule = LpRouteRefusal::kInterrupt;
  else if (request.time_limit == kLpInf && defaults.time_limit < kLpInf)
    rule = LpRouteRefusal::kTimeLimit;
  else
    refused = false;
  if (refused) {
    lpRouteTallyEvent(cls, LpRouteEvent::kUnshaped);
    lpRouteTallyRefused(cls, rule);
    return false;
  }
  const bool work_limited =
      request.work_limit < kLpInf || request.work_deadline < kLpInf;
  if (work_limited && !aux) {
    lpRouteTallyEvent(cls, LpRouteEvent::kClamped);
    return false;
  }
  // What a work-limited request may still be charged (native effort
  // units; the reduction's work and every engine solve are charged as they
  // end).
  const auto work_remaining = [&]() {
    return work_limited ? work_stop - b.effort() : kLpInf;
  };
  attempt.shape = true;
  ++stats.cold_shaped;
  ++stats.attempts;
  // The workspace settings of the LP's later solves: a model outside the
  // pair-tree route runs without the zero-cost entry perturbation.
  // (A heuristic's auxiliary LP is such a model: see trySolve.)
  const bool pair = (request.hints & kLpHintBilevelPairTree) != 0;
  if (!pair && !mip_lp) {
    mip_lp = true;
    if (ws) drop();
  }
  const auto seconds_since = [](std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t)
        .count();
  };
  const auto time_left = [&]() {
    return request.time_limit < kLpInf
               ? std::max(0.0, request.time_limit - seconds_since(whole_start))
               : kLpInf;
  };
  // An answer without a basis: a limit or the interrupt ended the
  // reduction or the reduced LP's solve, as it ends the standard solver's
  // presolved solve.
  LpCount pivots = 0;
  const auto answer_without_basis = [&](LpStatus status) {
    result = LpSolveResult();
    result.status = status;
    result.call_status = LpReturn::kOk;
    // A work stop carries the standard backend's code of an interrupt, as
    // every work-limit answer does.
    result.native_status = standard().nativeStatusCode(
        status == LpStatus::kWorkLimit ? LpStatus::kInterrupted : status);
    result.objective =
        standard().objectiveSense() == LpSense::kMaximize ? kLpInf : -kLpInf;
    if (status == LpStatus::kInfeasible) result.objective = -result.objective;
    result.simplex_iterations = pivots;
    result.ipm_iterations = 0;
    result.crossover_iterations = 0;
    result.route = LpSolveRoute::kSpecialised;
    result.seconds = seconds_since(whole_start);
    last_result = result;
    cold_current = true;
    ++stats.cold_accepted;
    ++stats.cold_no_basis;
    lpRouteTallyEvent(cls, LpRouteEvent::kAnswered);
    lpRouteTallyIterations(cls, pivots, 0, 0);
    lpRouteTallySeconds(cls, result.seconds, 0);
    return true;
  };
  // Every stage that gave up, by engine reason; the last one is the reason
  // of a decline.
  LpColdStage failed_stage = LpColdStage::kDirect;
  beers::lp::Decline failed_reason = beers::lp::Decline::kNone;
  const auto note_failure = [&](LpColdStage stage, beers::lp::Decline reason) {
    ++stats.cold_unreliable[int(stage)][int(reason)];
    failed_stage = stage;
    failed_reason = reason;
  };

  // A work-limited request that arrives with nothing left, and a request
  // whose time is used up (the standard solver's answer to both).
  if (work_limited && work_remaining() <= 0)
    return answer_without_basis(LpStatus::kWorkLimit);
  if (request.time_limit <= 0) return answer_without_basis(LpStatus::kTimeLimit);

  // ---- Reduction, reduced LP, postsolved basis ----
  const bool presolve =
      request.presolve == LpToggle::kOn ||
      (request.presolve == LpToggle::kDefault &&
       defaults.presolve == LpToggle::kOn);
  bool basis_installed = false;
  if (presolve && (standard().capabilities() & kLpCapabilityReduction)) {
    ++stats.cold_reductions;
    const auto reduce_start = std::chrono::steady_clock::now();
    LpReduction reduction;
    const LpReturn reduced_status =
        standard().reduceModel(time_left(), reduction);
    stats.cold_reduce_seconds += seconds_since(reduce_start);
    if (reduction.work > 0) {
      b.chargeEngine(reduction.work);
      stats.ticks += reduction.work;
    }
    if (reduced_status == LpReturn::kOk &&
        reduction.decided == LpStatus::kTimeLimit) {
      standard().releaseReduction();
      return answer_without_basis(LpStatus::kTimeLimit);
    }
    const LpModel& model = reduction.model;
    const bool empty = model.num_col == 0 && model.num_row == 0;
    const bool solvable = model.num_col > 0 && model.num_row > 0;
    bool optimal = false;
    LpBasis reduced_basis;
    std::vector<double> x, d, y;
    if (reduced_status != LpReturn::kOk ||
        reduction.decided != LpStatus::kNotSolved || !reduction.changed ||
        !(empty || solvable)) {
      // Nothing removed, the LP decided by the reduction (the certificate
      // comes from the solve of the original LP), or a reduced LP with
      // columns and no rows (or the reverse).
      ++stats.cold_reduction_skips;
    } else if (empty) {
      reduced_basis.valid = true;
      reduced_basis.exact = true;
      optimal = true;
    } else {
      // An engine of its own for the reduced LP, in the configuration of
      // an engine that answers alone: certified infeasibility, the
      // standalone recoveries and entry perturbation.
      const auto solve_start = std::chrono::steady_clock::now();
      std::unique_ptr<beers::lp::DualSimplex> ds(new beers::lp::DualSimplex);
      ds->tolerances().primal = defaults.primal_feasibility_tolerance;
      ds->tolerances().dual = defaults.dual_feasibility_tolerance;
      ds->config().certifiedInfeasible = true;
      ds->config().standalone = true;
      ds->config().entryPerturb = true;
      ds->config().perturbColdSolves = true;
      ds->config().seed = uint64_t(uint32_t(defaults.random_seed));
      if (!ds->load(model)) {
        note_failure(LpColdStage::kReduced, beers::lp::Decline::kNoModel);
      } else {
        beers::lp::Request engine_request;
        engine_request.iterationLimit = iteration_limit;
        engine_request.timeLimit = time_left();
        engine_request.interrupt = request.interrupt;
        // The rate chargeWork books the solve's work at.
        if (work_limited)
          engine_request.workLimit =
              std::max(0.0, work_remaining()) / kBeersLpTickScale;
        // The reduced LP is solved from the slack basis by the engine's
        // dual simplex whatever the requested method: a request asks for
        // the primal simplex for a start it holds primal feasible (the
        // alternation of PADM, which only changes costs) or because the
        // standard dual simplex has no descent measure on a cold zero-cost
        // root, and neither holds here: the slack basis is no primal
        // feasible start, and the standalone engine perturbs every
        // structural at entry.  The answer is the same LP optimum.  From
        // the slack basis the engine's primal simplex (phase 1, then phase
        // 2) took a multiple of the dual's iterations on every measured
        // LP: neos-873061's zero-cost reduced root (4846 rows) 75.7k
        // against 10.4k, mushroom-best's PADM 1st block (8577 reduced
        // rows) 10734 against 5617 and 12819 against 218 (2026-11-24).
        beers::lp::Edits bounds;
        bounds.full = true;
        bounds.colLower = model.col_lower.data();
        bounds.colUpper = model.col_upper.data();
        bounds.rowLower = model.row_lower.data();
        bounds.rowUpper = model.row_upper.data();
        const beers::lp::Result res = ds->solveFromBasis(
            LpBasis(), engine_request, beers::lp::WeightMode::kExactIfSmall,
            &bounds);
        chargeWork(ds->factor().iterationWork(), res.iterations);
        step_max = std::max(step_max, ds->maxStepWork());
        pivots += res.iterations;
        stats.cold_reduced_iterations += res.iterations;
        stats.cold_reduced_seconds += seconds_since(solve_start);
        if (res.recovery != beers::lp::Recovery::kNone)
          lpRouteTallyRecovered(int(res.recovery));
        beers::lp::Status reduced_status = res.status;
        beers::lp::Decline reduced_reason = res.reason;
        if (test_cold_fail & (1 << int(LpColdStage::kReduced))) {
          reduced_status = beers::lp::Status::kUnreliable;
          reduced_reason = beers::lp::Decline::kPivotRejected;
        }
        switch (reduced_status) {
          case beers::lp::Status::kOptimal:
            ds->getColValues(x);
            ds->getColDuals(d);
            ds->getRowDuals(y);
            ds->getBasis(reduced_basis);
            optimal = reduced_basis.valid;
            break;
          case beers::lp::Status::kTimeLimit:
            standard().releaseReduction();
            return answer_without_basis(LpStatus::kTimeLimit);
          case beers::lp::Status::kInterrupted:
            standard().releaseReduction();
            return answer_without_basis(LpStatus::kInterrupted);
          case beers::lp::Status::kIterationLimit:
            if (res.workStop) {
              standard().releaseReduction();
              return answer_without_basis(LpStatus::kWorkLimit);
            }
            if (!res.internalCap) {
              standard().releaseReduction();
              return answer_without_basis(LpStatus::kIterationLimit);
            }
            note_failure(LpColdStage::kReduced, beers::lp::Decline::kStall);
            break;
          case beers::lp::Status::kUnreliable:
            note_failure(LpColdStage::kReduced, reduced_reason);
            break;
          case beers::lp::Status::kInfeasible:
            // Proven by the standalone engine's certified rule, and a
            // reduction keeps infeasibility: answered without a basis, as
            // the standard solver's presolved solve answers an infeasible
            // reduced LP (no basis, no ray; the caller's dual proof needs
            // a basis).  Solving the original LP from the slack basis for
            // its Farkas ray cost supportcase19_50_50's root (2.1M
            // columns) 230k pivots and the time limit after the reduced
            // LP was proven infeasible in 15k.
            ++stats.cold_reduced_infeasible;
            standard().releaseReduction();
            return answer_without_basis(LpStatus::kInfeasible);
          default:
            // Unbounded: the original LP's solve below gives the status
            // with its certificate.
            break;
        }
      }
    }
    if (optimal) {
      ++stats.cold_reduced_optimal;
      const auto expand_start = std::chrono::steady_clock::now();
      LpBasis basis;
      std::vector<double> col_value;
      basis_installed =
          standard().expandReduced(reduced_basis, x, d, y, basis, col_value) ==
              LpReturn::kOk &&
          basis.col_status.size() == size_t(b.numCols()) &&
          basis.row_status.size() == size_t(b.numRows()) &&
          standard().setBasis(b.engineBasisForStandard(basis)) != LpReturn::kError &&
          standard().basisValid();
      stats.cold_expand_seconds += seconds_since(expand_start);
      if (!basis_installed)
        note_failure(LpColdStage::kReduced, beers::lp::Decline::kNoFactor);
    }
    standard().releaseReduction();
  }

  // ---- The original LP on the workspace ----
  // From the postsolved basis (the clean-up: primal phase 2 when that
  // basis is primal feasible, as a carried basis) or from the slack basis.
  // A pure-pair model's root continues with the root route's requests.
  if (iteration_limit < kLpCountInf && pivots >= iteration_limit)
    return answer_without_basis(LpStatus::kIterationLimit);
  if (work_limited && work_remaining() <= 0)
    return answer_without_basis(LpStatus::kWorkLimit);
  LpSolveRequest original = request;
  original.start = LpStart::kWarm;
  original.presolve = LpToggle::kOff;
  original.hints = request.hints & ~uint32_t(kLpHintColdStart);
  if (pair) original.hints |= kLpHintBilevelRoot;
  const LpCount original_limit =
      iteration_limit < kLpCountInf ? iteration_limit - pivots : kLpCountInf;
  const LpColdStage stage =
      basis_installed ? LpColdStage::kCleanup : LpColdStage::kDirect;
  const auto original_start = std::chrono::steady_clock::now();
  int64_t unreliable_before[beers::lp::kDeclineCount];
  std::copy(stats.unreliable, stats.unreliable + beers::lp::kDeclineCount,
            unreliable_before);
  // A failed solve of the original LP: the engine's reason, or no
  // workspace (the engine does not load the model).
  const auto note_original = [&]() {
    bool any = false;
    for (int k = 0; k < beers::lp::kDeclineCount; ++k)
      for (int64_t n = stats.unreliable[k] - unreliable_before[k]; n > 0;
           --n) {
        note_failure(stage, beers::lp::Decline(k));
        any = true;
      }
    if (!any) note_failure(stage, beers::lp::Decline::kNoModel);
    std::copy(stats.unreliable, stats.unreliable + beers::lp::kDeclineCount,
              unreliable_before);
  };
  LpCount attempted = 0;
  const int64_t loads_before = stats.loads;
  cold_solve = true;
  // From the slack basis the dual simplex first, whatever the method (see
  // the reduced LP above); the primal simplex answers what it gives up on.
  cold_primal = false;
  carried = basis_installed;
  // (test hook: an answered solve of a failing stage is discarded as a
  // rejected-pivot decline)
  const bool test_fail = (test_cold_fail & (1 << int(stage))) != 0;
  const auto discard = [&]() {
    live.reset();
    current = false;
    ++stats.unreliable[int(beers::lp::Decline::kPivotRejected)];
    attempted = std::max<LpCount>(0, result.simplex_iterations);
    return false;
  };
  aux_solve = aux;
  work_left = work_remaining();
  bool ok = solve(original, original_limit, whole_start, result, attempted);
  if (ok && test_fail) ok = discard();
  if (!ok) {
    note_original();
    pivots += attempted;
    if (!basis_installed && !cold_primal &&
        (original_limit == kLpCountInf || attempted < original_limit)) {
      // The dual simplex gave up from the slack basis: the primal simplex
      // from the slack basis answers what a dual path cannot (an unbounded
      // LP ends with a verified ray).
      live.reset();
      current = false;
      cold_primal = true;
      const LpCount primal_limit = original_limit < kLpCountInf
                                       ? original_limit - attempted
                                       : kLpCountInf;
      attempted = 0;
      work_left = work_remaining();
      ok = solve(original, primal_limit, whole_start, result, attempted);
      if (ok && test_fail) ok = discard();
      if (!ok) {
        note_original();
        pivots += attempted;
      }
    }
  }
  cold_solve = cold_primal = false;
  aux_solve = false;
  work_left = kLpInf;
  carried = false;
  // The workspace of a pure-pair root is the root route's: its load counts
  // with that route's loads.
  if (pair) stats.root_loads += stats.loads - loads_before;
  stats.cold_original_seconds += seconds_since(original_start);
  const double engine_seconds = seconds_since(whole_start);
  if (ok) {
    const LpCount own = std::max<LpCount>(0, result.simplex_iterations);
    if (basis_installed)
      stats.cold_cleanup_iterations += own;
    else
      stats.cold_direct_iterations += own;
    result.simplex_iterations = own + pivots;
    result.route = LpSolveRoute::kSpecialised;
    result.seconds = engine_seconds;
    last_result = result;
    if (pair) root_state = true;
    ++stats.cold_accepted;
    lpRouteTallyEvent(cls, LpRouteEvent::kAnswered);
    lpRouteTallyIterations(cls, result.simplex_iterations, 0, 0);
    lpRouteTallySeconds(cls, engine_seconds, 0);
    return true;
  }
  // Declined.  The standard backend keeps the postsolved basis (the
  // clean-up declined) or none; the engine's unfinished basis is not
  // handed over.
  live.reset();
  current = false;
  ++stats.cold_declined;
  ++stats.declined;
  attempt.declined = true;
  attempt.attempted = pivots;
  if (aux)
    lpRouteTallyHeuristicDecline(cls, int(failed_reason));
  else
    lpRouteTallyColdDecline(failed_stage, int(failed_reason));
  lpRouteTallyEvent(cls, LpRouteEvent::kDeclined);
  lpRouteTallyIterations(cls, 0, pivots, 0);
  lpRouteTallySeconds(cls, engine_seconds, 0);
  return false;
}

bool BeersLpBackend::BeersLpRoute::crossedBoundAnswer(
    std::chrono::steady_clock::time_point whole_start, LpRouteClass cls,
    LpSolveResult& result) {
  const LpSolverInterface& lp = standard();
  const double tolerance = lp.solveDefaults().primal_feasibility_tolerance;
  if (tolerance < 0) return false;
  const auto crossed = [&](LpIndex num, const double* lower,
                           const double* upper) {
    if (!lower || !upper) return false;
    for (LpIndex k = 0; k < num; ++k)
      if (lower[size_t(k)] - upper[size_t(k)] > tolerance) return true;
    return false;
  };
  if (!crossed(lp.numCols(), lp.colLowerData(), lp.colUpperData()) &&
      !crossed(lp.numRows(), lp.rowLowerData(), lp.rowUpperData()))
    return false;
  result = LpSolveResult();
  result.status = LpStatus::kInfeasible;
  result.call_status = LpReturn::kOk;
  result.native_status = lp.nativeStatusCode(LpStatus::kInfeasible);
  result.objective =
      lp.objectiveSense() == LpSense::kMaximize ? -kLpInf : kLpInf;
  result.primal_status = LpSolutionStatus::kInfeasible;
  result.basis_valid = b.basisValid();
  result.simplex_iterations = 0;
  result.ipm_iterations = 0;
  result.crossover_iterations = 0;
  result.route = LpSolveRoute::kSpecialised;
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - whole_start)
                       .count();
  // The answer of this solve; the live state is the previous solve's.
  current = false;
  last_result = result;
  cold_current = true;
  lpRouteTallyEvent(cls, LpRouteEvent::kOffered);
  lpRouteTallyEvent(cls, LpRouteEvent::kAnswered);
  lpRouteTallySeconds(cls, result.seconds, 0);
  return true;
}

void BeersLpBackend::BeersLpRoute::afterNative(const Attempt& attempt,
                                               const LpSolveResult& result,
                                               double seconds,
                                               double native_ticks) {
  // The standard solve started from the carried basis (or replaced it).
  carried = false;
  stats.fallback_seconds += seconds;
  // Native iterations only (result.simplex_iterations includes the engine's
  // declined pivots).
  if (result.simplex_iterations > attempt.attempted) {
    native_tick_sum += native_ticks;
    native_iteration_sum +=
        double(result.simplex_iterations - attempt.attempted);
  }
  // A native solve may change bounds in place (crossed-bound repair): no
  // engine state stays relative to the edit log across it.
  if (ws) clearEditLog();
  if (attempt.shape && stats.attempts > 0)
    ++stats.decline_native[int(result.status)];
  if (attempt.declined && unproven_decline) {
    ++stats.unproven_native[int(result.status)];
    if (attempt.probe) ++stats.unproven_probe;
  }
  // A heuristic class also books the standard solves of the requests its
  // route did not take, so its row shows every solve of the heuristic.
  if (attempt.declined || attempt.aux) {
    const LpRouteClass route_class = routeClass(attempt);
    lpRouteTallyIterations(
        route_class, 0, 0,
        std::max<LpCount>(0, result.simplex_iterations - attempt.attempted));
    lpRouteTallySeconds(route_class, 0, seconds);
  }
  if (attempt.mip) stats.mip_native_seconds += seconds;
  if (attempt.dive) stats.dive_native_seconds += seconds;
  if (attempt.declined) {
    stats.decline_native_seconds += seconds;
    stats.decline_native_iterations +=
        result.simplex_iterations - attempt.attempted;
    post_decline = true;
    decline_optimal = result.status == LpStatus::kOptimal;
  }
}

bool BeersLpBackend::BeersLpRoute::restore(const LpBasis& basis) {
  if (!(enabled && ws && basis.valid &&
        basis.col_status.size() == size_t(b.numCols()) &&
        basis.row_status.size() == size_t(b.numRows())))
    return false;
  // Tag -> checkpoint, then the status hash, else a cold start.
  // A restore far back (an old checkpoint, or a cold start) is the tree
  // reinstalling a plunge start; the next record starts the next plunge.
  store.setPlungeNext(false);
  const bool tagged =
      b.ownsPayload(basis.payload_backend) &&
      basis.payload_tags[0] <= -2 &&
      basis.payload_tags[1] == static_cast<int64_t>(ws->ds.generation());
  const uint64_t serial =
      tagged ? static_cast<uint64_t>(-2 - basis.payload_tags[0]) : 0;
  if (tagged && live && live->engine()->serial() == serial) {
    invalidateResult();
    ++stats.hit_self;
    return true;
  }
  std::shared_ptr<BeersLpNodeState> hit;
  if (tagged && store.restoreBySerial(serial, hit)) {
    live = std::move(hit);
    invalidateResult();
    live->engine()->invalidateExports();
    ++stats.hit_tag;
    ++stats.cache_hits;
    return true;
  }
  if (live && live->sameBasis(basis)) {
    invalidateResult();
    ++stats.hit_same;
    return true;
  }
  if (store.restoreByBasis(lpBasisStatusHash(basis), basis, hit)) {
    live = std::move(hit);
    invalidateResult();
    live->engine()->invalidateExports();
    ++stats.hit_hash;
    ++stats.cache_hits;
    return true;
  }
  // Miss: install with a cold start at the next solve.  The native basis
  // follows on abandon (which syncs from the engine's statuses).
  live = std::make_shared<BeersLpNodeState>(
      std::unique_ptr<beers::lp::Engine>(new beers::lp::Engine(ws, basis)));
  store.setPlungeNext(true);
  invalidateResult();
  ++stats.cold_restores;
  lpRouteTallyState(LpRouteStateEvent::kColdRestore);
  ++stats.cache_misses;
  return true;
}
