/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/PinlpRoute.cpp
 * @brief The composite's node-engine route (PinlpRoute.h): the
 * engine states, the edit log, engine solves and seeds, the effort charge
 * and row events on the loaded workspace.
 */
#include "lp_iface/PinlpRoute.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>

#include "bilevel/data/env_flag.hpp"
#include "lp_iface/LpRouteTally.h"

const PinAdapterConfig& PinAdapterConfig::get() {
  static const PinAdapterConfig config = [] {
    using highs::bilevel::util::hbs_env_on;
    PinAdapterConfig c;
    c.node_lp = hbs_env_on("HBS_PIN_NODE_LP", true);
    c.cleanup = hbs_env_on("HBS_PIN_CLEANUP", true);
    c.report = std::getenv("HBS_PIN_NODE_LP_REPORT") != nullptr;
    if (const char* e = std::getenv("HBS_PIN_CLEANUP_CAP"))
      c.lane.cap_mult = std::atof(e);
    if (const char* e = std::getenv("HBS_PIN_CLEANUP_CAP_MIN"))
      c.lane.cap_min = std::atof(e);
    if (const char* e = std::getenv("HBS_PIN_CLEANUP_PERTURB_ROWS"))
      c.lane.perturb_rows = std::atoi(e);
    if (const char* e = std::getenv("HBS_PIN_CACHE_ENTRIES"))
      c.cache_entries = std::max<size_t>(1, size_t(std::atoll(e)));
    if (const char* e = std::getenv("HBS_PIN_CACHE_MB"))
      c.cache_bytes = size_t(std::max(1.0, std::atof(e)) * 1048576.0);
    return c;
  }();
  return config;
}

void PinlpBackend::PinRoute::parentStart() {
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
  const std::shared_ptr<PinNodeState> parentState = store.takeParent(parent);
  pinlp::PinEngine* e0 = live->engine();
  if (!ws || (e0->kind() != pinlp::PinEngine::kPending &&
              live->logEpoch() == log_epoch && !dirty.overflow()))
    return;
  const LpSolverInterface& lp = standard();
  if (int(lp.numCols()) != ws->ds.numCol() ||
      int(lp.numRows()) != ws->ds.numRow())
    return;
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

void PinlpBackend::PinRoute::switchStart(
    const std::shared_ptr<PinNodeState>& state) {
  // As a tag hit of setBasis: the next record starts a plunge when the state
  // is far back (or held outside the cache).
  live = state;
  invalidateResult();
  live->engine()->invalidateExports();
  store.switchTo(state);
}

void PinlpBackend::PinRoute::makeUnique() {
  if (!live) return;
  // Copy before mutate: a shared or snapshot engine is replaced
  // by a live engine with its state; a live source that is still
  // referenced keeps a snapshot copy, a snapshot source is activated.
  pinlp::PinEngine* engine = live->engine();
  if (live.unique() && engine->kind() != pinlp::PinEngine::kSnapshot) return;
  const auto start = std::chrono::steady_clock::now();
  // The source's epoch before the derivation detaches it; the derived
  // state has the source's bounds.
  const uint64_t epoch = live->logEpoch();
  std::unique_ptr<pinlp::PinEngine> next(
      new pinlp::PinEngine(engine->workspace(), *engine));
  live = std::make_shared<PinNodeState>(std::move(next));
  live->setLogEpoch(epoch);
  ++stats.derives;
  stats.derive_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
}

bool PinlpBackend::PinRoute::startSerial(const LpStartTag& tag,
                                           uint64_t& serial) {
  if (!enabled || mip_lp || !ws || !b.ownsPayload(tag.backend) ||
      tag.tags[0] > -2 ||
      tag.tags[1] != static_cast<int64_t>(ws->ds.generation()))
    return false;
  serial = static_cast<uint64_t>(-2 - tag.tags[0]);
  store.syncGeneration(ws->ds.generation());
  return true;
}

void PinlpBackend::PinRoute::abandon() {
  if (!live) return;
  const auto start = std::chrono::steady_clock::now();
  LpBasis basis;
  live->getBasis(basis, b.payloadKind());
  LpBasis native_basis;
  standard().getBasis(native_basis);
  // A prepared-but-unmodified tableau must not invalidate a native invert
  // or alter its warm-start trajectory merely because a caller reconfigures.
  if (!live->sameBasis(native_basis)) {
    // The engine tag rides on under the standard backend's payload kind.
    basis.payload_backend = standard().kind();
    b.rememberHanded(basis);
    standard().setBasis(basis);
  }
  live.reset();
  current = false;
  stats.synchronize_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
}

void PinlpBackend::PinRoute::accumulateWorkspace() {
  if (!ws) return;
  PinNodeStats& t = stats;
  const pinlp::PinWorkspace& w = *ws;
  t.snapshots += w.snapshots;
  t.activations += w.activations;
  t.activation_failures += w.activationFailures;
  t.snapshot_seconds += w.snapshotSeconds;
  t.activation_seconds += w.activationSeconds;
  t.snapshot_mb += w.snapshotBytes / 1048576.0;
  t.shared_snapshots += w.sharedSnapshots;
  t.shared_mb += w.sharedBytes / 1048576.0;
  const pinlp::Counters& c = w.ds.counters();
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
  t.strict_failed += c.absoluteClaims;
  t.absolute_refused += c.absoluteRefused;
  t.weight_seeds += c.weightSeeds;
  t.row_active_deletes += c.activeDeletes;
  t.row_block_refactors += c.blockRefactors;
  t.row_reconciles += c.reconciles;
  t.row_reconcile_appends += c.reconcileAppends;
  t.row_reconcile_drops += c.reconcileDrops;
  t.row_reconcile_active += c.reconcileActive;
  {
    const pinlp::BasisFactor::LayoutStats& ls = w.ds.factor().layoutStats();
    t.row_layout_columns += ls.columnSolves;
    t.row_layout_rows += ls.rowSolves;
    t.row_layout_block_entries += ls.blockEntries;
    t.row_layout_builds += ls.builds;
    t.row_compaction_refactors += c.compactionRefactors;
  }
  for (int k = 0; k < pinlp::kKernelCycleCount; ++k) t.cycles[k] += double(c.cycles[k]);
  for (int k = 0; k < pinlp::kRefactorReasonCount; ++k)
    t.refactor_reasons[k] += c.refactorReasons[k];
  for (int k = 0; k < pinlp::kExtraCycleCount; ++k) t.extra_cycles[k] += double(c.extraCycles[k]);
  for (int k = 0; k < pinlp::kPassCycleCount; ++k) t.pass_cycles[k] += double(c.passCycles[k]);
  {
    const pinlp::BasisFactor::RefactorProfile& rp =
        w.ds.factor().refactorProfile();
    for (int k = 0; k < 4; ++k) t.rprof_cycles[k] += double(rp.cycles[k]);
    t.rprof_calls += rp.calls;
    const pinlp::MinorWorkspace::BuildProfile& mp =
        w.ds.factor().minorProfile();
    const double v[10] = {double(mp.builds),      double(mp.dim),
                          double(mp.inputNnz),    double(mp.fill),
                          double(mp.singletons),  double(mp.markowitz),
                          double(mp.densePivots), double(mp.denseBuilds),
                          double(mp.denseArea),   double(mp.schurUpdates)};
    for (int k = 0; k < 10; ++k) t.minor[k] += v[k];
    const pinlp::BasisFactor::SleepStats& ss = w.ds.factor().sleepStats();
    t.epoch_wakes += ss.wakes;
    t.wake_gcycles += double(ss.wakeCycles) / 1e9;
  }
}

void PinlpBackend::PinRoute::drop() {
  if (ws) lpRouteTallyState(LpRouteStateEvent::kDrop);
  noteStructuralDrop(&PinNodeStats::drops_all);
  abandon();
  saved.reset();
  store.clear();
  accumulateWorkspace();
  ws.reset();
  store.resetRetained();
  ws_refused = false;
  clearEditLog();
}

void PinlpBackend::PinRoute::noteEdits(bool cols, LpIndex num,
                                         const LpIndex* set) {
  if (!enabled || !ws) return;
  dirty.note(cols ? 0 : 1, num, set, cols ? b.numCols() : b.numRows(),
             size_t(b.numCols() + b.numRows()));
}

void PinlpBackend::PinRoute::noteEditRange(bool cols, LpIndex from,
                                             LpIndex to) {
  if (!enabled || !ws) return;
  dirty.noteRange(cols ? 0 : 1, from, to, cols ? b.numCols() : b.numRows(),
                  size_t(b.numCols() + b.numRows()));
}

void PinlpBackend::PinRoute::clearEditLog(bool keepHistory) {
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

void PinlpBackend::PinRoute::buildEdits(bool incremental) {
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

bool PinlpBackend::PinRoute::buildEditsSince(uint64_t epoch) {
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

bool PinlpBackend::PinRoute::workspace() {
  if (ws) return true;
  if (ws_refused) return false;
  const auto start = std::chrono::steady_clock::now();
  const LpSolverInterface& lp = standard();
  const int64_t num_col = lp.numCols(), num_row = lp.numRows();
  if (num_col <= 0 || num_row <= 0 ||
      lp.objectiveSense() == LpSense::kMaximize ||
      num_col + num_row >= (1 << 30)) {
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
  std::shared_ptr<pinlp::PinWorkspace> fresh =
      std::make_shared<pinlp::PinWorkspace>();
  fresh->ds.tolerances().primal = defaults.primal_feasibility_tolerance;
  fresh->ds.tolerances().dual = defaults.dual_feasibility_tolerance;
  // One copy of the standard model per workspace build (the engine keeps
  // its own matrix); solves read bounds through the views.
  LpModel model;
  lp.getModel(model);
  if (!fresh->ds.load(model)) {
    ws_refused = true;
    ++stats.load_refusals;
    return false;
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
  ws = std::move(fresh);
  work.seen = 0;
  clearEditLog();
  ++stats.loads;
  lpRouteTallyState(LpRouteStateEvent::kWorkspaceLoad);
  stats.load_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  return true;
}

void PinlpBackend::PinRoute::fillResult(const pinlp::PinResult& res,
                                          LpSolveResult& result) const {
  const pinlp::PinEngine& engine = *live->engine();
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
    case pinlp::PinStatus::kOptimal:
      result.status = LpStatus::kOptimal;
      result.native_status = standard().nativeStatusCode(LpStatus::kOptimal);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.max_primal_infeasibility = engine.maxPrimalInfeasibility();
      break;
    case pinlp::PinStatus::kCutoff:
      result.status = LpStatus::kObjectiveCutoff;
      result.native_status =
          standard().nativeStatusCode(LpStatus::kObjectiveCutoff);
      break;
    case pinlp::PinStatus::kInfeasible:
      result.status = LpStatus::kInfeasible;
      result.native_status = standard().nativeStatusCode(LpStatus::kInfeasible);
      result.primal_status = LpSolutionStatus::kInfeasible;
      break;
    case pinlp::PinStatus::kIterationLimit:
      result.status = LpStatus::kIterationLimit;
      result.native_status =
          standard().nativeStatusCode(LpStatus::kIterationLimit);
      break;
    case pinlp::PinStatus::kTimeLimit:
      result.status = LpStatus::kTimeLimit;
      result.native_status = standard().nativeStatusCode(LpStatus::kTimeLimit);
      break;
    default:
      result.status = LpStatus::kError;
      result.native_status = -1;
      break;
  }
  if (res.status != pinlp::PinStatus::kOptimal)
    result.max_dual_infeasibility = kLpInf;
  // The engine's objective is the node's dual bound only when it says so
  // (Cutoff: verified L(y); limits: L(y) with original costs when finite).
  if (!res.objectiveIsBound) result.objective = -kLpInf;
}

bool PinlpBackend::PinRoute::solve(
    const LpSolveRequest& request, LpCount iteration_limit,
    std::chrono::steady_clock::time_point whole_start, LpSolveResult& result,
    LpCount& attempted) {
  if (!post_decline)
    return solveOnce(request, iteration_limit, whole_start, result, attempted);
  // The first engine solve after a decline: what it costs to get going again.
  post_decline = false;
  const bool cold =
      !live || live->engine()->kind() == pinlp::PinEngine::kPending;
  const int64_t refactors = ws ? ws->ds.counters().activationRefactors : 0;
  const auto start = std::chrono::steady_clock::now();
  const bool ok =
      solveOnce(request, iteration_limit, whole_start, result, attempted);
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

bool PinlpBackend::PinRoute::solveOnce(
    const LpSolveRequest& request, LpCount iteration_limit,
    std::chrono::steady_clock::time_point whole_start, LpSolveResult& result,
    LpCount& attempted) {
  if (!live) {
    // No engine (first node, or after a decline / foreign native solve):
    // cold start from the native basis.
    if (!workspace() || !standard().basisValid()) return false;
    LpBasis basis;
    standard().getBasis(basis);
    live = std::make_shared<PinNodeState>(
        std::unique_ptr<pinlp::PinEngine>(new pinlp::PinEngine(ws, basis)));
    ++stats.native_starts;
    lpRouteTallyState(LpRouteStateEvent::kColdStart);
  }
  if (!(request.hints & kLpHintComplProbe)) parentStart();
  makeUnique();
  pinlp::PinEngine& engine = *live->engine();
  const bool cold = engine.kind() == pinlp::PinEngine::kPending;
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
  pinlp::PinRequest pin_request;
  pin_request.cutoff = request.objective_cutoff;
  pin_request.iterationLimit = iteration_limit;
  pin_request.timeLimit =
      request.time_limit < kLpInf
          ? std::max(0.0,
                     request.time_limit -
                         std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - whole_start)
                             .count())
          : kLpInf;
  pin_request.interrupt = request.interrupt;
  const auto start = std::chrono::steady_clock::now();
  pinlp::PinResult res = engine.solve(edits, pin_request);
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  clearEditLog(true);
  live->setLogEpoch(log_epoch);
  chargeEffort(res.iterations);
  ++stats.status[int(res.status)];
  if (cold)
    ++stats.cold;
  else
    ++stats.warm;
  if (res.zeroPivot) ++stats.zero_pivot;
  // Unbounded (primal phase 2 of a cost-edit solve) and any other status
  // the node route does not map go to the native solver, not to kError
  // (unreachable today: the node lane has no cost edits).
  if (res.status == pinlp::PinStatus::kUnbounded ||
      res.status == pinlp::PinStatus::kNotSolved) {
    res.status = pinlp::PinStatus::kUnreliable;
    res.reason = pinlp::PinDecline::kUnprovenUnbounded;
  }
  if (res.status == pinlp::PinStatus::kUnreliable) {
    ++stats.unreliable[int(res.reason)];
    unproven_decline = res.reason == pinlp::PinDecline::kUnprovenInfeasible;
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
  ++stats.accepted;
  ++stats.accepted_pivots[res.iterations == 0    ? 0
                          : res.iterations == 1  ? 1
                          : res.iterations <= 4  ? 2
                          : res.iterations <= 16 ? 3
                                                 : 4];
  fillResult(res, result);
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - whole_start)
                       .count();
  current = true;
  last_result = result;
  return true;
}

void PinlpBackend::PinRoute::chargeEffort(LpCount iterations) {
  // The engine's own iteration solve work since the last charge
  // (work units of BasisFactor::iterationWork, calibrated to native
  // synthetic ticks).
  double ticks = work.charge(ws ? ws->ds.factor().iterationWork() : work.seen);
  // Cap at kPinTickCap x the running native ticks-per-iteration mean (seed
  // and native fallback solves on this backend) once kPinTickCapMinIterations
  // native iterations were sampled; no estimate, no cap.  No floor (dropped
  // 2026-11-15).
  charge_uncapped += ticks;
  if (native_iteration_sum > 0 &&
      native_iteration_sum >= kPinTickCapMinIterations) {
    const double unit =
        (native_tick_sum / native_iteration_sum) * double(iterations + 1);
    ticks = std::min(ticks, kPinTickCap * unit);
  }
  // Wall calibration (kPinTickScale): every tick budget sees the
  // wall it was tuned for on native.
  ticks *= kPinTickScale;
  standard().addExternalEffort(ticks);
  stats.ticks += ticks;
}

void PinlpBackend::PinRoute::seed(const LpSolveResult& native, double seconds,
                                    const std::atomic<bool>* interrupt) {
  if (live || !standard().basisValid() || !workspace()) return;
  const auto start = std::chrono::steady_clock::now();
  LpBasis basis;
  standard().getBasis(basis);
  live = std::make_shared<PinNodeState>(
      std::unique_ptr<pinlp::PinEngine>(new pinlp::PinEngine(ws, basis)));
  buildEdits(false);
  pinlp::PinRequest pin_request;
  pin_request.timeLimit = seconds;
  pin_request.interrupt = interrupt;
  const pinlp::PinResult res = live->engine()->solve(edits, pin_request);
  clearEditLog(true);
  live->setLogEpoch(log_epoch);
  chargeEffort(res.iterations);
  stats.seed_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  const double tolerance = 1e-6 * std::max(1.0, std::fabs(native.objective));
  if (res.status != pinlp::PinStatus::kOptimal ||
      !(std::fabs(res.objective - native.objective) <= tolerance)) {
    ++stats.seed_failures;
    lpRouteTallyState(LpRouteStateEvent::kSeedFailure);
    live.reset();
    return;
  }
  ++stats.seeds;
  lpRouteTallyState(LpRouteStateEvent::kSeed);
  current = true;
  last_result = native;
  last_result.objective = res.objective;
  last_result.max_primal_infeasibility =
      live->engine()->maxPrimalInfeasibility();
  last_result.max_dual_infeasibility = live->engine()->maxDualInfeasibility();
}

bool PinlpBackend::PinRoute::synchronizeForRawAccess() {
  const bool solved = live && current;
  abandon();
  // Native factors and scalar statuses must be truthful on the raw escape
  // hatch too: this uncommon path pays for a native warm solve, which the
  // standard backend runs when it is told so (onDelegateEvent).
  if (solved) b.native_pin_iterations_ = 0;
  return solved;
}

bool PinlpBackend::PinRoute::rowEventReady() const {
  return enabled && ws && ws->ds.loaded() && ws->ds.numRow() == b.numRows() &&
         ws->ds.numCol() == b.numCols();
}

void PinlpBackend::PinRoute::prepareRowEvent() {
  invalidateResult();
  if (live && live->engine()->kind() == pinlp::PinEngine::kPending) abandon();
  // The cleanup lane runs on its own model (dropped as before).
  b.clean_->drop();
}

bool PinlpBackend::PinRoute::appendRows(LpIndex num, const double* lower,
                                          const double* upper, LpIndex num_nz,
                                          const LpIndex* start,
                                          const LpIndex* index,
                                          const double* value) {
  pinlp::DualSimplex& ds = ws->ds;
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

bool PinlpBackend::PinRoute::deleteRows(const std::vector<uint8_t>& del) {
  pinlp::DualSimplex& ds = ws->ds;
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

bool PinlpBackend::PinRoute::seedProbe(bool mip_workspace) {
  if (!enabled || standard().nativeSolveRequired()) return false;
  if (live) return current;
  if (b.lastResult().status != LpStatus::kOptimal) return false;
  if (mip_workspace && !mip_lp) {
    mip_lp = true;
    if (ws) drop();
  }
  seed(b.lastResult(), kLpInf, nullptr);
  return live && current;
}

bool PinlpBackend::PinRoute::trySolve(
    const LpSolveRequest& request, LpCount iteration_limit,
    std::chrono::steady_clock::time_point whole_start, LpSolveResult& result,
    Attempt& attempt) {
  attempt.shape =
      enabled &&
      (request.hints & (kLpHintBilevelPairTree | kLpHintComplProbe)) &&
      request.start == LpStart::kWarm && !standard().nativeSolveRequired() &&
      standard().resolvedMethod(request.method) == LpMethod::kDualSimplex &&
      request.presolve != LpToggle::kOn &&
      request.work_limit == kLpInf && request.work_deadline == kLpInf &&
      iteration_limit > 0 &&
      (request.time_limit < kLpInf ||
       standard().solveDefaults().time_limit == kLpInf) &&
      request.time_limit > 0 &&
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
  const LpRouteClass route_class =
      attempt.probe ? LpRouteClass::kProbe : LpRouteClass::kTree;
  if (enabled && (request.hints & (kLpHintBilevelPairTree | kLpHintComplProbe))) {
    lpRouteTallyEvent(route_class, LpRouteEvent::kOffered);
    if (!attempt.shape)
      lpRouteTallyEvent(route_class,
                        request.work_limit < kLpInf ||
                                request.work_deadline < kLpInf
                            ? LpRouteEvent::kClamped
                            : LpRouteEvent::kUnshaped);
  }
  if (mip_workspace) {
    // The routing of a backend does not change (a relaxation is either a
    // pair model or not); a workspace built before the first such request
    // is rebuilt with the MIP workspace settings.
    if (!mip_lp) {
      mip_lp = true;
      if (ws) drop();
    }
  }
  if (attempt.shape) {
    ++stats.attempts;
    if (iteration_limit < kLpCountInf) ++stats.finite_iteration_attempts;
    const int64_t native_starts_before = stats.native_starts;
    unproven_decline = false;
    const auto engine_start = std::chrono::steady_clock::now();
    const bool ok =
        solve(request, iteration_limit, whole_start, result, attempt.attempted);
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

void PinlpBackend::PinRoute::afterNative(
    const Attempt& attempt, const LpSolveRequest& request,
    const LpSolveResult& result, double seconds, double native_ticks,
    std::chrono::steady_clock::time_point whole_start) {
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
  if (attempt.declined) {
    const LpRouteClass route_class =
        attempt.probe ? LpRouteClass::kProbe : LpRouteClass::kTree;
    lpRouteTallyIterations(
        route_class, 0, 0,
        std::max<LpCount>(0, result.simplex_iterations - attempt.attempted));
    lpRouteTallySeconds(route_class, 0, seconds);
  }
  if (attempt.declined) {
    stats.decline_native_seconds += seconds;
    stats.decline_native_iterations +=
        result.simplex_iterations - attempt.attempted;
    post_decline = true;
  }
  if (attempt.shape && result.status == LpStatus::kOptimal)
    seed(result,
         std::max(0.0, request.time_limit -
                           std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - whole_start)
                               .count()),
         request.interrupt);
}

bool PinlpBackend::PinRoute::restore(const LpBasis& basis) {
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
  std::shared_ptr<PinNodeState> hit;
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
  live = std::make_shared<PinNodeState>(
      std::unique_ptr<pinlp::PinEngine>(new pinlp::PinEngine(ws, basis)));
  store.setPlungeNext(true);
  invalidateResult();
  ++stats.cold_restores;
  lpRouteTallyState(LpRouteStateEvent::kColdRestore);
  ++stats.cache_misses;
  return true;
}
