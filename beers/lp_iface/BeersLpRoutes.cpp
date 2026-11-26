/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/BeersLpRoutes.cpp
 * @brief The engine's routes of one LP (BeersLpRoutes.h): the three-lane
 * solve (cleanup lane, node route, the host's own solve), and the
 * engine-state side of every query and edit.
 */
#include "beers/lp_iface/BeersLpRoutes.h"

#include <algorithm>
#include <chrono>

#include "beers/lp_iface/BeersLpCleanupLane.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/BeersLpRoutesTestHook.h"
#include "beers/lp_iface/LpRouteTally.h"

// Named, not anonymous: the library is built as a unity build.
namespace lp_iface_beers_routes {

BeersLpRoutesTestHook routes_test_hook = nullptr;


void prepareDense(LpIndex dim, LpSparseVector& v) {
  if (v.dim != dim || static_cast<LpIndex>(v.array.size()) != dim)
    v.setup(dim);
  else
    v.clear();
}

}  // namespace lp_iface_beers_routes

// ---- Lifecycle ------------------------------------------------------------------

BeersLpRoutes::BeersLpRoutes(BeersLpRouteHost& host) : host_(host) {
  const BeersLpAdapterConfig& env = BeersLpAdapterConfig::get();
  route_.reset(new BeersLpRoute(*this));
  route_->enabled = true;
  clean_.reset(new BeersLpCleanupLane(host_, host_));
  clean_->setEnabled(route_->enabled);
  route_->report = env.report;
  route_->store.configure(env.cache_bytes);
}

BeersLpRoutes::~BeersLpRoutes() {
  // Owners that did not report explicitly report at destruction.
  reportRoutes();
  route_.reset();
  clean_.reset();
}

bool BeersLpRoutes::ownsPayload(BeersLpSource kind) const {
  return kind == BeersLpSource::kBeersLp || kind == host_.kind();
}

void BeersLpRoutes::rememberHanded(const LpBasis& basis) {
  if (!basis.valid || basis.payload_tags[0] > -2 ||
      !ownsPayload(basis.payload_source)) {
    handed_.valid = false;
    return;
  }
  // The scratch keeps its capacity; only statuses and tags are kept.
  handed_.valid = true;
  handed_.col_status = basis.col_status;
  handed_.row_status = basis.row_status;
  handed_.payload_tags[0] = basis.payload_tags[0];
  handed_.payload_tags[1] = basis.payload_tags[1];
}

void BeersLpRoutes::restampHanded(LpBasis& basis) const {
  if (!handed_.valid || !basis.valid ||
      basis.payload_source != BeersLpSource::kNone ||
      basis.col_status != handed_.col_status ||
      basis.row_status != handed_.row_status)
    return;
  basis.payload_source = host_.kind();
  basis.payload_values.clear();
  basis.payload_tags[0] = handed_.payload_tags[0];
  basis.payload_tags[1] = handed_.payload_tags[1];
}

const LpBasis& BeersLpRoutes::forHost(const LpBasis& basis) {
  if (basis.payload_source != BeersLpSource::kBeersLp) return basis;
  // An engine tag rides on to the host's store under its payload kind (the
  // tree's stored bases bring it back).  The scratch keeps its capacity.
  forward_scratch_ = basis;
  forward_scratch_.payload_source = host_.kind();
  return forward_scratch_;
}

const LpBasis& BeersLpRoutes::engineBasisForHost(const LpBasis& basis) {
  const LpIndex num_col = host_.numCols();
  const LpIndex num_row = host_.numRows();
  if (basis.exact || !basis.valid ||
      basis.col_status.size() != size_t(num_col) ||
      basis.row_status.size() != size_t(num_row))
    return forHost(basis);
  // The scratch keeps its capacity.
  forward_scratch_ = basis;
  if (forward_scratch_.payload_source == BeersLpSource::kBeersLp)
    forward_scratch_.payload_source = host_.kind();
  LpIndex basic = 0;
  for (LpBasisStatus& status : forward_scratch_.col_status)
    if (status == LpBasisStatus::kBasic && ++basic > num_row)
      status = LpBasisStatus::kNonbasic;
  for (LpBasisStatus& status : forward_scratch_.row_status)
    if (status == LpBasisStatus::kBasic && ++basic > num_row)
      status = LpBasisStatus::kNonbasic;
  for (LpBasisStatus& status : forward_scratch_.row_status) {
    if (basic >= num_row) break;
    if (status != LpBasisStatus::kBasic) {
      status = LpBasisStatus::kBasic;
      ++basic;
    }
  }
  forward_scratch_.exact = true;
  return forward_scratch_;
}

// ---- Switches -------------------------------------------------------------------

void BeersLpRoutes::enableNodeLp(bool on) {
  dropEngineState();
  route_->enabled = on;
  if (!on) clean_->setEnabled(false);
}

bool BeersLpRoutes::nodeLpEnabled() const { return route_->enabled; }

void BeersLpRoutes::enableCleanup(bool on) {
  applyPendingDrop();
  clean_->drop();
  clean_->setEnabled(on);
}

bool BeersLpRoutes::cleanupEnabled() const { return clean_->enabled(); }

void BeersLpRoutes::setAuxiliaryClass(LpRouteClass cls) {
  if (lpRouteHeuristicClass(cls)) route_->aux_class = cls;
}

LpRouteClass BeersLpRoutes::auxiliaryClass() const { return route_->aux_class; }

void BeersLpRoutes::setReportLevel(int level) { route_->report_level = level; }

int BeersLpRoutes::reportLevel() const { return route_->report_level; }

bool BeersLpRoutes::routesHints(uint32_t hints) const {
  // The engine takes pair-tree, integer-tree, root, probe and
  // heuristic-search solves, the cleanup lane the cleanup and face LPs.
  const uint32_t node = kLpHintBilevelPairTree | kLpHintComplProbe |
                        kLpHintBilevelRoot | kLpHintMipTree | kLpHintDive |
                        kLpHintColdStart | kLpHintAuxiliary;
  if ((hints & node) && !route_->enabled) return false;
  if ((hints & kLpHintBilevelCleanup) && !clean_->enabled()) return false;
  return (hints & (node | kLpHintBilevelCleanup)) != 0;
}

void BeersLpRoutes::copySwitchesTo(BeersLpRoutes& copy) {
  // The copy takes these switches, never the engine state; it joins the
  // engine's table slot of this LP.
  copy.route_->enabled = route_->enabled;
  copy.clean_->setEnabled(clean_->enabled());
  copy.route_->report_level = route_->report_level;
  copy.route_->aux_class = route_->aux_class;
  route_->shareTableWith(*copy.route_);
}

bool BeersLpRoutes::ownsState() const {
  return (clean_->current() && clean_->hasState()) || route_->live != nullptr;
}

// ---- Settings and drops ---------------------------------------------------------

void BeersLpRoutes::noteTolerances(double primal_old, double primal_new,
                                   double dual_old, double dual_new) {
  // A changed dual tolerance invalidates packed arithmetic, including any
  // saved numerical snapshot: the engines are to be dropped.  A changed
  // primal tolerance alone keeps the node route's workspace, its
  // checkpoints and kept starts; the route's next solve applies the new
  // tolerance to the workspace in place (BeersLpRoute::solveOnce).  The
  // cleanup lane loads its own tolerances and is to be dropped on either
  // change.  No drop happens here: the answer of the last solve stays the
  // one the caller reads (a caller that tightens a tolerance for one solve
  // restores it before it reads the answer).  The drop is applied before
  // the next solve, edit, basis change or checkpoint call
  // (applyPendingDrop).
  const bool primal_changed = primal_new >= 0 && primal_new != primal_old;
  const bool dual_changed = dual_new >= 0 && dual_new != dual_old;
  if (dual_changed) {
    pending_drop_ = PendingDrop::kEngines;
  } else if (primal_changed) {
    if (pending_drop_ == PendingDrop::kNone)
      pending_drop_ = PendingDrop::kCleanupLane;
    route_->primal_tolerance_moved = true;
  }
}

void BeersLpRoutes::dropEngineState() {
  pending_drop_ = PendingDrop::kNone;
  route_->drop();
  clean_->drop();
  handed_.valid = false;
}

void BeersLpRoutes::applyPendingDrop() {
  if (pending_drop_ == PendingDrop::kEngines)
    dropEngineState();
  else if (pending_drop_ == PendingDrop::kCleanupLane)
    clean_->drop();
  pending_drop_ = PendingDrop::kNone;
}

// ---- Edits ----------------------------------------------------------------------
// The routes note every edit (bound edits: the edit log; costs: both
// routes keep their states and hand the current costs to the next solve;
// rows: the node route follows in place; columns and coefficients: the
// node route carries its basis across a reload; the cleanup lane drops on
// every structural edit).

void BeersLpRoutes::noteCostEdits(LpIndex num, const LpIndex* cols) {
  applyPendingDrop();
  route_->noteCostEdits();
  clean_->noteEdits(2, num, cols);
}

void BeersLpRoutes::noteCostEditRange(LpIndex from, LpIndex to) {
  applyPendingDrop();
  route_->noteCostEdits();
  clean_->noteEditRange(2, from, to);
}

void BeersLpRoutes::noteBoundEdits(bool cols, LpIndex num, const LpIndex* set) {
  applyPendingDrop();
  route_->invalidateResult();
  route_->noteEdits(cols, num, set);
  clean_->noteEdits(cols ? 0 : 1, num, set);
}

void BeersLpRoutes::noteBoundEditRange(bool cols, LpIndex from, LpIndex to) {
  applyPendingDrop();
  route_->invalidateResult();
  route_->noteEditRange(cols, from, to);
  clean_->noteEditRange(cols ? 0 : 1, from, to);
}

bool BeersLpRoutes::beforeCoefficient(bool in_range, LpIndex num_row,
                                      LpIndex num_col, LpIndex col,
                                      LpBasis& carried) {
  applyPendingDrop();
  BeforeScope before(*this, num_row, num_col);
  // A loaded engine workspace carries its basis across the change (the
  // next engine solve refactors from it on the edited matrix).
  const bool engine = in_range && route_->carryBasis(carried);
  if (engine) {
    // A changed basic column may make the basis singular.
    if (carried.col_status[size_t(col)] == LpBasisStatus::kBasic)
      carried.exact = false;
    route_->releaseForColumnEvent();
  } else {
    dropEngineState();
  }
  return engine;
}

void BeersLpRoutes::afterCoefficient(bool engine, bool ok, LpBasis& carried) {
  if (engine && ok && route_->installCarried(carried))
    ++route_->stats.coef_events;
}

bool BeersLpRoutes::beforeRowAdd(bool valid, LpIndex num_row,
                                 LpIndex num_col) {
  applyPendingDrop();
  BeforeScope before(*this, num_row, num_col);
  // a loaded engine workspace takes the rows in place.
  const bool engine = valid && route_->rowEventReady(num_row, num_col);
  if (engine) {
    route_->prepareRowEvent();
  } else {
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_add);
    dropEngineState();
  }
  return engine;
}

void BeersLpRoutes::afterRowAdd(bool engine, bool ok, LpIndex num,
                                const double* lower, const double* upper,
                                LpIndex num_nz, const LpIndex* start,
                                const LpIndex* index, const double* value) {
  if (engine &&
      (!ok ||
       !route_->appendRows(num, lower, upper, num_nz, start, index, value))) {
    ++route_->stats.row_event_drops;
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_add);
    dropEngineState();
  }
}

bool BeersLpRoutes::beforeRowDelete(LpIndex num_row, LpIndex num_col,
                                    const std::vector<uint8_t>& del) {
  applyPendingDrop();
  BeforeScope before(*this, num_row, num_col);
  // a loaded engine workspace deletes the rows in place.
  const bool engine = route_->rowEventReady(num_row, num_col) &&
                      del.size() == size_t(num_row);
  if (engine) {
    route_->prepareRowEvent();
    route_->row_del = del;
  } else {
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_delete);
    dropEngineState();
  }
  return engine;
}

void BeersLpRoutes::afterRowDelete(bool engine, bool ok) {
  if (engine && (!ok || !route_->deleteRows(route_->row_del))) {
    ++route_->stats.row_event_drops;
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_delete);
    dropEngineState();
  }
}

bool BeersLpRoutes::beforeColAdd(bool valid, LpIndex num_row,
                                 LpIndex num_col, LpBasis& carried) {
  applyPendingDrop();
  BeforeScope before(*this, num_row, num_col);
  // A loaded engine workspace carries its basis across the add, the new
  // columns nonbasic at a bound.
  const bool engine = valid && route_->carryBasis(carried);
  if (engine)
    route_->releaseForColumnEvent();
  else
    dropEngineState();
  return engine;
}

void BeersLpRoutes::afterColAdd(bool engine, bool ok, LpBasis& carried,
                                LpIndex num, const double* lower,
                                const double* upper) {
  if (!engine || !ok) return;
  // At the finite lower bound, else at the finite upper bound, else a free
  // column at zero.
  for (LpIndex a = 0; a < num; ++a)
    carried.col_status.push_back(lower[a] > -kLpInfiniteBound
                                     ? LpBasisStatus::kLower
                                 : upper[a] < kLpInfiniteBound
                                     ? LpBasisStatus::kUpper
                                     : LpBasisStatus::kZero);
  if (route_->installCarried(carried)) {
    ++route_->stats.col_add_events;
    route_->stats.cols_appended += num;
  }
}

bool BeersLpRoutes::beforeColDelete(LpIndex num_row,
                                    const std::vector<uint8_t>& del,
                                    LpBasis& carried) {
  applyPendingDrop();
  BeforeScope before(*this, num_row, LpIndex(del.size()));
  // A loaded engine workspace carries its basis across the delete, with
  // the positions of deleted basic columns given to logicals.
  LpIndex deleted = 0;
  for (uint8_t d : del) deleted += d != 0;
  const bool engine = deleted > 0 && route_->carryBasisWithout(del, carried);
  if (engine)
    route_->releaseForColumnEvent();
  else
    dropEngineState();
  return engine;
}

void BeersLpRoutes::afterColDelete(bool engine, bool ok, LpBasis& carried,
                                   LpIndex deleted) {
  if (engine && ok && route_->installCarried(carried)) {
    ++route_->stats.col_delete_events;
    route_->stats.cols_deleted += deleted;
  }
}

// ---- Basis --------------------------------------------------------------------

bool BeersLpRoutes::holdsBasis() const {
  return (clean_->current() && clean_->hasState()) || route_->live != nullptr;
}

void BeersLpRoutes::getBasis(LpBasis& basis) const {
  if (clean_->current() && clean_->hasState()) {
    clean_->getBasis(basis);
    return;
  }
  route_->live->getBasis(basis, payloadKind());
  route_->store.remember();
}

void BeersLpRoutes::exportBasis(LpBasis& basis) const {
  if (clean_->current() && clean_->hasState()) {
    clean_->getBasis(basis);
    return;
  }
  route_->live->getBasis(basis, payloadKind());
}

bool BeersLpRoutes::heldBasisTag(BeersLpSource& kind, int64_t tags[2]) const {
  if (clean_->current() && clean_->hasState()) {
    LpBasis basis;
    clean_->getBasis(basis);
    kind = basis.payload_source;
    tags[0] = basis.payload_tags[0];
    tags[1] = basis.payload_tags[1];
    return true;
  }
  if (!route_->live) return false;
  const beers::lp::Engine* engine = route_->live->engine();
  kind = payloadKind();
  tags[0] = -2 - static_cast<int64_t>(engine->serial());
  tags[1] = static_cast<int64_t>(engine->generation());
  route_->store.remember();
  return true;
}

bool BeersLpRoutes::setBasis(const LpBasis& basis) {
  applyPendingDrop();
  clean_->markCold();
  clean_->setCurrent(false);
  route_->cold_current = false;
  if (route_->restore(basis)) return true;
  if (route_->live && route_->live->sameBasis(basis)) {
    route_->invalidateResult();
    return true;
  }
  // Outside the node route (no workspace, or another LP shape): the live
  // engine keeps its checkpoint before the host's basis replaces it.
  if (route_->enabled && basis.valid) route_->store.remember();
  route_->abandon();
  rememberHanded(basis);
  return false;
}

bool BeersLpRoutes::basisValid() const {
  return route_->live || host_.basisValid();
}

bool BeersLpRoutes::hasLive() const { return route_->live != nullptr; }

void BeersLpRoutes::abandonLive() {
  applyPendingDrop();
  route_->abandon();
}



bool BeersLpRoutes::liveHoldsBasis() const {
  return !(clean_->current() && clean_->hasState()) && route_->live != nullptr;
}

LpBasisStatus BeersLpRoutes::colBasisStatus(LpIndex col) const {
  return route_->live->colStatus(col);
}

LpBasisStatus BeersLpRoutes::rowBasisStatus(LpIndex row) const {
  return route_->live->rowStatus(row);
}

bool BeersLpRoutes::colIsBasic(LpIndex col) const {
  return route_->live->colIsBasic(col);
}

bool BeersLpRoutes::rowIsBasic(LpIndex row) const {
  return route_->live->rowIsBasic(row);
}

// ---- Solve ----------------------------------------------------------------------

double BeersLpRoutes::hostTimeLimit(const LpSolveRequest& request,
                                    const HostSolve& host_solve) {
  if (request.time_limit >= kLpInf) return request.time_limit;
  return std::max(0.0, request.time_limit -
                           std::chrono::duration<double>(
                               std::chrono::steady_clock::now() -
                               host_solve.whole_start)
                               .count());
}

BeersLpRoutes::Outcome BeersLpRoutes::solve(const LpSolveRequest& request,
                                            double native_work_stop,
                                            LpSolveResult& result,
                                            HostSolve& host_solve) {
  // Engine state a settings change made stale goes before any route sees
  // the request.
  applyPendingDrop();
  // The answer of this solve replaces the one the cleanup lane may hold
  // from an earlier solve, whichever route takes the request, and an
  // earlier unanswered outcome.
  clean_->setCurrent(false);
  route_->cold_current = false;
  unanswered_ = false;
  const auto whole_start = std::chrono::steady_clock::now();
  host_solve = HostSolve();
  host_solve.whole_start = whole_start;
  if (lp_iface_beers_routes::routes_test_hook)
    lp_iface_beers_routes::routes_test_hook();
  const LpCount configured_iteration_limit =
      host_.solveDefaults().iteration_limit;
  const LpCount effective_iteration_limit =
      request.iteration_limit < kLpCountInf ? request.iteration_limit
                                            : configured_iteration_limit;

  // ---- Cleanup lane ----
  const LpRouteClass clean_class = (request.hints & kLpHintFaceLp)
                                       ? LpRouteClass::kFace
                                       : LpRouteClass::kCleanup;
  if ((clean_->enabled() && (request.hints & kLpHintBilevelCleanup)) ||
      (route_->enabled &&
       (request.hints & (kLpHintBilevelPairTree | kLpHintComplProbe |
                         kLpHintMipTree | kLpHintColdStart |
                         kLpHintAuxiliary))))
    route_standard_.routeOffered();
  if (clean_->enabled() && (request.hints & kLpHintBilevelCleanup)) {
    ++clean_->stats().solves;
    lpRouteTallyEvent(clean_class, LpRouteEvent::kOffered);
    const LpMethod method = host_.resolvedMethod(request.method);
    const int64_t iterations_before = clean_->stats().iterations;
    double charged = 0;
    LpRouteRefusal rule = LpRouteRefusal::kObjectSolve;
    if (!clean_->shaped(request, effective_iteration_limit, method,
                        !host_.nativeSolveRequired(), rule)) {
      ++clean_->stats().not_shaped;
      lpRouteTallyEvent(clean_class, LpRouteEvent::kUnshaped);
      lpRouteTallyRefused(clean_class, rule);
      clean_->markCold();
    } else if (clean_->solve(request, native_work_stop,
                             effective_iteration_limit, method, result,
                             charged)) {
      if (charged != 0) host_.chargeEngine(charged);
      result.seconds = std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - whole_start)
                           .count();
      result.route = LpSolveRoute::kSpecialised;
      lpRouteTallyEvent(clean_class, LpRouteEvent::kAnswered);
      lpRouteTallyIterations(clean_class,
                             std::max<LpCount>(0, result.simplex_iterations),
                             0, 0);
      lpRouteTallySeconds(clean_class, result.seconds, 0);
      return Outcome::kAnswered;
    } else {
      // Declined: the engine's answer is that it has none (answerDeclined).
      // The lane restarts cold from the basis it reached (handed to the
      // host's basis store) at its next solve.
      if (charged != 0) host_.chargeEngine(charged);
      ++clean_->stats().unanswered;
      const LpCount pivots = clean_->stats().iterations - iterations_before;
      lpRouteTallyEvent(clean_class, LpRouteEvent::kDeclined);
      lpRouteTallyIterations(clean_class, 0, pivots, 0);
      lpRouteTallySeconds(clean_class,
                          std::chrono::duration<double>(
                              std::chrono::steady_clock::now() - whole_start)
                              .count(),
                          0);
      clean_->markCold();
      clean_->clearEditLog();
      answerDeclined(pivots, whole_start, result);
      return Outcome::kDeclined;
    }
  }

  // ---- Node route ----
  // It answers a shaped pair-tree / probe request, or leaves it to the
  // host's own solve.
  const bool probe_solve = (request.hints & kLpHintComplProbe) != 0;
  struct ProbeScope {
    BeersLpNodeStats* s;
    bool on;
    bool accepted;
    std::chrono::steady_clock::time_point t0;
    ~ProbeScope() {
      if (!on) return;
      const double w = std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - t0)
                           .count();
      if (accepted)
        s->probe_engine_seconds += w;
      else
        s->probe_native_seconds += w;
    }
  } probe_scope{&route_->stats, probe_solve, false, whole_start};
  BeersLpRoute::Attempt attempt;
  bool engine_answered = false;
  route_->step_max = 0;
  // A heuristic's auxiliary LP whose edits crossed a bound, or a first
  // solve without a basis of an LP with a crossed bound: infeasible by the
  // bound contract, answered without a solve.
  if (route_->enabled &&
      (request.hints & (kLpHintAuxiliary | kLpHintColdStart)) &&
      host_.nativeSolveRequired() &&
      route_->crossedBoundAnswer(
          whole_start,
          (request.hints & kLpHintAuxiliary) ? route_->aux_class
                                             : LpRouteClass::kCold,
          result))
    return Outcome::kAnswered;
  // A heuristic's auxiliary LP asked to start cold (the repair LP's
  // re-solve after a warm solve without an optimum): the basis and the
  // factorization go, as the host's solver drops them for such a request,
  // and the cold route answers it from the slack basis.
  if (route_->enabled && (request.hints & kLpHintAuxiliary) &&
      request.start == LpStart::kCold && basisValid()) {
    dropEngineState();
    host_.clearSolverState();
  }
  if (route_->enabled &&
      ((request.hints & kLpHintColdStart) ||
       ((request.hints & kLpHintAuxiliary) && !basisValid()))) {
    // ---- Cold route ----
    // A first solve without a basis: behind the host's LP presolve when
    // the request runs with it, from the slack basis otherwise.  A request
    // the route does not take keeps the host's whole cold path (the live
    // engine's basis first, if any).  A heuristic's auxiliary LP that
    // holds no basis takes it as well.
    engine_answered = route_->coldSolve(request, effective_iteration_limit,
                                        native_work_stop, whole_start, result,
                                        attempt);
    if (!engine_answered) route_->abandon();
  } else {
    engine_answered =
        route_->trySolve(request, effective_iteration_limit, native_work_stop,
                         whole_start, result, attempt);
  }
  probe_scope.accepted = attempt.probe_accepted;
  if (engine_answered) {
    // In the effort units the engine's work is charged at (chargeWork).
    result.max_step_work = route_->step_max * kBeersLpTickScale;
    return Outcome::kAnswered;
  }
  if (attempt.declined) {
    // Declined: no other simplex stands behind the engine.  The reached
    // basis went to the host's basis store (abandon), so the next solve can
    // start from it.
    route_->afterDecline();
    answerDeclined(attempt.attempted, whole_start, result);
    return Outcome::kDeclined;
  }

  // ---- The host's own solve ----
  // A request no route takes (an unhinted solve, a request a shape rule
  // keeps from the engine, an interior point solve).  A probe request's
  // wall is booked with the host's solve (afterHostSolve).
  probe_scope.on = false;
  host_solve.probe = probe_solve;
  host_solve.clean_unshaped =
      clean_->enabled() && (request.hints & kLpHintBilevelCleanup);
  host_solve.clean_class = clean_class;
  host_solve.aux = attempt.aux;
  host_solve.mip = attempt.mip;
  host_solve.dive = attempt.dive;
  host_solve.route_class = BeersLpRoute::routeClass(attempt);
  return Outcome::kNotTaken;
}

void BeersLpRoutes::afterHostSolve(const HostSolve& host_solve,
                                   const LpSolveResult& result,
                                   double seconds) {
  lpRouteTallyBlockStandard(result.simplex_iterations);
  if (host_solve.probe)
    route_->stats.probe_native_seconds +=
        std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                      host_solve.whole_start)
            .count();
  if (host_solve.clean_unshaped) {
    lpRouteTallyIterations(host_solve.clean_class, 0, 0,
                           std::max<LpCount>(0, result.simplex_iterations));
    lpRouteTallySeconds(host_solve.clean_class, 0, seconds);
    // The lane restarts from this basis with full bounds and costs.
    clean_->markCold();
    clean_->clearEditLog();
  } else if (route_->enabled && !host_solve.aux) {
    // (a heuristic class books its own host solves, afterNative)
    route_standard_.standardSolve(result.simplex_iterations, seconds);
  }
  BeersLpRoute::Attempt attempt;
  attempt.aux = host_solve.aux;
  attempt.aux_class = host_solve.route_class;
  attempt.mip = host_solve.mip;
  attempt.dive = host_solve.dive;
  route_->afterNative(attempt, result, seconds);
}

// The engine's answer to a request it declined: none.  The caller sees
// status kUnknown with call status kError (the host's solve-error code as
// the native status), no solution, the trivial bound of the model's sense,
// and the engine's pivots as the iteration count; the values read as
// invalid until the next solve (unansweredVector).
LpReturn BeersLpRoutes::answerDeclined(
    LpCount pivots, std::chrono::steady_clock::time_point whole_start,
    LpSolveResult& result) {
  result = LpSolveResult();
  result.status = LpStatus::kUnknown;
  result.call_status = LpReturn::kError;
  result.native_status = host_.nativeStatusCode(LpStatus::kError);
  result.objective =
      host_.objectiveSense() == LpSense::kMaximize ? kLpInf : -kLpInf;
  result.basis_valid = basisValid();
  result.simplex_iterations = std::max<LpCount>(0, pivots);
  result.ipm_iterations = 0;
  result.crossover_iterations = 0;
  result.primal_status = LpSolutionStatus::kNone;
  result.dual_status = LpSolutionStatus::kNone;
  result.max_primal_infeasibility = kLpInf;
  result.max_dual_infeasibility = kLpInf;
  result.route = LpSolveRoute::kUnanswered;
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - whole_start)
                       .count();
  unanswered_ = true;
  unanswered_result_ = result;
  return result.call_status;
}

const std::vector<double>& BeersLpRoutes::unansweredVector(bool cols) const {
  std::vector<double>& v = cols ? unanswered_cols_ : unanswered_rows_;
  v.assign(size_t(cols ? host_.numCols() : host_.numRows()), 0.0);
  return v;
}

bool BeersLpRoutes::answersSolveState() const {
  return unanswered_ || clean_->current() || route_->cold_current ||
         route_->live;
}

bool BeersLpRoutes::solveStateStale() const {
  return !unanswered_ && !clean_->current() && !route_->cold_current &&
         route_->live && !route_->current;
}

LpReturn BeersLpRoutes::currentSolveState(LpSolveResult& state) const {
  state = LpSolveResult();
  if (unanswered_) {
    state = unanswered_result_;
  } else if (clean_->current()) {
    state = clean_->result();
  } else if (route_->cold_current) {
    // A cold-route answer without a basis (a limit ended the reduced LP).
    state = route_->last_result;
  } else {
    if (!route_->current) return LpReturn::kWarning;
    state = route_->last_result;
  }
  state.work = state.seconds = 0;
  return LpReturn::kOk;
}

// ---- Results --------------------------------------------------------------------

bool BeersLpRoutes::primalValuesValid(bool& valid) const {
  if (unanswered_) {
    valid = false;
    return true;
  }
  if (clean_->current()) {
    valid = true;
    return true;
  }
  if (!route_->live) return false;
  valid = route_->current;
  return true;
}

bool BeersLpRoutes::dualValuesValid(bool& valid) const {
  if (unanswered_) {
    valid = false;
    return true;
  }
  if (!route_->live) return false;
  valid = route_->current;
  return true;
}

const std::vector<double>* BeersLpRoutes::vector(int which) const {
  if (unanswered_) return &unansweredVector(which == 0 || which == 1);
  if (which == 0 && clean_->current()) return &clean_->colValues();
  if (!route_->live) return nullptr;
  switch (which) {
    case 0:
      return &route_->live->colValues();
    case 1:
      return &route_->live->colDuals();
    case 2:
      return &route_->live->rowValues();
    default:
      return &route_->live->rowDuals();
  }
}

bool BeersLpRoutes::holdsVector(int which) const {
  return unanswered_ || (which == 0 && clean_->current()) ||
         bool(route_->live);
}

void BeersLpRoutes::answerFlags(AnswerFlags& flags) const {
  const bool live = route_->live != nullptr;
  const bool clean_current = clean_->current();
  for (int which = 0; which < 4; ++which)
    flags.holds_vector[which] =
        unanswered_ || (which == 0 && clean_current) || live;
  flags.primal_answered = unanswered_ || clean_current || live;
  flags.primal_valid =
      unanswered_ ? false : clean_current ? true : live && route_->current;
  flags.dual_answered = unanswered_ || live;
  flags.dual_valid = unanswered_ ? false : live && route_->current;
  flags.stale = !unanswered_ && !clean_current && !route_->cold_current &&
                live && !route_->current;
}

bool BeersLpRoutes::objectiveValue(double& value) const {
  if (unanswered_) {
    value = unanswered_result_.objective;
    return true;
  }
  if (clean_->current()) {
    value = clean_->result().objective;
    return true;
  }
  if (!route_->live) return false;
  value = route_->current ? route_->live->objective() : kLpInf;
  return true;
}

std::vector<double>* BeersLpRoutes::mutableVector(int which) {
  if (!route_->live) return nullptr;
  route_->makeUnique();
  return which == 0 ? &route_->live->mutableColValues()
                    : &route_->live->mutableColDuals();
}

bool BeersLpRoutes::deferDualExport() {
  if (!route_->live) return false;
  route_->live->engine()->deferDualExport();
  return true;
}

// ---- Optional queries ---------------------------------------------------------

bool BeersLpRoutes::getFarkasRay(bool& has_ray, LpSparseVector& multipliers) {
  const LpIndex num_row = host_.numRows();
  if (unanswered_) {
    has_ray = false;
    lp_iface_beers_routes::prepareDense(num_row, multipliers);
    return true;
  }
  if (clean_->current()) {
    has_ray = false;
    lp_iface_beers_routes::prepareDense(num_row, multipliers);
    if (clean_->result().status == LpStatus::kInfeasible)
      has_ray = clean_->farkasRay(multipliers);
    return true;
  }
  if (route_->live) {
    has_ray = false;
    lp_iface_beers_routes::prepareDense(num_row, multipliers);
    // The engine's verified Farkas multipliers w = -ybar, the interface's
    // convention (the host's negated dual ray).
    if (route_->current && route_->last_result.status == LpStatus::kInfeasible)
      has_ray = route_->live->engine()->farkasRay(multipliers);
    return true;
  }
  return false;
}

bool BeersLpRoutes::hasFactorization(bool& has) const {
  if (!route_->live) return false;
  has = route_->live->factorsUsable();
  return true;
}

const LpIndex* BeersLpRoutes::basicHeader() const {
  return route_->live ? route_->live->header() : nullptr;
}

bool BeersLpRoutes::basisInverseRow(LpIndex position, LpSparseVector& row,
                                    LpReturn& status) {
  if (!route_->live) return false;
  const LpIndex num_row = host_.numRows();
  lp_iface_beers_routes::prepareDense(num_row, row);
  if (!route_->live->inverseRow(position, row.array.data())) {
    std::fill(row.array.begin(), row.array.end(), 0);
    status = LpReturn::kError;
    return true;
  }
  for (int i = 0; i < num_row; ++i)
    if (row.array[i] != 0) row.index[row.count++] = i;
  status = LpReturn::kOk;
  return true;
}

bool BeersLpRoutes::basisInverseRowDense(LpIndex position, double* row,
                                         LpReturn& status) {
  if (!route_->live) return false;
  status = route_->live->inverseRow(position, row) ? LpReturn::kOk
                                                   : LpReturn::kError;
  return true;
}

bool BeersLpRoutes::tableauRow(LpIndex position, LpSparseVector& row,
                               const LpSparseVector* binv_row,
                               LpReturn& status) {
  if (!route_->live) return false;
  const LpIndex num_col = host_.numCols();
  lp_iface_beers_routes::prepareDense(num_col, row);
  if (binv_row && (binv_row->dim != host_.numRows() ||
                   binv_row->array.size() != size_t(host_.numRows()))) {
    status = LpReturn::kError;
    return true;
  }
  if (!route_->live->tableauRow(position, row.array.data(),
                                binv_row ? binv_row->array.data() : nullptr)) {
    std::fill(row.array.begin(), row.array.end(), 0);
    status = LpReturn::kError;
    return true;
  }
  for (int j = 0; j < num_col; ++j)
    if (row.array[j] != 0) row.index[row.count++] = j;
  status = LpReturn::kOk;
  return true;
}

bool BeersLpRoutes::tableauRowDense(LpIndex position, double* row,
                                    const double* binv_row, LpReturn& status) {
  if (!route_->live) return false;
  status = route_->live->tableauRow(position, row, binv_row)
               ? LpReturn::kOk
               : LpReturn::kError;
  return true;
}

bool BeersLpRoutes::tableauColumnDense(LpIndex col, double* column,
                                       LpReturn& status) {
  if (!route_->live) return false;
  const LpIndex num_row = host_.numRows();
  std::fill(column, column + num_row, 0.0);
  if (!route_->live->tableauColumn(col, column)) {
    std::fill(column, column + num_row, 0.0);
    status = LpReturn::kError;
    return true;
  }
  status = LpReturn::kOk;
  return true;
}

bool BeersLpRoutes::dualEdgeWeights(const double*& weights) const {
  if (!route_->live) return false;
  const beers::lp::DualState* state = route_->live->engine()->state();
  weights = state && state->valid &&
                    state->w.size() == size_t(route_->live->numRows())
                ? state->w.data()
                : nullptr;
  return true;
}

// ---- Iterates and starts --------------------------------------------------------

bool BeersLpRoutes::saveIterate() {
  applyPendingDrop();
  if (route_->live) {
    route_->saved = route_->live;
    return true;
  }
  route_->saved.reset();
  return false;
}

LpReturn BeersLpRoutes::saveIterateForHints(uint32_t hints) {
  if (!(hints & (kLpHintBilevelPairTree | kLpHintComplProbe)))
    return LpReturn::kWarning;
  applyPendingDrop();
  if (!route_->probeStateHeld()) return LpReturn::kWarning;
  if (!saveIterate() || !route_->saved) return LpReturn::kWarning;
  return LpReturn::kOk;
}

bool BeersLpRoutes::hintedIterateSaved() const {
  return route_->saved != nullptr;
}

bool BeersLpRoutes::restoreIterate() {
  applyPendingDrop();
  if (route_->saved) {
    route_->live = route_->saved;
    route_->current = false;
    route_->live->engine()->invalidateExports();
    return true;
  }
  route_->abandon();
  return false;
}

void BeersLpRoutes::keepStart(LpStartTag& tag) {
  applyPendingDrop();
  uint64_t serial;
  if (route_->startSerial(tag, serial)) route_->store.keep(serial, tag);
}

void BeersLpRoutes::releaseStart(const LpStartTag& tag) {
  applyPendingDrop();
  uint64_t serial;
  if (route_->startSerial(tag, serial))
    route_->store.release(serial, tag.holder.get());
}

void BeersLpRoutes::preferStart(const LpStartTag& tag) {
  // The next pair-tree node solve starts from the parent's state when the
  // start the tree reinstalled would leave a dual phase 1
  // (BeersLpRoute::parentStart).
  applyPendingDrop();
  uint64_t serial;
  if (!route_->startSerial(tag, serial)) return;
  ++route_->stats.parent_requests;
  route_->store.prefer(serial);
}

size_t BeersLpRoutes::retainedBytes() const {
  return route_->store.retainedBytes();
}

// ---- Diagnostics ----------------------------------------------------------------

const BeersLpNodeStats& BeersLpRoutes::nodeStats() const { return route_->stats; }

beers::lp::DualSimplex* BeersLpRoutes::nodeEngine() {
  return route_->ws ? &route_->ws->ds : nullptr;
}

int64_t BeersLpRoutes::sharedSnapshots() const {
  return route_->stats.shared_snapshots +
         (route_->ws ? route_->ws->sharedSnapshots : 0);
}

const BeersLpCleanupStats& BeersLpRoutes::cleanupStats() const {
  return clean_->stats();
}

const beers::lp::DualSimplex* BeersLpRoutes::cleanupEngine() const {
  return clean_->engine();
}

void BeersLpRoutes::failColdStagesForTesting(int stages) {
  route_->test_cold_fail = stages;
}

BeersLpRoutesTestHook setBeersLpRoutesTestHook(BeersLpRoutesTestHook hook) {
  using lp_iface_beers_routes::routes_test_hook;
  const BeersLpRoutesTestHook previous = routes_test_hook;
  routes_test_hook = hook;
  return previous;
}
