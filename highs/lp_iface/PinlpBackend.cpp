/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/PinlpBackend.cpp
 * @brief The node-engine composite (PinlpBackend.h): forwarding to the
 * standard backend, the three-lane solveNative (cleanup lane, node route,
 * standard solver), and the engine-state side of every query and edit.
 */
#include "lp_iface/PinlpBackend.h"

#include <algorithm>
#include <chrono>

#include "lp_iface/LpRouteTally.h"
#include "lp_iface/PinCleanupLane.h"
#include "lp_iface/PinlpRoute.h"

// Named, not anonymous: the library is built as a unity build.
namespace lp_iface_pinlp {

void prepareDense(LpIndex dim, LpSparseVector& v) {
  if (v.dim != dim || static_cast<LpIndex>(v.array.size()) != dim)
    v.setup(dim);
  else
    v.clear();
}

}  // namespace lp_iface_pinlp

// ---- Lifecycle ------------------------------------------------------------------

PinlpBackend::PinlpBackend(std::unique_ptr<LpSolverInterface> standard)
    : standard_(std::move(standard)) {
  standard_->setDelegateOwner(this);
  // Both lanes are on by default; HBS_PIN_CLEANUP=0 keeps the standard
  // lambda-cleanup solver.
  // A composite has its node route on (enablePinNodeLp overrides it for
  // tests); lp_node_engine (HBS_PIN_NODE_LP=0 is an alias of none)
  // decides whether the factory builds one.
  const PinAdapterConfig& env = PinAdapterConfig::get();
  pin_.reset(new PinRoute(*this));
  pin_->enabled = true;
  clean_.reset(new PinCleanupLane(*standard_));
  clean_->setEnabled(pin_->enabled && env.cleanup);
  pin_->report = env.report;
  clean_->configure(env.lane);
  pin_->store.configure(env.cache_entries, env.cache_bytes);
}

PinlpBackend::~PinlpBackend() {
  // Owners that did not report explicitly report at destruction.
  reportPin();
  // The routes go first: the cleanup lane holds a reference to the
  // standard backend.
  pin_.reset();
  clean_.reset();
  standard_->setDelegateOwner(nullptr);
}

PinlpBackend* PinlpBackend::from(LpSolverInterface* solver) {
  return solver != nullptr && solver->kind() == LpBackendKind::kPinlp
             ? static_cast<PinlpBackend*>(solver)
             : nullptr;
}

const PinlpBackend* PinlpBackend::from(const LpSolverInterface* solver) {
  return solver != nullptr && solver->kind() == LpBackendKind::kPinlp
             ? static_cast<const PinlpBackend*>(solver)
             : nullptr;
}

LpBackendKind PinlpBackend::kind() const { return LpBackendKind::kPinlp; }

LpBackendKind PinlpBackend::payloadKind() const { return LpBackendKind::kPinlp; }

bool PinlpBackend::ownsPayload(LpBackendKind kind) const {
  return kind == LpBackendKind::kPinlp || kind == standard_->kind();
}

void PinlpBackend::rememberHanded(const LpBasis& basis) {
  if (!basis.valid || basis.payload_tags[0] > -2 ||
      !ownsPayload(basis.payload_backend)) {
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

void PinlpBackend::restampHanded(LpBasis& basis) const {
  if (!handed_.valid || !basis.valid ||
      basis.payload_backend != LpBackendKind::kNone ||
      basis.col_status != handed_.col_status ||
      basis.row_status != handed_.row_status)
    return;
  basis.payload_backend = standard_->kind();
  basis.payload_values.clear();
  basis.payload_tags[0] = handed_.payload_tags[0];
  basis.payload_tags[1] = handed_.payload_tags[1];
}

const LpBasis& PinlpBackend::forStandard(const LpBasis& basis) {
  if (basis.payload_backend != LpBackendKind::kPinlp) return basis;
  // An engine tag rides on to the standard backend under its own payload
  // kind (it keeps the tag in its basis, through which the tree's stored
  // bases bring it back).  The scratch keeps its capacity.
  forward_scratch_ = basis;
  forward_scratch_.payload_backend = standard_->kind();
  return forward_scratch_;
}

uint32_t PinlpBackend::capabilities() const {
  return standard_->capabilities();
}

std::unique_ptr<LpSolverInterface> PinlpBackend::clone() const {
  // The standard backend clones itself (configuration, model, its basis);
  // the copy takes this composite's switches, never its engine state.  When
  // the engine or the lane holds the current state, the copy's standard
  // basis is that state's (what the copy's first solve starts from).
  PinlpBackend* copy = new PinlpBackend(standard_->clone());
  copy->pin_->enabled = pin_->enabled;
  // The cleanup lane switch too (the constructor derives it from the
  // environment; an enablePinNodeLp/enablePinCleanup override must carry).
  copy->clean_->setEnabled(clean_->enabled());
  copy->pin_->report_level = pin_->report_level;
  const bool own_state = (clean_->current() && clean_->hasState()) ||
                         pin_->live != nullptr;
  LpBasis cloned_basis;
  getBasis(cloned_basis);
  if (own_state) {
    copy->rememberHanded(cloned_basis);
    copy->standard_->setBasis(copy->forStandard(cloned_basis));
  }
  return std::unique_ptr<LpSolverInterface>(copy);
}

LpReturn PinlpBackend::configure(const LpSettings& settings) {
  // The node owner reapplies its sticky recipe on every solve. Bounds,
  // methods, logging and thread policy do not invalidate packed arithmetic;
  // changed tolerances do, including any saved numerical snapshot.
  const LpSolveDefaults old = standard_->solveDefaults();
  if ((settings.primal_feasibility_tolerance >= 0 &&
       settings.primal_feasibility_tolerance !=
           old.primal_feasibility_tolerance) ||
      (settings.dual_feasibility_tolerance >= 0 &&
       settings.dual_feasibility_tolerance != old.dual_feasibility_tolerance))
    dropPinState();
  return standard_->configure(settings);
}

double PinlpBackend::dualFeasibilityTolerance() const {
  return standard_->dualFeasibilityTolerance();
}

LpSolveDefaults PinlpBackend::solveDefaults() const {
  return standard_->solveDefaults();
}

LpMethod PinlpBackend::resolvedMethod(LpMethod method) const {
  return standard_->resolvedMethod(method);
}

int PinlpBackend::nativeStatusCode(LpStatus status) const {
  return standard_->nativeStatusCode(status);
}

LpSolverInterface* PinlpBackend::standardSolver() {
  return standard_->standardSolver();
}

const LpSolverInterface* PinlpBackend::standardSolver() const {
  return standard_->standardSolver();
}

bool PinlpBackend::nativeSolveRequired() const {
  return standard_->nativeSolveRequired();
}

bool PinlpBackend::addExternalEffort(double native_effort) {
  return standard_->addExternalEffort(native_effort);
}

double PinlpBackend::ownEffort() const { return standard_->ownEffort(); }

bool PinlpBackend::onDelegateEvent(LpDelegateEvent event) {
  switch (event) {
    case LpDelegateEvent::kOptions:
    case LpDelegateEvent::kModel:
      dropPinState();
      return false;
    case LpDelegateEvent::kRawRead:
      return pin_->synchronizeForRawAccess();
    case LpDelegateEvent::kRawWrite: {
      // The caller may mutate the model or options before notifying the
      // interface: no independent state may survive a mutable hand-out.
      const bool solved = pin_->synchronizeForRawAccess();
      dropPinState();
      return solved;
    }
  }
  return false;
}

bool PinlpBackend::honoursWorkLimit(LpMethod method,
                                    LpToggle crossover) const {
  return standard_->honoursWorkLimit(method, crossover);
}

bool PinlpBackend::countsAllWork(LpMethod method, LpToggle crossover) const {
  return standard_->countsAllWork(method, crossover);
}

bool PinlpBackend::honoursInterrupt(LpMethod method) const {
  return standard_->honoursInterrupt(method);
}

void PinlpBackend::dropPinState() {
  pin_->drop();
  clean_->drop();
  handed_.valid = false;
}

// ---- Model ----------------------------------------------------------------------

LpReturn PinlpBackend::loadModel(const LpModel& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  dropPinState();
  return standard_->loadModel(model);
}

LpReturn PinlpBackend::loadModel(LpModel&& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  dropPinState();
  return standard_->loadModel(std::move(model));
}

LpIndex PinlpBackend::numCols() const { return standard_->numCols(); }
LpIndex PinlpBackend::numRows() const { return standard_->numRows(); }
LpSense PinlpBackend::objectiveSense() const {
  return standard_->objectiveSense();
}
double PinlpBackend::objectiveOffset() const {
  return standard_->objectiveOffset();
}
LpReturn PinlpBackend::getColCosts(LpIndex from, LpIndex to,
                                   double* cost) const {
  return standard_->getColCosts(from, to, cost);
}
LpReturn PinlpBackend::getColBounds(LpIndex from, LpIndex to, double* lower,
                                    double* upper) const {
  return standard_->getColBounds(from, to, lower, upper);
}
LpReturn PinlpBackend::getRowBounds(LpIndex from, LpIndex to, double* lower,
                                    double* upper) const {
  return standard_->getRowBounds(from, to, lower, upper);
}
LpReturn PinlpBackend::getColumn(LpIndex col, std::vector<LpIndex>& index,
                                 std::vector<double>& value) const {
  return standard_->getColumn(col, index, value);
}
LpReturn PinlpBackend::getRow(LpIndex row, std::vector<LpIndex>& index,
                              std::vector<double>& value) const {
  return standard_->getRow(row, index, value);
}
LpCount PinlpBackend::numNonzeros() const { return standard_->numNonzeros(); }
const double* PinlpBackend::colCostData() const {
  return standard_->colCostData();
}
const double* PinlpBackend::colLowerData() const {
  return standard_->colLowerData();
}
const double* PinlpBackend::colUpperData() const {
  return standard_->colUpperData();
}
const double* PinlpBackend::rowLowerData() const {
  return standard_->rowLowerData();
}
const double* PinlpBackend::rowUpperData() const {
  return standard_->rowUpperData();
}
bool PinlpBackend::colwiseMatrixData(const LpIndex*& start,
                                     const LpIndex*& index,
                                     const double*& value) const {
  return standard_->colwiseMatrixData(start, index, value);
}
LpReturn PinlpBackend::getModel(LpModel& model) const {
  return standard_->getModel(model);
}

// ---- Edits ----------------------------------------------------------------------
// Every edit is forwarded; the routes first note it (bound edits: the edit
// log; costs: the node route drops, the lane logs; structure: both drop or
// follow in place).

LpReturn PinlpBackend::changeObjectiveSense(LpSense sense) {
  dropPinState();
  return standard_->changeObjectiveSense(sense);
}

LpReturn PinlpBackend::changeObjectiveOffset(double offset) {
  dropPinState();
  return standard_->changeObjectiveOffset(offset);
}

LpReturn PinlpBackend::changeColCosts(LpIndex num, const LpIndex* cols,
                                      const double* cost) {
  pin_->drop();
  clean_->noteEdits(2, num, cols);
  return standard_->changeColCosts(num, cols, cost);
}

LpReturn PinlpBackend::changeColCostsRange(LpIndex from, LpIndex to,
                                           const double* cost) {
  pin_->drop();
  clean_->noteEditRange(2, from, to);
  return standard_->changeColCostsRange(from, to, cost);
}

LpReturn PinlpBackend::changeColBounds(LpIndex num, const LpIndex* cols,
                                       const double* lower,
                                       const double* upper) {
  pin_->invalidateResult();
  pin_->noteEdits(true, num, cols);
  clean_->noteEdits(0, num, cols);
  return standard_->changeColBounds(num, cols, lower, upper);
}

LpReturn PinlpBackend::changeColBoundsRange(LpIndex from, LpIndex to,
                                            const double* lower,
                                            const double* upper) {
  pin_->invalidateResult();
  pin_->noteEditRange(true, from, to);
  clean_->noteEditRange(0, from, to);
  return standard_->changeColBoundsRange(from, to, lower, upper);
}

LpReturn PinlpBackend::changeRowBounds(LpIndex num, const LpIndex* rows,
                                       const double* lower,
                                       const double* upper) {
  pin_->invalidateResult();
  pin_->noteEdits(false, num, rows);
  clean_->noteEdits(1, num, rows);
  return standard_->changeRowBounds(num, rows, lower, upper);
}

LpReturn PinlpBackend::changeRowBoundsRange(LpIndex from, LpIndex to,
                                            const double* lower,
                                            const double* upper) {
  pin_->invalidateResult();
  pin_->noteEditRange(false, from, to);
  clean_->noteEditRange(1, from, to);
  return standard_->changeRowBoundsRange(from, to, lower, upper);
}

LpReturn PinlpBackend::changeCoefficient(LpIndex row, LpIndex col,
                                         double value) {
  dropPinState();
  return standard_->changeCoefficient(row, col, value);
}

LpReturn PinlpBackend::addRows(LpIndex num, const double* lower,
                               const double* upper, LpIndex num_nz,
                               const LpIndex* start, const LpIndex* index,
                               const double* value) {
  // Checked first, as the standard backend checks it: a refused add changes
  // nothing, so the engine does not follow it.
  const bool valid =
      validAddVectors(num, num_nz, start, index, value, numCols());
  // a loaded engine workspace takes the rows in place.
  const bool engine = valid && pin_->rowEventReady();
  if (engine) {
    pin_->prepareRowEvent();
  } else {
    pin_->noteStructuralDrop(&PinNodeStats::drops_row_add);
    dropPinState();
  }
  if (!valid) return LpReturn::kError;
  const LpIndex m0 = numRows();
  const LpReturn status =
      standard_->addRows(num, lower, upper, num_nz, start, index, value);
  if (engine &&
      (status == LpReturn::kError || numRows() != m0 + num ||
       !pin_->appendRows(num, lower, upper, num_nz, start, index, value))) {
    ++pin_->stats.row_event_drops;
    pin_->noteStructuralDrop(&PinNodeStats::drops_row_add);
    dropPinState();
  }
  return status;
}

LpReturn PinlpBackend::addCols(LpIndex num, const double* cost,
                               const double* lower, const double* upper,
                               LpIndex num_nz, const LpIndex* start,
                               const LpIndex* index, const double* value) {
  dropPinState();
  return standard_->addCols(num, cost, lower, upper, num_nz, start, index,
                            value);
}

LpReturn PinlpBackend::deleteRowsRange(LpIndex from, LpIndex to) {
  const LpIndex m0 = numRows();
  // a loaded engine workspace deletes the rows in place.
  const bool engine =
      pin_->rowEventReady() && from >= 0 && to < m0 && from <= to;
  if (engine) {
    pin_->prepareRowEvent();
    pin_->row_del.assign(size_t(m0), 0);
    for (LpIndex i = from; i <= to; ++i) pin_->row_del[size_t(i)] = 1;
  } else {
    pin_->noteStructuralDrop(&PinNodeStats::drops_row_delete);
    dropPinState();
  }
  const LpReturn status = standard_->deleteRowsRange(from, to);
  if (engine &&
      (status == LpReturn::kError || numRows() != m0 - (to - from + 1) ||
       !pin_->deleteRows(pin_->row_del))) {
    ++pin_->stats.row_event_drops;
    pin_->noteStructuralDrop(&PinNodeStats::drops_row_delete);
    dropPinState();
  }
  return status;
}

LpReturn PinlpBackend::deleteRowsMask(LpIndex* mask) {
  const LpIndex m0 = numRows();
  const bool engine = pin_->rowEventReady();
  LpIndex deleted = 0;
  if (engine) {
    pin_->prepareRowEvent();
    pin_->row_del.assign(size_t(m0), 0);
    for (LpIndex i = 0; i < m0; ++i)
      if (mask[i]) {
        pin_->row_del[size_t(i)] = 1;
        ++deleted;
      }
  } else {
    pin_->noteStructuralDrop(&PinNodeStats::drops_row_delete);
    dropPinState();
  }
  const LpReturn status = standard_->deleteRowsMask(mask);
  if (engine && (status == LpReturn::kError || numRows() != m0 - deleted ||
                 !pin_->deleteRows(pin_->row_del))) {
    ++pin_->stats.row_event_drops;
    pin_->noteStructuralDrop(&PinNodeStats::drops_row_delete);
    dropPinState();
  }
  return status;
}

LpReturn PinlpBackend::deleteColsRange(LpIndex from, LpIndex to) {
  dropPinState();
  return standard_->deleteColsRange(from, to);
}

LpReturn PinlpBackend::deleteColsMask(LpIndex* mask) {
  dropPinState();
  return standard_->deleteColsMask(mask);
}

// ---- Basis --------------------------------------------------------------------

LpReturn PinlpBackend::getBasis(LpBasis& basis) const {
  if (clean_->current() && clean_->hasState()) {
    clean_->getBasis(basis);
    return LpReturn::kOk;
  }
  if (pin_->live) {
    pin_->live->getBasis(basis, payloadKind());
    pin_->store.remember();
    return LpReturn::kOk;
  }
  const LpReturn status = standard_->getBasis(basis);
  restampHanded(basis);
  return status;
}

LpReturn PinlpBackend::setBasis(const LpBasis& basis) {
  clean_->markCold();
  clean_->setCurrent(false);
  if (pin_->restore(basis)) return LpReturn::kOk;
  if (pin_->live && pin_->live->sameBasis(basis)) {
    pin_->invalidateResult();
    return LpReturn::kOk;
  }
  // Outside the node route (no workspace, or another LP shape): the live
  // engine keeps its checkpoint before the standard basis replaces it.
  if (pin_->enabled && basis.valid) pin_->store.remember();
  pin_->abandon();
  rememberHanded(basis);
  return standard_->setBasis(forStandard(basis));
}

bool PinlpBackend::basisValid() const {
  return pin_->live || standard_->basisValid();
}

LpBasisStatus PinlpBackend::colBasisStatus(LpIndex col) const {
  return pin_->live ? pin_->live->colStatus(col)
                    : standard_->colBasisStatus(col);
}

LpBasisStatus PinlpBackend::rowBasisStatus(LpIndex row) const {
  return pin_->live ? pin_->live->rowStatus(row)
                    : standard_->rowBasisStatus(row);
}

LpReturn PinlpBackend::clearSolverState() {
  dropPinState();
  return standard_->clearSolverState();
}

// ---- Solve ----------------------------------------------------------------------

LpReturn PinlpBackend::solveNative(const LpSolveRequest& request,
                                   double native_work_stop,
                                   LpSolveResult& result) {
  // Refusals come first, so a refused request has no side effect at all
  // (the standard backend's own refusal rule).
  bool refuse = request.objective_cutoff < kLpInf &&
                objectiveSense() == LpSense::kMaximize;
  uint32_t needed = 0;
  if (request.method == LpMethod::kPrimalSimplex)
    needed = kLpCapabilityPrimalSimplex;
  else if (request.method == LpMethod::kBarrier)
    needed = kLpCapabilityBarrier;
  else if (request.method == LpMethod::kFirstOrder)
    needed = kLpCapabilityFirstOrder;
  if (request.crossover != LpToggle::kDefault)
    needed |= kLpCapabilityCrossover;
  if ((capabilities() & needed) != needed) refuse = true;
  if (refuse) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    return LpReturn::kError;
  }

  const auto whole_start = std::chrono::steady_clock::now();
  native_pin_iterations_ = 0;
  const LpCount configured_iteration_limit =
      standard_->solveDefaults().iteration_limit;
  const LpCount effective_iteration_limit =
      request.iteration_limit < kLpCountInf ? request.iteration_limit
                                            : configured_iteration_limit;

  // ---- Cleanup lane ----
  bool clean_declined = false, clean_engine_declined = false;
  const LpRouteClass clean_class = (request.hints & kLpHintFaceLp)
                                       ? LpRouteClass::kFace
                                       : LpRouteClass::kCleanup;
  if ((clean_->enabled() && (request.hints & kLpHintBilevelCleanup)) ||
      (pin_->enabled &&
       (request.hints & (kLpHintBilevelPairTree | kLpHintComplProbe))))
    route_standard_.routeOffered();
  if (clean_->enabled() && (request.hints & kLpHintBilevelCleanup)) {
    clean_->setCurrent(false);
    ++clean_->stats().solves;
    lpRouteTallyEvent(clean_class, LpRouteEvent::kOffered);
    const LpMethod method = standard_->resolvedMethod(request.method);
    const int64_t clamped_before = clean_->stats().clamp_native;
    const int64_t iterations_before = clean_->stats().iterations;
    double charged = 0;
    if (!clean_->shaped(request, effective_iteration_limit, method,
                        !standard_->nativeSolveRequired())) {
      ++clean_->stats().not_shaped;
      lpRouteTallyEvent(clean_class, LpRouteEvent::kUnshaped);
      clean_->markCold();
    } else if (clean_->solve(request, native_work_stop,
                             effective_iteration_limit, method, result,
                             charged)) {
      if (charged != 0) standard_->addExternalEffort(charged);
      result.seconds = std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - whole_start)
                           .count();
      result.route = LpSolveRoute::kSpecialised;
      lpRouteTallyEvent(clean_class, LpRouteEvent::kAnswered);
      lpRouteTallyIterations(clean_class,
                             std::max<LpCount>(0, result.simplex_iterations),
                             0, 0);
      lpRouteTallySeconds(clean_class, result.seconds, 0);
      return LpReturn::kOk;
    } else {
      if (charged != 0) standard_->addExternalEffort(charged);
      ++clean_->stats().fallbacks;
      clean_declined = true;
      // A work-limited request (clamp) is left to the standard solver
      // before any engine work; the tally tells it from an engine decline.
      clean_engine_declined = clean_->stats().clamp_native == clamped_before;
    }
    if (clean_declined && !clean_engine_declined) {
      lpRouteTallyEvent(clean_class, LpRouteEvent::kClamped);
    } else if (clean_engine_declined) {
      lpRouteTallyEvent(clean_class, LpRouteEvent::kDeclined);
      lpRouteTallyIterations(clean_class, 0,
                             clean_->stats().iterations - iterations_before,
                             0);
      lpRouteTallySeconds(clean_class,
                          std::chrono::duration<double>(
                              std::chrono::steady_clock::now() - whole_start)
                              .count(),
                          0);
    }
  }
  const bool clean_fallback =
      clean_->enabled() && (request.hints & kLpHintBilevelCleanup);

  // ---- Node route ----
  // It answers a shaped pair-tree / probe request, or hands it to the
  // standard solver warm from the engine's basis.
  const bool probe_solve = (request.hints & kLpHintComplProbe) != 0;
  struct ProbeScope {
    PinNodeStats* s;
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
  } probe_scope{&pin_->stats, probe_solve, false, whole_start};
  PinRoute::Attempt attempt;
  const bool pin_answered = pin_->trySolve(
      request, effective_iteration_limit, whole_start, result, attempt);
  probe_scope.accepted = attempt.probe_accepted;
  if (pin_answered) return LpReturn::kOk;
  const LpCount attempted_pin_pivots = attempt.attempted;

  // ---- Standard solver ----
  // The declined attempt's pivots and wall come off the request's limits.
  LpSolveRequest native_request = request;
  if (attempted_pin_pivots > 0)
    native_request.iteration_limit = std::max<LpCount>(
        0, effective_iteration_limit - attempted_pin_pivots);
  if (native_request.time_limit < kLpInf)
    native_request.time_limit = std::max(
        0.0, native_request.time_limit -
                 std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - whole_start)
                     .count());
  const double own_before = standard_->ownEffort();
  const std::chrono::steady_clock::time_point start =
      std::chrono::steady_clock::now();
  standard_->solve(native_request, result);
  const double seconds = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - start)
                             .count();
  const double native_ticks = standard_->ownEffort() - own_before;
  native_pin_iterations_ = attempted_pin_pivots;
  if (attempted_pin_pivots > 0 && result.simplex_iterations >= 0)
    result.simplex_iterations += attempted_pin_pivots;
  if (attempt.declined || clean_declined)
    result.route = LpSolveRoute::kStandardAfterDecline;
  if (clean_engine_declined) {
    lpRouteTallyIterations(clean_class, 0, 0,
                           std::max<LpCount>(0, result.simplex_iterations));
    lpRouteTallySeconds(clean_class, 0, seconds);
  } else if (pin_->enabled && !attempt.declined) {
    route_standard_.standardSolve(result.simplex_iterations, seconds);
  }
  if (clean_fallback) {
    // The lane restarts from this standard basis with full bounds and costs.
    ++clean_->stats().fallback_status[int(result.status)];
    clean_->stats().fallback_seconds += seconds;
    clean_->markCold();
    clean_->clearEditLog();
  }
  pin_->afterNative(attempt, request, result, seconds, native_ticks,
                    whole_start);
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - whole_start)
                       .count();
  return result.call_status;
}

LpReturn PinlpBackend::currentSolveState(LpSolveResult& state) const {
  state = LpSolveResult();
  if (clean_->current()) {
    state = clean_->result();
    state.work = state.seconds = 0;
    return LpReturn::kOk;
  }
  if (pin_->live) {
    if (!pin_->current) return LpReturn::kWarning;
    state = pin_->last_result;
    state.work = state.seconds = 0;
    return LpReturn::kOk;
  }
  const LpReturn status = standard_->currentSolveState(state);
  // The standard outcome of a declined request counts the engine's pivots
  // too, as the solve's result did.
  if (state.status != LpStatus::kNotSolved && state.simplex_iterations >= 0)
    state.simplex_iterations += native_pin_iterations_;
  return status;
}

// ---- Results --------------------------------------------------------------------

bool PinlpBackend::primalValuesValid() const {
  if (clean_->current()) return true;
  return pin_->live ? pin_->current : standard_->primalValuesValid();
}

bool PinlpBackend::dualValuesValid() const {
  return pin_->live ? pin_->current : standard_->dualValuesValid();
}

const std::vector<double>& PinlpBackend::colValues() const {
  if (clean_->current()) return clean_->colValues();
  return pin_->live ? pin_->live->colValues() : standard_->colValues();
}

const std::vector<double>& PinlpBackend::colDuals() const {
  return pin_->live ? pin_->live->colDuals() : standard_->colDuals();
}

const std::vector<double>& PinlpBackend::rowValues() const {
  return pin_->live ? pin_->live->rowValues() : standard_->rowValues();
}

const std::vector<double>& PinlpBackend::rowDuals() const {
  return pin_->live ? pin_->live->rowDuals() : standard_->rowDuals();
}

double PinlpBackend::objectiveValue() const {
  if (clean_->current()) return clean_->result().objective;
  if (pin_->live) return pin_->current ? pin_->live->objective() : kLpInf;
  return standard_->objectiveValue();
}

std::vector<double>& PinlpBackend::mutableColValues() {
  if (pin_->live) {
    pin_->makeUnique();
    return pin_->live->mutableColValues();
  }
  return standard_->mutableColValues();
}

void PinlpBackend::deferDualExport() {
  if (pin_->live)
    pin_->live->engine()->deferDualExport();
  else
    standard_->deferDualExport();
}

std::vector<double>& PinlpBackend::mutableColDuals() {
  if (pin_->live) {
    pin_->makeUnique();
    return pin_->live->mutableColDuals();
  }
  return standard_->mutableColDuals();
}

// ---- Optional queries ---------------------------------------------------------

LpReturn PinlpBackend::getFarkasRay(bool& has_ray,
                                    LpSparseVector& multipliers) {
  const LpIndex num_row = numRows();
  if (clean_->current()) {
    has_ray = false;
    lp_iface_pinlp::prepareDense(num_row, multipliers);
    if (clean_->result().status == LpStatus::kInfeasible)
      has_ray = clean_->farkasRay(multipliers);
    return LpReturn::kOk;
  }
  if (pin_->live) {
    has_ray = false;
    lp_iface_pinlp::prepareDense(num_row, multipliers);
    // The engine's verified Farkas multipliers w = -ybar, the interface's
    // convention (the standard backend's negated dual ray).
    if (pin_->current && pin_->last_result.status == LpStatus::kInfeasible)
      has_ray = pin_->live->engine()->farkasRay(multipliers);
    return LpReturn::kOk;
  }
  return standard_->getFarkasRay(has_ray, multipliers);
}

bool PinlpBackend::hasFactorization() const {
  return pin_->live ? pin_->live->factorsUsable()
                    : standard_->hasFactorization();
}

const LpIndex* PinlpBackend::basicHeader() const {
  if (pin_->live) return pin_->live->header();
  return standard_->basicHeader();
}

LpReturn PinlpBackend::basisInverseRow(LpIndex position, LpSparseVector& row) {
  if (pin_->live) {
    const LpIndex num_row = numRows();
    lp_iface_pinlp::prepareDense(num_row, row);
    if (!pin_->live->inverseRow(position, row.array.data())) {
      std::fill(row.array.begin(), row.array.end(), 0);
      return LpReturn::kError;
    }
    for (int i = 0; i < num_row; ++i)
      if (row.array[i] != 0) row.index[row.count++] = i;
    return LpReturn::kOk;
  }
  return standard_->basisInverseRow(position, row);
}

LpReturn PinlpBackend::basisInverseRowDense(LpIndex position, double* row) {
  if (row == nullptr) return LpReturn::kError;
  if (pin_->live)
    return pin_->live->inverseRow(position, row) ? LpReturn::kOk
                                                 : LpReturn::kError;
  return standard_->basisInverseRowDense(position, row);
}

LpReturn PinlpBackend::tableauRow(LpIndex position, LpSparseVector& row,
                                  const LpSparseVector* binv_row) {
  if (pin_->live) {
    const LpIndex num_col = numCols();
    lp_iface_pinlp::prepareDense(num_col, row);
    if (binv_row && (binv_row->dim != numRows() ||
                     binv_row->array.size() != size_t(numRows())))
      return LpReturn::kError;
    if (!pin_->live->tableauRow(position, row.array.data(),
                                binv_row ? binv_row->array.data() : nullptr)) {
      std::fill(row.array.begin(), row.array.end(), 0);
      return LpReturn::kError;
    }
    for (int j = 0; j < num_col; ++j)
      if (row.array[j] != 0) row.index[row.count++] = j;
    return LpReturn::kOk;
  }
  return standard_->tableauRow(position, row, binv_row);
}

LpReturn PinlpBackend::tableauRowDense(LpIndex position, double* row,
                                       const double* binv_row) {
  if (row == nullptr) return LpReturn::kError;
  if (pin_->live)
    return pin_->live->tableauRow(position, row, binv_row) ? LpReturn::kOk
                                                           : LpReturn::kError;
  return standard_->tableauRowDense(position, row, binv_row);
}

LpReturn PinlpBackend::tableauColumn(LpIndex col, LpSparseVector& column) {
  if (pin_->live) {
    const LpIndex num_row = numRows();
    lp_iface_pinlp::prepareDense(num_row, column);
    if (!pin_->live->tableauColumn(col, column.array.data())) {
      std::fill(column.array.begin(), column.array.end(), 0);
      return LpReturn::kError;
    }
    for (int i = 0; i < num_row; ++i)
      if (column.array[i] != 0) column.index[column.count++] = i;
    return LpReturn::kOk;
  }
  return standard_->tableauColumn(col, column);
}

LpReturn PinlpBackend::setPrimalStart(LpIndex num, const double* col_values) {
  if (col_values == nullptr || num != numCols() || num <= 0)
    return LpReturn::kError;
  pin_->abandon();
  return standard_->setPrimalStart(num, col_values);
}

const double* PinlpBackend::dualEdgeWeights() const {
  // The engine makes no steepest-edge claim.
  if (pin_->live) return nullptr;
  return standard_->dualEdgeWeights();
}

LpReturn PinlpBackend::saveIterate() {
  if (pin_->live) {
    pin_->saved = pin_->live;
    return LpReturn::kOk;
  }
  pin_->saved.reset();
  return standard_->saveIterate();
}

LpReturn PinlpBackend::saveIterateForHints(uint32_t hints) {
  if (!(hints & (kLpHintBilevelPairTree | kLpHintComplProbe)))
    return LpReturn::kWarning;
  if (!pin_->seedProbe(!(hints & kLpHintBilevelPairTree)))
    return LpReturn::kWarning;
  if (saveIterate() != LpReturn::kOk || !pin_->saved) return LpReturn::kWarning;
  return LpReturn::kOk;
}

void PinlpBackend::leaveHintedRoute() {
  if (!pin_->live) return;
  pin_->live.reset();
  pin_->current = false;
}

bool PinlpBackend::hintedIterateSaved() const { return pin_->saved != nullptr; }

LpReturn PinlpBackend::restoreIterate() {
  if (pin_->saved) {
    pin_->live = pin_->saved;
    pin_->current = false;
    pin_->live->engine()->invalidateExports();
    return LpReturn::kOk;
  }
  pin_->abandon();
  return standard_->restoreIterate();
}

void PinlpBackend::notifyExternalChange(uint32_t changes) {
  if (changes) dropPinState();
  LpSolverInterface::notifyExternalChange(changes);
  standard_->notifyExternalChange(changes);
}

// ---- Starts of queued nodes -----------------------------------------------------

void PinlpBackend::keepStart(LpStartTag& tag) {
  uint64_t serial;
  if (pin_->startSerial(tag, serial)) pin_->store.keep(serial, tag);
}

void PinlpBackend::releaseStart(const LpStartTag& tag) {
  uint64_t serial;
  if (pin_->startSerial(tag, serial))
    pin_->store.release(serial, tag.holder.get());
}

void PinlpBackend::preferStart(const LpStartTag& tag) {
  // The next pair-tree node solve starts from the parent's state
  // when the start the tree reinstalled would leave a dual phase 1
  // (PinRoute::parentStart).
  uint64_t serial;
  if (!pin_->startSerial(tag, serial)) return;
  ++pin_->stats.parent_requests;
  pin_->store.prefer(serial);
}

size_t PinlpBackend::retainedBytes() const {
  return pin_->store.retainedBytes();
}

bool PinlpBackend::routesHints(uint32_t hints) const {
  // The node engine takes pair-tree and probe solves, the cleanup lane the
  // cleanup and face LPs.
  const uint32_t node = kLpHintBilevelPairTree | kLpHintComplProbe;
  if ((hints & node) && !pin_->enabled) return false;
  if ((hints & kLpHintBilevelCleanup) && !clean_->enabled()) return false;
  return (hints & (node | kLpHintBilevelCleanup)) != 0;
}

// ---- Diagnostics and switches ---------------------------------------------------

const PinNodeStats& PinlpBackend::pinNodeStats() const { return pin_->stats; }

void PinlpBackend::setPinReportLevel(int level) { pin_->report_level = level; }

int64_t PinlpBackend::pinSharedSnapshots() const {
  return pin_->stats.shared_snapshots +
         (pin_->ws ? pin_->ws->sharedSnapshots : 0);
}

void PinlpBackend::enablePinNodeLp(bool on) {
  dropPinState();
  pin_->enabled = on;
  if (!on) clean_->setEnabled(false);
}

const PinCleanupStats& PinlpBackend::pinCleanupStats() const {
  return clean_->stats();
}

const pinlp::DualSimplex* PinlpBackend::pinCleanupEngine() const {
  return clean_->engine();
}

void PinlpBackend::enablePinCleanup(bool on) {
  clean_->drop();
  clean_->setEnabled(on);
}

bool PinlpBackend::pinCleanupEnabled() const { return clean_->enabled(); }
