/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/BeersLpBackend.cpp
 * @brief The node-engine composite (BeersLpBackend.h): forwarding to the
 * standard backend, the three-lane solveNative (cleanup lane, node route,
 * standard solver), and the engine-state side of every query and edit.
 */
#include "beers/lp_iface/BeersLpBackend.h"

#include <algorithm>
#include <chrono>

#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp_iface/BeersLpCleanupLane.h"
#include "beers/lp_iface/BeersLpRoute.h"

// Named, not anonymous: the library is built as a unity build.
namespace lp_iface_beers_lp {

void prepareDense(LpIndex dim, LpSparseVector& v) {
  if (v.dim != dim || static_cast<LpIndex>(v.array.size()) != dim)
    v.setup(dim);
  else
    v.clear();
}

}  // namespace lp_iface_beers_lp

// ---- Lifecycle ------------------------------------------------------------------

BeersLpBackend::BeersLpBackend(std::unique_ptr<LpSolverInterface> standard)
    : standard_(std::move(standard)) {
  standard_->setDelegateOwner(this);
  // Both routes start on.  The creator applies the cleanup-lane control
  // (enableCleanup, from createRoutedLpSolver), tests either route
  // (enableNodeLp); the node-LP engine control decides whether the
  // factory builds a composite at all.
  const BeersLpAdapterConfig& env = BeersLpAdapterConfig::get();
  route_.reset(new BeersLpRoute(*this));
  route_->enabled = true;
  clean_.reset(new BeersLpCleanupLane(*standard_, *this));
  clean_->setEnabled(route_->enabled);
  route_->report = env.report;
  route_->store.configure(env.cache_bytes);
}

BeersLpBackend::~BeersLpBackend() {
  // Owners that did not report explicitly report at destruction.
  reportRoutes();
  // The routes go first: the cleanup lane holds a reference to the
  // standard backend.
  route_.reset();
  clean_.reset();
  standard_->setDelegateOwner(nullptr);
}

BeersLpBackend* BeersLpBackend::from(LpSolverInterface* solver) {
  return solver != nullptr && solver->kind() == LpBackendKind::kBeersLp
             ? static_cast<BeersLpBackend*>(solver)
             : nullptr;
}

const BeersLpBackend* BeersLpBackend::from(const LpSolverInterface* solver) {
  return solver != nullptr && solver->kind() == LpBackendKind::kBeersLp
             ? static_cast<const BeersLpBackend*>(solver)
             : nullptr;
}

LpBackendKind BeersLpBackend::kind() const { return LpBackendKind::kBeersLp; }

LpBackendKind BeersLpBackend::payloadKind() const { return LpBackendKind::kBeersLp; }

bool BeersLpBackend::ownsPayload(LpBackendKind kind) const {
  return kind == LpBackendKind::kBeersLp || kind == standard_->kind();
}

void BeersLpBackend::rememberHanded(const LpBasis& basis) {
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

void BeersLpBackend::restampHanded(LpBasis& basis) const {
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

const LpBasis& BeersLpBackend::forStandard(const LpBasis& basis) {
  if (basis.payload_backend != LpBackendKind::kBeersLp) return basis;
  // An engine tag rides on to the standard backend under its own payload
  // kind (it keeps the tag in its basis, through which the tree's stored
  // bases bring it back).  The scratch keeps its capacity.
  forward_scratch_ = basis;
  forward_scratch_.payload_backend = standard_->kind();
  return forward_scratch_;
}

const LpBasis& BeersLpBackend::engineBasisForStandard(const LpBasis& basis) {
  const LpIndex num_col = numCols();
  const LpIndex num_row = numRows();
  if (basis.exact || !basis.valid ||
      basis.col_status.size() != size_t(num_col) ||
      basis.row_status.size() != size_t(num_row))
    return forStandard(basis);
  // The scratch keeps its capacity.
  forward_scratch_ = basis;
  if (forward_scratch_.payload_backend == LpBackendKind::kBeersLp)
    forward_scratch_.payload_backend = standard_->kind();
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

uint32_t BeersLpBackend::capabilities() const {
  return standard_->capabilities();
}

std::unique_ptr<LpSolverInterface> BeersLpBackend::clone() const {
  // The standard backend clones itself (configuration, model, its basis);
  // the copy takes this composite's switches, never its engine state.  When
  // the engine or the lane holds the current state, the copy's standard
  // basis is that state's (what the copy's first solve starts from).
  BeersLpBackend* copy = new BeersLpBackend(standard_->clone());
  copy->route_->enabled = route_->enabled;
  // The cleanup lane switch too (the constructor starts it on; the
  // creator's or a test's enableCleanup must carry).
  copy->clean_->setEnabled(clean_->enabled());
  copy->route_->report_level = route_->report_level;
  copy->route_->aux_class = route_->aux_class;
  route_->shareTableWith(*copy->route_);
  const bool own_state = (clean_->current() && clean_->hasState()) ||
                         route_->live != nullptr;
  LpBasis cloned_basis;
  getBasis(cloned_basis);
  if (own_state) {
    copy->rememberHanded(cloned_basis);
    copy->standard_->setBasis(copy->forStandard(cloned_basis));
  }
  return std::unique_ptr<LpSolverInterface>(copy);
}

LpReturn BeersLpBackend::configure(const LpSettings& settings) {
  // The node owner reapplies its sticky recipe on every solve. Bounds,
  // methods, logging and thread policy do not invalidate packed arithmetic.
  // A changed dual tolerance does, including any saved numerical snapshot:
  // the engines are to be dropped.  A changed primal tolerance alone keeps
  // the node route's workspace, its checkpoints and kept starts; the
  // route's next solve applies the new tolerance to the workspace in place
  // (BeersLpRoute::solveOnce).  The cleanup lane loads its own tolerances
  // from the settings and is to be dropped on either change.
  // No drop happens here: the answer of the last solve stays the one the
  // caller reads (a caller that tightens a tolerance for one solve restores
  // it before it reads the answer).  The drop is recorded and applied
  // before the next solve, edit, basis change or checkpoint call
  // (applyPendingDrop).
  const LpSolveDefaults old = standard_->solveDefaults();
  const bool primal_changed = settings.primal_feasibility_tolerance >= 0 &&
                              settings.primal_feasibility_tolerance !=
                                  old.primal_feasibility_tolerance;
  const bool dual_changed =
      settings.dual_feasibility_tolerance >= 0 &&
      settings.dual_feasibility_tolerance != old.dual_feasibility_tolerance;
  if (dual_changed) {
    pending_drop_ = PendingDrop::kEngines;
  } else if (primal_changed) {
    if (pending_drop_ == PendingDrop::kNone)
      pending_drop_ = PendingDrop::kCleanupLane;
    route_->primal_tolerance_moved = true;
  }
  return standard_->configure(settings);
}

double BeersLpBackend::dualFeasibilityTolerance() const {
  return standard_->dualFeasibilityTolerance();
}

LpSolveDefaults BeersLpBackend::solveDefaults() const {
  return standard_->solveDefaults();
}

LpMethod BeersLpBackend::resolvedMethod(LpMethod method) const {
  return standard_->resolvedMethod(method);
}

int BeersLpBackend::nativeStatusCode(LpStatus status) const {
  return standard_->nativeStatusCode(status);
}

LpSolverInterface* BeersLpBackend::standardSolver() {
  return standard_->standardSolver();
}

const LpSolverInterface* BeersLpBackend::standardSolver() const {
  return standard_->standardSolver();
}

bool BeersLpBackend::nativeSolveRequired() const {
  return standard_->nativeSolveRequired();
}

bool BeersLpBackend::onDelegateEvent(LpDelegateEvent event) {
  switch (event) {
    case LpDelegateEvent::kOptions:
    case LpDelegateEvent::kModel:
      dropEngineState();
      return false;
    case LpDelegateEvent::kRawRead:
      return route_->synchronizeForRawAccess();
    case LpDelegateEvent::kRawWrite: {
      // The caller may mutate the model or options before notifying the
      // interface: no independent state may survive a mutable hand-out.
      const bool solved = route_->synchronizeForRawAccess();
      dropEngineState();
      return solved;
    }
  }
  return false;
}

bool BeersLpBackend::honoursWorkLimit(LpMethod method,
                                    LpToggle crossover) const {
  return standard_->honoursWorkLimit(method, crossover);
}

bool BeersLpBackend::countsAllWork(LpMethod method, LpToggle crossover) const {
  return standard_->countsAllWork(method, crossover);
}

bool BeersLpBackend::honoursInterrupt(LpMethod method) const {
  return standard_->honoursInterrupt(method);
}

void BeersLpBackend::dropEngineState() {
  pending_drop_ = PendingDrop::kNone;
  route_->drop();
  clean_->drop();
  handed_.valid = false;
}

void BeersLpBackend::applyPendingDrop() {
  if (pending_drop_ == PendingDrop::kEngines)
    dropEngineState();
  else if (pending_drop_ == PendingDrop::kCleanupLane)
    clean_->drop();
  pending_drop_ = PendingDrop::kNone;
}

// ---- Model ----------------------------------------------------------------------

LpReturn BeersLpBackend::loadModel(const LpModel& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  dropEngineState();
  return standard_->loadModel(model);
}

LpReturn BeersLpBackend::loadModel(LpModel&& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  dropEngineState();
  return standard_->loadModel(std::move(model));
}

LpIndex BeersLpBackend::numCols() const { return standard_->numCols(); }
LpIndex BeersLpBackend::numRows() const { return standard_->numRows(); }
LpSense BeersLpBackend::objectiveSense() const {
  return standard_->objectiveSense();
}
double BeersLpBackend::objectiveOffset() const {
  return standard_->objectiveOffset();
}
LpReturn BeersLpBackend::getColCosts(LpIndex from, LpIndex to,
                                   double* cost) const {
  return standard_->getColCosts(from, to, cost);
}
LpReturn BeersLpBackend::getColBounds(LpIndex from, LpIndex to, double* lower,
                                    double* upper) const {
  return standard_->getColBounds(from, to, lower, upper);
}
LpReturn BeersLpBackend::getRowBounds(LpIndex from, LpIndex to, double* lower,
                                    double* upper) const {
  return standard_->getRowBounds(from, to, lower, upper);
}
LpReturn BeersLpBackend::getColumn(LpIndex col, std::vector<LpIndex>& index,
                                 std::vector<double>& value) const {
  return standard_->getColumn(col, index, value);
}
LpReturn BeersLpBackend::getRow(LpIndex row, std::vector<LpIndex>& index,
                              std::vector<double>& value) const {
  return standard_->getRow(row, index, value);
}
LpCount BeersLpBackend::numNonzeros() const { return standard_->numNonzeros(); }
const double* BeersLpBackend::colCostData() const {
  return standard_->colCostData();
}
const double* BeersLpBackend::colLowerData() const {
  return standard_->colLowerData();
}
const double* BeersLpBackend::colUpperData() const {
  return standard_->colUpperData();
}
const double* BeersLpBackend::rowLowerData() const {
  return standard_->rowLowerData();
}
const double* BeersLpBackend::rowUpperData() const {
  return standard_->rowUpperData();
}
bool BeersLpBackend::colwiseMatrixData(const LpIndex*& start,
                                     const LpIndex*& index,
                                     const double*& value) const {
  return standard_->colwiseMatrixData(start, index, value);
}
LpReturn BeersLpBackend::getModel(LpModel& model) const {
  return standard_->getModel(model);
}

// ---- Edits ----------------------------------------------------------------------
// Every edit is forwarded; the routes first note it (bound edits: the edit
// log; costs: both routes keep their states and hand the current costs to
// the next solve; rows: the node route follows in place; columns and
// coefficients: the node route carries its basis across a reload; the
// cleanup lane drops on every structural edit).

LpReturn BeersLpBackend::changeObjectiveSense(LpSense sense) {
  dropEngineState();
  return standard_->changeObjectiveSense(sense);
}

LpReturn BeersLpBackend::changeObjectiveOffset(double offset) {
  dropEngineState();
  return standard_->changeObjectiveOffset(offset);
}

LpReturn BeersLpBackend::changeColCosts(LpIndex num, const LpIndex* cols,
                                      const double* cost) {
  applyPendingDrop();
  route_->noteCostEdits();
  clean_->noteEdits(2, num, cols);
  return standard_->changeColCosts(num, cols, cost);
}

LpReturn BeersLpBackend::changeColCostsRange(LpIndex from, LpIndex to,
                                           const double* cost) {
  applyPendingDrop();
  route_->noteCostEdits();
  clean_->noteEditRange(2, from, to);
  return standard_->changeColCostsRange(from, to, cost);
}

LpReturn BeersLpBackend::changeColBounds(LpIndex num, const LpIndex* cols,
                                       const double* lower,
                                       const double* upper) {
  applyPendingDrop();
  route_->invalidateResult();
  route_->noteEdits(true, num, cols);
  clean_->noteEdits(0, num, cols);
  return standard_->changeColBounds(num, cols, lower, upper);
}

LpReturn BeersLpBackend::changeColBoundsRange(LpIndex from, LpIndex to,
                                            const double* lower,
                                            const double* upper) {
  applyPendingDrop();
  route_->invalidateResult();
  route_->noteEditRange(true, from, to);
  clean_->noteEditRange(0, from, to);
  return standard_->changeColBoundsRange(from, to, lower, upper);
}

LpReturn BeersLpBackend::changeRowBounds(LpIndex num, const LpIndex* rows,
                                       const double* lower,
                                       const double* upper) {
  applyPendingDrop();
  route_->invalidateResult();
  route_->noteEdits(false, num, rows);
  clean_->noteEdits(1, num, rows);
  return standard_->changeRowBounds(num, rows, lower, upper);
}

LpReturn BeersLpBackend::changeRowBoundsRange(LpIndex from, LpIndex to,
                                            const double* lower,
                                            const double* upper) {
  applyPendingDrop();
  route_->invalidateResult();
  route_->noteEditRange(false, from, to);
  clean_->noteEditRange(1, from, to);
  return standard_->changeRowBoundsRange(from, to, lower, upper);
}

LpReturn BeersLpBackend::changeCoefficient(LpIndex row, LpIndex col,
                                         double value) {
  applyPendingDrop();
  // A loaded engine workspace carries its basis across the change (the
  // next engine solve refactors from it on the edited matrix).
  LpBasis carried;
  const bool engine = row >= 0 && row < numRows() && col >= 0 &&
                      col < numCols() && route_->carryBasis(carried);
  if (engine) {
    // A changed basic column may make the basis singular.
    if (carried.col_status[size_t(col)] == LpBasisStatus::kBasic)
      carried.exact = false;
    route_->releaseForColumnEvent();
  } else {
    dropEngineState();
  }
  const LpReturn status = standard_->changeCoefficient(row, col, value);
  if (engine && status != LpReturn::kError && route_->installCarried(carried))
    ++route_->stats.coef_events;
  return status;
}

LpReturn BeersLpBackend::addRows(LpIndex num, const double* lower,
                               const double* upper, LpIndex num_nz,
                               const LpIndex* start, const LpIndex* index,
                               const double* value) {
  applyPendingDrop();
  // Checked first, as the standard backend checks it: a refused add changes
  // nothing, so the engine does not follow it.
  const bool valid =
      validAddVectors(num, num_nz, start, index, value, numCols());
  // a loaded engine workspace takes the rows in place.
  const bool engine = valid && route_->rowEventReady();
  if (engine) {
    route_->prepareRowEvent();
  } else {
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_add);
    dropEngineState();
  }
  if (!valid) return LpReturn::kError;
  const LpIndex m0 = numRows();
  const LpReturn status =
      standard_->addRows(num, lower, upper, num_nz, start, index, value);
  if (engine &&
      (status == LpReturn::kError || numRows() != m0 + num ||
       !route_->appendRows(num, lower, upper, num_nz, start, index, value))) {
    ++route_->stats.row_event_drops;
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_add);
    dropEngineState();
  }
  return status;
}

LpReturn BeersLpBackend::addCols(LpIndex num, const double* cost,
                               const double* lower, const double* upper,
                               LpIndex num_nz, const LpIndex* start,
                               const LpIndex* index, const double* value) {
  applyPendingDrop();
  // Checked first, as the standard backend checks it: a refused add
  // changes nothing.  A loaded engine workspace carries its basis across
  // the add, the new columns nonbasic at a bound.
  const bool valid = num > 0 && lower && upper &&
                     validAddVectors(num, num_nz, start, index, value,
                                     numRows());
  LpBasis carried;
  const bool engine = valid && route_->carryBasis(carried);
  if (engine)
    route_->releaseForColumnEvent();
  else
    dropEngineState();
  const LpIndex n0 = numCols();
  const LpReturn status = standard_->addCols(num, cost, lower, upper, num_nz,
                                             start, index, value);
  if (engine && status != LpReturn::kError && numCols() == n0 + num) {
    // At the finite lower bound, else at the finite upper bound, else a
    // free column at zero.
    for (LpIndex a = 0; a < num; ++a)
      carried.col_status.push_back(
          lower[a] > -kLpInfiniteBound  ? LpBasisStatus::kLower
          : upper[a] < kLpInfiniteBound ? LpBasisStatus::kUpper
                                        : LpBasisStatus::kZero);
    if (route_->installCarried(carried)) {
      ++route_->stats.col_add_events;
      route_->stats.cols_appended += num;
    }
  }
  return status;
}

LpReturn BeersLpBackend::deleteRowsRange(LpIndex from, LpIndex to) {
  applyPendingDrop();
  const LpIndex m0 = numRows();
  // a loaded engine workspace deletes the rows in place.
  const bool engine =
      route_->rowEventReady() && from >= 0 && to < m0 && from <= to;
  if (engine) {
    route_->prepareRowEvent();
    route_->row_del.assign(size_t(m0), 0);
    for (LpIndex i = from; i <= to; ++i) route_->row_del[size_t(i)] = 1;
  } else {
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_delete);
    dropEngineState();
  }
  const LpReturn status = standard_->deleteRowsRange(from, to);
  if (engine &&
      (status == LpReturn::kError || numRows() != m0 - (to - from + 1) ||
       !route_->deleteRows(route_->row_del))) {
    ++route_->stats.row_event_drops;
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_delete);
    dropEngineState();
  }
  return status;
}

LpReturn BeersLpBackend::deleteRowsMask(LpIndex* mask) {
  applyPendingDrop();
  const LpIndex m0 = numRows();
  const bool engine = route_->rowEventReady();
  LpIndex deleted = 0;
  if (engine) {
    route_->prepareRowEvent();
    route_->row_del.assign(size_t(m0), 0);
    for (LpIndex i = 0; i < m0; ++i)
      if (mask[i]) {
        route_->row_del[size_t(i)] = 1;
        ++deleted;
      }
  } else {
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_delete);
    dropEngineState();
  }
  const LpReturn status = standard_->deleteRowsMask(mask);
  if (engine && (status == LpReturn::kError || numRows() != m0 - deleted ||
                 !route_->deleteRows(route_->row_del))) {
    ++route_->stats.row_event_drops;
    route_->noteStructuralDrop(&BeersLpNodeStats::drops_row_delete);
    dropEngineState();
  }
  return status;
}

LpReturn BeersLpBackend::deleteColsRange(LpIndex from, LpIndex to) {
  applyPendingDrop();
  const LpIndex n0 = numCols();
  // A loaded engine workspace carries its basis across the delete, with
  // the positions of deleted basic columns given to logicals.
  LpBasis carried;
  bool engine = from >= 0 && to < n0 && from <= to;
  if (engine) {
    std::vector<uint8_t> del(size_t(n0), 0);
    for (LpIndex j = from; j <= to; ++j) del[size_t(j)] = 1;
    engine = route_->carryBasisWithout(del, carried);
  }
  if (engine)
    route_->releaseForColumnEvent();
  else
    dropEngineState();
  const LpReturn status = standard_->deleteColsRange(from, to);
  if (engine && status != LpReturn::kError &&
      numCols() == n0 - (to - from + 1) && route_->installCarried(carried)) {
    ++route_->stats.col_delete_events;
    route_->stats.cols_deleted += to - from + 1;
  }
  return status;
}

LpReturn BeersLpBackend::deleteColsMask(LpIndex* mask) {
  applyPendingDrop();
  const LpIndex n0 = numCols();
  LpBasis carried;
  std::vector<uint8_t> del(size_t(n0), 0);
  LpIndex deleted = 0;
  for (LpIndex j = 0; j < n0; ++j)
    if (mask[j]) {
      del[size_t(j)] = 1;
      ++deleted;
    }
  const bool engine = deleted > 0 && route_->carryBasisWithout(del, carried);
  if (engine)
    route_->releaseForColumnEvent();
  else
    dropEngineState();
  const LpReturn status = standard_->deleteColsMask(mask);
  if (engine && status != LpReturn::kError && numCols() == n0 - deleted &&
      route_->installCarried(carried)) {
    ++route_->stats.col_delete_events;
    route_->stats.cols_deleted += deleted;
  }
  return status;
}

// ---- Basis --------------------------------------------------------------------

LpReturn BeersLpBackend::getBasis(LpBasis& basis) const {
  if (clean_->current() && clean_->hasState()) {
    clean_->getBasis(basis);
    return LpReturn::kOk;
  }
  if (route_->live) {
    route_->live->getBasis(basis, payloadKind());
    route_->store.remember();
    return LpReturn::kOk;
  }
  const LpReturn status = standard_->getBasis(basis);
  restampHanded(basis);
  return status;
}

LpReturn BeersLpBackend::setBasis(const LpBasis& basis) {
  applyPendingDrop();
  clean_->markCold();
  clean_->setCurrent(false);
  route_->cold_current = false;
  if (route_->restore(basis)) return LpReturn::kOk;
  if (route_->live && route_->live->sameBasis(basis)) {
    route_->invalidateResult();
    return LpReturn::kOk;
  }
  // Outside the node route (no workspace, or another LP shape): the live
  // engine keeps its checkpoint before the standard basis replaces it.
  if (route_->enabled && basis.valid) route_->store.remember();
  route_->abandon();
  rememberHanded(basis);
  return standard_->setBasis(forStandard(basis));
}

bool BeersLpBackend::basisValid() const {
  return route_->live || standard_->basisValid();
}

LpBasisStatus BeersLpBackend::colBasisStatus(LpIndex col) const {
  return route_->live ? route_->live->colStatus(col)
                    : standard_->colBasisStatus(col);
}

LpBasisStatus BeersLpBackend::rowBasisStatus(LpIndex row) const {
  return route_->live ? route_->live->rowStatus(row)
                    : standard_->rowBasisStatus(row);
}

LpReturn BeersLpBackend::clearSolverState() {
  dropEngineState();
  return standard_->clearSolverState();
}

// ---- Solve ----------------------------------------------------------------------

LpReturn BeersLpBackend::solveNative(const LpSolveRequest& request,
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
  const LpCount configured_iteration_limit =
      standard_->solveDefaults().iteration_limit;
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
    const LpMethod method = standard_->resolvedMethod(request.method);
    const int64_t iterations_before = clean_->stats().iterations;
    double charged = 0;
    LpRouteRefusal rule = LpRouteRefusal::kBackend;
    if (!clean_->shaped(request, effective_iteration_limit, method,
                        !standard_->nativeSolveRequired(), rule)) {
      ++clean_->stats().not_shaped;
      lpRouteTallyEvent(clean_class, LpRouteEvent::kUnshaped);
      lpRouteTallyRefused(clean_class, rule);
      clean_->markCold();
    } else if (clean_->solve(request, native_work_stop,
                             effective_iteration_limit, method, result,
                             charged)) {
      if (charged != 0) chargeEngine(charged);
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
      // Declined: the engine's answer is that it has none (answerDeclined).
      // The lane restarts cold from the basis it reached (handed to the
      // standard backend's basis store) at its next solve.
      if (charged != 0) chargeEngine(charged);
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
      return answerDeclined(pivots, whole_start, result);
    }
  }

  // ---- Node route ----
  // It answers a shaped pair-tree / probe request, or hands it to the
  // standard solver warm from the engine's basis.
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
      standard_->nativeSolveRequired() &&
      route_->crossedBoundAnswer(
          whole_start,
          (request.hints & kLpHintAuxiliary) ? route_->aux_class
                                             : LpRouteClass::kCold,
          result))
    return LpReturn::kOk;
  // A heuristic's auxiliary LP asked to start cold (the repair LP's
  // re-solve after a warm solve without an optimum): the basis and the
  // factorization go, as the standard solver drops them for such a
  // request, and the cold route answers it from the slack basis.
  if (route_->enabled && (request.hints & kLpHintAuxiliary) &&
      request.start == LpStart::kCold && basisValid())
    clearSolverState();
  if (route_->enabled &&
      ((request.hints & kLpHintColdStart) ||
       ((request.hints & kLpHintAuxiliary) && !basisValid()))) {
    // ---- Cold route ----
    // A first solve without a basis: behind the standard backend's LP
    // presolve when the request runs with it, from the slack basis
    // otherwise.  A request the route does not take keeps the standard
    // solver's whole cold path (the live engine's basis first, if any).
    // A heuristic's auxiliary LP that holds no basis takes it as well.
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
    return LpReturn::kOk;
  }
  if (attempt.declined) {
    // Declined: no other simplex stands behind the engine.  The reached
    // basis went to the standard backend's basis store (abandon), so the
    // next solve can start from it.
    route_->afterDecline();
    return answerDeclined(attempt.attempted, whole_start, result);
  }

  // ---- Standard solver ----
  // A request no route takes (an unhinted solve, a request a shape rule
  // keeps from the engine, an interior point solve).
  const bool clean_unshaped =
      clean_->enabled() && (request.hints & kLpHintBilevelCleanup);
  // The wall the routes spent comes off the request's time limit.
  LpSolveRequest native_request = request;
  if (native_request.time_limit < kLpInf)
    native_request.time_limit = std::max(
        0.0, native_request.time_limit -
                 std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - whole_start)
                     .count());
  const std::chrono::steady_clock::time_point start =
      std::chrono::steady_clock::now();
  standard_->solve(native_request, result);
  const double seconds = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - start)
                             .count();
  lpRouteTallyBlockStandard(result.simplex_iterations);
  if (clean_unshaped) {
    lpRouteTallyIterations(clean_class, 0, 0,
                           std::max<LpCount>(0, result.simplex_iterations));
    lpRouteTallySeconds(clean_class, 0, seconds);
    // The lane restarts from this standard basis with full bounds and costs.
    clean_->markCold();
    clean_->clearEditLog();
  } else if (route_->enabled && !attempt.aux) {
    // (a heuristic class books its own standard solves, afterNative)
    route_standard_.standardSolve(result.simplex_iterations, seconds);
  }
  route_->afterNative(attempt, result, seconds);
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - whole_start)
                       .count();
  return result.call_status;
}

// The engine's answer to a request it declined: none.  The caller sees
// status kUnknown with call status kError (the standard backend's
// solve-error code as the native status), no solution, the trivial bound
// of the model's sense, and the engine's pivots as the iteration count;
// the values read as invalid until the next solve (unansweredVector).
LpReturn BeersLpBackend::answerDeclined(
    LpCount pivots, std::chrono::steady_clock::time_point whole_start,
    LpSolveResult& result) {
  result = LpSolveResult();
  result.status = LpStatus::kUnknown;
  result.call_status = LpReturn::kError;
  result.native_status = standard_->nativeStatusCode(LpStatus::kError);
  result.objective =
      objectiveSense() == LpSense::kMaximize ? kLpInf : -kLpInf;
  result.basis_valid = basisValid();
  result.simplex_iterations = std::max<LpCount>(0, pivots);
  result.ipm_iterations = 0;
  result.crossover_iterations = 0;
  result.primal_status = LpSolutionStatus::kNone;
  result.dual_status = LpSolutionStatus::kNone;
  result.max_primal_infeasibility = kLpInf;
  result.max_dual_infeasibility = kLpInf;
  result.route = LpSolveRoute::kDeclined;
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - whole_start)
                       .count();
  unanswered_ = true;
  unanswered_result_ = result;
  return result.call_status;
}

const std::vector<double>& BeersLpBackend::unansweredVector(bool cols) const {
  std::vector<double>& v = cols ? unanswered_cols_ : unanswered_rows_;
  v.assign(size_t(cols ? numCols() : numRows()), 0.0);
  return v;
}

LpReturn BeersLpBackend::currentSolveState(LpSolveResult& state) const {
  state = LpSolveResult();
  if (unanswered_) {
    state = unanswered_result_;
    state.work = state.seconds = 0;
    return LpReturn::kOk;
  }
  if (clean_->current()) {
    state = clean_->result();
    state.work = state.seconds = 0;
    return LpReturn::kOk;
  }
  if (route_->cold_current) {
    // A cold-route answer without a basis (a limit ended the reduced LP).
    state = route_->last_result;
    state.work = state.seconds = 0;
    return LpReturn::kOk;
  }
  if (route_->live) {
    if (!route_->current) return LpReturn::kWarning;
    state = route_->last_result;
    state.work = state.seconds = 0;
    return LpReturn::kOk;
  }
  return standard_->currentSolveState(state);
}

// ---- Results --------------------------------------------------------------------

bool BeersLpBackend::primalValuesValid() const {
  if (unanswered_) return false;
  if (clean_->current()) return true;
  return route_->live ? route_->current : standard_->primalValuesValid();
}

bool BeersLpBackend::dualValuesValid() const {
  if (unanswered_) return false;
  return route_->live ? route_->current : standard_->dualValuesValid();
}

const std::vector<double>& BeersLpBackend::colValues() const {
  if (unanswered_) return unansweredVector(true);
  if (clean_->current()) return clean_->colValues();
  return route_->live ? route_->live->colValues() : standard_->colValues();
}

const std::vector<double>& BeersLpBackend::colDuals() const {
  if (unanswered_) return unansweredVector(true);
  return route_->live ? route_->live->colDuals() : standard_->colDuals();
}

const std::vector<double>& BeersLpBackend::rowValues() const {
  if (unanswered_) return unansweredVector(false);
  return route_->live ? route_->live->rowValues() : standard_->rowValues();
}

const std::vector<double>& BeersLpBackend::rowDuals() const {
  if (unanswered_) return unansweredVector(false);
  return route_->live ? route_->live->rowDuals() : standard_->rowDuals();
}

double BeersLpBackend::objectiveValue() const {
  if (unanswered_) return unanswered_result_.objective;
  if (clean_->current()) return clean_->result().objective;
  if (route_->live) return route_->current ? route_->live->objective() : kLpInf;
  return standard_->objectiveValue();
}

std::vector<double>& BeersLpBackend::mutableColValues() {
  if (route_->live) {
    route_->makeUnique();
    return route_->live->mutableColValues();
  }
  return standard_->mutableColValues();
}

void BeersLpBackend::deferDualExport() {
  if (route_->live)
    route_->live->engine()->deferDualExport();
  else
    standard_->deferDualExport();
}

std::vector<double>& BeersLpBackend::mutableColDuals() {
  if (route_->live) {
    route_->makeUnique();
    return route_->live->mutableColDuals();
  }
  return standard_->mutableColDuals();
}

// ---- Optional queries ---------------------------------------------------------

LpReturn BeersLpBackend::getFarkasRay(bool& has_ray,
                                    LpSparseVector& multipliers) {
  const LpIndex num_row = numRows();
  if (unanswered_) {
    has_ray = false;
    lp_iface_beers_lp::prepareDense(num_row, multipliers);
    return LpReturn::kOk;
  }
  if (clean_->current()) {
    has_ray = false;
    lp_iface_beers_lp::prepareDense(num_row, multipliers);
    if (clean_->result().status == LpStatus::kInfeasible)
      has_ray = clean_->farkasRay(multipliers);
    return LpReturn::kOk;
  }
  if (route_->live) {
    has_ray = false;
    lp_iface_beers_lp::prepareDense(num_row, multipliers);
    // The engine's verified Farkas multipliers w = -ybar, the interface's
    // convention (the standard backend's negated dual ray).
    if (route_->current && route_->last_result.status == LpStatus::kInfeasible)
      has_ray = route_->live->engine()->farkasRay(multipliers);
    return LpReturn::kOk;
  }
  return standard_->getFarkasRay(has_ray, multipliers);
}

bool BeersLpBackend::hasFactorization() const {
  return route_->live ? route_->live->factorsUsable()
                    : standard_->hasFactorization();
}

const LpIndex* BeersLpBackend::basicHeader() const {
  if (route_->live) return route_->live->header();
  return standard_->basicHeader();
}

LpReturn BeersLpBackend::basisInverseRow(LpIndex position, LpSparseVector& row) {
  if (route_->live) {
    const LpIndex num_row = numRows();
    lp_iface_beers_lp::prepareDense(num_row, row);
    if (!route_->live->inverseRow(position, row.array.data())) {
      std::fill(row.array.begin(), row.array.end(), 0);
      return LpReturn::kError;
    }
    for (int i = 0; i < num_row; ++i)
      if (row.array[i] != 0) row.index[row.count++] = i;
    return LpReturn::kOk;
  }
  return standard_->basisInverseRow(position, row);
}

LpReturn BeersLpBackend::basisInverseRowDense(LpIndex position, double* row) {
  if (row == nullptr) return LpReturn::kError;
  if (route_->live)
    return route_->live->inverseRow(position, row) ? LpReturn::kOk
                                                 : LpReturn::kError;
  return standard_->basisInverseRowDense(position, row);
}

LpReturn BeersLpBackend::tableauRow(LpIndex position, LpSparseVector& row,
                                  const LpSparseVector* binv_row) {
  if (route_->live) {
    const LpIndex num_col = numCols();
    lp_iface_beers_lp::prepareDense(num_col, row);
    if (binv_row && (binv_row->dim != numRows() ||
                     binv_row->array.size() != size_t(numRows())))
      return LpReturn::kError;
    if (!route_->live->tableauRow(position, row.array.data(),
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

LpReturn BeersLpBackend::tableauRowDense(LpIndex position, double* row,
                                       const double* binv_row) {
  if (row == nullptr) return LpReturn::kError;
  if (route_->live)
    return route_->live->tableauRow(position, row, binv_row) ? LpReturn::kOk
                                                           : LpReturn::kError;
  return standard_->tableauRowDense(position, row, binv_row);
}

LpReturn BeersLpBackend::tableauColumn(LpIndex col, LpSparseVector& column) {
  if (route_->live) {
    const LpIndex num_row = numRows();
    lp_iface_beers_lp::prepareDense(num_row, column);
    if (!route_->live->tableauColumn(col, column.array.data())) {
      std::fill(column.array.begin(), column.array.end(), 0);
      return LpReturn::kError;
    }
    for (int i = 0; i < num_row; ++i)
      if (column.array[i] != 0) column.index[column.count++] = i;
    return LpReturn::kOk;
  }
  return standard_->tableauColumn(col, column);
}

LpReturn BeersLpBackend::setPrimalStart(LpIndex num, const double* col_values) {
  if (col_values == nullptr || num != numCols() || num <= 0)
    return LpReturn::kError;
  applyPendingDrop();
  route_->abandon();
  return standard_->setPrimalStart(num, col_values);
}

const double* BeersLpBackend::dualEdgeWeights() const {
  // The engine makes no steepest-edge claim.
  if (route_->live) return nullptr;
  return standard_->dualEdgeWeights();
}

LpReturn BeersLpBackend::saveIterate() {
  applyPendingDrop();
  if (route_->live) {
    route_->saved = route_->live;
    return LpReturn::kOk;
  }
  route_->saved.reset();
  return standard_->saveIterate();
}

LpReturn BeersLpBackend::saveIterateForHints(uint32_t hints) {
  if (!(hints & (kLpHintBilevelPairTree | kLpHintComplProbe)))
    return LpReturn::kWarning;
  applyPendingDrop();
  if (!route_->probeStateHeld()) return LpReturn::kWarning;
  if (saveIterate() != LpReturn::kOk || !route_->saved) return LpReturn::kWarning;
  return LpReturn::kOk;
}

void BeersLpBackend::leaveHintedRoute() {
  if (!route_->live) return;
  route_->live.reset();
  route_->current = false;
}

bool BeersLpBackend::hintedIterateSaved() const { return route_->saved != nullptr; }

LpReturn BeersLpBackend::restoreIterate() {
  applyPendingDrop();
  if (route_->saved) {
    route_->live = route_->saved;
    route_->current = false;
    route_->live->engine()->invalidateExports();
    return LpReturn::kOk;
  }
  route_->abandon();
  return standard_->restoreIterate();
}

void BeersLpBackend::notifyExternalChange(uint32_t changes) {
  if (changes) dropEngineState();
  LpSolverInterface::notifyExternalChange(changes);
  standard_->notifyExternalChange(changes);
}

// ---- Starts of queued nodes -----------------------------------------------------

void BeersLpBackend::keepStart(LpStartTag& tag) {
  applyPendingDrop();
  uint64_t serial;
  if (route_->startSerial(tag, serial)) route_->store.keep(serial, tag);
}

void BeersLpBackend::releaseStart(const LpStartTag& tag) {
  applyPendingDrop();
  uint64_t serial;
  if (route_->startSerial(tag, serial))
    route_->store.release(serial, tag.holder.get());
}

void BeersLpBackend::preferStart(const LpStartTag& tag) {
  // The next pair-tree node solve starts from the parent's state
  // when the start the tree reinstalled would leave a dual phase 1
  // (BeersLpRoute::parentStart).
  applyPendingDrop();
  uint64_t serial;
  if (!route_->startSerial(tag, serial)) return;
  ++route_->stats.parent_requests;
  route_->store.prefer(serial);
}

size_t BeersLpBackend::retainedBytes() const {
  return route_->store.retainedBytes();
}

bool BeersLpBackend::routesHints(uint32_t hints) const {
  // The node engine takes pair-tree, integer-tree, root, probe and
  // heuristic-search solves, the cleanup lane the cleanup and face LPs.
  const uint32_t node = kLpHintBilevelPairTree | kLpHintComplProbe |
                        kLpHintBilevelRoot | kLpHintMipTree | kLpHintDive |
                        kLpHintColdStart | kLpHintAuxiliary;
  if ((hints & node) && !route_->enabled) return false;
  if ((hints & kLpHintBilevelCleanup) && !clean_->enabled()) return false;
  return (hints & (node | kLpHintBilevelCleanup)) != 0;
}

// ---- Diagnostics and switches ---------------------------------------------------

const BeersLpNodeStats& BeersLpBackend::nodeStats() const { return route_->stats; }

beers::lp::DualSimplex* BeersLpBackend::nodeEngine() {
  return route_->ws ? &route_->ws->ds : nullptr;
}

void BeersLpBackend::setReportLevel(int level) { route_->report_level = level; }

int64_t BeersLpBackend::sharedSnapshots() const {
  return route_->stats.shared_snapshots +
         (route_->ws ? route_->ws->sharedSnapshots : 0);
}

void BeersLpBackend::enableNodeLp(bool on) {
  dropEngineState();
  route_->enabled = on;
  if (!on) clean_->setEnabled(false);
}

const BeersLpCleanupStats& BeersLpBackend::cleanupStats() const {
  return clean_->stats();
}

const beers::lp::DualSimplex* BeersLpBackend::cleanupEngine() const {
  return clean_->engine();
}

void BeersLpBackend::enableCleanup(bool on) {
  applyPendingDrop();
  clean_->drop();
  clean_->setEnabled(on);
}

bool BeersLpBackend::cleanupEnabled() const { return clean_->enabled(); }

void BeersLpBackend::setAuxiliaryClass(LpRouteClass cls) {
  if (lpRouteHeuristicClass(cls)) route_->aux_class = cls;
}

void BeersLpBackend::failColdStagesForTesting(int stages) {
  route_->test_cold_fail = stages;
}
