/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/BeersLpBackend.cpp
 * @brief The node-engine composite (BeersLpBackend.h): the routes of the LP
 * (BeersLpRoutes) over the standard backend, every edit forwarded to it.
 */
#include "beers/lp_iface/BeersLpBackend.h"

#include <algorithm>
#include <chrono>

#include "beers/lp_iface/LpRouteTally.h"

// ---- Lifecycle ------------------------------------------------------------------

BeersLpBackend::BeersLpBackend(std::unique_ptr<LpSolverInterface> standard)
    : standard_(std::move(standard)), host_(*this), routes_(host_) {
  standard_->setDelegateOwner(this);
}

BeersLpBackend::~BeersLpBackend() {
  // Owners that did not report explicitly report at destruction.
  routes_.reportRoutes();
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

uint32_t BeersLpBackend::capabilities() const {
  return standard_->capabilities();
}

std::unique_ptr<LpSolverInterface> BeersLpBackend::clone() const {
  // The standard backend clones itself (configuration, model, its basis);
  // the copy takes this composite's switches, never its engine state.  When
  // the engine or the lane holds the current state, the copy's standard
  // basis is that state's (what the copy's first solve starts from).
  BeersLpBackend* copy = new BeersLpBackend(standard_->clone());
  BeersLpRoutes& routes = const_cast<BeersLpRoutes&>(routes_);
  routes.copySwitchesTo(copy->routes_);
  const bool own_state = routes_.ownsState();
  LpBasis cloned_basis;
  getBasis(cloned_basis);
  if (own_state) {
    copy->routes_.rememberHanded(cloned_basis);
    copy->standard_->setBasis(copy->routes_.forHost(cloned_basis));
  }
  return std::unique_ptr<LpSolverInterface>(copy);
}

LpReturn BeersLpBackend::configure(const LpSettings& settings) {
  const LpSolveDefaults old = standard_->solveDefaults();
  routes_.noteTolerances(old.primal_feasibility_tolerance,
                         settings.primal_feasibility_tolerance,
                         old.dual_feasibility_tolerance,
                         settings.dual_feasibility_tolerance);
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
      routes_.dropEngineState();
      return false;
    case LpDelegateEvent::kRawRead:
    case LpDelegateEvent::kRawWrite: {
      // A mutable hand-out drops every engine state (the caller may mutate
      // the model or options before notifying the interface).
      const bool solved = routes_.synchronizeForRawAccess();
      if (event == LpDelegateEvent::kRawWrite) routes_.dropEngineState();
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

// ---- Model ----------------------------------------------------------------------

LpReturn BeersLpBackend::loadModel(const LpModel& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  routes_.dropEngineState();
  return standard_->loadModel(model);
}

LpReturn BeersLpBackend::loadModel(LpModel&& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  routes_.dropEngineState();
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
LpCount BeersLpBackend::numNonzeros() const {
  return standard_->numNonzeros();
}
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
// Every edit is noted by the routes, then forwarded.

LpReturn BeersLpBackend::changeObjectiveSense(LpSense sense) {
  routes_.dropEngineState();
  return standard_->changeObjectiveSense(sense);
}

LpReturn BeersLpBackend::changeObjectiveOffset(double offset) {
  routes_.dropEngineState();
  return standard_->changeObjectiveOffset(offset);
}

LpReturn BeersLpBackend::changeColCosts(LpIndex num, const LpIndex* cols,
                                        const double* cost) {
  routes_.noteCostEdits(num, cols);
  return standard_->changeColCosts(num, cols, cost);
}

LpReturn BeersLpBackend::changeColCostsRange(LpIndex from, LpIndex to,
                                             const double* cost) {
  routes_.noteCostEditRange(from, to);
  return standard_->changeColCostsRange(from, to, cost);
}

LpReturn BeersLpBackend::changeColBounds(LpIndex num, const LpIndex* cols,
                                         const double* lower,
                                         const double* upper) {
  routes_.noteBoundEdits(true, num, cols);
  return standard_->changeColBounds(num, cols, lower, upper);
}

LpReturn BeersLpBackend::changeColBoundsRange(LpIndex from, LpIndex to,
                                              const double* lower,
                                              const double* upper) {
  routes_.noteBoundEditRange(true, from, to);
  return standard_->changeColBoundsRange(from, to, lower, upper);
}

LpReturn BeersLpBackend::changeRowBounds(LpIndex num, const LpIndex* rows,
                                         const double* lower,
                                         const double* upper) {
  routes_.noteBoundEdits(false, num, rows);
  return standard_->changeRowBounds(num, rows, lower, upper);
}

LpReturn BeersLpBackend::changeRowBoundsRange(LpIndex from, LpIndex to,
                                              const double* lower,
                                              const double* upper) {
  routes_.noteBoundEditRange(false, from, to);
  return standard_->changeRowBoundsRange(from, to, lower, upper);
}

LpReturn BeersLpBackend::changeCoefficient(LpIndex row, LpIndex col,
                                           double value) {
  LpBasis carried;
  const LpIndex m = numRows(), n = numCols();
  const bool engine = routes_.beforeCoefficient(
      row >= 0 && row < m && col >= 0 && col < n, m, n, col, carried);
  const LpReturn status = standard_->changeCoefficient(row, col, value);
  routes_.afterCoefficient(engine, status != LpReturn::kError, carried);
  return status;
}

LpReturn BeersLpBackend::addRows(LpIndex num, const double* lower,
                                 const double* upper, LpIndex num_nz,
                                 const LpIndex* start, const LpIndex* index,
                                 const double* value) {
  // Checked first, as the standard backend checks it: a refused add changes
  // nothing, so the engine does not follow it.
  const bool valid =
      validAddVectors(num, num_nz, start, index, value, numCols());
  const LpIndex m0 = numRows();
  const bool engine = routes_.beforeRowAdd(valid, m0, numCols());
  if (!valid) return LpReturn::kError;
  const LpReturn status =
      standard_->addRows(num, lower, upper, num_nz, start, index, value);
  routes_.afterRowAdd(engine,
                      status != LpReturn::kError && numRows() == m0 + num, num,
                      lower, upper, num_nz, start, index, value);
  return status;
}

LpReturn BeersLpBackend::addCols(LpIndex num, const double* cost,
                                 const double* lower, const double* upper,
                                 LpIndex num_nz, const LpIndex* start,
                                 const LpIndex* index, const double* value) {
  // Checked first, as the standard backend checks it: a refused add
  // changes nothing.
  const bool valid = num > 0 && lower && upper &&
                     validAddVectors(num, num_nz, start, index, value,
                                     numRows());
  LpBasis carried;
  const LpIndex n0 = numCols();
  const bool engine = routes_.beforeColAdd(valid, numRows(), n0, carried);
  const LpReturn status = standard_->addCols(num, cost, lower, upper, num_nz,
                                             start, index, value);
  routes_.afterColAdd(engine,
                      status != LpReturn::kError && numCols() == n0 + num,
                      carried, num, lower, upper);
  return status;
}

LpReturn BeersLpBackend::deleteRowsRange(LpIndex from, LpIndex to) {
  const LpIndex m0 = numRows();
  std::vector<uint8_t> del;
  if (from >= 0 && to < m0 && from <= to) {
    del.assign(size_t(m0), 0);
    for (LpIndex i = from; i <= to; ++i) del[size_t(i)] = 1;
  }
  const bool engine = routes_.beforeRowDelete(m0, numCols(), del);
  const LpReturn status = standard_->deleteRowsRange(from, to);
  routes_.afterRowDelete(engine, status != LpReturn::kError &&
                                     numRows() == m0 - (to - from + 1));
  return status;
}

LpReturn BeersLpBackend::deleteRowsMask(LpIndex* mask) {
  const LpIndex m0 = numRows();
  std::vector<uint8_t> del(size_t(m0), 0);
  LpIndex deleted = 0;
  for (LpIndex i = 0; i < m0; ++i)
    if (mask[i]) {
      del[size_t(i)] = 1;
      ++deleted;
    }
  const bool engine = routes_.beforeRowDelete(m0, numCols(), del);
  const LpReturn status = standard_->deleteRowsMask(mask);
  routes_.afterRowDelete(
      engine, status != LpReturn::kError && numRows() == m0 - deleted);
  return status;
}

LpReturn BeersLpBackend::deleteColsRange(LpIndex from, LpIndex to) {
  const LpIndex n0 = numCols();
  LpBasis carried;
  std::vector<uint8_t> del;
  if (from >= 0 && to < n0 && from <= to) {
    del.assign(size_t(n0), 0);
    for (LpIndex j = from; j <= to; ++j) del[size_t(j)] = 1;
  }
  const bool engine = routes_.beforeColDelete(numRows(), del, carried);
  const LpReturn status = standard_->deleteColsRange(from, to);
  routes_.afterColDelete(
      engine,
      status != LpReturn::kError && numCols() == n0 - (to - from + 1),
      carried, to - from + 1);
  return status;
}

LpReturn BeersLpBackend::deleteColsMask(LpIndex* mask) {
  const LpIndex n0 = numCols();
  LpBasis carried;
  std::vector<uint8_t> del(size_t(n0), 0);
  LpIndex deleted = 0;
  for (LpIndex j = 0; j < n0; ++j)
    if (mask[j]) {
      del[size_t(j)] = 1;
      ++deleted;
    }
  const bool engine = routes_.beforeColDelete(numRows(), del, carried);
  const LpReturn status = standard_->deleteColsMask(mask);
  routes_.afterColDelete(
      engine, status != LpReturn::kError && numCols() == n0 - deleted,
      carried, deleted);
  return status;
}

// ---- Basis --------------------------------------------------------------------

LpReturn BeersLpBackend::getBasis(LpBasis& basis) const {
  if (routes_.holdsBasis()) {
    routes_.getBasis(basis);
    return LpReturn::kOk;
  }
  const LpReturn status = standard_->getBasis(basis);
  routes_.restampHanded(basis);
  return status;
}

LpReturn BeersLpBackend::setBasis(const LpBasis& basis) {
  if (routes_.setBasis(basis)) return LpReturn::kOk;
  return standard_->setBasis(routes_.forHost(basis));
}

bool BeersLpBackend::basisValid() const { return routes_.basisValid(); }

LpBasisStatus BeersLpBackend::colBasisStatus(LpIndex col) const {
  return routes_.hasLive() ? routes_.colBasisStatus(col)
                           : standard_->colBasisStatus(col);
}

LpBasisStatus BeersLpBackend::rowBasisStatus(LpIndex row) const {
  return routes_.hasLive() ? routes_.rowBasisStatus(row)
                           : standard_->rowBasisStatus(row);
}

LpReturn BeersLpBackend::clearSolverState() {
  routes_.dropEngineState();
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
  BeersLpRoutes::HostSolve host_solve;
  const BeersLpRoutes::Outcome outcome =
      routes_.solve(request, native_work_stop, result, host_solve);
  if (outcome != BeersLpRoutes::Outcome::kNotTaken) return result.call_status;
  // The wall the routes spent comes off the request's time limit.
  LpSolveRequest native_request = request;
  native_request.time_limit =
      BeersLpRoutes::hostTimeLimit(request, host_solve);
  const std::chrono::steady_clock::time_point start =
      std::chrono::steady_clock::now();
  standard_->solve(native_request, result);
  const double seconds = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - start)
                             .count();
  routes_.afterHostSolve(host_solve, result, seconds);
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - host_solve.whole_start)
                       .count();
  return result.call_status;
}

LpReturn BeersLpBackend::currentSolveState(LpSolveResult& state) const {
  if (routes_.answersSolveState()) return routes_.currentSolveState(state);
  return standard_->currentSolveState(state);
}

// ---- Results --------------------------------------------------------------------

bool BeersLpBackend::primalValuesValid() const {
  bool valid = false;
  return routes_.primalValuesValid(valid) ? valid
                                          : standard_->primalValuesValid();
}

bool BeersLpBackend::dualValuesValid() const {
  bool valid = false;
  return routes_.dualValuesValid(valid) ? valid : standard_->dualValuesValid();
}

const std::vector<double>& BeersLpBackend::colValues() const {
  const std::vector<double>* v = routes_.vector(0);
  return v ? *v : standard_->colValues();
}

const std::vector<double>& BeersLpBackend::colDuals() const {
  const std::vector<double>* v = routes_.vector(1);
  return v ? *v : standard_->colDuals();
}

const std::vector<double>& BeersLpBackend::rowValues() const {
  const std::vector<double>* v = routes_.vector(2);
  return v ? *v : standard_->rowValues();
}

const std::vector<double>& BeersLpBackend::rowDuals() const {
  const std::vector<double>* v = routes_.vector(3);
  return v ? *v : standard_->rowDuals();
}

double BeersLpBackend::objectiveValue() const {
  double value = 0;
  return routes_.objectiveValue(value) ? value : standard_->objectiveValue();
}

std::vector<double>& BeersLpBackend::mutableColValues() {
  std::vector<double>* v = routes_.mutableVector(0);
  return v ? *v : standard_->mutableColValues();
}

std::vector<double>& BeersLpBackend::mutableColDuals() {
  std::vector<double>* v = routes_.mutableVector(1);
  return v ? *v : standard_->mutableColDuals();
}

void BeersLpBackend::deferDualExport() {
  if (!routes_.deferDualExport()) standard_->deferDualExport();
}

// ---- Optional queries ---------------------------------------------------------

LpReturn BeersLpBackend::getFarkasRay(bool& has_ray,
                                      LpSparseVector& multipliers) {
  if (routes_.getFarkasRay(has_ray, multipliers)) return LpReturn::kOk;
  return standard_->getFarkasRay(has_ray, multipliers);
}

bool BeersLpBackend::hasFactorization() const {
  bool has = false;
  return routes_.hasFactorization(has) ? has : standard_->hasFactorization();
}

const LpIndex* BeersLpBackend::basicHeader() const {
  if (routes_.hasLive()) return routes_.basicHeader();
  return standard_->basicHeader();
}

LpReturn BeersLpBackend::basisInverseRow(LpIndex position,
                                         LpSparseVector& row) {
  LpReturn status = LpReturn::kOk;
  if (routes_.basisInverseRow(position, row, status)) return status;
  return standard_->basisInverseRow(position, row);
}

LpReturn BeersLpBackend::basisInverseRowDense(LpIndex position, double* row) {
  if (row == nullptr) return LpReturn::kError;
  LpReturn status = LpReturn::kOk;
  if (routes_.basisInverseRowDense(position, row, status)) return status;
  return standard_->basisInverseRowDense(position, row);
}

LpReturn BeersLpBackend::tableauRow(LpIndex position, LpSparseVector& row,
                                    const LpSparseVector* binv_row) {
  LpReturn status = LpReturn::kOk;
  if (routes_.tableauRow(position, row, binv_row, status)) return status;
  return standard_->tableauRow(position, row, binv_row);
}

LpReturn BeersLpBackend::tableauRowDense(LpIndex position, double* row,
                                         const double* binv_row) {
  if (row == nullptr) return LpReturn::kError;
  LpReturn status = LpReturn::kOk;
  if (routes_.tableauRowDense(position, row, binv_row, status)) return status;
  return standard_->tableauRowDense(position, row, binv_row);
}

LpReturn BeersLpBackend::tableauColumn(LpIndex col, LpSparseVector& column) {
  LpReturn status = LpReturn::kOk;
  if (routes_.tableauColumn(col, column, status)) return status;
  return standard_->tableauColumn(col, column);
}

LpReturn BeersLpBackend::setPrimalStart(LpIndex num,
                                        const double* col_values) {
  if (col_values == nullptr || num != numCols() || num <= 0)
    return LpReturn::kError;
  routes_.abandonLive();
  return standard_->setPrimalStart(num, col_values);
}

const double* BeersLpBackend::dualEdgeWeights() const {
  // The engine makes no steepest-edge claim.
  if (routes_.noDualEdgeWeights()) return nullptr;
  return standard_->dualEdgeWeights();
}

LpReturn BeersLpBackend::saveIterate() {
  if (routes_.saveIterate()) return LpReturn::kOk;
  return standard_->saveIterate();
}

LpReturn BeersLpBackend::saveIterateForHints(uint32_t hints) {
  return routes_.saveIterateForHints(hints);
}

void BeersLpBackend::leaveHintedRoute() { routes_.leaveLive(); }

bool BeersLpBackend::hintedIterateSaved() const {
  return routes_.hintedIterateSaved();
}

LpReturn BeersLpBackend::restoreIterate() {
  if (routes_.restoreIterate()) return LpReturn::kOk;
  return standard_->restoreIterate();
}

void BeersLpBackend::notifyExternalChange(uint32_t changes) {
  if (changes) routes_.dropEngineState();
  LpSolverInterface::notifyExternalChange(changes);
  standard_->notifyExternalChange(changes);
}

// ---- Starts of queued nodes -----------------------------------------------------

void BeersLpBackend::keepStart(LpStartTag& tag) { routes_.keepStart(tag); }

void BeersLpBackend::releaseStart(const LpStartTag& tag) {
  routes_.releaseStart(tag);
}

void BeersLpBackend::preferStart(const LpStartTag& tag) {
  routes_.preferStart(tag);
}

size_t BeersLpBackend::retainedBytes() const {
  return routes_.retainedBytes();
}

bool BeersLpBackend::routesHints(uint32_t hints) const {
  return routes_.routesHints(hints);
}
