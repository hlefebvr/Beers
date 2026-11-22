/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpSolverInterface.cpp
 * @brief Non-virtual solve() and the default optional methods.
 */
#include "beers/lp_iface/LpSolverInterface.h"

#include "beers/lp_iface/LpRequestDump.h"

#include <algorithm>
#include <cmath>

LpSolverInterface::LpSolverInterface() {}

LpSolverInterface::~LpSolverInterface() {}

LpReturn LpSolverInterface::solve(const LpSolveRequest& request,
                                  LpSolveResult& result) {
  const double per_unit = nativeEffortPerUnit();
  // Read immediately before solveNative, so a relative limit counts from
  // this solve's start.
  const double effort_native_now = nativeEffort();
  const double stop_relative =
      request.work_limit < kLpInf
          ? effort_native_now + request.work_limit * per_unit
          : kLpInf;
  const double stop_absolute = request.work_deadline < kLpInf
                                   ? request.work_deadline * per_unit
                                   : kLpInf;
  const double native_work_stop = std::min(stop_relative, stop_absolute);
  // Diagnostic (BEERS_LP_DUMP): the outermost backend writes the selected
  // requests; a composite's standard backend is not outermost.
  LpRequestDumpTicket dump;
  if (delegate_owner_ == nullptr && lpRequestDumpActive())
    lpRequestDumpBefore(*this, request, dump);
  result = LpSolveResult();
  const bool work_limited =
      request.work_limit < kLpInf || request.work_deadline < kLpInf;
  if ((work_limited &&
       !honoursWorkLimit(request.method, request.crossover)) ||
      (request.interrupt != nullptr && !honoursInterrupt(request.method))) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    last_result_ = result;
    if (dump.selected) lpRequestDumpAfter(*this, result, dump);
    return LpReturn::kError;
  }
  const LpReturn status = solveNative(request, native_work_stop, result);
  result.work = (nativeEffort() - effort_native_now) / per_unit;
  last_result_ = result;
  if (dump.selected) lpRequestDumpAfter(*this, result, dump);
  return status;
}

LpReturn LpSolverInterface::reduceModel(double, LpReduction& reduction) {
  reduction = LpReduction();
  reduction.decided = LpStatus::kError;
  return LpReturn::kError;
}

LpReturn LpSolverInterface::expandReduced(const LpBasis&,
                                          const std::vector<double>&,
                                          const std::vector<double>&,
                                          const std::vector<double>&,
                                          LpBasis& basis,
                                          std::vector<double>& col_value) {
  basis.clear();
  col_value.clear();
  return LpReturn::kError;
}

LpReturn LpSolverInterface::getModel(LpModel& model) const {
  model.clear();
  model.num_col = numCols();
  model.num_row = numRows();
  model.sense = objectiveSense();
  model.offset = objectiveOffset();
  model.col_cost.resize(model.num_col);
  model.col_lower.resize(model.num_col);
  model.col_upper.resize(model.num_col);
  model.row_lower.resize(model.num_row);
  model.row_upper.resize(model.num_row);
  LpReturn status = LpReturn::kOk;
  if (model.num_col > 0) {
    status = lpWorseReturn(
        status, getColCosts(0, model.num_col - 1, model.col_cost.data()));
    status = lpWorseReturn(
        status, getColBounds(0, model.num_col - 1, model.col_lower.data(),
                             model.col_upper.data()));
  }
  if (model.num_row > 0)
    status = lpWorseReturn(
        status, getRowBounds(0, model.num_row - 1, model.row_lower.data(),
                             model.row_upper.data()));
  model.a_start.assign(1, 0);
  std::vector<LpIndex> index;
  std::vector<double> value;
  for (LpIndex col = 0; col < model.num_col; col++) {
    status = lpWorseReturn(status, getColumn(col, index, value));
    model.a_index.insert(model.a_index.end(), index.begin(), index.end());
    model.a_value.insert(model.a_value.end(), value.begin(), value.end());
    model.a_start.push_back(static_cast<LpIndex>(model.a_index.size()));
  }
  if (status == LpReturn::kError) model.clear();
  return status;
}

LpReturn LpSolverInterface::getFarkasRay(bool& has_ray,
                                         LpSparseVector& multipliers) {
  has_ray = false;
  multipliers.clear();
  return LpReturn::kWarning;
}

bool LpSolverInterface::hasFactorization() const { return false; }

const LpIndex* LpSolverInterface::basicHeader() const { return nullptr; }

LpReturn LpSolverInterface::basisInverseRow(LpIndex, LpSparseVector& row) {
  row.clear();
  return LpReturn::kWarning;
}

LpReturn LpSolverInterface::basisInverseRowDense(LpIndex position,
                                                double* row) {
  LpSparseVector sparse;
  const LpReturn status = basisInverseRow(position, sparse);
  const LpIndex num_row = numRows();
  if (row != nullptr)
    for (LpIndex i = 0; i < num_row; i++)
      row[i] = i < static_cast<LpIndex>(sparse.array.size()) ? sparse.array[i]
                                                             : 0.0;
  return row == nullptr ? LpReturn::kError : status;
}

LpReturn LpSolverInterface::tableauRow(LpIndex, LpSparseVector& row,
                                       const LpSparseVector*) {
  row.clear();
  return LpReturn::kWarning;
}

LpReturn LpSolverInterface::tableauRowDense(LpIndex position, double* row,
                                           const double* binv_row) {
  if (row == nullptr) return LpReturn::kError;
  LpSparseVector sparse;
  LpSparseVector binv;
  if (binv_row != nullptr) {
    const LpIndex num_row = numRows();
    binv.setup(num_row);
    for (LpIndex i = 0; i < num_row; i++)
      if (binv_row[i] != 0.0) {
        binv.array[i] = binv_row[i];
        binv.index[binv.count++] = i;
      }
  }
  const LpReturn status =
      tableauRow(position, sparse, binv_row != nullptr ? &binv : nullptr);
  const LpIndex num_col = numCols();
  for (LpIndex j = 0; j < num_col; j++)
    row[j] = j < static_cast<LpIndex>(sparse.array.size()) ? sparse.array[j]
                                                           : 0.0;
  return status;
}

LpReturn LpSolverInterface::tableauColumn(LpIndex, LpSparseVector& column) {
  column.clear();
  return LpReturn::kWarning;
}

LpReturn LpSolverInterface::setPrimalStart(LpIndex, const double*) {
  return LpReturn::kWarning;
}

const double* LpSolverInterface::dualEdgeWeights() const { return nullptr; }

LpReturn LpSolverInterface::saveIterate() {
  const LpReturn status = getBasis(emulated_iterate_);
  has_emulated_iterate_ =
      status != LpReturn::kError && emulated_iterate_.valid;
  return has_emulated_iterate_ ? LpReturn::kOk : LpReturn::kError;
}

LpReturn LpSolverInterface::restoreIterate() {
  if (!has_emulated_iterate_) return LpReturn::kError;
  return setBasis(emulated_iterate_);
}

LpSolveDefaults LpSolverInterface::solveDefaults() const {
  LpSolveDefaults defaults;
  defaults.dual_feasibility_tolerance = dualFeasibilityTolerance();
  return defaults;
}

bool LpSolverInterface::addExternalEffort(double) { return false; }

bool LpSolverInterface::onDelegateEvent(LpDelegateEvent) { return false; }

void LpSolverInterface::notifyExternalChange(uint32_t changes) {
  if (changes & kLpExternalChangeStructure) dropEmulatedIterate();
}

void LpSolverInterface::dropEmulatedIterate() {
  has_emulated_iterate_ = false;
  emulated_iterate_.clear();
}

bool LpSolverInterface::validIndexSet(LpIndex num, const LpIndex* set,
                                      LpIndex dim) {
  if (num < 0 || (num > 0 && set == nullptr)) return false;
  if (static_cast<LpIndex>(add_vector_marks_.size()) < dim)
    add_vector_marks_.resize(dim, -1);
  bool valid = true;
  LpIndex marked = 0;
  for (; marked < num; marked++) {
    const LpIndex i = set[marked];
    if (i < 0 || i >= dim || add_vector_marks_[i] == 0) {
      valid = false;
      break;
    }
    add_vector_marks_[i] = 0;
  }
  for (LpIndex k = 0; k < marked; k++) add_vector_marks_[set[k]] = -1;
  return valid;
}

bool LpSolverInterface::validAddVectors(LpIndex num, LpIndex num_nz,
                                        const LpIndex* start,
                                        const LpIndex* index,
                                        const double* value, LpIndex dim) {
  if (num < 0 || num_nz < 0) return false;
  if (num_nz == 0) return true;
  if (start == nullptr || index == nullptr || value == nullptr || num == 0)
    return false;
  for (LpIndex el = 0; el < num_nz; el++)
    if (!(std::fabs(value[el]) < kLpLargeMatrixValue)) return false;  // NaN too
  if (static_cast<LpIndex>(add_vector_marks_.size()) < dim)
    add_vector_marks_.resize(dim, -1);
  bool valid = true;
  LpIndex checked = 0;  // entries [0, checked) may carry marks
  for (LpIndex k = 0; k < num && valid; k++) {
    const LpIndex from = start[k];
    const LpIndex to = k + 1 < num ? start[k + 1] : num_nz;
    if (from != checked || from > to || to > num_nz) {
      // Starts must tile [0, num_nz] in order.
      valid = false;
      break;
    }
    for (LpIndex el = from; el < to; el++, checked++) {
      const LpIndex i = index[el];
      if (i < 0 || i >= dim || add_vector_marks_[i] == k) {
        valid = false;
        break;
      }
      add_vector_marks_[i] = k;
    }
  }
  // Clear the marks set (indices in range only were marked).
  for (LpIndex el = 0; el < checked; el++) {
    const LpIndex i = index[el];
    if (i >= 0 && i < dim) add_vector_marks_[i] = -1;
  }
  return valid;
}

LpReturn LpSolverInterface::saveIterateForHints(uint32_t) {
  return LpReturn::kWarning;
}

bool LpSolverInterface::hintedIterateSaved() const { return false; }

void LpSolverInterface::leaveHintedRoute() {}

void LpSolverInterface::keepStart(LpStartTag&) {}

void LpSolverInterface::releaseStart(const LpStartTag&) {}

void LpSolverInterface::preferStart(const LpStartTag&) {}

size_t LpSolverInterface::retainedBytes() const { return 0; }

bool LpSolverInterface::routesHints(uint32_t) const { return false; }
