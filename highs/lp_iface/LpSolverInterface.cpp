/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpSolverInterface.cpp
 * @brief Non-virtual solve() and the default optional methods.
 */
#include "lp_iface/LpSolverInterface.h"

#include <algorithm>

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
  result = LpSolveResult();
  const bool work_limited =
      request.work_limit < kLpInf || request.work_deadline < kLpInf;
  if ((work_limited && !honoursWorkLimit(request.method)) ||
      (request.interrupt != nullptr && !honoursInterrupt(request.method))) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    last_result_ = result;
    return LpReturn::kError;
  }
  const LpReturn status = solveNative(request, native_work_stop, result);
  result.work = (nativeEffort() - effort_native_now) / per_unit;
  last_result_ = result;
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

LpReturn LpSolverInterface::tableauRow(LpIndex, LpSparseVector& row,
                                       const LpSparseVector*) {
  row.clear();
  return LpReturn::kWarning;
}

LpReturn LpSolverInterface::tableauColumn(LpIndex, LpSparseVector& column) {
  column.clear();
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

void LpSolverInterface::notifyExternalChange(uint32_t changes) {
  if (changes & kLpExternalChangeStructure) dropEmulatedIterate();
}

void LpSolverInterface::dropEmulatedIterate() {
  has_emulated_iterate_ = false;
  emulated_iterate_.clear();
}
