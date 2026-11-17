/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpSolverTypes.cpp
 * @brief Value-type helpers of the solver-neutral LP interface.
 */
#include "lp_iface/LpSolverTypes.h"

bool lpBoundsValid(double lower, double upper) {
  return lower < kLpInfiniteBound && upper > -kLpInfiniteBound;
}

bool lpBoundsValid(LpIndex num, const double* lower, const double* upper) {
  if (num <= 0) return true;
  if (lower == nullptr || upper == nullptr) return false;
  for (LpIndex k = 0; k < num; k++)
    if (!lpBoundsValid(lower[k], upper[k])) return false;
  return true;
}

LpReturn lpWorseReturn(LpReturn a, LpReturn b) {
  return static_cast<int>(a) >= static_cast<int>(b) ? a : b;
}

bool LpModel::consistent() const {
  if (num_col < 0 || num_row < 0) return false;
  const size_t nc = static_cast<size_t>(num_col);
  const size_t nr = static_cast<size_t>(num_row);
  if (col_cost.size() != nc || col_lower.size() != nc ||
      col_upper.size() != nc || row_lower.size() != nr ||
      row_upper.size() != nr || a_start.size() != nc + 1)
    return false;
  if (a_start[0] != 0) return false;
  for (size_t j = 0; j < nc; j++)
    if (a_start[j + 1] < a_start[j]) return false;
  const size_t nnz = static_cast<size_t>(a_start[nc]);
  if (a_index.size() != nnz || a_value.size() != nnz) return false;
  for (size_t k = 0; k < nnz; k++)
    if (a_index[k] < 0 || a_index[k] >= num_row) return false;
  return true;
}

void LpModel::clear() {
  num_col = 0;
  num_row = 0;
  sense = LpSense::kMinimize;
  offset = 0.0;
  col_cost.clear();
  col_lower.clear();
  col_upper.clear();
  row_lower.clear();
  row_upper.clear();
  a_start.clear();
  a_index.clear();
  a_value.clear();
}

void LpBasis::clear() {
  valid = false;
  exact = false;
  col_status.clear();
  row_status.clear();
  payload_backend = LpBackendKind::kNone;
  payload_values.clear();
  payload_tags[0] = -1;
  payload_tags[1] = -1;
}

void LpSparseVector::setup(LpIndex dimension) {
  dim = dimension;
  count = 0;
  array.assign(dimension, 0.0);
  index.assign(dimension, 0);
}

void LpSparseVector::clear() {
  for (LpIndex k = 0; k < count; k++) array[index[k]] = 0.0;
  count = 0;
}

const char* lpStatusToString(LpStatus status) {
  switch (status) {
    case LpStatus::kNotSolved:
      return "Not solved";
    case LpStatus::kOptimal:
      return "Optimal";
    case LpStatus::kInfeasible:
      return "Infeasible";
    case LpStatus::kUnbounded:
      return "Unbounded";
    case LpStatus::kUnboundedOrInfeasible:
      return "Unbounded or infeasible";
    case LpStatus::kObjectiveCutoff:
      return "Objective cutoff";
    case LpStatus::kIterationLimit:
      return "Iteration limit";
    case LpStatus::kTimeLimit:
      return "Time limit";
    case LpStatus::kWorkLimit:
      return "Work limit";
    case LpStatus::kInterrupted:
      return "Interrupted";
    case LpStatus::kUnknown:
      return "Unknown";
    case LpStatus::kError:
      return "Error";
  }
  return "Unrecognised LP status";
}

const char* lpBackendName(LpBackendKind kind) {
  switch (kind) {
    case LpBackendKind::kNone:
      return "none";
    case LpBackendKind::kHiGHS:
      return "highs";
    case LpBackendKind::kCplex:
      return "cplex";
    case LpBackendKind::kHiGHSUpstream:
      return "highs-upstream";
    case LpBackendKind::kPinlp:
      return "pinlp";
  }
  return "unknown";
}

const char* lpNodeEngineName(LpNodeEngine engine) {
  return engine == LpNodeEngine::kPinlp ? "pinlp" : "none";
}

bool lpNodeEngineFromString(const std::string& name, LpNodeEngine& engine) {
  if (name == "pinlp") {
    engine = LpNodeEngine::kPinlp;
    return true;
  }
  if (name == "none") {
    engine = LpNodeEngine::kNone;
    return true;
  }
  return false;
}

bool lpBackendFromString(const std::string& name, LpBackendKind& kind) {
  if (name == "highs") {
    kind = LpBackendKind::kHiGHS;
    return true;
  }
  if (name == "highs-upstream") {
    kind = LpBackendKind::kHiGHSUpstream;
    return true;
  }
  if (name == "cplex") {
    kind = LpBackendKind::kCplex;
    return true;
  }
  return false;
}
