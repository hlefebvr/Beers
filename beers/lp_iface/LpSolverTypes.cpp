/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpSolverTypes.cpp
 * @brief Value-type helpers of the solver-neutral LP interface.
 */
#include "beers/lp_iface/LpSolverTypes.h"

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

const char* beersLpSourceName(BeersLpSource kind) {
  switch (kind) {
    case BeersLpSource::kNone:
      return "none";
    case BeersLpSource::kDefault:
      return "default";
    case BeersLpSource::kBeersLp:
      return "beers-lp";
  }
  return "unknown";
}



