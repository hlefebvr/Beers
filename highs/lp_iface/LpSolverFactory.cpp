/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpSolverFactory.cpp
 * @brief Backend selection.  The one neutral-API translation unit that
 * knows the concrete backends, so the neutral layer itself names none.
 */
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"

bool lpBackendAvailable(LpBackendKind kind) {
  // kNone and kCplex (stage 5) are not compiled in.
  return kind == LpBackendKind::kHiGHS;
}

LpBackendKind defaultLpBackend() { return LpBackendKind::kHiGHS; }

std::unique_ptr<LpSolverInterface> createLpSolver(LpBackendKind kind,
                                                  std::string* error) {
  if (kind == LpBackendKind::kHiGHS)
    return std::unique_ptr<LpSolverInterface>(new HighsLpBackend());
  if (error)
    *error = std::string("LP backend '") + lpBackendName(kind) +
             "' is not compiled into this build";
  return std::unique_ptr<LpSolverInterface>();
}
