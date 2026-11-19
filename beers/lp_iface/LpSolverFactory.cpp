/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpSolverFactory.cpp
 * @brief Backend construction.  The one neutral-API translation unit that
 * knows the concrete backend, so the neutral layer itself names none.
 */
#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/lp_iface/LpSolverInterface.h"

std::unique_ptr<LpSolverInterface> createLpSolver() {
  return std::unique_ptr<LpSolverInterface>(new HighsLpBackend());
}
