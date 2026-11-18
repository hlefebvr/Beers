/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpSolverFactory.cpp
 * @brief Backend construction.  The one neutral-API translation unit that
 * knows the concrete backend, so the neutral layer itself names none.
 */
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"
#include "lp_iface/PinCleanupLane.h"
#include "lp_iface/PinlpBackend.h"
#include "lp_iface/PinlpRoute.h"

LpNodeEngine defaultLpNodeEngine() {
  return PinAdapterConfig::get().node_lp ? LpNodeEngine::kPinlp
                                         : LpNodeEngine::kNone;
}

std::unique_ptr<LpSolverInterface> createLpSolver() {
  return createLpSolver(defaultLpNodeEngine());
}

std::unique_ptr<LpSolverInterface> createLpSolver(LpNodeEngine engine) {
  // pinlp over the default backend (PinlpBackend), or the adapter alone.
  std::unique_ptr<LpSolverInterface> standard(new HighsLpBackend());
  if (engine != LpNodeEngine::kPinlp) return standard;
  return std::unique_ptr<LpSolverInterface>(
      new PinlpBackend(std::move(standard)));
}
