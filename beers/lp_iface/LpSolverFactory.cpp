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
#include "beers/lp_iface/BeersLpCleanupLane.h"
#include "beers/lp_iface/BeersLpBackend.h"
#include "beers/lp_iface/BeersSimplex.h"

namespace {
// The engine's simplex solver for the solver objects that select it
// (bilevel_simplex_solver = beers-lp), registered with the object's hook
// when the library is loaded. This translation unit is linked whenever the
// MIP layer is (it builds every routed LP), so a static build keeps it.
struct BeersSimplexRegistration {
  BeersSimplexRegistration() { setBeersSimplexFactory(&createBeersSimplex); }
} beers_simplex_registration;
}  // namespace

LpNodeEngine defaultLpNodeEngine() { return LpNodeEngine::kBeersLp; }

std::unique_ptr<LpSolverInterface> createLpSolver() {
  return createLpSolver(defaultLpNodeEngine());
}

std::unique_ptr<LpSolverInterface> createLpSolver(LpNodeEngine engine) {
  // Beers LP over the default backend (BeersLpBackend), or the adapter alone.
  std::unique_ptr<LpSolverInterface> standard(new HighsLpBackend());
  if (engine != LpNodeEngine::kBeersLp) return standard;
  return std::unique_ptr<LpSolverInterface>(
      new BeersLpBackend(std::move(standard)));
}
