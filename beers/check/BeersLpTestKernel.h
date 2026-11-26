// Tests of the engine's routes at the seam: an LP of the HiGHS adapter whose
// solver object's class takes the routes (as createRoutedLpSolver builds
// it), with the routes' switches, counters and engines reachable by name.
#ifndef BEERS_CHECK_BEERS_LP_TEST_KERNEL_H_
#define BEERS_CHECK_BEERS_LP_TEST_KERNEL_H_

#include <stdexcept>

#include "beers/lp_iface/BeersLpCleanupLane.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "beers/lp_iface/HighsLpBackend.h"

// The routes of an LP built by the factories (null: the LP takes none).
inline BeersLpRoutes* routesOf(LpSolverInterface* lp) {
  HighsLpBackend* backend = HighsLpBackend::from(lp);
  return backend ? backend->routes() : nullptr;
}
inline const BeersLpRoutes* routesOf(const LpSolverInterface* lp) {
  const HighsLpBackend* backend = HighsLpBackend::from(lp);
  return backend ? backend->routes() : nullptr;
}
// The routes of an LP on its solver object (nullptr: its simplex solver is
// not the engine, or it has none).
inline const BeersLpRoutes* routesOf(const BeersObjectLp* lp) {
  if (lp == nullptr) return nullptr;
  const BeersSimplex* engine =
      dynamic_cast<const BeersSimplex*>(&lp->highs().simplexSolver());
  return engine ? engine->routes() : nullptr;
}

class BeersLpKernel : public HighsLpBackend {
 public:
  // Both lanes on, as createLpSolver(LpNodeEngine::kBeersLp) builds it.
  // The engine as the solver object's simplex solver whatever the
  // process default (a test may make the built-in its references').
  BeersLpKernel() {
    setHighsOptionValue("bilevel_simplex_solver", "beers-lp");
    enableNodeLp(true);
  }
  BeersLpRoutes& routes() {
    BeersLpRoutes* r = HighsLpBackend::routes();
    if (!r) throw std::runtime_error("no routes (simplex solver not beers-lp)");
    return *r;
  }
  const BeersLpRoutes& routes() const {
    const BeersLpRoutes* r = HighsLpBackend::routes();
    if (!r) throw std::runtime_error("no routes (simplex solver not beers-lp)");
    return *r;
  }
  HighsLpBackend& native() { return *this; }
  const HighsLpBackend& native() const { return *this; }
  const BeersLpNodeStats& nodeStats() const { return routes().nodeStats(); }
  beers::lp::DualSimplex* nodeEngine() { return routes().nodeEngine(); }
  int64_t sharedSnapshots() const { return routes().sharedSnapshots(); }
  const BeersLpCleanupStats& cleanupStats() const {
    return routes().cleanupStats();
  }
  const beers::lp::DualSimplex* cleanupEngine() const {
    return routes().cleanupEngine();
  }
  bool cleanupEnabled() const { return routes().cleanupEnabled(); }
  void failColdStagesForTesting(int stages) {
    routes().failColdStagesForTesting(stages);
  }
  void reportRoutes() { routes().reportRoutes(); }
  // The node route (with the cleanup lane) on or off: the LP's class.
  void enableNodeLp(bool on) {
    BeersSimplexClass cls = routeClass();
    cls.lanes = on ? (kBeersSimplexLaneStates | kBeersSimplexLaneCleanup)
                   : kBeersSimplexLaneNone;
    setRouteClass(cls);
  }
  void enableCleanup(bool on) { enableCleanupLane(on); }
};

#endif
