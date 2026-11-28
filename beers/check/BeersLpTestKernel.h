// Tests of the engine's routes at the seam: an LP on its own solver object
// whose class takes the routes (as BeersObjectLp::setUpRouted builds it),
// with the routes' switches, counters and engines reachable by name.
#ifndef BEERS_CHECK_BEERS_LP_TEST_KERNEL_H_
#define BEERS_CHECK_BEERS_LP_TEST_KERNEL_H_

#include <stdexcept>

#include "beers/check/BeersTestLp.h"
#include "beers/lp_iface/BeersLpCleanupLane.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/BeersSimplex.h"

// The routes of an LP on its solver object (nullptr: its simplex solver is
// not the engine, or it has none).
inline const BeersLpRoutes* routesOf(const BeersObjectLp* lp) {
  if (lp == nullptr) return nullptr;
  const BeersSimplex* engine =
      dynamic_cast<const BeersSimplex*>(&lp->highs().simplexSolver());
  return engine ? engine->routes() : nullptr;
}
inline BeersLpRoutes* routesOf(BeersObjectLp* lp) {
  return const_cast<BeersLpRoutes*>(
      routesOf(static_cast<const BeersObjectLp*>(lp)));
}

// The node statistics of a routed test LP (a BeersLpKernel or any other
// BeersTestLp, such as a clone, whose class takes the routes).
inline const BeersLpNodeStats& nodeStatsOf(const BeersTestLp& lp) {
  const BeersLpRoutes* r = routesOf(&lp);
  if (!r) throw std::runtime_error("no routes (simplex solver not beers-lp)");
  return r->nodeStats();
}
// The node route (with the cleanup lane) on or off: the LP's class.
inline void enableNodeLp(BeersTestLp& lp, bool on) {
  BeersSimplexClass cls = lp.highs().simplexClass();
  cls.lanes = on ? (kBeersSimplexLaneStates | kBeersSimplexLaneCleanup)
                 : kBeersSimplexLaneNone;
  lp.highs().setSimplexClass(cls);
}

class BeersLpKernel : public BeersTestLp {
 public:
  // Both lanes on, as BeersObjectLp::takeEngineRoutes gives them.  The
  // engine as the solver object's simplex solver whatever the process
  // default (a test may make the built-in its references').
  BeersLpKernel() {
    setOption("bilevel_simplex_solver", "beers-lp");
    enableNodeLp(true);
  }
  BeersLpRoutes& routes() {
    BeersLpRoutes* r = routesOf(this);
    if (!r) throw std::runtime_error("no routes (simplex solver not beers-lp)");
    return *r;
  }
  const BeersLpRoutes& routes() const {
    const BeersLpRoutes* r = routesOf(this);
    if (!r) throw std::runtime_error("no routes (simplex solver not beers-lp)");
    return *r;
  }
  BeersTestLp& native() { return *this; }
  const BeersTestLp& native() const { return *this; }
  const BeersLpNodeStats& nodeStats() const { return nodeStatsOf(*this); }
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
  void enableNodeLp(bool on) { ::enableNodeLp(*this, on); }
  void enableCleanup(bool on) { enableCleanupLane(on); }
};

#endif
