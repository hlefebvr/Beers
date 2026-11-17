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
#include "lp_iface/PinCleanupLane.h"
#include "lp_iface/PinlpBackend.h"
#include "lp_iface/PinlpRoute.h"
#ifdef LP_IFACE_HAVE_CPLEX
#include "lp_iface/CplexLpBackend.h"
#endif

#ifdef LP_IFACE_HAVE_UPSTREAM
extern "C" LpSolverInterface* hbs_upstream_lp_create_v1();
#endif

bool lpBackendAvailable(LpBackendKind kind) {
  if (kind == LpBackendKind::kHiGHS) return true;
#ifdef LP_IFACE_HAVE_UPSTREAM
  if (kind == LpBackendKind::kHiGHSUpstream) return true;
#endif
#ifdef LP_IFACE_HAVE_CPLEX
  // Compiled in (CMake LP_IFACE_CPLEX=ON).  createLpSolver can still fail
  // if the CPLEX environment does not open (licence).
  if (kind == LpBackendKind::kCplex) return true;
#endif
  return false;
}

LpBackendKind defaultLpBackend() { return LpBackendKind::kHiGHS; }

std::unique_ptr<LpSolverInterface> createLpSolver(LpBackendKind kind,
                                                  std::string* error) {
#ifdef LP_IFACE_HAVE_UPSTREAM
  if (kind == LpBackendKind::kHiGHSUpstream)
    return std::unique_ptr<LpSolverInterface>(hbs_upstream_lp_create_v1());
#endif
  if (kind == LpBackendKind::kHiGHS) {
    // The default configuration: pinlp over the tuned HiGHS adapter
    // (PinlpBackend); HBS_PIN_NODE_LP=0 gives the adapter alone.
    std::unique_ptr<LpSolverInterface> standard(new HighsLpBackend());
    if (!PinAdapterConfig::get().node_lp) return standard;
    return std::unique_ptr<LpSolverInterface>(
        new PinlpBackend(std::move(standard)));
  }
#ifdef LP_IFACE_HAVE_CPLEX
  if (kind == LpBackendKind::kCplex) {
    std::unique_ptr<CplexLpBackend> cplex = CplexLpBackend::create(error);
    return std::unique_ptr<LpSolverInterface>(cplex.release());
  }
#endif
  if (error)
    *error = std::string("LP backend '") + lpBackendName(kind) +
             "' is not compiled into this build";
  return std::unique_ptr<LpSolverInterface>();
}
