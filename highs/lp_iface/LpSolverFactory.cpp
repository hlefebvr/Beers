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

LpNodeEngine defaultLpNodeEngine(LpBackendKind kind) {
  return kind == LpBackendKind::kHiGHS && PinAdapterConfig::get().node_lp
             ? LpNodeEngine::kPinlp
             : LpNodeEngine::kNone;
}

std::unique_ptr<LpSolverInterface> createLpSolver(LpBackendKind kind,
                                                  std::string* error) {
  return createLpSolver(kind, defaultLpNodeEngine(kind), error);
}

std::unique_ptr<LpSolverInterface> createLpSolver(LpBackendKind kind,
                                                  LpNodeEngine engine,
                                                  std::string* error) {
  if (engine == LpNodeEngine::kPinlp && kind != LpBackendKind::kHiGHS) {
    if (error)
      *error = std::string("LP node engine 'pinlp' over the '") +
               lpBackendName(kind) +
               "' backend is not available (pinlp runs over 'highs')";
    return std::unique_ptr<LpSolverInterface>();
  }
#ifdef LP_IFACE_HAVE_UPSTREAM
  if (kind == LpBackendKind::kHiGHSUpstream)
    return std::unique_ptr<LpSolverInterface>(hbs_upstream_lp_create_v1());
#endif
  if (kind == LpBackendKind::kHiGHS) {
    // pinlp over the tuned HiGHS adapter (PinlpBackend), or the adapter
    // alone.
    std::unique_ptr<LpSolverInterface> standard(new HighsLpBackend());
    if (engine != LpNodeEngine::kPinlp) return standard;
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
