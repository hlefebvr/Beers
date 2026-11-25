// The built-in simplex (HEkk) behind BeersSimplexSolver
// Available under the MIT License; see LICENSE.
#include "lp_data/HighsSimplex.h"

#include "beers/lp_iface/LpRouteTally.h"
#include "simplex/HApp.h"

HighsStatus HighsSimplex::solve(HighsLpSolverObject& solver_object,
                                BeersSimplexSolveKind /*kind*/) {
  assert(&solver_object.ekk_instance_ == &ekk_instance_);
  // Every built-in simplex solve is counted in the route tally (the
  // solving report's built-in simplex row).
  const HighsInt iterations_before =
      solver_object.highs_info_.simplex_iteration_count;
  const HighsStatus call_status = solveLpSimplex(solver_object);
  lpRouteTallyBuiltinSimplex(
      solver_object.highs_info_.simplex_iteration_count - iterations_before);
  return call_status;
}

void HighsSimplex::clear() { ekk_instance_.clear(); }

void HighsSimplex::invalidate() { ekk_instance_.invalidate(); }

void HighsSimplex::setLpName(const std::string& name) {
  ekk_instance_.lp_name_ = name;
}

bool HighsSimplex::pivotThresholdAfterSolve(double& threshold) const {
  if (!ekk_instance_.status_.initialised_for_solve) return false;
  threshold = ekk_instance_.info_.factor_pivot_threshold;
  return true;
}
