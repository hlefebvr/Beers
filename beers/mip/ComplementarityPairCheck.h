/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/ComplementarityPairCheck.h
 * @brief The tolerance test of one complementarity pair in the original
 * space, shared by the feasibility checks of the MIP solver and its data.
 */
#ifndef BEERS_MIP_COMPLEMENTARITY_PAIR_CHECK_H_
#define BEERS_MIP_COMPLEMENTARITY_PAIR_CHECK_H_

#include <algorithm>
#include <cmath>

namespace beers {
namespace mip {

// ORIGINAL-SPACE complementarity pair judgement (issue #38).  A pair's
// residual side is "zero" when `value` (a column value, or a row activity
// from calculateRowValuesQuad) lies within `tol` of the pair's reference
// bound `bound`.  That is tested in exactly the rounded form of the stock
// bound tests in HighsMipSolver::solutionFeasible (`value < lower - tol`,
// `value > upper + tol`), NOT as fabs(bound - value) <= tol: where ulp(bound)
// exceeds tol (|bound| ~ 1e10 with tol = 1e-6) `bound - tol` rounds to
// bound - 1 ulp, so the bound form accepts a 1-ulp miss that the residual
// form rejects -- and a row-bound test and a row-pair test with the same tol
// then disagree on the same point.  The test is symmetric in the side, so a
// pair's at_upper flag does not enter it.  It is weakly more permissive than
// the residual form: wherever the residual form accepts, so does this one.
inline bool complResidualWithinTol(double value, double bound, double tol) {
  return !(value < bound - tol) && !(value > bound + tol);
}

// Violation of one ORIGINAL-space pair: min(|residual|, |dual|), where the
// residual is measured from the pair's reference bound on its at_upper side.
// A pair whose residual side passes complResidualWithinTol reports at most
// `tol`, so `violation <= tol` is the verdict "residual side within tol (bound
// form) OR |dual| <= tol".  Values the residual form already accepted are
// reported unchanged.
inline double complPairViolation(double value, double bound, bool at_upper,
                                 double dual, double tol) {
  const double resid = at_upper ? bound - value : value - bound;
  const double viol = std::min(std::fabs(resid), std::fabs(dual));
  if (viol > tol && complResidualWithinTol(value, bound, tol)) return tol;
  return viol;
}

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_COMPLEMENTARITY_PAIR_CHECK_H_
