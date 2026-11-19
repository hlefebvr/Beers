/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/HighsCutSafety.h
 * @brief Shared numerical-hygiene helpers for cut coefficient lists.
 *
 * Extracted from HighsCutGeneration::postprocessCut so that both the native
 * cut generator and the bilevel fork's injected-cut paths (seeded cuts, SD
 * projected cuts, ...) apply exactly the same tiny-coefficient cleanup.
 */

#ifndef MIP_HIGHS_CUT_SAFETY_H_
#define MIP_HIGHS_CUT_SAFETY_H_

#include <cmath>
#include <vector>

#include "lp_data/HConst.h"
#include "beers/mip/HighsCutSense.h"
#include "util/HighsCDouble.h"
#include "util/HighsInt.h"

class HighsDomain;

/// Drop coefficients whose absolute value is <= min_coeff_value from the
/// inequality a'x <= rhs, compensating the right hand side safely over the
/// given global domain: a dropped negative coefficient is compensated at the
/// column's upper bound, a dropped positive coefficient at its lower bound, so
/// the resulting cut remains valid everywhere the original was. Returns false
/// (leaving the arrays in a partially modified state) if compensation would
/// require an infinite bound -- the caller must then discard the cut. On
/// success the surviving coefficients are compacted to the front and \p len is
/// updated to the new support size.
///
/// This performs ONLY the safe drop + compaction. It does not compute the
/// integral-support flag or any other postprocessing (those remain the
/// responsibility of the specific caller).
/// NOTE the drop compensates the rhs by bound * coefficient, so a tiny
/// coefficient on a LARGE bound still moves the cut a long way and can erase
/// its violation.  Callers whose cuts live on large-bound columns should skip
/// the drop entirely rather than tune the threshold (see
/// HighsCutGeneration::finalizeAndAddCut's skipTinyDrop).
bool highsSafeDropTinyCoefficients(HighsInt& len, HighsInt* inds, double* vals,
                                   HighsCDouble& rhs,
                                   const HighsDomain& globaldom,
                                   double min_coeff_value);

/// Drop-tiny-coefficient-with-rhs-compensation policy shared by the bilevel
/// separators (complementarity intersection cuts, SD projected cuts,
/// McCormick cuts), which all hand-copied it before.  Walks the sparse cut
/// (inds, vals, rhs) FORWARD in the caller's order, so the floating-point
/// sequence of rhs compensations is exactly the caller's, and compacts the
/// survivors in place preserving order.
///
/// Per coefficient a on column c:
///  - |a| > tiny_tol: kept untouched;
///  - a == 0: dropped with no compensation (evaluating 0 * inf would be NaN);
///  - otherwise the drop must weaken the rhs by the term's extreme over the
///    caller's box [box_lower, box_upper] -- its MAXIMUM for a kGe cut
///    (sum_{i!=c} a_i x_i = a'x - a*x_c >= rhs - max_box(a*x_c)), its MINIMUM
///    for a kLe cut -- and the coefficient is dropped (rhs -= shift) only when
///    that shift is acceptable, else KEPT (sound and exact).
///
/// The acceptance threshold is the deliberate semantic difference between the
/// call sites, so it is a parameter: max_shift == kHighsInf accepts ANY
/// finite shift (an infinite shift, i.e. no finite extreme in the needed
/// direction, always keeps the coefficient); a finite max_shift accepts only
/// |shift| <= max_shift (e.g. feastol: the shift cannot move any feasibility
/// verdict).  The box source (global domain vs node LP bounds) is likewise
/// the caller's choice -- do NOT unify it here.
void highsSafeDropTinyCoefficientsOverBox(std::vector<HighsInt>& inds,
                                          std::vector<double>& vals,
                                          double& rhs, HighsCutSense sense,
                                          const double* box_lower,
                                          const double* box_upper,
                                          double tiny_tol, double max_shift);
inline void highsSafeDropTinyCoefficientsOverBox(
    std::vector<HighsInt>& inds, std::vector<double>& vals, double& rhs,
    HighsCutSense sense, const std::vector<double>& box_lower,
    const std::vector<double>& box_upper, double tiny_tol, double max_shift) {
  highsSafeDropTinyCoefficientsOverBox(inds, vals, rhs, sense,
                                       box_lower.data(), box_upper.data(),
                                       tiny_tol, max_shift);
}

/// Inf-guarded accumulation of one term a * x, x in [lo, up], into a running
/// interval [acc_lo, acc_hi] enclosing a'x over a box.  Extracted from the
/// hand-rolled loops in the SD projected-cut separator (since deleted) with
/// their exact guard semantics:
///  - a == 0 contributes nothing (evaluating 0 * inf bound would be NaN);
///  - a side saturates to -/+kHighsInf as soon as the term's contribution on
///    that side is infinite, or the accumulator already is.
inline void highsIntervalAddBoxedTerm(double a, double lo, double up,
                                      double& acc_lo, double& acc_hi) {
  if (a == 0.0) return;  // 0 * inf bound would be NaN
  const double lo_t = a > 0 ? a * lo : a * up;
  const double hi_t = a > 0 ? a * up : a * lo;
  acc_lo = (std::abs(lo_t) >= kHighsInf || std::abs(acc_lo) >= kHighsInf)
               ? -kHighsInf
               : acc_lo + lo_t;
  acc_hi = (std::abs(hi_t) >= kHighsInf || std::abs(acc_hi) >= kHighsInf)
               ? kHighsInf
               : acc_hi + hi_t;
}

/// One-sided exact counterpart (HighsComplementarityCuts's
/// rowResidualUpperBound): adds to acc the term's minimum (want_min == true)
/// or maximum over x in [lo, up] in exact HighsCDouble arithmetic.  Returns
/// false when the selected bound is infinite -- the side is unbounded and the
/// caller must give up on the accumulation.  Deliberately NO a == 0
/// short-circuit: the original guard bails on an infinite selected bound even
/// for a zero coefficient, and this helper preserves that verdict exactly (no
/// NaN can arise, since the bound is checked before the multiplication).
inline bool highsIntervalAddBoxedTermExact(double a, double lo, double up,
                                           bool want_min, HighsCDouble& acc) {
  const double b = (a > 0) == want_min ? lo : up;
  if (b <= -kHighsInf || b >= kHighsInf) return false;
  acc += a * b;
  return true;
}

#endif
