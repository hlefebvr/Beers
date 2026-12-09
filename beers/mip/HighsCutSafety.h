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
///
/// The rhs is double-double and each compensation is the exact product of
/// the coefficient and the bound, so the caller rounds the right-hand side
/// once, with highsRoundCutRhs, after its last change.
void highsSafeDropTinyCoefficientsOverBox(std::vector<HighsInt>& inds,
                                          std::vector<double>& vals,
                                          HighsCDouble& rhs,
                                          HighsCutSense sense,
                                          const double* box_lower,
                                          const double* box_upper,
                                          double tiny_tol, double max_shift);
inline void highsSafeDropTinyCoefficientsOverBox(
    std::vector<HighsInt>& inds, std::vector<double>& vals, HighsCDouble& rhs,
    HighsCutSense sense, const std::vector<double>& box_lower,
    const std::vector<double>& box_upper, double tiny_tol, double max_shift) {
  highsSafeDropTinyCoefficientsOverBox(inds, vals, rhs, sense,
                                       box_lower.data(), box_upper.data(),
                                       tiny_tol, max_shift);
}

/// The double nearest to a double-double right-hand side on the side that
/// keeps the cut valid: at or below it for a'x >= rhs (kGe), at or above it
/// for a'x <= rhs (kLe).  A right-hand side that is a double already is
/// returned unchanged.  Cut code accumulates a right-hand side made of bound
/// products in HighsCDouble, with every product exact, and rounds it here
/// once: a plain double sum rounds once per term, which near bounds of 1e10
/// and above cuts off feasible points by more than the feasibility tolerance.
inline double highsRoundCutRhs(const HighsCDouble& rhs, HighsCutSense sense) {
  // Arithmetic on HighsCDouble does not keep |lo| below half an ulp of hi,
  // so renormalize first: then r is the nearest double and the remainder
  // below carries the sign of rhs - r.
  HighsCDouble x = rhs;
  x.renormalize();
  double r = double(x);
  if (!std::isfinite(r)) return r;
  // x - r is exact (two_sum), so its sign says on which side r lies.
  const double below = double(x - r);
  if (sense == HighsCutSense::kGe && below < 0.0)
    r = std::nextafter(r, -kHighsInf);
  else if (sense == HighsCutSense::kLe && below > 0.0)
    r = std::nextafter(r, kHighsInf);
  return r;
}

/// The double coefficient for the exact (double-double) coefficient of a
/// column x in [lower, upper] of a row read as  sum_j a_j x_j >= side  (kGe)
/// or  <= side  (kLe), with the rounding residual d = exact - coef paid on the
/// double-double side over the box: side -= d * x at the box point where d * x
/// is largest (kGe) or smallest (kLe).  The row with the returned coefficient
/// and the changed side then holds wherever the exact row holds inside the
/// box.  The nearest double is taken when the bound that pays for its
/// residual is finite, else the neighbouring double on the other side of the
/// exact value, whose residual has the other sign and is paid by the other
/// bound.  Returns false, with `coef` and `side` unchanged, when the exact
/// value is not a double and both bounds are infinite: no finite side makes
/// that row valid with a double coefficient.
inline bool highsRoundCoefficientOverBox(HighsCDouble exact, double lower,
                                         double upper, HighsCutSense sense,
                                         double& coef, HighsCDouble& side) {
  exact.renormalize();
  double a = double(exact);
  // Renormalized, the residual's low word is below half an ulp of its high
  // word, so resid * bound below is exact in double-double.
  HighsCDouble resid = exact - a;
  resid.renormalize();
  double d = double(resid);
  if (d == 0.0) {
    coef = a;
    return true;
  }
  // kGe pays the maximum of d * x: the upper bound for d > 0; kLe pays the
  // minimum: the lower bound for d > 0.
  auto payingBound = [&](double dr) {
    return (dr > 0) == (sense == HighsCutSense::kGe) ? upper : lower;
  };
  double bound = payingBound(d);
  if (std::abs(bound) >= kHighsInf) {
    a = std::nextafter(a, d > 0 ? kHighsInf : -kHighsInf);
    resid = exact - a;
    resid.renormalize();
    bound = payingBound(double(resid));
    if (std::abs(bound) >= kHighsInf) return false;
  }
  side -= resid * bound;
  coef = a;
  return true;
}

/// The quotient num / den on the given side of the exact quotient: at or
/// below it for kGe, at or above it for kLe (den != 0, both finite).
inline double highsRoundQuotient(double num, double den, HighsCutSense sense) {
  double q = num / den;
  if (!std::isfinite(q)) return q;
  // q - num/den has the sign of (q * den - num) * den; q * den - num is
  // exact in double-double.
  const double r = double(HighsCDouble(q) * den - num);
  const double q_minus_exact = den > 0 ? r : -r;
  if (sense == HighsCutSense::kGe && q_minus_exact > 0.0)
    q = std::nextafter(q, -kHighsInf);
  else if (sense == HighsCutSense::kLe && q_minus_exact < 0.0)
    q = std::nextafter(q, kHighsInf);
  return q;
}

/// Interval of an affine form shift + sum_k a_k x_k over boxes x_k in
/// [l_k, u_k], rounded outward: the products and the shift are summed in
/// double-double (a coefficient and the shift may be double-double
/// themselves), the lower end is rounded down and the upper end up, so
/// [lower(), upper()] encloses the form's exact range.  A side is infinite
/// as soon as one term is unbounded on it; a zero coefficient adds nothing.
class HighsBoxInterval {
 public:
  explicit HighsBoxInterval(HighsCDouble shift = 0.0)
      : lo_(shift), hi_(shift) {}
  void add(HighsCDouble a, double l, double u) {
    // Renormalized, the high word carries the sign of the value.
    a.renormalize();
    const double ad = double(a);
    if (ad == 0.0) return;
    const double at_lo = ad > 0 ? l : u;
    const double at_hi = ad > 0 ? u : l;
    if (std::abs(at_lo) >= kHighsInf)
      lo_inf_ = true;
    else
      lo_ += a * at_lo;
    if (std::abs(at_hi) >= kHighsInf)
      hi_inf_ = true;
    else
      hi_ += a * at_hi;
  }
  double lower() const {
    return lo_inf_ ? -kHighsInf : highsRoundCutRhs(lo_, HighsCutSense::kGe);
  }
  double upper() const {
    return hi_inf_ ? kHighsInf : highsRoundCutRhs(hi_, HighsCutSense::kLe);
  }

 private:
  HighsCDouble lo_, hi_;
  bool lo_inf_ = false, hi_inf_ = false;
};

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
  acc += HighsCDouble(a) * b;
  return true;
}

#endif
