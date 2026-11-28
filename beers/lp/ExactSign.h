// Exact sign of a sum of products of doubles.
// Available under the MIT License; see LICENSE.
//
// Each product a*b is split exactly into p + e (p = fl(a*b), e = fma(a, b,
// -p)) and accumulated into a nonoverlapping floating-point expansion
// (Shewchuk's GROW-EXPANSION with zero elimination), so the sign of the
// sum is the sign of its largest component, without rounding.  Products
// whose split may not be exact (|p| below 1.2e-271 ~ 2^-900, where e can
// underflow, or above 1e301, where the sums can overflow) make the sign
// unknown.  Used only where a claim needs an exact certificate (Unbounded
// rays): the cost is O(terms x expansion length).
#ifndef BEERS_LP_EXACT_SIGN_H_
#define BEERS_LP_EXACT_SIGN_H_

#include <cfenv>
#include <cmath>
#include <limits>
#include <vector>

namespace beers { namespace lp {

class ExactSum {
 public:
  void clear() {
    e_.clear();
    unknown_ = false;
  }
  void addProduct(double a, double b) {
    if (a == 0 || b == 0) return;
    const double p = a * b;
    const double ap = std::fabs(p);
    if (!(ap >= 1.2e-271 && ap <= 1e301)) {
      unknown_ = true;
      return;
    }
    add(p);
    add(std::fma(a, b, -p));
  }
  void add(double x) {
    if (x == 0) return;
    // GROW-EXPANSION: Q + e, components kept in increasing magnitude.
    double q = x;
    size_t k = 0;
    for (size_t i = 0; i < e_.size(); ++i) {
      const double s = q + e_[i];
      const double bv = s - q;
      const double err = (q - (s - bv)) + (e_[i] - bv);
      q = s;
      if (err != 0) e_[k++] = err;
    }
    e_.resize(k);
    if (q != 0) e_.push_back(q);
    if (!std::isfinite(q)) unknown_ = true;
  }
  static bool exactArithmetic() {
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
    return false;
#else
    return std::numeric_limits<double>::is_iec559 && std::fegetround() == FE_TONEAREST;
#endif
  }
  // -1, 0, 1, or 2 when the sign could not be determined exactly: also
  // whenever the arithmetic cannot be trusted to be exact (fast-math
  // builds, a rounding mode other than to-nearest, non-IEEE doubles), as
  // the follower recession certificate refuses.
  // The sum rounded once more (the components summed from the smallest):
  // within a few ulps of the exact sum when finite.
  double value() const {
    double v = 0;
    for (double c : e_) v += c;
    return v;
  }
  int sign() const {
    if (unknown_ || !exactArithmetic()) return 2;
    if (e_.empty()) return 0;
    return e_.back() > 0 ? 1 : -1;
  }

 private:
  std::vector<double> e_;
  bool unknown_ = false;
};

}}  // namespace beers::lp

#endif  // BEERS_LP_EXACT_SIGN_H_
