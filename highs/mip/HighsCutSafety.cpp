/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsCutSafety.cpp */

#include "mip/HighsCutSafety.h"

#include <cmath>

#include "mip/HighsDomain.h"

bool highsSafeDropTinyCoefficients(HighsInt& len, HighsInt* inds, double* vals,
                                   HighsCDouble& rhs,
                                   const HighsDomain& globaldom,
                                   double min_coeff_value) {
  // Drop coefficients that are too small to be numerically reliable, safely
  // compensating the right hand side over the global bounds. This mirrors the
  // logic in HighsCutGeneration::postprocessCut (from which it was extracted).
  for (HighsInt i = len - 1; i >= 0; --i) {
    if (vals[i] == 0.0) continue;
    if (std::abs(vals[i]) <= min_coeff_value) {
      if (vals[i] < 0) {
        double ub = globaldom.col_upper_[inds[i]];
        if (ub == kHighsInf)
          return false;
        else
          rhs -= ub * vals[i];
      } else {
        double lb = globaldom.col_lower_[inds[i]];
        if (lb == -kHighsInf)
          return false;
        else
          rhs -= lb * vals[i];
      }

      vals[i] = 0.0;
    }
  }

  // remove zeros in place
  for (HighsInt i = len - 1; i >= 0; --i) {
    if (vals[i] == 0.0) {
      --len;
      inds[i] = inds[len];
      vals[i] = vals[len];
    }
  }

  return true;
}

void highsSafeDropTinyCoefficientsOverBox(std::vector<HighsInt>& inds,
                                          std::vector<double>& vals,
                                          double& rhs, HighsCutSense sense,
                                          const std::vector<double>& box_lower,
                                          const std::vector<double>& box_upper,
                                          double tiny_tol, double max_shift) {
  // Forward walk with in-place compaction: the rhs compensations happen in
  // the caller's coefficient order (identical floating-point sequence to the
  // hand-rolled loops this replaces) and the surviving entries keep their
  // relative order.
  const HighsInt len = static_cast<HighsInt>(inds.size());
  HighsInt out = 0;
  for (HighsInt i = 0; i < len; ++i) {
    const double a = vals[i];
    if (std::abs(a) <= tiny_tol) {
      // Exactly zero: nothing to compensate (and 0 * inf would be NaN).
      if (a == 0.0) continue;
      const HighsInt c = inds[i];
      // kGe compensates at the term's box MAXIMUM, kLe at its MINIMUM (see
      // the header note on the sense-dependent direction).
      const double bound = sense == HighsCutSense::kGe
                               ? (a > 0 ? box_upper[c] : box_lower[c])
                               : (a > 0 ? box_lower[c] : box_upper[c]);
      // The compensation only exists when the bound carrying it is FINITE.
      // Testing the PRODUCT instead is not equivalent: at a bound of
      // +-kHighsInf (1e30) the product is a large but finite double, so the
      // term gets dropped against a ~1e19 rhs shift and the row -- still
      // formally valid -- becomes vacuous.  Keep the coefficient instead.
      if (std::abs(bound) < kHighsInf) {
        const double shift = a * bound;
        // max_shift == kHighsInf: accept any FINITE shift; else cap at
        // max_shift.  An unacceptable shift keeps the coefficient instead.
        const bool drop = max_shift == kHighsInf
                              ? std::abs(shift) < kHighsInf
                              : std::abs(shift) <= max_shift;
        if (drop) {
          rhs -= shift;
          continue;
        }
      }
    }
    inds[out] = inds[i];
    vals[out] = a;
    ++out;
  }
  inds.resize(out);
  vals.resize(out);
}
