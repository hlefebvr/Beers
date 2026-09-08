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
                                   double min_coeff_value,
                                   bool keep_unbounded) {
  // Drop coefficients that are too small to be numerically reliable, safely
  // compensating the right hand side over the global bounds. This mirrors the
  // logic in HighsCutGeneration::postprocessCut (from which it was extracted).
  for (HighsInt i = len - 1; i >= 0; --i) {
    if (vals[i] == 0.0) continue;
    if (std::abs(vals[i]) <= min_coeff_value) {
      const double bound = vals[i] < 0 ? globaldom.col_upper_[inds[i]]
                                       : globaldom.col_lower_[inds[i]];
      if (bound == kHighsInf || bound == -kHighsInf) {
        // No finite bound to compensate the drop over.  Dropping is an
        // OPTIMISATION, not a requirement: keeping the coefficient leaves the
        // cut exactly as derived and is always sound, whereas failing the
        // whole call makes the caller discard a valid cut over one tiny
        // entry.  This mirrors highsSafeDropTinyCoefficientsOverBox, which
        // already keeps the coefficient when no finite extreme exists.
        if (keep_unbounded) continue;
        return false;
      }
      rhs -= bound * vals[i];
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
      const double shift = sense == HighsCutSense::kGe
                               ? (a > 0 ? a * box_upper[c] : a * box_lower[c])
                               : (a > 0 ? a * box_lower[c] : a * box_upper[c]);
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
    inds[out] = inds[i];
    vals[out] = a;
    ++out;
  }
  inds.resize(out);
  vals.resize(out);
}
