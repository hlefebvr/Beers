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
