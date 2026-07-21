/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsCutSafety.h
 * @brief Shared numerical-hygiene helpers for cut coefficient lists.
 *
 * Extracted from HighsCutGeneration::postprocessCut so that both the native
 * cut generator and the bilevel fork's injected-cut paths (seeded cuts, SD
 * projected cuts, ...) apply exactly the same tiny-coefficient cleanup.
 */

#ifndef MIP_HIGHS_CUT_SAFETY_H_
#define MIP_HIGHS_CUT_SAFETY_H_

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
bool highsSafeDropTinyCoefficients(HighsInt& len, HighsInt* inds, double* vals,
                                   HighsCDouble& rhs,
                                   const HighsDomain& globaldom,
                                   double min_coeff_value);

#endif
