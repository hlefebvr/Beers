/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsComplementarityCuts.h
 * @brief Balas (1971) intersection cuts for complementarity pairs.
 *
 * For LP-LP bilevel problems solved via KKT reformulation, the model has
 * column-based complementarity pairs (s_i, λ_i) requiring s_i * λ_i = 0
 * and row-based pairs (row_i, λ_i) requiring the residual of inequality
 * row_i to be complementary to λ_i.  When the LP relaxation has both pair
 * members > 0 at an optimal vertex x*, the intersection cut is the
 * supporting hyperplane of
 *   Q = {s_i > 0 AND λ_i > 0}
 * at the LP vertex (with s_i the row residual for row pairs).  Any
 * bilevel-feasible solution (with s_i=0 or λ_i=0) satisfies the cut.  No
 * integrality is needed; validity comes from the complementarity
 * disjunction alone.
 */

#ifndef MIP_HIGHS_COMPLEMENTARITY_CUTS_H_
#define MIP_HIGHS_COMPLEMENTARITY_CUTS_H_

#include "mip/HighsSeparator.h"

class HighsComplementarityCuts : public HighsSeparator {
 public:
  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;

  HighsComplementarityCuts(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, "Separation: Complementarity") {}
};

#endif
