/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsProductMcCormickCuts.h
 * @brief Lazy McCormick separation for registered bilinear product links.
 *
 * A product link (HighsLp::bilevel_.product) declares a column z DEFINED as
 * the product z = u * (a'x) of a column u and a linear expression a'x.  For
 * u in [uL, uH] and w := a'x in [wL, wH] the two McCormick OVERESTIMATORS
 *   z <= uH*w + wL*u - uH*wL      (needs uH < inf, wL > -inf)
 *   z <= uL*w + wH*u - uL*wH      (needs uL > -inf, wH < inf)
 * and the two underestimators bound z from the box.  This separator adds,
 * per link, only the facets VIOLATED at the current LP point, with the box
 * ALWAYS taken from the GLOBAL domain (see the CONTRACT note in the .cpp)
 * -- so the cuts sharpen automatically as globally valid bounds tighten
 * (redcost fixing on u).  It is fully generic: it needs nothing but the
 * product links, no problem-class data.
 *
 * Validity: a McCormick facet from a valid box is valid for the feasible
 * region of the relaxation restricted to that box.  The global box makes
 * every facet globally valid; root facets are pooled, node facets are added
 * as local cuts (removed on backtrack) purely as a sink choice.  Bounds
 * carried by optimality-based tightening make the cuts optimality-valid,
 * the same class as the complementarity intersection cuts.
 */

#ifndef MIP_HIGHS_PRODUCT_MCCORMICK_CUTS_H_
#define MIP_HIGHS_PRODUCT_MCCORMICK_CUTS_H_

#include <cstdint>
#include <vector>

#include "mip/HighsSeparator.h"

const std::string kProductMcCormickSepaString = "Separation: Product McCormick";

class HighsProductMcCormickCuts : public HighsSeparator {
  // Per-call dense scratch for the facet coefficient accumulation, persisted
  // across separateLpSolution calls so the heap capacity is reused (the
  // separator object is per-worker; same pattern as
  // HighsComplementarityCuts::cut_coeff_).  Between facets cut_coeff_ is
  // all-zero, cut_touch_mark_ all-clear and cut_touched_ empty.
  std::vector<double> cut_coeff_;
  std::vector<uint8_t> cut_touch_mark_;
  std::vector<HighsInt> cut_touched_;

 public:
  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;

  HighsProductMcCormickCuts(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, kProductMcCormickSepaString) {}
};

#endif
