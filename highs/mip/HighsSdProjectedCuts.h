/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsSdProjectedCuts.h
 * @brief z-free lazy separation of a strong-duality projected cut.
 *
 * Given a template (HighsLp::bilevel_.sd_template) for the valid inequality
 *   base'v + sum_i u_i * (expr_i . x)  >=  0,
 * this separator linearizes the bilinear terms WITHOUT auxiliary z columns:
 * at the current LP point it picks, per link, the pointwise-tighter of the
 * two McCormick overestimators of u_i*(expr_i.x) (from the live u bound and
 * a valid expr bound) and assembles the single linear cut
 *   base + sum_i OE_i  >=  0.
 * The cut is valid for ANY per-link selection (each OE dominates its term),
 * so re-selecting per point is always sound; the separator adds it only
 * when violated.  No z columns, no lin_sd row, no product links enter the
 * model, so presolve is untouched and the separator self-gates -- on
 * instances where the inequality is slack nothing is added.
 *
 * Validity class: bounds from the global domain (root / separation on
 * mipdata.domain) give globally/optimality-valid cuts, pooled; node-local
 * bounds give local cuts.
 */

#ifndef MIP_HIGHS_SD_PROJECTED_CUTS_H_
#define MIP_HIGHS_SD_PROJECTED_CUTS_H_

#include "mip/HighsSeparator.h"

const std::string kSdProjectedSepaString = "Separation: SD projected";

class HighsSdProjectedCuts : public HighsSeparator {
 public:
  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;

  HighsSdProjectedCuts(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, kSdProjectedSepaString) {}
};

#endif
