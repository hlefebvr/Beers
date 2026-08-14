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

#include <map>
#include <utility>
#include <vector>

#include "mip/HighsSeparator.h"

class HighsComplementarityCuts : public HighsSeparator {
  // Adaptive kill-switch for node-cut globalization: during the probing
  // window would-be-pooled cuts are BUFFERED here, not pooled -- nothing
  // may enter the pool until the margin-death regime is known.  The regime
  // decision is AGGREGATED across workers in HighsMipSolverData
  // (globalize_attempts_/_margin_dead_/_phase_); the buffer stays
  // per-worker and flushes or discards once the shared phase is decided.
  // (rationale + incidents: docs/intersection_cuts.md)
  std::vector<std::vector<HighsInt>> gbuf_inds_;
  std::vector<std::vector<double>> gbuf_vals_;
  std::vector<double> gbuf_rhs_;
  // Bound-product cuts s/s_ub + l/l_ub <= 1 (see .cpp): the (s_ub, l_ub)
  // last emitted per pair, keyed by (is_row, id, col_l); a pair is re-emitted
  // only when one of its bounds improved meaningfully since.  col_l is part
  // of the key because one y column can carry TWO bound-aware pairs (its
  // lb-pair and its ub-pair, distinct dual columns): keyed on (is_row, id)
  // alone they share a throttle slot, and at the root -- where both residual
  // ubs equal ub - lb -- the second pair's cut was routinely suppressed.
  std::map<std::tuple<bool, HighsInt, HighsInt>, std::pair<double, double>>
      bpc_last_;

 public:
  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;

  HighsComplementarityCuts(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, "Separation: Complementarity") {}
};

#endif
