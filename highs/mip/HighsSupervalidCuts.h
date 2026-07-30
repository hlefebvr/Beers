/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsSupervalidCuts.h
 * @brief In-tree separation of the supervalid interdiction inequality.
 *
 * Given a leader assignment y* and an OPTIMAL follower response a*, with
 * S = { v : a*_v > 0 } the survivors and p(v) the leader column capping
 * follower column v, the inequality is
 *
 *     sum_{v in S} y_{p(v)}  >=  1
 *
 * "any further interdiction must hit at least one survivor". Every y' that
 * violates it leaves a* feasible, so phi(y') >= phi(y*); with the zero-sum
 * certificate the leader minimizes phi, hence no such y' can beat y*.
 * See highs/bilevel/core/supervalid_interdiction_cuts.hpp for the full
 * argument and the structural conditions, which the bilevel wrapper checks
 * before publishing model_->bilevel_.supervalid_cap_pairs.
 *
 * SUPERVALID, NOT VALID. The inequality may remove feasible and even optimal
 * assignments; it is justified only relative to a solution of value phi(y*)
 * being held. In the normal case it removes y* ITSELF, since a sensible
 * interdiction does not spend budget on nodes that survive it. That is why
 * this separator emits ONLY from an accepted incumbent: the solver already
 * holds that solution, so cutting the assignment away cannot lose it. Emitting
 * from a fractional LP point would be unsound twice over -- the follower value
 * there is not optimal, so S is wrong, and no solution of that value is held.
 *
 * The cut is globally valid in the sense the pool requires: everything it
 * removes has objective >= the incumbent that justified it, and the incumbent
 * only improves, so a pooled cut never becomes wrong later.
 */

#ifndef MIP_HIGHS_SUPERVALID_CUTS_H_
#define MIP_HIGHS_SUPERVALID_CUTS_H_

#include <limits>

#include "mip/HighsSeparator.h"

const std::string kSupervalidSepaString = "Separation: supervalid interdiction";

class HighsSupervalidCuts : public HighsSeparator {
 public:
  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;

  HighsSupervalidCuts(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, kSupervalidSepaString) {}

 private:
  // Objective of the incumbent this separator last emitted for. One cut per
  // improving solution: without this the same inequality would be rebuilt at
  // every separation round of every node while the incumbent stands.
  double last_incumbent_obj_ = std::numeric_limits<double>::infinity();
};

#endif
