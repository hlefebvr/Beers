/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsSdCapBoundCuts.h
 * @brief Lazy capacity-bound tightening of the exact-SD McCormick rows.
 *
 * The SD reformulation installs, per capped follower row, the static
 * McCormick row
 *
 *     u_v - h_v + M_v * y_v  >=  0
 *
 * with M_v a valid upper bound on the dual multiplier h_v. The globally
 * valid choice is the reachability bound M_v = W(R(v)), which on these
 * (symmetric) graphs is the whole connected component -- large enough that
 * the whole block is inert: concealing one unit of h_v costs the leader
 * only 1/M_v of budget, so the block is VACUOUS whenever
 * sum_v 1/M_v <= Phi. That is measurably the case on the open instances,
 * which is why their dual bound does not move.
 *
 * The follower dual's flow structure gives a sharper, phi-aware bound:
 *
 *     h_v <= 1 + phi(y) * max( outdeg(v) / Lambda, 1 )
 *
 * (h_v <= 1 + out_v; each leaving arc dual q_vw <= in_w <= p + t_w; and
 * Lambda*p + sum_j t_j <= phi(y) at optimality). Substituting an incumbent
 * objective Z for phi(y) makes it OPTIMALITY-valid: it holds at every y
 * with phi(y) <= Z, in particular at every optimum since phi(y*) = OPT <= Z,
 * so at least one optimum is always retained and everything removed is
 * worse than the incumbent already in hand.
 *
 * WHY LAZY. Z is not known when the model is built -- no heuristic has run
 * yet -- and it keeps improving during the search. This separator therefore
 * re-derives M'(Z) whenever the incumbent improves and emits a fresh,
 * STRICTLY STRONGER McCormick row. It never mutates the installed row: that
 * row's validity is tied to the M it was built with, and the cut pool ages
 * and re-selects rows independently. Rows are global (Z is a global
 * incumbent), so they go to the pool, not to addLocalCut.
 */

#ifndef MIP_HIGHS_SD_CAPBOUND_CUTS_H_
#define MIP_HIGHS_SD_CAPBOUND_CUTS_H_

#include <limits>
#include <vector>

#include "mip/HighsSeparator.h"

class HighsMipWorker;

const std::string kSdCapBoundSepaString = "Separation: SD capacity bound";

class HighsSdCapBoundCuts : public HighsSeparator {
 public:
  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;

  // Takes the WORKER as well as the solver: Z is read from the worker's
  // own upper_bound snapshot rather than from the shared
  // mipdata.upper_bound. addIncumbent() pushes each new bound out to every
  // worker under the solver's lock, so the snapshot is a coherent read,
  // whereas the shared field is written concurrently while separation runs.
  // A TORN read there would yield an invalid Z, and an invalid Z is a
  // wrong-answer path, not a statistics glitch.
  HighsSdCapBoundCuts(const HighsMipSolver& mipsolver,
                      const HighsMipWorker& mipworker)
      : HighsSeparator(mipsolver, kSdCapBoundSepaString),
        mipworker_(&mipworker) {}

 private:
  // Incumbent objective the last emission was derived from. Only a strict
  // improvement can yield a smaller M', so this both avoids re-deriving the
  // same rows every separation round and guarantees monotone tightening.
  double last_Z_ = std::numeric_limits<double>::infinity();
  // Smallest M' already emitted per link, so a link whose bound did not
  // actually move does not get a duplicate row.
  std::vector<double> emitted_M_;
  // Mapping generation emitted_M_ was sized against; a restart re-derives
  // the link set and invalidates the positional keying.
  HighsInt cached_generation_ = -2;
  const HighsMipWorker* mipworker_ = nullptr;
};

#endif
