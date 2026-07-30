/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsSupervalidCuts.h"

#include <vector>

#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"

void HighsSupervalidCuts::separateLpSolution(HighsLpRelaxation& lpRelaxation,
                                             HighsLpAggregator& lpAggregator,
                                             HighsTransformedLp& transLp,
                                             HighsCutPool& cutpool) {
  (void)lpAggregator;
  (void)transLp;

  // The base class does not retain the solver; separators reach it through the
  // LP relaxation, as HighsSdProjectedCuts does.
  const HighsMipSolver& mipsolver = lpRelaxation.getMipSolver();

  const auto& pairs = mipsolver.model_->bilevel_.supervalid_cap_pairs;
  if (pairs.empty()) return;
  if (!mipsolver.mipdata_) return;

  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;

  // Emit ONLY from an accepted incumbent -- see the header. The incumbent is
  // the only point at which the follower response is known optimal AND a
  // solution of that value is already held, which is what makes removing the
  // assignment safe.
  const std::vector<double>& incumbent = mipdata.incumbent;
  if (incumbent.empty()) return;

  // One cut per improving solution. upper_bound is the incumbent objective;
  // it only decreases, so a strict test both fires once per improvement and
  // never re-fires for a solution already handled.
  const double obj = mipdata.upper_bound;
  if (!(obj < last_incumbent_obj_)) return;

  // S = { v : incumbent[v] > tol }; the cut is sum_{v in S} y_{p(v)} >= 1.
  // An EMPTY S must not produce a cut: the inequality would read 0 >= 1 and
  // remove the entire space. That is not a defensive corner -- it is exactly
  // what a fully interdicted follower looks like.
  const double tol = mipsolver.options_mip_->mip_feasibility_tolerance;
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  inds.reserve(pairs.size());
  vals.reserve(pairs.size());
  const HighsInt ncol = mipsolver.model_->num_col_;
  for (const auto& fp : pairs) {
    const HighsInt v = fp.first;
    const HighsInt y = fp.second;
    if (v < 0 || v >= ncol || y < 0 || y >= ncol) return;  // stale indices
    if (v >= static_cast<HighsInt>(incumbent.size())) return;
    if (incumbent[v] > tol) {
      inds.push_back(y);
      vals.push_back(1.0);
    }
  }
  if (inds.empty()) return;

  // The pool stores rows as a'x <= rhs, so negate to express sum >= 1.
  for (double& x : vals) x = -x;
  cutpool.addCut(mipsolver, inds.data(), vals.data(),
                 static_cast<HighsInt>(inds.size()), -1.0,
                 /*integral=*/true, /*propagate=*/false,
                 /*extractCliques=*/false);

  last_incumbent_obj_ = obj;
}
