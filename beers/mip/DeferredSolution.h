/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/DeferredSolution.h
 * @brief A solution that the forked LP relaxation holds back while its
 * shared writes are deferred.
 */
#ifndef BEERS_MIP_DEFERRED_SOLUTION_H_
#define BEERS_MIP_DEFERRED_SOLUTION_H_

#include <vector>

// An incumbent candidate an LP found while its shared writes are deferred
// (parallel root probe, see HighsLpRelaxation::setDeferredSharedWrites).
// `checked`: the rounding path's point, handed to addIncumbent with its
// objective; otherwise a point for trySolution (unbounded-LP path).
struct DeferredSolution {
  std::vector<double> x;
  double objective;
  int source;
  bool checked;
};

#endif  // BEERS_MIP_DEFERRED_SOLUTION_H_
