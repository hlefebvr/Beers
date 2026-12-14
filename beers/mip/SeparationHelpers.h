/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/SeparationHelpers.h
 * @brief Free helpers of the forked separation: whether the generic MIP
 * separators run, and the node-depth statistics of the separation rounds.
 */
#ifndef BEERS_MIP_SEPARATION_HELPERS_H_
#define BEERS_MIP_SEPARATION_HELPERS_H_

#include <atomic>
#include <cstdlib>

#include "mip/HighsMipSolver.h"

namespace beers {
namespace mip {

// Do the generic MIP separators (tableau, path aggregation, mod-k, implied
// bounds, cliques) run on this model?  Always without complementarity pairs;
// with pairs only under the exact strong-duality rows of a leader whose
// linking columns are binary, declared or implied
// (BilevelAnnotations::sd_exact_rows).
//
// Not in a sub-MIP of such a model, whether or not its presolve left any
// pair: a sub-MIP heuristic is budgeted in LP iterations, and the
// separators' own work on the product-column rows is outside that budget.
inline bool genericSeparation(const HighsMipSolver& mipsolver) {
  const bool exact_rows = mipsolver.orig_model_->bilevel_.sd_exact_rows;
  if (exact_rows && mipsolver.submip) return false;
  const bool compl_mode = !mipsolver.model_->bilevel_.pairs.empty() ||
                          !mipsolver.model_->bilevel_.row_pairs.empty();
  return !compl_mode || exact_rows;
}

// The log2(depth) bucket of the depth statistics (BEERS_DEPTHSTAT=1): of the
// separation rounds (DepthStat below) and of the node cuts
// (ComplementarityCuts.cpp).
inline int depthBucket(HighsInt d) {
  if (d <= 0) return 0;
  int b = 1;
  while ((HighsInt{1} << b) <= d && b < 12) ++b;
  return b;  // 1 -> depth 1, 2 -> 2..3, 3 -> 4..7, ...
}
// TEMPORARY INSTRUMENTATION (BEERS_DEPTHSTAT=1): where in the tree do node
// separation rounds happen, and where do they actually lift the node LP
// bound?  Bucketed by log2(depth).  Counts main-solve node rounds only.
struct DepthStat {
  const bool enabled = std::getenv("BEERS_DEPTHSTAT") != nullptr;
  std::atomic<long> rounds[13];
  std::atomic<long> improving[13];
  std::atomic<long> maxdepth{0};
  // Round-loop shape: how many separate() calls and how many of them ran
  // more than one separationRound.
  std::atomic<long> calls{0}, multi{0}, looprounds{0};
  DepthStat() {
    for (int i = 0; i < 13; ++i) {
      rounds[i].store(0);
      improving[i].store(0);
    }
  }
  ~DepthStat();
};
extern DepthStat dstat;

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_SEPARATION_HELPERS_H_
