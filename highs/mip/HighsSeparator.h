/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsSeparator.h
 * @brief Base class for separators
 *
 */

#ifndef MIP_HIGHS_SEPARATOR_H_
#define MIP_HIGHS_SEPARATOR_H_

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "util/HighsInt.h"

const std::string kImplboundSepaString = "Separation: Implied bounds";
const std::string kCliqueSepaString = "Separation: Clique";
const std::string kTableauSepaString = "Separation: Tableau";
const std::string kPathAggrSepaString = "Separation: Path aggregation";
const std::string kModKSepaString = "Separation: Mod-k";

class HighsLpRelaxation;
class HighsTransformedLp;
class HighsCutPool;
class HighsLpAggregator;
class HighsMipSolver;

/// Helper class to compute single-row relaxations from the current LP
/// relaxation by substituting bounds and aggregating rows
// Wall time, calls and cuts of one separator, split by where the round ran:
// [0] the root separation loop, [1] node separation in the tree.  Reporting
// only (HighsMipSolver::cleanupSolve); nothing reads it to decide anything.
struct HighsSepaWallTally {
  int64_t calls[2] = {0, 0};
  int64_t cuts[2] = {0, 0};
  double seconds[2] = {0.0, 0.0};
};

class HighsSeparator {
 private:
  HighsInt numCutsFound;
  HighsInt numCalls;
  int clockIndex;
  std::string name_;
  // Search depth of the node whose LP is currently being separated.  Points
  // at the owning HighsSeparation's member, which refreshes it once per
  // HighsSeparation::separate() call from HighsSearch::getCurrentDepth().
  // Null (and 0) for the root separation object, which never enters the
  // tree.  Separators are per-worker, so no cross-thread sharing.
  const HighsInt* node_depth_ptr_ = nullptr;

 public:
  void setNodeDepthPtr(const HighsInt* p) { node_depth_ptr_ = p; }
  HighsInt nodeDepth() const {
    return node_depth_ptr_ ? *node_depth_ptr_ : HighsInt{0};
  }

  HighsSeparator(const HighsMipSolver& mipsolver, const std::string& name);

  virtual void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                                  HighsLpAggregator& lpAggregator,
                                  HighsTransformedLp& transLp,
                                  HighsCutPool& cutpool) = 0;

  void run(HighsLpRelaxation& lpRelaxation, HighsLpAggregator& lpAggregator,
           HighsTransformedLp& transLp, HighsCutPool& cutpool);

  HighsInt getNumCutsFound() const { return numCutsFound; }

  HighsInt getNumCalls() const { return numCalls; }

  HighsInt getClockIndex() const { return clockIndex; }

  const std::string& getName() const { return name_; }

  // Optional split of this separator's output into named sub-families.
  // getNumCutsFound() is a pool/local-row DELTA and so cannot tell apart
  // families that share one separator object -- the complementarity
  // separator emits BOTH Balas intersection cuts and bound-product cuts,
  // with different validity scope, different delivery and different
  // controls.  Separators that mix families override this to report the
  // per-family counts; they are printed as sub-lines under the family
  // total in the solving report and are NOT added into it.
  virtual std::vector<std::pair<std::string, int64_t>> cutBreakdown() const {
    return {};
  }

  // Zero the counters once they have been flushed into the aggregate
  // per-name totals (HighsMipSolverData::sepa_cut_totals_).
  virtual void resetStats() {
    numCutsFound = 0;
    numCalls = 0;
  }

  virtual ~HighsSeparator() {}
};

#endif
