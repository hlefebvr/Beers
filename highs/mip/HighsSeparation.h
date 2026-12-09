/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HIGHS_SEPARATION_H_
#define HIGHS_SEPARATION_H_

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsSeparator.h"

class HighsMipSolver;
class HighsMipWorker;
class HighsImplications;
class HighsCliqueTable;

class HighsSeparation {
 public:
  HighsInt separationRound(HighsDomain& propdomain,
                           HighsLpRelaxation::Status& status);

  void separate(HighsDomain& propdomain);

  void setLpRelaxation(HighsLpRelaxation* lp) { this->lp = lp; }

  HighsSeparation(HighsMipWorker& mipworker);

  // Fold every separator's (cuts, calls) counters into the aggregate
  // per-name totals on HighsMipSolverData and zero them, so the totals
  // stay exact across the root separation object and the per-worker ones.
  void flushCutStats();

  ~HighsSeparation();

 private:
  HighsMipWorker& mipworker_;
  // Depth of the node currently being separated; refreshed at the top of
  // separate() and read by the separators through setNodeDepthPtr().
  HighsInt cur_node_depth_ = 0;
  // True while separate() (node separation) drives the rounds; the root
  // loop calls separationRound directly.  Selects the tally slot below.
  bool node_separation_ = false;
  // Per-separator wall tally of this object, folded into
  // HighsMipSolverData::sepa_wall by flushCutStats.
  std::map<std::string, HighsSepaWallTally> wall_;
  HighsInt implBoundClock;
  HighsInt cliqueClock;
  std::vector<std::unique_ptr<HighsSeparator>> separators;
  HighsCutSet cutset;
  HighsLpRelaxation* lp;
};

#endif
