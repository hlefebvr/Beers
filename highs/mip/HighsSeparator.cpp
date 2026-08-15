/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsSeparator.h"

#include <string>

#include "HighsMipSolverData.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"

HighsSeparator::HighsSeparator(const HighsMipSolver& mipsolver,
                               const std::string& name)
    : numCutsFound(0), numCalls(0), name_(name) {
  /*
  this->clockIndex = -1;
  // Don't get the clock index when analyse_mip_time is false - as
  // will generally be the case, and always so for sub-MIPs
  if (mipsolver.analysis_.analyse_mip_time) {
    this->clockIndex = mipsolver.analysis_.getSepaClockIndex(name);
    assert(this->clockIndex > 0);
  }
  */
  this->clockIndex = 999;
}

void HighsSeparator::run(HighsLpRelaxation& lpRelaxation,
                         HighsLpAggregator& lpAggregator,
                         HighsTransformedLp& transLp, HighsCutPool& cutpool) {
  ++numCalls;
  HighsInt currNumCuts = cutpool.getNumCuts();
  const HighsInt currNumLocalCutRows = lpRelaxation.numLocalCutRows();

  if (!lpRelaxation.getMipSolver().mipdata_->parallelLockActive())
    lpRelaxation.getMipSolver().profiling_->start(clockIndex);
  separateLpSolution(lpRelaxation, lpAggregator, transLp, cutpool);
  if (!lpRelaxation.getMipSolver().mipdata_->parallelLockActive())
    lpRelaxation.getMipSolver().profiling_->stop(clockIndex);

  // Count pool cuts AND local cuts (addLocalCut bypasses the pool, so the
  // pool delta alone under-reports separators that emit node-local cuts).
  numCutsFound += cutpool.getNumCuts() - currNumCuts;
  numCutsFound += lpRelaxation.numLocalCutRows() - currNumLocalCutRows;
}
