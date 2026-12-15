/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the solve's own work W
// (beers/mip/SolveWork.h), its read and the sync point of the tree
// workers' tallies.
#include "mip/HighsMipSolverData.h"

using namespace beers::mip;

namespace {
void addTally(SolveWorkParts& w, const LpWorkTally& t) {
  w.joint += t.lp;
  w.face += t.face;
  w.cleanup += t.cleanup;
  w.completion += t.completion;
}
}  // namespace

SolveWorkParts HighsMipSolverData::solveWork() const {
  const SolveWork& sw = counters_.solve_work;
  SolveWorkParts w;
  // The master worker's tally (lps[0]) is written on the solving thread.
  addTally(w, sw.workers.front());
  w.master = sw.workers.front().total();
  for (const LpWorkTally& t : sw.synced) {
    addTally(w, t);
    w.other_workers += t.total();
  }
  addTally(w, sw.retired);
  w.retired_workers = sw.retired.total();
  w.probe = sw.probe.total();
  w.sd_root = sw.sd_root;
  w.root_race = sw.root_race;
  return w;
}

void HighsMipSolverData::syncSolveWork() {
  SolveWork& sw = counters_.solve_work;
  sw.synced.assign(sw.workers.begin() + 1, sw.workers.end());
}
