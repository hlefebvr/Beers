/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/SolveWork.h
 * @brief The solve's own work W: the LP work of the whole solve with every
 * heuristic's work excluded, in the LP work units of BeersObjectLp::effort()
 * (the simplex ticks; BEERS_TICKS_PER_SEC of them make one effort second).
 *
 * Each LP that counts as the solve's own work books into one account here
 * (BeersObjectLp::setWorkAccount) at the end of each of its solves and
 * before each model load; reading W adds up the accounts and costs nothing
 * per simplex iteration.  An LP copy starts without an account, so the LP
 * copies of the heuristics (the stock dives, CLNS, the feasibility pump),
 * their sub-MIPs and every LP of the bilevel heuristics stay out of W by
 * construction.  The accounts, by owner (beers/docs/determinism.md, "The
 * solve's own work"):
 *   - a tree worker's joint LP (the root LP, the separation re-solves,
 *     strong branching, the node LPs and the lambda-probe re-solves), its
 *     face LPs, its lambda clean-up LPs and its leaf lambda completions:
 *     the worker's LpWorkTally (workers[i]);
 *   - the complementarity probe LPs (serial, side workers, the sniff LP):
 *     `probe`;
 *   - the strong-duality root block's LPs: `sd_root`;
 *   - the losing and winning lanes of the root LP race: `root_race`.
 * Not in W: MIP presolve and the separators' own work (neither books any
 * work), domain propagation (counted in its own units), the repair LPs of
 * the acceptance gate, the root lambda overlay, the user-solution dual
 * repair and the relaxation verdict LP of decideUnboundedOrInfeasible.
 */
#ifndef BEERS_MIP_SOLVE_WORK_H_
#define BEERS_MIP_SOLVE_WORK_H_

#include <deque>
#include <vector>

namespace beers {
namespace mip {

// The accounts of one tree worker's LPs (HighsLpRelaxation::setWorkTally):
// the joint LP, the face lane, the lambda clean-up and the leaf lambda
// completion.  Written by the thread that solves the worker's LPs only.
struct LpWorkTally {
  double lp = 0.0;
  double face = 0.0;
  double cleanup = 0.0;
  double completion = 0.0;
  double total() const { return lp + face + cleanup + completion; }
  LpWorkTally& operator+=(const LpWorkTally& o) {
    lp += o.lp;
    face += o.face;
    cleanup += o.cleanup;
    completion += o.completion;
    return *this;
  }
};

// W split by part, in LP work units (HighsMipSolverData::solveWork).
struct SolveWorkParts {
  double joint = 0.0;       // joint LPs of every tree worker
  double face = 0.0;        // face LPs
  double cleanup = 0.0;     // node lambda clean-up LPs
  double completion = 0.0;  // leaf lambda completions
  double probe = 0.0;       // complementarity probe LPs
  double sd_root = 0.0;     // strong-duality root block LPs
  double root_race = 0.0;   // root LP race lanes
  // Who did the first four parts (not added to the total): the master
  // worker, the other tree workers as of the last sync point, and the
  // workers already destroyed.
  double master = 0.0;
  double other_workers = 0.0;
  double retired_workers = 0.0;
  double total() const {
    return joint + face + cleanup + completion + probe + sd_root + root_race;
  }
};

// The accounts of one solve (MipCounters::solve_work).  Threads: worker i's
// tally (workers[i]) is written by the thread that runs worker i;
// workers[0] is the master worker, whose joint LP is lps[0] and whose
// search runs on the solving thread.  The other members are written on the
// solving thread only, while no tree worker runs: synced and retired at a
// sync point (HighsMipSolverData::syncSolveWork, destroyOldWorkers),
// probe after the parallel probe pass has joined its side workers,
// root_race after the race has joined its lanes, root_end once.
struct SolveWork {
  // One tally per tree worker, in the order of mipdata->workers (a deque:
  // the LPs hold pointers into it, so it must not move on growth).
  std::deque<LpWorkTally> workers{1};
  // workers[i] for i >= 1 as of the last sync point: the part of the
  // other workers' work the solving thread may read while they run.
  std::vector<LpWorkTally> synced;
  // The tallies of workers that were destroyed (a restart, the tree's end).
  LpWorkTally retired;
  // The probe LPs book into a tally too (they are HighsLpRelaxation copies).
  LpWorkTally probe;
  double sd_root = 0.0;
  double root_race = 0.0;
  // W at the end of the first root evaluation (-1: not reached yet).
  double root_end = -1.0;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_SOLVE_WORK_H_
