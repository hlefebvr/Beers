/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/PairRestartCheck.h
 * @brief The incumbent restart check of one tree search of a model with
 * complementarity pairs (PairRestartCheck): whether the incumbent-triggered
 * or the guessed-cutoff restart is due, its log lines, and the application
 * of the incumbent cutoff check's decisions to the global domain.
 */
#ifndef BEERS_MIP_PAIR_RESTART_CHECK_H_
#define BEERS_MIP_PAIR_RESTART_CHECK_H_

#include <string>

class HighsMipSolver;
struct HighsMipSolverData;
struct HighsOptions;

namespace beers {
namespace mip {

// The incumbent-triggered restart (HighsMipSolverData::
// pairIncumbentRestartDue) and the guessed-cutoff restart
// (consumeGuessedCutoffRestart) of one tree search, with the incumbent
// cutoff check that decides whether such a restart can bring anything
// (incumbentCutoffDecides).  The serial tree checks it for pure-pair and
// mixed models alike.  The asynchronous tree checks it for mixed models
// only (bilevel_mixed_pair_restarts): in its single-worker pre-phase and at
// each pause, on the synced incumbent.  A mixed model whose stock rebuild
// came back unchanged (the stall flag) has no other restart left, and
// without this trigger a later, far better incumbent could never restart it
// (issue #192).  Pure-pair models stay without it in the asynchronous tree
// (measured_negatives.md).  A guessed-cutoff sub-MIP point asks for one
// restart of its own, checked first at the same places: in the asynchronous
// tree also when bilevel_mixed_pair_restarts is off.
//
// TreeSearchDriver owns one per tree search and calls start() when its
// run() begins; one object serves one run().  The serial round loop and
// AsyncTreeSearch's pause call due().  Every member is used by the thread
// that runs the tree search (worker 0), in the serial round loop or at a
// pause with the other workers parked.
class PairRestartCheck {
 public:
  explicit PairRestartCheck(HighsMipSolver& mipsolver);
  // Records the incumbent and the dual bound at tree start: the references
  // of the incumbent trigger.
  void start();
  // Whether a restart is due, with its log line and count when it is.
  bool due();
  // Where the check runs, for its log lines: "" in the serial round loop
  // (the serial tree and the asynchronous tree's pre-phase), " at a pause"
  // in the asynchronous tree.
  void setSite(const char* site) { check_site = site; }
  // Whether the last check touched the global domain (its probe pass, the
  // decisions it applies), so the caller re-syncs the domain copies.
  bool touchedDomain() const { return check_touched_domain; }
  void clearTouched() { check_touched_domain = false; }
  // Whether the last check closed the tree.
  bool closedTree() const { return check_closed_tree; }

 private:
  // On a model with integer columns whose rebuild has already come back
  // byte-identical (the stall flag), both restarts also need the better
  // incumbent's cutoff to decide something (incumbentCutoffDecides, issue
  // #271).  A check that finds it does not keeps the tree and spends no
  // restart of the cap; the incumbent it checked is recorded, so only a
  // better one checks again.  `trigger` names the restart in the log lines.
  bool cutoffDecides(const char* trigger);

  HighsMipSolver& mip_;
  HighsMipSolverData* mipdata_;
  const HighsOptions* options_mip_;
  // Report in the user's objective sense (the MIP core minimizes).
  const double log_sgn;
  // Incumbent and dual bound at tree start: references for the incumbent
  // restart (pairIncumbentRestartDue) of pure-pair and mixed models.
  double pair_restart_ref_ub;
  double pair_restart_ref_lb;
  // The incumbent of the last check whose cutoff decided too little to
  // restart (cutoffDecides); the next check waits for a better one.
  double undecided_ub;
  // What the check found, for the log lines (empty when no check ran).
  std::string decided;
  const char* check_site = "";
  // Set by a check that touched the global domain, and by a check that
  // closed the tree.
  bool check_touched_domain = false;
  bool check_closed_tree = false;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_PAIR_RESTART_CHECK_H_
