/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/PairRestartState.h
 * @brief The state of the restart policy of models with complementarity
 * pairs that HighsMipSolverData holds across tree searches: the stall flag
 * of an unchanged rebuild, the count of incumbent-triggered restarts, the
 * restart request of the guessed-cutoff sub-MIP and what the last incumbent
 * cutoff check found.
 *
 * The decisions that read it need the solver's options, bounds and global
 * domain and are members of HighsMipSolverData (MipSolverDataRestart.cpp:
 * restartAllowed, pairIncumbentRestartDue, consumeGuessedCutoffRestart,
 * incumbentCutoffDecides).  The gate of the incumbent trigger and the
 * thresholds of the cutoff check are pure functions over their inputs,
 * declared here and defined beside their callers (incumbentTriggerDue,
 * cutoffCheckIntegersDecide, cutoffCheckPairsDecide, cutoffCheckVerdict); the tree search's restart check
 * (PairRestartCheck, beers/mip/PairRestartCheck.h) logs them and applies the
 * check's decisions.  cutoffCheckApplies is a
 * member here: it reads only this state, the model's bounds and the global
 * domain it is given.  The rationale and the measurements are in
 * docs/restart_policy.md.
 */
#ifndef BEERS_MIP_PAIR_RESTART_STATE_H_
#define BEERS_MIP_PAIR_RESTART_STATE_H_

#include <atomic>
#include <vector>

#include "lp_data/HConst.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsInt.h"

class HighsDomain;
class HighsLp;

namespace beers {
namespace mip {

// Written and read on the thread that runs the solve (the main thread for
// the main MIP; a sub-MIP constructs its own HighsMipSolverData and with it
// a fresh state at the initial values below).  init() resets
// `incumbent_restarts`; performRestart sets `rebuild_stalled` and drops the
// guessed-cutoff request, and every call of it comes after the tasks of the
// root or of the tree have finished (taskWait) and before the next tree
// spawns its workers, so no worker task runs while they are written.  The
// incumbent trigger and the cutoff check run in the serial round loop of the
// tree search (the serial tree and the asynchronous tree's single-worker
// pre-phase) or at a pause of the asynchronous tree with the workers parked;
// complementarityRootProbe reads `check_wall` while the tree is empty.  Tree
// worker tasks only read `rebuild_stalled`, through restartAllowed in the
// stock restart vote of the barrier loop at -j >= 2.
//
// The guessed-cutoff request is a std::atomic although one thread writes and
// reads it: the guessed-cutoff sub-MIP runs only on a main MIP with pairs,
// whose tree at -j >= 2 is the asynchronous one, and there only worker 0
// calls it, whose loop runs on the solving thread (at -j 1 and in the
// pre-phase the one worker is worker 0 as well).  The atomic is a guard
// should another worker ever make the request, not a need; it uses relaxed
// order.
struct PairRestartState {
  // The stock root restart's fixing rate, in percent
  // (percentageInactiveIntegers), applied to the pairs as well: the share of
  // the open pairs the cutoff check must find resolved, and the share of the
  // columns past whose tightening the check does not apply.
  static constexpr double kDecidedPercent = 10.0;

  // Restart-churn guard, scoped to models WITH complementarity pairs: set by
  // performRestart when the rebuilt presolved model came back byte-identical
  // to the one it replaced.  Once set, restartAllowed() returns false --
  // further level-triggered rebuilds from this state are dry.  The incumbent
  // trigger and the guessed-cutoff restart of pair models with integer
  // columns restart past it when the better incumbent's cutoff decides
  // something (incumbentCutoffDecides, bilevel_mixed_pair_restarts).
  // Pair-free models keep stock behavior.  Never reset within a solve.
  // (rationale + measurements: docs/restart_policy.md)
  bool rebuild_stalled = false;
  // Incumbent-triggered restarts this solve, pure-pair and (under
  // bilevel_mixed_pair_restarts) mixed models alike (pairIncumbentRestartDue
  // caps them at 2); reset in init(), not per restart.
  HighsInt incumbent_restarts = 0;

  // What the last incumbent cutoff check found.  cutoffCheckApplies sets
  // `check_tightened_cols`: the columns whose bounds the global domain has
  // tightened past the model's.  incumbentCutoffDecides sets the rest: the
  // open pairs it counted resolved (in the global domain or by its probe
  // pass), the open pairs (-1: not counted, the integer columns decided),
  // those of the resolved ones that only the pass resolved, whether the pass
  // proved that no improving solution exists, the pass's seconds (-1: no
  // pass) and the pass's decisions, which the tree search driver applies
  // to the global domain when the check keeps the tree.
  HighsInt check_tightened_cols = 0;
  HighsInt check_decided_pairs = 0;
  HighsInt check_open_pairs = 0;
  HighsInt check_probe_pairs = 0;
  bool check_proved = false;
  double check_time = -1.0;
  // Wall time of all check passes, in seconds: charged to the probe's time
  // budget (HighsMipSolverData::kComplProbeBudget, when it counts wall
  // seconds) beside compl_probe_.total_time, in the admission tests of
  // complementarityRootProbe and of incumbentCutoffDecides.  It stays out
  // of compl_probe_.total_time, which the report's root line shows: the
  // passes run in the tree.
  double check_wall = 0.0;
  std::vector<HighsDomainChange> check_decisions;

  // Reset what the last check found, at the start of a check.
  void clearCheck();
  // Whether the check applies: the stall flag is set, and the global domain
  // `dom` has tightened the bounds of fewer than kDecidedPercent of the
  // columns past those of `model` (a rebuild with more of them is not
  // byte-identical).  Sets `check_tightened_cols` (those columns).
  bool cutoffCheckApplies(const HighsLp& model, const HighsDomain& dom,
                          double feastol);

  // A guessed-cutoff point that closes
  // HighsMipSolverData::kIncumbentRestartGapShare of the gap at its call
  // asks for one restart: the objective it reached, kHighsInf when there is
  // no request.  consumeGuessedCutoffRestart serves it where the incumbent
  // trigger is checked, once the synced incumbent has reached that
  // objective; any restart drops it (performRestart).
  std::atomic<double> guessed_cutoff_ub{kHighsInf};
  void requestGuessedCutoffRestart(double ub);
  double guessedCutoffRequest() const;
  void dropGuessedCutoffRequest();
};

// The gate of the incumbent-triggered restart
// (HighsMipSolverData::pairIncumbentRestartDue), over the values it reads.
// Due when the model takes the trigger (a pure-pair model under
// bilevel_pair_restarts, or `mixed`), restarts are on, presolve is on, the
// stall flag does not stop it (it stops only the pure-pair trigger), fewer
// than two incumbent restarts were taken, less than the tree weight limit
// is pruned (0.5, a mixed model 0.1), and the incumbent has closed
// HighsMipSolverData::kIncumbentRestartGapShare of the finite, positive gap
// at tree start (`ref_ub` - `ref_lb`).
struct IncumbentTriggerInput {
  bool submip = false;           // the solve is a sub-MIP
  bool mixed = false;            // mixedPairRestartsApply
  bool pair_restarts = false;    // bilevel_pair_restarts
  bool pure_pair = false;        // isPurePairModel
  bool allow_restart = false;    // mip_allow_restart
  bool presolve_off = false;     // presolve is "off"
  bool rebuild_stalled = false;  // PairRestartState::rebuild_stalled
  HighsInt incumbent_restarts = 0;  // PairRestartState::incumbent_restarts
  double ref_ub = kHighsInf;        // incumbent at tree start
  double ref_lb = -kHighsInf;       // dual bound at tree start
  double upper_bound = kHighsInf;   // incumbent
  double pruned_treeweight = 0.0;   // tree weight pruned
};
bool incumbentTriggerDue(const IncumbentTriggerInput& in);

// The thresholds of the incumbent cutoff check
// (HighsMipSolverData::incumbentCutoffDecides).  The global domain decides
// enough when it has fixed PairRestartState::kDecidedPercent of the integer
// columns (`inactive_integer_percent`, percentageInactiveIntegers), or when
// `resolved_pairs` of the `open_pairs` pairs the model's bounds leave open
// make up that share of them.
bool cutoffCheckIntegersDecide(double inactive_integer_percent);
bool cutoffCheckPairsDecide(HighsInt resolved_pairs, HighsInt open_pairs);
// What the check concludes once it has counted the open pairs (at least
// one) and those the global domain resolves: kDecides when they make up the
// share, or when the probes' budget (HighsMipSolverData::kComplProbeBudget)
// is spent, so the check cannot look and the restart goes ahead as without
// it; kUndecided when no probe pass can run (bilevel_root_probing off, no
// cutoff); kProbe otherwise: a probe pass under the cutoff decides.
enum class CutoffCheckVerdict { kDecides, kUndecided, kProbe };
struct CutoffCheckInput {
  HighsInt open_pairs = 0;      // pairs the model's bounds leave open
  HighsInt resolved_pairs = 0;  // of them resolved in the global domain
  bool root_probing = false;    // bilevel_root_probing
  double upper_limit = kHighsInf;  // the cutoff
  double probe_spent = 0.0;  // the probes' budget meter (effort or seconds)
};
CutoffCheckVerdict cutoffCheckVerdict(const CutoffCheckInput& in);

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_PAIR_RESTART_STATE_H_
