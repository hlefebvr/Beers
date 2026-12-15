/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/ComplProbeState.h
 * @brief The state of the complementarity pair probe that HighsMipSolverData
 * holds across probe passes: the pass gate, the budget trackers, the
 * report tallies, the private probe LP and the results the passes leave
 * for the bound and for branching.
 */
#ifndef BEERS_MIP_COMPL_PROBE_STATE_H_
#define BEERS_MIP_COMPL_PROBE_STATE_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "lp_data/HConst.h"
#include "util/HighsInt.h"

class HighsLpRelaxation;

namespace beers {
namespace mip {

// The root LP snapshot of the complementarity probe
// (complementarityPropagateRootRedcost, the probe passes' reduced-cost caps,
// the probe order and the leverage threshold): reduced costs, values, the
// lower bounds the LP was solved over, and its objective.  Taken after the
// root LP solve, cleared by runSetup.  Written on the main thread while the
// tree is empty; the parallel root pass's side workers read it.
struct ComplRootSnapshot {
  std::vector<double> redcost;
  std::vector<double> value;
  std::vector<double> lower;
  double lpobj = -kHighsInf;

  void clear() {
    redcost.clear();
    value.clear();
    lower.clear();
    lpobj = -kHighsInf;
  }
};

// Written by complementarityRootProbe and the passes it runs (serial root
// probe, parallel root pass on the main thread's side); read by the
// incumbent cutoff check, the lower-bound update, the root report and
// complementarity branching.  Every write happens on the main thread while
// no tree task runs: the probe runs only while the tree is empty, runSetup
// at a (re)start, the incumbent cutoff check at a serial-tree check or at a
// pause of the asynchronous tree with the workers parked, and the serial
// incumbent acceptance that triggers a probe takes the tree workers'
// buffered solutions at a sync.  Tree workers only read it (`leverage_pairs`
// in complementarity branching, inside dives that run as parallel tasks).
// The parallel root pass's side workers do not touch it.
struct ComplProbeState {
  // upper_limit at the last complementarityRootProbe run (probe only on
  // improvement).  runSetup resets it to kHighsInf when `rearm` is set.
  double last_upper_limit = kHighsInf;
  // Probing time and effort against the budget since the last runSetup
  // (reset there on every setup).
  double setup_time = 0.0;
  double setup_effort = 0.0;
  // Probing effort of the whole solve (never reset), the deterministic
  // budget's meter of the probe passes and of the incumbent cutoff check.
  double total_effort = 0.0;
  // Whether runSetup may re-arm the probe (reset last_upper_limit).
  // performRestart clears it when the rebuilt presolved model came back
  // unchanged (same dims/nonzeros/pair counts): the follow-up probe pass
  // would then re-run with the same cutoff against the same domain and is
  // provably dry. Stays true when the rebuild changed anything -- the
  // post-restart pass is load-bearing there (see the runSetup NOTE).
  bool rearm = true;
  // Cumulative wall time in complementarityRootProbe. Distinct from
  // setup_time, which is the budget tracker reset every runSetup;
  // this one is never reset so the [root-timing] delta stays valid across the
  // internal restarts that call runSetup mid-root.
  double total_time = 0.0;
  // The part of total_time that was accrued INSIDE evaluateRootLp, i.e. the
  // part that root_lp_time_ contains (see compl_redcost_time_in_lp_ in
  // beers/mip/MipCounters.h for the reason).
  double total_time_in_root_lp = 0.0;
  // Sides the serial root probe decided, summed over its passes -- the Root
  // block reports the probe next to what it cost (HighsMipSolver::run).
  int64_t root_decisions = 0;
  // Set while the serial root probe pass runs: its LPs add improving
  // candidates through addIncumbent at once, and the improved-incumbent
  // branch there must not start a nested pass on the same probe LP and
  // domain mid-solve (the nested pass re-solves and checkpoints
  // `lp` while the outer resolveLp still reads its solution).
  bool serial_pass_running = false;
  // The private LP copy used for LP-backed probes (seeded from the root LP).
  std::unique_ptr<HighsLpRelaxation> lp;
  // Improving-solution lower bound harvested from probe passes: every
  // solution takes one side of each pair, so opt(improving) >= min(zA, zB)
  // per pair and the pass-wide max is a valid global lower bound once
  // combined with the incumbent (any non-improving solution is >= cutoff
  // > this value). Folded into every updateLowerBound call; offset
  // round-trips through runSetup like lower_bound itself.
  double improving_lb = -kHighsInf;
  // Strong-branching scores harvested from LP-backed probing: for each column,
  // the root-LP objective degradation from forcing that column to zero (a
  // free by-product of the probe LP solves, valid because a non-refuted probe
  // solved to optimality below the cutoff). Indexed by column; -1 = no score.
  // Consumed when the selected complementarity branching policy seeds
  // pseudocosts from the probe (rule 2 / "probe", see
  // complementarityBranchingSeedsPseudocost). Sized/filled in
  // complementarityRootProbe.
  std::vector<double> force0_degradation;
  // The pin value the probed force imposed on that column (0 for dual
  // columns and lower-side primal members; an upper-side primal member is
  // pinned UP at its reference bound).  Lets the pseudocost seeding compute
  // the signed move target - rootvalue instead of assuming "down to 0".
  std::vector<double> force0_target;

  // LEVERAGE-PROMOTED BRANCHING CANDIDATES (docs: compl_probe.md).
  // Column-pair indices whose root-probe TWO-SIDED value min(zA, zB) closes a
  // large fraction of the root gap, best first.  These are exactly the pairs
  // whose dual-zero child unlocks a mass FBBT cascade -- and, because the node
  // LP typically SATISFIES such a pair (its dual sits at 0 in the LP), the
  // ordinary violation filter in HighsSearch::complementarityBranch never
  // admits them as candidates.  The list lets complementarityBranch branch
  // on them anyway.  PRIORITY ONLY: a complementarity pair is a valid
  // dichotomy whether or not the node LP violates it, and both children are
  // still required to strictly tighten the local domain, so this can never
  // affect correctness.
  // Rebuilt by complementarityRootProbe (per restart, in the CURRENT index
  // space); empty when the probe did not run.
  std::vector<HighsInt> leverage_pairs;

  // Fold a probe-derived improving-solution bound into the persistent
  // maximum (see improving_lb).
  void updateImprovingLb(double lb) {
    if (lb > improving_lb) improving_lb = lb;
  }
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_COMPL_PROBE_STATE_H_
