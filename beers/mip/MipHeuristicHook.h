/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/MipHeuristicHook.h
 * @brief Fork addition: the solver-driven external-heuristic interface.
 *
 * The MIP core invokes an installed hook at the same timings its native
 * primal heuristics use, publishing an LP relaxation point (postsolved to
 * the original model space) as the warm-start seed for each call.  The
 * implementation lives OUTSIDE the MIP core -- the bilevel layer implements
 * this interface and installs it via Highs::setMipHeuristicHook -- so the
 * core owns the INVOCATION (when heuristics run, on which seed) while the
 * problem-specific machinery (PADM's leader/follower decomposition, the
 * greedy follower response, pair-aware FJ) stays where its problem
 * representation lives.
 *
 * This replaces driving those heuristics through the
 * kCallbackMipUserSolution user callback, whose only seeded call points
 * were the END of root processing and the node-dive cadence: a root
 * separation loop that consumed the whole time budget starved the
 * heuristics of their one root shot (the motivating failure:
 * neos-934278_0_100 with root cuts held the optimal DUAL bound from its
 * first root LP for 300s without ever producing an incumbent).  The
 * user-solution callback remains available for external API consumers;
 * when a hook is installed it takes precedence at the call points below.
 *
 * Candidate injection is unchanged: the hook receives the same
 * HighsCallbackOutput/HighsCallbackInput pair the callback did, offers
 * candidates through HighsCallbackInput::trySolution (synchronous
 * certification) or setSolution, and the solver's acceptance gate decides.
 */
#ifndef BEERS_MIP_MIP_HEURISTIC_HOOK_H_
#define BEERS_MIP_MIP_HEURISTIC_HOOK_H_

#include <cstdint>

#include "lp_data/HighsCallback.h"

// The solver-chosen call points, mirroring where evaluateRootNode runs the
// native heuristics (see HighsMipSolverData::evaluateRootNode /
// rootSeparationRound):
enum class MipHeuristicCallPoint {
  // The plain root LP optimum (firstlpsol), BEFORE any root cut
  // separation -- the timing at which the native ziRound / randomized
  // rounding / shifting run.  Seed: firstlpsol, plus the alternate
  // SD-free root point in mip_solution_alt when one exists.
  kFirstRootLp = 0,
  // After a root separation round's LP re-solve, on the current
  // (cut-moved) LP point.  Fired ONLY while no incumbent exists -- the
  // native pattern's gate is the throttle; there is no cadence.
  kRootSepaRound,
  // End of root processing, on the cut-strengthened root point
  // (rootlpsol, plus the alternate seed).  The legacy origin-4 timing.
  kRootDone,
  // Node LP point, every nodeCallFrequency()-th evaluated open node
  // (the legacy Dive-origin timing).
  kNode,
};

class MipHeuristicHook {
 public:
  virtual ~MipHeuristicHook() = default;
  // data_out carries the published seed(s) and search state (bounds,
  // synthetic_ticks for deterministic budgeting); data_in is the injection
  // channel, with the solver's certifier installed for the duration of the
  // call so trySolution returns the real acceptance verdict.
  virtual void runHeuristics(MipHeuristicCallPoint call_point,
                             const HighsCallbackOutput& data_out,
                             HighsCallbackInput& data_in) = 0;
  // The cadence of the kNode call point in evaluated open nodes, 0 for no
  // node calls.  The MIP solver reads it when it sets up a solve
  // (HighsMipSolverData::runSetup, again at each restart); sub-MIPs share
  // the hook and read the same value, but never make a node call.
  virtual int64_t nodeCallFrequency() const = 0;
};

#endif  // BEERS_MIP_MIP_HEURISTIC_HOOK_H_
