/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsMipHeuristicHook.h
 * @brief Fork addition: the solver-driven external-heuristic interface.
 *
 * The MIP core invokes an installed hook at the same timings its native
 * primal heuristics use, publishing an LP relaxation point (postsolved to
 * the original model space) as the warm-start seed for each call.  The
 * implementation lives OUTSIDE highs/mip/ -- the bilevel layer implements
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
#ifndef HIGHS_MIP_HEURISTIC_HOOK_H_
#define HIGHS_MIP_HEURISTIC_HOOK_H_

#include "lp_data/HighsCallback.h"

#include <string>
#include <vector>

// A caller-certified open bilevel-free polyhedron in ORIGINAL model
// columns. Each facet is index/value * x < upper. Every feasible point of
// the caller's original bilevel model must lie outside its interior.
// The root separator maps these forms; a reporting objective is no proof.
struct HighsPackingResponseFacet {
  std::vector<HighsInt> index;
  std::vector<double> value;
  double upper = 0.;
};
struct HighsPackingResponseFreeSet {
  std::vector<HighsPackingResponseFacet> facets;
  std::vector<double> response;
  HighsInt published_num_col = -1;
  double lower_profit = 0., response_seconds = 0.;
  std::string reason;
};

// The solver-chosen call points, mirroring where evaluateRootNode runs the
// native heuristics (see HighsMipSolverData::evaluateRootNode /
// rootSeparationRound):
enum class HighsMipHeuristicCallPoint {
  // The plain root LP optimum (firstlpsol), BEFORE any root cut
  // separation -- the timing at which the native ziRound / randomized
  // rounding / shifting run.  Seed: firstlpsol, plus the alternate
  // SD-free root point in mip_solution_alt when one exists
  // (HBS_SD_DUAL_SEED).
  kFirstRootLp = 0,
  // After a root separation round's LP re-solve, on the current
  // (cut-moved) LP point.  Fired ONLY while no incumbent exists -- the
  // native pattern's gate is the throttle; there is no cadence.
  kRootSepaRound,
  // End of root processing, on the cut-strengthened root point
  // (rootlpsol, plus the alternate seed).  The legacy origin-4 timing.
  kRootDone,
  // Node LP point, every HIGHS_USERSOL_NODE_FREQ-th evaluated open node
  // (the legacy Dive-origin timing).
  kNode,
};

class HighsMipHeuristicHook {
 public:
  virtual ~HighsMipHeuristicHook() = default;
  // Optional private diagnostic/probe handoff. The native MIP checks this
  // immediately after the first-root hook, before any later LP re-solve.
  // Default false preserves every existing main-solve hook. A requesting
  // hook stops with Interrupt even when no first-point seed was published;
  // this is a stop request, never a solved/feasibility certificate.
  virtual bool stopAfterFirstRootLp() const { return false; }

  // Optional packing-specific ROOT cut service, separate from candidate
  // injection. Default false leaves ordinary MIP and existing hooks inert.
  // The callback must independently certify raw follower feasibility and
  // every original-space facet; wall_cap includes its complete work.
  virtual bool responseIntersectionEnabled() const { return false; }
  virtual bool responseFreeSet(const std::vector<double>&,
                               double,
                               HighsPackingResponseFreeSet&) {
    return false;
  }

  // data_out carries the published seed(s) and search state (bounds,
  // synthetic_ticks for deterministic budgeting); data_in is the injection
  // channel, with the solver's certifier installed for the duration of the
  // call so trySolution returns the real acceptance verdict.
  virtual void runHeuristics(HighsMipHeuristicCallPoint call_point,
                             const HighsCallbackOutput& data_out,
                             HighsCallbackInput& data_in) = 0;
};

#endif  // HIGHS_MIP_HEURISTIC_HOOK_H_
