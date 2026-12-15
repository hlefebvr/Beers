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
#include <string>
#include <utility>
#include <vector>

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
  // Node LP point, every K-th evaluated open node, K the node query
  // frequency of the solver object (Highs::setMipNodeQueryFrequency; the
  // legacy Dive-origin timing).
  kNode,
};

// "A point in hand" for the bilevel heuristics: the best point's gap to the
// root dual bound, (best - bound) / max(1, |best|), is at most this
// (RootHeuristicPass::have_point; measured and isolated on 19 instances).
constexpr double kHeuristicPointGap = 0.50;
// The same test on one objective and one bound (no point: best not finite;
// no usable bound: any point counts).
inline bool heuristicPointInHand(double best, double bound) {
  if (!(best < 1e30 && best > -1e30)) return false;
  if (!(bound < 1e30 && bound > -1e30)) return true;
  const double scale = best > 1.0 ? best : (best < -1.0 ? -best : 1.0);
  return (best - bound) / scale <= kHeuristicPointGap;
}

// One engine's row of the heuristics report (the Heuristics table of the
// solving report under -V; beers/docs/heuristics.md, "Heuristics report").
// Cumulative over the solve.  Nothing reads it but the report.
struct MipHeuristicTally {
  // Why a run ended: its own rule (converged, dry, found, gave up); the
  // shared pool or allowance its cap came from; its own per-call cap; the
  // tick clamp inside a block solve; the progress probe; the wall deadline;
  // and the calls the engine was due but a budget refused (not runs).
  enum Stop { kOwn = 0, kPool, kCap, kClamp, kProbe, kDeadline, kSkipped,
              kStopCount };
  // The account the engine charges: none, the shared root pool, the node
  // pool, or an account of its own (CLNS's ladder budget, a user
  // heuristic's, the guessed cutoff's LP iterations).  Set by the engine.
  enum Account { kNoAccount = 0, kRootPool, kNodePool, kOwnAccount };
  std::string name;          // the engine's row (display name)
  char source = 0;           // tree-table letter of its points (0: none)
  int64_t calls = 0;         // runs
  int64_t with_point = 0;    // runs that started with a point in hand
  int64_t points = 0;        // runs that found a point
  int64_t accepted = 0;      // points the acceptance gate took as offered
  bool books_effort = true;  // false: the engine books no effort today
  // false: points, accepted points and the point at the start are not
  // measured for this engine (the stock HiGHS heuristics: their points
  // count by solution source only), and its calls are invocations.
  bool points_measured = true;
  Account account = kNoAccount;
  // What the engine charged its account (or would charge): effort seconds
  // under BEERS_DETERMINISTIC, its budget's wall seconds otherwise.
  double effort = 0.0;
  double wall = 0.0;         // wall seconds
  int64_t stops[kStopCount] = {};
  // The engine's unit where it is LP iterations (the guessed-cutoff and
  // stock sub-MIPs and dives; -1: not that unit).
  int64_t lp_iterations = -1;
  // Objective of its best accepted point (+inf: none): the final-incumbent
  // credit goes to the row whose best accepted point is the final primal.
  double best_accepted = kHighsInf;
};

// What the MIP solver hands the heuristics report at the end of the
// solving report: the solve's own work W (effort seconds, at the end of the
// solve and of the first root evaluation, -1 when the root did not end),
// the rows of the engines the MIP solver runs itself, and the final
// incumbent's source letter and objective (no incumbent: source 0).
struct MipHeuristicReport {
  double work_end = 0.0;
  double work_root = -1.0;
  std::vector<MipHeuristicTally> rows;
  char final_source = 0;
  double final_objective = kHighsInf;
  // The improving incumbents of the solve by tree-table letter.
  std::vector<std::pair<char, int64_t>> incumbents_by_source;
};

class MipHeuristicHook {
 public:
  virtual ~MipHeuristicHook() = default;
  // The heuristics report, called once at the end of the solving report
  // of the top-level solve (prints under -V only).
  virtual void reportHeuristics(const MipHeuristicReport& report) {}
  // data_out carries the published seed(s) and search state (bounds,
  // synthetic_ticks for deterministic budgeting); data_in is the injection
  // channel, with the solver's certifier installed for the duration of the
  // call so trySolution returns the real acceptance verdict.
  virtual void runHeuristics(MipHeuristicCallPoint call_point,
                             const HighsCallbackOutput& data_out,
                             HighsCallbackInput& data_in) = 0;
};

#endif  // BEERS_MIP_MIP_HEURISTIC_HOOK_H_
