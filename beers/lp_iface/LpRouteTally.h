/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpRouteTally.h
 * @brief Process-wide tally of hinted-route decisions (specialised solver
 * answered, declined and returned unanswered, request not taken), summed
 * over every LP instance and thread: the main relaxation, its worker and
 * probe clones, the lambda-cleanup and face LPs, sub-MIPs.
 *
 * Diagnostics only: nothing reads the tally to decide anything, so it
 * cannot change a search.  Counters are relaxed atomics, incremented where
 * the route decides; seconds are wall microseconds.  A main solve resets
 * the tally when it starts and reads it for its solving report.
 */
#ifndef LP_IFACE_LP_ROUTE_TALLY_H_
#define LP_IFACE_LP_ROUTE_TALLY_H_

#include <cstdint>

// Request classes of the routes.
enum class LpRouteClass {
  kTree = 0,  // pair-tree node LPs and their separation re-solves
  kProbe,     // complementarity probe re-solves
  kCleanup,   // lambda-cleanup auxiliary LP
  kFace,      // face LP of the branching-point strategy
  kRoot,      // the root LP's re-solves (separation rounds, cut aging)
  kMipTree,   // integer-tree and sub-MIP-tree node LPs, their trials
  kDive,      // node LPs of heuristic searches on LP copies
  kCold,      // first solves of an LP without a basis (cold route)
  // Auxiliary LPs of the primal heuristics (kLpHintAuxiliary), by the
  // heuristic that owns the LP:
  kDvs,         // dual vertex search: dual LP, pinned LP, gap LP
  kCompletion,  // completion: follower LP, relaxation LP, selection LP
  kPolish,      // polish LP of the rounding heuristic
  kPadmBlock,   // continuous linear block LPs of the alternating-direction
                // heuristic
  // Auxiliary LPs of the model build (kLpHintAuxiliary as well):
  kStrategyCuts,  // Kelley LP of the strategy-value root cuts
  kFollowerCheck, // direction LP of the follower unboundedness check
  // The dual completion LP of the user-heuristic services:
  kUserDuals,
  // The repair LP of a rejected incumbent candidate (its re-solves):
  kRepair,
  // The LP of the stock rounding heuristics (randomized rounding, the
  // line-search rounding's rounded point):
  kRounding,
};
constexpr int kLpRouteClassCount = 17;
// The auxiliary classes: kDvs .. kRounding.
constexpr int kLpRouteHeuristicFirst = int(LpRouteClass::kDvs);
constexpr int kLpRouteHeuristicCount = 9;
inline bool lpRouteHeuristicClass(LpRouteClass cls) {
  return int(cls) >= kLpRouteHeuristicFirst &&
         int(cls) < kLpRouteHeuristicFirst + kLpRouteHeuristicCount;
}

// The stages of a cold-route solve: the reduced LP behind the LP presolve,
// the clean-up of the original LP from the postsolved basis, the solve of
// the original LP from the slack basis (no reduction, or after the
// reduced LP gave no optimal basis).
enum class LpColdStage { kReduced = 0, kCleanup, kDirect };
constexpr int kLpColdStageCount = 3;
// Width of the reason index of a cold decline (at least the specialised
// solver's number of decline reasons).
constexpr int kLpColdReasonCount = 16;

// Per-class counters.  Every hinted request of an instance whose route is
// on is `offered`; it is either `answered` by the specialised solver,
// `declined` (attempted, then returned unanswered; printed as unanswered),
// or solved by the solver object without an attempt (`unshaped`:
// the request is not the route's shape).  `clamped` counted requests
// refused for their work limit; every route answers those under an engine
// work limit now, so the column stays 0 and is kept for the report's
// format.
struct LpRouteClassCounts {
  int64_t offered = 0, answered = 0, declined = 0, unshaped = 0, clamped = 0;
  int64_t engine_iterations = 0;    // iterations of answered solves
  int64_t declined_iterations = 0;  // engine pivots of declined attempts
  // standard iterations of the class's requests no route took
  int64_t standard_iterations = 0;
  int64_t engine_us = 0, standard_us = 0;
};

// The first shape rule a request failed when a route or lane did not take
// it (the `unshaped` count of its class, by rule).
enum class LpRouteRefusal {
  kPresolve = 0,     // the request asks for presolve
  kMethod,           // not the route's simplex method
  kStart,            // not a warm start (node route)
  kObjectSolve,      // the solver object's own solve must run (trace,
                     // callback chain, crossed bound) or the route cannot
                     // load the model
  kIterationLimit,   // no iteration left
  kTimeLimit,        // no time left, or a time limit the request does not
                     // carry
  kInterrupt,        // the interrupt flag is already raised
};
constexpr int kLpRouteRefusalCount = 7;

// Solves of a sub-solver's blocks (the alternating-direction heuristic
// solves each of its two blocks on a solver object of its own), counted by
// the thread that runs the block solve: continuous block solves (the
// linear ones are requests of the class kPadmBlock where they are routed;
// a quadratic block passes no route), block solves that are MIPs, and the
// route decisions of the LPs inside those MIPs, which the class rows
// above also contain.
struct LpRouteBlockCounts {
  int64_t lp_solves = 0, lp_iterations = 0, lp_us = 0;
  int64_t mip_solves = 0, mip_us = 0;
  // offered, answered, declined, unshaped, clamped per class
  int64_t cls[kLpRouteClassCount][5] = {};
  // every solve by the solver object on an LP with an engine inside
  // the MIP block solves: unhinted requests (a block MIP's root LP) and
  // unshaped ones
  int64_t standard_solves = 0, standard_iterations = 0;
};

struct LpRouteCounts {
  LpRouteClassCounts cls[kLpRouteClassCount];
  int64_t refused[kLpRouteClassCount][kLpRouteRefusalCount] = {};
  LpRouteBlockCounts block;
  // Bootstrap and state: specialised-solver workspaces built (model load),
  // cold starts from the standard basis or, without one, from the slack
  // basis (slack starts are also counted apart), setBasis misses (cold
  // restore), structural drops.
  int64_t workspace_loads = 0, cold_starts = 0, slack_starts = 0;
  int64_t cold_restores = 0, drops = 0;
  // Standard-solver solves on instances that carry a route: unhinted or
  // unshaped requests and bootstrap solves (a declined request is returned
  // unanswered, with no standard solve).
  int64_t standard_solves = 0, standard_iterations = 0, standard_us = 0;
  // Every solve of the built-in simplex in the process, on any solver
  // object (route-carrying or not): the solver object's unrouted LPs,
  // the simplex clean-up after LP postsolve or after an
  // interior point solve, the auxiliary solver objects; with iterations.
  int64_t builtin_simplex_solves = 0, builtin_simplex_iterations = 0;
  // Every solve of the engine as the simplex solver of a solver object
  // (bilevel_simplex_solver = beers-lp: the object's own solves that no
  // route above it answered), those left unanswered, their iterations,
  // and the bases it installed or repaired for an object (a basis set
  // from outside, a factor asked for).
  int64_t seam_simplex_solves = 0, seam_simplex_unanswered = 0;
  int64_t seam_simplex_iterations = 0, seam_basis_installs = 0;
  // Engine solves answered by a restart of the engine's recovery chain
  // after their first attempt declined, by the step that answered (a
  // fresh install of the basis the attempt reached, of the basis the solve
  // started from, a standalone solve from the start basis).
  int64_t recovered_fresh = 0, recovered_entry = 0;
  int64_t recovered_standalone = 0;
  // Of the engine solves, those whose recovery chain restarted through a
  // pivot small only in the scaled LP, and those that restart answered
  // (counted under the standalone solve above as well).
  int64_t small_pivot_restarts = 0, small_pivot_answered = 0;
  // Cold route: declines by the stage that gave up (LpColdStage) and the
  // specialised solver's reason code (lpRouteColdReasonName).
  int64_t cold_declines[kLpColdStageCount][kLpColdReasonCount] = {};
  // Heuristic classes: declines by class (index: class -
  // kLpRouteHeuristicFirst) and the specialised solver's reason code.
  int64_t heuristic_declines[kLpRouteHeuristicCount][kLpColdReasonCount] = {};
  // Heuristic classes: warm solves the dual path gave up on and the
  // specialised solver tried again with the primal simplex ([0]), and the
  // ones that second attempt answered ([1]).
  int64_t heuristic_retries[kLpRouteHeuristicCount][2] = {};
  bool any() const;
};

// The tally (thread-safe).
void lpRouteTallyReset();
void lpRouteTallyRead(LpRouteCounts& counts);
// Single-field increments used on the hot path.
enum class LpRouteEvent {
  kOffered = 0, kAnswered, kDeclined, kUnshaped, kClamped
};
void lpRouteTallyEvent(LpRouteClass cls, LpRouteEvent event);
// The rule behind a kUnshaped event.
void lpRouteTallyRefused(LpRouteClass cls, LpRouteRefusal rule);
const char* lpRouteRefusalName(LpRouteRefusal rule);
void lpRouteTallyIterations(LpRouteClass cls, int64_t engine,
                            int64_t declined, int64_t standard);
void lpRouteTallySeconds(LpRouteClass cls, double engine_seconds,
                         double standard_seconds);
enum class LpRouteStateEvent {
  kWorkspaceLoad = 0, kColdStart, kSlackStart, kColdRestore, kDrop
};
void lpRouteTallyState(LpRouteStateEvent event);
// An engine solve answered by recovery step `step` (1 fresh basis, 2 entry
// basis, 3 standalone solve).
void lpRouteTallyRecovered(int step);
// An engine solve whose recovery chain ran the restart through a pivot
// small only in the scaled LP: outcome 1 run, 2 run and answered (0: not
// run, nothing counted).
void lpRouteTallySmallPivotRestart(int outcome);
void lpRouteTallyStandard(int64_t iterations, double seconds);
// One solve of the built-in simplex (counted where that solver is entered,
// whichever solver object runs it).
void lpRouteTallyBuiltinSimplex(int64_t iterations);
// One solve of the engine as a solver object's simplex solver, and
// whether it was answered; one basis it installed or repaired for the
// object.
void lpRouteTallySeamSimplex(int64_t iterations, bool answered);
void lpRouteTallySeamRepair();
// A cold-route decline at `stage` with the specialised solver's reason
// code `reason` (out of range: counted under 0).
void lpRouteTallyColdDecline(LpColdStage stage, int reason);
const char* lpRouteColdStageName(LpColdStage stage);
// A decline of a heuristic class with the specialised solver's reason code
// `reason` (out of range: counted under 0; another class: not counted).
void lpRouteTallyHeuristicDecline(LpRouteClass cls, int reason);
// A second attempt of a heuristic class's solve with the primal simplex,
// and whether it answered.
void lpRouteTallyHeuristicRetry(LpRouteClass cls, bool answered);
// The name of a reason code, defined with the engine's routes (which
// knows its solver's reasons).
const char* lpRouteColdReasonName(int reason);

// Marks the calling thread as running a block solve for its lifetime: the
// route decisions on this thread are also counted in LpRouteCounts::block.
class LpRouteBlockScope {
 public:
  LpRouteBlockScope();
  ~LpRouteBlockScope();
  LpRouteBlockScope(const LpRouteBlockScope&) = delete;
  LpRouteBlockScope& operator=(const LpRouteBlockScope&) = delete;
};
// One finished block solve: a MIP, or a continuous model with its simplex
// iterations.
void lpRouteTallyBlockSolve(bool mip, int64_t iterations, double seconds);
// A solve by the solver object itself on an LP with routes, hinted or
// not: counted when the calling thread runs a block solve.
void lpRouteTallyBlockStandard(int64_t iterations);

// The `standard` row of one LP instance: its standard-solver solves count
// once the instance has been offered a hinted request (a route-carrying
// LP); the ones before (its bootstrap) are held until then, and an LP that
// is never offered one (an auxiliary check LP) contributes nothing.
class LpRouteStandardBuffer {
 public:
  // A hinted request reached a route that is on.
  void routeOffered() {
    if (seen_) return;
    seen_ = true;
    for (int64_t k = 0; k < solves_; ++k)
      lpRouteTallyStandard(k == 0 ? iterations_ : 0, k == 0 ? seconds_ : 0);
    solves_ = iterations_ = 0;
    seconds_ = 0;
  }
  void standardSolve(int64_t iterations, double seconds) {
    if (seen_) {
      lpRouteTallyStandard(iterations, seconds);
      return;
    }
    ++solves_;
    iterations_ += iterations > 0 ? iterations : 0;
    seconds_ += seconds;
  }

 private:
  bool seen_ = false;
  int64_t solves_ = 0, iterations_ = 0;
  double seconds_ = 0;
};
// Name of a class for reports ("tree", "probe", "cleanup", "face",
// "root", "mip", "dive", "cold", "dvs", "completion", "polish").
const char* lpRouteClassName(LpRouteClass cls);

#endif  // LP_IFACE_LP_ROUTE_TALLY_H_
