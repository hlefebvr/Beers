/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpRouteTally.h
 * @brief Process-wide tally of hinted-route decisions (specialised solver
 * answered, declined to the standard solver, request not taken), summed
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
};
constexpr int kLpRouteClassCount = 6;

// Per-class counters.  Every hinted request of an instance whose route is
// on is `offered`; it is either `answered` by the specialised solver,
// `declined` (attempted, then solved by the standard solver in the same
// call), or solved by the standard solver without an attempt (`unshaped`:
// the request is not the route's shape; `clamped`: it carries a work
// limit the route does not take).
struct LpRouteClassCounts {
  int64_t offered = 0, answered = 0, declined = 0, unshaped = 0, clamped = 0;
  int64_t engine_iterations = 0;    // iterations of answered solves
  int64_t declined_iterations = 0;  // engine pivots of declined attempts
  int64_t fallback_iterations = 0;  // standard iterations after a decline
  int64_t engine_us = 0, fallback_us = 0;
};

struct LpRouteCounts {
  LpRouteClassCounts cls[kLpRouteClassCount];
  // Bootstrap and state: specialised-solver workspaces built (model load),
  // cold starts from the standard basis or, without one, from the slack
  // basis (slack starts are also counted apart), setBasis misses (cold
  // restore), structural drops.
  int64_t workspace_loads = 0, cold_starts = 0, slack_starts = 0;
  int64_t cold_restores = 0, drops = 0;
  // Standard-solver solves on instances that carry a route: unhinted or
  // unshaped requests and bootstrap solves (fallbacks are counted per
  // class above).
  int64_t standard_solves = 0, standard_iterations = 0, standard_us = 0;
  // Engine solves answered by a restart of the engine's recovery chain
  // after their first attempt declined, by the step that answered (a
  // fresh install of the basis the attempt reached, of the basis the solve
  // started from, a standalone solve from the start basis).
  int64_t recovered_fresh = 0, recovered_entry = 0;
  int64_t recovered_standalone = 0;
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
void lpRouteTallyIterations(LpRouteClass cls, int64_t engine,
                            int64_t declined, int64_t fallback);
void lpRouteTallySeconds(LpRouteClass cls, double engine_seconds,
                         double fallback_seconds);
enum class LpRouteStateEvent {
  kWorkspaceLoad = 0, kColdStart, kSlackStart, kColdRestore, kDrop
};
void lpRouteTallyState(LpRouteStateEvent event);
// An engine solve answered by recovery step `step` (1 fresh basis, 2 entry
// basis, 3 standalone solve).
void lpRouteTallyRecovered(int step);
void lpRouteTallyStandard(int64_t iterations, double seconds);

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
// "root", "mip").
const char* lpRouteClassName(LpRouteClass cls);

#endif  // LP_IFACE_LP_ROUTE_TALLY_H_
