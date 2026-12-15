/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/UserSolutionState.h
 * @brief The state of the user-solution path that HighsMipSolverData holds:
 * the node cadence of the user-solution query, the node points deferred to
 * the main thread, the effective original-space boxes published to the
 * heuristic hook, and the certification of user-supplied solutions with its
 * cleanup worker.
 *
 * The functions that use it read the solver's callback, model, postsolve
 * stack and bounds and are members of HighsMipSolverData
 * (MipSolverDataExternal.cpp: possiblyQueryExternalSolutionAtNode,
 * runDeferredNodeQueries, computeEffectiveOrigBounds;
 * MipSolverDataCertify.cpp: certifyUserSolution; queryExternalSolution in
 * HighsMipSolverData.cpp).
 */
#ifndef BEERS_MIP_USER_SOLUTION_STATE_H_
#define BEERS_MIP_USER_SOLUTION_STATE_H_

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <mutex>
#include <vector>

#include "beers/mip/LambdaCleanup.h"

namespace beers {
namespace mip {

// Held once per HighsMipSolverData (its user_solutions_); a sub-MIP
// constructs its own at the initial values below.  runSetup sets the
// cadence and empties the deferred queue at every (re)start;
// queryExternalSolution invalidates the cached certification before each
// callback.  Threads are stated per member.  The deferred_node_* tallies
// are only reported, but they stay here, beside the mutex that guards them
// and the queue whose changes they count, rather than in MipCounters.
struct UserSolutionState {
  // Node cadence for publishing LP points to the heuristic hook
  // (HighsCallback::mip_node_query_frequency, read in runSetup; 0 = off).
  // Tree workers read it at every evaluated node.
  int64_t usersol_node_freq_ = 0;
  // Depth of the node whose LP point the Dive-origin query publishes
  // (possiblyQueryExternalSolutionAtNode), -1 at every other origin; copied
  // into HighsCallbackOutput::mip_node_depth.  Main thread only.
  int64_t usersol_query_depth_ = -1;
  // The point the Dive-origin query publishes: the calling tree search's
  // node relaxation point (possiblyQueryExternalSolutionAtNode), nullptr at
  // every other origin and for heuristic dives, which publish getLp()'s.
  // Main thread only.
  const std::vector<double>* usersol_node_point_ = nullptr;
  // Evaluated open nodes counted for the cadence, by every tree worker.
  std::atomic<int64_t> usersol_node_count_{0};
  // Node points the cadence picked while the parallel lock was on.  The
  // heuristic hook is main-thread-only (it reads and writes the shared
  // solver data; its incumbents enter through the serial addIncumbent), so
  // possiblyQueryExternalSolutionAtNode copies the worker's node point here
  // and the main thread replays it through the Dive origin at the tree's
  // next sync (runDeferredNodeQueries: the top of each barrier-loop round,
  // each pause of the asynchronous loop).  Only with a hook installed; a
  // plain user callback keeps the serial-only query.  The queue keeps the
  // newest kMaxDeferredNodeQueries points (fewer when that many would
  // exceed kMaxDeferredNodeDoubles), so it also bounds the replay work of
  // one sync, during which every worker waits.  All fields under
  // deferred_node_mx_; tree workers push, the main thread drains, and
  // runSetup and the solving report read and clear them.
  struct DeferredNodeQuery {
    int64_t depth;
    std::vector<double> point;
  };
  static constexpr size_t kMaxDeferredNodeQueries = 16;
  static constexpr size_t kMaxDeferredNodeDoubles = size_t{1} << 22;
  std::mutex deferred_node_mx_;
  std::deque<DeferredNodeQuery> deferred_node_queries_;
  int64_t deferred_node_buffered_ = 0;   // cadence points copied
  int64_t deferred_node_evicted_ = 0;    // displaced by a newer point
  int64_t deferred_node_replayed_ = 0;   // replayed to the hook
  int64_t deferred_node_discarded_ = 0;  // left at a limit or a restart
  int64_t deferred_node_syncs_ = 0;      // syncs that replayed any
  int64_t deferred_node_max_per_sync_ = 0;

  // Queues the node point of a tree worker under the parallel lock, the
  // newest kept: an older point is staler (its node has moved on).  The
  // queue holds at most kMaxDeferredNodeQueries points, fewer when that
  // many would exceed kMaxDeferredNodeDoubles.
  void deferNodeQuery(DeferredNodeQuery&& q) {
    // (copies: std::min binds references, which would odr-use the members)
    const size_t max_points = kMaxDeferredNodeQueries;
    const size_t max_doubles = kMaxDeferredNodeDoubles;
    const size_t cap = std::max<size_t>(
        1, std::min(max_points, max_doubles / q.point.size()));
    std::lock_guard<std::mutex> lk(deferred_node_mx_);
    while (deferred_node_queries_.size() >= cap) {
      deferred_node_queries_.pop_front();
      ++deferred_node_evicted_;
    }
    deferred_node_queries_.push_back(std::move(q));
    ++deferred_node_buffered_;
  }
  // The queued points, oldest first; the queue is left empty.
  std::deque<DeferredNodeQuery> takeDeferredNodeQueries() {
    std::deque<DeferredNodeQuery> pending;
    {
      std::lock_guard<std::mutex> lk(deferred_node_mx_);
      pending.swap(deferred_node_queries_);
    }
    return pending;
  }
  // The tally of one sync that replayed `done` of the taken points and left
  // `left` at a limit.
  void noteDeferredReplay(size_t done, size_t left) {
    std::lock_guard<std::mutex> lk(deferred_node_mx_);
    deferred_node_replayed_ += done;
    ++deferred_node_syncs_;
    deferred_node_max_per_sync_ =
        std::max<int64_t>(deferred_node_max_per_sync_, done);
    deferred_node_discarded_ += left;
  }
  // Drops the queued points (a restart re-presolves: points in the old
  // column space are void).
  void discardDeferredNodeQueries() {
    std::lock_guard<std::mutex> lk(deferred_node_mx_);
    deferred_node_discarded_ += deferred_node_queries_.size();
    deferred_node_queries_.clear();
  }

  // Effective original-space column boxes for the heuristic hook
  // (computeEffectiveOrigBounds): computed once, at the first kFirstRootLp
  // hook call of the solve; empty when unavailable.  Main thread only.
  bool eff_orig_bounds_computed_ = false;
  std::vector<double> eff_orig_col_lower_, eff_orig_col_upper_;

  // Cleanup worker for the USER-SOLUTION path (candidate dual re-derivation
  // in repairAtFixedPrimal).  Deliberately NOT borrowed from a search:
  // those are per-search precisely so concurrent workers never share an LP,
  // and this path runs from the callback, off the search threads.  It also
  // carries a structurally different LP -- the elastic min-violation build,
  // exact row bounds plus slack columns -- which run() must never inherit.
  LambdaCleanupWorker user_solution_cleanup_worker_;
  // Outcome of the last user-solution CERTIFICATION (feasibility gate plus,
  // where it applies, the dual re-derivation).  A callback that holds several
  // candidates certifies them one by one through
  // HighsCallbackInput::trySolution while it can still act on the verdict; the
  // point it finally arms is then certified a second time by the deferred
  // handler of queryExternalSolution.  Caching the last verdict keeps that
  // second pass free -- it is the same point, and certifying it again would
  // re-solve the repair LP.  Keyed by the point itself, so a stale entry can
  // never be mistaken for a fresh one.  Main thread only (the callback runs
  // with the parallel lock off).
  struct UserSolutionCertification {
    bool valid = false;
    std::vector<double> point;    // certified point, original space
    bool accepted = false;        // passed the certification gate
    std::vector<double> reduced;  // the (possibly repaired) reduced point
    double objective = 0;
    bool repaired = false;  // accepted only after re-deriving its duals
    double repair_residual = 0;
  };
  UserSolutionCertification user_solution_cert_;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_USER_SOLUTION_STATE_H_
