/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/AsyncTreeSearch.h
 * @brief The asynchronous tree search of models with complementarity pairs
 * at two or more threads (AsyncTreeSearch).
 */
#ifndef BEERS_MIP_ASYNC_TREE_SEARCH_H_
#define BEERS_MIP_ASYNC_TREE_SEARCH_H_

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <functional>
#include <memory>
#include <mutex>
#include <vector>

#include "beers/mip/TreeSearchDriver.h"
#include "mip/HighsNodeQueue.h"

namespace beers {
namespace mip {

// The asynchronous tree search of a model with complementarity pairs at two
// or more threads (bilevel_parallel_tree; docs/parallel_tree_search.md).
// TreeSearchDriver::run runs the serial tree first and hands the tree over
// once the frontier gate has armed and the workers exist; one object serves
// one hand-over.  run() returns true when the tree ends in a restart (the
// driver's performRestart has run) and the caller must re-evaluate the root.
//
// The tree uses the driver's per-node steps (evaluateNode, pruneNode,
// separateAndStoreBasis, runHeuristics, diveWorker, backtrackPlunge), its
// synchronisation steps (syncSolutions, rebaseWorkerLimits, syncPools,
// syncGlobalDomain, syncGlobalPseudoCost, resetGlobalDomain, syncSepaStats)
// and its restart vote (checkRestart, recordRestartVote, performRestart),
// as a friend of TreeSearchDriver.  The incumbent restart check of the
// serial loop (incumbentRestartDue in TreeSearchDriver::run) comes in as its
// call and the three locals the check shares with its caller.
//
// Threads.  Worker 0 runs on the thread that calls run(); workers 1..k-1
// are tasks of the driver's task group (tg).  handOver() runs before the
// first task is spawned and finish() after tg.taskWait(), with no other
// worker alive; the spawn and the wait order their writes and reads against
// the workers'.  Between them, each member is used as follows:
//   * driver_, mip_, mipdata_, options_mip_, timer_, solution_objective_,
//     submip, tg, k, W (the reference), tally (the reference): set by the
//     constructor, never reassigned.  timer_, solution_objective_ and tg are
//     used by worker 0 only.
//   * W[i] (the worker objects): worker i during its plunges and node
//     refills; worker 0 reads and writes every W[i] at a pause, while every
//     other worker that has entered its loop is parked (a worker that enters
//     during a pause parks before it touches W), and votes on W[0].
//   * incumbentRestartDue, check_site, check_touched_domain,
//     check_closed_tree: worker 0 only, at a pause.
//   * prephase_peak (written by handOver()), stock_votes and
//     async_bb_interval (const, set by the constructor): read-only while
//     the workers run (async_bb_interval by every worker
//     under st.gmx, stock_votes by worker 0, prephase_peak by finish()).
//   * last_pause_time: worker 0 only (handOver(), its loop, the pause).
//   * st.gmx guards st.pub (the public queues' contents), st.pubcount,
//     st.sinceLb, st.idle, st.active, st.abandoned_lb and st.abandoned_open;
//     every worker takes it, and so does worker 0 for the bounding, the
//     bound and the clearing at a pause.  st.steals is a relaxed atomic,
//     incremented under st.gmx.
//   * st.stats_mx guards st.pending_nbh_queries and the statistics each
//     plunge flushes into mipdata_ (with mipdata_'s pruned_treeweight, which
//     heuristicsAllowed reads under it); worker 0 casts its stock vote under
//     it.
//   * st.park_mx with st.park_cv: a worker parks under st.park_mx until
//     st.epoch moves or st.stop is set; worker 0 clears st.pausing and
//     advances st.epoch under st.park_mx at the end of a pause and notifies,
//     and runWorkers() advances st.epoch under it once worker 0 has left its
//     loop.  st.pausing is set by worker 0 without the lock and read by the
//     workers both without it (to decide to park) and under it (in park).
//   * st.pause_req, st.parked, st.running, st.stop, st.infeasible: atomics
//     with sequentially consistent operations.  pause_req: every worker adds
//     (a buffered solution), worker 0 adds (a restart verdict), reads and
//     resets it.  parked: the parked workers count themselves in and out;
//     worker 0 waits on it.  running: workers 1..k-1 count themselves in and
//     out of their loop; worker 0 waits on it.  stop: any worker sets it,
//     every worker reads it.  infeasible: set by a worker whose global
//     domain is infeasible and by worker 0 at a pause; read by worker 0 and
//     finish().  st.pauses is a relaxed atomic, written by worker 0.
//   * st.restart_due, st.restart, st.vote_nodes, st.due_weight,
//     st.fixing_rate: worker 0 only (its loop and the pause; handOver()
//     sets st.vote_nodes and st.fixing_rate); finish() reads st.restart.
//   * tally: the shared tally of all worker queues, updated lock-free by
//     the queues themselves (HighsNodeQueue::SharedTally).
//   * in_worker_loop (AsyncTreeSearch.cpp): thread-local.
class AsyncTreeSearch {
 public:
  AsyncTreeSearch(TreeSearchDriver& driver,
                  std::function<bool()> incumbentRestartDue,
                  const char*& check_site, bool& check_touched_domain,
                  bool& check_closed_tree);
  bool run();

 private:
  using RestartVote = TreeSearchDriver::RestartVote;

  // --- phases of run() ---
  void handOver();
  void runWorkers();
  // The bookkeeping after every worker has left its loop; true = restart.
  bool finish();

  // --- the workers ---
  void wakeQueuedWorkers();
  void workerLoop(HighsInt i);
  bool heuristicsAllowed();
  void plunge(HighsInt i);
  void drainLiveToPublic(HighsInt i);
  bool takeNode(HighsInt i, HighsNodeQueue::OpenNode& out,
                bool& counted_idle);
  void park(HighsInt i);

  // --- the pause (worker 0) ---
  void flushPendingQueries();
  bool incumbentRestartDueAtPause();
  void pauseAndSync();
  void recountRetained();
  void setHeuristicWorkers();

  // --- the tree's end ---
  void detachTally();
  // -V: one line per asynchronous tree; tail ends it (" restart").
  void reportAsyncTree(const char* tail);

  TreeSearchDriver& driver_;
  // The driver members the tree reads, under the driver's names.
  HighsMipSolver& mip_;
  HighsMipSolverData* mipdata_;
  const HighsOptions* options_mip_;
  HighsTimer& timer_;
  double& solution_objective_;
  const bool submip;
  highs::parallel::TaskGroup& tg;
  // The driver's incumbent restart check and the locals it shares with its
  // caller: the log text of the check site, whether the check touched the
  // global domain, whether it closed the tree.
  std::function<bool()> incumbentRestartDue;
  const char*& check_site;
  bool& check_touched_domain;
  bool& check_closed_tree;

  // The number of workers and the workers (mipdata_->workers).
  const HighsInt k;
  std::deque<HighsMipWorker>& W;
  // The state the workers share (see the threads statement above).
  struct AsyncState {
    std::mutex gmx;                          // public queues + idle count
    std::vector<std::unique_ptr<HighsNodeQueue>> pub;
    std::vector<int64_t> pubcount;           // active nodes per public queue
    std::vector<int64_t> sinceLb;            // best-bound cadence per worker
    std::mutex stats_mx;                     // flushStatistics into mipdata
    // Clique neighbourhood queries flushed since the last pause (under
    // stats_mx), added to the clique table at the pause.
    int64_t pending_nbh_queries = 0;
    std::mutex park_mx;
    std::condition_variable park_cv;
    std::atomic<int> pause_req{0};
    std::atomic<bool> pausing{false};
    std::atomic<int> parked{0};
    std::atomic<uint64_t> epoch{0};
    int idle = 0;                            // under gmx
    // Workers inside their loop (under gmx).  A spawned worker task need
    // not start: the scheduler hands a pushed task to an idle thread only
    // if the push finds that thread on its sleeper stack, and the main
    // thread runs worker 0 instead of joining, so a missed wake-up leaves
    // the task queued until the final taskWait.  Termination therefore
    // counts the workers that entered, not k.
    int active = 0;
    std::atomic<int> running{0};             // workers 1..k-1 inside the loop
    std::atomic<bool> stop{false};
    std::atomic<bool> infeasible{false};
    std::atomic<int64_t> steals{0};
    std::atomic<int64_t> pauses{0};
    // Node stacks dropped on a limit stop (HighsSearch::abandonOpenNodes):
    // their bound and count, under gmx.
    double abandoned_lb = kHighsInf;
    int64_t abandoned_open = 0;
    // Tree restart (main thread only: worker 0 votes, the pause decides).
    // restart_due: worker 0's stock vote said restart, the next pause
    // confirms; restart: confirmed, the loop stops and the driver
    // restarts.
    bool restart_due = false;
    bool restart = false;
    // Vote weight: one per 100 nodes of all workers since the last vote
    // (the serial tree votes about once per 100 nodes, and the huge-tree
    // threshold grows with the leaf count, so one vote per worker-0 dive
    // would fall behind the threshold k times faster).  vote_nodes is the
    // node count of the last vote, due_weight the weight of the verdict
    // the pause re-casts.
    int64_t vote_nodes = 0;
    HighsInt due_weight = 1;
    // percentageInactiveIntegers() as of the last pause: it reads the
    // master domain and the integer column set, which change only there.
    double fixing_rate = -1.0;
  };
  AsyncState st;
  // mipdata_'s tally of the tree's node queues (MipLimits).
  HighsNodeQueue::SharedTally& tally;
  // Footprint of the serial tree's queue at the hand-over.
  double prephase_peak = 0.0;
  // Whether worker 0 casts the stock restart vote.
  const bool stock_votes;
  // Best-bound cadence of the node refills (bilevel_best_bound_node_interval).
  const HighsInt async_bb_interval;
  // Solve time of the last pause; the heartbeat counts from it.
  double last_pause_time = 0.0;
};

}  // namespace mip
}  // namespace beers

#endif
