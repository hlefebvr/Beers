/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/mip/AsyncTreeSearch.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <iostream>
#include <memory>
#include <mutex>
#include <numeric>
#include <thread>
#include <utility>
#include <vector>

#include "beers/util/env_flag.hpp"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsNodeQueue.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsSearch.h"

namespace beers {
namespace mip {

namespace {
// Plunge length of an asynchronous worker's dive.
constexpr HighsInt async_plunge = 100;
// Interval of the unconditional pause.
constexpr double heartbeat_secs = 5.0;
}  // namespace

AsyncTreeSearch::AsyncTreeSearch(TreeSearchDriver& driver,
                                 std::function<bool()> incumbentRestartDue_,
                                 const char*& check_site_,
                                 bool& check_touched_domain_,
                                 bool& check_closed_tree_)
    : driver_(driver),
      mip_(driver.mip_),
      mipdata_(driver.mipdata_),
      options_mip_(driver.options_mip_),
      timer_(driver.timer_),
      solution_objective_(driver.solution_objective_),
      submip(driver.submip),
      tg(driver.tg),
      incumbentRestartDue(std::move(incumbentRestartDue_)),
      check_site(check_site_),
      check_touched_domain(check_touched_domain_),
      check_closed_tree(check_closed_tree_),
      k(driver.num_workers),
      W(mipdata_->workers),
      tally(mipdata_->limits_.async_queue_tally_),
      // The stock vote runs only where the serial tree's does:
      // restartAllowed() is false on a pure-pair model (and only a restart
      // can make it false later), so on those the worker loop runs without
      // restarts.  It reads the options, the restart state and the model,
      // which the hand-over does not change.
      stock_votes(!submip && mipdata_->restartAllowed()),
      async_bb_interval(options_mip_->bilevel_best_bound_node_interval > 0
                            ? options_mip_->bilevel_best_bound_node_interval
                            : 10) {}

// =========================================================================
// Asynchronous tree search (pair models, bilevel_parallel_tree).
// Rationale and measurements:
// docs/parallel_tree_search.md.
//
// Why not the barrier loop: on 4 cores it reaches 1.2-1.65x of the serial
// node rate against a hardware ceiling of 3.4-4.0x, and the busiest worker
// is inside node processing for only 40-46% of the wall -- the rest is the
// main thread's per-plunge serial barrier (spill every open node, sync
// pools/domains, prune the frontier, reset every worker's domain, refill).
// Tree growth is 1.0 on this class, so the loss is all node rate.
//
// Design:
//  * Every worker owns its subtree.  Its LIVE queue (worker.nodequeue) is
//    written by HighsSearch during a plunge and touched by nobody else; at
//    every plunge end it drains into the worker's PUBLIC queue.  A worker
//    refills from its own public queue (best-estimate, with the usual
//    best-bound cadence); an idle worker steals the best-bound node from
//    the public queue holding the most open nodes.  All public-queue
//    traffic and the idle bookkeeping go through ONE mutex -- a few
//    operations per 100-node plunge, so it never contends -- which also
//    makes termination exact: all workers idle and all public queues empty.
//  * Hot path: the incumbent OBJECTIVE only.  A worker that accepts a
//    solution publishes the tightened limits lock-free
//    (async_upper_limit_) and every worker prunes against them at its next
//    node.  Nothing else is shared between pauses.
//  * Everything else moves at a PAUSE: the solutions themselves (the serial
//    addIncumbent, which also drives root reduced-cost tightenings), cut /
//    pseudocost / global-domain sync, bounding of every queue against the
//    new cutoff, display, limits, the node-heuristic hook.  Pauses are
//    event-driven (a buffered solution) plus a heartbeat; workers park at
//    their next plunge end, so a pause costs one plunge of straggling and
//    happens a handful of times per solve instead of every plunge.
//  * Soundness invariant: every fact in a worker's global-domain copy is
//    globally cutoff-valid (the copies only ever receive the master's
//    changes at a pause plus propagation over globally valid cuts).  Copies
//    may then differ between pauses only by such facts, so a node moved
//    between workers decodes to a subproblem that differs from the
//    original by a region holding no improving solution -- wasted work at
//    worst, never a lost optimum.  Each pause re-equalises the copies.
//  * Tree restarts (issue #82): worker 0 casts the stock huge-tree vote at
//    its dive ends on the statistics all workers flushed, a verdict asks
//    for a pause, and the pause re-casts it on the synced state; a
//    confirmed restart stops the parked workers, and the driver restarts
//    once they have all left.  The incumbent trigger of a model with integer
//    columns is checked at each pause on the synced incumbent; the
//    pure-pair incumbent trigger stays off here (no consistent benefit
//    measured, measured_negatives.md), so pure-pair models restart only
//    serially.
//  * Not deterministic: who steals what depends on timing.  Measure with
//    several seeds.
// =========================================================================

bool AsyncTreeSearch::run() {
  handOver();
  runWorkers();
  return finish();
}

// The hand-over: the global queue becomes worker 0's public queue, the
// queues join the shared tally, and the vote state, the best-bound
// interval, the pause clock and the heuristic workers take their start
// values.
void AsyncTreeSearch::handOver() {
  st.pub.reserve(k);
  for (HighsInt i = 0; i < k; ++i) {
    st.pub.emplace_back(new HighsNodeQueue());
    st.pub.back()->setNumCol(mip_.numCol());
    st.pub.back()->setOptimalityLimit(mipdata_->optimality_limit);
  }
  st.pubcount.assign(k, 0);
  st.sinceLb.assign(k, 0);
  // The busy-time profile covers exactly the workers that exist here.
  mipdata_->counters_.worker_busy_time_.resize(k);
  // The open nodes so far are in the global queue; they become worker 0's
  // subtree and the others steal from it.  The queue is handed over whole:
  // moving the nodes one by one re-links every domain change of every node
  // into the per-column sets, O(open x depth) -- 24 s on the 5k open nodes
  // of nexp-150-20-8-5_0_100 (depth ~1000 each), with no limit check
  // inside.  The suboptimal nodes (inside the gap tolerance) come
  // along; the public queues already hold such nodes after any pause's
  // performBounding, and nothing pops them.
  std::swap(*st.pub[0], mipdata_->nodequeue);
  st.pubcount[0] = st.pub[0]->numActiveNodes();
  // The tree memory accounting: every worker queue, live and public, adds
  // its storage to the shared tally after each change (lock-free), so the
  // limit (HighsSearch::checkLocalLimits, memoryStop) and the report see
  // the frontier the loop holds.  The LP solver state the limit adds is
  // recounted here and at every pause, with the workers parked.
  prephase_peak = st.pub[0]->peakFootprintBytes();
  for (HighsInt i = 0; i < k; ++i) {
    st.pub[i]->setSharedTally(&tally);
    W[i].nodequeue.setSharedTally(&tally);
  }
  recountRetained();
  mipdata_->limits_.async_queue_tally_live_ = true;
  if (stock_votes) st.fixing_rate = mipdata_->percentageInactiveIntegers();
  st.vote_nodes = mipdata_->num_nodes;

  last_pause_time = timer_.read();

  setHeuristicWorkers();
}

// The workers: worker 0 on this thread, the others as tasks of the
// driver's task group; returns once every worker has left its loop.
void AsyncTreeSearch::runWorkers() {
  mip_.setParallelLock(true);
  // A spawned worker may start late (wakeQueuedWorkers), or, on a tree
  // that ends first, only at the taskWait below (then after the stop, and
  // it leaves at once): the termination test counts the workers that
  // entered (st.active), never k.
  for (HighsInt i = 1; i < k; ++i) tg.spawn([this, i] { workerLoop(i); });
  workerLoop(0);
  st.stop.store(true);
  {
    std::lock_guard<std::mutex> lk(st.park_mx);
    st.epoch.fetch_add(1);
  }
  st.park_cv.notify_all();
  tg.taskWait();
  mip_.setParallelLock(false);
  flushPendingQueries();
}

// A worker task the scheduler did not hand over at its spawn (the push
// found no thread on the sleeper stack: the thread had just started or
// was between its last failed steal and going to sleep) stays queued in
// the main thread's deque, and worker 0 would run the whole tree alone.
// A later push from the same deque hands its oldest queued task to every
// thread on the sleeper stack by then, so until every worker has entered,
// worker 0 pushes an empty task at the top of each pass of its loop and
// joins it at once.  The empty task is the newest, so a sleeper gets a
// worker task first (parallel_tree_search.md, "Worker start").
void AsyncTreeSearch::wakeQueuedWorkers() {
  highs::parallel::TaskGroup wake;
  wake.spawn([] {});
  wake.taskWait();
}

// --- the worker loop ---------------------------------------------------
// A worker loop runs for the whole tree.  It is spawned as a scheduler
// task, and HiGHS's deque runs stolen tasks INLINE while a thread waits
// on a nested TaskGroup -- so any code inside a plunge that spawned tasks
// (parallel simplex, the clique table's for_each) could start a second
// worker loop on a thread already running one, double-counting `running`
// and deadlocking the pause.  Today nothing under the parallel lock
// spawns (parallel simplex is disabled upstream, the clique for_each is
// lock-gated, sub-MIPs run one worker); this guard turns a future
// violation into an assert instead of a hang.  The pause itself runs
// with the lock off and may spawn nested tasks (the clique table's
// for_each, for one).  That is fine: the main thread's taskWait on such
// a nested group pops only tasks above the group's deque head, never an
// older, still queued worker-loop task; an idle thread may steal such a
// task during the pause, and that worker increments `running`, sees
// `pausing` and parks before it touches shared state.
static thread_local bool in_worker_loop = false;
void AsyncTreeSearch::workerLoop(HighsInt i) {
  assert(!in_worker_loop);
  in_worker_loop = true;
  HighsNodeQueue::OpenNode node;
  bool counted_idle = false;
  {
    std::lock_guard<std::mutex> lk(st.gmx);
    ++st.active;
  }
  if (i > 0) st.running.fetch_add(1);
  while (!st.stop.load()) {
    // The free-memory floor, after each plunge and at each idle poll.
    // memoryStop tests it at the pauses, which worker 0 runs, but worker
    // 0 does not pause while it runs a guessed-cutoff sub-MIP call and
    // sub-MIPs do not test it, so the other workers do; their stop ends
    // the call (tree_stop).  Between the readings (one per 0.25 s of
    // solve time over all callers) a test is one clock read.
    if (!submip && mipdata_->freeMemoryFloorReached()) {
      st.stop.store(true);
      break;
    }
    if (i == 0) {
      if (st.running.load() < k - 1) wakeQueuedWorkers();
      if (st.pause_req.load() > 0 ||
          timer_.read() - last_pause_time >= heartbeat_secs) {
        pauseAndSync();
        if (st.stop.load()) break;
      }
    } else if (st.pausing.load()) {
      park(i);
      continue;
    }
    if (takeNode(i, node, counted_idle)) {
      W[i].search_ptr_->installNode(std::move(node));
      plunge(i);
      if (W[i].search_ptr_->checkLocalLimits()) st.stop.store(true);
      if (i == 0 && stock_votes && !st.restart_due) {
        // The stock restart vote at worker 0's dive ends, on the
        // statistics every worker flushed into mipdata so far (read
        // under the same lock the flushes take) and the fixing rate of
        // the last pause.  A restart verdict asks for a pause, which
        // confirms it.
        std::lock_guard<std::mutex> lk(st.stats_mx);
        const HighsInt weight = static_cast<HighsInt>(std::max<int64_t>(
            1, (mipdata_->num_nodes - st.vote_nodes) / 100));
        const RestartVote vote =
            driver_.checkRestart(W[0], weight, st.fixing_rate);
        if (vote != RestartVote::kNoCheck)
          st.vote_nodes = mipdata_->num_nodes;
        if (vote == RestartVote::kWouldRestart) {
          st.restart_due = true;
          st.due_weight = weight;
          st.pause_req.fetch_add(1);
        } else {
          driver_.recordRestartVote(vote, weight);
        }
      }
      continue;
    }
    if (st.stop.load()) break;
    std::this_thread::sleep_for(std::chrono::microseconds(200));
  }
  {
    std::lock_guard<std::mutex> lk(st.gmx);
    if (counted_idle) --st.idle;
    --st.active;
  }
  if (i > 0) st.running.fetch_sub(1);
  in_worker_loop = false;
}

// moreHeuristicsAllowed reads pruned_treeweight, which the other
// workers' flushes write under stats_mx: read it under the same
// lock (once per plunge, never inside the dive).
bool AsyncTreeSearch::heuristicsAllowed() {
  std::lock_guard<std::mutex> lk(st.stats_mx);
  return mipdata_->moreHeuristicsAllowed();
}

// --- one plunge on the installed node (processNode without the barrier
//     bookkeeping); ends with the search holding no node -------------
void AsyncTreeSearch::plunge(HighsInt i) {
  struct BusyTimer {
    std::vector<double>& acc;
    HighsInt idx;
    std::chrono::steady_clock::time_point t0;
    BusyTimer(std::vector<double>& a, HighsInt i)
        : acc(a), idx(i), t0(std::chrono::steady_clock::now()) {}
    ~BusyTimer() {
      acc[idx] += std::chrono::duration<double>(
                      std::chrono::steady_clock::now() - t0)
                      .count();
    }
  } busy_timer(mipdata_->counters_.worker_busy_time_, i);
  HighsMipWorker& worker = W[i];
  driver_.evaluateNode(i);
  if (!driver_.pruneNode(i) && !worker.search_ptr_->checkLocalLimits() &&
      !driver_.separateAndStoreBasis(i)) {
    worker.getConflictPool().performAging();
    HighsInt iterlimit =
        10 * std::max(
                 worker.search_ptr_->relaxation().averageSolveIterations(),
                 mipdata_->avgrootlpiters);
    iterlimit = std::max({HighsInt{10000}, iterlimit,
                          HighsInt((3 * mipdata_->firstrootlpiters) / 2)});
    worker.search_ptr_->relaxation().setIterationLimit(iterlimit);
    bool considerHeuristics = true;
    // The guessed-cutoff sub-MIP runs on its own work schedule, outside
    // the stock heuristic budget, on worker 0 only: the pause runs on
    // worker 0, so no pause waits for a call (runGuessedCutoffSubMip).
    if (i == 0) mipdata_->runGuessedCutoffSubMip(worker, &st.stop);
    while (true) {
      if (considerHeuristics && worker.getAllowHeuristics() &&
          heuristicsAllowed()) {
        if (driver_.runHeuristics(i)) break;
      }
      considerHeuristics = false;
      if (worker.getGlobalDomain().infeasible()) break;
      if (driver_.diveWorker(i, kHighsIInf)) break;
      if (worker.search_ptr_->checkLimits(
              worker.search_ptr_->getLocalNodes()))
        break;
      if (worker.search_ptr_->getLocalNodes() >= async_plunge) break;
      if (driver_.backtrackPlunge(i)) break;
    }
  }
  if (worker.search_ptr_->hasNode()) {
    // Limit-aware: a stack left over at a limit is never processed (the
    // worker loop stops right after the plunge), so keep only its bound.
    int64_t n = 0;
    const double lb =
        worker.search_ptr_->openNodesToQueue(worker.nodequeue, &n);
    if (n > 0) {
      std::lock_guard<std::mutex> lk(st.gmx);
      st.abandoned_lb = std::min(st.abandoned_lb, lb);
      st.abandoned_open += n;
    }
  }
  drainLiveToPublic(i);
  {
    std::lock_guard<std::mutex> lk(st.stats_mx);
    worker.search_ptr_->flushStatistics(mip_);
    driver_.syncSepaStats(worker, &st.pending_nbh_queries);
    mipdata_->heuristics.flushStatistics(mip_, worker);
  }
  if (!worker.solutions_.empty()) st.pause_req.fetch_add(1);
  if (worker.getGlobalDomain().infeasible()) {
    // The worker's global domain is a superset of nothing improving:
    // the whole tree is done.
    st.infeasible.store(true);
    st.stop.store(true);
  }
}

// --- queue traffic (all under gmx) -----------------------------------
void AsyncTreeSearch::drainLiveToPublic(HighsInt i) {
  HighsNodeQueue& live = W[i].nodequeue;
  if (live.numNodes() == 0) return;
  std::lock_guard<std::mutex> lk(st.gmx);
  // At a limit (the worker loop stops right after) keep only their
  // bound, as the flush does.  Otherwise the live queue's path tree is
  // copied into the public queue whole, each segment once, so the nodes
  // keep the prefixes they share (one by one, every node would get a
  // copy of its whole stack).
  if (W[i].search_ptr_->checkLocalLimits()) {
    st.abandoned_lb = std::min(st.abandoned_lb, live.getBestLowerBound());
    st.abandoned_open += live.numActiveNodes();
    live.clear();
  } else {
    st.pub[i]->absorb(live);
  }
  st.pubcount[i] = st.pub[i]->numActiveNodes();
}

// Refill from my own public queue, else steal the best-bound node from
// the public queue with the most open nodes.  Returns false with the
// caller marked idle (under the same lock, so the termination test
// below cannot see a worker that is about to pop).
bool AsyncTreeSearch::takeNode(HighsInt i, HighsNodeQueue::OpenNode& out,
                               bool& counted_idle) {
  std::lock_guard<std::mutex> lk(st.gmx);
  if (counted_idle) {
    --st.idle;
    counted_idle = false;
  }
  // Best-bound cadence: every async_bb_interval refills, take the node
  // with the smallest lower bound over ALL public queues, not just my
  // own.  Under the barrier loop worker 0 always took the global
  // best-bound node; per-queue cadences let the global minimum sit
  // unprocessed in one worker's queue and the reported dual bound
  // stalls (measured on OR30x250: 3.6x the nodes, a smaller bound move).
  if (++st.sinceLb[i] >= async_bb_interval) {
    st.sinceLb[i] = 0;
    HighsInt jmin = -1;
    double lbmin = kHighsInf;
    for (HighsInt j = 0; j < k; ++j) {
      if (st.pubcount[j] == 0) continue;
      const double lbj = st.pub[j]->getBestLowerBound();
      if (lbj < lbmin) {
        lbmin = lbj;
        jmin = j;
      }
    }
    if (jmin >= 0) {
      out = std::move(st.pub[jmin]->popBestBoundNode());
      st.pubcount[jmin] = st.pub[jmin]->numActiveNodes();
      if (jmin != i) st.steals.fetch_add(1, std::memory_order_relaxed);
      return true;
    }
  }
  HighsNodeQueue& mine = *st.pub[i];
  if (!mine.empty()) {
    out = std::move(mine.popBestNode());
    st.pubcount[i] = mine.numActiveNodes();
    return true;
  }
  HighsInt donor = -1;
  int64_t best = 0;
  for (HighsInt j = 0; j < k; ++j)
    if (j != i && st.pubcount[j] > best) {
      best = st.pubcount[j];
      donor = j;
    }
  if (donor >= 0) {
    out = std::move(st.pub[donor]->popBestBoundNode());
    st.pubcount[donor] = st.pub[donor]->numActiveNodes();
    st.steals.fetch_add(1, std::memory_order_relaxed);
    return true;
  }
  ++st.idle;
  counted_idle = true;
  if (st.idle == st.active) {
    // Every worker inside the loop is idle and no public queue holds an
    // active node, so nothing can appear any more: the tree is
    // exhausted.  A worker that has not entered holds no node; when it
    // does enter, it sees the stop and leaves.
    bool all_empty = true;
    for (HighsInt j = 0; j < k; ++j) all_empty = all_empty && st.pubcount[j] == 0;
    if (all_empty) st.stop.store(true);
  }
  return false;
}

// --- parking (workers 1..k-1) and the pause (worker 0) ---------------
// pausing is read and cleared under park_mx: a worker that saw a stale
// `pausing` must not park against an epoch the coordinator has already
// advanced (it would wait for the NEXT pause while the coordinator waits
// for parked == 0 -- a deadlock).
void AsyncTreeSearch::park(HighsInt i) {
  (void)i;
  std::unique_lock<std::mutex> lk(st.park_mx);
  if (!st.pausing.load() || st.stop.load()) return;
  const uint64_t e = st.epoch.load();
  st.parked.fetch_add(1);
  st.park_cv.wait(lk, [&] { return st.epoch.load() != e || st.stop.load(); });
  st.parked.fetch_sub(1);
}

// The deferred clique queries: only with every other worker parked or
// gone, because their separation reads the clique table's count.
void AsyncTreeSearch::flushPendingQueries() {
  std::lock_guard<std::mutex> lk(st.stats_mx);
  mipdata_->cliquetable.getNumNeighbourhoodQueries() +=
      st.pending_nbh_queries;
  st.pending_nbh_queries = 0;
}

// The driver's incumbent restart check, its log lines naming the pause.
bool AsyncTreeSearch::incumbentRestartDueAtPause() {
  check_site = " at a pause";
  const bool due = incumbentRestartDue();
  check_site = "";
  return due;
}

void AsyncTreeSearch::pauseAndSync() {
  st.pauses.fetch_add(1, std::memory_order_relaxed);
  st.pausing.store(true);
  // Wait until every OTHER worker is either parked or has left the loop
  // (a stop request makes them leave instead of parking); only then is
  // it safe to drop the parallel lock and touch the shared structures.
  while (st.parked.load() < st.running.load())
    std::this_thread::sleep_for(std::chrono::microseconds(50));
  mip_.setParallelLock(false);
  flushPendingQueries();
  // Solutions first: addIncumbent broadcasts the bounds to every worker
  // and runs the root reduced-cost tightenings into the master domain.
  driver_.syncSolutions();
  // The heuristic hook (node PADM & co.) on the node points the workers
  // deferred since the last pause (possiblyQueryExternalSolutionAtNode):
  // after the buffered solutions, so its objective cut is the synced
  // incumbent, and before the limits are re-based and the queues
  // bounded, so an incumbent it finds takes effect in this pause.
  if (!submip) mipdata_->runDeferredNodeQueries();
  driver_.rebaseWorkerLimits();
  recountRetained();
  std::vector<HighsInt> all(k);
  std::iota(all.begin(), all.end(), 0);
  driver_.syncPools(all);
  driver_.syncGlobalDomain(all);
  if (!mipdata_->getDomain().infeasible()) mipdata_->getDomain().propagate();
  bool infeasible = mipdata_->getDomain().infeasible() || st.infeasible.load();
  // The incumbent the public queues were bounded against (the incumbent
  // trigger below decides only on that one).
  double bounded_ub = mipdata_->upper_bound;
  if (!infeasible) {
    {
      std::lock_guard<std::mutex> lk(st.gmx);
      for (HighsInt i = 0; i < k; ++i) {
        st.pub[i]->setOptimalityLimit(mipdata_->optimality_limit);
        mipdata_->pruned_treeweight +=
            st.pub[i]->performBounding(mipdata_->upper_limit);
        st.pubcount[i] = st.pub[i]->numActiveNodes();
      }
    }
    bounded_ub = mipdata_->upper_bound;
    driver_.syncGlobalPseudoCost();
    for (HighsInt i = 0; i < k; ++i)
      mipdata_->getPseudoCost().syncPseudoCost(W[i].getPseudocost());
    // Every worker copy of the global domain back to the master's
    // (serial; workers hold no node here).
    driver_.resetGlobalDomain(/*force=*/true, /*resetWorkers=*/true);
    // A user solution callback (no heuristic hook installed) runs on the
    // main thread with the lock off, so only here.
    if (!submip)
      mipdata_->queryExternalSolution(
          solution_objective_, kExternalMipSolutionQueryOriginBeforeDive);
    infeasible = mipdata_->getDomain().infeasible();
  }
  double lb = mipdata_->nodequeue.getBestLowerBound();
  int64_t open = 0;
  bool abandoned = false;
  {
    std::lock_guard<std::mutex> lk(st.gmx);
    lb = std::min(lb, st.abandoned_lb);
    open += st.abandoned_open;
    abandoned = st.abandoned_open > 0;
    for (HighsInt i = 0; i < k; ++i) {
      lb = std::min(lb, st.pub[i]->getBestLowerBound());
      open += st.pubcount[i];
    }
    if (infeasible) {
      for (HighsInt i = 0; i < k; ++i) st.pub[i]->clear();
      std::fill(st.pubcount.begin(), st.pubcount.end(), 0);
      open = 0;
      mipdata_->nodequeue.clear();
      mipdata_->pruned_treeweight = 1.0;
      lb = mipdata_->upper_bound;
      st.stop.store(true);
    }
  }
  mipdata_->updateLowerBound(std::min(mipdata_->upper_bound, lb));
  mipdata_->display_.display_open_nodes_override_ = open;
  mipdata_->printDisplayLine();
  if (mipdata_->checkLimits()) st.stop.store(true);
  // Tree restart, decided on the synced state (incumbents, bounding,
  // domain): the stock vote that worker 0 found due is cast again here,
  // since an incumbent this pause accepted can retract it.  Only with
  // open nodes left and nothing abandoned (an abandoned stack means a
  // limit fired).  The workers are parked, so after a stop here none
  // plunges again before the driver restarts.  The incumbent trigger runs
  // here for models with integer columns only (below); the pure-pair one
  // stays off in this loop (no consistent benefit measured,
  // measured_negatives.md).
  if (stock_votes)
    st.fixing_rate = mipdata_->percentageInactiveIntegers();
  if (st.restart_due && !st.stop.load() && open > 0 && !abandoned) {
    const RestartVote vote =
        driver_.checkRestart(W[0], st.due_weight, st.fixing_rate);
    if (vote == RestartVote::kWouldRestart) {
      st.restart = true;
      st.stop.store(true);
    } else {
      driver_.recordRestartVote(vote, st.due_weight);
    }
  }
  st.restart_due = false;
  // The incumbent-triggered restart of a model with integer columns, on
  // the incumbent this pause synced and bounded the public queues
  // against.  An incumbent the external-solution query accepted after
  // the bounding waits for the next pause (a buffered solution or the
  // heartbeat brings one), so the trigger never fires on a frontier
  // that was not bounded against it.
  if (!submip && !st.restart && !st.stop.load() && open > 0 &&
      !abandoned && mipdata_->upper_bound == bounded_ub &&
      (mipdata_->mixedPairRestartState() ||
       mipdata_->guessedCutoffApplies()) &&
      incumbentRestartDueAtPause()) {
    st.restart = true;
    st.stop.store(true);
  }
  if (!st.restart && check_touched_domain &&
      !mipdata_->getDomain().infeasible()) {
    driver_.resetGlobalDomain(/*force=*/true, /*resetWorkers=*/true);
    check_touched_domain = false;
  }
  // A check whose probe pass proved that no better solution exists
  // closes the tree.
  if (!st.restart && check_closed_tree) {
    std::lock_guard<std::mutex> lk(st.gmx);
    for (HighsInt i = 0; i < k; ++i) st.pub[i]->clear();
    std::fill(st.pubcount.begin(), st.pubcount.end(), 0);
    mipdata_->nodequeue.clear();
    mipdata_->pruned_treeweight = 1.0;
    mipdata_->updateLowerBound(mipdata_->upper_bound);
    mipdata_->display_.display_open_nodes_override_ = 0;
    st.infeasible.store(true);
    st.stop.store(true);
  }
  setHeuristicWorkers();
  mip_.setParallelLock(true);
  st.pause_req.store(0);
  last_pause_time = timer_.read();
  {
    std::lock_guard<std::mutex> lk(st.park_mx);
    st.pausing.store(false);
    st.epoch.fetch_add(1);
  }
  st.park_cv.notify_all();
  while (st.parked.load() > 0)
    std::this_thread::sleep_for(std::chrono::microseconds(20));
}

void AsyncTreeSearch::recountRetained() {
  double retained = 0;
  for (const HighsMipWorker& w : W)
    retained += double(w.getLpRelaxation().retainedBytes());
  mipdata_->limits_.async_retained_bytes_.store(int64_t(retained),
                                                std::memory_order_relaxed);
}

void AsyncTreeSearch::detachTally() {
  mipdata_->counters_.async_peak_footprint_bytes_ = std::max(
      {mipdata_->counters_.async_peak_footprint_bytes_, prephase_peak,
       double(tally.peakFootprintBytes.load(std::memory_order_relaxed))});
  mipdata_->limits_.async_queue_tally_live_ = false;
  for (HighsInt i = 0; i < k; ++i) {
    st.pub[i]->setSharedTally(nullptr);
    W[i].nodequeue.setSharedTally(nullptr);
  }
}

void AsyncTreeSearch::setHeuristicWorkers() {
  const HighsInt num_heur = mipdata_->upper_bound < kHighsInf
                                ? std::max(HighsInt{1}, (k + 3) / 4)
                                : std::max(HighsInt{1}, (k + 1) / 2);
  for (HighsInt i = 0; i < k; ++i) W[i].setAllowHeuristics(i < num_heur);
}

bool AsyncTreeSearch::finish() {
  // Final bookkeeping: buffered solutions, leftover nodes back into the
  // global queue (a time limit leaves some), bound and display.
  driver_.syncSolutions();
  if (st.restart) {
    // Every worker has left its loop (the taskWait of runWorkers), so
    // nothing touches worker state any more.  The buffered solutions are
    // in (they belong to the old presolved space), the frontier is
    // discarded as the serial restart discards the global queue, and the
    // worker objects go in the next driver's constructor
    // (destroyOldWorkers).
    for (HighsInt i = 0; i < k; ++i) st.pub[i]->clear();
    mipdata_->display_.display_open_nodes_override_ = -1;
    mipdata_->counters_.async_frontier_ = HighsNodeQueue::Footprint();
    detachTally();
    reportAsyncTree(" restart");
    driver_.performRestart();
    return true;
  }
  // Active nodes only: the suboptimal ones (inside the gap tolerance) are
  // unlinked from both pop trees -- popping them would spin on node -1 --
  // and nothing would process them anyway.  Their LOWER BOUNDS still count:
  // the barrier loop leaves such nodes in the global queue and reports a
  // dual bound below the incumbent; dropping them here would report gap 0
  // where the true residual is the gap tolerance (review 2026-09-22, S2).
  double lb_pub = st.abandoned_lb;
  int64_t open_pub = st.abandoned_open;
  for (HighsInt i = 0; i < k; ++i) {
    lb_pub = std::min(lb_pub, st.pub[i]->getBestLowerBound());
    open_pub += st.pub[i]->numActiveNodes();
  }
  // Move the leftover frontier back into the global queue so anything after
  // the tree sees it -- but ONLY when the tree finished on its own.  On a LIMIT
  // stop (time/nodes) the frontier is discarded at the top level anyway, and
  // draining it is O(N log N) in the open-node count: on a fast pair model
  // that frontier reaches ~10^6 nodes, and moving them one at a time through
  // emplaceNode/link ground on for 100+ s PAST -t -- the whole solve then
  // overran the wall limit and was SIGKILLed with no report.  The reported
  // dual bound never needed the move (lb_pub already holds the frontier
  // minimum, suboptimal nodes included); on a limit stop keep the frontier
  // in the soon-freed public queues and report its size via the override.
  // On natural termination the public queues are empty, so this is free.
  // A tree that closed by INFEASIBILITY (a worker's global domain went
  // infeasible: plunge() sets st.infeasible and stops without the pause
  // that would otherwise clear the public queues) is not a limit stop, but
  // its frontier is dead too and is cleared right below -- so drop it here
  // instead of moving it node by node into a queue that is then emptied.
  const bool tree_infeasible =
      st.infeasible.load() || mipdata_->getDomain().infeasible();
  const bool limit_stop = mipdata_->checkLimits();
  // A worker abandons nodes only on checkLocalLimits, whose limits are all
  // monotone and covered here once the statistics are flushed -- so the
  // solve cannot end "Optimal" with unexplored nodes dropped.
  assert(limit_stop || tree_infeasible || st.abandoned_open == 0);
  if (tree_infeasible) {
    for (HighsInt i = 0; i < k; ++i) st.pub[i]->clear();
    mipdata_->display_.display_open_nodes_override_ = -1;
  } else if (!limit_stop) {
    for (HighsInt i = 0; i < k; ++i) {
      while (!st.pub[i]->empty()) {
        HighsNodeQueue::OpenNode n(st.pub[i]->popBestNode());
        mipdata_->nodequeue.emplaceNode(std::move(n.domchgstack),
                                        std::move(n.branchings), n.lower_bound,
                                        n.estimate, n.depth, std::move(n.start));
      }
    }
    mipdata_->display_.display_open_nodes_override_ = -1;
  } else {
    mipdata_->display_.display_open_nodes_override_ =
        mipdata_->nodequeue.numActiveNodes() + open_pub;
  }
  if (tree_infeasible) {
    mipdata_->nodequeue.clear();
    mipdata_->pruned_treeweight = 1.0;
    lb_pub = kHighsInf;
  }
  // What the worker queues still hold (only after a limit stop; the other
  // branches emptied them), for the report's "Open nodes" line, plus the
  // stacks dropped at the stop, counted as nodes without storage.
  {
    HighsNodeQueue::Footprint& f = mipdata_->counters_.async_frontier_;
    f = HighsNodeQueue::Footprint();
    for (HighsInt i = 0; i < k; ++i) {
      for (const HighsNodeQueue* q : {st.pub[i].get(), &W[i].nodequeue}) {
        const HighsNodeQueue::Footprint g = q->footprint();
        f.nodes += g.nodes;
        f.domchgs += g.domchgs;
        f.branchings += g.branchings;
        f.keys += g.keys;
        f.bytes += g.bytes;
      }
    }
    if (limit_stop && !tree_infeasible) f.nodes += st.abandoned_open;
  }
  detachTally();
  mipdata_->updateLowerBound(std::min(
      {mipdata_->upper_bound, mipdata_->nodequeue.getBestLowerBound(), lb_pub}));
  mipdata_->checkLimits();
  mipdata_->printDisplayLine();
  reportAsyncTree("");
  return false;
}

// -V: one line per asynchronous tree; a tree that ends in a restart
// says so.  queues-peak: the largest footprint of all worker queues
// together; live-peak: the largest footprint of one live queue.
void AsyncTreeSearch::reportAsyncTree(const char* tail) {
  // A silenced solve (output_flag=false) writes nothing to std::cout
  // (issue #445).
  if (!submip && options_mip_->output_flag &&
      beers::util::beers_verbose()) {
    double live_peak = 0;
    for (HighsInt i = 0; i < k; ++i)
      live_peak = std::max(live_peak, W[i].nodequeue.peakFootprintBytes());
    char mem[96];
    std::snprintf(
        mem, sizeof(mem), " queues-peak=%.1fMB live-peak=%.1fMB",
        double(tally.peakFootprintBytes.load(std::memory_order_relaxed)) /
            1048576.0,
        live_peak / 1048576.0);
    std::cout << "[async-tree] workers=" << k
              << " steals=" << st.steals.load()
              << " pauses=" << st.pauses.load() << mem
              << " capcuts-parallel="
              << mipdata_->counters_.sdcap_cuts_parallel_.load()
              << " capcuts-side-workers="
              << mipdata_->counters_.sdcap_cuts_side_workers_.load()
              << " armed-at-node=" << driver_.async_armed_at_node
              << " (min-open " << driver_.async_min_open << ")" << tail << "\n";
  }
}

}  // namespace mip
}  // namespace beers
