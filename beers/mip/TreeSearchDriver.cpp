/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/mip/TreeSearchDriver.h"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>

#include "beers/util/env_flag.hpp"
#include "beers/node/cut_handover.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsImplications.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsNodeQueue.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsSearch.h"
#include "mip/HighsSeparation.h"
#include "mip/MipTimer.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"

namespace beers {
namespace mip {

template <class F>
void TreeSearchDriver::runTask(F&& f, highs::parallel::TaskGroup& tg,
                             bool parallel_lock, bool force_serial,
                             const std::vector<HighsInt>& indices) {
  if (indices.empty()) return;
  mip_.setParallelLock(parallel_lock);
  const bool spawn_tasks = !force_serial && indices.size() > 1 &&
                           !options_mip_->mip_search_simulate_concurrency;
  for (HighsInt i : indices) {
    if (spawn_tasks) {
      tg.spawn([&f, i] { f(i); });
    } else {
      f(i);
    }
  }
  if (spawn_tasks) {
    tg.taskWait();
  }
  mip_.setParallelLock(false);
}

// Worker ramp-up policy: begin the parallel ramp (nodeLim 1 -> inf) the
// first time the deferred-parallelization thresholds arm; until then nodeLim
// stays inf so the serial phase does full plunges.  Once every worker
// exists, the per-dive node limit doubles until it exceeds 100, which
// restores full plunges (nodeLim = inf).  `parallelArmed` is invoked lazily,
// exactly as the old inline short-circuit did (it latches internally).
template <typename ArmedFn>
static void updateWorkerRampUp(HighsInt& nodeLim, const HighsInt num_workers,
                               const HighsInt max_num_workers,
                               ArmedFn&& parallelArmed) {
  if (nodeLim == kHighsIInf && num_workers < max_num_workers &&
      parallelArmed())
    nodeLim = 1;

  if (nodeLim != kHighsIInf) {
    if (num_workers >= max_num_workers) {
      nodeLim = std::max(HighsInt{20}, 2 * nodeLim);
    }
    if (nodeLim > 100) {
      nodeLim = kHighsIInf;
    }
  }
}

// One dive of worker i, bounded by nodeLim (kHighsIInf = unbounded).
// Returns true when this worker's plunge loop must stop (suboptimal node,
// or the dive node limit was reached).
bool TreeSearchDriver::diveWorker(HighsInt i, HighsInt nodeLim) {
  HighsMipWorker& worker = mipdata_->workers[i];
  const int64_t diveNodeLim = nodeLim == kHighsIInf
                                  ? std::numeric_limits<int64_t>::max()
                                  : worker.search_ptr_->nnodes + nodeLim;
  if (!worker.search_ptr_->currentNodePruned()) {
    if (!mipdata_->parallelLockActive()) profiling_->start(kMipClockTheDive);
    const HighsSearch::NodeResult search_dive_result =
        worker.search_ptr_->dive(diveNodeLim);
    if (!mipdata_->parallelLockActive()) profiling_->stop(kMipClockTheDive);
    if (search_dive_result == HighsSearch::NodeResult::kSubOptimal) {
      return true;
    }
    worker.search_ptr_->getLocalLeaves()++;
  }
  return nodeLim != kHighsIInf && worker.search_ptr_->nnodes >= diveNodeLim;
}

// BEERS_NODE_PROFILE driver-segment timing (serial): RAII accumulator.
struct DrvTimer {
  bool on;
  HighsTimer& t;
  double t0;
  double& acc;
  DrvTimer(bool o, HighsTimer& tm, double& a)
      : on(o), t(tm), t0(o ? tm.read() : 0.0), acc(a) {}
  ~DrvTimer() {
    if (on) acc += t.read() - t0;
  }
};


TreeSearchDriver::TreeSearchDriver(HighsMipSolver& mipsolver,
                                             HighsMipWorker& master_worker_)
    : mip_(mipsolver),
      mipdata_(mipsolver.mipdata_.get()),
      options_mip_(mipsolver.options_mip_),
      model_(mipsolver.model_),
      timer_(mipsolver.timer_),
      profiling_(mipsolver.profiling_),
      modelstatus_(mipsolver.modelstatus_),
      solution_objective_(mipsolver.solution_objective_),
      submip(mipsolver.submip),
      master_worker(master_worker_) {
  // Worker count (incl. the complementarity nthreads+1 cap) is decided in
  // mip_.getMaxNumWorkers().
  max_num_workers = mip_.getMaxNumWorkers();
  num_workers = 1;
  // Asynchronous tree search for pair models (the second half of run()).
  // Models without pairs keep upstream's barrier loop untouched, and with
  // it mip_search_simulate_concurrency, its replay of the rounds on one
  // thread; the option has no effect on pair models.
  async_tree =
      !submip && max_num_workers > 1 &&
      (!model_->bilevel_.pairs.empty() || !model_->bilevel_.row_pairs.empty());
  mipdata_->async_limits_live_ = async_tree;
  async_started = false;
  // Per-worker busy-time accounting (idleness diagnostic). resize preserves any
  // accumulation across restarts (max_num_workers is stable).
  mipdata_->counters_.worker_busy_time_.resize(std::max(max_num_workers, HighsInt{1}), 0.0);

  master_worker.resetSearch(HighsMipWorker::SearchOrigin::kNewRoot);
  master_worker.resetSepa();
  master_worker.nodequeue.clear();
  master_worker.nodequeue.setNumCol(mip_.numCol());
  master_worker.upper_bound = mipdata_->upper_bound;
  master_worker.upper_limit = mipdata_->upper_limit;
  master_worker.optimality_limit = mipdata_->optimality_limit;
  destroyOldWorkers();
  mipdata_->debugSolution.registerDomain(
      master_worker.search_ptr_->getLocalDomain());

  profiling_->start(kMipClockSearch);
  numStallNodes = 0;
  lastLbLeave = 0;
  numQueueLeaves = 0;
  numHugeTreeEstim = 0;
  numNodesLastCheck = mipdata_->num_nodes;
  nextCheck = mipdata_->num_nodes;
  treeweightLastCheck = 0.0;
  upperLimLastCheck = mipdata_->upper_limit;
  lowerBoundLastCheck = mipdata_->lower_bound;
  // The lock-free incumbent limits are only ever CAS-min'ed by workers, so
  // they need an explicit base at every root evaluation: a restart re-bases
  // upper_limit/optimality_limit by the presolve offset (runSetup /
  // performRestart), and a stale atomic below the true limit would prune
  // nodes holding the optimum.  Re-based again after every sync below.
  mipdata_->async_upper_limit_.store(mipdata_->upper_limit);
  mipdata_->async_optimality_limit_.store(mipdata_->optimality_limit);
}

// After the serial acceptance ran: every worker copy and the lock-free
// atomics take mipdata's ACCEPTED limits.  A worker lowers its own copy (and,
// under complementarityFeasible, the atomics) the moment it accepts a point;
// if the serial acceptance then rejects that point, nothing else would ever
// raise them back -- upstream's per-worker copies had that hole too.
void TreeSearchDriver::rebaseWorkerLimits() {
  for (HighsMipWorker& w : mipdata_->workers) {
    w.upper_bound = mipdata_->upper_bound;
    w.upper_limit = mipdata_->upper_limit;
    w.optimality_limit = mipdata_->optimality_limit;
  }
  mipdata_->async_upper_limit_.store(mipdata_->upper_limit);
  mipdata_->async_optimality_limit_.store(mipdata_->optimality_limit);
}

void TreeSearchDriver::destroyOldWorkers() {
    if (mipdata_->workers.size() <= 1) return;
    while (mipdata_->domains.size() > 1) {
      mipdata_->domains.pop_back();
    }
    while (mipdata_->lps.size() > 1) {
      mipdata_->lps.pop_back();
    }
    while (mipdata_->pseudocosts.size() > 1) {
      mipdata_->pseudocosts.pop_back();
    }
    while (mipdata_->workers.size() > 1) {
      mipdata_->workers.pop_back();
    }
    while (mipdata_->cutpools.size() > 1) {
      mipdata_->cutpools.pop_back();
    }
    while (mipdata_->conflictpools.size() > 1) {
      mipdata_->conflictpools.pop_back();
    }
}
void TreeSearchDriver::createNewWorkers(HighsInt num_new_workers) {
    if (num_new_workers <= 0) return;
    // Remove all cuts from non-global pool for copied LP
    mipdata_->lps.emplace_back(mipdata_->getLp());
    // Have to set the global sub-solver call time pointer here for
    // new worker 0, since
    // HighsLpRelaxation::removeWorkerSpecificRows(); solves an LP
    mipdata_->lps.back().setProfiling(this->profiling_);
    mipdata_->lps.back().removeWorkerSpecificRows();
    for (HighsInt i = 0; i != num_new_workers; ++i) {
      if (i != 0) {
        mipdata_->lps.emplace_back(mipdata_->lps.back());
        mipdata_->lps.back().setProfiling(this->profiling_);
      }
      mipdata_->domains.emplace_back(mipdata_->getDomain());
      mipdata_->cutpools.emplace_back(
          mip_.numCol(), options_mip_->mip_pool_age_limit,
          options_mip_->mip_pool_soft_limit, mipdata_->cutpools.size());
      mipdata_->conflictpools.emplace_back(5 * options_mip_->mip_pool_age_limit,
                                           options_mip_->mip_pool_soft_limit);
      mipdata_->domains.back().addCutpool(mipdata_->cutpools.back());
      assert(mipdata_->domains.back().getDomainChangeStack().empty());
      mipdata_->domains.back().addConflictPool(mipdata_->conflictpools.back());
      mipdata_->pseudocosts.emplace_back(mip_);
      mipdata_->workers.emplace_back(
          mip_, &mipdata_->lps.back(), &mipdata_->domains.back(),
          &mipdata_->cutpools.back(), &mipdata_->conflictpools.back(),
          &mipdata_->pseudocosts.back(),
          &master_worker.search_ptr_->relaxation());
      mipdata_->lps.back().setMipWorker(mipdata_->workers.back());
      mipdata_->lps.back().notifyCutPoolsLpCopied(1);
      mipdata_->workers.back().randgen.initialise(options_mip_->random_seed +
                                                  mipdata_->workers.size() - 1);
      mipdata_->workers.back().nodequeue.setNumCol(mip_.numCol());
      mipdata_->debugSolution.registerDomain(
          mipdata_->workers.back().search_ptr_->getLocalDomain());
    }
}
void TreeSearchDriver::constructAdditionalWorkerData(HighsMipWorker& worker) {
    assert(mipdata_->cutpools.size() == 1 &&
           mipdata_->conflictpools.size() == 1);
    assert(&worker == &mipdata_->workers[0]);
    mipdata_->cutpools.emplace_back(mip_.numCol(), options_mip_->mip_pool_age_limit,
                                    options_mip_->mip_pool_soft_limit, 1);
    worker.setCutPool(&mipdata_->cutpools.back());
    mipdata_->conflictpools.emplace_back(5 * options_mip_->mip_pool_age_limit,
                                         options_mip_->mip_pool_soft_limit);
    worker.setConflictPool(&mipdata_->conflictpools.back());
    mipdata_->domains.emplace_back(mipdata_->getDomain());
    worker.setGlobalDomain(&mipdata_->domains.back());
    worker.getGlobalDomain().addCutpool(worker.getCutPool());
    assert(worker.getGlobalDomain().getDomainChangeStack().empty());
    worker.getGlobalDomain().addConflictPool(worker.getConflictPool());
    mipdata_->pseudocosts.emplace_back(mip_);
    worker.setPseudocost(&mipdata_->pseudocosts.back());
    worker.getLpRelaxation().setMipWorker(worker);
    worker.resetSearch(HighsMipWorker::SearchOrigin::kSameRoot);
    worker.resetSepa();
    worker.nodequeue.clear();
    worker.nodequeue.setNumCol(mip_.numCol());
}
void TreeSearchDriver::syncSolutions() {
    // Note: Upper bound / limit of workers updated via addIncumbent
    for (HighsMipWorker& worker : mipdata_->workers) {
      for (auto& sol : worker.solutions_) {
        mipdata_->addIncumbent(std::get<0>(sol), std::get<1>(sol),
                               std::get<2>(sol));
      }
      worker.solutions_.clear();
    }
}
void TreeSearchDriver::syncPools(std::vector<HighsInt>& indices) {
    if (!mipdata_->hasMultipleWorkers() || mipdata_->parallelLockActive())
      return;
    for (const HighsInt i : indices) {
      mipdata_->workers[i].getConflictPool().syncConflictPool(
          mipdata_->getConflictPool());
      mipdata_->workers[i].getCutPool().syncCutPool(mip_,
                                                    mipdata_->getCutPool());
    }
    mipdata_->getCutPool().performAging();
    mipdata_->getConflictPool().performAging();
}
void TreeSearchDriver::syncGlobalDomain(std::vector<HighsInt>& indices) {
    if (!mipdata_->hasMultipleWorkers()) return;
    for (const HighsInt i : indices) {
      HighsMipWorker& worker = mipdata_->workers[i];
      const auto& domchgstack = worker.getGlobalDomain().getDomainChangeStack();
      for (const HighsDomainChange& domchg : domchgstack) {
        // Complementarity propagation pushes ROW-bound entries (isRow) whose
        // .column is a row index: compare against the global domain's ROW
        // bounds for those (changeBound itself is already isRow-aware).
        const HighsDomain& dom = mipdata_->getDomain();
        const double cur_lower = domchg.isRow ? dom.row_lower_[domchg.column]
                                              : dom.col_lower_[domchg.column];
        const double cur_upper = domchg.isRow ? dom.row_upper_[domchg.column]
                                              : dom.col_upper_[domchg.column];
        if ((domchg.boundtype == HighsBoundType::kLower &&
             domchg.boundval > cur_lower) ||
            (domchg.boundtype == HighsBoundType::kUpper &&
             domchg.boundval < cur_upper)) {
          mipdata_->getDomain().changeBound(domchg,
                                            HighsDomain::Reason::unspecified());
        }
      }
    }
}
void TreeSearchDriver::doResetWorkerDomain(HighsInt i) {
    HighsMipWorker& worker = mipdata_->workers[i];
    for (const HighsDomainChange& domchg :
         mipdata_->getDomain().getDomainChangeStack()) {
      worker.getGlobalDomain().changeBound(domchg,
                                           HighsDomain::Reason::unspecified());
    }
#ifndef NDEBUG
    for (HighsInt col = 0; col < mip_.numCol(); ++col) {
      assert(mipdata_->getDomain().col_lower_[col] ==
             worker.getGlobalDomain().col_lower_[col]);
      assert(mipdata_->getDomain().col_upper_[col] ==
             worker.getGlobalDomain().col_upper_[col]);
    }
#endif
    worker.getGlobalDomain().setDomainChangeStack(
        std::vector<HighsDomainChange>());
    // Warning: Resetting local domain cannot be done in parallel (changes
    // propagationDomains of main pool)
    worker.search_ptr_->resetLocalDomain();
    worker.getGlobalDomain().clearChangedCols();
}
void TreeSearchDriver::resetGlobalDomain(bool force, bool resetWorkers) {
    // if global propagation found bound changes, we update the domain
    if (!mipdata_->getDomain().getChangedCols().empty() || force) {
      profiling_->start(kMipClockUpdateLocalDomain);
      highsLogDev(options_mip_->log_options, HighsLogType::kInfo,
                  "added %" HIGHSINT_FORMAT " global bound changes\n",
                  (HighsInt)mipdata_->getDomain().getChangedCols().size());
      mipdata_->cliquetable.cleanupFixed(mipdata_->getDomain());
      if (mipdata_->hasMultipleWorkers() && resetWorkers) {
        // Sync worker domains here. cleanupFixed might have found extra changes
        std::vector<HighsInt> indices(num_workers);
        std::iota(indices.begin(), indices.end(), 0);
        runTask([this](HighsInt i) { doResetWorkerDomain(i); }, tg, false, true, indices);
      }
      for (const HighsInt col : mipdata_->getDomain().getChangedCols())
        mipdata_->implications.cleanupVarbounds(col);

      mipdata_->getDomain().setDomainChangeStack(
          std::vector<HighsDomainChange>());
      if (!mipdata_->hasMultipleWorkers())
        master_worker.search_ptr_->resetLocalDomain();
      mipdata_->getDomain().clearChangedCols();
      mipdata_->removeFixedIndices();
      profiling_->stop(kMipClockUpdateLocalDomain);
    }
}
void TreeSearchDriver::syncGlobalPseudoCost() {
    if (!mipdata_->hasMultipleWorkers()) return;
    for (HighsMipWorker& worker : mipdata_->workers) {
      mipdata_->getPseudoCost().flushPseudoCost(worker.getPseudocost());
    }
}
void TreeSearchDriver::resetWorkerPseudoCosts(std::vector<HighsInt>& indices) {
    if (!mipdata_->hasMultipleWorkers()) return;
    auto doResetWorkerPseudoCost = [&](HighsInt i) -> void {
      mipdata_->getPseudoCost().syncPseudoCost(
          mipdata_->workers[i].getPseudocost());
    };
    runTask(doResetWorkerPseudoCost, tg, false, false, indices);
}
bool TreeSearchDriver::nodesInstalled() {
    for (const HighsMipWorker& worker : mipdata_->workers) {
      if (worker.search_ptr_->hasNode()) return true;
    }
    return false;
}
TreeSearchDriver::RestartVote TreeSearchDriver::checkRestart(const HighsMipWorker& worker,
                          HighsInt numWorkerVotes, double cachedFixingRate) {
    int64_t nNodes = worker.search_ptr_->nnodes + mipdata_->num_nodes;
    if (!submip && nNodes >= nextCheck && mipdata_->restartAllowed()) {
      const HighsInt nTreeRestarts =
          mipdata_->numRestarts - mipdata_->numRestartsRoot;
      const HighsCDouble treeWeight =
          worker.search_ptr_->treeweight + mipdata_->pruned_treeweight;
      double currNodeEstim =
          numNodesLastCheck - mipdata_->num_nodes_before_run +
          (nNodes - numNodesLastCheck) * double(1.0 - treeWeight) /
              std::max(double(treeWeight - treeweightLastCheck),
                       mipdata_->epsilon);
      // printf(
      //     "nTreeRestarts: %d, numNodesThisRun: %ld, numNodesLastCheck: %ld,
      //     " "currNodeEstim: %g, " "prunedTreeWeightDelta: %g,
      //     numHugeTreeEstim: %d, numLeavesThisRun:
      //     "
      //     "%ld\n",
      //     nTreeRestarts, mipdata_->num_nodes -
      //     mipdata_->num_nodes_before_run, numNodesLastCheck -
      //     mipdata_->num_nodes_before_run, currNodeEstim, 100.0 *
      //     double(mipdata_->pruned_treeweight - treeweightLastCheck),
      //     numHugeTreeEstim,
      //     mipdata_->num_leaves - mipdata_->num_leaves_before_run);

      bool doRestart = false;

      // The asynchronous loop passes the rate it cached at the last pause
      // (the global domain only changes there); < 0 computes it.
      const double fixingRate = cachedFixingRate >= 0.0
                                    ? cachedFixingRate
                                    : mipdata_->percentageInactiveIntegers();

      double activeIntegerRatio = 1.0 - fixingRate / 100.0;
      activeIntegerRatio *= activeIntegerRatio;
      bool hugeTree = false;

      if (!doRestart) {
        double gapReduction = 1.0;
        if (worker.upper_limit != kHighsInf) {
          double oldGap = upperLimLastCheck - lowerBoundLastCheck;
          double newGap = worker.upper_limit - mipdata_->lower_bound;
          gapReduction = oldGap / newGap;
        }

        if (gapReduction < 1.0 + (0.05 / activeIntegerRatio) &&
            currNodeEstim >= activeIntegerRatio * 20 *
                                 (nNodes - mipdata_->num_nodes_before_run)) {
          hugeTree = true;
        } else {
          numWorkerVotes = -kHighsIInf;
        }

        int64_t minHugeTreeOffset =
            (mipdata_->num_leaves + worker.search_ptr_->nleaves -
             mipdata_->num_leaves_before_run) /
            1000;
        int64_t minHugeTreeEstim = HighsIntegers::nearestInteger(
            activeIntegerRatio * (10 + minHugeTreeOffset) *
            std::pow(1.5, nTreeRestarts));

        doRestart = numHugeTreeEstim + numWorkerVotes >= minHugeTreeEstim;
      }

      if (doRestart) return RestartVote::kWouldRestart;
      if (hugeTree) return RestartVote::kHugeTree;
      return RestartVote::kNoHugeTree;
    }
    return RestartVote::kNoCheck;
}
void TreeSearchDriver::performRestart() {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "\nRestarting search from the root node\n");
    // The lock-free incumbent limits are in the old presolved space: a
    // search of the restarted root must not read them before the next
    // driver re-bases them (its constructor sets both again).
    mipdata_->async_limits_live_ = false;
    mipdata_->async_upper_limit_.store(kHighsInf);
    mipdata_->async_optimality_limit_.store(kHighsInf);
    mipdata_->performRestart();
    profiling_->stop(kMipClockSearch);
}
bool TreeSearchDriver::checkWorkerRestartVotes(const std::vector<RestartVote>& votes) {
    HighsInt numVoters = 0;
    HighsInt numHugeTreeVotes = 0;
    HighsInt numRestartVotes = 0;
    for (const RestartVote vote : votes) {
      if (vote != RestartVote::kNoCheck) {
        ++numVoters;
        if (vote == RestartVote::kWouldRestart) {
          numRestartVotes++;
        } else if (vote == RestartVote::kHugeTree) {
          numHugeTreeVotes++;
        }
      }
    }
    bool forcedRestart = false;
    if (mipdata_->restartAllowed() && numVoters >= 2 &&
        numRestartVotes / static_cast<double>(numVoters) >= 0.25) {
      forcedRestart = true;
    }
    // Force a restart if enough individual workers vote for it
    if (forcedRestart) {
      performRestart();
      return true;
    }
    // Using joint information after workers are synced, query a restart
    const RestartVote vote = checkRestart(
        master_worker, (numRestartVotes + numHugeTreeVotes + 2) / 2);
    if (vote == RestartVote::kWouldRestart) {
      performRestart();
      return true;
    }

    recordRestartVote(vote, (numRestartVotes + numHugeTreeVotes + 2) / 2);
    return false;
}
// Update the appropriate values in case of no restart
void TreeSearchDriver::recordRestartVote(RestartVote vote,
                                              HighsInt numVotes) {
    if (vote == RestartVote::kHugeTree) {
      nextCheck = mipdata_->num_nodes + 100;
      numHugeTreeEstim += numVotes;
    } else if (vote == RestartVote::kNoHugeTree) {
      numHugeTreeEstim = 0;
      treeweightLastCheck = static_cast<double>(mipdata_->pruned_treeweight);
      numNodesLastCheck = mipdata_->num_nodes;
      upperLimLastCheck = mipdata_->upper_limit;
      lowerBoundLastCheck = mipdata_->lower_bound;
    }
}
void TreeSearchDriver::getSearchIndicesWithNoNodes(std::vector<HighsInt>& indices,
                                         std::vector<RestartVote>& restarts) {
    indices.clear();
    std::fill(restarts.begin(), restarts.end(), RestartVote::kNoCheck);

    const HighsInt num_search_workers =
        std::min(num_workers,
                 static_cast<HighsInt>(mipdata_->nodequeue.numActiveNodes()));
    const HighsInt num_heuristic_workers =
        mipdata_->upper_bound < kHighsInf
            ? std::max(HighsInt{1}, (num_search_workers + 3) / 4)
            : std::max(HighsInt{1}, (num_search_workers + 1) / 2);

    for (HighsInt i = 0; i < num_search_workers; i++) {
      assert(!mipdata_->workers[i].search_ptr_->hasNode());
      indices.emplace_back(i);
      mipdata_->workers[i].setAllowHeuristics(i < num_heuristic_workers);
    }
}
void TreeSearchDriver::installNodes(std::vector<HighsInt>& indices,
                          bool& limit_reached) {
    DrvTimer _dt(beers::util::beers_node_profile(), timer_, mipdata_->counters_.drv_queue_time_);
    const HighsInt bb_interval =
        options_mip_->bilevel_best_bound_node_interval > 0
            ? options_mip_->bilevel_best_bound_node_interval
            : 10;

    for (const HighsInt i : indices) {
      if ((indices.size() == 1 && numQueueLeaves - lastLbLeave >= bb_interval) ||
          (indices.size() > 1 && i == 0)) {
        mipdata_->workers[i].search_ptr_->installNode(
            mipdata_->nodequeue.popBestBoundNode());
        lastLbLeave = numQueueLeaves;
      } else {
        HighsInt bestBoundNodeStackSize =
            mipdata_->nodequeue.getBestBoundDomchgStackSize();
        double bestBoundNodeLb = mipdata_->nodequeue.getBestLowerBound();
        HighsNodeQueue::OpenNode nextNode(mipdata_->nodequeue.popBestNode());
        if (nextNode.lower_bound == bestBoundNodeLb &&
            (HighsInt)nextNode.domchgstack.size() == bestBoundNodeStackSize)
          lastLbLeave = numQueueLeaves;
        mipdata_->workers[i].search_ptr_->installNode(std::move(nextNode));
      }

      ++numQueueLeaves;

      if (mipdata_->workers[i].search_ptr_->getCurrentEstimate() >=
          mipdata_->upper_limit) {
        ++numStallNodes;
        if (options_mip_->mip_max_stall_nodes != kHighsIInf &&
            numStallNodes >= options_mip_->mip_max_stall_nodes) {
          limit_reached = true;
          modelstatus_ = HighsModelStatus::kSolutionLimit;
          break;
        }
      } else
        numStallNodes = 0;
    }
}
bool TreeSearchDriver::evaluateNode(HighsInt i) {
    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockEvaluateNode1);
    if (mipdata_->workers[i].search_ptr_->evaluateNode() ==
        HighsSearch::NodeResult::kSubOptimal) {
      HighsNodeQueue& globalqueue = mipdata_->parallelLockActive()
                                        ? mipdata_->workers[i].nodequeue
                                        : mipdata_->nodequeue;
      mipdata_->workers[i].search_ptr_->currentNodeToQueue(globalqueue);
      if (!mipdata_->parallelLockActive())
        profiling_->stop(kMipClockEvaluateNode1);
      return true;
    }
    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockEvaluateNode1);
    return false;
}
bool TreeSearchDriver::pruneNode(HighsInt i) {
    DrvTimer _dt(beers::util::beers_node_profile(), timer_, mipdata_->counters_.drv_prune_time_);
    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockNodePrunedLoop);
    bool pruned = false;
    if (mipdata_->workers[i].search_ptr_->currentNodePruned()) {
      mipdata_->workers[i].search_ptr_->backtrack();
      mipdata_->workers[i].getGlobalDomain().propagate();
      pruned = true;
      ++mipdata_->workers[i].search_ptr_->getLocalNodes();
      ++mipdata_->workers[i].search_ptr_->getLocalLeaves();
    }
    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockNodePrunedLoop);
    return mipdata_->workers[i].getGlobalDomain().infeasible() || pruned;
}
// The worker's search solves the worker's joint LP at its nodes: its
// relaxation's jointLp() is that LP.  Any other pointer is treated as no
// joint LP, so node separation and the stock heuristics never work on an LP
// the relaxation does not read.
static bool solvesWorkerLp(HighsMipWorker& worker) {
  return worker.search_ptr_->relaxation().jointLp() ==
         &worker.getLpRelaxation();
}
bool TreeSearchDriver::separateAndStoreBasis(HighsInt i) {
    DrvTimer _dt(beers::util::beers_node_profile(), timer_, mipdata_->counters_.drv_sepa_time_);
    HighsMipWorker& worker = mipdata_->workers[i];
    if (options_mip_->mip_allow_cut_separation_at_nodes) {
      DrvTimer _dts(beers::util::beers_node_profile(), timer_, mipdata_->counters_.drv_sepa_separate_time_);
      if (!mipdata_->parallelLockActive())
        profiling_->start(kMipClockNodeSearchSeparation);
      // Without a joint LP the worker's LP is not the node's relaxation:
      // the pools alone are separated, at the relaxation's point.
      beers::NodeRelaxation& relaxation = worker.search_ptr_->relaxation();
      if (solvesWorkerLp(worker)) {
        // The node's separation re-solves on the engine.
        struct SepaScope {
          HighsLpRelaxation& lp;
          explicit SepaScope(HighsLpRelaxation& l) : lp(l) { lp.setBeersLpSepaContext(true); }
          ~SepaScope() { lp.setBeersLpSepaContext(false); }
        } sepa_scope(worker.getLpRelaxation());
        worker.sepa_ptr_->separate(worker.search_ptr_->getLocalDomain());
      } else {
        beers::separateCutsForRelaxation(
            worker, worker.search_ptr_->getLocalDomain(), relaxation);
      }
      if (!mipdata_->parallelLockActive())
        profiling_->stop(kMipClockNodeSearchSeparation);
    } else {
      worker.getCutPool().performAging();
    }
    const double _basis_t0 = beers::util::beers_node_profile() ? timer_.read() : 0.0;

    if (worker.getGlobalDomain().infeasible()) {
      worker.search_ptr_->cutoffNode();
      HighsNodeQueue& globalqueue = mipdata_->parallelLockActive()
                                        ? worker.nodequeue
                                        : mipdata_->nodequeue;
      worker.search_ptr_->openNodesToQueue(globalqueue);
      return true;
    }

    worker.search_ptr_->relaxation().refreshStartAfterSeparation();

    if (beers::util::beers_node_profile())
      mipdata_->counters_.drv_sepa_basis_time_ += timer_.read() - _basis_t0;
    return false;
}
bool TreeSearchDriver::backtrackPlunge(HighsInt i) {
    DrvTimer _dt(beers::util::beers_node_profile(), timer_, mipdata_->counters_.drv_plunge_time_);
    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockBacktrackPlunge);
    const bool backtrack_plunge =
        mipdata_->workers[i].search_ptr_->backtrackPlunge(
            mipdata_->parallelLockActive() ? mipdata_->workers[i].nodequeue
                                           : mipdata_->nodequeue);
    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockBacktrackPlunge);

    if (!backtrack_plunge) return true;

    assert(mipdata_->workers[i].search_ptr_->hasNode());

    if (mipdata_->workers[i].getConflictPool().getNumConflicts() >
        options_mip_->mip_pool_soft_limit) {
      mipdata_->workers[i].getConflictPool().performAging();
    }
    return false;
}
bool TreeSearchDriver::runHeuristics(HighsInt i) {
    HighsMipWorker& worker = mipdata_->workers[i];
    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockDiveEvaluateNode);
    const HighsSearch::NodeResult evaluate_node_result =
        worker.search_ptr_->evaluateNode();
    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockDiveEvaluateNode);

    if (evaluate_node_result == HighsSearch::NodeResult::kSubOptimal) {
      return true;
    }

    if (worker.search_ptr_->currentNodePruned()) {
      ++worker.search_ptr_->getLocalLeaves();
      return false;
    }

    // The stock heuristics below start from the worker's LP point, which is
    // the node's only with a joint LP.
    if (!solvesWorkerLp(worker))
      return worker.getGlobalDomain().infeasible();

    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockDivePrimalHeuristics);
    if (mipdata_->incumbent.empty()) {
      if (!mipdata_->parallelLockActive())
        profiling_->start(kMipClockDiveRandomizedRounding);
      mipdata_->heuristics.randomizedRounding(
          worker,
          worker.getLpRelaxation().colValues());
      if (!mipdata_->parallelLockActive())
        profiling_->stop(kMipClockDiveRandomizedRounding);
    }
    if (mipdata_->incumbent.empty()) {
      if (options_mip_->mip_heuristic_run_rens) {
        if (!mipdata_->parallelLockActive())
          profiling_->start(kMipClockDiveRens);
        mipdata_->heuristics.RENS(
            worker,
            worker.getLpRelaxation().colValues());
        if (!mipdata_->parallelLockActive())
          profiling_->stop(kMipClockDiveRens);
      }
    } else {
      if (options_mip_->mip_heuristic_run_rins) {
        if (!mipdata_->parallelLockActive())
          profiling_->start(kMipClockDiveRins);
        mipdata_->heuristics.RINS(
            worker,
            worker.getLpRelaxation().colValues());
        if (!mipdata_->parallelLockActive())
          profiling_->stop(kMipClockDiveRins);
      }
    }

    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockDivePrimalHeuristics);

    return worker.getGlobalDomain().infeasible();
}
void TreeSearchDriver::processNodes(const std::vector<HighsInt>& indices,
                          std::vector<RestartVote>& restarts,
                          const bool skip_separation, const HighsInt nodeLim,
                          const HighsInt plungeLimit, double avgiter) {
    auto processNode = [&](HighsInt i) {
      // Accumulate this worker's busy time on scope exit (covers early returns).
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
      HighsMipWorker& worker = mipdata_->workers[i];
      int64_t nodes_explored = 0;
      if (!skip_separation) {
        evaluateNode(i);
        if (pruneNode(i)) return;
        if (!mipdata_->parallelLockActive()) {
          if (mipdata_->checkLimits()) return;
          mipdata_->printDisplayLine();
        } else {
          if (worker.search_ptr_->checkLocalLimits()) return;
        }
        if (separateAndStoreBasis(i)) return;
      }
      worker.getConflictPool().performAging();
      HighsInt iterlimit = 10 * std::max(avgiter, mipdata_->avgrootlpiters);
      iterlimit = std::max({HighsInt{10000}, iterlimit,
                            HighsInt((3 * mipdata_->firstrootlpiters) / 2)});
      worker.search_ptr_->relaxation().setIterationLimit(iterlimit);
      bool considerHeuristics = true;
      // The guessed-cutoff sub-MIP runs on its own work schedule, outside
      // the stock heuristic budget (runGuessedCutoffSubMip).
      if (worker.getAllowHeuristics())
        mipdata_->runGuessedCutoffSubMip(worker);
      while (true) {
        if (considerHeuristics && (skip_separation || nodeLim == kHighsIInf) &&
            worker.getAllowHeuristics() && mipdata_->moreHeuristicsAllowed()) {
          if (runHeuristics(i)) break;
        }
        considerHeuristics = false;
        if (worker.getGlobalDomain().infeasible()) break;
        if (diveWorker(i, nodeLim)) break;
        if (worker.search_ptr_->checkLimits(
                worker.search_ptr_->getLocalNodes())) {
          break;
        }

        if (worker.search_ptr_->getLocalNodes() + nodes_explored >= plungeLimit)
          break;
        if (!mipdata_->parallelLockActive()) {
          nodes_explored += worker.search_ptr_->getLocalNodes();
        }
        if (backtrackPlunge(i)) break;
        if (!mipdata_->parallelLockActive()) {
          worker.search_ptr_->flushStatistics(mip_);
          mipdata_->printDisplayLine();
        }
      }
      if (nodeLim == kHighsIInf) {
        restarts[i] = checkRestart(worker, 1);
      }
    };
    runTask(processNode, tg, true, false, indices);
}
void TreeSearchDriver::syncSepaStats(HighsMipWorker& worker,
                                          int64_t* pending_queries) {
    (pending_queries ? *pending_queries
                     : mipdata_->cliquetable.getNumNeighbourhoodQueries()) +=
        worker.getNumNeighbourhoodQueries();
    mipdata_->sepa_lp_iterations += worker.getSepaLpIterations();
    mipdata_->total_lp_iterations += worker.getSepaLpIterations();
    worker.resetSepaStats();
}
bool TreeSearchDriver::parallelArmed() {
    if (parallel_armed) return true;
    if (max_num_workers <= 1 || submip) return false;
    if (async_tree) {
      // Frontier gate only.  The root probe has already run before the tree,
      // so there is no probe sweep worth holding the other workers back for.
      if (mipdata_->nodequeue.numActiveNodes() >= async_min_open) {
        parallel_armed = true;
        async_armed_at_node = mipdata_->num_nodes;
      }
      return parallel_armed;
    }
    // The barrier loop (models without pairs) ramps at once, as upstream.
    parallel_armed = true;
    return true;
}

bool TreeSearchDriver::run() {
  // Incumbent and dual bound at tree start: references for the incumbent
  // restart (pairIncumbentRestartDue) of pure-pair and mixed models.
  const double pair_restart_ref_ub = mipdata_->upper_bound;
  const double pair_restart_ref_lb = mipdata_->lower_bound;
  // The incumbent of the last check whose cutoff decided too little to
  // restart (cutoffDecides below); the next check waits for a better one.
  double undecided_ub = kHighsInf;
  // Report in the user's objective sense (the MIP core minimizes).
  const double log_sgn =
      mip_.orig_model_->sense_ == ObjSense::kMaximize ? -1.0 : 1.0;
  // On a model with integer columns whose rebuild has already come back
  // byte-identical (the stall flag), both restarts below also need the
  // better incumbent's cutoff to decide something (incumbentCutoffDecides,
  // issue #271).  A check that finds it does not keeps the tree and spends
  // no restart of the cap; the incumbent it checked is recorded, so only a
  // better one checks again.  `decided` is what the check found, for the log
  // lines (empty when no check ran).
  std::string decided;
  // Where the check runs, for its log line: "" in the serial round loop
  // (the serial tree and the asynchronous tree's pre-phase), " at a pause"
  // in the asynchronous tree.
  const char* check_site = "";
  // Set by a check that touched the global domain (its probe pass, the
  // decisions it applies), so the caller re-syncs the domain copies, and by
  // a check that closed the tree.
  bool check_touched_domain = false;
  bool check_closed_tree = false;
  auto cutoffDecides = [&](const char* trigger) {
    decided.clear();
    check_touched_domain = false;
    check_closed_tree = false;
    if (mipdata_->isPurePairModel() ||
        !mipdata_->pair_restart_.rebuild_stalled)
      return true;
    char buf[200];
    if (!mipdata_->pair_restart_.cutoffCheckApplies(
            *mip_.model_, mipdata_->getDomain(), mipdata_->feastol)) {
      std::snprintf(buf, sizeof buf,
                    ", no check: %d of %d columns tightened since the "
                    "unchanged rebuild",
                    (int)mipdata_->pair_restart_.check_tightened_cols,
                    (int)mip_.model_->num_col_);
      decided = buf;
      return true;
    }
    // The check's probe LP can accept a better incumbent during its pass;
    // that one has not been checked.
    const double checked_ub = mipdata_->upper_bound;
    const bool decides = mipdata_->incumbentCutoffDecides();
    const bool ran_pass = mipdata_->pair_restart_.check_time >= 0.0;
    check_touched_domain = ran_pass;
    if (mipdata_->pair_restart_.check_open_pairs < 0)
      std::snprintf(buf, sizeof buf, ", %.1f%% of the integer columns fixed",
                    mipdata_->percentageInactiveIntegers());
    else if (mipdata_->pair_restart_.check_open_pairs == 0)
      std::snprintf(buf, sizeof buf,
                    ", no open pairs, %.1f%% of the integer columns fixed",
                    mipdata_->percentageInactiveIntegers());
    else if (ran_pass)
      std::snprintf(buf, sizeof buf,
                    ", %d of %d open pairs resolved, %d of them by the "
                    "probe pass under the cutoff (%.2fs)",
                    (int)mipdata_->pair_restart_.check_decided_pairs,
                    (int)mipdata_->pair_restart_.check_open_pairs,
                    (int)mipdata_->pair_restart_.check_probe_pairs,
                    mipdata_->pair_restart_.check_time);
    else
      std::snprintf(buf, sizeof buf,
                    ", %d of %d open pairs resolved in the global domain, "
                    "no probe pass",
                    (int)mipdata_->pair_restart_.check_decided_pairs,
                    (int)mipdata_->pair_restart_.check_open_pairs);
    decided = buf;
    std::snprintf(buf, sizeof buf, ", %d of %d columns tightened",
                  (int)mipdata_->pair_restart_.check_tightened_cols,
                  (int)mip_.model_->num_col_);
    decided += buf;
    auto closeTree = [&]() {
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "[pair-restart] %s check at node %lld%s: incumbent %.10g, "
                   "the probe proves no better solution; tree closed\n",
                   trigger, (long long)mipdata_->num_nodes, check_site,
                   log_sgn * (checked_ub + mip_.model_->offset_));
      mipdata_->getDomain().markInfeasible();
      check_closed_tree = true;
    };
    // The pass proved that no solution beats the incumbent: the tree is
    // done, and a restart would only re-prove it at the rebuilt root.
    if (decides && mipdata_->pair_restart_.check_proved) {
      closeTree();
      return false;
    }
    if (decides) return true;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[pair-restart] %s check at node %lld%s: incumbent %.10g, "
                 "pruned tree weight %.3f%s; no restart\n",
                 trigger, (long long)mipdata_->num_nodes, check_site,
                 log_sgn * (checked_ub + mip_.model_->offset_),
                 double(mipdata_->pruned_treeweight), decided.c_str());
    // The pass's column decisions hold for every solution better than the
    // incumbent (each refutes one side under the cutoff, given the global
    // domain and the decisions before it), so the tree keeps them.  Its row
    // pins stay out: the global domain takes row bounds only at the root.
    // (measurements: restart_policy.md)
    HighsDomain& gdom = mipdata_->getDomain();
    for (const HighsDomainChange& d :
         mipdata_->pair_restart_.check_decisions) {
      if (gdom.infeasible()) break;
      if (!d.isRow) gdom.changeBound(d, HighsDomain::Reason::unspecified());
    }
    if (!gdom.infeasible()) gdom.propagate();
    // Decisions that propagate to an empty domain prove it as well.
    if (gdom.infeasible()) closeTree();
    undecided_ub = checked_ub;
    return false;
  };
  // The incumbent-triggered restart (pairIncumbentRestartDue): whether it is
  // due, with its log line and count when it is.  The serial tree checks it
  // for pure-pair and mixed models alike.  The asynchronous tree checks it
  // for mixed models only (bilevel_mixed_pair_restarts): in its
  // single-worker pre-phase and at each pause, on the synced incumbent.  A
  // mixed model whose stock rebuild came back unchanged (the stall flag) has
  // no other restart left, and without this trigger a later, far better
  // incumbent could never restart it (issue #192).  Pure-pair models stay
  // without it in the asynchronous tree (measured_negatives.md).
  // A guessed-cutoff sub-MIP point asks for one restart of its own
  // (consumeGuessedCutoffRestart), checked first at the same places: in the
  // asynchronous tree also when bilevel_mixed_pair_restarts is off.
  auto incumbentRestartDue = [&]() {
    if (mipdata_->consumeGuessedCutoffRestart()) {
      if (!cutoffDecides("guessed-cutoff")) return false;
      highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                   "[pair-restart] guessed-cutoff trigger at node %lld: "
                   "incumbent %.10g, pruned tree weight %.3f%s\n",
                   (long long)mipdata_->num_nodes,
                   log_sgn * (mipdata_->upper_bound + mip_.model_->offset_),
                   double(mipdata_->pruned_treeweight), decided.c_str());
      return true;
    }
    if (!mipdata_->pairIncumbentRestartDue(pair_restart_ref_ub,
                                           pair_restart_ref_lb) ||
        !(mipdata_->upper_bound < undecided_ub))
      return false;
    if (!cutoffDecides("incumbent")) return false;
    const double off = mip_.model_->offset_;
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "[pair-restart] incumbent trigger at node %lld: %.10g -> "
                 "%.10g (%.1f%% of the tree-start gap to %.10g), pruned "
                 "tree weight %.3f%s\n",
                 (long long)mipdata_->num_nodes,
                 log_sgn * (pair_restart_ref_ub + off),
                 log_sgn * (mipdata_->upper_bound + off),
                 100.0 * (pair_restart_ref_ub - mipdata_->upper_bound) /
                     (pair_restart_ref_ub - pair_restart_ref_lb),
                 log_sgn * (pair_restart_ref_lb + off),
                 double(mipdata_->pruned_treeweight), decided.c_str());
    ++mipdata_->pair_restart_.incumbent_restarts;
    return true;
  };
  // Main solve loop
  std::vector<HighsInt> search_indices(1, 0);
  search_indices.reserve(max_num_workers);
  std::vector<RestartVote> workerRestartVotes(mip_.getMaxNumWorkers(),
                                              RestartVote::kNoCheck);
  bool root_node = true;  // Don't separate the root node again
  parallel_armed = false;
  // Frontier gate for the asynchronous loop: ramp only once the serial
  // search has opened at least async_min_open nodes (8 per thread).  Until
  // then the loop below IS the -j 1 search
  // (one worker, full plunges).  Measured 2026-09-22 without the gate: trees
  // the serial search closes in 100-400 nodes by finding one incumbent early
  // (xuLarge1000-1, air04-0.1) grew 1.6-2.7x under four workers diving in
  // four subtrees before that incumbent appeared -- xu1000 4.6 s -> 6.1 s.
  // Threshold sweep at -j 4: 16 still armed xu1000 (node 61, tree 136-154
  // instead of 100); 32 keeps it serial and leaves air04 neutral-to-better;
  // 64 arms air04 later and cost it on one seed (1233 nodes, 17.9 s).  Wide
  // trees are untouched by any of these: kp500 (peak 81 open) arms at node
  // 223 of 9800 and enigma at node 307 of 35k at either 16 or 64.
  constexpr HighsInt kAsyncMinOpenPerThread = 8;
  async_min_open = std::max(
      HighsInt{2},
      kAsyncMinOpenPerThread *
          std::min(max_num_workers, (HighsInt)highs::parallel::num_threads()));
  async_armed_at_node = -1;

  // Serial until armed (nodeLim = inf); the parallel ramp (nodeLim 1->inf) begins
  // the first time we arm.
  HighsInt nodeLim = kHighsIInf;
  while (!mipdata_->nodequeue.empty()) {
    // Possibly query existence of an external solution
    if (!submip) {
      mipdata_->queryExternalSolution(
          solution_objective_, kExternalMipSolutionQueryOriginBeforeDive);
      // The heuristic hook's node points from the last round: with more
      // than one worker every dive ran under the parallel lock, which
      // defers them to here (possiblyQueryExternalSolutionAtNode).
      mipdata_->runDeferredNodeQueries();
    }

    // Update global pseudo-cost with worker information
    syncGlobalPseudoCost();

    // Get new candidate worker search indices
    getSearchIndicesWithNoNodes(search_indices, workerRestartVotes);

    // Only update worker's pseudo-costs that have been assigned a node
    resetWorkerPseudoCosts(search_indices);

    // Assign nodes to workers
    bool limit_reached = false;
    if (root_node) {
      master_worker.search_ptr_->installNode(
          mipdata_->nodequeue.popBestBoundNode());
    } else {
      installNodes(search_indices, limit_reached);
    }
    if (limit_reached) break;

    // Worker ramp-up policy (nodeLim arming/doubling); see updateWorkerRampUp.
    // Not for the asynchronous hand-off: its serial phase must stay the -j 1
    // search (full plunges) up to the round that spawns the workers.
    if (!async_tree)
      updateWorkerRampUp(nodeLim, num_workers, max_num_workers,
                         [this] { return parallelArmed(); });

    // Process nodes (separation / heuristics / dives). Plunge length = barrier
    // interval, 100 nodes.  (The async tree's serial pre-phase runs here with
    // one worker and must stay the -j 1 search; the barrier loop of a model
    // without pairs keeps upstream's length.)
    const HighsInt plunge_limit = 100;
    processNodes(search_indices, workerRestartVotes, root_node, nodeLim,
                 plunge_limit,
                 master_worker.search_ptr_->relaxation().averageSolveIterations());

    root_node = false;

    // Sync statistics, check infeasibility, and flush nodes from worker queues.
    // Pair models flush limit-aware: once a limit is hit the rest of a
    // worker's node stack is abandoned (HighsSearch::abandonOpenNodes) and
    // only its bound kept -- and the loop then stops below.  Plain MIPs keep
    // upstream's flush.
    const bool pair_model = !model_->bilevel_.pairs.empty() ||
                            !model_->bilevel_.row_pairs.empty();
    double abandoned_lb = kHighsInf;
    int64_t abandoned_open = 0;
    bool infeasible = false;
    for (HighsInt i : search_indices) {
      HighsMipWorker& worker = mipdata_->workers[i];
      if (worker.getGlobalDomain().infeasible()) {
        infeasible = true;
      }
      profiling_->start(kMipClockOpenNodesToQueue0);
      if (pair_model) {
        int64_t n = 0;
        abandoned_lb = std::min(
            abandoned_lb,
            worker.search_ptr_->openNodesToQueue(mipdata_->nodequeue, &n));
        abandoned_open += n;
      } else {
        worker.search_ptr_->openNodesToQueue(mipdata_->nodequeue);
      }
      while (worker.nodequeue.numNodes() > 0) {
        HighsNodeQueue::OpenNode node =
            std::move(worker.nodequeue.popBestNode());
        mipdata_->nodequeue.emplaceNode(
            std::move(node.domchgstack), std::move(node.branchings),
            node.lower_bound, node.estimate, node.depth, std::move(node.start));
      }
      profiling_->stop(kMipClockOpenNodesToQueue0);
      worker.search_ptr_->flushStatistics(mip_);
      syncSepaStats(worker);
      mipdata_->heuristics.flushStatistics(mip_, worker);
    }

    if (infeasible) {
      mipdata_->nodequeue.clear();
      for (HighsMipWorker& w : mipdata_->workers) w.nodequeue.clear();
      mipdata_->pruned_treeweight = 1.0;
      mipdata_->updateLowerBound(std::min(kHighsInf, mipdata_->upper_bound));
      break;
    }

    mipdata_->updateLowerBound(
        std::min({mipdata_->upper_bound,
                  mipdata_->nodequeue.getBestLowerBound(), abandoned_lb}));
    if (abandoned_open > 0)
      mipdata_->display_.display_open_nodes_override_ =
          mipdata_->nodequeue.numActiveNodes() + abandoned_open;

    syncSolutions();
    rebaseWorkerLimits();

    // Nodes were dropped only because a limit fired inside the flush (which
    // set the model status); stop even if this re-check disagrees -- a user
    // interrupt callback need not answer the same twice.
    limit_reached = mipdata_->checkLimits() || abandoned_open > 0;
    if (limit_reached) {
      mipdata_->printDisplayLine();
      break;
    }

    assert(!nodesInstalled());

    // Sync global information
    profiling_->start(kMipClockDomainPropgate);
    syncPools(search_indices);
    syncGlobalDomain(search_indices);
    mipdata_->getDomain().propagate();
    profiling_->stop(kMipClockDomainPropgate);

    profiling_->start(kMipClockPruneInfeasibleNodes);
    mipdata_->pruned_treeweight += mipdata_->nodequeue.pruneInfeasibleNodes(
        mipdata_->getDomain(), mipdata_->feastol);
    profiling_->stop(kMipClockPruneInfeasibleNodes);

    if (mipdata_->getDomain().infeasible()) {
      mipdata_->nodequeue.clear();
      for (HighsMipWorker& w : mipdata_->workers) w.nodequeue.clear();
      mipdata_->pruned_treeweight = 1.0;
      mipdata_->updateLowerBound(std::min(kHighsInf, mipdata_->upper_bound));
      mipdata_->printDisplayLine();
      break;
    }

    mipdata_->updateLowerBound(std::min(
        mipdata_->upper_bound, mipdata_->nodequeue.getBestLowerBound()));
    mipdata_->printDisplayLine();

    if (mipdata_->nodequeue.empty()) break;

    // Reset global domain and sync worker's global domains.
    bool spawn_more_workers = parallelArmed() && num_workers < max_num_workers &&
                              mipdata_->nodequeue.numNodes() > num_workers;
    resetGlobalDomain(spawn_more_workers,
                      mipdata_->hasMultipleWorkers());

    if (nodeLim == kHighsIInf && checkWorkerRestartVotes(workerRestartVotes))
      return true;

    // Incumbent-triggered restart: the serial tree (pure-pair and mixed
    // models), and the asynchronous tree's single-worker pre-phase, which
    // runs this same loop, for mixed models only.
    const bool incumbent_trigger_here =
        (!async_tree && max_num_workers == 1) ||
        (async_tree && num_workers == 1 &&
         (mipdata_->mixedPairRestartState() ||
          mipdata_->guessedCutoffApplies()));
    if (incumbent_trigger_here && incumbentRestartDue()) {
      performRestart();
      return true;
    }
    // A check that kept the tree may have changed the global domain (its
    // decisions, an incumbent its probe LP accepted): sync the copies again
    // before workers are built from the domain.
    if (check_touched_domain && !mipdata_->getDomain().infeasible()) {
      resetGlobalDomain(spawn_more_workers, mipdata_->hasMultipleWorkers());
      check_touched_domain = false;
    }
    // A check whose probe pass proved that no better solution exists closes
    // the tree.
    if (check_closed_tree) {
      mipdata_->nodequeue.clear();
      for (HighsMipWorker& w : mipdata_->workers) w.nodequeue.clear();
      mipdata_->pruned_treeweight = 1.0;
      mipdata_->updateLowerBound(std::min(kHighsInf, mipdata_->upper_bound));
      mipdata_->printDisplayLine();
      break;
    }

    if (spawn_more_workers) {
      HighsInt new_max_num_workers =
          std::min(static_cast<HighsInt>(mipdata_->nodequeue.numNodes()),
                   max_num_workers);
      if (async_tree) {
        // One worker per scheduler thread (the main thread is worker 0);
        // they steal, so the queue size does not bound the count.
        new_max_num_workers = mip_.getNumTreeWorkers();
      }
      mipdata_->getPseudoCost().removeChanged();
      if (num_workers == 1) {
        constructAdditionalWorkerData(master_worker);
      }
      createNewWorkers(new_max_num_workers - num_workers);
      num_workers = new_max_num_workers;
      if (async_tree && num_workers > 1) {
        async_started = true;
        break;  // hand the tree to the asynchronous loop below
      }
    }
  }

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
  //    confirmed restart stops the parked workers, and run() restarts once
  //    they have all left.  The incumbent trigger of a model with integer
  //    columns is checked at each pause on the synced incumbent; the
  //    pure-pair incumbent trigger stays off here (no consistent benefit
  //    measured, measured_negatives.md), so pure-pair models restart only
  //    serially.
  //  * Not deterministic: who steals what depends on timing.  Measure with
  //    several seeds.
  // =========================================================================
  if (async_started) {
    const HighsInt k = num_workers;
    auto& W = mipdata_->workers;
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
      // confirms; restart: confirmed, the loop stops and run() restarts.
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
    } st;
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
    HighsNodeQueue::SharedTally& tally = mipdata_->limits_.async_queue_tally_;
    const double prephase_peak = st.pub[0]->peakFootprintBytes();
    auto recountRetained = [&]() {
      double retained = 0;
      for (const HighsMipWorker& w : W)
        retained += double(w.getLpRelaxation().retainedBytes());
      mipdata_->limits_.async_retained_bytes_.store(int64_t(retained),
                                            std::memory_order_relaxed);
    };
    for (HighsInt i = 0; i < k; ++i) {
      st.pub[i]->setSharedTally(&tally);
      W[i].nodequeue.setSharedTally(&tally);
    }
    recountRetained();
    mipdata_->limits_.async_queue_tally_live_ = true;
    auto detachTally = [&]() {
      mipdata_->counters_.async_peak_footprint_bytes_ = std::max(
          {mipdata_->counters_.async_peak_footprint_bytes_, prephase_peak,
           double(tally.peakFootprintBytes.load(std::memory_order_relaxed))});
      mipdata_->limits_.async_queue_tally_live_ = false;
      for (HighsInt i = 0; i < k; ++i) {
        st.pub[i]->setSharedTally(nullptr);
        W[i].nodequeue.setSharedTally(nullptr);
      }
    };
    // The stock vote runs only where the serial tree's does: restartAllowed()
    // is false on a pure-pair model (and only a restart can make it false
    // later), so on those the loop below is the one without restarts.
    const bool stock_votes = !submip && mipdata_->restartAllowed();
    if (stock_votes) st.fixing_rate = mipdata_->percentageInactiveIntegers();
    st.vote_nodes = mipdata_->num_nodes;

    const HighsInt async_bb_interval =
        options_mip_->bilevel_best_bound_node_interval > 0
            ? options_mip_->bilevel_best_bound_node_interval
            : 10;
    // Plunge length of an asynchronous worker's dive.
    constexpr HighsInt async_plunge = 100;
    // Interval of the unconditional pause.
    constexpr double heartbeat_secs = 5.0;
    double last_pause_time = timer_.read();

    auto setHeuristicWorkers = [&]() {
      const HighsInt num_heur = mipdata_->upper_bound < kHighsInf
                                    ? std::max(HighsInt{1}, (k + 3) / 4)
                                    : std::max(HighsInt{1}, (k + 1) / 2);
      for (HighsInt i = 0; i < k; ++i) W[i].setAllowHeuristics(i < num_heur);
    };
    setHeuristicWorkers();

    // --- queue traffic (all under gmx) -----------------------------------
    auto drainLiveToPublic = [&](HighsInt i) {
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
    };
    // Refill from my own public queue, else steal the best-bound node from
    // the public queue with the most open nodes.  Returns false with the
    // caller marked idle (under the same lock, so the termination test
    // below cannot see a worker that is about to pop).
    auto takeNode = [&](HighsInt i, HighsNodeQueue::OpenNode& out,
                        bool& counted_idle) -> bool {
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
    };

    // --- one plunge on the installed node (processNode without the barrier
    //     bookkeeping); ends with the search holding no node -------------
    auto plunge = [&](HighsInt i) {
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
      evaluateNode(i);
      if (!pruneNode(i) && !worker.search_ptr_->checkLocalLimits() &&
          !separateAndStoreBasis(i)) {
        worker.getConflictPool().performAging();
        HighsInt iterlimit =
            10 * std::max(
                     worker.search_ptr_->relaxation().averageSolveIterations(),
                     mipdata_->avgrootlpiters);
        iterlimit = std::max({HighsInt{10000}, iterlimit,
                              HighsInt((3 * mipdata_->firstrootlpiters) / 2)});
        worker.search_ptr_->relaxation().setIterationLimit(iterlimit);
        bool considerHeuristics = true;
        // moreHeuristicsAllowed reads pruned_treeweight, which the other
        // workers' flushes write under stats_mx: read it under the same
        // lock (once per plunge, never inside the dive).
        auto heuristicsAllowed = [&] {
          std::lock_guard<std::mutex> lk(st.stats_mx);
          return mipdata_->moreHeuristicsAllowed();
        };
        // The guessed-cutoff sub-MIP runs on its own work schedule, outside
        // the stock heuristic budget, on worker 0 only: the pause runs on
        // worker 0, so no pause waits for a call (runGuessedCutoffSubMip).
        if (i == 0) mipdata_->runGuessedCutoffSubMip(worker, &st.stop);
        while (true) {
          if (considerHeuristics && worker.getAllowHeuristics() &&
              heuristicsAllowed()) {
            if (runHeuristics(i)) break;
          }
          considerHeuristics = false;
          if (worker.getGlobalDomain().infeasible()) break;
          if (diveWorker(i, kHighsIInf)) break;
          if (worker.search_ptr_->checkLimits(
                  worker.search_ptr_->getLocalNodes()))
            break;
          if (worker.search_ptr_->getLocalNodes() >= async_plunge) break;
          if (backtrackPlunge(i)) break;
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
        syncSepaStats(worker, &st.pending_nbh_queries);
        mipdata_->heuristics.flushStatistics(mip_, worker);
      }
      if (!worker.solutions_.empty()) st.pause_req.fetch_add(1);
      if (worker.getGlobalDomain().infeasible()) {
        // The worker's global domain is a superset of nothing improving:
        // the whole tree is done.
        st.infeasible.store(true);
        st.stop.store(true);
      }
    };

    // --- parking (workers 1..k-1) and the pause (worker 0) ---------------
    // pausing is read and cleared under park_mx: a worker that saw a stale
    // `pausing` must not park against an epoch the coordinator has already
    // advanced (it would wait for the NEXT pause while the coordinator waits
    // for parked == 0 -- a deadlock).
    auto park = [&](HighsInt i) {
      (void)i;
      std::unique_lock<std::mutex> lk(st.park_mx);
      if (!st.pausing.load() || st.stop.load()) return;
      const uint64_t e = st.epoch.load();
      st.parked.fetch_add(1);
      st.park_cv.wait(lk, [&] { return st.epoch.load() != e || st.stop.load(); });
      st.parked.fetch_sub(1);
    };
    // The deferred clique queries: only with every other worker parked or
    // gone, because their separation reads the clique table's count.
    auto flushPendingQueries = [&]() {
      std::lock_guard<std::mutex> lk(st.stats_mx);
      mipdata_->cliquetable.getNumNeighbourhoodQueries() +=
          st.pending_nbh_queries;
      st.pending_nbh_queries = 0;
    };
    auto pauseAndSync = [&]() {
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
      syncSolutions();
      // The heuristic hook (node PADM & co.) on the node points the workers
      // deferred since the last pause (possiblyQueryExternalSolutionAtNode):
      // after the buffered solutions, so its objective cut is the synced
      // incumbent, and before the limits are re-based and the queues
      // bounded, so an incumbent it finds takes effect in this pause.
      if (!submip) mipdata_->runDeferredNodeQueries();
      rebaseWorkerLimits();
      recountRetained();
      std::vector<HighsInt> all(k);
      std::iota(all.begin(), all.end(), 0);
      syncPools(all);
      syncGlobalDomain(all);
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
        syncGlobalPseudoCost();
        for (HighsInt i = 0; i < k; ++i)
          mipdata_->getPseudoCost().syncPseudoCost(W[i].getPseudocost());
        // Every worker copy of the global domain back to the master's
        // (serial; workers hold no node here).
        resetGlobalDomain(/*force=*/true, /*resetWorkers=*/true);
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
      // plunges again before run() restarts.  The incumbent trigger runs
      // here for models with integer columns only (below); the pure-pair one
      // stays off in this loop (no consistent benefit measured,
      // measured_negatives.md).
      if (stock_votes)
        st.fixing_rate = mipdata_->percentageInactiveIntegers();
      if (st.restart_due && !st.stop.load() && open > 0 && !abandoned) {
        const RestartVote vote =
            checkRestart(W[0], st.due_weight, st.fixing_rate);
        if (vote == RestartVote::kWouldRestart) {
          st.restart = true;
          st.stop.store(true);
        } else {
          recordRestartVote(vote, st.due_weight);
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
          [&] {
            check_site = " at a pause";
            const bool due = incumbentRestartDue();
            check_site = "";
            return due;
          }()) {
        st.restart = true;
        st.stop.store(true);
      }
      if (!st.restart && check_touched_domain &&
          !mipdata_->getDomain().infeasible()) {
        resetGlobalDomain(/*force=*/true, /*resetWorkers=*/true);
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
    };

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
    // A worker task the scheduler did not hand over at its spawn (the push
    // found no thread on the sleeper stack: the thread had just started or
    // was between its last failed steal and going to sleep) stays queued in
    // the main thread's deque, and worker 0 would run the whole tree alone.
    // A later push from the same deque hands its oldest queued task to every
    // thread on the sleeper stack by then, so until every worker has entered,
    // worker 0 pushes an empty task at the top of each pass of its loop and
    // joins it at once.  The empty task is the newest, so a sleeper gets a
    // worker task first (parallel_tree_search.md, "Worker start").
    auto wakeQueuedWorkers = [&]() {
      highs::parallel::TaskGroup wake;
      wake.spawn([] {});
      wake.taskWait();
    };
    auto workerLoop = [&](HighsInt i) {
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
                checkRestart(W[0], weight, st.fixing_rate);
            if (vote != RestartVote::kNoCheck)
              st.vote_nodes = mipdata_->num_nodes;
            if (vote == RestartVote::kWouldRestart) {
              st.restart_due = true;
              st.due_weight = weight;
              st.pause_req.fetch_add(1);
            } else {
              recordRestartVote(vote, weight);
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
    };

    mip_.setParallelLock(true);
    // A spawned worker may start late (wakeQueuedWorkers), or, on a tree
    // that ends first, only at the taskWait below (then after the stop, and
    // it leaves at once): the termination test counts the workers that
    // entered (st.active), never k.
    for (HighsInt i = 1; i < k; ++i) tg.spawn([&workerLoop, i] { workerLoop(i); });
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

    // -V: one line per asynchronous tree; a tree that ends in a restart
    // says so.  queues-peak: the largest footprint of all worker queues
    // together; live-peak: the largest footprint of one live queue.
    auto reportAsyncTree = [&](const char* tail) {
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
                  << " armed-at-node=" << async_armed_at_node
                  << " (min-open " << async_min_open << ")" << tail << "\n";
      }
    };
    // Final bookkeeping: buffered solutions, leftover nodes back into the
    // global queue (a time limit leaves some), bound and display.
    syncSolutions();
    if (st.restart) {
      // Every worker has left its loop (taskWait above), so nothing touches
      // worker state any more.  The buffered solutions are in (they belong
      // to the old presolved space), the frontier is discarded as the serial
      // restart discards the global queue, and the worker objects go in the
      // next driver's constructor (destroyOldWorkers).
      for (HighsInt i = 0; i < k; ++i) st.pub[i]->clear();
      mipdata_->display_.display_open_nodes_override_ = -1;
      mipdata_->counters_.async_frontier_ = HighsNodeQueue::Footprint();
      detachTally();
      reportAsyncTree(" restart");
      performRestart();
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
    // run() sees it -- but ONLY when the tree finished on its own.  On a LIMIT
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
  }

  syncSolutions();
  profiling_->stop(kMipClockSearch);
  return false;
}

}  // namespace mip
}  // namespace beers
