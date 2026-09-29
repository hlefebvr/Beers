/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsTreeSearchDriver.h"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <mutex>
#include <numeric>
#include <thread>

#include "bilevel/core/det_effort.hpp"
#include "bilevel/data/env_flag.hpp"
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

template <class F>
void HighsTreeSearchDriver::runTask(F&& f, highs::parallel::TaskGroup& tg,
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
bool HighsTreeSearchDriver::diveWorker(HighsInt i, HighsInt nodeLim) {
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

// Apply background side-probe fixings (main thread is the sole domain
// writer): add them to the global domain, propagate, and prune the
// now-redundant open nodes. A separate prune from the barrier's own prune so
// the node-kill count is attributable to the probe (logged when it kills
// nodes). A proof of no improvement below the cutoff closes the tree.
//
// Called from HighsMipSolver::run at the sync barrier and only when !submip.
// Kept out of run() because none of it is vanilla-path code: it is inert
// unless the model carries complementarity pairs and the side probe is armed
// (j >= 2), so on a plain MIP it is 60 lines run() has to be read past.
//
// `queue_is_complete`: whether mipdata.nodequeue holds EVERY open node of the
// search.  HighsNodeQueue::pruneInfeasibleNodes does two things: it prunes
// queued nodes that contradict the tightened global domain, and it LIFTS a
// column bound into the global domain when every queued node shares it.
// The lift is valid only over the complete frontier.  The barrier loop calls
// this at a barrier, where every worker has spilled into the global queue;
// the asynchronous loop keeps the frontier in per-worker public queues and
// the global queue holds at most a few leftover nodes, so the lift there
// tightened the GLOBAL domain from a handful of nodes and cut off the
// optimum (OR10x250-0.50_1.dat-50 with background-only probing: col 261
// ub := 0.044 against an optimal value of 1; caught by HighsDebugSol).  With
// `queue_is_complete == false` the queue is left alone; nodes that
// contradict the new fixings are pruned when they are installed.
static void applyBackgroundProbeResults(HighsMipSolverData& mipdata,
                                        const HighsOptions& options,
                                        const bool queue_is_complete) {
  std::vector<HighsDomainChange> bgfix;
  const bool bgproved = mipdata.backgroundProbeDrain(bgfix);
  if (bgproved) {
    mipdata.getDomain().markInfeasible();
    highsLogUser(options.log_options, HighsLogType::kInfo,
                 "[probe-bg] side-probe proved no improvement below the "
                 "cutoff -> tree closed\n");
  } else if (!bgfix.empty()) {
    const int64_t nodes_before = mipdata.nodequeue.numActiveNodes();
    for (const auto& d : bgfix) {
      if (mipdata.getDomain().infeasible()) break;
      mipdata.getDomain().changeBound(d, HighsDomain::Reason::unspecified());
    }
    if (!mipdata.getDomain().infeasible()) mipdata.getDomain().propagate();
    if (queue_is_complete)
      mipdata.pruned_treeweight += mipdata.nodequeue.pruneInfeasibleNodes(
          mipdata.getDomain(), mipdata.feastol);
    mipdata.bgprobe_fixings_total += (int64_t)bgfix.size();
    // Report every time the side probe lands fixings on the tree. `removed`
    // is the DIRECT effect (open nodes that contradict a fixing, pruned now);
    // the larger, indirect effect is the tightened global domain shrinking
    // the nodes branched after this point, which shows up in the final node
    // count rather than here.  With an incomplete queue (async tree) nothing
    // is pruned here -- contradicting nodes are dropped as they are
    // installed -- so there is no direct count to report, not a zero.
    if (queue_is_complete) {
      const int64_t killed =
          nodes_before - mipdata.nodequeue.numActiveNodes();
      mipdata.bgprobe_nodes_killed += killed;
      highsLogUser(options.log_options, HighsLogType::kInfo,
                   "[probe-bg] side-probe applied %d global fixings "
                   "(removed %d open tree nodes directly)\n",
                   (int)bgfix.size(), (int)killed);
    } else {
      mipdata.bgprobe_nodes_uncounted = true;
      highsLogUser(options.log_options, HighsLogType::kInfo,
                   "[probe-bg] side-probe applied %d global fixings "
                   "(open nodes pruned at install, not counted)\n",
                   (int)bgfix.size());
    }
  }
  // Non-fixing by-products: the improving-solution lower bound folds
  // into every updateLowerBound call; harvested dual proofs get a
  // one-shot FBBT against the global domain (same cutoff-valid class
  // as the fixings), then the domain re-propagates.
  std::vector<HighsMipSolverData::ProbeProof> bgproofs;
  const double bg_improving_lb =
      mipdata.backgroundProbeDrainByproducts(bgproofs);
  if (bg_improving_lb != -kHighsInf)
    mipdata.updateProbeImprovingLb(bg_improving_lb);
  if (!bgproofs.empty() && !mipdata.getDomain().infeasible()) {
    HighsInt proof_changes = 0;
    for (const auto& proof : bgproofs) {
      if (mipdata.getDomain().infeasible()) break;
      proof_changes += mipdata.applyProbeProofFBBT(proof);
    }
    if (proof_changes) {
      if (!mipdata.getDomain().infeasible()) mipdata.getDomain().propagate();
      if (queue_is_complete)
        mipdata.pruned_treeweight += mipdata.nodequeue.pruneInfeasibleNodes(
            mipdata.getDomain(), mipdata.feastol);
      highsLogUser(options.log_options, HighsLogType::kInfo,
                   "[probe-bg] %d dual proofs tightened %d global "
                   "bounds\n",
                   (int)bgproofs.size(), (int)proof_changes);
    }
  }
}


// HBS_NODE_PROFILE driver-segment timing (serial): RAII accumulator.
static const bool _drv_prof = std::getenv("HBS_NODE_PROFILE") != nullptr;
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


HighsTreeSearchDriver::HighsTreeSearchDriver(HighsMipSolver& mipsolver,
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
  // Worker count (incl. the complementarity nthreads+1 cap and the
  // HBS_TREE_WORKERS override) is decided in mip_.getMaxNumWorkers().
  max_num_workers = mip_.getMaxNumWorkers();
  num_workers = 1;
  // Asynchronous tree search for pair models (the second half of run()).
  // Plain MIPs keep upstream's barrier loop untouched.
  // mip_search_simulate_concurrency is the deterministic replay of the
  // barrier loop's round structure; the asynchronous loop has no serial
  // replay, so that option selects the barrier loop.
  async_tree =
      !submip && max_num_workers > 1 &&
      !options_mip_->mip_search_simulate_concurrency &&
      (!model_->bilevel_.pairs.empty() || !model_->bilevel_.row_pairs.empty()) &&
      highs::bilevel::util::hbs_env_on("HBS_TREE_ASYNC", true);
  mipdata_->async_limits_live_ = async_tree;
  async_started = false;
  // Per-worker busy-time accounting (idleness diagnostic). resize preserves any
  // accumulation across restarts (max_num_workers is stable).
  mipdata_->worker_busy_time_.resize(std::max(max_num_workers, HighsInt{1}), 0.0);

  master_worker.resetSearch();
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
void HighsTreeSearchDriver::rebaseWorkerLimits() {
  for (HighsMipWorker& w : mipdata_->workers) {
    w.upper_bound = mipdata_->upper_bound;
    w.upper_limit = mipdata_->upper_limit;
    w.optimality_limit = mipdata_->optimality_limit;
  }
  mipdata_->async_upper_limit_.store(mipdata_->upper_limit);
  mipdata_->async_optimality_limit_.store(mipdata_->optimality_limit);
}

void HighsTreeSearchDriver::destroyOldWorkers() {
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
void HighsTreeSearchDriver::createNewWorkers(HighsInt num_new_workers) {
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
          &mipdata_->pseudocosts.back());
      mipdata_->lps.back().setMipWorker(mipdata_->workers.back());
      mipdata_->lps.back().notifyCutPoolsLpCopied(1);
      mipdata_->workers.back().randgen.initialise(options_mip_->random_seed +
                                                  mipdata_->workers.size() - 1);
      mipdata_->workers.back().nodequeue.setNumCol(mip_.numCol());
      mipdata_->debugSolution.registerDomain(
          mipdata_->workers.back().search_ptr_->getLocalDomain());
    }
}
void HighsTreeSearchDriver::constructAdditionalWorkerData(HighsMipWorker& worker) {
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
    worker.resetSearch();
    worker.resetSepa();
    worker.nodequeue.clear();
    worker.nodequeue.setNumCol(mip_.numCol());
}
void HighsTreeSearchDriver::syncSolutions() {
    // Note: Upper bound / limit of workers updated via addIncumbent
    for (HighsMipWorker& worker : mipdata_->workers) {
      for (auto& sol : worker.solutions_) {
        mipdata_->addIncumbent(std::get<0>(sol), std::get<1>(sol),
                               std::get<2>(sol));
      }
      worker.solutions_.clear();
    }
}
void HighsTreeSearchDriver::syncPools(std::vector<HighsInt>& indices) {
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
void HighsTreeSearchDriver::syncGlobalDomain(std::vector<HighsInt>& indices) {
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
void HighsTreeSearchDriver::doResetWorkerDomain(HighsInt i) {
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
void HighsTreeSearchDriver::resetGlobalDomain(bool force, bool resetWorkers) {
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
void HighsTreeSearchDriver::syncGlobalPseudoCost() {
    if (!mipdata_->hasMultipleWorkers()) return;
    for (HighsMipWorker& worker : mipdata_->workers) {
      mipdata_->getPseudoCost().flushPseudoCost(worker.getPseudocost());
    }
}
void HighsTreeSearchDriver::resetWorkerPseudoCosts(std::vector<HighsInt>& indices) {
    if (!mipdata_->hasMultipleWorkers()) return;
    auto doResetWorkerPseudoCost = [&](HighsInt i) -> void {
      mipdata_->getPseudoCost().syncPseudoCost(
          mipdata_->workers[i].getPseudocost());
    };
    runTask(doResetWorkerPseudoCost, tg, false, false, indices);
}
bool HighsTreeSearchDriver::nodesInstalled() {
    for (const HighsMipWorker& worker : mipdata_->workers) {
      if (worker.search_ptr_->hasNode()) return true;
    }
    return false;
}
HighsTreeSearchDriver::RestartVote HighsTreeSearchDriver::checkRestart(const HighsMipWorker& worker,
                          HighsInt numWorkerVotes) {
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

      const double fixingRate = mipdata_->percentageInactiveIntegers();

      // Pure pair models: gate tree restarts on the same >= 10%
      // resolved-since-last-rebuild signal the root restart uses, else the
      // rebuild is byte-identical and restarts loop forever.  kNoHugeTree
      // resets the vote counter so the vote can rebuild if fixings arrive.
      // (rationale + measurements: docs/restart_policy.md)
      if (mipdata_->isPurePairModel() && fixingRate < 10.0)
        return RestartVote::kNoHugeTree;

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
void HighsTreeSearchDriver::performRestart() {
    highsLogUser(options_mip_->log_options, HighsLogType::kInfo,
                 "\nRestarting search from the root node\n");
    // The side-probe's root-domain snapshot is stale after a restart
    // (re-presolve may renumber columns); stop it here and let the post-restart
    // root eval re-spawn it with a fresh snapshot.
    mipdata_->stopBackgroundProbe();
    mipdata_->performRestart();
    profiling_->stop(kMipClockSearch);
}
bool HighsTreeSearchDriver::checkWorkerRestartVotes(const std::vector<RestartVote>& votes) {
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

    // Update the appropriate values in case of no restart
    if (vote == RestartVote::kHugeTree) {
      nextCheck = mipdata_->num_nodes + 100;
      numHugeTreeEstim += (numRestartVotes + numHugeTreeVotes + 2) / 2;
    } else if (vote == RestartVote::kNoHugeTree) {
      numHugeTreeEstim = 0;
      treeweightLastCheck = static_cast<double>(mipdata_->pruned_treeweight);
      numNodesLastCheck = mipdata_->num_nodes;
      upperLimLastCheck = mipdata_->upper_limit;
      lowerBoundLastCheck = mipdata_->lower_bound;
    }
    return false;
}
void HighsTreeSearchDriver::getSearchIndicesWithNoNodes(std::vector<HighsInt>& indices,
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
void HighsTreeSearchDriver::installNodes(std::vector<HighsInt>& indices,
                          bool& limit_reached) {
    DrvTimer _dt(_drv_prof, timer_, mipdata_->drv_queue_time_);
    const HighsInt bb_interval =
        options_mip_->mip_best_bound_node_interval > 0
            ? options_mip_->mip_best_bound_node_interval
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
bool HighsTreeSearchDriver::evaluateNode(HighsInt i) {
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
bool HighsTreeSearchDriver::pruneNode(HighsInt i) {
    DrvTimer _dt(_drv_prof, timer_, mipdata_->drv_prune_time_);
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
bool HighsTreeSearchDriver::separateAndStoreBasis(HighsInt i) {
    DrvTimer _dt(_drv_prof, timer_, mipdata_->drv_sepa_time_);
    HighsMipWorker& worker = mipdata_->workers[i];
    if (options_mip_->mip_allow_cut_separation_at_nodes) {
      DrvTimer _dts(_drv_prof, timer_, mipdata_->drv_sepa_separate_time_);
      if (!mipdata_->parallelLockActive())
        profiling_->start(kMipClockNodeSearchSeparation);
      worker.sepa_ptr_->separate(worker.search_ptr_->getLocalDomain());
      if (!mipdata_->parallelLockActive())
        profiling_->stop(kMipClockNodeSearchSeparation);
    } else {
      worker.getCutPool().performAging();
    }
    const double _basis_t0 = _drv_prof ? timer_.read() : 0.0;

    if (worker.getGlobalDomain().infeasible()) {
      worker.search_ptr_->cutoffNode();
      HighsNodeQueue& globalqueue = mipdata_->parallelLockActive()
                                        ? worker.nodequeue
                                        : mipdata_->nodequeue;
      worker.search_ptr_->openNodesToQueue(globalqueue);
      return true;
    }

    if (worker.getLpRelaxation().getStatus() !=
            HighsLpRelaxation::Status::kError &&
        worker.getLpRelaxation().getStatus() !=
            HighsLpRelaxation::Status::kNotSet)
      worker.getLpRelaxation().storeBasis();

    std::shared_ptr<const HighsBasis> basis =
        worker.getLpRelaxation().getStoredBasis();
    if (!basis ||
        !isBasisConsistent(worker.getLpRelaxation().getLp(), *basis)) {
      HighsBasis b = mipdata_->firstrootbasis;
      b.row_status.resize(worker.getLpRelaxation().numRows(),
                          HighsBasisStatus::kBasic);
      basis = std::make_shared<const HighsBasis>(std::move(b));
      worker.getLpRelaxation().setStoredBasis(basis);
    }

    if (_drv_prof)
      mipdata_->drv_sepa_basis_time_ += timer_.read() - _basis_t0;
    return false;
}
bool HighsTreeSearchDriver::backtrackPlunge(HighsInt i) {
    DrvTimer _dt(_drv_prof, timer_, mipdata_->drv_plunge_time_);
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
bool HighsTreeSearchDriver::runHeuristics(HighsInt i) {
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

    if (!mipdata_->parallelLockActive())
      profiling_->start(kMipClockDivePrimalHeuristics);
    if (mipdata_->incumbent.empty()) {
      if (!mipdata_->parallelLockActive())
        profiling_->start(kMipClockDiveRandomizedRounding);
      mipdata_->heuristics.randomizedRounding(
          worker,
          worker.getLpRelaxation().getLpSolver().getSolution().col_value);
      if (!mipdata_->parallelLockActive())
        profiling_->stop(kMipClockDiveRandomizedRounding);
    }
    if (mipdata_->incumbent.empty()) {
      if (options_mip_->mip_heuristic_run_rens) {
        if (!mipdata_->parallelLockActive())
          profiling_->start(kMipClockDiveRens);
        mipdata_->heuristics.RENS(
            worker,
            worker.getLpRelaxation().getLpSolver().getSolution().col_value);
        if (!mipdata_->parallelLockActive())
          profiling_->stop(kMipClockDiveRens);
      }
    } else {
      if (options_mip_->mip_heuristic_run_rins) {
        if (!mipdata_->parallelLockActive())
          profiling_->start(kMipClockDiveRins);
        mipdata_->heuristics.RINS(
            worker,
            worker.getLpRelaxation().getLpSolver().getSolution().col_value);
        if (!mipdata_->parallelLockActive())
          profiling_->stop(kMipClockDiveRins);
      }
    }

    if (!mipdata_->parallelLockActive())
      profiling_->stop(kMipClockDivePrimalHeuristics);

    return worker.getGlobalDomain().infeasible();
}
void HighsTreeSearchDriver::processNodes(const std::vector<HighsInt>& indices,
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
      } busy_timer(mipdata_->worker_busy_time_, i);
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
      worker.getLpRelaxation().setIterationLimit(iterlimit);
      bool considerHeuristics = true;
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
void HighsTreeSearchDriver::syncSepaStats(HighsMipWorker& worker) {
    mipdata_->cliquetable.getNumNeighbourhoodQueries() +=
        worker.getNumNeighbourhoodQueries();
    mipdata_->sepa_lp_iterations += worker.getSepaLpIterations();
    mipdata_->total_lp_iterations += worker.getSepaLpIterations();
    worker.resetSepaStats();
}
bool HighsTreeSearchDriver::parallelArmed() {
  static const double par_start_secs = [] {
    const char* p = std::getenv("HBS_PARALLEL_START_SECS");
    return p ? std::atof(p) : 2.0;
  }();
  static const int64_t par_start_nodes = [] {
    const char* p = std::getenv("HBS_PARALLEL_START_NODES");
    return p ? std::atoll(p) : (int64_t)5000;
  }();
    if (parallel_armed) return true;
    if (max_num_workers <= 1 || submip) return false;
    if (async_tree) {
      // Frontier gate, plus an OPT-IN probe gate (HBS_TREE_ASYNC_WAIT_PROBE=1,
      // default off): while a background probe runs its first sweep the tree
      // stays on this one worker and the others spawn once the sweep's
      // fixings have landed.  Measured 2026-09-22 against background-only
      // without the gate: no consistent gain -- kp500 3.2 vs 3.0 s, xu1000 and
      // xu800 the sweep outlasts the tree so nothing changes, or10x500 /
      // mod010 within single-seed noise -- because the three idle workers cost
      // more than the bounded early exploration saves.  Kept as a knob for
      // the probe-policy experiments, not as behaviour.
      static const bool wait_probe =
          highs::bilevel::util::hbs_env_on("HBS_TREE_ASYNC_WAIT_PROBE", false);
      if (mipdata_->nodequeue.numActiveNodes() >= async_min_open &&
          (!wait_probe || mipdata_->backgroundProbeRampReady())) {
        parallel_armed = true;
        async_armed_at_node = mipdata_->num_nodes;
      }
      return parallel_armed;
    }
    if (!defer_parallel) {
      parallel_armed = true;
      return true;
    }
    // Under deterministic effort accounting the "seconds" threshold is
    // denominated in synthetic simplex ticks (wall clock would make worker
    // spawn timing -- and hence the tree -- machine/load-dependent).
    const bool time_armed =
        highs::bilevel::core::det_effort()
            ? mipdata_->getLp().getLpSolver().cumulativeSyntheticTick() >=
                  par_start_secs * highs::bilevel::core::det_ticks_per_sec()
            : timer_.read() >= par_start_secs;
    if (mipdata_->num_nodes >= par_start_nodes || time_armed)
      parallel_armed = true;
    return parallel_armed;
}

bool HighsTreeSearchDriver::run() {
  // Main solve loop
  std::vector<HighsInt> search_indices(1, 0);
  search_indices.reserve(max_num_workers);
  std::vector<RestartVote> workerRestartVotes(mip_.getMaxNumWorkers(),
                                              RestartVote::kNoCheck);
  bool root_node = true;  // Don't separate the root node again
  // Deferred parallelization: stay serial (one worker, full plunges) until
  // either threshold arms the ramp. Tunable/disable via
  // HBS_PARALLEL_START_SECS, HBS_PARALLEL_START_NODES (0,0 = ramp immediately).
  // (rationale: docs/parallel_tree_search.md)
  // Deferral is a PAIR-model tuning (short bilevel instances lose on worker
  // setup); plain MIPs keep the upstream behaviour of ramping immediately.
  // The asynchronous loop ramps at once: its workers cost one LP copy each
  // and nothing else, and the deferred start was measured (2026-09-22) to
  // cost 10-20% of node rate on 4-8 s trees under the barrier loop.
  defer_parallel = !async_tree &&
                              (!model_->bilevel_.pairs.empty() ||
                               !model_->bilevel_.row_pairs.empty());
  parallel_armed = false;
  // Frontier gate for the asynchronous loop: ramp only once the serial
  // search has opened at least async_min_open nodes (default 8 per thread,
  // HBS_TREE_ASYNC_MIN_OPEN).  Until then the loop below IS the -j 1 search
  // (one worker, full plunges).  Measured 2026-09-22 without the gate: trees
  // the serial search closes in 100-400 nodes by finding one incumbent early
  // (xuLarge1000-1, air04-0.1) grew 1.6-2.7x under four workers diving in
  // four subtrees before that incumbent appeared -- xu1000 4.6 s -> 6.1 s.
  // Threshold sweep at -j 4: 16 still armed xu1000 (node 61, tree 136-154
  // instead of 100); 32 keeps it serial and leaves air04 neutral-to-better;
  // 64 arms air04 later and cost it on one seed (1233 nodes, 17.9 s).  Wide
  // trees are untouched by any of these: kp500 (peak 81 open) arms at node
  // 223 of 9800 and enigma at node 307 of 35k at either 16 or 64.
  async_min_open = std::max(
      HighsInt{2},
      (HighsInt)highs::bilevel::util::hbs_env_int(
          "HBS_TREE_ASYNC_MIN_OPEN",
          8 * (int)std::min(max_num_workers,
                            (HighsInt)highs::parallel::num_threads())));
  async_armed_at_node = -1;

  // Serial until armed (nodeLim = inf); the parallel ramp (nodeLim 1->inf) begins
  // the first time we arm.
  HighsInt nodeLim = kHighsIInf;
  while (!mipdata_->nodequeue.empty()) {
    // Possibly query existence of an external solution
    if (!submip)
      mipdata_->queryExternalSolution(
          solution_objective_, kExternalMipSolutionQueryOriginBeforeDive);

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
    // interval: short plunges (15) only when the cut-usefulness detector
    // confirms cuts help (cutuse_phase_ == 1) and we are in parallel; serial
    // keeps 100.
    // HBS_PLUNGE forces a value; 0/off means "no override" (adaptive), the
    // same as unset -- it used to mean a forced plunge length of 1, i.e. an
    // aggressive best-first search, exactly what "off" does not say
    // (review backlog 3.13). (rationale: docs/parallel_tree_search.md)
    static const HighsInt env_plunge_val = (HighsInt)std::max(
        0, highs::bilevel::util::hbs_env_int("HBS_PLUNGE", 0));
    static const bool env_plunge_set = env_plunge_val > 0;
    static const HighsInt env_plunge = env_plunge_val;
    HighsInt plunge_limit;
    if (env_plunge_set)
      plunge_limit = env_plunge;
    else if ((async_tree ? search_indices.size() > 1 : max_num_workers > 1) &&
             mipdata_->cutuse_phase_.load(std::memory_order_relaxed) == 1)
      // The async tree's serial pre-phase (one worker, before the frontier
      // gate arms) must stay the -j 1 search, full plunges included; the
      // barrier loop keeps its rule.
      plunge_limit = 15;
    else
      plunge_limit = 100;
    processNodes(search_indices, workerRestartVotes, root_node, nodeLim,
                 plunge_limit, mipdata_->getLp().getAvgSolveIters());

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
            node.lower_bound, node.estimate, node.depth);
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
      mipdata_->display_open_nodes_override_ =
          mipdata_->nodequeue.numActiveNodes() + abandoned_open;

    syncSolutions();
    rebaseWorkerLimits();

    // Re-arm the background side-probe with the latest incumbent (tighter
    // cutoff -> more refutations). Monotone; no-op if the probe is inactive.
    if (!submip) mipdata_->backgroundProbeSetCutoff(mipdata_->upper_limit);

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

    // Side-probe fixings and by-products land here, at the barrier (see
    // applyBackgroundProbeResults above the definition of run()).
    if (!submip) applyBackgroundProbeResults(*mipdata_, *options_mip_, /*queue_is_complete=*/true);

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
    if (!submip) mipdata_->backgroundProbeRefresh(mipdata_->getLp());

    if (nodeLim == kHighsIInf && checkWorkerRestartVotes(workerRestartVotes)) {
      // Side-probe's root snapshot is stale after a restart; stop+join it here,
      // the post-restart root eval re-spawns it fresh.
      mipdata_->stopBackgroundProbe();
      return true;
    }

    if (spawn_more_workers) {
      HighsInt new_max_num_workers =
          std::min(static_cast<HighsInt>(mipdata_->nodequeue.numNodes()),
                   max_num_workers);
      if (async_tree) {
        // One worker per scheduler thread (the main thread is worker 0);
        // they steal, so the queue size does not bound the count.
        new_max_num_workers = std::min(
            max_num_workers,
            static_cast<HighsInt>(highs::parallel::num_threads()));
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
  // Asynchronous tree search (pair models, --parallel-tree; HBS_TREE_ASYNC=0
  // keeps the barrier loop above).  Rationale and measurements:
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
  //    addIncumbent, which also drives root reduced-cost tightenings and the
  //    probe cutoff), side-probe fixings and dual proofs, cut / pseudocost /
  //    global-domain sync, bounding of every queue against the new cutoff,
  //    display, limits, the node-heuristic hook.  Pauses are event-driven (a
  //    buffered solution, probe output) plus a heartbeat; workers park at
  //    their next plunge end, so a pause costs one plunge of straggling and
  //    happens a handful of times per solve instead of every plunge.
  //  * Soundness invariant: every fact in a worker's global-domain copy is
  //    globally cutoff-valid (the copies only ever receive the master's
  //    changes at a pause plus propagation over globally valid cuts).  Copies
  //    may then differ between pauses only by such facts, so a node moved
  //    between workers decodes to a subproblem that differs from the
  //    original by a region holding no improving solution -- wasted work at
  //    worst, never a lost optimum.  Each pause re-equalises the copies.
  //  * No tree restarts in this mode (pure-pair models never restart anyway;
  //    the estimator would need aggregated per-worker statistics).
  //  * Not deterministic: who steals what depends on timing.  Measure with
  //    several seeds, or with mip_search_simulate_concurrency under the
  //    barrier loop for the tree-growth half.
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
      std::mutex park_mx;
      std::condition_variable park_cv;
      std::atomic<int> pause_req{0};
      std::atomic<bool> pausing{false};
      std::atomic<int> parked{0};
      std::atomic<uint64_t> epoch{0};
      int idle = 0;                            // under gmx
      std::atomic<int> running{0};             // workers 1..k-1 inside the loop
      std::atomic<bool> stop{false};
      std::atomic<bool> infeasible{false};
      std::atomic<int64_t> steals{0};
      std::atomic<int64_t> pauses{0};
      // Node stacks dropped on a limit stop (HighsSearch::abandonOpenNodes):
      // their bound and count, under gmx.
      double abandoned_lb = kHighsInf;
      int64_t abandoned_open = 0;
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
    mipdata_->worker_busy_time_.resize(k);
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

    const HighsInt async_bb_interval =
        options_mip_->mip_best_bound_node_interval > 0
            ? options_mip_->mip_best_bound_node_interval
            : 10;
    // HBS_PLUNGE means what it means in the barrier loop: a positive value
    // forces the plunge length, and 0 / off / unset (hbs_env_int maps the
    // off-words to 0) are "no override" -- here the async default of 100,
    // not a forced 1-node best-first search (review backlog 3.13).
    const HighsInt async_plunge_env = (HighsInt)std::max(
        0, highs::bilevel::util::hbs_env_int("HBS_PLUNGE", 0));
    const HighsInt async_plunge =
        async_plunge_env > 0 ? async_plunge_env : HighsInt{100};
    const double heartbeat_secs =
        std::max(0.5, highs::bilevel::util::hbs_env_double(
                          "HBS_TREE_ASYNC_HEARTBEAT", 5.0));
    double last_pause_time = timer_.read();
    const bool probe_slot = !submip && mipdata_->bgprobe_active_ &&
        highs::bilevel::util::hbs_env_on("HBS_TREE_ASYNC_PROBE_SLOT", false);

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
      int64_t moved = 0;
      while (live.numNodes() > 0) {
        // Each move re-links the node's whole domain-change stack, so a deep
        // dive's worth of nodes takes seconds; at a limit (the worker loop
        // stops right after) keep only their bound, as the flush does.
        if (moved++ % 32 == 0 && W[i].search_ptr_->checkLocalLimits()) {
          st.abandoned_lb = std::min(st.abandoned_lb, live.getBestLowerBound());
          st.abandoned_open += live.numActiveNodes();
          live.clear();
          break;
        }
        HighsNodeQueue::OpenNode n(live.popBestNode());
        st.pub[i]->emplaceNode(std::move(n.domchgstack),
                               std::move(n.branchings), n.lower_bound,
                               n.estimate, n.depth);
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
      if (st.idle == k) {
        // Every worker is idle and no public queue holds an active node, so
        // nothing can appear any more: the tree is exhausted.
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
      } busy_timer(mipdata_->worker_busy_time_, i);
      HighsMipWorker& worker = W[i];
      evaluateNode(i);
      if (!pruneNode(i) && !worker.search_ptr_->checkLocalLimits() &&
          !separateAndStoreBasis(i)) {
        worker.getConflictPool().performAging();
        HighsInt iterlimit =
            10 * std::max(worker.getLpRelaxation().getAvgSolveIters(),
                          mipdata_->avgrootlpiters);
        iterlimit = std::max({HighsInt{10000}, iterlimit,
                              HighsInt((3 * mipdata_->firstrootlpiters) / 2)});
        worker.getLpRelaxation().setIterationLimit(iterlimit);
        bool considerHeuristics = true;
        while (true) {
          if (considerHeuristics && worker.getAllowHeuristics() &&
              mipdata_->moreHeuristicsAllowed()) {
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
        syncSepaStats(worker);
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
    auto pauseAndSync = [&]() {
      st.pauses.fetch_add(1, std::memory_order_relaxed);
      st.pausing.store(true);
      // Wait until every OTHER worker is either parked or has left the loop
      // (a stop request makes them leave instead of parking); only then is
      // it safe to drop the parallel lock and touch the shared structures.
      while (st.parked.load() < st.running.load())
        std::this_thread::sleep_for(std::chrono::microseconds(50));
      mip_.setParallelLock(false);
      // Solutions first: addIncumbent broadcasts the bounds to every worker,
      // runs the root reduced-cost tightenings into the master domain and
      // re-arms the side probe's cutoff.
      syncSolutions();
      rebaseWorkerLimits();
      if (!submip) applyBackgroundProbeResults(*mipdata_, *options_mip_, /*queue_is_complete=*/false);
      if (!submip) mipdata_->backgroundProbeSetCutoff(mipdata_->upper_limit);
      std::vector<HighsInt> all(k);
      std::iota(all.begin(), all.end(), 0);
      syncPools(all);
      syncGlobalDomain(all);
      if (!mipdata_->getDomain().infeasible()) mipdata_->getDomain().propagate();
      bool infeasible = mipdata_->getDomain().infeasible() || st.infeasible.load();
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
        syncGlobalPseudoCost();
        for (HighsInt i = 0; i < k; ++i)
          mipdata_->getPseudoCost().syncPseudoCost(W[i].getPseudocost());
        // Every worker copy of the global domain back to the master's
        // (serial; workers hold no node here).
        resetGlobalDomain(/*force=*/true, /*resetWorkers=*/true);
        // The probe's next sweep should refute from the current relaxation
        // (global-pool cuts) and the current master domain, not the root
        // snapshot.  Worker 0's LP has just been reset to the master domain.
        if (!submip) mipdata_->backgroundProbeRefresh(mipdata_->getLp());
        // The bilevel node-heuristic hook (node PADM & co.) runs on the main
        // thread with the lock off, so only here.
        if (!submip)
          mipdata_->queryExternalSolution(
              solution_objective_, kExternalMipSolutionQueryOriginBeforeDive);
        infeasible = mipdata_->getDomain().infeasible();
      }
      double lb = mipdata_->nodequeue.getBestLowerBound();
      int64_t open = 0;
      {
        std::lock_guard<std::mutex> lk(st.gmx);
        lb = std::min(lb, st.abandoned_lb);
        open += st.abandoned_open;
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
      mipdata_->display_open_nodes_override_ = open;
      mipdata_->printDisplayLine();
      if (mipdata_->checkLimits()) st.stop.store(true);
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
    // violation into an assert instead of a hang.
    static thread_local bool in_worker_loop = false;
    auto workerLoop = [&](HighsInt i) {
      assert(!in_worker_loop);
      in_worker_loop = true;
      HighsNodeQueue::OpenNode node;
      bool counted_idle = false;
      if (i > 0) st.running.fetch_add(1);
      while (!st.stop.load()) {
        if (i == 0) {
          if (st.pause_req.load() > 0 ||
              timer_.read() - last_pause_time >= heartbeat_secs ||
              (!submip && mipdata_->backgroundProbePending())) {
            pauseAndSync();
            if (st.stop.load()) break;
          }
        } else if (st.pausing.load()) {
          park(i);
          continue;
        }
        // Probe slot (HBS_TREE_ASYNC_PROBE_SLOT=1, default off): the last
        // worker yields its core to the background probe while a sweep is
        // running -- it takes no node, counts as idle (its public queue is
        // stolen from), and resumes when the sweep ends.  Keeps k threads
        // busy on k cores instead of k tree workers plus the probe thread.
        if (probe_slot && i == k - 1 &&
            mipdata_->bgprobe_busy_.load(std::memory_order_acquire)) {
          if (!counted_idle) {
            std::lock_guard<std::mutex> lk(st.gmx);
            ++st.idle;
            counted_idle = true;
          }
          std::this_thread::sleep_for(std::chrono::milliseconds(1));
          continue;
        }
        if (takeNode(i, node, counted_idle)) {
          W[i].search_ptr_->installNode(std::move(node));
          plunge(i);
          if (W[i].search_ptr_->checkLocalLimits()) st.stop.store(true);
          continue;
        }
        if (st.stop.load()) break;
        std::this_thread::sleep_for(std::chrono::microseconds(200));
      }
      if (counted_idle) {
        std::lock_guard<std::mutex> lk(st.gmx);
        --st.idle;
      }
      if (i > 0) st.running.fetch_sub(1);
      in_worker_loop = false;
    };

    mip_.setParallelLock(true);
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

    // Final bookkeeping: buffered solutions, leftover nodes back into the
    // global queue (a time limit leaves some), bound and display.
    syncSolutions();
    if (!submip) applyBackgroundProbeResults(*mipdata_, *options_mip_, /*queue_is_complete=*/false);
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
      mipdata_->display_open_nodes_override_ = -1;
    } else if (!limit_stop) {
      for (HighsInt i = 0; i < k; ++i) {
        while (!st.pub[i]->empty()) {
          HighsNodeQueue::OpenNode n(st.pub[i]->popBestNode());
          mipdata_->nodequeue.emplaceNode(std::move(n.domchgstack),
                                          std::move(n.branchings), n.lower_bound,
                                          n.estimate, n.depth);
        }
      }
      mipdata_->display_open_nodes_override_ = -1;
    } else {
      mipdata_->display_open_nodes_override_ =
          mipdata_->nodequeue.numActiveNodes() + open_pub;
    }
    if (tree_infeasible) {
      mipdata_->nodequeue.clear();
      mipdata_->pruned_treeweight = 1.0;
      lb_pub = kHighsInf;
    }
    mipdata_->updateLowerBound(std::min(
        {mipdata_->upper_bound, mipdata_->nodequeue.getBestLowerBound(), lb_pub}));
    mipdata_->checkLimits();
    mipdata_->printDisplayLine();
    if (!submip && highs::bilevel::util::hbs_env_on("HBS_VERBOSE", false))
      std::cout << "[async-tree] workers=" << k << " steals=" << st.steals.load()
                << " pauses=" << st.pauses.load()
                << " armed-at-node=" << async_armed_at_node
                << " (min-open " << async_min_open << ")\n";
  }

  syncSolutions();
  profiling_->stop(kMipClockSearch);
  return false;
}
