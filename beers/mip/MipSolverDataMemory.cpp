/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the memory stops (the
// tree memory limit and the free-memory floor), and the latches of
// beers::mip::MipLimits they use.  The forked
// beers/forked/mip/HighsMipSolverData.cpp keeps the upstream members.
#include <algorithm>
#include <atomic>
#include <cstdint>

#include "beers/util/MemoryProbe.h"
#include "mip/HighsMipSolverData.h"

bool HighsMipSolverData::memoryStop() const {
  const HighsOptions& options = *mipsolver.options_mip_;
  if (limits_.memoryStopRaised()) return true;

  // (1) Explicit cap on the open-node storage estimate.  Depends only on the
  // queue contents, so it is deterministic.  Plus the solver
  // state the workers' LP LPs retain for the tree (the node-LP
  // engine's checkpoint cache and kept parent states, each shared factor
  // epoch / LP table once; Highs::simplexRetainedBytes, 0 for plain
  // MIP and with bilevel_simplex_solver=highs), recounted at deterministic points.
  // The asynchronous tree's worker queues count too (async_queue_tally_,
  // zero outside that loop); a stop a worker saw (asyncTreeMemoryReached)
  // holds even if the estimate is back below the limit here.
  if (options.bilevel_max_tree_memory < kHighsInf) {
    double retained = 0;
    for (const HighsMipWorker& w : workers) retained += double(w.getLpRelaxation().retainedBytes());
    double est_mb =
        (nodequeue.estimatedBytes() +
         double(limits_.async_queue_tally_.estimatedBytes.load(std::memory_order_relaxed)) +
         retained) /
        1048576.0;
    const bool reached = limits_.asyncMemoryReached();
    if (reached)
      est_mb = std::max(est_mb,
                        double(limits_.asyncMemoryReachedBytes()) / 1048576.0);
    if (reached || est_mb >= options.bilevel_max_tree_memory) {
      if (limits_.raiseMemoryStop() &&
          mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
        highsLogUser(options.log_options, HighsLogType::kWarning,
                     "Open-node storage estimate %g MB (of it LP solver "
                     "state %g MB) reached bilevel_max_tree_memory = %g MB: "
                     "stopping\n",
                     est_mb, retained / 1048576.0, options.bilevel_max_tree_memory);
        mipsolver.modelstatus_ = HighsModelStatus::kMemoryStop;
      }
      return true;
    }
  }

  // (2) Live check of the free-memory floor.
  if (!freeMemoryFloorReached()) return false;
  if (limits_.raiseMemoryStop() &&
      mipsolver.modelstatus_ == HighsModelStatus::kNotset) {
    highsLogUser(options.log_options, HighsLogType::kWarning,
                 "Available memory %.0f MB is below the floor of %.0f MB "
                 "(this process holds %.0f MB): stopping\n",
                 limits_.floor_available_mb_.load(std::memory_order_relaxed),
                 limits_.floor_mb_.load(std::memory_order_relaxed),
                 limits_.floor_rss_mb_.load(std::memory_order_relaxed));
    mipsolver.modelstatus_ = HighsModelStatus::kMemoryStop;
  }
  return true;
}

// Stop before the system runs out, but only when this process holds a
// sizeable share, so the process that grew is the one that stops and not a
// small neighbour that happened to poll first.  The stop depends on what else
// runs on the machine (not deterministic).  One reading per
// kCheckIntervalSeconds of solve time over all callers (the compare-exchange
// picks the one that reads); a call between readings costs a clock read.
bool HighsMipSolverData::freeMemoryFloorReached() const {
  return limits_.freeMemoryFloorReached(
      mipsolver.options_mip_->bilevel_min_free_memory, mipsolver.timer_);
}

bool beers::mip::MipLimits::freeMemoryFloorReached(
    double min_free_mb, const HighsTimer& timer) const {
  if (floor_reached_.load(std::memory_order_acquire)) return true;
  if (min_free_mb == 0.0) return false;
  constexpr double kCheckIntervalSeconds = 0.25;
  constexpr double kMinOwnRssMb = 1024.0;
  const double now = timer.read();
  double next = memory_next_check_.load(std::memory_order_relaxed);
  if (now < next ||
      !memory_next_check_.compare_exchange_strong(
          next, now + kCheckIntervalSeconds, std::memory_order_relaxed))
    return false;
  const beers::memory_probe::Reading r = beers::memory_probe::read();
  if (!r.valid) return false;
  const double floor_mb = min_free_mb >= 0.0
                              ? min_free_mb
                              : std::max(2048.0, 0.03 * r.total_mb);
  if (r.available_mb >= floor_mb || r.rss_mb < kMinOwnRssMb) return false;
  floor_available_mb_.store(r.available_mb, std::memory_order_relaxed);
  floor_mb_.store(floor_mb, std::memory_order_relaxed);
  floor_rss_mb_.store(r.rss_mb, std::memory_order_relaxed);
  floor_reached_.store(true, std::memory_order_release);
  return true;
}

// The status and the warning of the tree memory limit are left to the main
// thread's memoryStop.
bool HighsMipSolverData::asyncTreeMemoryReached() const {
  return limits_.asyncTreeMemoryReached(
      mipsolver.options_mip_->bilevel_max_tree_memory);
}

bool beers::mip::MipLimits::asyncTreeMemoryReached(double limit) const {
  if (!async_queue_tally_live_) return false;
  if (async_memory_reached_.load(std::memory_order_relaxed)) return true;
  if (!(limit < kHighsInf)) return false;
  const int64_t bytes =
      async_queue_tally_.estimatedBytes.load(std::memory_order_relaxed) +
      async_retained_bytes_.load(std::memory_order_relaxed);
  if (double(bytes) / 1048576.0 < limit) return false;
  async_memory_reached_bytes_.store(bytes, std::memory_order_relaxed);
  async_memory_reached_.store(true, std::memory_order_relaxed);
  return true;
}
