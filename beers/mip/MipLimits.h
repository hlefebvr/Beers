/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/MipLimits.h
 * @brief Beers stopping limits of the forked MIP solver data: the tree
 * memory limit and the free-memory floor, with their latches.
 */
#ifndef BEERS_MIP_MIP_LIMITS_H_
#define BEERS_MIP_MIP_LIMITS_H_

#include <atomic>
#include <cstdint>

#include "mip/HighsNodeQueue.h"

class HighsTimer;

namespace beers {
namespace mip {

// The state of the memory stops and their latches.  The latch operations
// are the methods below; HighsMipSolverData::memoryStop raises the stop with
// the status and the warning, and HighsMipSolverData::freeMemoryFloorReached
// and asyncTreeMemoryReached call the methods of the same names with the
// option values.  Held once per HighsMipSolverData.  The latches and the floor
// readings are never reset during a solve; the tree driver attaches and
// detaches the queue tally (async_queue_tally_live_) around each
// asynchronous loop and recounts async_retained_bytes_ at its pauses.
// Members marked mutable are written from the const checks, by the main
// thread and by every worker of the asynchronous tree.
struct MipLimits {
  // The queue tally comes first: the workers write it at every queue change,
  // and the members after it keep it 80 bytes (more than a cache line) away
  // from the shared incumbent cutoffs that follow limits_ in
  // HighsMipSolverData (async_upper_limit_, async_optimality_limit_), which
  // the workers read at every node.
  //
  // The asynchronous tree's worker queues (live and public), which hold its
  // open nodes instead of `nodequeue`: the tree driver attaches them to
  // this tally for the loop's duration, so the tree memory limit sees them
  // while the workers run (asyncTreeMemoryReached, read by
  // HighsSearch::checkLocalLimits) and at every check of memoryStop.
  // async_retained_bytes_: the workers' LP solver state the limit adds,
  // recounted by the main thread at the loop's start and at every pause.
  // async_memory_reached_: a worker saw the estimate reach the limit; the
  // next memoryStop raises the stop even when the frontier the workers
  // dropped at the stop brought the estimate back below it.
  HighsNodeQueue::SharedTally async_queue_tally_;
  bool async_queue_tally_live_ = false;
  std::atomic<int64_t> async_retained_bytes_{0};
  mutable std::atomic<bool> async_memory_reached_{false};
  mutable std::atomic<int64_t> async_memory_reached_bytes_{0};
  // Memory stop (checkLimits): sticky once raised; the live reading is
  // rate-limited to one per memory_check_interval seconds of solve time.
  mutable std::atomic<bool> memory_stop_{false};
  mutable std::atomic<double> memory_next_check_{0.0};
  // The free-memory floor (bilevel_min_free_memory), read by memoryStop and
  // by every worker of the asynchronous tree at each pass of its loop.
  // Lock-free: a reading below the floor latches floor_reached_ with the
  // values the warning prints; the status and the warning are memoryStop's.
  mutable std::atomic<bool> floor_reached_{false};
  mutable std::atomic<double> floor_available_mb_{0.0};
  mutable std::atomic<double> floor_mb_{0.0};
  mutable std::atomic<double> floor_rss_mb_{0.0};

  // The memory stop is raised (sticky).
  bool memoryStopRaised() const {
    return memory_stop_.load(std::memory_order_relaxed);
  }
  // Raises the memory stop; true when this call raised it.
  bool raiseMemoryStop() const { return !memory_stop_.exchange(true); }
  // A worker of the asynchronous tree saw the estimate reach the limit, and
  // the estimate in bytes it saw.
  bool asyncMemoryReached() const {
    return async_memory_reached_.load(std::memory_order_relaxed);
  }
  int64_t asyncMemoryReachedBytes() const {
    return async_memory_reached_bytes_.load(std::memory_order_relaxed);
  }

  // Worker-side half of the tree memory limit `limit` (MB) in the
  // asynchronous tree: the worker queues' estimate plus the LP solver state
  // as of the last pause.  Lock-free (relaxed atomics); latches
  // async_memory_reached_ with the estimate, which makes the main thread's
  // memoryStop see the stop too.
  bool asyncTreeMemoryReached(double limit) const;
  // The free-memory floor min_free_mb (bilevel_min_free_memory; 0 = off,
  // negative = automatic): at most one reading per check interval of the
  // solve time `timer` reads, over all callers; a reading below the floor
  // latches floor_reached_ with the values the warning prints.
  bool freeMemoryFloorReached(double min_free_mb,
                              const HighsTimer& timer) const;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_MIP_LIMITS_H_
