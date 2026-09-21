// -----------------------------------------------------------------------------
/// @file
/// @brief  Thread-shared incumbent for the parallel PADM portfolio.
///
/// A single instance is shared across the concurrent PadmHeuristic runs of a
/// portfolio. Each run publishes an improving bilevel-feasible point here, and
/// each run's improvement rounds read the global best so every worker cuts
/// below the portfolio-wide incumbent (not just its own local one).
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_SHARED_INCUMBENT_CCT
#define PADM_HEURISTIC_SHARED_INCUMBENT_CCT 1

#include <atomic>
#include <mutex>

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    /**
     * @brief  Mutex-guarded best incumbent shared across a PADM portfolio.
     *
     * Stores the best (smallest) upper-level objective and the matching 1st/2nd
     * problem solution vectors (needed for box/pattern localization).
     */
        struct SharedIncumbent
    {
      using Real       = double;
      using RealVector = std::vector<Real>;
      std::mutex  mutex_;
      bool        has_ = false;
      Real        best_ub_ = Real(0);
      RealVector solution_1st_;
      RealVector solution_2nd_;

      // Cross-heuristic bus extensions: `epoch_` bumps on every accepted
      // publish so foreign consumers (FJ, ladder-resuming PADM workers) can
      // poll lock-free for "someone improved"; `helpers_` counts live
      // non-PADM producers so waiters know when no more updates can come.
      std::atomic<long> epoch_{0};
      std::atomic<int>  helpers_{0};

      /// Publish an improving point. Returns true if it became the new best.
      bool
      publish(Real ub, const RealVector& sol_1st, const RealVector& sol_2nd)
      {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!has_ || ub < best_ub_)
          {
            has_ = true;
            best_ub_ = ub;
            solution_1st_ = sol_1st;
            solution_2nd_ = sol_2nd;
            epoch_.fetch_add(1, std::memory_order_release);
            return true;
          }
        return false;
      }

      /// Read the current global best UB (only written if a point exists).
      bool
      best(Real& ub)
      {
        std::lock_guard<std::mutex> lock(mutex_);
        if (has_) ub = best_ub_;
        return has_;
      }

      /// Read the current global best UB and its solution vectors.
      bool
      best(Real& ub, RealVector& sol_1st, RealVector& sol_2nd)
      {
        std::lock_guard<std::mutex> lock(mutex_);
        if (has_)
          {
            ub = best_ub_;
            sol_1st = solution_1st_;
            sol_2nd = solution_2nd_;
          }
        return has_;
      }
    };
  } // namespace padm_heuristic
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_SHARED_INCUMBENT_CCT
