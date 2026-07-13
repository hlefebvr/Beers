// -----------------------------------------------------------------------------
/// @file
/// @brief  Thread-shared incumbent for the parallel PADM portfolio.
///
/// A single instance is shared across the concurrent PADM_Heuristic runs of a
/// portfolio. Each run publishes an improving bilevel-feasible point here, and
/// each run's improvement rounds read the global best so every worker cuts
/// below the portfolio-wide incumbent (not just its own local one).
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_SHARED_INCUMBENT_CCT
#define PADM_HEURISTIC_SHARED_INCUMBENT_CCT 1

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
    template<class Real, class Real_Vector>
    struct Shared_Incumbent
    {
      std::mutex  M_mutex;
      bool        M_has = false;
      Real        M_best_ub = Real(0);
      Real_Vector M_solution_1st;
      Real_Vector M_solution_2nd;

      /// Publish an improving point. Returns true if it became the new best.
      bool
      publish(Real ub, const Real_Vector& sol_1st, const Real_Vector& sol_2nd)
      {
        std::lock_guard<std::mutex> lock(M_mutex);
        if (!M_has || ub < M_best_ub)
          {
            M_has = true;
            M_best_ub = ub;
            M_solution_1st = sol_1st;
            M_solution_2nd = sol_2nd;
            return true;
          }
        return false;
      }

      /// Read the current global best UB (only written if a point exists).
      bool
      best(Real& ub)
      {
        std::lock_guard<std::mutex> lock(M_mutex);
        if (M_has) ub = M_best_ub;
        return M_has;
      }

      /// Read the current global best UB and its solution vectors.
      bool
      best(Real& ub, Real_Vector& sol_1st, Real_Vector& sol_2nd)
      {
        std::lock_guard<std::mutex> lock(M_mutex);
        if (M_has)
          {
            ub = M_best_ub;
            sol_1st = M_solution_1st;
            sol_2nd = M_solution_2nd;
          }
        return M_has;
      }
    };
  } // namespace padm_heuristic
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_SHARED_INCUMBENT_CCT
