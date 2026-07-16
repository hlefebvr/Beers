// -----------------------------------------------------------------------------
/// @file
/// @brief  Parallel PADM portfolio: run several diversified PadmHeuristic
///         instances concurrently, sharing one global incumbent.
///
/// Each worker owns a distinct Problem (the models carry mutable per-solve
/// state, so they must not be shared) and a distinct config/seed. Improving
/// points are published to a shared incumbent, and every worker's improvement
/// rounds cut against the global best (see PadmHeuristic hooks). Workers run
/// quiet; the caller reports the winning point.
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_PADM_PORTFOLIO_CCT
#define PADM_HEURISTIC_PADM_PORTFOLIO_CCT 1

#include <chrono>
#include <cmath>
#include <functional>
#include <thread>
#include <vector>

#include <bilevel/padm/padm_heuristic.hpp>
#include <bilevel/padm/shared_incumbent.hpp>

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    class PadmPortfolio
    {
    public:
      using Heur        = PadmHeuristic;
      using Problem     = typename Heur::Problem;
      using Options     = typename Heur::Options;
      using Real        = typename Heur::Real;
      using Real_Vector = typename Heur::Real_Vector;
      using Incumbent   = Shared_Incumbent<Real, Real_Vector>;

      /// One portfolio worker: a distinct problem, its options, and a seed
      /// action (a warmstart_1st/2nd call) applied before solve.
      struct Entry
      {
        Problem*                   problem = nullptr;
        Options                    options;
        std::function<void(Heur&)> seed;
      };

      /// Run all entries concurrently, sharing @p shared. Joins before return.
      /// A worker that throws contributes nothing (its exception is swallowed);
      /// the process is not torn down.
      ///
      /// ladder_secs > 0 enables the resume ladder: after its own solve, a
      /// worker keeps polling the shared incumbent's epoch while foreign
      /// helpers (shared.helpers_ > 0) are still producing and the ladder
      /// deadline has not passed.  When someone publishes a point strictly
      /// below the worker's own best, the worker resumes on its persistent
      /// problem (warm bases) -- rung A re-seeds its OWN last point so the
      /// improvement round merely cuts against the tighter global best;
      /// if an A-resume came back empty, rung B re-seeds the BUS point to
      /// explore the foreign basin.  A worker whose eps-optimality
      /// certificate already covers the bus value stops for good.
      static void
      run(std::vector<Entry>& entries, Incumbent& shared,
          double ladder_secs = 0)
      {
        const auto ladder_end = std::chrono::steady_clock::now()
          + std::chrono::duration<double>(ladder_secs);
        std::vector<std::thread> threads;
        threads.reserve(entries.size());
        for (std::size_t i = 0; i < entries.size(); ++i)
          threads.emplace_back([&entries, &shared, i, ladder_secs,
                                ladder_end]() {
            Entry& e = entries[i];
            if (e.problem == nullptr) return;
            try
              {
                Heur h(*e.problem);
                h.set_shared_incumbent(&shared);
                h.set_quiet(true);
                if (e.seed) e.seed(h);
                h.solve(e.options);

                if (ladder_secs <= 0) return;
                Real own_best = h.best_upper_bound();
                Real proven_lb = h.has_lower_bound()
                  ? h.lower_bound() : Real(-1e300);
                Real_Vector own_point = h.primal_solution();
                long seen = shared.epoch_.load(std::memory_order_acquire);
                int  rung = 0;
                while (shared.helpers_.load(std::memory_order_acquire) > 0
                       && std::chrono::steady_clock::now() < ladder_end)
                  {
                    if (shared.epoch_.load(std::memory_order_acquire)
                        == seen)
                      {
                        std::this_thread::sleep_for(
                          std::chrono::milliseconds(10));
                        continue;
                      }
                    seen = shared.epoch_.load(std::memory_order_acquire);
                    Real g_ub;
                    Real_Vector g1, g2;
                    if (!shared.best(g_ub, g1, g2))
                      continue;
                    const Real tol = Real(1e-6)
                      * std::max(Real(1), std::fabs(g_ub));
                    if (!(g_ub < own_best - tol))
                      continue;          // nothing new for this worker
                    own_best = g_ub;     // don't re-fire on the same value
                    if (g_ub <= proven_lb + tol)
                      break;             // eps-certificate: nothing below
                    const double left = std::chrono::duration<double>(
                      ladder_end - std::chrono::steady_clock::now()).count();
                    if (left <= 0.05)
                      break;
                    Options o = e.options;
                    o.time_limit(int(std::ceil(left)));
                    Heur h2(*e.problem);
                    h2.set_shared_incumbent(&shared);
                    h2.set_quiet(true);
                    if (rung == 0 && !own_point.empty())
                      h2.warmstart_1st(own_point);   // A: continue in place
                    else if (!g1.empty())
                      h2.warmstart_1st(g1);          // B: enter the bus basin
                    h2.solve(o);
                    const bool improved =
                      h2.best_upper_bound() < own_best - tol;
                    if (improved)
                      {
                        own_best = h2.best_upper_bound();
                        own_point = h2.primal_solution();
                        rung = 0;
                      }
                    else
                      rung = 1;          // escalate next time
                    if (h2.has_lower_bound())
                      proven_lb = std::max(proven_lb, h2.lower_bound());
                    seen = shared.epoch_.load(std::memory_order_acquire);
                  }
              }
            catch (...)
              {
                // a failed worker simply publishes nothing
              }
          });
        for (auto& t : threads) t.join();
      }
    };
  } // namespace padm_heuristic
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_PADM_PORTFOLIO_CCT
