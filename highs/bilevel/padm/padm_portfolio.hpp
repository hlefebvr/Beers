// -----------------------------------------------------------------------------
/// @file
/// @brief  Parallel PADM portfolio: run several diversified PADM_Heuristic
///         instances concurrently, sharing one global incumbent.
///
/// Each worker owns a distinct Problem (the models carry mutable per-solve
/// state, so they must not be shared) and a distinct config/seed. Improving
/// points are published to a shared incumbent, and every worker's improvement
/// rounds cut against the global best (see PADM_Heuristic hooks). Workers run
/// quiet; the caller reports the winning point.
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_PADM_PORTFOLIO_CCT
#define PADM_HEURISTIC_PADM_PORTFOLIO_CCT 1

#include <functional>
#include <thread>
#include <vector>

#include <bilevel/padm/padm_heuristic.hpp>
#include <bilevel/padm/shared_incumbent.hpp>

namespace bilevel_solver
{
  namespace padm_heuristic
  {
    template<class Policy>
    class PADM_Portfolio
    {
    public:
      using Heur        = PADM_Heuristic<Policy>;
      using Problem     = typename Heur::Problem;
      using Options     = typename Heur::Options;
      using Visitor     = typename Heur::Visitor;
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
      static void
      run(std::vector<Entry>& entries, Incumbent& shared)
      {
        std::vector<std::thread> threads;
        threads.reserve(entries.size());
        for (std::size_t i = 0; i < entries.size(); ++i)
          threads.emplace_back([&entries, &shared, i]() {
            Entry& e = entries[i];
            if (e.problem == nullptr) return;
            try
              {
                Heur h(*e.problem);
                h.set_shared_incumbent(&shared);
                h.set_quiet(true);
                if (e.seed) e.seed(h);
                Visitor visitor;
                h.solve(e.options, visitor);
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
} // namespace bilevel_solver

#endif // PADM_HEURISTIC_PADM_PORTFOLIO_CCT
