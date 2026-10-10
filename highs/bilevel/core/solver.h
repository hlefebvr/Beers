// -----------------------------------------------------------------------------
/// @file
/// @brief  LP-LP bilevel solver using HiGHS native complementarity branching.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_SOLVER_H
#define HIGHS_BILEVEL_SOLVER_H 1

#include <algorithm>
#include <chrono>
#include <limits>
#include <iomanip>
#include <vector>
#if defined(_WIN32)
#include <stdlib.h>   // _environ, for the env-knob report in solve()
#elif defined(__APPLE__)
#include <crt_externs.h>  // _NSGetEnviron(); macOS headers never declare environ
#else
#include <unistd.h>   // environ, for the env-knob report in solve()
#endif

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/core/status_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/core/bilevel_heuristic.h>
#include <bilevel/core/kkt_reformulation.h>
#include <bilevel/core/options.hpp>
#include <bilevel/core/packing_price_search.h>

namespace highs::bilevel
{
  namespace core
  {
    /**
     * @class HiGHSBilevelSolver
     * @brief Automatically selects certified packing-price search or the
     *        general HiGHS complementarity backend.
     *
     * Lower-level presolve
     * --------------------
     * Before the KKT reformulation is built, a follower-only presolve
     * (LLPresolve, highs/bilevel/core/ll_presolve.hpp) applies C1.a duality
     * fixing, C1.b interval-FBBT dead/forced rows + bound releases, C1.c
     * elastic-chain lambda pins.  (C3, the lambda-ub FBBT on the dual
     * columns, runs in HPresolve's complementarity tighten.)
     *
     * REGIME RULE: every certificate uses only follower rows + variable
     * boxes (leader integrality relaxed) -- leader ROWS are never imported
     * into a follower deduction (Kleinert/Manns/Schmidt/Weninger, EJCO
     * 2021, Fig. 1 catch).  Reductions are applied by bound pinning and
     * pair-registration skipping only; InstanceData is never structurally
     * shrunk, so no bilevel postsolve exists or is needed.
     * (full spec, env gates + rationale: docs/ll_presolve_spec.md)
     */
    class HiGHSBilevelSolver
    {
    public:
      using Problem = KktReformulation;
      using Options = core::Options;

      using Real    = typename Problem::Real;
      using Index   = typename Problem::Index;
      using Count   = typename Problem::Count;

      using TimePoint = std::chrono::time_point<std::chrono::steady_clock>;

      explicit HiGHSBilevelSolver(Problem& problem)
        : problem_(problem)
        , status_(StatusCode::INPROGRESS)
        , incumbent_(std::numeric_limits<Real>::infinity())
        , best_bound_(-std::numeric_limits<Real>::infinity())
        , nodes_explored_(0)
      {}

      HiGHSBilevelSolver() = delete;
      HiGHSBilevelSolver(const HiGHSBilevelSolver&) = delete;

      void
      solve(const Options& options);

      // Register a user-defined bilevel heuristic (bilevel_heuristic.h).
      // Call BEFORE solve(); heuristics run in registration order within a
      // call point / root slot.  The solver shares ownership for the solve,
      // so the caller may keep its handle to read the heuristic's own state
      // afterwards.  Throws std::invalid_argument on a null pointer.
      void
      add_heuristic(std::shared_ptr<BilevelHeuristic> heuristic)
      {
        problem_.add_user_heuristic(std::move(heuristic));
      }

      // Outcome of the last solve(). Each backend sets this on every
      // returning path; numerical and time stops retain their bounds. After
      // solve() returns it is never INPROGRESS.  The app maps it to the
      // process exit status; a benchmark harness must be able to tell
      // "proven optimal" from "hit the wall" from "numerical trouble".
      StatusCode status() const { return status_; }
      Real       incumbent() const { return incumbent_; }
      Real       best_bound() const { return best_bound_; }
      Count      nodes_explored() const { return nodes_explored_; }
      // Non-null only when the last solve actually used resource-price
      // search. Retains witnesses and bounds even after timeout/numerical
      // failure. x is in original leader order, y in follower order.
      const packing_price::Result* packing_price_result() const
      { return packing_price_used_ ? &packing_price_result_ : nullptr; }

    private:

      // ------------------------------------------------------------------
      // Everything before HiGHS starts its MIP clock.  Private on purpose:
      // see the definition for why there is no public two-phase API.
      // Returns the preparation total that run_native_bnb reports.
      Real
      prepare(const Options& options);

      // prepare() phases, in call order.  Purely mechanical split of the
      // former monolithic body; each phase closes with a stamp_phase call
      // naming the prep-timing sub-line it accounts for.
      // ------------------------------------------------------------------

      void
      stamp_phase(std::vector<std::pair<std::string, Real>>& prep_phases,
                  const char* label);

      // Phase 1: KKT build + presolve/structure reports + Slater bounds.
      void
      build_reformulation(const Options& options,
                  std::vector<std::pair<std::string, Real>>& prep_phases);

      // Phase 2: -R / lazy-SD / SD-exact cut configuration + strategy-value
      // root cuts.
      void
      add_root_cuts(const Options& options,
                     std::vector<std::pair<std::string, Real>>& prep_phases);

      // Phase 3: root-heuristic (PADM / greedy / rounding) wiring.
      void
      setup_heuristics(const Options& options,
                       std::vector<std::pair<std::string, Real>>& prep_phases);

    public:

      static std::string exit_msg(StatusCode code);

      static std::string version()    { return "(version 1.0)"; }
      static std::string copyright()  { return "(c) Thomas Kleinert"; }

      static std::string algorithm_info();

      // ------------------------------------------------------------------
      // Grouped run-configuration banner (Model / Search / Cuts / Heuristics
      // / Overrides). Static and problem-free on purpose: the app prints it
      // BEFORE the instance load, so a multi-minute MPS/aux parse on a large
      // instance is not indistinguishable from a hang (no output at all
      // until SIGKILL). Everything below it in the log (structure report,
      // presolve, tree, solving report) comes from HiGHS internals.
      // ------------------------------------------------------------------
      static void
      print_config_banner(const Options& options, RelaxationMode relaxation);

    private:

      // ------------------------------------------------------------------
      // Native HiGHS MIP B&B (complementarity branching inside HiGHS)
      // ------------------------------------------------------------------

      void
      run_native_bnb(const Options& options, Real prep_total);

      // Called on the unpresolved instance, before prepare(). Returns true
      // only after the packing backend has run; refusals continue with KKT.
      bool
      try_packing_price_search(const Options& options);

      void
      report_packing_price(const Options& options) const;

      // ---- Data ----
      Problem&      problem_;
      StatusCode   status_;
      Real          incumbent_;
      Real          best_bound_;
      Count         nodes_explored_;
      bool          packing_price_used_ = false;
      packing_price::Result packing_price_result_;

      TimePoint    time_start_;
      TimePoint    phase_start_;  //< rolling start of the current prep phase
      Real          kkt_build_secs_ = Real(0);  //< the "reformulation" phase

    }; // class HiGHSBilevelSolver

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_SOLVER_H
