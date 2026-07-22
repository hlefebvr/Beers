// -----------------------------------------------------------------------------
/// @file
/// @brief  LP-LP bilevel solver using HiGHS native complementarity branching.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_SOLVER_CCT
#define HIGHS_BILEVEL_SOLVER_CCT 1

#include <algorithm>
#include <chrono>
#include <limits>
#if defined(_WIN32)
#include <stdlib.h>   // _environ, for the env-knob report in solve()
#else
#include <unistd.h>   // environ, for the env-knob report in solve()
#endif

#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/core/status_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/core/kkt_reformulation.hpp>
#include <bilevel/core/options.hpp>
#include <bilevel/core/default_visitor.hpp>

namespace highs::bilevel
{
  namespace core
  {
    /**
     * @class HiGHSBilevelSolver
     * @brief Delegates complementarity B&B entirely to HiGHS's MIP engine.
     */
    class HiGHSBilevelSolver
    {
    public:
      using Problem = KktReformulation;
      using Options = core::Options<double, int>;
      using Visitor = DefaultVisitor;

      using Real    = typename Problem::Real;
      using Index   = typename Problem::Index;
      using Count   = typename Problem::Count;

      using RealVector  = typename Problem::RealVector;
      using IndexVector = typename Problem::IndexVector;

      using TimePoint    = std::chrono::time_point<std::chrono::system_clock>;
      using TimeDuration = std::chrono::duration<Real>;

      explicit HiGHSBilevelSolver(Problem& problem)
        : problem_(problem)
        , status_(StatusCode::INPROGRESS)
        , incumbent_(std::numeric_limits<Real>::infinity())
        , best_bound_(-std::numeric_limits<Real>::infinity())
        , nodes_explored_(0)
        , solution_time_(0.0)
        , total_time_(0.0)
      {}

      HiGHSBilevelSolver() = delete;
      HiGHSBilevelSolver(const HiGHSBilevelSolver&) = delete;

      void
      solve(const Options& options, Visitor& visitor)
      {
        time_start_ = std::chrono::system_clock::now();

        // Report the full configuration before solving so every log is
        // self-contained for later re-evaluation.
        {
          const char sep = ' ';
          const int  w   = 30;
          std::cout << std::left << std::setw(w) << std::setfill(sep)
                    << "Relaxation:"
                    << (problem_.relaxation_mode() == RelaxationMode::LP_LP
                          ? "lp-lp" : "mip-lp")
                    << "\n";
          options.print_options();
          // Experiment env knobs (HBS_*/HIGHS_*/PADM_*): scan the process
          // environment instead of keeping a hand-maintained name list, so
          // knobs added later are reported automatically.  Anything not
          // listed here runs at its compiled-in default.
          int nknobs = 0;
#if defined(_WIN32)
          for (char** e = _environ; e != nullptr && *e != nullptr; ++e)
#else
          for (char** e = environ; e != nullptr && *e != nullptr; ++e)
#endif
            {
              const std::string kv(*e);
              if (kv.rfind("HBS_", 0) == 0 || kv.rfind("HIGHS_", 0) == 0 ||
                  kv.rfind("PADM_", 0) == 0)
                {
                  if (nknobs++ == 0)
                    std::cout << "Env knobs set (rest at defaults):\n";
                  std::cout << "  " << kv << "\n";
                }
            }
          if (nknobs == 0)
            std::cout << std::setw(w) << std::setfill(sep)
                      << "Env knobs set:" << "none (all defaults)\n";
        }

        visitor.initialization_start(*this);

        // Build the LP model: HPR + dual lower level
        problem_.build_model();
        // Register complementarity conditions (column- and row-based) with
        // HiGHS for native complementarity branching.
        problem_.add_complementarity_slacks();

        // Configure HiGHS for LP solving (must happen before any optimization,
        // including VI separation solves, so the global thread scheduler is
        // initialized with the correct thread count).
        problem_.configure(options.threads(), options.verbose());

        // Pre-solve structure info: leader<->follower coupling stats +
        // implied-binary interdiction detector (lives on the instance data).
        problem_.instance_data().report_structure();

        // Slater-type dual bounds (HBS_SLATER=1 report only, =apply
        // tightens the dual column upper bounds, =row additionally adds the
        // aggregate certificate row for node-local propagation tightening).
        // Must run after configure() so the aux LP solves use the
        // initialized thread scheduler.
        if (const char* sl = std::getenv("HBS_SLATER"))
          {
            const std::string s(sl);
            problem_.compute_slater_dual_bounds(s == "apply" || s == "row",
                                                 s == "row",
                                                 options.threads());
          }

        // Optionally strengthen the LP relaxation with a linearized SD cut
        // and initial McCormick overestimators
        if (options.add_initial_vis())
          {
            problem_.add_linearized_sd();
            problem_.setup_separation_model();
            Count foes = problem_.add_initial_first_overestimators(
              options.initial_lambda_bounds(), options.threads());
            std::cout << "\nAdded " << foes
                      << " initial first overestimators.\n";
            Count soes = 0;
            if (!options.initial_lambda_bounds() && !options.first_mccormick_only())
              {
                soes = problem_.add_initial_second_overestimators();
                std::cout << "Added " << soes
                          << " initial second overestimators.\n";
              }
            std::cout << "\n";
          }
        // Auto-SD probe (HBS_AUTO_R, OPT-IN / default 0; 1 = seed the
        // projected z-free SD cut, 2 = full static -R block, 3 = lazy
        // scaffold — lin_sd + z + product links, McCormick facets separated
        // on demand with live bounds): on a plain-LP side copy, measure the
        // SD root lift; if it crosses
        // HBS_AUTO_R_LIFT (0.75, relative to |root bound|), apply the SD
        // machinery and enable root intersection-cut separation.  Probe
        // side-LPs are time-capped (2% of TL, >= 2s): a capped probe
        // declines to fire.
        //
        // DEFAULT OFF by measurement (2026-07-05 A/B, interdiction+mixed,
        // TL 30, both arms with strategy-value root cuts): mode 1 lost
        // (105 vs 107 solved, +51% time); mode 2 with the 0.75 gate tied on
        // solved (107=107) but +53% time with 4 losses / 1 win -- it fires
        // reliably only on the general20-30-10-* subfamily and the probe
        // overhead plus mis-fires on xuLarge sink the aggregate.  The
        // machinery stays as an opt-in knob (and the seeded-cuts channel
        // is infrastructure for dynamic re-emission); the standing verdict
        // is that SD cuts do not pay as an automatic default in HBS.
        // Explicit -R keeps its classic behavior and skips the probe.
        // Lazy SD is ON BY DEFAULT (user decision 2026-07-16, ahead of the
        // full-collection sweep): the mapped template + gap-triggered
        // refinement + dry-out combination is transformative on
        // SD-bound-critical families (clique: unsolvable -> node-0
        // seconds), at-or-near default elsewhere, with the known worst
        // case capped by the dry-out (xuLarge +26%, sweep to tune).
        // HBS_LAZY_SD=0 opts out; =2/3/5 select the A/B variants.
        else if (const int lz_mode =
                     [] {
                       const char* lz = std::getenv("HBS_LAZY_SD");
                       return lz ? std::atoi(lz) : 1;  // default ON
                     }();
                 lz_mode != 0)
          {
            // Lazy-SD variants (measured 2026-07-15 per family).  The
            // DEFAULT (=1, =4, any other nonzero) is the mapped template:
            // the original column-list template is pushed through the
            // affine postsolve map after every presolve round -- in-tree
            // separation with presolve ON, no carrier rows, no fill-in;
            // at-or-near best-known on every measured family.  A/B modes:
            //  =2 root-Kelley: SD cuts derived pre-presolve as model rows,
            //     presolve ON, no in-tree re-derivation.
            //  =3 row-carried template: protected free carrier rows (cause
            //     presolve fill-in, xuLarge 2.7x -- superseded by mapped).
            //  =5 legacy column-list template, presolve+restarts OFF.
            // NOTE a root gate ("skip SD if root-slack") was considered and
            // REJECTED: hp1/K5030 are root-slack under presolve yet won via
            // 30/37 in-tree node cuts; if slack-instance overhead ever
            // matters, add a dry-out counter (stop separating after N calls
            // with the TRUE bilinear gap non-violated), not a root gate.
            if (lz_mode == 2)
              problem_.add_root_sd_cuts_kelley();
            else
              problem_.setup_lazy_sd_projected(lz_mode == 3 ? 3
                                               : lz_mode == 5 ? 1
                                                              : 4);
            // Root intersection cuts synergize with SD in principle, but
            // they also fill the pool and dominate the runtime on this
            // family -- keep them OFF by default so the SD separator is
            // measured in isolation; HBS_LAZY_SD_ROOTCUTS=1 re-enables.
            const char* rc = std::getenv("HBS_LAZY_SD_ROOTCUTS");
            auto_root_cuts_ = rc && std::atoi(rc) != 0;
          }
        else
          {
            const char* ar = std::getenv("HBS_AUTO_R");
            const int mode = ar ? std::atoi(ar) : 0;
            if (mode > 0)
              {
                const char* lf = std::getenv("HBS_AUTO_R_LIFT");
                const Real lift = lf ? (Real)std::atof(lf) : Real(0.75);
                const Real cap =
                  std::max(Real(2.0), Real(0.02) * options.time_limit());
                auto_root_cuts_ =
                  problem_.auto_sd_probe_and_seed(options.threads(), lift,
                                                   mode, cap);
              }
          }

        // Family-structural strategy-value root cuts (tree/forest
        // consensus interdiction, the bound-tied-at-0 family): strict
        // structural detection, then a Kelley closure of linear minorants
        // of the follower value function -- valid at every bilevel-feasible
        // point.  No-op on non-matching instances.  HBS_STRATCUTS=0
        // disables.
        {
          const char* sc = std::getenv("HBS_STRATCUTS");
          if (!sc || std::atoi(sc) != 0)
            strategy_root_cuts_ =
              problem_.add_strategy_value_root_cuts(options.time_limit(),
                                                     options.threads());
        }

        // Root heuristics (PADM, greedy, LP-point rounding): run after
        // root-node evaluation via the HiGHS user-solution callback,
        // warm-started from the root LP point; the manager injects the best
        // candidate as a first incumbent for the B&B.
        {
          typename Problem::PadmRootOptions padm_opts;
          padm_opts.mode            = options.padm_mode();
          padm_opts.initial_penalty = options.padm_penalty();
          padm_opts.time_limit      = options.padm_time_limit();
          padm_opts.max_iteration   = options.padm_max_iteration();
          padm_opts.bnb_time_limit  = options.time_limit();
          padm_opts.threads         = options.threads();
          padm_opts.verbose         = options.verbose();
          padm_opts.ipm_init        = options.padm_ipm_init();
          padm_opts.seed_primal     = options.padm_seed_primal();
          padm_opts.local_improve   = options.padm_local_improve();
          padm_opts.node_freq       = options.padm_node_freq();
          padm_opts.node_min_depth  = options.padm_node_min_depth();
          padm_opts.node_pattern    = options.padm_node_pattern();
          problem_.setup_root_heuristics(padm_opts);
        }

        visitor.initialization_end(*this);

        run_native_bnb(options);

        time_end_    = std::chrono::system_clock::now();
        total_time_  = time_end_ - time_start_;
        solution_time_ = total_time_;

        visitor.optimization_end(*this);
      }

      // ---- Accessors for visitor ----

      StatusCode status_code()         const { return status_; }
      Real        incumbent()           const { return incumbent_; }
      Real        best_bound()          const { return best_bound_; }
      Count       nodes_explored()      const { return nodes_explored_; }
      Count       strategy_root_cuts()  const { return strategy_root_cuts_; }
      TimeDuration total_time()        const { return total_time_; }
      TimeDuration solution_time()     const { return solution_time_; }
      const RealVector& solution()     const { return best_solution_; }
      Problem& problem()                      { return problem_; }
      const Problem& problem()          const { return problem_; }

      static std::string exit_msg(StatusCode code)
      {
        switch (code)
          {
          case StatusCode::OPTIMAL:     return "Optimal";
          case StatusCode::SUBOPTIMAL:  return "Suboptimal";
          case StatusCode::INFEASIBLE:  return "Infeasible";
          case StatusCode::TIME_LIMIT:  return "Time limit reached";
          case StatusCode::NUMERIC:     return "Numerical trouble";
          default:                       return "Unknown";
          }
      }

      static std::string version()    { return "(version 1.0)"; }
      static std::string copyright()  { return "(c) Thomas Kleinert"; }

      std::string algorithm_info() const
      {
        return "HiGHS Bilevel Solver " + version()
          + " using " + problem_.version() + ".";
      }

    private:

      // ------------------------------------------------------------------
      // Native HiGHS MIP B&B (complementarity branching inside HiGHS)
      // ------------------------------------------------------------------

      void
      run_native_bnb(const Options& options)
      {
        const Real inf = std::numeric_limits<Real>::infinity();

        MIPSolverExitCode rc = problem_.run_mip(options.time_limit(),
                                                       options.branching_rule(),
                                                       options.complementarity_root_cuts()
                                                         || auto_root_cuts_,
                                                       options.complementarity_node_cuts(),
                                                       options.complementarity_cuts());

        switch (rc)
          {
          case MIPSolverExitCode::OPTIMAL:
            status_        = StatusCode::OPTIMAL;
            incumbent_     = problem_.mip_obj_val();
            best_bound_    = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            best_solution_ = problem_.mip_solution();
            break;
          case MIPSolverExitCode::INFEASIBLE:
          case MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED:
            status_     = StatusCode::INFEASIBLE;
            incumbent_  = inf;
            best_bound_ = inf;
            break;
          case MIPSolverExitCode::TIME_LIMIT:
            status_     = StatusCode::TIME_LIMIT;
            incumbent_  = problem_.mip_obj_val();
            best_bound_ = problem_.mip_dual_bound();
            nodes_explored_ = Count(problem_.mip_node_count());
            if (incumbent_ < inf)
              best_solution_ = problem_.mip_solution();
            break;
          default:
            status_ = StatusCode::NUMERIC;
            incumbent_  = inf;
            best_bound_ = -inf;
            break;
          }
      }

      // ---- Data ----
      Problem&      problem_;
      StatusCode   status_;
      // Auto-SD probe fired: force root intersection-cut separation on.
      bool          auto_root_cuts_ = false;
      // Strategy-value root cuts added to the model before the B&B
      // (bilevel-side; not part of the MIP separator statistics).
      Count         strategy_root_cuts_ = 0;
      Real          incumbent_;
      Real          best_bound_;
      Count         nodes_explored_;
      RealVector   best_solution_;

      TimePoint    time_start_;
      TimePoint    time_end_;
      TimeDuration total_time_;
      TimeDuration solution_time_;

    }; // class HiGHSBilevelSolver

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_SOLVER_CCT
