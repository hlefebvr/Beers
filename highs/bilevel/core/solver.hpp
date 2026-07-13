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

#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/core/status_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/core/mps_aux_problem.hpp>
#include <bilevel/core/options.hpp>
#include <bilevel/core/default_visitor.hpp>

namespace highs::bilevel
{
  namespace highs_bilevel
  {
    /**
     * @class HiGHS_Bilevel_Solver
     * @brief Delegates complementarity B&B entirely to HiGHS's MIP engine.
     */
    class HiGHS_Bilevel_Solver
    {
    public:
      using Problem = MPS_AUX_Problem;
      using Options = highs_bilevel::Options<double, int>;
      using Visitor = Default_Visitor;

      using Real    = typename Problem::Real;
      using Index   = typename Problem::Index;
      using Count   = typename Problem::Count;

      using Real_Vector  = typename Problem::Real_Vector;
      using Index_Vector = typename Problem::Index_Vector;

      using Time_Point    = std::chrono::time_point<std::chrono::system_clock>;
      using Time_Duration = std::chrono::duration<Real>;

      explicit HiGHS_Bilevel_Solver(Problem& problem)
        : M_problem(problem)
        , M_status(Status_Code::INPROGRESS)
        , M_incumbent(std::numeric_limits<Real>::infinity())
        , M_best_bound(-std::numeric_limits<Real>::infinity())
        , M_nodes_explored(0)
        , M_solution_time(0.0)
        , M_total_time(0.0)
      {}

      HiGHS_Bilevel_Solver() = delete;
      HiGHS_Bilevel_Solver(const HiGHS_Bilevel_Solver&) = delete;

      void
      solve(const Options& options, Visitor& visitor)
      {
        M_time_start = std::chrono::system_clock::now();

        visitor.initialization_start(*this);

        // Build the LP model: HPR + dual lower level
        M_problem.build_model();
        // Register complementarity conditions (column- and row-based) with
        // HiGHS for native complementarity branching.
        M_problem.add_complementarity_slacks();

        // Configure HiGHS for LP solving (must happen before any optimization,
        // including VI separation solves, so the global thread scheduler is
        // initialized with the correct thread count).
        M_problem.configure(options.threads(), options.verbose());

        // Slater-type dual bounds (HBS_SLATER=1 report only, =apply
        // tightens the dual column upper bounds, =row additionally adds the
        // aggregate certificate row for node-local propagation tightening).
        // Must run after configure() so the aux LP solves use the
        // initialized thread scheduler.
        if (const char* sl = std::getenv("HBS_SLATER"))
          {
            const std::string s(sl);
            M_problem.compute_slater_dual_bounds(s == "apply" || s == "row",
                                                 s == "row",
                                                 options.threads());
          }

        // Optionally strengthen the LP relaxation with a linearized SD cut
        // and initial McCormick overestimators
        if (options.add_initial_vis())
          {
            M_problem.add_linearized_sd();
            M_problem.setup_separation_model();
            Count foes = M_problem.add_initial_first_overestimators(
              options.initial_lambda_bounds());
            std::cout << "\nAdded " << foes
                      << " initial first overestimators.\n";
            Count soes = 0;
            if (!options.initial_lambda_bounds() && !options.first_mccormick_only())
              {
                soes = M_problem.add_initial_second_overestimators();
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
        else if (const char* lz = std::getenv("HBS_LAZY_SD");
                 lz && std::atoi(lz) != 0)
          {
            // z-free lazy SD (no probe): install the projected-cut template
            // and let HighsSdProjectedCuts separate on demand, self-gating
            // by violation -- nothing is added where the SD inequality is
            // slack, so no probe is needed.  No z columns / lin_sd row, so
            // the model stays plain (Stage A runs presolve off since the
            // template is original-space; the base model is unaffected).
            M_problem.setup_lazy_sd_projected();
            // Root intersection cuts synergize with SD in principle, but
            // they also fill the pool and dominate the runtime on this
            // family -- keep them OFF by default so the SD separator is
            // measured in isolation; HBS_LAZY_SD_ROOTCUTS=1 re-enables.
            const char* rc = std::getenv("HBS_LAZY_SD_ROOTCUTS");
            M_auto_root_cuts = rc && std::atoi(rc) != 0;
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
                M_auto_root_cuts =
                  M_problem.auto_sd_probe_and_seed(options.threads(), lift,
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
            M_problem.add_strategy_value_root_cuts(options.time_limit(),
                                                   options.threads());
        }

        // PADM root heuristic: runs after root-node evaluation via the
        // HiGHS user-solution callback, warm-started from the root LP point,
        // and injects a first incumbent for the B&B.
        {
          typename Problem::Padm_Root_Options padm_opts;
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
          M_problem.setup_padm_root_heuristic(padm_opts);
        }

        visitor.initialization_end(*this);

        M_run_native_bnb(options);

        M_time_end    = std::chrono::system_clock::now();
        M_total_time  = M_time_end - M_time_start;
        M_solution_time = M_total_time;

        visitor.optimization_end(*this);
      }

      // ---- Accessors for visitor ----

      Status_Code status_code()         const { return M_status; }
      Real        incumbent()           const { return M_incumbent; }
      Real        best_bound()          const { return M_best_bound; }
      Count       nodes_explored()      const { return M_nodes_explored; }
      Time_Duration total_time()        const { return M_total_time; }
      Time_Duration solution_time()     const { return M_solution_time; }
      const Real_Vector& solution()     const { return M_best_solution; }
      Problem& problem()                      { return M_problem; }
      const Problem& problem()          const { return M_problem; }

      static std::string exit_msg(Status_Code code)
      {
        switch (code)
          {
          case Status_Code::OPTIMAL:     return "Optimal";
          case Status_Code::SUBOPTIMAL:  return "Suboptimal";
          case Status_Code::INFEASIBLE:  return "Infeasible";
          case Status_Code::TIME_LIMIT:  return "Time limit reached";
          case Status_Code::NUMERIC:     return "Numerical trouble";
          default:                       return "Unknown";
          }
      }

      static std::string version()    { return "(version 1.0)"; }
      static std::string copyright()  { return "(c) Thomas Kleinert"; }

      std::string algorithm_info() const
      {
        return "HiGHS Bilevel Solver " + version()
          + " using " + M_problem.version() + ".";
      }

    private:

      // ------------------------------------------------------------------
      // Native HiGHS MIP B&B (complementarity branching inside HiGHS)
      // ------------------------------------------------------------------

      void
      M_run_native_bnb(const Options& options)
      {
        const Real inf = std::numeric_limits<Real>::infinity();

        MIP_Solver_Exit_Code rc = M_problem.run_mip(options.time_limit(),
                                                       options.branching_rule(),
                                                       options.complementarity_root_cuts()
                                                         || M_auto_root_cuts,
                                                       options.complementarity_node_cuts(),
                                                       options.complementarity_cuts());

        switch (rc)
          {
          case MIP_Solver_Exit_Code::OPTIMAL:
            M_status        = Status_Code::OPTIMAL;
            M_incumbent     = M_problem.mip_obj_val();
            M_best_bound    = M_problem.mip_dual_bound();
            M_nodes_explored = Count(M_problem.mip_node_count());
            M_best_solution = M_problem.mip_solution();
            break;
          case MIP_Solver_Exit_Code::INFEASIBLE:
          case MIP_Solver_Exit_Code::INFEASIBLE_OR_UNBOUNDED:
            M_status     = Status_Code::INFEASIBLE;
            M_incumbent  = inf;
            M_best_bound = inf;
            break;
          case MIP_Solver_Exit_Code::TIME_LIMIT:
            M_status     = Status_Code::TIME_LIMIT;
            M_incumbent  = M_problem.mip_obj_val();
            M_best_bound = M_problem.mip_dual_bound();
            M_nodes_explored = Count(M_problem.mip_node_count());
            if (M_incumbent < inf)
              M_best_solution = M_problem.mip_solution();
            break;
          default:
            M_status = Status_Code::NUMERIC;
            M_incumbent  = inf;
            M_best_bound = -inf;
            break;
          }
      }

      // ---- Data ----
      Problem&      M_problem;
      Status_Code   M_status;
      // Auto-SD probe fired: force root intersection-cut separation on.
      bool          M_auto_root_cuts = false;
      Real          M_incumbent;
      Real          M_best_bound;
      Count         M_nodes_explored;
      Real_Vector   M_best_solution;

      Time_Point    M_time_start;
      Time_Point    M_time_end;
      Time_Duration M_total_time;
      Time_Duration M_solution_time;

    }; // class HiGHS_Bilevel_Solver

  } // namespace highs_bilevel
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_SOLVER_CCT
