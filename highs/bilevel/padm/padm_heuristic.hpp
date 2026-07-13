// -----------------------------------------------------------------------------
/// @file
/// @brief  An LP-LP bilevel PADM heuristic solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_PADM_HEURISTIC_CCT
#define PADM_HEURISTIC_PADM_HEURISTIC_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <chrono>
#include <bilevel/core/traits.hpp>
#include <vector>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>

#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/data/default_exception.hpp>
#include <bilevel/padm/status_codes.hpp>
#include <bilevel/padm/shared_incumbent.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    /**
     *  @class The PADM heuristic solver class.
     *
     *  @brief Main class of the PADM heuristic solver.
     */
    template<class Policy>
    class PADM_Heuristic
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Traits = TraitsBase<Policy>;

      using Problem    = typename Traits::Problem;
      using Terminator = typename Traits::Terminator;
      using Options    = typename Traits::Options;
      using Visitor    = typename Traits::Visitor;

      using Real      = typename Traits::Real;
      using IntValue  = typename Traits::IntValue;
      using Index     = typename Traits::Index;
      using Dimension = typename Traits::Dimension;
      using Count     = typename Traits::Count;

      using Real_Vector  = typename Traits::Real_Vector;
      using Index_Vector = typename Traits::Index_Vector;

      using Time_Point    = typename Traits::Time_Point;
      using Time_Duration = typename Traits::Time_Duration;
      //@}

      /**
       *  @brief  Constructor.
       *
       *  @param  problem  The padm problem
       */
      explicit
      PADM_Heuristic(Problem& problem)
	: M_problem(problem),
	  M_terminator(),
	  M_initial_solution_time(Real(0)),
	  M_solution_time(Real(0)),
	  M_gurobi_solution_time(Real(0))
      {
	reset();
      }

      /// Deleted empty c'tor
      PADM_Heuristic() = delete;

      /// Deleted copy constructor.
      PADM_Heuristic(const PADM_Heuristic& other) = delete;

      /**
       *  @brief  Resetting algorithmic data.
       *
       *  This @c reset method is independent of the algorithmic options.
       *  For options-depending operations, @see Solver::M_configure.
       */
      void
      reset()
      {
	M_strong_duality_error     = Real(4.2 * 1e42);
	M_rel_strong_duality_error = Real(4.2 * 1e42);
	M_ul_objective_value       = Real(4.2 * 1e42);
	M_ul_objective_str         = "--";
	M_ul_p_objective_value     = Real(4.2 * 1e42);
	M_ll_objective_value       = Real(-4.2 * 1e42);
	M_best_upper_bound         = Real(4.2 * 1e42);
	M_iteration                = Count(0);
	M_inner_iteration          = Count(0);
	M_unimproved_obj_iteration = Count(0);
	M_penalty_updates          = Count(0);
	M_iterates_dist            = Real(0);
	M_iterates_dist_valid      = false;
	M_status_code              = Status_Code::INPROGRESS;
	M_is_partial_minimum       = false;
	M_is_bilevel_feasible      = false;
	M_objective_cut_enabled    = false;
	M_improvement_rounds       = Count(0);
	M_incumbent_solution.clear();
	M_incumbent_solution_2nd.clear();
	M_compute_hpr_bound_enabled = true;
	M_local_improvement_mode   = Count(0);
	M_recover_localization_enabled = true;
	M_tr_radius_initial        = Real(0.1);
	M_tr_radius                = Real(0.1);
	M_tr_expansions            = Count(0);
	M_lower_bound              = Real(-4.2 * 1e42);
	M_has_lower_bound          = false;
	M_last_cut_rhs             = Real(-4.2 * 1e42);
	M_stalled_penalty_updates  = Count(0);
	M_solution_at_penalty_update.clear();
      } // reset

      /**
       * @brief  Apply the heuristic.
       *
       *  @param  options  Solver options.
       *  @param  visitor  Visitor.
       */
      void
      solve(const Options& options, Visitor& visitor)
      {
	M_time_start = std::chrono::system_clock::now();
	if (!M_quiet) visitor.initialization_start(M_visitor_data());
	M_configure(options);

	// the objective cut requires a linear upper-level objective
	if (M_objective_cut_enabled && !M_problem.ul_objective_is_linear())
	  {
	    std::cout << "WARNING: The objective cut requires a linear upper-level "
		      << "objective. Objective cut disabled." << std::endl;
	    M_objective_cut_enabled = false;
	  }

	M_problem.build_models();
	// Note: at this point the objective functions are empty

	visitor.initialization_end(M_visitor_data());

	resume(options, visitor);

      } // solve

      /**
       *  @brief  Main method for the iteration of the heuristic.
       *
       *  @param  options   Solver options.
       *  @param  visitor   Visitor.
       */
      // @TK  no use for template here, correct?
      template<class Options, class Visitor>
      void
      resume(const Options& options, Visitor& visitor)
      {
	M_time_resume = std::chrono::system_clock::now();

	// generate a feasible start solution for the 2nd problem
	// @todo: I could also solve the extended HPR here...
	//        does this provide a better starting point?
	//        Downside is: for heavy instances where the hpr is already hard
	//        to solve, the algorithm would get stuck...
	if (options.ipm_init())
	  {
	    // barrier for each model's first (cold) solve; crossover leaves
	    // the basis the primal-simplex re-solves warm-start from
	    M_problem.use_ipm_init();
	  }
	if (!M_warmstart_1st.empty())
	  {
	    // externally provided primal warm start: seed the 1st-block
	    // solution and open the alternation with the 2nd (dual) problem,
	    // i.e. compute exact lower-level duals for the seeded x first
	    M_problem.seed_1st_solution(M_warmstart_1st);
	    M_problem.update_2nd();
	    MIP_Solver_Exit_Code initial_exit_code = M_problem.solve_2nd(M_remaining_time(options));
	    M_status_code = M_2nd_padm_exit_code_to_status_code(initial_exit_code);
	  }
	else if (!M_warmstart_2nd.empty())
	  {
	    // externally provided dual warm start (e.g. the root LP point of
	    // a KKT reformulation): seed the 2nd-block solution and skip the
	    // cold initial solve
	    M_problem.seed_2nd_solution(M_warmstart_2nd);
	    M_status_code = Status_Code::INPROGRESS;
	  }
	else
	  {
	    MIP_Solver_Exit_Code initial_exit_code = M_problem.solve_2nd(M_remaining_time(options));
	    M_status_code = M_2nd_padm_exit_code_to_status_code(initial_exit_code);
	  }
	M_initial_solution_time = std::chrono::system_clock::now() - M_time_resume;
	visitor.initial_solution_end(M_visitor_data());

	// HPR lower bound: solve the 1st model once with the pure upper-level
	// objective (penalty parameter 0); every later solve warm-starts off it
	if (M_status_code == Status_Code::INPROGRESS && M_compute_hpr_bound_enabled)
	  {
	    M_compute_hpr_bound(options);
	  }

	// from here on only objective coefficients change between solves, so
	// the primal simplex re-optimizes from the warm basis without a dual
	// phase 1 (PADM_DUAL_RESOLVE=1 keeps the solver default instead)
	if (!std::getenv("PADM_DUAL_RESOLVE"))
	  {
	    M_problem.use_primal_simplex();
	  }

	visitor.iteration_start(M_visitor_data());

	while (!M_terminator.terminate(M_status_code, *this, options))
	  {
	    // update and solve 1st PADM problem
	    M_problem.update_1st(M_penalty_parameter);
	    Time_Point gurobi_time_start = std::chrono::system_clock::now();
	    MIP_Solver_Exit_Code exit_code_1st = M_problem.solve_1st(M_remaining_time(options));
	    M_status_code = M_1st_padm_exit_code_to_status_code(exit_code_1st);
	    M_gurobi_solution_time += std::chrono::system_clock::now() - gurobi_time_start;

	    // locality recovery: an infeasible 1st model under an active
	    // trust region or pattern only means the restriction is too
	    // tight -- expand/drop it before letting infeasibility terminate
	    // the loop.  The eps-optimality certificate below stays valid
	    // since infeasibility can only escape the loop once every
	    // restriction is gone.
	    if ((M_status_code == Status_Code::INFEASIBILITY_DETECTED
		 || M_status_code == Status_Code::INFEASIBLE_OR_UNBOUNDED)
		&& M_recover_localization_enabled
		&& (M_problem.trust_region_active()
		    || M_problem.pattern_active()))
	      {
		if (M_problem.pattern_active())
		  {
		    M_problem.clear_pattern();
		  }
		else if (M_tr_expansions < Count(2))
		  {
		    M_tr_radius *= Real(10);
		    ++M_tr_expansions;
		    M_problem.set_trust_region(M_incumbent_solution, M_tr_radius);
		  }
		else
		  {
		    M_problem.clear_trust_region();
		  }
		M_status_code = Status_Code::INPROGRESS;
		continue;
	      }

	    // break, if 1st model is not solved
	    if (M_terminator.terminate(M_status_code, *this, options))
	      {
		break;
	      }

	    // update and solve 2nd PADM problem
	    M_problem.update_2nd();
	    gurobi_time_start = std::chrono::system_clock::now();
	    MIP_Solver_Exit_Code exit_code_2nd = M_problem.solve_2nd(M_remaining_time(options));
	    M_status_code = M_2nd_padm_exit_code_to_status_code(exit_code_2nd);
	    M_gurobi_solution_time += std::chrono::system_clock::now() - gurobi_time_start;

	    // pattern recovery: fixed duals can make the dual model
	    // infeasible (no certificate with that lambda pattern exists);
	    // drop the pattern instead of terminating
	    if ((M_status_code == Status_Code::INFEASIBILITY_DETECTED
		 || M_status_code == Status_Code::SECOND_PADM_UNBOUNDED)
		&& M_recover_localization_enabled
		&& M_problem.pattern_active())
	      {
		M_problem.clear_pattern();
		M_status_code = Status_Code::INPROGRESS;
		continue;
	      }

	    // break, if 2nd model is not solved
	    if (M_terminator.terminate(M_status_code, *this, options))
	      {
		break;
	      }

	    // eval some stuff
	    M_eval_objective_values();
	    M_eval_relative_strong_duality_error();
	    M_eval_bilevel_feasible(); // needs to be placed here for logging purposes
	    M_eval_best_upper_bound();
	    M_eval_partial_minimum();

	    // increase iteration counter
	    ++M_iteration;
	    ++M_inner_iteration;

	    // log this iteration
	    M_solution_time = std::chrono::system_clock::now() - M_time_resume;
	    visitor.iteration_data(M_visitor_data());

	    // feasible point found that is also partial minimum
	    // or first feasible point is found and option to terminate with this one is set
	    if (M_is_bilevel_feasible
		&& (M_terminate_first_feasible || M_is_partial_minimum))
	      {
		if (M_objective_cut_enabled)
		  {
		    M_begin_improvement_round();
		  }
		else
		  {
		    if (!M_is_partial_minimum && !M_quiet)
		      {
			std::cout << "\nTerminate with first bilevel feasible point."  << std::endl;
		      }
		    M_status_code = Status_Code::FEASIBLE_POINT_FOUND;
		  }
	      }
	    // feasible point found and objective function is stable long enough
	    else if (M_is_bilevel_feasible
		     && M_unimproved_obj_iteration >= options.min_unimproved_obj_iteration())
	      {
		if (M_objective_cut_enabled)
		  {
		    M_begin_improvement_round();
		  }
		else
		  {
		    if (!M_quiet)
		      std::cout << "\nObjective does not improve. Terminate." << std::endl;
		    M_status_code = Status_Code::FEASIBLE_POINT_FOUND;
		  }
	      }
	    // otherwise no feasible point is found that satisfies termination criteria
	    // thus, update penalty parameter if necessary
	    else
	      {
		if (M_is_partial_minimum
		    || M_inner_iteration >= options.max_inner_iteration())
		  {
		    M_update_penalty_parameter(options);
		    M_inner_iteration = Count(0);
		  }
	      }
	  }

	// leave the models unrestricted for any later use (persistent instances)
	M_problem.clear_trust_region();
	M_problem.clear_pattern();

	// improvement phase: once the cut is active, the loop can only exit via
	// infeasibility (no bilevel feasible point below the cut in the HPR),
	// max penalty, max iterations, or the time limit -- with an incumbent at
	// hand, all of these mean "return the incumbent"
	if (M_objective_cut_enabled && !M_incumbent_solution.empty()
	    && (M_status_code == Status_Code::INFEASIBILITY_DETECTED
		|| M_status_code == Status_Code::INFEASIBLE_OR_UNBOUNDED
		|| M_status_code == Status_Code::MAX_ITER_REACHED
		|| M_status_code == Status_Code::MAX_PENALTY_PARAM_REACHED
		|| M_status_code == Status_Code::TIME_LIMIT_REACHED))
	  {
	    // eps-optimality certificate: the objective cut is the only
	    // modification of the 1st model, so an infeasible 1st LP proves
	    // that no HPR point -- in particular no bilevel feasible point --
	    // attains the cut rhs. Hence the rhs is a valid lower bound and
	    // the incumbent is eps-optimal.
	    if (M_status_code == Status_Code::INFEASIBILITY_DETECTED
		&& M_improvement_rounds > Count(0))
	      {
		M_lower_bound = M_has_lower_bound
		  ? std::max(M_lower_bound, M_last_cut_rhs) : M_last_cut_rhs;
		M_has_lower_bound = true;
		if (!M_quiet)
		  std::cout << "\nObjective cut renders the HPR infeasible: "
			    << "incumbent is eps-optimal (lower bound "
			    << M_lower_bound << ")." << std::endl;
	      }
	    else if (!M_quiet)
	      {
		std::cout << "\nImprovement phase ended (" << exit_msg(M_status_code)
			  << "). Returning incumbent." << std::endl;
	      }
	    M_status_code = Status_Code::FEASIBLE_POINT_FOUND;
	    M_ul_objective_value = M_best_upper_bound;
	    M_ul_objective_str = std::to_string(M_ul_objective_value);
	  }

	M_time_end = std::chrono::system_clock::now();
	M_solution_time = M_time_end - M_time_resume;
	M_total_time = M_time_end - M_time_start;
	if (!M_quiet) visitor.iteration_end(M_visitor_data());

      } // resume

      /** @name  Accessor methods for the problem. */
      //@{
      Problem&       problem()       { return M_problem; }
      const Problem& problem() const { return M_problem; }
      //@}

      /** @name  Getter for scalar data. */
      //@{
      Count         iteration()                 const { return M_iteration; }
      Count         inner_iteration()           const { return M_inner_iteration; }
      Real          iterates_dist()             const { return M_iterates_dist; }
      bool          iterates_dist_valid()       const { return M_iterates_dist_valid; }
      Status_Code   status_code()               const { return M_status_code; }
      Real          strong_duality_error()      const { return M_strong_duality_error; }
      Real          rel_strong_duality_error()  const { return M_rel_strong_duality_error; }
      Real          ul_objective_value()        const { return M_ul_objective_value; }
      std::string   ul_objective_str()          const { return M_ul_objective_str; }
      Real          p_ul_objective_value()      const { return M_ul_p_objective_value; }
      Real          ll_objective_value()        const { return M_ll_objective_value; }
      Real          best_upper_bound()          const { return M_best_upper_bound; }
      Real          lower_bound()               const { return M_lower_bound; }
      bool          has_lower_bound()           const { return M_has_lower_bound; }
      Real          penalty_parameter()         const { return M_penalty_parameter; }
      Real          initial_penalty_parameter() const { return M_initial_penalty_parameter; }
      Count         penalty_updates()           const { return M_penalty_updates; }
      Time_Point    time_start()                const { return M_time_start; }
      Time_Point    time_resume()               const { return M_time_resume; }
      Time_Duration total_time()                const { return M_total_time; }
      Time_Duration initial_solution_time()     const { return M_initial_solution_time; }
      Time_Duration solution_time()             const { return M_solution_time; }
      Time_Duration mip_solver_time()           const { return M_gurobi_solution_time; }
      std::string   solver_name()               const { return M_problem.solver_name(); }
      bool          is_partial_minimum()        const { return M_is_partial_minimum; }
      bool          is_bilevel_feasible()       const { return M_is_bilevel_feasible; }
      bool          objective_cut_enabled()     const { return M_objective_cut_enabled; }
      Count         improvement_rounds()        const { return M_improvement_rounds; }
      Real_Vector   primal_solution()           const
      { return M_incumbent_solution.empty() ? M_solution_1st_prev : M_incumbent_solution; }
      const Real_Vector& incumbent_solution_2nd() const { return M_incumbent_solution_2nd; }
      //@}

      /**
       *  @brief  Warm-start the ADM loop from an external dual point.
       *
       *  The values seed the 2nd-block (dual) solution, so the loop starts
       *  with update_1st() instead of the cold initial solve of the 2nd
       *  problem. Must be called before solve().
       */
      void
      warmstart_2nd(const Real_Vector& duals)
      {
	M_warmstart_2nd = duals;
      }

      /**
       *  @brief  Warm-start the ADM loop from an external primal point.
       *
       *  The values seed the 1st-block (primal) solution; the alternation
       *  then opens with the 2nd (dual) problem, computing exact lower-level
       *  duals for the seeded x. Takes precedence over warmstart_2nd().
       */
      void
      warmstart_1st(const Real_Vector& primals)
      {
	M_warmstart_1st = primals;
      }

      /**
       *  @brief  Share a global incumbent across a PADM portfolio.
       *
       *  When set (non-null), improving points found here are published to it,
       *  and the improvement-round objective cut is taken against the global
       *  best (across all portfolio workers), not just this run's own best.
       */
      using Shared = Shared_Incumbent<Real, Real_Vector>;
      void set_shared_incumbent(Shared* shared) { M_shared_incumbent = shared; }

      /// Suppress this run's stdout (portfolio workers print nothing; the
      /// caller reports the winning point).
      void set_quiet(bool quiet) { M_quiet = quiet; }

      /**
       * @brief  Exit message of iteration
       *
       * @return  std::string  Returns the Solver exit code
       */
      static std::string
      exit_msg(Status_Code exit_code)
      {
	const std::string msg[] =
	  {
	    "Feasible point found",
	    "Infeasible",
	    "Infeasible or unbounded",
	    "2nd PADM unbounded",
	    "Maximum iteration reached",
	    "Time limit reached",
	    "Max penalty param reached",
	    "Numerical trouble",
	    "Out of memory",
	    "In progress"
	  };

	switch (exit_code)
	  {
	  case Status_Code::FEASIBLE_POINT_FOUND:
	  case Status_Code::INFEASIBILITY_DETECTED:
	  case Status_Code::INFEASIBLE_OR_UNBOUNDED:
	  case Status_Code::SECOND_PADM_UNBOUNDED:
	  case Status_Code::MAX_ITER_REACHED:
	  case Status_Code::TIME_LIMIT_REACHED:
	  case Status_Code::MAX_PENALTY_PARAM_REACHED:
	  case Status_Code::NUMERIC:
	  case Status_Code::OUT_OF_MEMORY:
	  case Status_Code::INPROGRESS:
	    return msg[IntValue(exit_code)];
	  default:
	    return "Unknown Exit Status. This should never happen :-(";
	  }
      } // exit_msg

      static std::string
      algorithm_info()
      {
	return "LP-LP Bilevel PADM Heuristic " + version();
      } // algorithm_info

      static std::string
      version()
      {
	return "(version 1.0)";
      } // version

      static std::string
      copyright()
      {
	return "(c) Martin Schmidt, Thomas Kleinert";
      } // copyright


    private:

      /**
       *  @brief  Configuring the Solver with respect to the given options.
       *
       *  @tparam  Options  Solver options type.
       *
       *  @param  options  Solver options.
       */
      // @TK same here, no template ?
      template<class Options>
      void M_configure(const Options& options)
      {
	M_initial_penalty_parameter = options.penalty_param();
	M_penalty_parameter = M_initial_penalty_parameter;
	M_penalty_param_update_factor = options.penalty_param_update_factor();
	M_partial_minimum_tol = options.partial_minimum_tol();
	M_terminate_first_feasible = options.terminate_first_feasible();
	M_strong_duality_error_tol = options.strong_duality_error_tol();
	M_rel_objective_tolerance = options.rel_objective_tolerance();
	M_objective_cut_enabled = options.objective_cut();
	M_objective_cut_rel_eps = options.objective_cut_rel_eps();
	M_compute_hpr_bound_enabled = options.compute_hpr_bound();
	M_local_improvement_mode = Count(options.local_improvement());
	M_tr_radius_initial = options.trust_region_radius();
	M_tr_radius = M_tr_radius_initial;
	M_recover_localization_enabled = options.recover_localization();
      }

      /**
       *  @brief  Convert exit code of the first PADM problem to algorithm's status code.
       */
      Status_Code
      M_1st_padm_exit_code_to_status_code(MIP_Solver_Exit_Code exit_code)
      {
	switch(exit_code)
	  {
	  case MIP_Solver_Exit_Code::OPTIMAL:
	    return Status_Code::INPROGRESS;
	    break;
	  case MIP_Solver_Exit_Code::INFEASIBLE:
	    return Status_Code::INFEASIBILITY_DETECTED;
	    break;
	  case MIP_Solver_Exit_Code::INFEASIBLE_OR_UNBOUNDED:
	    return Status_Code::INFEASIBLE_OR_UNBOUNDED;
	  case MIP_Solver_Exit_Code::TIME_LIMIT:
	    return Status_Code::TIME_LIMIT_REACHED;
	    break;
	  case MIP_Solver_Exit_Code::NUMERIC:
	    return Status_Code::NUMERIC;
	    break;
	  case MIP_Solver_Exit_Code::SUBOPTIMAL: // suboptimal termination, this is not too much of a problem
	    std::cout << "WARNING: 1st PADM only solved to suboptimality!" << std::endl;
	    return Status_Code::INPROGRESS;
	    break;
	  case MIP_Solver_Exit_Code::OUT_OF_MEMORY:
	    std::cout << "Problem 1 consumes too much RAM." << std::endl;
	    return Status_Code::OUT_OF_MEMORY;
	    break;
	  default:
	    {
	      std::string e_where("1ST_PADM");
	      std::string e_msg = std::string("Model status = ") + std::to_string(IntValue(exit_code));

	      throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	    }
	  }

      }

      /**
       *  @brief  Convert exit code of the second PADM problem to algorithm's status code.
       */
      Status_Code
      M_2nd_padm_exit_code_to_status_code(MIP_Solver_Exit_Code exit_code)
      {
	switch(exit_code)
	  {
	  case MIP_Solver_Exit_Code::OPTIMAL: // optimal
	    return Status_Code::INPROGRESS;
	    break;
	  case MIP_Solver_Exit_Code::INFEASIBLE: // infeasible -> primal ll unbounded or infeasible
	    return Status_Code::INFEASIBILITY_DETECTED;
	    break;
	  case MIP_Solver_Exit_Code::UNBOUNDED: // unbounded -> what to do?
	    return Status_Code::SECOND_PADM_UNBOUNDED;
	    break;
	  case MIP_Solver_Exit_Code::TIME_LIMIT: // time limit reached
	    return Status_Code::TIME_LIMIT_REACHED;
	    break;
	  case MIP_Solver_Exit_Code::SUBOPTIMAL: // suboptimal termination, this may be not to much of a problem
	    std::cout << "WARNING: 2nd PADM only solved to suboptimality!" << std::endl;
	    return Status_Code::INPROGRESS;
	    break;
	  case MIP_Solver_Exit_Code::OUT_OF_MEMORY:
	    std::cout << "Problem 2 consumes too much RAM." << std::endl;
	    return Status_Code::OUT_OF_MEMORY;
	    break;
	  case MIP_Solver_Exit_Code::INPROGRESS:
	  default:
	    {
	      std::string e_where("2ND_PADM");
	      std::string e_msg = std::string("Model status = ") + std::to_string(IntValue(exit_code));

	      throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	    }
	  }

      }



      /**
       *  @brief  Evalution of the upper level objective function value
       */
      void
      M_eval_objective_values()
      {
	Real ul_objective_value_last = M_ul_objective_value;

	M_problem.eval_upper_level_objective_value(); // has to be called before p_obj_val
	M_problem.eval_upper_level_p_objective_value(M_penalty_parameter);
	M_problem.eval_lower_level_objective_value();
	M_ul_objective_value = M_problem.ul_objective_value();
	M_ul_p_objective_value = M_problem.ul_p_objective_value();
	M_ul_objective_str = std::to_string(M_ul_objective_value);
	M_ll_objective_value = M_problem.ll_objective_value();

	// the gap should at best be positive since we want an improvement
	Real abs_objective_gap = std::fabs(ul_objective_value_last - M_ul_objective_value);

	// handle case when objective is zero -> absolute gap
	if ((std::fabs(ul_objective_value_last) <= 1e-6)
	    && (abs_objective_gap <= M_rel_objective_tolerance))
	  {
	    M_unimproved_obj_iteration += 1;
	  }
	// and the case when objective is non-zero -> relative gap
	else if ((std::fabs(ul_objective_value_last) > 1e-6)
		 && ((abs_objective_gap / std::fabs(ul_objective_value_last))
		     <= M_rel_objective_tolerance))
	  {
	    M_unimproved_obj_iteration += 1;
	  }
	else
	  {
	    M_unimproved_obj_iteration = 0;
	  }
      }

      /**
       *  @brief  Evaluation of the error in the strong duality equation
       */
      void
      M_eval_relative_strong_duality_error()
      {
	M_strong_duality_error = M_problem.eval_strong_duality_error();
	if (std::fabs(M_ll_objective_value) <= 1e-6)
	  {
	    M_rel_strong_duality_error = M_strong_duality_error;
	  }
	else
	  {
	    M_rel_strong_duality_error = (M_strong_duality_error / std::fabs(M_ll_objective_value));
	  }
      }

      /**
       *  @brief  Check if point is bilevel feasible.
       */
      void
      M_eval_bilevel_feasible()
      {
	M_is_bilevel_feasible = (std::fabs(M_rel_strong_duality_error) <= M_strong_duality_error_tol);
      }

      void
      M_eval_best_upper_bound()
      {
	if (M_is_bilevel_feasible && (M_ul_objective_value < M_best_upper_bound))
	  {
	    M_best_upper_bound = M_ul_objective_value;
	    // keep the (primal, dual) pair of the best feasible iterate: the
	    // improvement phase moves past it, and an embedding caller needs
	    // the matching duals to assemble a KKT-space point
	    M_incumbent_solution = M_problem.solution_1st();
	    M_incumbent_solution_2nd = M_problem.solution_2nd();
	    // portfolio: publish to the shared global incumbent
	    if (M_shared_incumbent)
	      M_shared_incumbent->publish(M_best_upper_bound, M_incumbent_solution,
					  M_incumbent_solution_2nd);
	  }
      }

      /**
       *  @brief  Compute the HPR lower bound.
       *
       *  Solves the 1st PADM problem with the pure upper-level objective
       *  (penalty parameter 0). Its feasible set is exactly the HPR, so the
       *  optimal value is a valid lower bound on the bilevel optimal value.
       */
      void
      M_compute_hpr_bound(const Options& options)
      {
	M_problem.update_1st(Real(0));
	Time_Point solver_time_start = std::chrono::system_clock::now();
	MIP_Solver_Exit_Code exit_code = M_problem.solve_1st(M_remaining_time(options));
	M_gurobi_solution_time += std::chrono::system_clock::now() - solver_time_start;

	switch (exit_code)
	  {
	  case MIP_Solver_Exit_Code::OPTIMAL:
	    M_problem.eval_upper_level_objective_value();
	    M_lower_bound = M_problem.ul_objective_value();
	    M_has_lower_bound = true;
	    std::cout << "HPR lower bound: " << M_lower_bound << std::endl << std::endl;
	    break;
	  case MIP_Solver_Exit_Code::INFEASIBLE:
	    // HPR infeasible -> bilevel problem infeasible
	    M_status_code = Status_Code::INFEASIBILITY_DETECTED;
	    break;
	  case MIP_Solver_Exit_Code::TIME_LIMIT:
	    M_status_code = Status_Code::TIME_LIMIT_REACHED;
	    break;
	  default:
	    // unbounded HPR objective, suboptimal termination, numerical
	    // trouble, ...: no valid bound, continue without one
	    std::cout << "HPR relaxation provides no lower bound (solver status "
		      << IntValue(exit_code) << ")." << std::endl << std::endl;
	    break;
	  }
      }

      /**
       *  @brief  Start an improvement round.
       *
       *  Cut off the incumbent upper-level objective value in the 1st PADM
       *  problem and continue alternating instead of terminating. The penalty
       *  parameter is reset to its initial value since the feasible region of
       *  the 1st problem has changed.
       */
      void
      M_begin_improvement_round()
      {
	// Portfolio: cut against the GLOBAL best incumbent (and localize around
	// its solution), so a lagging worker immediately targets below the
	// portfolio-wide leader rather than only its own local best.
	Real cut_base = M_best_upper_bound;
	Real_Vector loc_sol = M_incumbent_solution;
	Real_Vector loc_sol_2nd = M_incumbent_solution_2nd;
	if (M_shared_incumbent)
	  {
	    Real g_ub;
	    Real_Vector g_sol, g_sol_2nd;
	    if (M_shared_incumbent->best(g_ub, g_sol, g_sol_2nd) && g_ub < cut_base)
	      {
		cut_base = g_ub;
		loc_sol = g_sol;
		loc_sol_2nd = g_sol_2nd;
	      }
	  }
	const Real cut_rhs = cut_base
	  - M_objective_cut_rel_eps * std::max(Real(1), std::fabs(cut_base));
	M_problem.add_or_update_objective_cut(cut_rhs);
	M_last_cut_rhs = cut_rhs;
	// local improvement: restrict the round to a neighbourhood of the
	// incumbent so the alternation searches (and re-solves) locally
	// first; the loop's recovery relaxes and finally drops the
	// restriction when the cut has no feasible point inside it.
	// Mode 1 boxes the upper-level variables (metric locality), mode 2
	// fixes the incumbent's decisive complementarity pattern
	// (combinatorial locality; only near-degenerate pairs stay free).
	if (M_local_improvement_mode == Count(1) && !loc_sol.empty())
	  {
	    M_tr_radius = M_tr_radius_initial;
	    M_tr_expansions = Count(0);
	    M_problem.set_trust_region(loc_sol, M_tr_radius);
	  }
	else if (M_local_improvement_mode == Count(2)
		 && !loc_sol.empty()
		 && !loc_sol_2nd.empty())
	  {
	    M_problem.apply_incumbent_pattern(loc_sol, loc_sol_2nd);
	  }
	M_penalty_parameter = M_initial_penalty_parameter;
	M_inner_iteration = Count(0);
	M_unimproved_obj_iteration = Count(0);
	// the feasible region changed: restart the penalty stall detection
	M_stalled_penalty_updates = Count(0);
	M_solution_at_penalty_update.clear();
	++M_improvement_rounds;
	if (!M_quiet)
	  std::cout << "\nImprovement round " << M_improvement_rounds
		    << ": cutting off incumbent " << cut_base
		    << " (objective cut <= " << cut_rhs << ")." << std::endl;
      }


      /**
       *  @brief  Check if partial minimum is reached.
       */
      void
      M_eval_partial_minimum()
      {
	// get current solution
	Real_Vector solution_1st = M_problem.solution_1st();
	Real_Vector solution_2nd = M_problem.solution_2nd();

	// this is necessary since it could be set to "true" in
	// previous outer iteration
	M_is_partial_minimum = false;
	M_iterates_dist = Real(0);
	M_iterates_dist_valid = false;
	// the previous iterate is comparable from the 2nd inner iteration on:
	// only the pass at inner_iteration == 0 has a predecessor produced
	// under a different penalty parameter (and the very first pass has no
	// predecessor at all)
 	if(M_inner_iteration >= 1)
	  {
	    Dimension dim_sol_1st = solution_1st.size();
	    for(Index pos = 0; pos < dim_sol_1st; ++pos)
	      {
		M_iterates_dist = std::max(fabs(solution_1st[pos] - M_solution_1st_prev[pos]),
					   M_iterates_dist);
	      }
	    Dimension dim_sol_2nd = solution_2nd.size();
	    for(Index pos = 0; pos < dim_sol_2nd; ++pos)
	      {
		M_iterates_dist = std::max(fabs(solution_2nd[pos] - M_solution_2nd_prev[pos]),
					   M_iterates_dist);
	      }
	    M_is_partial_minimum = (M_iterates_dist <= M_partial_minimum_tol);
	    M_iterates_dist_valid = true;
	  }
	// store solution
	M_solution_1st_prev = solution_1st;
	M_solution_2nd_prev = solution_2nd;
      }


      /**
       *  @brief  Update the penalty parameter.
       *
       *  If the iterate has not responded to several consecutive penalty
       *  updates, jump the penalty parameter straight to its maximum: the loop
       *  then runs one confirmation phase at the maximum and terminates
       *  instead of ramping through the remaining doublings.
       */
      void
      M_update_penalty_parameter(const Options& options)
      {
	// stall detection: compare the settled iterate with the one at the
	// previous penalty update
	if (options.stalled_penalty_jump() > Count(0)
	    && M_penalty_parameter < options.max_penalty_parameter())
	  {
	    Real_Vector solution_1st = M_problem.solution_1st();
	    bool stalled = !M_solution_at_penalty_update.empty()
	      && solution_1st.size() == M_solution_at_penalty_update.size();
	    if (stalled)
	      {
		for (Index pos = 0; pos < Index(solution_1st.size()); ++pos)
		  {
		    if (std::fabs(solution_1st[pos] - M_solution_at_penalty_update[pos])
			> M_partial_minimum_tol)
		      {
			stalled = false;
			break;
		      }
		  }
	      }
	    M_stalled_penalty_updates = stalled ? M_stalled_penalty_updates + 1 : Count(0);
	    M_solution_at_penalty_update = solution_1st;

	    if (M_stalled_penalty_updates >= options.stalled_penalty_jump())
	      {
		std::cout << "\nIterate ignored " << M_stalled_penalty_updates
			  << " consecutive penalty updates. Jumping to max penalty "
			  << options.max_penalty_parameter() << "." << std::endl;
		M_penalty_parameter = options.max_penalty_parameter();
		M_stalled_penalty_updates = Count(0);
		++M_penalty_updates;
		return;
	      }
	  }

	M_penalty_parameter = M_penalty_param_update_factor * M_penalty_parameter;
	++M_penalty_updates;
      }

      /**
       *  @brief  Compute Remaining time.
       */
      Real
      M_remaining_time(const Options& options)
      {
	Time_Duration elapsed_time = std::chrono::system_clock::now() - M_time_resume;
	Time_Duration remaining_time = options.time_limit() - elapsed_time;
	return std::max(0.0, remaining_time.count());
      }

      /**
       * @brief  Data passed to Visitor at each event point.
       */
      const PADM_Heuristic& M_visitor_data() const { return *this; }

      /// The relaxed (and successively tightened) MIQP-QP bilevel problem
      Problem& M_problem;

      /// Sub-algorithm: Solver termination criterion.
      Terminator M_terminator;

      /** @name  Scalar algorithmic data. */
      //@{
      Real        M_strong_duality_error; //< Error in the strong duality equation
      Real        M_rel_strong_duality_error; //< relative error in the sd equation
      Real        M_ul_objective_value;   //< Upper level objective function value
      std::string M_ul_objective_str;   //< Upper level objective function as string
      Real        M_ul_p_objective_value; //< Upper level objective function value
      Real        M_ll_objective_value;   //< Lower level objective function value
      Real        M_best_upper_bound;     //< Best(=smallest) upper level value
      Count       M_iteration;            //< Iteration counter
      Count       M_inner_iteration;      //< Iteration counter of the inner (ADM) loop
      Count       M_unimproved_obj_iteration;  //< Iteration counter for constant ul objective
      Real        M_iterates_dist;        //< Max-norm distance of two consecutive iterates
      bool        M_iterates_dist_valid;  //< Whether the distance was measured this iteration
      Status_Code M_status_code;            //< Solution status
      Real	  M_partial_minimum_tol;  //< Tolerance for partial minimum indication
      Real	  M_strong_duality_error_tol; //< Tolerance for the strong duality error
      Real	  M_rel_objective_tolerance; //< Tolerance for the upper level objective
      bool        M_terminate_first_feasible; //< First bilevel feas. check flag
      Real        M_initial_penalty_parameter;  //< Penalty parameter of the PADM
      Real        M_penalty_parameter;    //< Penalty parameter of the PADM
      Real        M_penalty_param_update_factor; //< Penalty parameter update factor
      bool        M_is_bilevel_feasible;  //< Indicates bilevel feasibility
      bool        M_is_partial_minimum;   //< Indicates partial minimum
      Count	  M_penalty_updates;	//< Counts the penalty updates
      bool        M_objective_cut_enabled; //< Improvement phase via objective cut
      Real        M_objective_cut_rel_eps; //< Relative improvement required per round
      Count       M_improvement_rounds;  //< Counts the improvement rounds (objective cuts)
      Real        M_lower_bound;         //< Proven lower bound (HPR or cut certificate)
      bool        M_has_lower_bound;     //< Whether a valid lower bound is available
      Real        M_last_cut_rhs;        //< Rhs of the most recent objective cut
      Count       M_stalled_penalty_updates; //< Consecutive penalty updates without movement
      bool        M_compute_hpr_bound_enabled; //< Solve the HPR for a lower bound before the loop
      Count       M_local_improvement_mode; //< 0 = plain cut, 1 = box, 2 = pattern
      bool        M_recover_localization_enabled; //< Relax restrictions on infeasibility
      Real        M_tr_radius_initial;  //< Relative trust-region radius per round
      Real        M_tr_radius;          //< Current (possibly expanded) radius
      Count       M_tr_expansions;      //< Expansions in the current round
      //@}

      /** @name  Solved variable vectors. */
      //@{
      Real_Vector M_solution_1st_prev;	//< Solution variables of 1st problem of iteration k-1
      Real_Vector M_solution_2nd_prev;	//< Solution variables of 2nd problem of iteration k-1
      Real_Vector M_incumbent_solution;	//< Best bilevel feasible solution of the 1st problem
      Real_Vector M_incumbent_solution_2nd; //< Matching 2nd-problem (dual) solution
      Real_Vector M_solution_at_penalty_update; //< 1st solution at the last penalty update
      Real_Vector M_warmstart_2nd;      //< External dual warm start for the ADM loop
      Real_Vector M_warmstart_1st;      //< External primal warm start (opens with the 2nd problem)
      //@}

      /// Portfolio sharing (null = standalone run). Set via setters after
      /// construction, so not touched by reset().
      Shared_Incumbent<Real, Real_Vector>* M_shared_incumbent = nullptr;
      bool M_quiet = false;  //< Suppress stdout (portfolio workers)

      /** @name  Time measurement. */
      //@{
      Time_Point M_time_start;
      Time_Point M_time_resume;
      Time_Point M_time_end;
      Time_Duration M_initial_solution_time;
      Time_Duration M_solution_time;
      Time_Duration M_gurobi_solution_time;
      Time_Duration M_total_time;
      //@}

    }; // class PADM_Heuristic
  } // namespace padm_heuristic
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_HEURISTIC_CCT

// Local Variables:
// mode:C++
// End:
