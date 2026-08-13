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
#include <vector>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>

#include <bilevel/core/time_traits.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/data/default_exception.hpp>
#include <bilevel/padm/padm_reformulation.hpp>
#include <bilevel/padm/options.hpp>
#include <bilevel/padm/default_terminator.hpp>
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
    class PadmHeuristic
    {
    public:

      /** @name  Type definitions. */
      //@{
      // Concrete: the PADM root/node heuristic operates directly on the shared
      // PadmReformulation with a fixed stop rule.  (The former templated
      // Policy/Traits/Visitor harness only ever ran one, always-silent, way.)
      using Problem        = PadmReformulation;
      using Terminator     = DefaultTerminator;

      using Real           = typename Problem::Real;
      using IntValue       = typename Problem::IntValue;
      using Index          = typename Problem::Index;
      using Dimension      = typename Problem::Dimension;
      using Count          = typename Problem::Count;
      using SolverOptions = typename Problem::SolverOptions;

      using Options = highs::bilevel::padm_heuristic::Options<Real, IntValue, Count, SolverOptions>;

      using RealVector  = typename Problem::RealVector;
      using IndexVector = typename Problem::IndexVector;

      using TimeTraits   = highs::bilevel::TimeTraits<Real>;
      using TimePoint    = typename TimeTraits::TimePoint;
      using TimeDuration = typename TimeTraits::TimeDuration;
      //@}

      /**
       *  @brief  Constructor.
       *
       *  @param  problem  The padm problem
       */
      explicit
      PadmHeuristic(Problem& problem)
	: problem_(problem),
	  terminator_(),
	  initial_solution_time_(Real(0)),
	  solution_time_(Real(0)),
	  subsolver_time_(Real(0))
      {
	reset();
      }

      /// Deleted empty c'tor
      PadmHeuristic() = delete;

      /// Deleted copy constructor.
      PadmHeuristic(const PadmHeuristic& other) = delete;

      /**
       *  @brief  Resetting algorithmic data.
       *
       *  This @c reset method is independent of the algorithmic options.
       *  For options-depending operations, @see Solver::configure.
       */
      void
      reset()
      {
	strong_duality_error_     = Real(4.2 * 1e42);
	rel_strong_duality_error_ = Real(4.2 * 1e42);
	ul_objective_value_       = Real(4.2 * 1e42);
	ul_objective_str_         = "--";
	ul_p_objective_value_     = Real(4.2 * 1e42);
	ll_objective_value_       = Real(-4.2 * 1e42);
	best_upper_bound_         = Real(4.2 * 1e42);
	iteration_                = Count(0);
	inner_iteration_          = Count(0);
	unimproved_obj_iteration_ = Count(0);
	penalty_updates_          = Count(0);
	iterates_dist_            = Real(0);
	iterates_dist_valid_      = false;
	status_code_              = StatusCode::INPROGRESS;
	infeasible_from_1st_      = false;
	is_partial_minimum_       = false;
	is_bilevel_feasible_      = false;
	objective_cut_enabled_    = false;
	improvement_rounds_       = Count(0);
	incumbent_solution_.clear();
	incumbent_solution_2nd_.clear();
	compute_hpr_bound_enabled_ = true;
	lower_bound_              = Real(-4.2 * 1e42);
	has_lower_bound_          = false;
	last_cut_rhs_             = Real(-4.2 * 1e42);
	stalled_penalty_updates_  = Count(0);
	solution_at_penalty_update_.clear();
      } // reset

      /**
       * @brief  Apply the heuristic.
       *
       *  @param  options  Solver options.
       */
      void
      solve(const Options& options)
      {
	time_start_ = std::chrono::system_clock::now();
	configure(options);

	// the objective cut requires a linear upper-level objective
	if (objective_cut_enabled_ && !problem_.ul_objective_is_linear())
	  {
	    std::cout << "WARNING: The objective cut requires a linear upper-level "
		      << "objective. Objective cut disabled." << std::endl;
	    objective_cut_enabled_ = false;
	  }

	problem_.build_models();
	// Note: at this point the objective functions are empty

	resume(options);

      } // solve

      /**
       *  @brief  Main method for the iteration of the heuristic.
       *
       *  @param  options   Solver options.
       */
      void
      resume(const Options& options)
      {
	time_resume_ = std::chrono::system_clock::now();
	// Deterministic counterpart of time_resume_: the work already done by
	// the two ADM solvers, so ticks_used() measures THIS run only.
	ticks_resume_ = problem_.synthetic_ticks();

	// generate a feasible start solution for the 2nd problem
	// @todo: I could also solve the extended HPR here...
	//        does this provide a better starting point?
	//        Downside is: for heavy instances where the hpr is already hard
	//        to solve, the algorithm would get stuck...
	if (options.ipm_init())
	  {
	    // barrier for each model's first (cold) solve; crossover leaves
	    // the basis the primal-simplex re-solves warm-start from
	    problem_.use_ipm_init();
	  }
	if (!warmstart_1st_.empty())
	  {
	    // externally provided primal warm start: seed the 1st-block
	    // solution and open the alternation with the 2nd (dual) problem,
	    // i.e. compute exact lower-level duals for the seeded x first
	    problem_.seed_1st_solution(warmstart_1st_);
	    problem_.update_2nd();
	    MIPSolverExitCode initial_exit_code = problem_.solve_2nd(remaining_time(options));
	    status_code_ = padm_2nd_exit_code_to_status_code(initial_exit_code);
	  }
	else if (!warmstart_2nd_.empty())
	  {
	    // externally provided dual warm start (e.g. the root LP point of
	    // a KKT reformulation): seed the 2nd-block solution and skip the
	    // cold initial solve
	    problem_.seed_2nd_solution(warmstart_2nd_);
	    status_code_ = StatusCode::INPROGRESS;
	  }
	else
	  {
	    MIPSolverExitCode initial_exit_code = problem_.solve_2nd(remaining_time(options));
	    status_code_ = padm_2nd_exit_code_to_status_code(initial_exit_code);
	  }
	initial_solution_time_ = std::chrono::system_clock::now() - time_resume_;

	// HPR lower bound: solve the 1st model once with the pure upper-level
	// objective (penalty parameter 0); every later solve warm-starts off it
	if (status_code_ == StatusCode::INPROGRESS && compute_hpr_bound_enabled_)
	  {
	    compute_hpr_bound_(options);
	  }

	// from here on only objective coefficients change between solves, so
	// the primal simplex re-optimizes from the warm basis without a dual
	// phase 1 (PADM_DUAL_RESOLVE=1 keeps the solver default instead)
	if (!std::getenv("PADM_DUAL_RESOLVE"))
	  {
	    problem_.use_primal_simplex();
	  }


	while (!terminator_.terminate(status_code_, *this, options))
	  {
	    // update and solve 1st PADM problem
	    problem_.update_1st(penalty_parameter_);
	    TimePoint solver_time_start = std::chrono::system_clock::now();
	    MIPSolverExitCode exit_code_1st = problem_.solve_1st(remaining_time(options));
	    status_code_ = padm_1st_exit_code_to_status_code(exit_code_1st);
	    // the eps-optimality certificate below reasons about the 1ST model
	    // only, so remember which solve produced an infeasible status
	    infeasible_from_1st_ =
	      (status_code_ == StatusCode::INFEASIBILITY_DETECTED
	       || status_code_ == StatusCode::INFEASIBLE_OR_UNBOUNDED);
	    subsolver_time_ += std::chrono::system_clock::now() - solver_time_start;

	    // break, if 1st model is not solved
	    if (terminator_.terminate(status_code_, *this, options))
	      {
		break;
	      }

	    // update and solve 2nd PADM problem
	    problem_.update_2nd();
	    solver_time_start = std::chrono::system_clock::now();
	    MIPSolverExitCode exit_code_2nd = problem_.solve_2nd(remaining_time(options));
	    status_code_ = padm_2nd_exit_code_to_status_code(exit_code_2nd);
	    if (status_code_ == StatusCode::INFEASIBILITY_DETECTED
		|| status_code_ == StatusCode::SECOND_PADM_UNBOUNDED)
	      infeasible_from_1st_ = false;   // a DUAL failure proves nothing
	    subsolver_time_ += std::chrono::system_clock::now() - solver_time_start;

	    // break, if 2nd model is not solved
	    if (terminator_.terminate(status_code_, *this, options))
	      {
		break;
	      }

	    // eval some stuff
	    eval_objective_values();
	    eval_relative_strong_duality_error();
	    eval_bilevel_feasible(); // needs to be placed here for logging purposes
	    eval_best_upper_bound();
	    eval_partial_minimum();

	    // increase iteration counter
	    ++iteration_;
	    ++inner_iteration_;

	    // log this iteration
	    solution_time_ = std::chrono::system_clock::now() - time_resume_;

	    // feasible point found that is also partial minimum
	    // or first feasible point is found and option to terminate with this one is set
	    if (is_bilevel_feasible_
		&& (terminate_first_feasible_ || is_partial_minimum_))
	      {
		if (objective_cut_enabled_)
		  {
		    begin_improvement_round();
		  }
		else
		  {
		    if (!is_partial_minimum_ && !quiet_)
		      {
			std::cout << "\nTerminate with first bilevel feasible point."  << std::endl;
		      }
		    status_code_ = StatusCode::FEASIBLE_POINT_FOUND;
		  }
	      }
	    // feasible point found and objective function is stable long enough
	    else if (is_bilevel_feasible_
		     && unimproved_obj_iteration_ >= options.min_unimproved_obj_iteration())
	      {
		if (objective_cut_enabled_)
		  {
		    begin_improvement_round();
		  }
		else
		  {
		    if (!quiet_)
		      std::cout << "\nObjective does not improve. Terminate." << std::endl;
		    status_code_ = StatusCode::FEASIBLE_POINT_FOUND;
		  }
	      }
	    // otherwise no feasible point is found that satisfies termination criteria
	    // thus, update penalty parameter if necessary
	    else
	      {
		if (is_partial_minimum_
		    || inner_iteration_ >= options.max_inner_iteration())
		  {
		    update_penalty_parameter(options);
		    inner_iteration_ = Count(0);
		  }
	      }
	  }

	// improvement phase: once the cut is active, the loop can only exit via
	// infeasibility (no bilevel feasible point below the cut in the HPR),
	// max penalty, max iterations, or the time limit -- with an incumbent at
	// hand, all of these mean "return the incumbent"
	if (objective_cut_enabled_ && !incumbent_solution_.empty()
	    && (status_code_ == StatusCode::INFEASIBILITY_DETECTED
		|| status_code_ == StatusCode::INFEASIBLE_OR_UNBOUNDED
		|| status_code_ == StatusCode::MAX_ITER_REACHED
		|| status_code_ == StatusCode::MAX_PENALTY_PARAM_REACHED
		|| status_code_ == StatusCode::TIME_LIMIT_REACHED))
	  {
	    // eps-optimality certificate: an infeasible 1ST model proves that no
	    // point of its feasible set attains the cut rhs, so the rhs is a valid
	    // lower bound and the incumbent is eps-optimal.  Three preconditions,
	    // each checked rather than assumed:
	    //
	    // 1. The infeasibility must come from the 1st solve.  The 2nd (dual)
	    //    solve can also set INFEASIBILITY_DETECTED and break the loop, and
	    //    that says nothing about the HPR -- hence infeasible_from_1st_.
	    // 2. The 1st model must be a RELAXATION of the bilevel feasible set.
	    //    It has no dual columns at all (ModelBuilder::hpr builds exactly
	    //    num_primal_vars x num_primal_constraints), so the KKT model's
	    //    static SD / VI block -- whose rows live in the [primal|dual]
	    //    space -- cannot appear here, and the lambda-derived localization
	    //    layers that once could shrink it are gone.  What DOES still
	    //    restrict it is apply_padm_integrality, which imposes integrality
	    //    on the certified integer columns for embedded and portfolio
	    //    instances.  That is sound only because those columns are integral
	    //    at every bilevel feasible point, so none is removed.  Any FUTURE
	    //    1st-block restriction must meet the same standard: one that merely
	    //    helps the heuristic (a node bound fixing, a heuristic-only cut)
	    //    would silently invalidate this bound, and PadmPortfolio::run
	    //    consumes it to break workers out of their improvement ladder.
	    // 3. A cut must actually be in force (improvement_rounds_ > 0).
	    //
	    // Expect this to fire rarely.  Infeasibility requires
	    // (incumbent - HPR_opt) / |incumbent| < eps, i.e. the incumbent must
	    // already be within eps (1e-2) of the HPR optimum -- and the HPR is
	    // looser than the tree's own root bound.  Measured on the 2AP05 family:
	    // it fired once in 277 attempts, on the single instance that solves at
	    // the root with 0 nodes; the other 23 would have needed eps between 4%
	    // and 217% (median 75%).  A real certificate, but one that appears only
	    // when the relaxation is already tight.
	    if (status_code_ == StatusCode::INFEASIBILITY_DETECTED
	    	&& infeasible_from_1st_
	    	&& improvement_rounds_ > Count(0))
	      {
		lower_bound_ = has_lower_bound_
		  ? std::max(lower_bound_, last_cut_rhs_) : last_cut_rhs_;
		has_lower_bound_ = true;
		if (!quiet_)
		  std::cout << "\nObjective cut renders the HPR infeasible: "
			    << "incumbent is eps-optimal (lower bound "
			    << lower_bound_ << ")." << std::endl;
	      }
	    else if (!quiet_)
	      {
		std::cout << "\nImprovement phase ended (" << exit_msg(status_code_)
			  << "). Returning incumbent." << std::endl;
	      }
	    status_code_ = StatusCode::FEASIBLE_POINT_FOUND;
	    ul_objective_value_ = best_upper_bound_;
	    ul_objective_str_ = std::to_string(ul_objective_value_);
	  }

	time_end_ = std::chrono::system_clock::now();
	solution_time_ = time_end_ - time_resume_;
	total_time_ = time_end_ - time_start_;

      } // resume

      /** @name  Accessor methods for the problem. */
      //@{
      Problem&       problem()       { return problem_; }
      const Problem& problem() const { return problem_; }
      //@}

      /** @name  Getter for scalar data. */
      //@{
      Count         iteration()                 const { return iteration_; }
      Count         inner_iteration()           const { return inner_iteration_; }
      Real          iterates_dist()             const { return iterates_dist_; }
      bool          iterates_dist_valid()       const { return iterates_dist_valid_; }
      StatusCode   status_code()               const { return status_code_; }
      Real          strong_duality_error()      const { return strong_duality_error_; }
      Real          rel_strong_duality_error()  const { return rel_strong_duality_error_; }
      Real          ul_objective_value()        const { return ul_objective_value_; }
      std::string   ul_objective_str()          const { return ul_objective_str_; }
      Real          p_ul_objective_value()      const { return ul_p_objective_value_; }
      Real          ll_objective_value()        const { return ll_objective_value_; }
      Real          best_upper_bound()          const { return best_upper_bound_; }
      Real          lower_bound()               const { return lower_bound_; }
      bool          has_lower_bound()           const { return has_lower_bound_; }
      Real          penalty_parameter()         const { return penalty_parameter_; }
      Real          initial_penalty_parameter() const { return initial_penalty_parameter_; }
      Count         penalty_updates()           const { return penalty_updates_; }
      TimePoint    time_start()                const { return time_start_; }
      TimePoint    time_resume()               const { return time_resume_; }
      /// Deterministic work consumed since resume() -- the tick analogue
      /// of (now - time_resume()).
      double       ticks_used()                 const
      { return problem_.synthetic_ticks() - ticks_resume_; }
      TimeDuration total_time()                const { return total_time_; }
      TimeDuration initial_solution_time()     const { return initial_solution_time_; }
      TimeDuration solution_time()             const { return solution_time_; }
      TimeDuration subsolver_time()           const { return subsolver_time_; }
      std::string   solver_name()               const { return problem_.solver_name(); }
      bool          is_partial_minimum()        const { return is_partial_minimum_; }
      bool          is_bilevel_feasible()       const { return is_bilevel_feasible_; }
      bool          objective_cut_enabled()     const { return objective_cut_enabled_; }
      Count         improvement_rounds()        const { return improvement_rounds_; }
      RealVector   primal_solution()           const
      { return incumbent_solution_.empty() ? solution_1st_prev_ : incumbent_solution_; }
      const RealVector& incumbent_solution_2nd() const { return incumbent_solution_2nd_; }
      //@}

      /**
       *  @brief  Warm-start the ADM loop from an external dual point.
       *
       *  The values seed the 2nd-block (dual) solution, so the loop starts
       *  with update_1st() instead of the cold initial solve of the 2nd
       *  problem. Must be called before solve().
       */
      void
      warmstart_2nd(const RealVector& duals)
      {
	warmstart_2nd_ = duals;
      }

      /**
       *  @brief  Warm-start the ADM loop from an external primal point.
       *
       *  The values seed the 1st-block (primal) solution; the alternation
       *  then opens with the 2nd (dual) problem, computing exact lower-level
       *  duals for the seeded x. Takes precedence over warmstart_2nd().
       */
      void
      warmstart_1st(const RealVector& primals)
      {
	warmstart_1st_ = primals;
      }

      /**
       *  @brief  Share a global incumbent across a PADM portfolio.
       *
       *  When set (non-null), improving points found here are published to it,
       *  and the improvement-round objective cut is taken against the global
       *  best (across all portfolio workers), not just this run's own best.
       */
      using Shared = SharedIncumbent<Real, RealVector>;
      void set_shared_incumbent(Shared* shared) { shared_incumbent_ = shared; }

      /// Suppress this run's stdout (portfolio workers print nothing; the
      /// caller reports the winning point).
      void set_quiet(bool quiet) { quiet_ = quiet; }

      /**
       * @brief  Exit message of iteration
       *
       * @return  std::string  Returns the Solver exit code
       */
      static std::string
      exit_msg(StatusCode exit_code)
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
	  case StatusCode::FEASIBLE_POINT_FOUND:
	  case StatusCode::INFEASIBILITY_DETECTED:
	  case StatusCode::INFEASIBLE_OR_UNBOUNDED:
	  case StatusCode::SECOND_PADM_UNBOUNDED:
	  case StatusCode::MAX_ITER_REACHED:
	  case StatusCode::TIME_LIMIT_REACHED:
	  case StatusCode::MAX_PENALTY_PARAM_REACHED:
	  case StatusCode::NUMERIC:
	  case StatusCode::OUT_OF_MEMORY:
	  case StatusCode::INPROGRESS:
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
      void configure(const Options& options)
      {
	initial_penalty_parameter_ = options.penalty_param();
	penalty_parameter_ = initial_penalty_parameter_;
	penalty_param_update_factor_ = options.penalty_param_update_factor();
	partial_minimum_tol_ = options.partial_minimum_tol();
	terminate_first_feasible_ = options.terminate_first_feasible();
	strong_duality_error_tol_ = options.strong_duality_error_tol();
	rel_objective_tolerance_ = options.rel_objective_tolerance();
	objective_cut_enabled_ = options.objective_cut();
	objective_cut_rel_eps_ = options.objective_cut_rel_eps();
	compute_hpr_bound_enabled_ = options.compute_hpr_bound();
      }

      /**
       *  @brief  Convert exit code of the first PADM problem to algorithm's status code.
       */
      StatusCode
      padm_1st_exit_code_to_status_code(MIPSolverExitCode exit_code)
      {
	switch(exit_code)
	  {
	  case MIPSolverExitCode::OPTIMAL:
	    return StatusCode::INPROGRESS;
	    break;
	  case MIPSolverExitCode::INFEASIBLE:
	    return StatusCode::INFEASIBILITY_DETECTED;
	    break;
	  case MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED:
	    return StatusCode::INFEASIBLE_OR_UNBOUNDED;
	  case MIPSolverExitCode::UNBOUNDED:
	    // a legitimately unbounded penalized 1st model is a terminal
	    // status, not a fault (the default: throw below aborted the run)
	    return StatusCode::INFEASIBLE_OR_UNBOUNDED;
	  case MIPSolverExitCode::TIME_LIMIT:
	    return StatusCode::TIME_LIMIT_REACHED;
	    break;
	  case MIPSolverExitCode::NUMERIC:
	    return StatusCode::NUMERIC;
	    break;
	  case MIPSolverExitCode::SUBOPTIMAL: // suboptimal termination, this is not too much of a problem
	    std::cout << "WARNING: 1st PADM only solved to suboptimality!" << std::endl;
	    return StatusCode::INPROGRESS;
	    break;
	  case MIPSolverExitCode::OUT_OF_MEMORY:
	    std::cout << "Problem 1 consumes too much RAM." << std::endl;
	    return StatusCode::OUT_OF_MEMORY;
	    break;
	  default:
	    {
	      std::string e_where("1ST_PADM");
	      std::string e_msg = std::string("Model status = ") + std::to_string(IntValue(exit_code));

	      throw highs::bilevel::util::DefaultException(e_where, e_msg);
	    }
	  }

      }

      /**
       *  @brief  Convert exit code of the second PADM problem to algorithm's status code.
       */
      StatusCode
      padm_2nd_exit_code_to_status_code(MIPSolverExitCode exit_code)
      {
	switch(exit_code)
	  {
	  case MIPSolverExitCode::OPTIMAL: // optimal
	    return StatusCode::INPROGRESS;
	    break;
	  case MIPSolverExitCode::INFEASIBLE: // infeasible -> primal ll unbounded or infeasible
	    return StatusCode::INFEASIBILITY_DETECTED;
	    break;
	  case MIPSolverExitCode::UNBOUNDED: // unbounded -> what to do?
	    return StatusCode::SECOND_PADM_UNBOUNDED;
	    break;
	  case MIPSolverExitCode::TIME_LIMIT: // time limit reached
	    return StatusCode::TIME_LIMIT_REACHED;
	    break;
	  case MIPSolverExitCode::SUBOPTIMAL: // suboptimal termination, this may be not to much of a problem
	    std::cout << "WARNING: 2nd PADM only solved to suboptimality!" << std::endl;
	    return StatusCode::INPROGRESS;
	    break;
	  case MIPSolverExitCode::OUT_OF_MEMORY:
	    std::cout << "Problem 2 consumes too much RAM." << std::endl;
	    return StatusCode::OUT_OF_MEMORY;
	    break;
	  case MIPSolverExitCode::INPROGRESS:
	  default:
	    {
	      std::string e_where("2ND_PADM");
	      std::string e_msg = std::string("Model status = ") + std::to_string(IntValue(exit_code));

	      throw highs::bilevel::util::DefaultException(e_where, e_msg);
	    }
	  }

      }



      /**
       *  @brief  Evalution of the upper level objective function value
       */
      void
      eval_objective_values()
      {
	Real ul_objective_value_last = ul_objective_value_;

	problem_.eval_upper_level_objective_value(); // has to be called before p_obj_val
	problem_.eval_upper_level_p_objective_value(penalty_parameter_);
	problem_.eval_lower_level_objective_value();
	ul_objective_value_ = problem_.ul_objective_value();
	ul_p_objective_value_ = problem_.ul_p_objective_value();
	ul_objective_str_ = std::to_string(ul_objective_value_);
	ll_objective_value_ = problem_.ll_objective_value();

	// the gap should at best be positive since we want an improvement
	Real abs_objective_gap = std::fabs(ul_objective_value_last - ul_objective_value_);

	// handle case when objective is zero -> absolute gap
	if ((std::fabs(ul_objective_value_last) <= 1e-6)
	    && (abs_objective_gap <= rel_objective_tolerance_))
	  {
	    unimproved_obj_iteration_ += 1;
	  }
	// and the case when objective is non-zero -> relative gap
	else if ((std::fabs(ul_objective_value_last) > 1e-6)
		 && ((abs_objective_gap / std::fabs(ul_objective_value_last))
		     <= rel_objective_tolerance_))
	  {
	    unimproved_obj_iteration_ += 1;
	  }
	else
	  {
	    unimproved_obj_iteration_ = 0;
	  }
      }

      /**
       *  @brief  Evaluation of the error in the strong duality equation
       */
      void
      eval_relative_strong_duality_error()
      {
	strong_duality_error_ = problem_.eval_strong_duality_error();
	if (std::fabs(ll_objective_value_) <= 1e-6)
	  {
	    rel_strong_duality_error_ = strong_duality_error_;
	  }
	else
	  {
	    rel_strong_duality_error_ = (strong_duality_error_ / std::fabs(ll_objective_value_));
	  }
      }

      /**
       *  @brief  Check if point is bilevel feasible.
       */
      void
      eval_bilevel_feasible()
      {
	is_bilevel_feasible_ = (std::fabs(rel_strong_duality_error_) <= strong_duality_error_tol_);
      }

      void
      eval_best_upper_bound()
      {
	if (is_bilevel_feasible_ && (ul_objective_value_ < best_upper_bound_))
	  {
	    best_upper_bound_ = ul_objective_value_;
	    // keep the (primal, dual) pair of the best feasible iterate: the
	    // improvement phase moves past it, and an embedding caller needs
	    // the matching duals to assemble a KKT-space point
	    incumbent_solution_ = problem_.solution_1st();
	    incumbent_solution_2nd_ = problem_.solution_2nd();
	    // portfolio: publish to the shared global incumbent
	    if (shared_incumbent_)
	      shared_incumbent_->publish(best_upper_bound_, incumbent_solution_,
					  incumbent_solution_2nd_);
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
      compute_hpr_bound_(const Options& options)
      {
	problem_.update_1st(Real(0));
	TimePoint solver_time_start = std::chrono::system_clock::now();
	MIPSolverExitCode exit_code = problem_.solve_1st(remaining_time(options));
	subsolver_time_ += std::chrono::system_clock::now() - solver_time_start;

	switch (exit_code)
	  {
	  case MIPSolverExitCode::OPTIMAL:
	    problem_.eval_upper_level_objective_value();
	    lower_bound_ = problem_.ul_objective_value();
	    has_lower_bound_ = true;
	    std::cout << "HPR lower bound: " << lower_bound_ << std::endl << std::endl;
	    break;
	  case MIPSolverExitCode::INFEASIBLE:
	    // HPR infeasible -> bilevel problem infeasible
	    status_code_ = StatusCode::INFEASIBILITY_DETECTED;
	    break;
	  case MIPSolverExitCode::TIME_LIMIT:
	    status_code_ = StatusCode::TIME_LIMIT_REACHED;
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
      begin_improvement_round()
      {
	// Portfolio: cut against the GLOBAL best incumbent, so a lagging worker
	// immediately targets below the portfolio-wide leader rather than only
	// its own local best.
	//
	// The round used to also LOCALIZE around that incumbent -- a relative
	// box on the upper-level x, or the incumbent's decisive complementarity
	// pattern fixed into both models, each relaxed and finally dropped by a
	// recovery path when it made a model infeasible.  Both were removed
	// 2026-08-10 after the full-set benchmark the option's own docs had been
	// asking for: on 188 instances (95 mixed-integer + 69 interdiction + 24
	// assignment-interdiction, root node only) the pattern was byte-identical
	// to plain on every instance measured -- a pure no-op -- and the box won
	// nothing while losing on several, worst on interdiction.
	//
	// That is the expected outcome rather than a surprise.  In a KKT
	// reformulation the complementarity pattern IS the decision, so fixing
	// the "decisive" pairs leaves only near-degenerate slack to search; and
	// restricting the neighbourhood while simultaneously demanding a strictly
	// better objective pushes on the very reason an improvement round already
	// struggles to move at all.  The recovery machinery -- expand x10 twice,
	// then drop -- was itself the tell: a neighbourhood that has to be
	// dismantled to make progress is not buying locality.
	//
	// Removing them also makes the eps-optimality certificate below
	// unconditional: nothing can shrink the 1st model any more, so its
	// feasible set is the HPR plus the objective cut, by construction.
	Real cut_base = best_upper_bound_;
	if (shared_incumbent_)
	  {
	    // scalar overload: the vector-returning one exists for localization,
	    // which is gone -- copying two solution vectors under the bus mutex
	    // (shared with the FJ lane's publishes) only to discard them would
	    // be pure overhead on every improvement round of every worker
	    Real g_ub;
	    if (shared_incumbent_->best(g_ub) && g_ub < cut_base)
	      cut_base = g_ub;
	  }
	const Real cut_rhs = cut_base
	  - objective_cut_rel_eps_ * std::max(Real(1), std::fabs(cut_base));
	problem_.add_or_update_objective_cut(cut_rhs);
	last_cut_rhs_ = cut_rhs;
	penalty_parameter_ = initial_penalty_parameter_;
	inner_iteration_ = Count(0);
	unimproved_obj_iteration_ = Count(0);
	// the feasible region changed: restart the penalty stall detection
	stalled_penalty_updates_ = Count(0);
	solution_at_penalty_update_.clear();
	++improvement_rounds_;
	if (!quiet_)
	  std::cout << "\nImprovement round " << improvement_rounds_
		    << ": cutting off incumbent " << cut_base
		    << " (objective cut <= " << cut_rhs << ")." << std::endl;
      }


      /**
       *  @brief  Check if partial minimum is reached.
       */
      void
      eval_partial_minimum()
      {
	// get current solution
	RealVector solution_1st = problem_.solution_1st();
	RealVector solution_2nd = problem_.solution_2nd();

	// this is necessary since it could be set to "true" in
	// previous outer iteration
	is_partial_minimum_ = false;
	iterates_dist_ = Real(0);
	iterates_dist_valid_ = false;
	// the previous iterate is comparable from the 2nd inner iteration on:
	// only the pass at inner_iteration == 0 has a predecessor produced
	// under a different penalty parameter (and the very first pass has no
	// predecessor at all)
 	if(inner_iteration_ >= 1)
	  {
	    Dimension dim_sol_1st = solution_1st.size();
	    for(Index pos = 0; pos < dim_sol_1st; ++pos)
	      {
		iterates_dist_ = std::max(fabs(solution_1st[pos] - solution_1st_prev_[pos]),
					   iterates_dist_);
	      }
	    Dimension dim_sol_2nd = solution_2nd.size();
	    for(Index pos = 0; pos < dim_sol_2nd; ++pos)
	      {
		iterates_dist_ = std::max(fabs(solution_2nd[pos] - solution_2nd_prev_[pos]),
					   iterates_dist_);
	      }
	    is_partial_minimum_ = (iterates_dist_ <= partial_minimum_tol_);
	    iterates_dist_valid_ = true;
	  }
	// store solution
	solution_1st_prev_ = solution_1st;
	solution_2nd_prev_ = solution_2nd;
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
      update_penalty_parameter(const Options& options)
      {
	// stall detection: compare the settled iterate with the one at the
	// previous penalty update
	if (options.stalled_penalty_jump() > Count(0)
	    && penalty_parameter_ < options.max_penalty_parameter())
	  {
	    RealVector solution_1st = problem_.solution_1st();
	    bool stalled = !solution_at_penalty_update_.empty()
	      && solution_1st.size() == solution_at_penalty_update_.size();
	    if (stalled)
	      {
		for (Index pos = 0; pos < Index(solution_1st.size()); ++pos)
		  {
		    if (std::fabs(solution_1st[pos] - solution_at_penalty_update_[pos])
			> partial_minimum_tol_)
		      {
			stalled = false;
			break;
		      }
		  }
	      }
	    stalled_penalty_updates_ = stalled ? stalled_penalty_updates_ + 1 : Count(0);
	    solution_at_penalty_update_ = solution_1st;

	    if (stalled_penalty_updates_ >= options.stalled_penalty_jump())
	      {
		std::cout << "\nIterate ignored " << stalled_penalty_updates_
			  << " consecutive penalty updates. Jumping to max penalty "
			  << options.max_penalty_parameter() << "." << std::endl;
		penalty_parameter_ = options.max_penalty_parameter();
		stalled_penalty_updates_ = Count(0);
		++penalty_updates_;
		return;
	      }
	  }

	penalty_parameter_ = penalty_param_update_factor_ * penalty_parameter_;
	++penalty_updates_;
      }

      /**
       *  @brief  Compute Remaining time.
       */
      Real
      remaining_time(const Options& options)
      {
	TimeDuration elapsed_time = std::chrono::system_clock::now() - time_resume_;
	TimeDuration remaining_time = options.time_limit() - elapsed_time;
	return std::max(0.0, remaining_time.count());
      }

      /**
       * @brief  Data passed to Visitor at each event point.
       */

      /// The relaxed (and successively tightened) MIQP-QP bilevel problem
      Problem& problem_;

      /// Sub-algorithm: Solver termination criterion.
      Terminator terminator_;

      /** @name  Scalar algorithmic data. */
      //@{
      Real        strong_duality_error_; //< Error in the strong duality equation
      Real        rel_strong_duality_error_; //< relative error in the sd equation
      Real        ul_objective_value_;   //< Upper level objective function value
      std::string ul_objective_str_;   //< Upper level objective function as string
      Real        ul_p_objective_value_; //< Upper level objective function value
      Real        ll_objective_value_;   //< Lower level objective function value
      Real        best_upper_bound_;     //< Best(=smallest) upper level value
      Count       iteration_;            //< Iteration counter
      Count       inner_iteration_;      //< Iteration counter of the inner (ADM) loop
      Count       unimproved_obj_iteration_;  //< Iteration counter for constant ul objective
      Real        iterates_dist_;        //< Max-norm distance of two consecutive iterates
      bool        iterates_dist_valid_;  //< Whether the distance was measured this iteration
      StatusCode status_code_;            //< Solution status
      bool        infeasible_from_1st_;   //< Infeasibility came from the 1st model
      Real	  partial_minimum_tol_;  //< Tolerance for partial minimum indication
      Real	  strong_duality_error_tol_; //< Tolerance for the strong duality error
      Real	  rel_objective_tolerance_; //< Tolerance for the upper level objective
      bool        terminate_first_feasible_; //< First bilevel feas. check flag
      Real        initial_penalty_parameter_;  //< Penalty parameter of the PADM
      Real        penalty_parameter_;    //< Penalty parameter of the PADM
      Real        penalty_param_update_factor_; //< Penalty parameter update factor
      bool        is_bilevel_feasible_;  //< Indicates bilevel feasibility
      bool        is_partial_minimum_;   //< Indicates partial minimum
      Count	  penalty_updates_;	//< Counts the penalty updates
      bool        objective_cut_enabled_; //< Improvement phase via objective cut
      Real        objective_cut_rel_eps_; //< Relative improvement required per round
      Count       improvement_rounds_;  //< Counts the improvement rounds (objective cuts)
      Real        lower_bound_;         //< Proven lower bound (HPR or cut certificate)
      bool        has_lower_bound_;     //< Whether a valid lower bound is available
      Real        last_cut_rhs_;        //< Rhs of the most recent objective cut
      Count       stalled_penalty_updates_; //< Consecutive penalty updates without movement
      bool        compute_hpr_bound_enabled_; //< Solve the HPR for a lower bound before the loop
      //@}

      /** @name  Solved variable vectors. */
      //@{
      RealVector solution_1st_prev_;	//< Solution variables of 1st problem of iteration k-1
      RealVector solution_2nd_prev_;	//< Solution variables of 2nd problem of iteration k-1
      RealVector incumbent_solution_;	//< Best bilevel feasible solution of the 1st problem
      RealVector incumbent_solution_2nd_; //< Matching 2nd-problem (dual) solution
      RealVector solution_at_penalty_update_; //< 1st solution at the last penalty update
      RealVector warmstart_2nd_;      //< External dual warm start for the ADM loop
      RealVector warmstart_1st_;      //< External primal warm start (opens with the 2nd problem)
      //@}

      /// Portfolio sharing (null = standalone run). Set via setters after
      /// construction, so not touched by reset().
      SharedIncumbent<Real, RealVector>* shared_incumbent_ = nullptr;
      bool quiet_ = false;  //< Suppress stdout (portfolio workers)

      /** @name  Time measurement. */
      //@{
      TimePoint time_start_;
      TimePoint time_resume_;
      double       ticks_resume_ = 0.0;
      TimePoint time_end_;
      TimeDuration initial_solution_time_;
      TimeDuration solution_time_;
      TimeDuration subsolver_time_;
      TimeDuration total_time_;
      //@}

    }; // class PadmHeuristic
  } // namespace padm_heuristic
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_HEURISTIC_CCT

// Local Variables:
// mode:C++
// End:
