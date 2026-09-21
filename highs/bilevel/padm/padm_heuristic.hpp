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

#include <bilevel/core/det_effort.hpp>
#include <bilevel/core/time_traits.hpp>
#include <bilevel/data/env_flag.hpp>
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

      using Options = highs::bilevel::padm_heuristic::Options;

      using RealVector  = typename Problem::RealVector;
      using IndexVector = typename Problem::IndexVector;

      using TimeTraits   = highs::bilevel::TimeTraits;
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
	last_solve_uncertified_   = false;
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
	time_start_ = std::chrono::steady_clock::now();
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
	time_resume_ = std::chrono::steady_clock::now();
	// Deterministic counterpart of time_resume_: the work already done by
	// the two ADM solvers, so ticks_used() measures THIS run only.
	ticks_resume_ = problem_.synthetic_ticks();

	// generate a feasible start solution for the 2nd problem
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
	    MIPSolverExitCode initial_exit_code = problem_.solve_2nd(remaining_time(options), probe_tick_clamp(options));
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
	    MIPSolverExitCode initial_exit_code = problem_.solve_2nd(remaining_time(options), probe_tick_clamp(options));
	    status_code_ = padm_2nd_exit_code_to_status_code(initial_exit_code);
	  }
	initial_solution_time_ = std::chrono::steady_clock::now() - time_resume_;

	// HPR lower bound: solve the 1st model once with the pure upper-level
	// objective (penalty parameter 0); every later solve warm-starts off it
	if (status_code_ == StatusCode::INPROGRESS && compute_hpr_bound_enabled_)
	  {
	    compute_hpr_bound_(options);
	  }

	// from here on only objective coefficients change between solves, so
	// the primal simplex re-optimizes from the warm basis without a dual
	// phase 1 (PADM_DUAL_RESOLVE=1 keeps the solver default instead;
	// "=0"/"off" now disables, via hbs_env_on)
	if (!::highs::bilevel::util::hbs_env_on("PADM_DUAL_RESOLVE", false))
	  {
	    problem_.use_primal_simplex();
	  }


	while (!terminator_.terminate(status_code_, *this, options))
	  {
	    // update and solve 1st PADM problem
	    problem_.update_1st(penalty_parameter_);
	    TimePoint solver_time_start = std::chrono::steady_clock::now();
	    MIPSolverExitCode exit_code_1st = problem_.solve_1st(remaining_time(options), probe_tick_clamp(options));
	    status_code_ = padm_1st_exit_code_to_status_code(exit_code_1st);
	    // the eps-optimality certificate below reasons about the 1ST model
	    // only, so remember which solve produced an infeasible status
	    infeasible_from_1st_ =
	      (status_code_ == StatusCode::INFEASIBILITY_DETECTED
	       || status_code_ == StatusCode::INFEASIBLE_OR_UNBOUNDED);
	    subsolver_time_ += std::chrono::steady_clock::now() - solver_time_start;

	    // break, if 1st model is not solved
	    if (terminator_.terminate(status_code_, *this, options))
	      {
		break;
	      }

	    // update and solve 2nd PADM problem
	    problem_.update_2nd();
	    solver_time_start = std::chrono::steady_clock::now();
	    MIPSolverExitCode exit_code_2nd = problem_.solve_2nd(remaining_time(options), probe_tick_clamp(options));
	    status_code_ = padm_2nd_exit_code_to_status_code(exit_code_2nd);
	    if (status_code_ == StatusCode::INFEASIBILITY_DETECTED
		|| status_code_ == StatusCode::SECOND_PADM_UNBOUNDED)
	      infeasible_from_1st_ = false;   // a DUAL failure proves nothing
	    subsolver_time_ += std::chrono::steady_clock::now() - solver_time_start;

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
	    solution_time_ = std::chrono::steady_clock::now() - time_resume_;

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
		|| status_code_ == StatusCode::TIME_LIMIT_REACHED
		// NUMERIC belongs here for the same reason as the rest: an
		// incumbent recorded by an EARLIER, clean iterate does not
		// stop being an incumbent because a later solve went numeric.
		// Without it the tail is skipped and ul_objective_value_ is
		// never restored to best_upper_bound_, so the run reports the
		// failed iterate's objective. (backlog 3.6)
		|| status_code_ == StatusCode::NUMERIC))
	  {
	    // eps-optimality certificate: an infeasible 1ST model proves that no
	    // point of its feasible set attains the cut rhs, so the rhs is a
	    // valid lower bound and the incumbent is eps-optimal.  CONTRACT --
	    // three preconditions, each checked rather than assumed:
	    // 1. the infeasibility came from the 1st solve (infeasible_from_1st_);
	    // 2. the 1st model is a RELAXATION of the bilevel feasible set: any
	    //    future 1st-block restriction that merely helps the heuristic
	    //    (a node bound fixing, a heuristic-only cut) silently invalidates
	    //    this bound, which PadmPortfolio::run consumes;
	    // 3. a cut is actually in force (improvement_rounds_ > 0).
	    // (full argument + fire-rate measurement: docs/heuristics.md)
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

	time_end_ = std::chrono::steady_clock::now();
	solution_time_ = time_end_ - time_resume_;
	total_time_ = time_end_ - time_start_;

      } // resume

      /** @name  Getter for scalar data. */
      //@{
      Count         iteration()                 const { return iteration_; }
      StatusCode   status_code()               const { return status_code_; }
      Real          rel_strong_duality_error()  const { return rel_strong_duality_error_; }
      Real          best_upper_bound()          const { return best_upper_bound_; }
      Real          lower_bound()               const { return lower_bound_; }
      bool          has_lower_bound()           const { return has_lower_bound_; }
      Real          penalty_parameter()         const { return penalty_parameter_; }
      Count         penalty_updates()           const { return penalty_updates_; }
      TimePoint    time_resume()               const { return time_resume_; }
      /// Deterministic work consumed since resume() -- the tick analogue
      /// of (now - time_resume()).
      double       ticks_used()                 const
      { return problem_.synthetic_ticks() - ticks_resume_; }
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
      using Shared = SharedIncumbent;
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
       *
       *  TOTAL by construction.  These mappers used to throw out of resume()
       *  on any code they did not name, and every in-tree caller catches that
       *  throw by returning an EMPTY candidate -- so an incumbent already
       *  standing in best_upper_bound_ was silently discarded because the LAST
       *  sub-solve came back with an unlisted status.  hgs_status can produce
       *  LOADED (kNotset), ITERATION_LIMIT, SOLUTION_LIMIT and USER_OBJ_LIMIT
       *  (kObjectiveBound / kObjectiveTarget) in addition to the codes named
       *  below, and none of those is a fault: they all mean "the sub-solver
       *  stopped early without a certified optimum", which is a reason to end
       *  the alternation and KEEP what the run already has.
       */
      StatusCode
      padm_1st_exit_code_to_status_code(MIPSolverExitCode exit_code)
      {
	switch(exit_code)
	  {
	  case MIPSolverExitCode::OPTIMAL:
	    last_solve_uncertified_ = false;
	    return StatusCode::INPROGRESS;
	  case MIPSolverExitCode::INFEASIBLE:
	    return StatusCode::INFEASIBILITY_DETECTED;
	  case MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED:
	    return StatusCode::INFEASIBLE_OR_UNBOUNDED;
	  case MIPSolverExitCode::UNBOUNDED:
	    // a legitimately unbounded penalized 1st model is a terminal
	    // status, not a fault (the default: throw below aborted the run)
	    return StatusCode::INFEASIBLE_OR_UNBOUNDED;
	  case MIPSolverExitCode::TIME_LIMIT:
	    return StatusCode::TIME_LIMIT_REACHED;
	  case MIPSolverExitCode::NUMERIC:
	    return StatusCode::NUMERIC;
	  case MIPSolverExitCode::SUBOPTIMAL: // suboptimal termination, this is not too much of a problem
	    std::cout << "WARNING: 1st PADM only solved to suboptimality!" << std::endl;
	    // HiGHS did not certify this point: eval_bilevel_feasible must
	    // verify primal feasibility before believing the gap (3.4)
	    last_solve_uncertified_ = true;
	    return StatusCode::INPROGRESS;
	  // Budget/limit stops: no certified optimum, nothing to iterate on,
	  // but nothing wrong either.  TIME_LIMIT_REACHED is the loop's
	  // existing "stop here and report what you have" exit.
	  case MIPSolverExitCode::LOADED:            // kNotset: never solved
	  case MIPSolverExitCode::ITERATION_LIMIT:
	  case MIPSolverExitCode::SOLUTION_LIMIT:
	  case MIPSolverExitCode::NODE_LIMIT:
	  case MIPSolverExitCode::CUTOFF:
	  case MIPSolverExitCode::INTERRUPTED:
	  case MIPSolverExitCode::USER_OBJ_LIMIT:
	  case MIPSolverExitCode::OUT_OF_MEMORY:
	  case MIPSolverExitCode::INPROGRESS:
	    return StatusCode::TIME_LIMIT_REACHED;
	  }
	// Unreachable for any value of the enum; a stop rather than a throw so
	// a future code added to MIPSolverExitCode cannot cost an incumbent.
	return StatusCode::TIME_LIMIT_REACHED;
      }

      /**
       *  @brief  Convert exit code of the second PADM problem to algorithm's status code.
       *
       *  Total, for the same reason as the 1st-model mapper above.
       */
      StatusCode
      padm_2nd_exit_code_to_status_code(MIPSolverExitCode exit_code)
      {
	switch(exit_code)
	  {
	  case MIPSolverExitCode::OPTIMAL: // optimal
	    return StatusCode::INPROGRESS;
	  case MIPSolverExitCode::INFEASIBLE: // infeasible -> primal ll unbounded or infeasible
	    return StatusCode::INFEASIBILITY_DETECTED;
	  case MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED:
	    // do NOT collapse to INFEASIBILITY_DETECTED: the 1st-model
	    // eps-optimality certificate reasons about a PROVEN infeasibility,
	    // and this status proves neither side.  Terminal, and the
	    // terminator already handles it.
	    return StatusCode::INFEASIBLE_OR_UNBOUNDED;
	  case MIPSolverExitCode::UNBOUNDED: // unbounded -> what to do?
	    return StatusCode::SECOND_PADM_UNBOUNDED;
	  case MIPSolverExitCode::TIME_LIMIT: // time limit reached
	    return StatusCode::TIME_LIMIT_REACHED;
	  case MIPSolverExitCode::NUMERIC:
	    return StatusCode::NUMERIC;
	  case MIPSolverExitCode::SUBOPTIMAL: // suboptimal termination, this may be not to much of a problem
	    std::cout << "WARNING: 2nd PADM only solved to suboptimality!" << std::endl;
	    // the DUAL block is uncertified here; the gap is then untrustworthy
	    // for the same reason, so re-check the primal side too (3.4)
	    last_solve_uncertified_ = true;
	    return StatusCode::INPROGRESS;
	  case MIPSolverExitCode::LOADED:            // kNotset: never solved
	  case MIPSolverExitCode::ITERATION_LIMIT:
	  case MIPSolverExitCode::SOLUTION_LIMIT:
	  case MIPSolverExitCode::NODE_LIMIT:
	  case MIPSolverExitCode::CUTOFF:
	  case MIPSolverExitCode::INTERRUPTED:
	  case MIPSolverExitCode::USER_OBJ_LIMIT:
	  case MIPSolverExitCode::OUT_OF_MEMORY:
	  case MIPSolverExitCode::INPROGRESS:
	    return StatusCode::TIME_LIMIT_REACHED;
	  }
	return StatusCode::TIME_LIMIT_REACHED;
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
	// The gap alone is a certificate only because model_1st_ is the
	// high-point relaxation with every UL and LL primal row HARD: that is
	// what makes each lambda_i * slack_i term non-negative, so a zero gap
	// forces every term to zero rather than letting a positive and a
	// negative one cancel.  A sub-solve that returned SUBOPTIMAL (HiGHS
	// kUnknown) hands back a point HiGHS did not certify, which is exactly
	// where that premise can fail -- so check it there instead of assuming
	// it.  Only on the SUBOPTIMAL path: this costs a getInfo() read and
	// must not become a per-iteration tax on the healthy loop.
	// (backlog 3.4)
	if (is_bilevel_feasible_ && last_solve_uncertified_
	    && problem_.first_model_primal_infeasibility() > Real(1e-6))
	  {
	    if (!quiet_)
	      std::cout << "WARNING: discarding an uncertified iterate whose "
			   "strong-duality gap looks feasible but whose 1st "
			   "model is primal infeasible by "
			<< problem_.first_model_primal_infeasibility()
			<< std::endl;
	    is_bilevel_feasible_ = false;
	  }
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
	// The bound is only valid while the 1st model IS the high-point
	// relaxation.  An upper-level objective cut (a persistent instance
	// carrying a greedy-first cut, or a re-solve after an improvement
	// round) and imposed integrality both RESTRICT its feasible set, so
	// the optimum at penalty 0 moves UP and can exceed the bilevel value
	// -- an invalid lower bound, and an invalid "HPR infeasible ->
	// bilevel infeasible" verdict with it.  Every in-tree call site
	// passes compute_hpr_bound(false), so this guard is what keeps the
	// standalone path honest.
	if (!problem_.first_model_is_plain_hpr())
	  {
	    if (!quiet_)
	      std::cout << "HPR lower bound skipped: the 1st model is "
			   "restricted (objective cut and/or imposed "
			   "integrality), so its optimum is not a bound."
			<< std::endl << std::endl;
	    return;
	  }
	problem_.update_1st(Real(0));
	TimePoint solver_time_start = std::chrono::steady_clock::now();
	MIPSolverExitCode exit_code = problem_.solve_1st(remaining_time(options), probe_tick_clamp(options));
	subsolver_time_ += std::chrono::steady_clock::now() - solver_time_start;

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
	// its own local best.  The former localization layers (relative x box /
	// fixed complementarity pattern) were removed 2026-08-10 as measured
	// no-op-or-loss, which also makes the eps-optimality certificate
	// unconditional.  (measurements + rationale: docs/heuristics.md)
	Real cut_base = best_upper_bound_;
	if (shared_incumbent_)
	  {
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
	// get current solution (by reference: the copies below into the
	// *_prev_ members are the only ones needed)
	const RealVector& solution_1st = problem_.solution_1st();
	const RealVector& solution_2nd = problem_.solution_2nd();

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
	    const RealVector& solution_1st = problem_.solution_1st();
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
	TimeDuration elapsed_time = std::chrono::steady_clock::now() - time_resume_;
	TimeDuration remaining_time = options.time_limit() - elapsed_time;
	Real secs = std::max(0.0, remaining_time.count());
	// While the progress probe is armed, no SINGLE sub-solve may outlive
	// it.  The terminator can only judge progress between solves, so an
	// unclamped solve_1st/solve_2nd would spend the entire budget before
	// the probe is ever read -- which is exactly the observed failure
	// (ex9_0_100: one cold solve_1st ran 22s of a 30s cap without
	// finishing phase 1; sing44_0_100: the cold solve_2nd alone hit the
	// cap).  Clamping here is what turns the probe from a post-hoc
	// verdict into a budget that actually bites.
	//
	// Under HBS_DETERMINISTIC the clamp is enforced in TICKS instead
	// (probe_tick_clamp -> PadmReformulation::arm_tick_clamp): converting
	// probe ticks to seconds at the reference rate makes the truncation
	// point a race against machine speed, and on xuLarge1000-1 that race
	// alone flipped the whole B&B tree between 119 and 557 nodes
	// depending on binary layout / machine load.
	if (!highs::bilevel::core::det_effort()
	    && options.probe_tick_limit() > 0.0 && iteration_ == Count(0))
	  {
	    const Real probe_left =
	      (options.probe_tick_limit() - ticks_used())
	      / highs::bilevel::core::det_ticks_per_sec();
	    secs = std::min(secs, std::max(Real(0), probe_left));
	  }
	return secs;
      }

      /**
       *  @brief  Deterministic counterpart of the probe clamp above: the
       *          synthetic-tick allowance for the NEXT sub-solve while the
       *          progress probe is armed; 0 = unclamped.
       *
       *  Floored at one tick so an already-exhausted probe still translates
       *  into an (immediate, deterministic) interrupt rather than silently
       *  unclamping the solve.
       */
      double
      probe_tick_clamp(const Options& options) const
      {
	if (!highs::bilevel::core::det_effort()) return 0.0;
	if (options.probe_tick_limit() > 0.0 && iteration_ == Count(0))
	  return std::max(1.0, options.probe_tick_limit() - ticks_used());
	return 0.0;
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
      bool        infeasible_from_1st_;    //< Infeasibility came from the 1st model
      /// Set when the LAST sub-solve returned SUBOPTIMAL (HiGHS kUnknown),
      /// i.e. handed back a point it did not certify.  Cleared by the next
      /// OPTIMAL 1st solve.  Read by eval_bilevel_feasible (backlog 3.4).
      bool        last_solve_uncertified_ = false;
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
      SharedIncumbent* shared_incumbent_ = nullptr;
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

  // DefaultTerminator::terminate -- declared in default_terminator.hpp,
  // defined here where PadmHeuristic is complete (de-templatization note
  // there).
  inline bool
  DefaultTerminator::terminate(StatusCode& status_code,
                               const PadmHeuristic& heuristic,
                               const Options& options)
{
	// A strong-duality gap that has gone NEGATIVE is numerical trouble --
	// but "how negative counts as trouble" is not the same number as "how
	// small counts as feasible".  strong_duality_error_tol() is the
	// ACCEPTANCE threshold, and every in-tree caller tightens it to 1e-8,
	// an order of magnitude below HiGHS's own primal feasibility
	// tolerance; used as the noise threshold it turns a -1e-7 relative gap
	// from ordinary round-off into an aborted run.  Give the guard its own
	// floor: the caller may still ask for something LOOSER, never for
	// something below the tolerance the sub-solves themselves work to.
	if (heuristic.rel_strong_duality_error()
	      < - std::max(options.strong_duality_error_tol(),
			   decltype(options.strong_duality_error_tol())(1e-6)))
	  {
	    status_code = StatusCode::NUMERIC;
	    return true;
	  }

	// A NUMERIC status arriving from a sub-solve must stop the loop too.
	// It was not in the terminal list below, so a numerically failed
	// solve_1st left the loop running -- update_2nd() then built the next
	// dual block on top of a solution HiGHS had disowned.  (This became
	// reachable from BOTH blocks when the exit-code mappers were made
	// total; see backlog 3.1.)
	if (status_code == StatusCode::NUMERIC)
	  {
	    return true;
	  }

	if (heuristic.iteration() >= options.max_iteration())
	  {
	    status_code = StatusCode::MAX_ITER_REACHED;
	    return true;
	  }

	if (heuristic.penalty_parameter() > options.max_penalty_parameter())
	  {
	    status_code = StatusCode::MAX_PENALTY_PARAM_REACHED;
	    return true;
	  }

	// Progress probe.  An ADM run that has not closed a single
	// alternation is not "converging slowly" -- it has produced nothing
	// at all, and the alternation cost is dominated by two cold sub-LP
	// solves that do not get cheaper with more budget (measured: iters=0
	// at the 0.1*TL cap AND still iters=0 at 4x that cap, on 28 of the 31
	// large pure-continuous LP-LP instances where PADM returns nothing).
	// Spending the rest of the budget cannot change that, so stop and
	// leave the work to the phase's other heuristics.  Once ONE
	// alternation has landed the probe is disarmed for good: from there
	// the loop is iterating and the ordinary budget governs.
	//
	// Ticks, not seconds, for the same reason the budget above is in
	// ticks: machine speed must not decide whether a run is judged dead.
	if (options.probe_tick_limit() > 0.0
	    && heuristic.iteration() == 0
	    && heuristic.ticks_used() > options.probe_tick_limit())
	  {
	    status_code = StatusCode::MAX_ITER_REACHED;
	    return true;
	  }

	// A positive tick_limit replaces the wall-clock stop as the BUDGET:
	// ticks measure the same thing reproducibly, so machine speed cannot
	// decide how many ADM alternations run.
	if (options.tick_limit() > 0.0
	    && heuristic.ticks_used() > options.tick_limit())
	  {
	    status_code = StatusCode::TIME_LIMIT_REACHED;
	    return true;
	  }

	// ... but the wall-clock limit is a HARD stop checked whether or not
	// a tick budget is set: it is the deadline of the SOLVE this heuristic
	// runs inside, not a budget we may trade work against.  Truncate-only,
	// so runs stay reproducible wherever it does not bite.
	// (bug history + failure cases: docs/determinism.md)
	if (std::chrono::steady_clock::now() - heuristic.time_resume()
	    > options.time_limit())
	  {
	    status_code = StatusCode::TIME_LIMIT_REACHED;
	    return true;
	  }

	// A sub-solve that early-returned TIME_LIMIT (padm_reformulation's
	// kMinSolveSecs guard) must stop the loop here.  Without this the
	// terminator only exits once the wall check above fires, leaving a
	// window between "no time left to solve" (remaining <= 1e-4) and
	// "deadline passed" (elapsed > time_limit) in which the loop spins
	// through update_1st/update_2nd with instant no-op solves.
	if (status_code == StatusCode::TIME_LIMIT_REACHED)
	  {
	    return true;
	  }

	if (status_code == StatusCode::FEASIBLE_POINT_FOUND)
	  {
	    return true;
	  }

	if (status_code == StatusCode::INFEASIBILITY_DETECTED)
	  {
	    return true;
	  }

	if (status_code == StatusCode::INFEASIBLE_OR_UNBOUNDED)
	  {
	    return true;
	  }

	if (status_code == StatusCode::SECOND_PADM_UNBOUNDED)
	  {
	    return true;
	  }

	return false;
      }

  } // namespace padm_heuristic

} // namespace highs::bilevel

#endif // PADM_HEURISTIC_HEURISTIC_CCT

// Local Variables:
// mode:C++
// End:
