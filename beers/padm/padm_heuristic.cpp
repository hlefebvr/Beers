// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for PadmHeuristic (see padm_heuristic.h): the
///         penalty-ADM alternation driver (reset/solve/resume, penalty update,
///         improvement rounds, HPR bound, strong-duality/feasibility
///         evaluation, exit-code mapping).  One-line accessors stay inline in
///         the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/padm/padm_heuristic.h>

namespace beers
{
  namespace padm_heuristic
  {
PadmHeuristic::PadmHeuristic(Problem& problem)
	: problem_(problem),
	  terminator_(),
	  initial_solution_time_(Real(0)),
	  solution_time_(Real(0)),
	  subsolver_time_(Real(0))
      {
	reset();
      }

void
PadmHeuristic::reset()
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
	stalled_out_              = false;
	solution_at_penalty_update_.clear();
	confirmations_skipped_    = Count(0);
      }

void
PadmHeuristic::solve(const Options& options)
      {
	time_start_ = std::chrono::steady_clock::now();
	configure(options);

	problem_.build_models();
	// Note: at this point the objective functions are empty

	resume(options);

      }

void
PadmHeuristic::resume(const Options& options)
      {
	time_resume_ = std::chrono::steady_clock::now();
	// Deterministic counterpart of time_resume_: the work already done by
	// the two ADM solvers, so ticks_used() measures THIS run only.
	ticks_resume_ = problem_.synthetic_ticks();

	// generate a feasible start solution for the 2nd problem
	if (!warmstart_1st_.empty())
	  {
	    // externally provided primal warm start: seed the 1st-block
	    // solution and open the alternation with the 2nd (dual) problem,
	    // i.e. compute exact lower-level duals for the seeded x first
	    problem_.seed_1st_solution(warmstart_1st_);
	    problem_.update_2nd();
	    MIPSolverExitCode initial_exit_code = problem_.solve_2nd(remaining_time(options), solve_tick_clamp(options));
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
	    MIPSolverExitCode initial_exit_code = problem_.solve_2nd(remaining_time(options), solve_tick_clamp(options));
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
	// phase 1
	problem_.use_primal_simplex();


	while (!terminator_.terminate(status_code_, *this, options))
	  {
	    // update and solve 1st PADM problem
	    problem_.update_1st(penalty_parameter_);
	    TimePoint solver_time_start = std::chrono::steady_clock::now();
	    MIPSolverExitCode exit_code_1st = problem_.solve_1st(remaining_time(options), solve_tick_clamp(options));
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
	    MIPSolverExitCode exit_code_2nd = problem_.solve_2nd(remaining_time(options), solve_tick_clamp(options));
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
	    if (options.record_warm_state() && iteration_ == Count(1))
	      problem_.save_warm_state();

	    // log this iteration
	    solution_time_ = std::chrono::steady_clock::now() - time_resume_;

	    if (!act_on_iterate(options) && first_model_unchanged())
	      {
		// The 1st block's next costs are its last ones, so the next 1st
		// model is this one (nothing else edits a block or the penalty
		// inside a run, except where the loop acts): the next alternation
		// would solve both blocks on the models they were just solved on,
		// return the same points and see the partial minimum.  Count it as made, after the checks the
		// loop runs before an alternation, with the evaluation it would
		// have produced (the same objective: one more unimproved
		// iteration), and act on the partial minimum now.
		if (terminator_.terminate(status_code_, *this, options))
		  break;
		++unimproved_obj_iteration_;
		is_partial_minimum_ = true;
		iterates_dist_ = Real(0);
		iterates_dist_valid_ = true;
		++iteration_;
		++inner_iteration_;
		++confirmations_skipped_;
		act_on_iterate(options);
	      }
	  }

	// Which limit ended the loop, before the improvement tail below
	// rewrites a time-out into FEASIBLE_POINT_FOUND: the stop flag, the
	// tick budget (spent), a sub-solve's non-time stop (iteration limit,
	// cutoff, out of memory, an interrupt without the flag, ...: OTHER),
	// or the wall (a time-out with ticks to spare -- the run's time limit,
	// the -t deadline or a sub-solve's wall limit fired first).  Without a
	// tick budget every time-out is the budget itself, never "wall".
	stop_limit_ = StopLimit::NONE;
	if (status_code_ == StatusCode::TIME_LIMIT_REACHED)
	  {
	    if (stop_requested())
	      stop_limit_ = StopLimit::STOP_FLAG;
	    else if (options.tick_limit() > 0.0
		     && ticks_used() < tick_budget(options))
	      stop_limit_ = (last_exit_code_ == MIPSolverExitCode::TIME_LIMIT
			     || last_exit_code_ == MIPSolverExitCode::OPTIMAL
			     || last_exit_code_ == MIPSolverExitCode::SUBOPTIMAL)
		? StopLimit::WALL : StopLimit::OTHER;
	    else
	      stop_limit_ = StopLimit::TICKS;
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
	    //    this bound;
	    // 3. a cut is actually in force (improvement_rounds_ > 0).
	    // (full argument + fire-rate measurement: docs/heuristics.md)
	    if (status_code_ == StatusCode::INFEASIBILITY_DETECTED
	    	&& infeasible_from_1st_
	    	&& improvement_rounds_ > Count(0))
	      {
		lower_bound_ = has_lower_bound_
		  ? std::max(lower_bound_, last_cut_rhs_) : last_cut_rhs_;
		has_lower_bound_ = true;
		out() << "[padm] Objective cut renders the HPR infeasible: "
			  << "incumbent is eps-optimal (lower bound "
			  << lower_bound_ << ")." << std::endl;
	      }
	    else
	      {
		out() << "[padm] Improvement phase ended (" << exit_msg(status_code_)
			  << "). Returning incumbent." << std::endl;
	      }
	    status_code_ = StatusCode::FEASIBLE_POINT_FOUND;
	    ul_objective_value_ = best_upper_bound_;
	    ul_objective_str_ = std::to_string(ul_objective_value_);
	  }

	time_end_ = std::chrono::steady_clock::now();
	solution_time_ = time_end_ - time_resume_;
	total_time_ = time_end_ - time_start_;

      }

void
PadmHeuristic::warmstart_2nd(const RealVector& duals)
      {
	warmstart_2nd_ = duals;
      }

void
PadmHeuristic::warmstart_1st(const RealVector& primals)
      {
	warmstart_1st_ = primals;
      }

std::string
PadmHeuristic::exit_msg(StatusCode exit_code)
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
      }

void
PadmHeuristic::configure(const Options& options)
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
	debug_ = ::beers::util::beers_env_on("BEERS_PADM_DEBUG", false);
      }

StatusCode
PadmHeuristic::padm_1st_exit_code_to_status_code(MIPSolverExitCode exit_code)
      {
	last_exit_code_ = exit_code;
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
	    out() << "[padm] WARNING: 1st PADM only solved to suboptimality!" << std::endl;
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
	  case MIPSolverExitCode::MEMORY_STOP:
	  case MIPSolverExitCode::INPROGRESS:
	    return StatusCode::TIME_LIMIT_REACHED;
	  }
	// Unreachable for any value of the enum; a stop rather than a throw so
	// a future code added to MIPSolverExitCode cannot cost an incumbent.
	return StatusCode::TIME_LIMIT_REACHED;
      }

StatusCode
PadmHeuristic::padm_2nd_exit_code_to_status_code(MIPSolverExitCode exit_code)
      {
	last_exit_code_ = exit_code;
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
	    out() << "[padm] WARNING: 2nd PADM only solved to suboptimality!" << std::endl;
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
	  case MIPSolverExitCode::MEMORY_STOP:
	  case MIPSolverExitCode::INPROGRESS:
	    return StatusCode::TIME_LIMIT_REACHED;
	  }
	return StatusCode::TIME_LIMIT_REACHED;
      }

void
PadmHeuristic::eval_objective_values()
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

void
PadmHeuristic::eval_relative_strong_duality_error()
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

void
PadmHeuristic::eval_bilevel_feasible()
      {
	is_bilevel_feasible_ = (std::fabs(rel_strong_duality_error_) <= strong_duality_error_tol_);
	// The gap alone is a certificate only because the 1st block is the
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
	    out() << "[padm] WARNING: discarding an uncertified iterate whose "
			 "strong-duality gap looks feasible but whose 1st "
			 "model is primal infeasible by "
		      << problem_.first_model_primal_infeasibility()
		      << std::endl;
	    is_bilevel_feasible_ = false;
	  }
      }

void
PadmHeuristic::eval_best_upper_bound()
      {
	if (is_bilevel_feasible_ && (ul_objective_value_ < best_upper_bound_))
	  {
	    best_upper_bound_ = ul_objective_value_;
	    // keep the (primal, dual) pair of the best feasible iterate: the
	    // improvement phase moves past it, and an embedding caller needs
	    // the matching duals to assemble a KKT-space point
	    incumbent_solution_ = problem_.solution_1st();
	    incumbent_solution_2nd_ = problem_.solution_2nd();
	  }
      }

void
PadmHeuristic::compute_hpr_bound_(const Options& options)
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
	    out() << "[padm] HPR lower bound skipped: the 1st model is "
			 "restricted (objective cut and/or imposed "
			 "integrality), so its optimum is not a bound."
		      << std::endl;
	    return;
	  }
	problem_.update_1st(Real(0));
	TimePoint solver_time_start = std::chrono::steady_clock::now();
	MIPSolverExitCode exit_code = problem_.solve_1st(remaining_time(options), solve_tick_clamp(options));
	subsolver_time_ += std::chrono::steady_clock::now() - solver_time_start;

	switch (exit_code)
	  {
	  case MIPSolverExitCode::OPTIMAL:
	    problem_.eval_upper_level_objective_value();
	    lower_bound_ = problem_.ul_objective_value();
	    has_lower_bound_ = true;
	    out() << "[padm] HPR lower bound: " << lower_bound_ << std::endl;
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
	    out() << "[padm] HPR relaxation provides no lower bound (solver status "
		      << IntValue(exit_code) << ")." << std::endl;
	    break;
	  }
      }

void
PadmHeuristic::begin_improvement_round()
      {
	// Cut against the best incumbent known, this run's own or an external
	// one (set_external_incumbent).  The former localization layers
	// (relative x box / fixed complementarity pattern) were removed
	// 2026-08-10 as measured no-op-or-loss, which also makes the
	// eps-optimality certificate unconditional.
	// (measurements + rationale: docs/heuristics.md)
	Real cut_base = best_upper_bound_;
	if (external_incumbent_ < cut_base)
	  cut_base = external_incumbent_;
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
	out() << "[padm] Improvement round " << improvement_rounds_
		  << ": cutting off incumbent " << cut_base
		  << " (objective cut <= " << cut_rhs << ")." << std::endl;
      }

bool
PadmHeuristic::act_on_iterate(const Options& options)
      {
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
		if (!is_partial_minimum_)
		  {
		    out() << "[padm] Terminate with first bilevel feasible point."  << std::endl;
		  }
		status_code_ = StatusCode::FEASIBLE_POINT_FOUND;
	      }
	    return true;
	  }
	// feasible point found and objective function is stable long enough
	if (is_bilevel_feasible_
	    && unimproved_obj_iteration_ >= options.min_unimproved_obj_iteration())
	  {
	    if (objective_cut_enabled_)
	      {
		begin_improvement_round();
	      }
	    else
	      {
		out() << "[padm] Objective does not improve. Terminate." << std::endl;
		status_code_ = StatusCode::FEASIBLE_POINT_FOUND;
	      }
	    return true;
	  }
	// otherwise no feasible point is found that satisfies termination criteria
	// thus, update penalty parameter if necessary
	if (is_partial_minimum_
	    || inner_iteration_ >= options.max_inner_iteration())
	  {
	    update_penalty_parameter(options);
	    inner_iteration_ = Count(0);
	    return true;
	  }
	return false;
      }

bool
PadmHeuristic::first_model_unchanged() const
      {
	// The 1st block's next model is its last one when its next costs,
	// built from the 2nd block's point now, are exactly its last costs;
	// both last answers must be certified solves.
	return !last_solve_uncertified_
	  && problem_.first_costs_repeat(penalty_parameter_);
      }

void
PadmHeuristic::eval_partial_minimum()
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

void
PadmHeuristic::update_penalty_parameter(const Options& options)
      {
	// stall detection: compare the settled iterate with the one at the
	// previous penalty update
	if (options.stalled_penalty_stop() > Count(0)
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

	    // The run stops here.  Its iterate ignored the last updates: a
	    // larger penalty only rescales an objective whose minimiser
	    // already stands.  The run used to jump to the maximum penalty and
	    // run a confirmation phase there; in the root census (326 cells,
	    // seeds 0-2) that phase followed 1234 stalls and found a point
	    // after none of them.  Without a point it could also run away: on
	    // neos-1337307_0_100 the 1st-block re-solve at the maximum penalty
	    // (costs 1.6e10, 17 orders above the absolute dual tolerance)
	    // refactored every 2.3 pivots on dual sign errors for the whole
	    // budget.  With a point it cost nw04-0.100000 8.6 s of root PADM.
	    // (docs/heuristics.md, "PADM penalty stall")
	    if (stalled_penalty_updates_ >= options.stalled_penalty_stop())
	      {
		out() << "[padm] Iterate ignored " << stalled_penalty_updates_
			  << " consecutive penalty updates. Stop." << std::endl;
		stalled_out_ = true;
		++penalty_updates_;
		return;
	      }
	  }

	penalty_parameter_ = penalty_param_update_factor_ * penalty_parameter_;
	++penalty_updates_;
      }

PadmHeuristic::Real
PadmHeuristic::remaining_time(const Options& options)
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
	// Under BEERS_DETERMINISTIC the clamp is enforced in TICKS instead
	// (solve_tick_clamp -> the work limit of PadmBlock::solve): converting
	// probe ticks to seconds at the reference rate makes the truncation
	// point a race against machine speed, and on xuLarge1000-1 that race
	// alone flipped the whole B&B tree between 119 and 557 nodes
	// depending on binary layout / machine load.
	if (!beers::core::det_effort()
	    && options.probe_tick_limit() > 0.0 && iteration_ == Count(0))
	  {
	    const Real probe_left =
	      (options.probe_tick_limit() - ticks_used())
	      / beers::core::det_ticks_per_sec();
	    secs = std::min(secs, std::max(Real(0), probe_left));
	  }
	return secs;
      }

double
PadmHeuristic::solve_tick_clamp(const Options& options) const
      {
	if (!beers::core::det_effort()) return 0.0;
	double clamp = 0.0;
	if (options.probe_tick_limit() > 0.0 && iteration_ == Count(0))
	  clamp = std::max(1.0, options.probe_tick_limit() - ticks_used());
	// Every block solve, the run's remaining tick budget (times
	// clamp_factor): a solve already over it is interrupted at once (floor
	// 1 tick) and the terminator's tick check then ends the run, exactly as
	// on tick_limit today.
	if (options.clamp_every_solve() && options.tick_limit() > 0.0)
	  {
	    const double left = std::max(1.0, options.clamp_factor()
					 * (tick_budget(options) - ticks_used()));
	    clamp = clamp > 0.0 ? std::min(clamp, left) : left;
	  }
	return clamp;
      }

  } // namespace padm_heuristic
} // namespace beers
