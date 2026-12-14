// -----------------------------------------------------------------------------
/// @file
/// @brief  An LP-LP bilevel PADM heuristic solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_PADM_HEURISTIC_H
#define PADM_HEURISTIC_PADM_HEURISTIC_H 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <vector>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <limits>
#include <cstdlib>

#include <beers/core/det_effort.hpp>
#include <beers/core/time_traits.hpp>
#include <beers/data/env_flag.hpp>
#include <beers/data/mip_solver_exit_codes.hpp>
#include <beers/data/pbc.hpp>
#include <beers/data/default_exception.hpp>
#include <beers/padm/padm_reformulation.h>
#include <beers/padm/options.hpp>
#include <beers/padm/default_terminator.hpp>
#include <beers/padm/status_codes.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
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

      using Options = beers::padm_heuristic::Options;

      using RealVector  = typename Problem::RealVector;
      using IndexVector = typename Problem::IndexVector;

      using TimeTraits   = beers::TimeTraits;
      using TimePoint    = typename TimeTraits::TimePoint;
      using TimeDuration = typename TimeTraits::TimeDuration;
      //@}

      /**
       *  @brief  Constructor.
       *
       *  @param  problem  The padm problem
       */
      explicit
      PadmHeuristic(Problem& problem);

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
      reset(); // reset

      /**
       * @brief  Apply the heuristic.
       *
       *  @param  options  Solver options.
       */
      void
      solve(const Options& options); // solve

      /**
       *  @brief  Main method for the iteration of the heuristic.
       *
       *  @param  options   Solver options.
       */
      void
      resume(const Options& options); // resume

      /**
       *  @brief  Continue a run that paused (StopLimit::PAUSE): the ADM loop
       *          goes on from its last iterate and penalty, without the
       *          warm starts of the first call.  `options` carries the
       *          budgets of this part of the run (ticks counted from here).
       */
      void
      continue_run(const Options& options);

      /** @name  Getter for scalar data. */
      //@{
      Count         iteration()                 const { return iteration_; }
      /// The run passed Options::pause_tick_limit() after an alternation of
      /// this resume: the pause condition, read by the terminator between
      /// block solves.
      bool          pause_due(const Options& options) const
      {
	return options.pause_tick_limit() > 0.0 && !mid_alternation_
	  && iteration_ > iteration_at_resume_
	  && ticks_used() >= options.pause_tick_limit();
      }
      StatusCode   status_code()               const { return status_code_; }
      Real          rel_strong_duality_error()  const { return rel_strong_duality_error_; }
      Real          best_upper_bound()          const { return best_upper_bound_; }
      Real          penalty_parameter()         const { return penalty_parameter_; }
      Count         penalty_updates()           const { return penalty_updates_; }
      /// The iterate ignored Options::stalled_penalty_stop() consecutive
      /// penalty updates; the terminator ends the run as
      /// MAX_PENALTY_PARAM_REACHED.
      bool          stalled_out()               const { return stalled_out_; }
      TimePoint    time_resume()               const { return time_resume_; }
      /// Deterministic work consumed since resume() -- the tick analogue
      /// of (now - time_resume()).
      double       ticks_used()                 const
      { return problem_.synthetic_ticks() - ticks_resume_; }
      /// The run's tick budget: Options::tick_limit(), lowered to
      /// Options::point_tick_limit() once the run holds a point of its own.
      double       tick_budget(const Options& options) const
      {
	return options.tick_limit() > 0.0 && options.point_tick_limit() > 0.0
	    && !incumbent_solution_.empty()
	  ? std::min(options.tick_limit(), options.point_tick_limit())
	  : options.tick_limit();
      }
      Count         improvement_rounds()        const { return improvement_rounds_; }
      RealVector   primal_solution()           const
      { return incumbent_solution_.empty() ? solution_1st_prev_ : incumbent_solution_; }
      const RealVector& incumbent_solution_2nd() const { return incumbent_solution_2nd_; }
      /// The instance's external stop request (PadmReformulation::set_stop_flag).
      bool          stop_requested()            const { return problem_.stop_requested(); }
      /// Which limit ended the last resume() on a time-out (NONE: it ended
      /// otherwise).  WALL only with a tick budget set: a wall limit (the
      /// run's time limit, the -t deadline, a sub-solve's time limit) fired
      /// while ticks were left, so the result depends on timing.  OTHER: a
      /// sub-solve's non-time stop (iteration limit, cutoff, out of memory,
      /// an interrupt without the stop flag) with ticks left.
      enum class StopLimit { NONE, TICKS, WALL, STOP_FLAG, OTHER, PAUSE };
      StopLimit     stop_limit()                const { return stop_limit_; }
      static const char* stop_limit_name(StopLimit l)
      {
        return l == StopLimit::TICKS ? "ticks"
             : l == StopLimit::WALL ? "wall"
             : l == StopLimit::STOP_FLAG ? "stop"
             : l == StopLimit::OTHER ? "other"
             : l == StopLimit::PAUSE ? "pause" : "none";
      }
      //@}

      /**
       *  @brief  Warm-start the ADM loop from an external dual point.
       *
       *  The values seed the 2nd-block (dual) solution, so the loop starts
       *  with update_1st() instead of the cold initial solve of the 2nd
       *  problem. Must be called before solve().
       */
      void
      warmstart_2nd(const RealVector& duals);

      /**
       *  @brief  Warm-start the ADM loop from an external primal point.
       *
       *  The values seed the 1st-block (primal) solution; the alternation
       *  then opens with the 2nd (dual) problem, computing exact lower-level
       *  duals for the seeded x. Takes precedence over warmstart_2nd().
       */
      void
      warmstart_1st(const RealVector& primals);

      /**
       *  @brief  An incumbent objective known from outside this run.
       *
       *  The improvement-round objective cut is taken against
       *  min(this run's own best, ub), so a run that follows an earlier
       *  engine of the same chain cuts below that engine's point too.
       */
      void set_external_incumbent(Real ub) { external_incumbent_ = ub; }

      /**
       * @brief  Exit message of iteration
       *
       * @return  std::string  Returns the Solver exit code
       */
      static std::string
      exit_msg(StatusCode exit_code); // exit_msg


    private:

      /**
       *  @brief  Configuring the Solver with respect to the given options.
       *
       *  @tparam  Options  Solver options type.
       *
       *  @param  options  Solver options.
       */
      // @TK same here, no template ?
      void configure(const Options& options);

      /**
       *  @brief  Convert exit code of the first PADM problem to algorithm's status code.
       *
       *  TOTAL by construction.  These mappers used to throw out of resume()
       *  on any code they did not name, and every in-tree caller catches that
       *  throw by returning an EMPTY candidate -- so an incumbent already
       *  standing in best_upper_bound_ was silently discarded because the LAST
       *  sub-solve came back with an unlisted status.  hgs_status can produce
       *  LOADED (kNotset), ITERATION_LIMIT, SOLUTION_LIMIT, CUTOFF
       *  (kObjectiveBound) and USER_OBJ_LIMIT (kObjectiveTarget) in addition to the codes named
       *  below, and none of those is a fault: they all mean "the sub-solver
       *  stopped early without a certified optimum", which is a reason to end
       *  the alternation and KEEP what the run already has.
       */
      StatusCode
      padm_1st_exit_code_to_status_code(MIPSolverExitCode exit_code);

      /**
       *  @brief  Convert exit code of the second PADM problem to algorithm's status code.
       *
       *  Total, for the same reason as the 1st-model mapper above.
       */
      StatusCode
      padm_2nd_exit_code_to_status_code(MIPSolverExitCode exit_code);



      /**
       *  @brief  Evalution of the upper level objective function value
       */
      void
      eval_objective_values();

      /**
       *  @brief  Evaluation of the error in the strong duality equation
       */
      void
      eval_relative_strong_duality_error();

      /**
       *  @brief  Check if point is bilevel feasible.
       */
      void
      eval_bilevel_feasible();

      void
      eval_best_upper_bound();

      /**
       *  @brief  Compute the HPR lower bound.
       *
       *  Solves the 1st PADM problem with the pure upper-level objective
       *  (penalty parameter 0). Its feasible set is exactly the HPR, so the
       *  optimal value is a valid lower bound on the bilevel optimal value.
       */
      void
      compute_hpr_bound_(const Options& options);

      /**
       *  @brief  Start an improvement round.
       *
       *  Cut off the incumbent upper-level objective value in the 1st PADM
       *  problem and continue alternating instead of terminating. The penalty
       *  parameter is reset to its initial value since the feasible region of
       *  the 1st problem has changed.
       */
      void
      begin_improvement_round();


      /**
       *  @brief  Check if partial minimum is reached.
       */
      void
      eval_partial_minimum();


      /**
       *  @brief  Update the penalty parameter.
       *
       *  If the iterate has not responded to several consecutive penalty
       *  updates, the run stops (stalled_out()) instead of ramping through
       *  the remaining doublings.  It used to jump to the maximum penalty
       *  and run one confirmation phase there: that phase never found a
       *  point, and on costs scaled by the maximum penalty its 1st-block
       *  re-solve can stall for the whole budget (docs/heuristics.md,
       *  "PADM penalty stall").
       */
      void
      update_penalty_parameter(const Options& options);

      /**
       *  @brief  Compute Remaining time.
       */
      Real
      remaining_time(const Options& options);

      /**
       *  @brief  Deterministic counterpart of the probe clamp above: the
       *          synthetic-tick allowance for the NEXT sub-solve while the
       *          progress probe is armed, and under
       *          Options::clamp_every_solve() on every solve the run's
       *          remaining tick budget times Options::clamp_factor() (the
       *          smaller of the two); 0 = unclamped.
       *
       *  Floored at one tick so an already-exhausted allowance still
       *  translates into an (immediate, deterministic) interrupt rather
       *  than silently unclamping the solve.
       */
      double
      solve_tick_clamp(const Options& options) const;

      /**
       * @brief  Data passed to Visitor at each event point.
       */

      /// Progress-line sink: std::cout, or a buffer-less stream that drops
      /// everything under Options::quiet().  Per instance, so concurrent
      /// runs never share stream state.
      std::ostream&
      out() { return quiet_ ? null_out_ : std::cout; }

      /// The relaxed (and successively tightened) linear bilevel problem
      Problem& problem_;

      bool         quiet_ = false;
      StopLimit    stop_limit_ = StopLimit::NONE;
      MIPSolverExitCode last_exit_code_ = MIPSolverExitCode::OPTIMAL; //< last sub-solve
      std::ostream null_out_{nullptr};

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
      bool        stalled_out_ = false;     //< See stalled_out()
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

      /// See set_external_incumbent (+inf = none).  Set via the setter after
      /// construction, so not touched by reset().
      Real external_incumbent_ = std::numeric_limits<Real>::infinity();

      /** @name  Time measurement. */
      //@{
      TimePoint time_start_;
      TimePoint time_resume_;
      double       ticks_resume_ = 0.0;
      Count        iteration_at_resume_ = Count(0);  //< iteration_ at resume()
      /// Between an alternation's 1st-block solve and its end: a pause is
      /// taken only between alternations.
      bool         mid_alternation_ = false;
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

	// A stalled-out run (update_penalty_parameter) ends exactly as one
	// whose penalty passed the maximum.
	if (heuristic.penalty_parameter() > options.max_penalty_parameter()
	    || heuristic.stalled_out())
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

	// A pause (Options::pause_tick_limit): the run stops between block
	// solves and continue_run takes it up later.
	if (heuristic.pause_due(options))
	  {
	    status_code = StatusCode::TIME_LIMIT_REACHED;
	    return true;
	  }

	// A positive tick_limit replaces the wall-clock stop as the BUDGET:
	// ticks measure the same thing reproducibly, so machine speed cannot
	// decide how many ADM alternations run.
	if (options.tick_limit() > 0.0
	    && heuristic.ticks_used() > heuristic.tick_budget(options))
	  {
	    status_code = StatusCode::TIME_LIMIT_REACHED;
	    return true;
	  }

	// External stop request (PadmReformulation::set_stop_flag): the
	// caller no longer needs this run.  Reported as a time-out, so an
	// improvement phase still returns the incumbent it holds.
	if (heuristic.stop_requested())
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

} // namespace beers

#endif // PADM_HEURISTIC_HEURISTIC_CCT

// Local Variables:
// mode:C++
// End:
