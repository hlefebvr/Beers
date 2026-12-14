// -----------------------------------------------------------------------------
/// @file
/// @brief  Options for the MIQP-QP bilevel solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_OPTIONS_CCT
#define PADM_HEURISTIC_OPTIONS_CCT 1

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

#include <beers/core/time_traits.hpp>
#include <beers/data/hgs_options.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{
  namespace padm_heuristic
  {

    class Options
    {
    public:

      /** @name  Type definitions. */
      //@{
      // (The former util::AlgoOptions CRTP base was a relict: its ONE member,
      // solver_options_, had no reader anywhere.  Deleted with the templates.)
      using Real     	   = double;
      using IntValue       = int;
      using Count    	   = int;
      using SolverOptions = beers::util::HGSOptions;

      using TimeTraits   = beers::TimeTraits;
      using TimeDuration = typename TimeTraits::TimeDuration;
      //@}

      /**
       * @brief  Constructor.
       */
      Options()
      { reset_impl(); }

      /**
       * @brief  Initialize algorithmic options etc.
       */
      Options&
      reset()
      {
	reset_impl();
	return *this;
      } // reset

      /** @name  Getter methods. */
      //@{
      TimeDuration time_limit()                   const { return time_limit_; }
      /// > 0 replaces the wall-clock stop with a deterministic work budget
      /// (cumulative synthetic ticks across both ADM solvers).
      double       tick_limit()                   const { return tick_limit_; }
      /// > 0: once the run holds a point of its own, its tick budget falls
      /// to min(tick_limit(), this) (PadmHeuristic::tick_budget).  The root
      /// run of a MIP 1st block started without a point sets it to the
      /// budget a run with a point gets: the no-point allowance buys a first
      /// point, not the improvement rounds after it.
      double       point_tick_limit()             const { return point_tick_limit_; }
      /// > 0: the run pauses (StopLimit::PAUSE) once this many ticks are
      /// spent since the resume and at least one ADM alternation of the
      /// resume has completed; PadmHeuristic::continue_run picks it up
      /// where it stopped.  Checked between block solves only, so a pause
      /// never cuts a solve.  The root run of a MIP 1st block is paced this
      /// way by the work of the solve around it (KktHeuristics).
      double       pause_tick_limit()             const { return pause_tick_limit_; }
      /// > 0 arms a PROGRESS probe: if the run has not completed a single ADM
      /// alternation once this many ticks are spent, it never will within any
      /// budget we would grant, so abort instead of spending the rest.
      ///
      /// Measured on the 31 large pure-continuous LP-LP instances where PADM
      /// returns nothing: 28 of them report iters=0 at the 0.1*TL cap AND
      /// still iters=0 at 4x that cap -- the two cold sub-LP solves alone
      /// exceed any budget.  The probe must not be too tight, though: the
      /// runs that DO succeed reach iters=2 only at 15-25s of a 30s cap
      /// (sing44_0_100 19.1s, sing326_0_100 18.6s, co-100_0_100 22.3s,
      /// nursesched-medium-hint03_0_100 25.5s), so the probe measures only
      /// "did the FIRST alternation land", never how many followed.
      double       probe_tick_limit()             const
      { return probe_tick_limit_; }
      Count	    max_iteration()		   const { return max_iteration_; }
      Count	    max_inner_iteration()	   const { return max_inner_iteration_; }
      Real	    strong_duality_error_tol()	   const { return strong_duality_error_tol_; }
      Real	    penalty_param()		   const { return penalty_param_; }
      Real	    penalty_param_update_factor()  const { return penalty_param_update_factor_; }
      Real	    max_penalty_parameter()	   const { return max_penalty_parameter_; }
      Real	    partial_minimum_tol()	   const { return partial_minimum_tol_; }
      Real          terminate_first_feasible()     const { return terminate_first_feasible_; }
      Real          rel_objective_tolerance()      const { return rel_objective_tolerance_; }
      Count         min_unimproved_obj_iteration() const { return min_unimproved_obj_iteration_; }
      bool          objective_cut()                const { return objective_cut_; }
      Real          objective_cut_rel_eps()        const { return objective_cut_rel_eps_; }
      Count         stalled_penalty_stop()         const { return stalled_penalty_stop_; }
      bool          compute_hpr_bound()            const { return compute_hpr_bound_; }
      /// Suppress the run's std::cout progress lines.  The root heuristics
      /// normally swallow them through a CoutSilencer on the calling
      /// thread; a run on another thread (the root PADM lanes) must not
      /// write the process-global std::cout at all.
      bool          quiet()                        const { return quiet_; }
      /// Tick-clamp EVERY LP block solve to the run's remaining tick budget
      /// (tick_limit() minus the ticks used), not only the probe's first
      /// alternation, so the tick budget -- never the wall -- is what ends
      /// the run.  For the root PADM lanes and, under BEERS_DETERMINISTIC,
      /// the serial root path and node PADM (whose only wall stop there is
      /// the global deadline; see clamp_factor() for how hard it bites on
      /// node PADM).  On the serial root path it used to be off, so that a
      /// block solve crossing the budget would finish and only then be
      /// judged; one such solve ran 298 s on a 15 s budget
      /// (docs/determinism.md, "Root-PADM work budget").  A MIP
      /// 1st block cannot be tick-clamped (PadmReformulation::solve_1st)
      /// and keeps its wall time limit, so it is not bounded by it.
      bool          clamp_every_solve()            const { return clamp_every_solve_; }
      /// Record the instance's warm state after the run's first ADM
      /// iteration (PadmReformulation::save_warm_state), for a later run on
      /// the same instance that must not depend on how this one ended.
      bool          record_warm_state()            const { return record_warm_state_; }
      /// Multiplier on the remaining budget that clamp_every_solve() grants
      /// each block solve: a solve is interrupted once it has spent
      /// clamp_factor() x (tick_limit() minus the ticks used at its start).
      /// 1 (default) makes the budget bind inside the solve.  A larger
      /// factor is a SAFETY clamp: a block solve that today finishes a
      /// little past the budget still finishes (and is judged by the
      /// terminator afterwards), while a runaway
      /// solve is still stopped.  Ignored unless clamp_every_solve().
      double        clamp_factor()                 const { return clamp_factor_; }
      //@}

      /** @name  Setter methods. */
      //@{
      /// NOTE, deliberately kept: this also assigns
      /// `min_unimproved_obj_iteration_`, which is what `reset_impl()` does
      /// too.  Decoupling it would leave that option at the reset default
      /// (10000) while `max_iteration` is 200, making the stability-based
      /// stop STRICTLY MORE unreachable than the coupling makes it, and no
      /// caller sets it independently.  See backlog 3.7 (PARKED).
      Options& max_iteration(IntValue max_iter)
      { max_iteration_ = max_iter;
	min_unimproved_obj_iteration_ = max_iter; return *this; }

      Options& max_inner_iteration(IntValue max_inner_iter)
      { max_inner_iteration_ = max_inner_iter; return *this; }

      Options& tick_limit(double v) { tick_limit_ = v; return *this; }
      Options& point_tick_limit(double v) { point_tick_limit_ = v; return *this; }
      Options& pause_tick_limit(double v) { pause_tick_limit_ = v; return *this; }

      /// > 0 aborts the run if NO ADM alternation has completed by the time
      /// this many ticks are spent.  See probe_tick_limit().
      Options& probe_tick_limit(double v)
      { probe_tick_limit_ = v; return *this; }
      /// Seconds.  TWO overloads on purpose: `std::chrono::seconds` has an
      /// INTEGRAL representation, so the IntValue form silently truncated
      /// every sub-second cap to 0 -- and 0 makes `remaining_time()` return 0,
      /// which makes every sub-solve return TIME_LIMIT at once (solve_1st /
      /// solve_2nd both short-circuit on `time_limit <= kMinSolveSecs`).
      /// Callers were only avoiding that through `std::max(Real(1), ...)`
      /// guards at the call sites.  The Real overload stores the duration at
      /// full precision, so `time_limit(Real(0.5))` means half a second.
      /// Existing `time_limit(IntValue(n))` call sites keep the integral
      /// overload by exact match and are unchanged.
      Options& time_limit(const IntValue& time_limit)
      { time_limit_ = std::chrono::seconds(time_limit); return *this; }
      Options& time_limit(const Real& seconds)
      { time_limit_ = TimeDuration(seconds); return *this; }

      Options& initial_penalty_param(const Real& initial_penalty_param)
      { penalty_param_ = initial_penalty_param; return *this; }

      Options& penalty_param_update_factor(const Real& update_factor)
      { penalty_param_update_factor_ = update_factor; return *this; }

      Options& max_penalty_parameter(const Real& max_penalty_param)
      { max_penalty_parameter_ = max_penalty_param; return *this; }

      Options& strong_duality_error_tol(const Real& strong_duality_error_tol)
      { strong_duality_error_tol_ = strong_duality_error_tol; return *this; }

      Options& partial_minimum_tol(const Real& partial_minimum_tol)
      { partial_minimum_tol_ = partial_minimum_tol; return *this; }

      Options& terminate_first_feasible(bool terminate_first_feasible)
      { terminate_first_feasible_ = terminate_first_feasible; return *this; }

      Options& rel_objective_tolerance(const Real& rel_objective_tolerance)
      { rel_objective_tolerance_ = rel_objective_tolerance; return *this; }

      Options& min_unimproved_obj_iteration(const IntValue& min_unimproved_obj_iteration)
      { min_unimproved_obj_iteration_ = min_unimproved_obj_iteration; return *this; }

      Options& objective_cut(bool objective_cut)
      { objective_cut_ = objective_cut; return *this; }

      Options& objective_cut_rel_eps(const Real& objective_cut_rel_eps)
      { objective_cut_rel_eps_ = objective_cut_rel_eps; return *this; }

      Options& stalled_penalty_stop(const IntValue& stalled_penalty_stop)
      { stalled_penalty_stop_ = stalled_penalty_stop; return *this; }

      Options& compute_hpr_bound(bool compute_hpr_bound)
      { compute_hpr_bound_ = compute_hpr_bound; return *this; }


      Options& quiet(bool quiet)
      { quiet_ = quiet; return *this; }

      Options& clamp_every_solve(bool v)
      { clamp_every_solve_ = v; return *this; }
      Options& record_warm_state(bool v)
      { record_warm_state_ = v; return *this; }

      /// See clamp_factor(); values below 1 are treated as 1.
      Options& clamp_factor(double v)
      { clamp_factor_ = v < 1.0 ? 1.0 : v; return *this; }

      //@}


    private:

      void
      reset_impl()
      {
	max_iteration_                = IntValue(10000);
	max_inner_iteration_	       = IntValue(100);
	time_limit_		       = std::chrono::seconds(300);
	tick_limit_		       = 0.0;
	point_tick_limit_	       = 0.0;
	pause_tick_limit_	       = 0.0;
	probe_tick_limit_	       = 0.0;
	penalty_param_		       = Real(1);
	penalty_param_update_factor_  = Real(2);
	max_penalty_parameter_	       = Real(1e6);
	strong_duality_error_tol_     = Real(1e-4);
	partial_minimum_tol_	       = Real(1e-6);
	terminate_first_feasible_     = false;
	rel_objective_tolerance_      = Real(1e-4);
	min_unimproved_obj_iteration_ = IntValue(max_iteration_);
	objective_cut_                = false;
	objective_cut_rel_eps_        = Real(1e-2);
	stalled_penalty_stop_         = IntValue(3);
	compute_hpr_bound_            = true;
	quiet_                        = false;
	clamp_every_solve_            = false;
	record_warm_state_            = false;
	clamp_factor_                 = 1.0;
      } // reset_impl

      /// Maximum number of iterations.
      Count max_iteration_;

      /// Maximum number of inner loop (ADM) iterations.
      Count max_inner_iteration_;

      /// Time limit
      TimeDuration time_limit_;
      double       tick_limit_ = 0.0;
      double       point_tick_limit_ = 0.0;
      double       pause_tick_limit_ = 0.0;
      double       probe_tick_limit_ = 0.0;

      /// Tolerance for the error in the strong duality equation.
      Real strong_duality_error_tol_;

      /// Tolerance for partial minimum detection
      Real partial_minimum_tol_;

      /// Penalty start parameter
      Real penalty_param_;

      /// Penalty parameter update factor
      Real penalty_param_update_factor_;

      /// Max penalty parameter
      Real max_penalty_parameter_;

      /// Bilevel feasibility check flag
      bool terminate_first_feasible_;

      /// Objective tolerance for the upper level
      Real rel_objective_tolerance_;

      /// Minimum number of iterations the objective must remain constant before
      /// termination is allowed although no ADM convergence is obtained
      Count min_unimproved_obj_iteration_;

      /// Improvement phase: cut off the incumbent upper-level objective value
      /// and continue alternating instead of terminating (requires linear
      /// upper-level objective)
      bool objective_cut_;

      /// Relative improvement required per improvement round, i.e., the cut is
      /// cu^T x + du^T y <= best_ub - eps * max(1, |best_ub|)
      Real objective_cut_rel_eps_;

      /// After this many consecutive penalty updates with unchanged iterates
      /// the run stops (PadmHeuristic::stalled_out). 0 disables the stop.
      Count stalled_penalty_stop_;

      /// Solve the HPR once for a valid lower bound before the ADM loop.
      /// Disable when a branch-and-bound host provides the bounding.
      bool compute_hpr_bound_;

      /// No std::cout output (see quiet()).
      bool quiet_;

      /// Tick-clamp every block solve (see clamp_every_solve()).
      bool clamp_every_solve_;

      /// Remaining-budget multiplier of that clamp (see clamp_factor()).
      double clamp_factor_;

      /// See record_warm_state().
      bool record_warm_state_;

    }; // class Options

  } // namespace padm_heuristic

} // namespace beers

#endif // OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
