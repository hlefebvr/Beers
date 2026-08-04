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

#include <bilevel/core/time_traits.hpp>
#include <bilevel/data/algo_options.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace padm_heuristic
  {

    template<typename T_Real, typename T_IntValue, typename T_Count, typename T_Solver_Options>
    class Options:
      public util::AlgoOptions<T_Real, T_IntValue, T_Count, T_Solver_Options,
				Options<T_Real, T_IntValue, T_Count, T_Solver_Options>>
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Base = util::AlgoOptions<T_Real, T_IntValue, T_Count, T_Solver_Options,
				      Options<T_Real, T_IntValue, T_Count, T_Solver_Options>>;

      using Real     	   = typename Base::Real;
      using IntValue       = typename Base::IntValue;
      using Count    	   = typename Base::Count;
      using SolverOptions = typename Base::SolverOptions;

      using TimeTraits   = highs::bilevel::TimeTraits<Real>;
      using TimeDuration = typename TimeTraits::TimeDuration;
      //@}

      /**
       * @brief  Constructor.
       */
      Options():
	Base()
      { reset_impl(); }

      /**
       * @brief  Initialize algorithmic options etc.
       */
      Options&
      reset()
      {
	reset_impl();
	Base::reset();
	return *this;
      } // reset

      /** @name  Getter methods. */
      //@{
      TimeDuration time_limit()                   const { return time_limit_; }
      /// > 0 replaces the wall-clock stop with a deterministic work budget
      /// (cumulative synthetic ticks across both ADM solvers).
      double       tick_limit()                   const { return tick_limit_; }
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
      Count         stalled_penalty_jump()         const { return stalled_penalty_jump_; }
      bool          compute_hpr_bound()            const { return compute_hpr_bound_; }
      bool          ipm_init()                     const { return ipm_init_; }
      IntValue      local_improvement()            const { return local_improvement_; }
      Real          trust_region_radius()          const { return trust_region_radius_; }
      bool          recover_localization()         const { return recover_localization_; }
      //@}

      /** @name  Setter methods. */
      //@{
      Options& max_iteration(IntValue max_iter)
      { max_iteration_ = max_iter;
	min_unimproved_obj_iteration_ = max_iter; return *this; }

      Options& max_inner_iteration(IntValue max_inner_iter)
      { max_inner_iteration_ = max_inner_iter; return *this; }

      Options& tick_limit(double v) { tick_limit_ = v; return *this; }
      Options& time_limit(const IntValue& time_limit)
      { time_limit_ = std::chrono::seconds(time_limit); return *this; }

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

      Options& stalled_penalty_jump(const IntValue& stalled_penalty_jump)
      { stalled_penalty_jump_ = stalled_penalty_jump; return *this; }

      Options& compute_hpr_bound(bool compute_hpr_bound)
      { compute_hpr_bound_ = compute_hpr_bound; return *this; }

      Options& ipm_init(bool ipm_init)
      { ipm_init_ = ipm_init; return *this; }

      Options& local_improvement(IntValue local_improvement)
      { local_improvement_ = local_improvement; return *this; }

      Options& trust_region_radius(const Real& trust_region_radius)
      { trust_region_radius_ = trust_region_radius; return *this; }

      Options& recover_localization(bool recover_localization)
      { recover_localization_ = recover_localization; return *this; }
      //@}


    private:

      void
      reset_impl()
      {
	max_iteration_                = IntValue(10000);
	max_inner_iteration_	       = IntValue(100);
	time_limit_		       = std::chrono::seconds(300);
	tick_limit_		       = 0.0;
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
	stalled_penalty_jump_         = IntValue(3);
	compute_hpr_bound_            = true;
	ipm_init_                     = false;
	local_improvement_            = IntValue(0);
	trust_region_radius_          = Real(0.1);
	recover_localization_        = true;
      } // reset_impl

      /// Maximum number of iterations.
      Count max_iteration_;

      /// Maximum number of inner loop (ADM) iterations.
      Count max_inner_iteration_;

      /// Time limit
      TimeDuration time_limit_;
      double       tick_limit_ = 0.0;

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

      /// After this many consecutive penalty updates with unchanged iterates,
      /// jump the penalty parameter straight to its maximum (one confirmation
      /// phase, then termination). 0 disables the jump.
      Count stalled_penalty_jump_;

      /// Solve the HPR once for a valid lower bound before the ADM loop.
      /// Disable when a branch-and-bound host provides the bounding.
      bool compute_hpr_bound_;

      /// Solve each model's first (cold) solve by barrier; the crossover
      /// basis then warm-starts the primal-simplex re-solves.
      bool ipm_init_;

      /// Localize the improvement rounds: 0 = plain objective cut, 1 = box
      /// trust region around the incumbent's upper-level variables
      /// (expanded, then dropped, on infeasibility), 2 = fix the
      /// incumbent's decisive complementarity pattern (dropped on
      /// infeasibility).
      IntValue local_improvement_;

      /// Relative trust-region radius: center +- r * max(1, |center|).
      Real trust_region_radius_;

      /// On infeasibility under an active trust region / pattern, expand or
      /// drop the restriction and continue (true), or terminate (false).
      /// False is for node-embedded runs whose restrictions represent
      /// branching decisions: dropping them would silently turn a subtree
      /// heuristic into a full-size global run.
      bool recover_localization_;

    }; // class Options

  } // namespace padm_heuristic

} // namespace highs::bilevel

#endif // OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
