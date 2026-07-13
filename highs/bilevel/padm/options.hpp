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

namespace bilevel_solver
{
  namespace padm_heuristic
  {

    template<typename T_Real, typename T_IntValue, typename T_Count, typename T_Solver_Options>
    class Options:
      public util::Algo_Options<T_Real, T_IntValue, T_Count, T_Solver_Options,
				Options<T_Real, T_IntValue, T_Count, T_Solver_Options>>
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Base = util::Algo_Options<T_Real, T_IntValue, T_Count, T_Solver_Options,
				      Options<T_Real, T_IntValue, T_Count, T_Solver_Options>>;

      using Real     	   = typename Base::Real;
      using IntValue       = typename Base::IntValue;
      using Count    	   = typename Base::Count;
      using Solver_Options = typename Base::Solver_Options;

      using Time_Traits   = bilevel_solver::Time_Traits<Real>;
      using Time_Duration = typename Time_Traits::Time_Duration;
      //@}

      /**
       * @brief  Constructor.
       */
      Options():
	Base()
      { M_reset(); }

      /**
       * @brief  Initialize algorithmic options etc.
       */
      Options&
      reset()
      {
	M_reset();
	Base::reset();
	return *this;
      } // reset

      /** @name  Getter methods. */
      //@{
      Time_Duration time_limit()                   const { return M_time_limit; }
      Count	    max_iteration()		   const { return M_max_iteration; }
      Count	    max_inner_iteration()	   const { return M_max_inner_iteration; }
      Real	    strong_duality_error_tol()	   const { return M_strong_duality_error_tol; }
      Real	    penalty_param()		   const { return M_penalty_param; }
      Real	    penalty_param_update_factor()  const { return M_penalty_param_update_factor; }
      Real	    max_penalty_parameter()	   const { return M_max_penalty_parameter; }
      Real	    partial_minimum_tol()	   const { return M_partial_minimum_tol; }
      Real          terminate_first_feasible()     const { return M_terminate_first_feasible; }
      Real          rel_objective_tolerance()      const { return M_rel_objective_tolerance; }
      Count         min_unimproved_obj_iteration() const { return M_min_unimproved_obj_iteration; }
      bool          objective_cut()                const { return M_objective_cut; }
      Real          objective_cut_rel_eps()        const { return M_objective_cut_rel_eps; }
      Count         stalled_penalty_jump()         const { return M_stalled_penalty_jump; }
      bool          compute_hpr_bound()            const { return M_compute_hpr_bound; }
      bool          ipm_init()                     const { return M_ipm_init; }
      IntValue      local_improvement()            const { return M_local_improvement; }
      Real          trust_region_radius()          const { return M_trust_region_radius; }
      bool          recover_localization()         const { return M_recover_localization; }
      //@}

      /** @name  Setter methods. */
      //@{
      Options& max_iteration(IntValue max_iter)
      { M_max_iteration = max_iter;
	M_min_unimproved_obj_iteration = max_iter; return *this; }

      Options& max_inner_iteration(IntValue max_inner_iter)
      { M_max_inner_iteration = max_inner_iter; return *this; }

      Options& time_limit(const IntValue& time_limit)
      { M_time_limit = std::chrono::seconds(time_limit); return *this; }

      Options& initial_penalty_param(const Real& initial_penalty_param)
      { M_penalty_param = initial_penalty_param; return *this; }

      Options& penalty_param_update_factor(const Real& update_factor)
      { M_penalty_param_update_factor = update_factor; return *this; }

      Options& max_penalty_parameter(const Real& max_penalty_param)
      { M_max_penalty_parameter = max_penalty_param; return *this; }

      Options& strong_duality_error_tol(const Real& strong_duality_error_tol)
      { M_strong_duality_error_tol = strong_duality_error_tol; return *this; }

      Options& partial_minimum_tol(const Real& partial_minimum_tol)
      { M_partial_minimum_tol = partial_minimum_tol; return *this; }

      Options& terminate_first_feasible(bool terminate_first_feasible)
      { M_terminate_first_feasible = terminate_first_feasible; return *this; }

      Options& rel_objective_tolerance(const Real& rel_objective_tolerance)
      { M_rel_objective_tolerance = rel_objective_tolerance; return *this; }

      Options& min_unimproved_obj_iteration(const IntValue& min_unimproved_obj_iteration)
      { M_min_unimproved_obj_iteration = min_unimproved_obj_iteration; return *this; }

      Options& objective_cut(bool objective_cut)
      { M_objective_cut = objective_cut; return *this; }

      Options& objective_cut_rel_eps(const Real& objective_cut_rel_eps)
      { M_objective_cut_rel_eps = objective_cut_rel_eps; return *this; }

      Options& stalled_penalty_jump(const IntValue& stalled_penalty_jump)
      { M_stalled_penalty_jump = stalled_penalty_jump; return *this; }

      Options& compute_hpr_bound(bool compute_hpr_bound)
      { M_compute_hpr_bound = compute_hpr_bound; return *this; }

      Options& ipm_init(bool ipm_init)
      { M_ipm_init = ipm_init; return *this; }

      Options& local_improvement(IntValue local_improvement)
      { M_local_improvement = local_improvement; return *this; }

      Options& trust_region_radius(const Real& trust_region_radius)
      { M_trust_region_radius = trust_region_radius; return *this; }

      Options& recover_localization(bool recover_localization)
      { M_recover_localization = recover_localization; return *this; }
      //@}


    private:

      void
      M_reset()
      {
	M_max_iteration                = IntValue(10000);
	M_max_inner_iteration	       = IntValue(100);
	M_time_limit		       = std::chrono::seconds(300);
	M_penalty_param		       = Real(1);
	M_penalty_param_update_factor  = Real(2);
	M_max_penalty_parameter	       = Real(1e6);
	M_strong_duality_error_tol     = Real(1e-4);
	M_partial_minimum_tol	       = Real(1e-6);
	M_terminate_first_feasible     = false;
	M_rel_objective_tolerance      = Real(1e-4);
	M_min_unimproved_obj_iteration = IntValue(M_max_iteration);
	M_objective_cut                = false;
	M_objective_cut_rel_eps        = Real(1e-2);
	M_stalled_penalty_jump         = IntValue(3);
	M_compute_hpr_bound            = true;
	M_ipm_init                     = false;
	M_local_improvement            = IntValue(0);
	M_trust_region_radius          = Real(0.1);
	M_recover_localization        = true;
      } // M_reset

      /// Maximum number of iterations.
      Count M_max_iteration;

      /// Maximum number of inner loop (ADM) iterations.
      Count M_max_inner_iteration;

      /// Time limit
      Time_Duration M_time_limit;

      /// Tolerance for the error in the strong duality equation.
      Real M_strong_duality_error_tol;

      /// Tolerance for partial minimum detection
      Real M_partial_minimum_tol;

      /// Penalty start parameter
      Real M_penalty_param;

      /// Penalty parameter update factor
      Real M_penalty_param_update_factor;

      /// Max penalty parameter
      Real M_max_penalty_parameter;

      /// Bilevel feasibility check flag
      bool M_terminate_first_feasible;

      /// Objective tolerance for the upper level
      Real M_rel_objective_tolerance;

      /// Minimum number of iterations the objective must remain constant before
      /// termination is allowed although no ADM convergence is obtained
      Count M_min_unimproved_obj_iteration;

      /// Improvement phase: cut off the incumbent upper-level objective value
      /// and continue alternating instead of terminating (requires linear
      /// upper-level objective)
      bool M_objective_cut;

      /// Relative improvement required per improvement round, i.e., the cut is
      /// cu^T x + du^T y <= best_ub - eps * max(1, |best_ub|)
      Real M_objective_cut_rel_eps;

      /// After this many consecutive penalty updates with unchanged iterates,
      /// jump the penalty parameter straight to its maximum (one confirmation
      /// phase, then termination). 0 disables the jump.
      Count M_stalled_penalty_jump;

      /// Solve the HPR once for a valid lower bound before the ADM loop.
      /// Disable when a branch-and-bound host provides the bounding.
      bool M_compute_hpr_bound;

      /// Solve each model's first (cold) solve by barrier; the crossover
      /// basis then warm-starts the primal-simplex re-solves.
      bool M_ipm_init;

      /// Localize the improvement rounds: 0 = plain objective cut, 1 = box
      /// trust region around the incumbent's upper-level variables
      /// (expanded, then dropped, on infeasibility), 2 = fix the
      /// incumbent's decisive complementarity pattern (dropped on
      /// infeasibility).
      IntValue M_local_improvement;

      /// Relative trust-region radius: center +- r * max(1, |center|).
      Real M_trust_region_radius;

      /// On infeasibility under an active trust region / pattern, expand or
      /// drop the restriction and continue (true), or terminate (false).
      /// False is for node-embedded runs whose restrictions represent
      /// branching decisions: dropping them would silently turn a subtree
      /// heuristic into a full-size global run.
      bool M_recover_localization;

    }; // class Options

  } // namespace padm_heuristic

} // namespace bilevel_solver

#endif // OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
