// -----------------------------------------------------------------------------
/// @file
/// @brief  Solution checker methods for Gurobi bilevel problems.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_SOLUTION_CHECKER_CCT
#define UTIL_SOLUTION_CHECKER_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <iostream>
#include <fstream>
#include <cmath>

#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/default_exception.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------


namespace bilevel_solver
{
  namespace util
  {

    /**
     * @brief  Static solution checker class.
     */
    template<class Problem>
    struct Solution_Checker
    {

      /** @name  Type definitions. */
      //@{
      using Real      = typename Problem::Real;
      using Index     = typename Problem::Index;

      using Model_Interface = typename Problem::Model_Interface;

      using Index_Vector = typename Problem::Index_Vector;
      using Real_Vector  = typename Problem::Real_Vector;
      using Char_Vector  = typename Problem::Char_Vector;

      using Variable_Vector = typename Problem::Variable_Vector;
      using Sparse_Matrix   = typename Problem::Sparse_Matrix;
      using Sparse_Vector   = typename Problem::Sparse_Vector;

      using Model_Builder    = typename Problem::Model_Builder;
      using Instance_Data    = typename Problem::Instance_Data;
      using Solution_Handler = typename Problem::Solution_Handler;
      //@}

      /**
       *  @brief  Delete empty constructor.
       */
      Solution_Checker() = delete;

      /**
       *  @brief  Check if the strong duality error is small enough.
       *  @param  data                The instance data.
       *  @param  solution            The current solution.
       *  @param  first_dual_var_idx  The idx of the first dual variable.
       *  @param  sd_tolerance        The desired relative tolerance.
       */
      static
      bool
      check_relative_sd_error(const Instance_Data& data,
			      const Real_Vector& solution,
			      Index first_dual_var_idx,
			      Real sd_tolerance)
      {
	Real sd_error   = Solution_Handler::strong_duality_error(data, solution, first_dual_var_idx);
	Real ll_obj_val = Solution_Handler::lower_level_objective_value(data, solution);

	Real rel_sd_error = 42;
	if (fabs(ll_obj_val) < 1e-6)
	  {
	    rel_sd_error = sd_error;
	  }
	else
	  {
	    rel_sd_error = (sd_error / fabs(ll_obj_val));
	  }
	if (rel_sd_error > sd_tolerance)
	  {
	    std::cout << std::scientific;
	    std::cout << "Rel. SD-Error: " << rel_sd_error << std::endl;
	    return false;
	  }

	return true;
      } // check_relative_sd_error


      /**
       *  @brief  Check KKT complimentarity.
       *
       *  Per-part test: a pair is violated only if BOTH the slack and the
       *  dual are meaningfully nonzero, i.e. min(|slack|, |dual|) > tol.
       *  This matches how the solvers enforce the disjunction (one side is
       *  fixed to zero, which the LP holds within its feasibility
       *  tolerance), so the accepted set equals the union of the branching
       *  leaves.  The former product test |slack * dual| > tol is
       *  scale-sensitive in both directions: a correct optimum with an
       *  exactly-zero slack represented at LP tolerance (~1e-5 on rows with
       *  1e5 coefficients) next to a legitimately huge dual (~1e6) trips it
       *  (observed: general20-20-10-20-20-4 flagged "Numerical trouble" on
       *  CPLEX's correct optimum), while a pair with both sides ~1e-4 --
       *  which no branching leaf contains -- passes it.
       *
       *  @param  model                The gurobi model (needed to get the slacks)
       *  @param  data                 The instance data.
       *  @param  solution             The solution that needs to be checked.
       *  @param  first_dual_var_idx   The first dual variable index.
       *  @param  comp_tol             The tolerance for complementarity.
       */
      static
      bool
      check_complementarity(const Model_Interface& model,
			    const Instance_Data& data,
			    const Real_Vector& solution,
			    Index first_dual_var_idx,
			    Real comp_tol = 1e-6)
      {
	auto violated = [&](Real slack, Real dual, const char* kind) -> bool
	  {
	    Real violation = std::min(fabs(slack), fabs(dual));
	    if (violation <= comp_tol)
	      return false;
	    std::cout << std::scientific;
	    std::cout << "Complementarity violation (" << kind
		      << "): min(|slack|, |dual|) = " << violation
		      << " (slack = " << slack << ", dual = " << dual << ")"
		      << std::endl;
	    return true;
	  };

	// complementarity for ll constraints
	for (Index constr_idx = Index(data.ul_num_primal_constraints);
	     constr_idx < Index(data.num_primal_constraints);
	     ++constr_idx)
	  {
	    Real slack = model.Slack(constr_idx);
	    Index dual_var_idx = first_dual_var_idx + constr_idx - data.ul_num_primal_constraints;
	    if (violated(slack, solution[dual_var_idx], "constraint"))
	      return false;
	  }

	// complementarity for lower bounds of ll vars.
	// The bound duals are created one per entry of ll_var_with_lb_idxs /
	// ll_var_with_ub_idxs (see Model_Builder), i.e. packed by LIST
	// POSITION.  The former ordinal-based indexing
	// (ll_primal_var_idx - ul_num_primal_vars) is only correct when every
	// lower-level variable carries the bound; with a strict subset (e.g.
	// general20-20-10-20-20-4: 10 of 40 vars have an upper bound) it read
	// unrelated variables as "the dual" and reported spurious violations.
	Index bound_dual_pos = 0;
	for (Index ll_primal_var_idx : data.ll_var_with_lb_idxs)
	  {
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      bound_dual_pos++;
	    Real lb = model.LB(ll_primal_var_idx);
	    Real var_slack = solution[ll_primal_var_idx] - lb;
	    if (violated(var_slack, solution[dual_var_idx], "var lower bound"))
	      return false;
	  }

	// complementarity for upper bounds of ll vars
	bound_dual_pos = 0;
	for (Index ll_primal_var_idx : data.ll_var_with_ub_idxs)
	  {
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      data.ll_num_var_with_lb + bound_dual_pos++;
	    Real ub = model.UB(ll_primal_var_idx);
	    Real var_slack = solution[ll_primal_var_idx] - ub;
	    if (violated(var_slack, solution[dual_var_idx], "var upper bound"))
	      return false;
	  }

	return true;
      } // check_complementarity

    }; // struct Solution_Checker

  } // namespace util
} // namespace bilevel_solver

#endif // UTIL_SOLUTION_CHECKER_CCT

// Local Variables:
// mode:C++
// End:
