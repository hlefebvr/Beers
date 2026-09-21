// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for SolutionHandler (see solution_handler.h):
///         KKT solution extraction, the strong-duality error and the
///         lower-level objective value.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/data/solution_handler.h>

namespace highs::bilevel
{
  namespace util
  {
void
SolutionHandler::solution(RealVector& solution,
	       Highs& model,
	       const InstanceData& data,
	       IntValue solution_number, // solution number
	       bool polish,
	       Real int_feas_tol,
	       Real feasibility_tol,
	       Real bound_polishing_tol)
      {
	// HiGHS has no solution-pool query: only the incumbent is available.
	// Say so instead of silently returning it for k > 0 (the old
	// SOLUTION_NUMBER parameter mapped to no HiGHS option at all).
	if (solution_number != 0)
	  std::cerr << "[solution-handler] warning: solution pool not "
	               "supported by HiGHS; returning the incumbent instead "
	               "of solution " << solution_number << "\n";

	// query solution from the Highs model
	for (Index idx = 0; idx < ::highs::bilevel::util::hgs_num_vars(model); ++idx)
	  solution[idx] = ::highs::bilevel::util::hgs_x(model, idx);

	// polish the solution
	if (!polish) return;

	// polish integer linking variables
	for (Index linking_var_idx : data.linking_vars_idxs)
	  {
	    char varType = ::highs::bilevel::util::hgs_vtype(model, linking_var_idx);
	    if (varType == ::highs::bilevel::util::hgs_integer() || varType == ::highs::bilevel::util::hgs_binary())
	      {
		Real solution_value = solution[linking_var_idx];
		Real integer_diff = std::fabs(solution_value - std::round(solution_value));
		if (integer_diff > int_feas_tol)
		  {
		    std::cout << "WARNING! Linking variable " << linking_var_idx
			      << " violates integer feasibility tolerance. Polish anyway."
			      << std::endl;
		  }
		solution[linking_var_idx] = std::round(solution_value);
	      }
	  }

	// polish lower level variables to bounds
	for (Index var_idx : data.ll_var_with_lb_idxs)
	  {
	    Real solution_value = solution[var_idx];
	    Real lb_diff = solution_value - ::highs::bilevel::util::hgs_lb(model, var_idx);
	    // polish to lower bound
	    if (lb_diff < -feasibility_tol)
	      {
		std::cout << "WARNING! Lower level variable " << var_idx
			  << " violates feasibility tolerance to lower bound."
			  << " Skip polishing." << std::endl;
	      }
	    else if (std::fabs(lb_diff) <= bound_polishing_tol)
	      {
		solution[var_idx] = ::highs::bilevel::util::hgs_lb(model, var_idx);
	      }
	  }
	for (Index var_idx : data.ll_var_with_ub_idxs)
	  {
	    Real solution_value = solution[var_idx];
	    Real ub_diff = ::highs::bilevel::util::hgs_ub(model, var_idx) - solution_value;
	    if (ub_diff < -feasibility_tol)
	      {
		std::cout << "WARNING! Lower level variable " << var_idx
			  << " violates feasibility tolerance to upper bound."
			  << " Skip polishing." << std::endl;
	      }
	    else if (std::fabs(ub_diff) <= bound_polishing_tol)
	      {
		solution[var_idx] = ::highs::bilevel::util::hgs_ub(model, var_idx);
	      }
	  }
      }

SolutionHandler::Real
SolutionHandler::strong_duality_error(const InstanceData& data,
			   const RealVector& solution,
			   Index first_dual_var_idx)
      {
      	Real strong_duality_error = 0;

	// - * y^T * G_l * y
	for (Count pos = 0; pos < data.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = solution[data.Gl.row(pos)];
	    const Real y_r = solution[data.Gl.col(pos)];
	    strong_duality_error -= y_l * data.Gl.value(pos) * y_r;
	  }

      	// - d_l^T * y
      	for (Count pos = 0; pos < data.dl.num_nonzeros(); ++pos)
      	  {
      	    const Real d = data.dl.value(pos); // d_l
      	    const Real y = solution[data.dl.index(pos)]; // y
      	    strong_duality_error -= d * y;
      	  }

      	// b^T * \lambda
      	for (Count pos = 0; pos < data.b.num_nonzeros(); ++pos)
      	  {
      	    const Real b_entry =  data.b.value(pos); // b
      	    const Index lambda_index = first_dual_var_idx +
      	      data.b.index(pos) - data.ul_num_primal_constraints;
      	    const Real lambda = solution[lambda_index];
      	    strong_duality_error += b_entry*lambda;
      	  }

      	// - x_L^T * C^T * lambda
      	for (Count pos = 0; pos < data.C.num_nonzeros(); ++pos)
      	  {
      	    // C^T -> change column and row
      	    const Index row_idx = data.C.col(pos);
      	    const Index col_idx = data.C.row(pos);
      	    const Real c_ij = data.C.value(pos);
      	    const Real x = solution[row_idx];
      	    const Index lambda_idx = first_dual_var_idx + col_idx - data.ul_num_primal_constraints;
      	    const Real lambda = solution[lambda_idx];
      	    strong_duality_error -= x * c_ij * lambda;
      	  }

      	// - y.lb^T * lambda_lower + y.ub^T * lambda_upper
      	for (Index ll_var_with_lb_count = 0;
      	     ll_var_with_lb_count < data.ll_num_var_with_lb;
      	     ++ll_var_with_lb_count)
      	  {
      	    const Index primal_var_idx = data.ll_var_with_lb_idxs[ll_var_with_lb_count];
      	    const Index dual_var_idx =
      	      first_dual_var_idx + data.lb_dual_pos(ll_var_with_lb_count);
      	    const Real coeff = data.primal_vars.lb(primal_var_idx);
      	    const Real var_value = solution[dual_var_idx];
      	    strong_duality_error -= coeff * var_value;
      	  }
      	for (Index ll_var_with_ub_count = 0;
      	     ll_var_with_ub_count < data.ll_num_var_with_ub;
      	     ++ll_var_with_ub_count)
      	  {
      	    const Index primal_var_idx = data.ll_var_with_ub_idxs[ll_var_with_ub_count];
      	    const Index dual_var_idx =
      	      first_dual_var_idx + data.ub_dual_pos(ll_var_with_ub_count);
      	    const Real coeff = data.primal_vars.ub(primal_var_idx);
      	    const Real var_value = solution[dual_var_idx];
      	    strong_duality_error += coeff * var_value;
      	  }

	return strong_duality_error;

      }

SolutionHandler::Real
SolutionHandler::lower_level_objective_value(const InstanceData& data,
				  const RealVector& solution)
      {
	Real lower_level_obj_val = 0;

	// 0.5 * y^T * G_l * y
	for (Count pos = 0; pos < data.Gl.num_nonzeros(); ++pos)
	  {
	    const double y_l = solution[data.Gl.row(pos)];
	    const double y_r = solution[data.Gl.col(pos)];
	    lower_level_obj_val += 0.5 * y_l * data.Gl.value(pos) * y_r;
	  }

	// d_l^T * y
	for (Count pos = 0; pos < data.dl.num_nonzeros(); ++pos)
	  {
	    const Real d = data.dl.value(pos); // d_l
	    const Real y = solution[data.dl.index(pos)]; // y
	    lower_level_obj_val += d * y;
	  }
	return lower_level_obj_val;
      }

  } // namespace util
} // namespace highs::bilevel
