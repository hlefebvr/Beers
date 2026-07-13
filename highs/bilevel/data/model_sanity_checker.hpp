// -----------------------------------------------------------------------------
/// @file
/// @brief  Model Sanity Checker Methods for bilevel problem.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_MODEL_SANITY_CHECKER_CCT
#define UTIL_MODEL_SANITY_CHECKER_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <iostream>

#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

// @todo: check somewhere that matrix Gl is definit!

namespace highs::bilevel
{
  namespace util
  {

    struct Model_Sanity_Checker
    {

      /** @name  Type definitions. */
      //@{
      using Real      = double;
      using IntValue  = int;
      using Index     = int;
      using Dimension = int;
      using Count     = int;

      using Index_Vector = std::vector<int>;

      using Instance_Data = highs::bilevel::util::Instance_Data<double, int, int>;
      //@}

      /**
       *  @brief  Delete empty constructor.
       */
      Model_Sanity_Checker() = delete;

      /**
       *  @brief Checker for the internal book keeping
       */
      static
      bool
      sizes_are_sane(const Highs& model,
		     const Instance_Data& data)
      {
	return (data.num_primal_vars == ::highs::bilevel::util::hgs_num_vars(model))
	  && (data.num_primal_constraints == ::highs::bilevel::util::hgs_num_constrs(model));
      }

      /**
       *  @brief Checker for the linking vars integrality condition
       */
      static
      bool
      linking_vars_all_integer(const Highs& model,
			       const Index_Vector& linking_vars_idxs)
      {
	for (Index var_idx : linking_vars_idxs)
	  {
	    const char var_type = ::highs::bilevel::util::hgs_vtype(model, var_idx);
	    if (var_type != ::highs::bilevel::util::hgs_integer() && var_type != ::highs::bilevel::util::hgs_binary())
	      {
		std::cout << "Linking Variables are not integer.\n";
		return false;
	      }
	  }
	return true;
      }

      /**
       *  @brief Checker for the linking vars boundedness condition
       */
      static
      bool
      linking_vars_all_bounded(const Highs& model,
			       const Index_Vector& linking_vars_idxs)
      {
	for (Index var_idx : linking_vars_idxs)
	  {
	    Real lb = ::highs::bilevel::util::hgs_lb(model, var_idx);
	    Real ub = ::highs::bilevel::util::hgs_ub(model, var_idx);
	    if (lb == -::highs::bilevel::util::hgs_infinity())
	      {
		std::cout << "Linking Variables are not bounded from below.\n";
		return false;
	      }
	    if (ub == ::highs::bilevel::util::hgs_infinity())
	      {
		std::cout << "Linking Variables are not bounded from above.\n";
		return false;
	      }
	    if (lb <= -10000.0)
	      {
		std::cout << "LB of linking variable is lower than -10.000.\n";
		return false;
	      }
	    if (ub >= 10000.0)
	      {
		std::cout << "UB of linking variable is greater than 10.000.\n";
		return false;
	      }
	  }
	return true;
      }

      /**
       *  @brief Checker for the linking vars boundedness condition
       */
      static
      bool
      linking_vars_greater_equal_zero(const Highs& model,
				      const Index_Vector& linking_vars_idxs)
      {
	for (Index var_idx : linking_vars_idxs)
	  {
	    Real lb = ::highs::bilevel::util::hgs_lb(model, var_idx);
	    if (lb < 0.0)
	      {
		std::cout << "Linking Variables are not bounded by 0.0.\n";
		return false;
	      }
	  }
	return true;
      }

      /**
       *  @brief Checker for the linear constraints condition
       */
      static
      bool
      constraints_all_linear(const Highs& model)
      {
	const bool is_qcp = ::highs::bilevel::util::hgs_is_qcp(model);
	if (is_qcp)
	  {
	    std::cout << "Model has quadratic constraints.\n";
	    return false;
	  }
	return true;
      }

      /**
       *  @brief Checker for inequalities sense
       */
      static
      bool
      inequalities_have_correct_sense(const Highs& model,
				      Dimension ul_num_primal_constraints,
				      Dimension ll_num_primal_constraints)
      {
	for (Index constr_idx = 0; constr_idx < Index(ul_num_primal_constraints); ++constr_idx)
	  {
	    if (::highs::bilevel::util::hgs_constr_sense(model, constr_idx) == ::highs::bilevel::util::hgs_less_equal())
	      {
		std::cout << "Upper level constraint has wrong sense: <" << std::endl;
		return false;
	      }
	  }
	for (Index constr_idx = Index(ul_num_primal_constraints);
	     constr_idx < Index(ul_num_primal_constraints + ll_num_primal_constraints);
	     ++constr_idx)
	  {
	    if (::highs::bilevel::util::hgs_constr_sense(model, constr_idx) == ::highs::bilevel::util::hgs_greater_equal())
	      {
		std::cout << "Lower level constraint has wrong sense: >" << std::endl;
		return false;
	      }
	  }
	return true;
      }

      /**
       *  @brief Checker for the upper level variables.
       */
      static
      bool
      ul_vars_all_continuous(const Highs& model,
			     Dimension ul_num_primal_vars)
      {
	for (Index var_idx = 0; var_idx < Index(ul_num_primal_vars); ++var_idx)
	  {
	    const char var_type = ::highs::bilevel::util::hgs_vtype(model, var_idx);
	    if (var_type != ::highs::bilevel::util::hgs_continuous())
	      {
		std::cout << "Upper level variables are not continuous.\n";
		return false;
	      }
	  }
	return true;
      }

      /**
       *  @brief Checker for the upper level variables.
       */
      static
      bool
      ul_vars_all_non_negative(const Highs& model,
			       Dimension ul_num_primal_vars)
      {
	for (Index var_idx = 0; var_idx < Index(ul_num_primal_vars); ++var_idx)
	  {
	    const Real lb = ::highs::bilevel::util::hgs_lb(model, var_idx);
	    if (lb < 0.0)
	      {
		std::cout << "Upper level variable is not bounded by zero.\n";
		return false;
	      }
	  }
	return true;
      }

      /**
       *  @brief Checker for the lower level variables.
       */
      static
      bool
      ll_vars_all_continuous(const Highs& model,
			     Dimension ul_num_primal_vars,
			     Dimension ll_num_primal_vars)
      {
	for (Index var_idx = Index(ul_num_primal_vars);
	     var_idx < Index(ul_num_primal_vars + ll_num_primal_vars);
	     ++var_idx)
	  {
	    const char var_type = ::highs::bilevel::util::hgs_vtype(model, var_idx);
	    if (var_type != ::highs::bilevel::util::hgs_continuous() ) // || var_type == ::highs::bilevel::util::hgs_binary())
	      {
		std::cout << var_idx << " has type " << var_type << std::endl;
		std::cout << "Lower level variables are not continuous.\n";
		return false;
	      }
	  }
	return true;
      }

      /**
       *   @brief Checker whether all variables are non-negative.
       */
      static
      bool
      all_variables_non_negative(const Highs& model, Dimension num_vars)
      {
	for (Index var_idx=0; var_idx < Index(num_vars); ++var_idx)
	  {
	    const Real lb = ::highs::bilevel::util::hgs_lb(model, var_idx);
	    if (lb < 0.0)
	      {
		std::cerr << "Variable " << var_idx << " has lower bound " << var_idx << std::endl;
		return false;
	      }
	  }
	return true;
      }

      /**
       *   @brief Checker whether all constraints are inequalities.
       */
      static
      bool
      all_constraints_inequalities(const Highs& model, Dimension num_constraints)
      {
	for (Index constraint_idx=0; constraint_idx < Index(num_constraints); ++constraint_idx)
	  {
	    if (::highs::bilevel::util::hgs_constr_sense(model, constraint_idx) == ::highs::bilevel::util::hgs_equal())
	      {
		std::cerr << "Constraint " << constraint_idx << " is equality." << std::endl;
		return false;
	      }
	  }
	return true;
      }

    }; // struct Model_Sanity_Checker

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_MODEL_SANITY_CHECKER_CCT

// Local Variables:
// mode:C++
// End:
