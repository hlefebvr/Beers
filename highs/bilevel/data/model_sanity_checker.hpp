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

namespace highs::bilevel
{
  namespace util
  {

    struct ModelSanityChecker
    {

      /** @name  Type definitions. */
      //@{
      using Real      = double;
      using IntValue  = int;
      using Index     = int;
      using Dimension = int;
      using Count     = int;

      using IndexVector = std::vector<int>;

      using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;
      //@}

      /**
       *  @brief  Delete empty constructor.
       */
      ModelSanityChecker() = delete;

      /**
       *  @brief Checker for the internal book keeping
       */
      static
      bool
      sizes_are_sane(const Highs& model,
		     const InstanceData& data)
      {
	return (data.num_primal_vars == ::highs::bilevel::util::hgs_num_vars(model))
	  && (data.num_primal_constraints == ::highs::bilevel::util::hgs_num_constrs(model));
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

    }; // struct ModelSanityChecker

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_MODEL_SANITY_CHECKER_CCT

// Local Variables:
// mode:C++
// End:
