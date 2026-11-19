// -----------------------------------------------------------------------------
/// @file
/// @brief  Solution handling methods for bilevel problems.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_SOLUTION_HANDLER_H
#define UTIL_SOLUTION_HANDLER_H 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <iostream>
#include <cmath> // std::fabs

#include <beers/data/default_exception.hpp>
#include <beers/data/solver_parameters.hpp>
#include <beers/data/highs_model_ops.h>
#include <beers/data/instance_data.h>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------


namespace beers
{
  namespace util
  {

    /**
     * @brief  Static solution handling class.
     */
    struct SolutionHandler
    {

      /** @name  Type definitions. */
      //@{
      using Real      = double;
      using IntValue  = int;
      using Index     = int;
      using Dimension = int;
      using Count     = int;

      using RealVector  = std::vector<double>;
      using IndexVector = std::vector<int>;
      using CharVector  = std::vector<char>;

      using InstanceData = beers::util::InstanceData;
      //@}

      /**
       *  @brief  Delete empty constructor.
       */
      SolutionHandler() = delete;


      /**
       *  @brief A getter of the (polished) current solution.
       */
      static
      void
      solution(RealVector& solution,
	       Highs& model,
	       const InstanceData& data,
	       IntValue solution_number=0, // solution number
	       bool polish=true,
	       Real int_feas_tol=1e-5,
	       Real feasibility_tol=1e-6,
	       Real bound_polishing_tol=1e-12);

      /**
       *  @brief Evaluate the lower level strong duality error of the given model.
       *         This evaluation is only correct, if y = -mu holds!!
       *  @param  data                The instance data.
       *  @param  solution            The solution vector.
       *  @param  first_dual_var_idx  The idx of the first dual variable.
       */
      static
      Real
      strong_duality_error(const InstanceData& data,
			   const RealVector& solution,
			   Index first_dual_var_idx); // strong_duality_error


      /**
       *  @brief Evaluate the lower level objective value.
       *  @param  data      The instance data.
       *  @param  solution  The current solution.
       */
      static
      Real
      lower_level_objective_value(const InstanceData& data,
				  const RealVector& solution); // lower_level_objective_value
      //@} // solution evaluation methods.

    }; // struct SolutionHandler

  } // namespace util
} // namespace beers

#endif // UTIL_SOLUTION_HANDLER_H

// Local Variables:
// mode:C++
// End:
