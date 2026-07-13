// -----------------------------------------------------------------------------
/// @file
/// @brief  Abstract base class for a bilevel problem representation.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PROBLEM_CCT
#define PROBLEM_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <iostream>

#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>
#include <bilevel/data/solver_options.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{
  /**
   * @brief Abstract problem class.
   *
   * This abstract class defines the interface that is required by the solver.
   *
   */
  template<typename T_Real, typename T_IntValue, typename T_Dimension, typename T_Count, typename T_Solver_Options>
  class Problem
  {
  public:

    /** @name  Type definitions. */
    //@{
    using Real      	 = T_Real;      //< all real-valued objects like objective_value, coeffs, etc.
    using IntValue  	 = T_IntValue;  //< integer values like parameters, etc.
    using Dimension 	 = T_Dimension; //< type of the variable and constraint dimensions
    using Count     	 = T_Count;     //< counts for nonzeros, iterations, and so forth.
    using Index     	 = Dimension;   //< Index <= Dimension, thous the type should match
    using Solver_Options = T_Solver_Options; //< type of the options for underlying solver

    using Real_Vector     = std::vector<Real>;
    using Index_Vector    = std::vector<Index>;
    using Count_Vector    = std::vector<Count>;
    using Char_Vector     = std::vector<char>;
    using String_Vector   = std::vector<std::string>;

    using Sparse_Matrix   = util::Sparse_Matrix<Real, Dimension, Count>;
    using Sparse_Vector   = util::Sparse_Vector<Real, Dimension, Count>;
    using Variable_Vector = util::Variable_Vector<Real, Dimension, Count>;
    //@}

    /**
     *  @brief  Constructor.
     */
    Problem() {};

    virtual void configure(const Solver_Options& solver_options, bool solver_output=true, bool parameter_output=true) = 0;


    /** @name  Accessor for scalar data. */
    //@{
    virtual Count num_qnzs()		  const = 0;
    virtual Real obj_val()                const = 0;
    virtual Real best_bound()		  const = 0;
    virtual std::string mip_solver()      const = 0;
    //@}
  private:

  }; // class Problem
} // namespace bilevel_solver

#endif // PROBLEM_CCT

// Local Variables:
// mode:C++
// End:
