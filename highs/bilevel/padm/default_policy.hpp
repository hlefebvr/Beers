// -----------------------------------------------------------------------------
/// @file
/// @brief  Default policy for the PADM heuristic bilevel solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURSITIC_DEFAULT_POLICY_CCT
#define PADM_HEURSITIC_DEFAULT_POLICY_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <bilevel/padm/default_visitor.hpp>
#include <bilevel/padm/default_terminator.hpp>
#include <bilevel/padm/options.hpp>
#include <bilevel/core/empty_heuristic.hpp>
#include <bilevel/core/subsolver.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    /**
     *  @struct  Policy
     *
     *  @brief  The default PADM heursitic solver policy.
     *
     *  The user only has to specify the type of the problem.
     */
    template<class Problem>
    struct Default_Policy
    {
      using T_Problem = Problem;

      using Real           = typename T_Problem::Real;
      using IntValue       = typename T_Problem::IntValue;
      using Index          = typename T_Problem::Index;
      using Dimension      = typename T_Problem::Dimension;
      using Count          = typename T_Problem::Count;
      using Solver_Options = typename T_Problem::Solver_Options;

      // These are the default values
      using T_Start_Heuristic = highs::bilevel::Empty_Heuristic<Problem>;
      using T_Terminator      = highs::bilevel::padm_heuristic::Default_Terminator;
      using T_Options         = highs::bilevel::padm_heuristic::Options<Real, IntValue, Count, Solver_Options>;
      using T_Subsolver       = highs::bilevel::Subsolver<Problem>;
      using T_Visitor         = highs::bilevel::padm_heuristic::Default_Visitor;

    }; // struct Default_Policy
  } // namespace padm_heuristic
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_DEFAULT_POLICY_CCT

// Local Variables:
// mode:C++
// End:
