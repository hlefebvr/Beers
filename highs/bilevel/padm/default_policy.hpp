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

namespace bilevel_solver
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
      using T_Start_Heuristic = bilevel_solver::Empty_Heuristic<Problem>;
      using T_Terminator      = bilevel_solver::padm_heuristic::Default_Terminator;
      using T_Options         = bilevel_solver::padm_heuristic::Options<Real, IntValue, Count, Solver_Options>;
      using T_Subsolver       = bilevel_solver::Subsolver<Problem>;
      using T_Visitor         = bilevel_solver::padm_heuristic::Default_Visitor;

    }; // struct Default_Policy
  } // namespace padm_heuristic
} // namespace bilevel_solver

#endif // PADM_HEURISTIC_DEFAULT_POLICY_CCT

// Local Variables:
// mode:C++
// End:
