// -----------------------------------------------------------------------------
/// @file
/// @brief  Default policy for the HiGHS standalone LP-LP bilevel solver.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_DEFAULT_POLICY_CCT
#define HIGHS_BILEVEL_DEFAULT_POLICY_CCT 1

#include <bilevel/core/options.hpp>
#include <bilevel/core/default_visitor.hpp>

namespace bilevel_solver
{
  namespace highs_bilevel
  {
    template<class T_Problem>
    struct Default_Policy
    {
      using Problem = T_Problem;
      using Options = highs_bilevel::Options<typename Problem::Real,
                                             typename Problem::Count>;
      using Visitor = Default_Visitor;
    };

  } // namespace highs_bilevel
} // namespace bilevel_solver

#endif // HIGHS_BILEVEL_DEFAULT_POLICY_CCT
