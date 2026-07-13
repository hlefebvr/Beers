// -----------------------------------------------------------------------------
/// @file
/// @brief  Traits for the MIQP-QP bilevel solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef TRAITS_CCT
#define TRAITS_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <bilevel/core/time_traits.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{

  /**
   *  @struct  Traits
   *
   *  @tparam  The solver policy type.
   *
   *  @brief  The solver traits.
   */
  template<class Policy>
  struct TraitsBase
  {
    using Problem         = typename Policy::T_Problem;
    using Start_Heuristic = typename Policy::T_Start_Heuristic;
    using Terminator      = typename Policy::T_Terminator;
    using Options         = typename Policy::T_Options;
    using Subsolver       = typename Policy::T_Subsolver;
    using Visitor         = typename Policy::T_Visitor;

    using Real           = typename Problem::Real;
    using IntValue       = typename Problem::IntValue;
    using Index          = typename Problem::Index;
    using Dimension      = typename Problem::Dimension;
    using Count          = typename Problem::Count;
    using Solver_Options = typename Problem::Solver_Options;

    using Real_Vector  = typename Problem::Real_Vector;
    using Index_Vector = typename Problem::Index_Vector;

    using Time_Traits    = bilevel_solver::Time_Traits<Real>;
    using Time_Point     = typename Time_Traits::Time_Point;
    using Time_Duration  = typename Time_Traits::Time_Duration;

  }; // struct Traits<Policy>

} // namespace bilevel_solver

#endif // TRAITS_CCT

// Local Variables:
// mode:C++
// End:
