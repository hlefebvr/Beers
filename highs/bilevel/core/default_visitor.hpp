// -----------------------------------------------------------------------------
/// @file
/// @brief  Default visitor for the HiGHS bilevel solver.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_DEFAULT_VISITOR_CCT
#define HIGHS_BILEVEL_DEFAULT_VISITOR_CCT 1

#include <iostream>
#include <iomanip>
#include <sstream>
#include <limits>

#include <bilevel/core/basic_visitor.hpp>
#include <bilevel/core/status_codes.hpp>

namespace highs::bilevel
{
  namespace core
  {
    struct DefaultVisitor : SolverBasicVisitor
    {
      // The wrapper no longer prints its own header, complementarity-pair
      // count, or solve summary:
      //  - the grouped run banner (incl. solver name/copyright) is printed by
      //    HiGHSBilevelSolver::print_config_banner();
      //  - the complementarity-pair count is folded into HiGHS's model-size
      //    lines ("... nonzeros; K complementarity pairs");
      //  - the solve summary is HiGHS's own "Solving report" (which already
      //    reports the complementarity violation under Solution status).
      // These hooks are intentionally empty so nothing is duplicated.
      template<class T> void initialization_start(const T&) {}
      template<class T> void initialization_end(const T&) {}
      template<class T> void optimization_end(const T&) {}
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_DEFAULT_VISITOR_CCT
