// -----------------------------------------------------------------------------
/// @file
/// @brief  Silent visitor for LP-LP PADM heuristic solver
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_SILENT_VISITOR_CCT
#define PADM_HEURISTIC_SILENT_VISITOR_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <iostream>
#include <iomanip>

#include <bilevel/core/basic_visitor.hpp>
#include <bilevel/padm/status_codes.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    /**
     * @struct  Solver_Silent_Visitor.
     * @brief   Silent visitor for the PADM heuristic.
     */
    struct Silent_Visitor : Solver_Basic_Visitor
    {
      // Initialization event points
      template<class T>
      void
      initialization_start(const T&)
      {
	std::cout << "Compute heuristic solution with PADM. " << std::endl;
      }

      template<class T>
      void
      initialization_end(const T&)
      {
      }

      template<class T>
      void
      initial_solution_end(const T&)
      {
      }

      // Iteration event points
      template<class T>
      void
      iteration_start(const T&)
      {
      }

      template<class T>
      void
      iteration_data(const T&)
      {
      }

      template<class T>
      void
      iteration_end(const T& heuristic)
      {
	// Report on the RETURNED incumbent (status_code, same value the wrapper's
	// [padm-root] line prints), not is_bilevel_feasible() which reflects only
	// the final iterate. In improve mode the terminal iterate is the
	// objective-cut-restricted problem (infeasible once no better point
	// exists), so is_bilevel_feasible() would say "did not find" even though a
	// feasible incumbent was found and returned.
	if (heuristic.status_code() == Status_Code::FEASIBLE_POINT_FOUND)
	  {
	    std::cout << "PADM found bilevel feasible point with objective value "
		      << heuristic.ul_objective_str()
		      << " in " << heuristic.solution_time().count()
		      << "s."
		      << std::endl << std::endl;
	  }
	else
	  {
	    std::cout << "PADM did not find a bilevel feasible point within the timelimit. "
		      << std::endl
		      << std::endl;
	  }
      }

    }; // struct Silent_Visitor
  } // namespace padm_heuristic
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_SILENT_VISITOR_CCT

// Local Variables:
// mode:C++
// End:
