// -----------------------------------------------------------------------------
/// @file
/// @brief  Default visitor for LP-LP PADM heuristic solver
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_DEFAULT_VISITOR_CCT
#define PADM_HEURISTIC_DEFAULT_VISITOR_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <algorithm> // for max
#include <cmath>     // for fabs
#include <iostream>
#include <iomanip>

#include <bilevel/core/basic_visitor.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    /**
     * @struct  Solver_Default_Visitor.
     * @brief   Default visitor for the MIQP-QP bilevel solver.
     */
    struct Default_Visitor : Solver_Basic_Visitor
    {
      // Initialization event points
      template<class T>
      void
      initialization_start(const T& heuristic)
      {
	std::cout << std::endl;
	std::cout << heuristic.algorithm_info() << " running " << heuristic.solver_name() << std::endl;
	std::cout << heuristic.copyright() << std::endl;
	std::cout << std::endl;
      }

      template<class T>
      void
      initialization_end(const T& heuristic)
      {
	general_model_stats(heuristic);
	quadratic_objective_stats(heuristic);
	std::cout << std::endl;
      }

      template<class T>
      void
      initial_solution_end(const T& heuristic)
      {
	std::cout << "Found initial solution for the 2nd PADM problem in "
		  << std::fixed << std::setprecision(2)
		  << heuristic.initial_solution_time().count() << "s."
		  << std::endl
		  << std::endl;
      }

      // Iteration event points
      template<class T>
      void
      iteration_start(const T&)
      {
	const std::string header = "iter\tpp\titer-dist\tabs opt-err\trel opt-err\tobj val\t\tp obj val\tbest ub\t\ttime";
	const std::string delim(119, '=');
	std::cout << "(*: bilevel feasible, +: partial minimum)" << std::endl
		  << header << std::endl
		  << delim << std::endl;
      }

      template<class T>
      void
      iteration_data(const T& heuristic)
      {
	if (heuristic.is_bilevel_feasible()) std::cout << std::string("*");
	else std::cout << std::string(" ");
	if (heuristic.is_partial_minimum()) std::cout << std::string("+");
	else std::cout << std::string(" ");
	std::cout << std::setprecision(4);
	std::cout << heuristic.iteration() << "\t"

		  << std::fixed
		  << std::setprecision(0)
		  << heuristic.penalty_parameter() << "\t"

		  << std::scientific
		  << std::setprecision(3);
	if (heuristic.iterates_dist_valid())
	  std::cout << heuristic.iterates_dist();
	else
	  std::cout << std::setw(9) << "--";
	std::cout << "\t"

		  << std::scientific
		  << std::setprecision(3)
		  << heuristic.strong_duality_error() << "\t"

		  << std::scientific
		  << std::setprecision(3)
		  << heuristic.rel_strong_duality_error()
		  << "\t"

		  << std::scientific
		  << std::setprecision(3)
		  << heuristic.ul_objective_value() << "\t"

		  << std::scientific
		  << std::setprecision(3)
		  << heuristic.p_ul_objective_value() << "\t"

		  << std::scientific
		  << std::setprecision(3)
		  << heuristic.best_upper_bound() << "\t"

		  << std::fixed
		  << std::setprecision(4)
		  << heuristic.solution_time().count() << "s"
		  << std::endl;
      }

      template<class T>
      void
      iteration_end(const T& heuristic)
      {
	std::cout << std::endl;
	std::cout << "Status:\t\t\t" << heuristic.exit_msg(heuristic.status_code()) << std::endl
		  << std::defaultfloat << std::setprecision(3)
		  << "Total ADMM Iterations:\t" << heuristic.iteration() << std::endl
		  << "Penalty Updates:\t" << heuristic.penalty_updates() << std::endl;
	if (heuristic.objective_cut_enabled())
	  {
	    std::cout << "Improvement Rounds:\t" << heuristic.improvement_rounds() << std::endl;
	  }
	std::cout
		  << "Initial Penalty Param:\t" << heuristic.initial_penalty_parameter() << std::endl
		  << "Last Penalty Param:\t" << heuristic.penalty_parameter() << std::endl
		  << std::fixed << std::setprecision(4)
		  << "Objective Value:\t"  << heuristic.ul_objective_str() << std::endl;
	if (heuristic.has_lower_bound())
	  {
	    std::cout << "Lower Bound:\t\t" << heuristic.lower_bound() << std::endl;
	    const auto best_ub = heuristic.best_upper_bound();
	    if (best_ub < 1e41) // a feasible point exists
	      {
		const auto gap = (best_ub - heuristic.lower_bound())
		  / std::max(1.0, std::fabs(best_ub));
		std::cout << std::scientific << std::setprecision(3)
			  << "Gap:\t\t\t" << gap << std::endl
			  << std::fixed << std::setprecision(4);
	      }
	  }
	else
	  {
	    std::cout << "Lower Bound:\t\t--" << std::endl;
	  }
	std::cout << "Total Solution Time:\t" << heuristic.solution_time().count() << "s" << std::endl
		  << "MIP Solver Time:\t" << heuristic.mip_solver_time().count() << "s" << std::endl
		  << "Total Elapsed Time:\t" << heuristic.total_time().count() << "s" << std::endl
		  << std::endl;
      }

    }; // struct Default_Visitor
  } // namespace padm_heuristic
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_DEFAULT_VISITOR_CCT

// Local Variables:
// mode:C++
// End:
