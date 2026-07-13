// -----------------------------------------------------------------------------
/// @file
/// @brief  Termination criterion of MIQP-QP bilevel heuristics.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT
#define PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT 1

// ----------------------------------------------------------------------------
// inclcudes
// ----------------------------------------------------------------------------

#include <chrono>
#include <bilevel/padm/status_codes.hpp>


// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    struct Default_Terminator
    {
      /**
       * @brief  Empty constructor.
       */
      Default_Terminator() { }

      /**
       * @brief  Checking the termination criterion.
       */
      template<typename T_Heuristic, typename T_Options>
      bool
      terminate(Status_Code& status_code,
		const T_Heuristic& heuristic,
		const T_Options& options)
      {
	if (heuristic.rel_strong_duality_error() < - options.strong_duality_error_tol())
	  {
	    status_code = Status_Code::NUMERIC;
	    return true;
	  }

	if (heuristic.iteration() >= options.max_iteration())
	  {
	    status_code = Status_Code::MAX_ITER_REACHED;
	    return true;
	  }

	if (heuristic.penalty_parameter() > options.max_penalty_parameter())
	  {
	    status_code = Status_Code::MAX_PENALTY_PARAM_REACHED;
	    return true;
	  }

	if (std::chrono::system_clock::now() - heuristic.time_resume() > options.time_limit())
	  {
	    status_code = Status_Code::TIME_LIMIT_REACHED;
	    return true;
	  }

	if (status_code == Status_Code::FEASIBLE_POINT_FOUND)
	  {
	    return true;
	  }

	if (status_code == Status_Code::INFEASIBILITY_DETECTED)
	  {
	    return true;
	  }

	if (status_code == Status_Code::INFEASIBLE_OR_UNBOUNDED)
	  {
	    return true;
	  }

	if (status_code == Status_Code::SECOND_PADM_UNBOUNDED)
	  {
	    return true;
	  }

	return false;
      }

    }; // class Default_Terminator

  } // namespace heuristics

} // namespace miqp_qp_bilevel

#endif // PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT

  // Local Variables:
  // mode:C++
  // End:
