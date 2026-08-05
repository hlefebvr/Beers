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
    struct DefaultTerminator
    {
      /**
       * @brief  Empty constructor.
       */
      DefaultTerminator() { }

      /**
       * @brief  Checking the termination criterion.
       */
      template<typename T_Heuristic, typename T_Options>
      bool
      terminate(StatusCode& status_code,
		const T_Heuristic& heuristic,
		const T_Options& options)
      {
	if (heuristic.rel_strong_duality_error() < - options.strong_duality_error_tol())
	  {
	    status_code = StatusCode::NUMERIC;
	    return true;
	  }

	if (heuristic.iteration() >= options.max_iteration())
	  {
	    status_code = StatusCode::MAX_ITER_REACHED;
	    return true;
	  }

	if (heuristic.penalty_parameter() > options.max_penalty_parameter())
	  {
	    status_code = StatusCode::MAX_PENALTY_PARAM_REACHED;
	    return true;
	  }

	// A positive tick_limit replaces the wall-clock stop with a
	// deterministic work budget.  Stopping PADM on elapsed time lets
	// machine speed decide how many ADM alternations run, which changes
	// the point returned and therefore the whole B&B tree; ticks measure
	// the same thing reproducibly.
	if (options.tick_limit() > 0.0)
	  {
	    if (heuristic.ticks_used() > options.tick_limit())
	      {
		status_code = StatusCode::TIME_LIMIT_REACHED;
		return true;
	      }
	  }
	else if (std::chrono::system_clock::now() - heuristic.time_resume()
		 > options.time_limit())
	  {
	    status_code = StatusCode::TIME_LIMIT_REACHED;
	    return true;
	  }

	if (status_code == StatusCode::FEASIBLE_POINT_FOUND)
	  {
	    return true;
	  }

	if (status_code == StatusCode::INFEASIBILITY_DETECTED)
	  {
	    return true;
	  }

	if (status_code == StatusCode::INFEASIBLE_OR_UNBOUNDED)
	  {
	    return true;
	  }

	if (status_code == StatusCode::SECOND_PADM_UNBOUNDED)
	  {
	    return true;
	  }

	return false;
      }

    }; // class DefaultTerminator

  } // namespace heuristics

} // namespace miqp_qp_bilevel

#endif // PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT

  // Local Variables:
  // mode:C++
  // End:
