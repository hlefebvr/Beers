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

	// A positive tick_limit replaces the wall-clock stop as the BUDGET:
	// stopping PADM on elapsed time lets machine speed decide how many ADM
	// alternations run, which changes the point returned and therefore the
	// whole B&B tree; ticks measure the same thing reproducibly.
	if (options.tick_limit() > 0.0
	    && heuristic.ticks_used() > options.tick_limit())
	  {
	    status_code = StatusCode::TIME_LIMIT_REACHED;
	    return true;
	  }

	// ... but the wall-clock limit is a HARD stop that is checked whether
	// or not a tick budget is set, because it is the deadline of the
	// SOLVE this heuristic runs inside -- not a budget we may trade work
	// against.  This check used to be the `else` branch of the tick check,
	// so a tick budget disabled it entirely and PADM could run unbounded
	// in wall time (the tick<->seconds constants are calibrated on one
	// machine, see core/det_effort.hpp, so a tick budget systematically
	// overshoots wall time wherever that calibration is optimistic).  Two
	// failures came from that:
	//   * neos-3754224-navua_0_100 reported "Time limit reached" at
	//     Timing 396.63 against -t 300 and was SIGKILLed by the benchmark
	//     harness's time-limit + 120s grace;
	//   * neos-3754480-nidda_0_100 threw out of the node heuristic --
	//     ticks remained while the wall budget was spent, so the loop ran
	//     on and handed solve_1st a ~0 time limit, which HiGHS aborts at
	//     iteration 0 with model status kNotset => HighsStatus::kError.
	// This is the truncate-only wall cap det_effort.hpp names as the
	// intended follow-up: it may only SHORTEN a budget, so runs stay
	// reproducible wherever it does not bite, and where it does bite the
	// alternative was violating the caller's time limit.
	if (std::chrono::system_clock::now() - heuristic.time_resume()
	    > options.time_limit())
	  {
	    status_code = StatusCode::TIME_LIMIT_REACHED;
	    return true;
	  }

	// A sub-solve that early-returned TIME_LIMIT (padm_reformulation's
	// kMinSolveSecs guard) must stop the loop here.  Without this the
	// terminator only exits once the wall check above fires, leaving a
	// window between "no time left to solve" (remaining <= 1e-4) and
	// "deadline passed" (elapsed > time_limit) in which the loop spins
	// through update_1st/update_2nd with instant no-op solves.
	if (status_code == StatusCode::TIME_LIMIT_REACHED)
	  {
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
