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

	// Progress probe.  An ADM run that has not closed a single
	// alternation is not "converging slowly" -- it has produced nothing
	// at all, and the alternation cost is dominated by two cold sub-LP
	// solves that do not get cheaper with more budget (measured: iters=0
	// at the 0.1*TL cap AND still iters=0 at 4x that cap, on 28 of the 31
	// large pure-continuous LP-LP instances where PADM returns nothing).
	// Spending the rest of the budget cannot change that, so stop and
	// leave the work to the phase's other heuristics.  Once ONE
	// alternation has landed the probe is disarmed for good: from there
	// the loop is iterating and the ordinary budget governs.
	//
	// Ticks, not seconds, for the same reason the budget above is in
	// ticks: machine speed must not decide whether a run is judged dead.
	if (options.probe_tick_limit() > 0.0
	    && heuristic.iteration() == 0
	    && heuristic.ticks_used() > options.probe_tick_limit())
	  {
	    status_code = StatusCode::MAX_ITER_REACHED;
	    return true;
	  }

	// A positive tick_limit replaces the wall-clock stop as the BUDGET:
	// ticks measure the same thing reproducibly, so machine speed cannot
	// decide how many ADM alternations run.
	if (options.tick_limit() > 0.0
	    && heuristic.ticks_used() > options.tick_limit())
	  {
	    status_code = StatusCode::TIME_LIMIT_REACHED;
	    return true;
	  }

	// ... but the wall-clock limit is a HARD stop checked whether or not
	// a tick budget is set: it is the deadline of the SOLVE this heuristic
	// runs inside, not a budget we may trade work against.  Truncate-only,
	// so runs stay reproducible wherever it does not bite.
	// (bug history + failure cases: docs/determinism.md)
	if (std::chrono::steady_clock::now() - heuristic.time_resume()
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
