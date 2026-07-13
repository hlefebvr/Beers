// ------------------------------------------------------------------------------
/// @file
/// @brief  Exit codes of MIQP-QP bilevel heuristics
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// ------------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_EXIT_CODES_CCT
#define PADM_HEURISTIC_EXIT_CODES_CCT 1

// ------------------------------------------------------------------------------
// class definitions
// ------------------------------------------------------------------------------

namespace bilevel_solver
{
  namespace padm_heuristic
  {
    /// Exit codes for the padm heuristic
    enum class Status_Code : unsigned int
    {
      FEASIBLE_POINT_FOUND,
      INFEASIBILITY_DETECTED,
      INFEASIBLE_OR_UNBOUNDED,
      SECOND_PADM_UNBOUNDED,
      MAX_ITER_REACHED,
      TIME_LIMIT_REACHED,
      MAX_PENALTY_PARAM_REACHED,
      NUMERIC,
      OUT_OF_MEMORY,
      INPROGRESS
    }; // Exit_Code
  } // namespace padm_heuristic
} // namespace bilevel_solver

#endif // HEURISTICS_EXIT_CODES_CCT

// Local Variables:
// mode:C++
// End:
