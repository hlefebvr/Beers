// ------------------------------------------------------------------------------
/// @file
/// @brief  Normalized solve-status codes for the bilevel solver (produced from
///         HiGHS's HighsModelStatus by the hgs_status() wrapper)
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
///
/// Language standard: the library builds beers/data/ as C++17 and beers/mip/
/// as C++11, and beers/mip/LambdaCleanup.cpp reaches this header through
/// beers/data/aux_lp.h, so it must stay valid C++11.
// ------------------------------------------------------------------------------

#ifndef MIP_SOLVER_EXIT_CODES_CCT
#define MIP_SOLVER_EXIT_CODES_CCT 1

// ------------------------------------------------------------------------------
// class definitions
// ------------------------------------------------------------------------------

namespace beers
{
  /// Exit codes
  enum class MIPSolverExitCode : unsigned int
  {
    LOADED,
    OPTIMAL,
    INFEASIBLE,
    INFEASIBLE_OR_UNBOUNDED,
    UNBOUNDED,
    CUTOFF,
    ITERATION_LIMIT,
    NODE_LIMIT,
    TIME_LIMIT,
    SOLUTION_LIMIT,
    INTERRUPTED,
    NUMERIC,
    SUBOPTIMAL,
    INPROGRESS,
    USER_OBJ_LIMIT,
    OUT_OF_MEMORY,
    MEMORY_STOP     // stopped by the memory limit (kMemoryStop): incumbent and bounds valid

  }; // MIPSolverExitCode

} // namespace beers

#endif // MIP_SOLVER_EXIT_CODES_CCT

// Local Variables:
// mode:C++
// End:
