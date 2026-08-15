// ------------------------------------------------------------------------------
/// @file
/// @brief  Parameter names for the MIP Solvers.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// ------------------------------------------------------------------------------

#ifndef UTIL_SOLVER_PARAMETERS_CCT
#define UTIL_SOLVER_PARAMETERS_CCT 1

// ------------------------------------------------------------------------------
// class definitions
// ------------------------------------------------------------------------------
namespace highs::bilevel
{
  namespace util
  {
    // Integer valued parameters
    enum class SolverIntParam: unsigned int
      {
       OUTPUT_FLAG,
       PRESOLVE,
       NUM_THREADS,
       LP_METHOD,   // 0 = automatic, 1 = primal simplex, 2 = dual simplex, 3 = barrier
      }; // SolverIntParam

    enum class SolverRealParam: unsigned int
      {
       TIME_LIMIT,
      }; // SolverRealParam
  } // namespace util
} // namespace highs::bilevel

#endif // UTIL_SOLVER_PARAMETERS_CCT

// Local Variables:
// mode:C++
// End:
