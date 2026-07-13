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
namespace bilevel_solver
{
  namespace util
  {
    // Integer valued parameters
    enum class Solver_Int_Param: unsigned int
      {
       OUTPUT_FLAG,
       OUTPUT_INTERVAL,
       PRESOLVE,
       CB_PRESOLVED_MODEL,
       NODE_PRESOLVE,
       REPEAT_PRESOLVE,
       NUM_THREADS,
       NUMERIC_FOCUS,
       MIP_FOCUS,
       HEURISTIC_NODE_FREQUENCY,
       LAZY_CONSTRAINTS,
       SOLUTION_LIMIT,
       SOLUTION_NUMBER,
       NODE_LIMIT,
       NONCONVEX_Q,
       LP_METHOD,   // 0 = automatic, 1 = primal simplex, 2 = dual simplex, 3 = barrier
      }; // Solver_Int_Param

    enum class Solver_Real_Param: unsigned int
      {
       TIME_LIMIT,
       CUTS_FACTOR,
       INT_FEASIBILITY_TOLERANCE,
       FEASIBILITY_TOLERANCE,
       HEURISTIC_TIME_PERCENTAGE,
       PRESOLVE_SOS1_BIGM,
       BEST_OBJ_STOP,
       CUTOFF,
      }; // Solver_Real_Param
  } // namespace util
} // namespace bilevel_solver

#endif // UTIL_SOLVER_PARAMETERS_CCT

// Local Variables:
// mode:C++
// End:
