// ------------------------------------------------------------------------------
/// @file
/// @brief  Exit codes of a MIP solver (e.g., CPLEX or Gurobi)
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// ------------------------------------------------------------------------------

#ifndef MIP_SOLVER_EXIT_CODES_CCT
#define MIP_SOLVER_EXIT_CODES_CCT 1

// ------------------------------------------------------------------------------
// class definitions
// ------------------------------------------------------------------------------

namespace bilevel_solver
{
  /// Exit codes
  enum class MIP_Solver_Exit_Code : unsigned int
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
    OUT_OF_MEMORY

  }; // MIP_Solver_Exit_Code

} // namespace bilevel_solver

#endif // MIP_SOLVER_EXIT_CODES_CCT

// Local Variables:
// mode:C++
// End:
