// -----------------------------------------------------------------------------
/// @file
/// @brief  An empty heuristic.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef EMPTY_HEURISTIC_CCT
#define EMPTY_HEURISTIC_CCT 1

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{

  template<class T_Problem>
  class Empty_Heuristic
  {
  public:

    /// Type definiton for the problem
    using Problem = T_Problem;

    /**
     * @brief  Constructor.
     */
    Empty_Heuristic(Problem& problem)
      : M_problem(problem)
    { }

    /**
     * @brief  Apply the heuristic.
     */
    void run() { }

  private:

    /// The problem
    Problem& M_problem;

  }; // class Empty_Heuristic

} // namespace bilevel_solver

#endif // Empty_HEURISTIC_CCT

// Local Variables:
// mode:C++
// End:
