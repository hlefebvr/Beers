// -----------------------------------------------------------------------------
/// @file
/// @brief  Abstract base class for a subsolver of an MIQP-QP bilevel problem.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef SUBSOLVER_CCT
#define SUBSOLVER_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <vector>
#include <chrono>
#include <bilevel/data/mip_solver_exit_codes.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  /**
   * @brief Abstract problem class.
   *
   * This abstract class defines the interface that is required by the solver.
   *
   */
  template<class T_Problem>
  class Subsolver
  {
  public:

    /** @name  Type definitions. */
    //@{
    using Problem   = T_Problem;

    using Real           = typename Problem::Real;
    using IntValue       = typename Problem::IntValue;
    using Dimension      = typename Problem::Dimension;
    using Index          = typename Problem::Index;
    using Count          = typename Problem::Count;
    using Solver_Options = typename Problem::Solver_Options;

    using Real_Vector = typename Problem::Real_Vector;
    using Index_Vector = typename Problem::Index_Vector;

    using Time_Duration = std::chrono::duration<Real>;
    //@}

    /**
     *  @brief  Constructor.
     */
    Subsolver() {};

    // purely virtual methods
    virtual void init(const Solver_Options& solver_options,
		      bool verbose) = 0;
    virtual void run(Real incumbent,
		     Real_Vector& solution,
		     Real_Vector& optimal_solution,
		     Real& objective_value,
		     MIP_Solver_Exit_Code& status,
		     Real time_limit) = 0;

    virtual Time_Duration runtime() const = 0;

  private:


  }; // class Subsolver
} // namespace highs::bilevel

#endif // PROBLEM_CCT

// Local Variables:
// mode:C++
// End:
