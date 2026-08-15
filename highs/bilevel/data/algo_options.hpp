// -----------------------------------------------------------------------------
/// @file
/// @brief   Algorithmic Options for bilevel Solvers with a member SolverOptions.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// -----------------------------------------------------------------------------

#ifndef UTIL_ALGO_OPTIONS_CCT
#define UTIL_ALGO_OPTIONS_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------


// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace util
  {

    template<typename T_Real, typename T_IntValue, typename T_Count, typename T_Solver_Options, typename T_This>
    class AlgoOptions
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real           = T_Real;
      using IntValue       = T_IntValue;
      using Count          = T_Count;
      using SolverOptions = T_Solver_Options;

      using ThisType = T_This; //< used to indicate the return type of setters
      //@}



      /** Constructor. */
      AlgoOptions():
	solver_options_()
      {}

      /**
       * @brief  Initialize algorithmic options etc.
       */
      ThisType& reset() {solver_options_.reset(); return *derived(); }

      /** @name getter for SolverOptions. */
      // this disallows to change the Options by getting the SolverOptions
      // and changing those, so changes to SolverOptions should be taken
      // through the Options setters
      const SolverOptions& solver_options() const { return solver_options_; }


      /** @name  Wrapped getter methods for SolverOptions. */
      //@{
      Real 	int_feas_tol()        const { return solver_options_.int_feas_tol(); }
      Real 	feasibility_tol()     const { return solver_options_.feasibility_tol(); }
      IntValue  presolve()            const { return solver_options_.presolve(); }
      IntValue  num_threads()         const { return solver_options_.num_threads(); }
      //@}

      /** @name  setter for SolverOptions. */
      ThisType& solver_options(const SolverOptions& solver_options)
      { solver_options_ = solver_options; return *derived(); }

      /** @name  Wrapped setter methods for SolverOptions. */
      //@{
      ThisType& int_feas_tol(const Real& int_feas_tol)
      { solver_options_.int_feas_tol(int_feas_tol); return *derived(); }

      ThisType& feasibility_tol(const Real& feas_tol)
      { solver_options_.feasibility_tol(feas_tol); return *derived(); }

      ThisType& presolve(const IntValue& presolve)
      { solver_options_.presolve(presolve); return *derived(); }

      ThisType& num_threads(const IntValue& num_threads)
      { solver_options_.num_threads(num_threads); return *derived(); }
      //@}

    private:

      /** @brief  Cast AlgoOptions *this to ThisType *this */
      ThisType* derived() { return static_cast<ThisType*>(this); }

      // SolverOptions with config for the MIP solver.
      SolverOptions solver_options_;

    }; // class SolverOptions

  } // namespace util

} // namespace highs::bilevel

#endif // UTIL_SOLVER_OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
