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
