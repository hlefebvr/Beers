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
      Real      cuts_factor()         const { return solver_options_.cuts_factor(); }
      Real 	int_feas_tol()        const { return solver_options_.int_feas_tol(); }
      Real 	feasibility_tol()     const { return solver_options_.feasibility_tol(); }
      Real 	heuristic_time_perc() const { return solver_options_.heuristic_time_perc(); }
      Real 	pre_sos1_bigM()	      const { return solver_options_.pre_sos1_bigM(); }
      IntValue  presolve()            const { return solver_options_.presolve(); }
      IntValue  node_presolve()       const { return solver_options_.node_presolve(); }
      IntValue  repeat_presolve()     const { return solver_options_.repeat_presolve(); }
      IntValue  num_threads()         const { return solver_options_.num_threads(); }
      IntValue 	numeric_focus()       const { return solver_options_.numeric_focus(); }
      IntValue 	mip_focus()	      const { return solver_options_.mip_focus(); }
      IntValue 	heuristic_node_freq() const { return solver_options_.heuristic_node_freq(); }
      //@}

      /** @name  setter for SolverOptions. */
      ThisType& solver_options(const SolverOptions& solver_options)
      { solver_options_ = solver_options; return *derived(); }

      /** @name  Wrapped setter methods for SolverOptions. */
      //@{
      ThisType& cuts_factor(const Real& cuts_factor)
      { solver_options_.cuts_factor(cuts_factor); return *derived(); }

      ThisType& int_feas_tol(const Real& int_feas_tol)
      { solver_options_.int_feas_tol(int_feas_tol); return *derived(); }

      ThisType& feasibility_tol(const Real& feas_tol)
      { solver_options_.feasibility_tol(feas_tol); return *derived(); }

      ThisType& heuristic_time_perc(const Real& heur_perc)
      { solver_options_.heuristic_time_perc(heur_perc); return *derived(); }

      ThisType& pre_sos1_bigM(const Real& bigM)
      { solver_options_.pre_sos1_bigM(bigM); return *derived(); }

      ThisType& presolve(const IntValue& presolve)
      { solver_options_.presolve(presolve); return *derived(); }

      ThisType& node_presolve(const IntValue& node_presolve)
      { solver_options_.node_presolve(node_presolve); return *derived(); }

      ThisType& repeat_presolve(const IntValue& repeat_presolve)
      { solver_options_.repeat_presolve(repeat_presolve); return *derived(); }

      ThisType& num_threads(const IntValue& num_threads)
      { solver_options_.num_threads(num_threads); return *derived(); }

      ThisType& numeric_focus(const IntValue& num_focus)
      { solver_options_.numeric_focus(num_focus); return *derived(); }

      ThisType& mip_focus(const IntValue& mip_focus)
      { solver_options_.mip_focus(mip_focus); return *derived(); }

      ThisType& heuristic_node_freq(const IntValue& heur_freq)
      { solver_options_.heuristic_node_freq(heur_freq); return *derived(); }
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
