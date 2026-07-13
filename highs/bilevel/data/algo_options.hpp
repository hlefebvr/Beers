// -----------------------------------------------------------------------------
/// @file
/// @brief   Algorithmic Options for bilevel Solvers with a member Solver_Options.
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
    class Algo_Options
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real           = T_Real;
      using IntValue       = T_IntValue;
      using Count          = T_Count;
      using Solver_Options = T_Solver_Options;

      using This_Type = T_This; //< used to indicate the return type of setters
      //@}



      /** Constructor. */
      Algo_Options():
	solver_options_()
      {}

      /**
       * @brief  Initialize algorithmic options etc.
       */
      This_Type& reset() {solver_options_.reset(); return *derived(); }

      /** @name getter for Solver_Options. */
      // this disallows to change the Options by getting the Solver_Options
      // and changing those, so changes to Solver_Options should be taken
      // through the Options setters
      const Solver_Options& solver_options() const { return solver_options_; }


      /** @name  Wrapped getter methods for Solver_Options. */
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

      /** @name  setter for Solver_Options. */
      This_Type& solver_options(const Solver_Options& solver_options)
      { solver_options_ = solver_options; return *derived(); }

      /** @name  Wrapped setter methods for Solver_Options. */
      //@{
      This_Type& cuts_factor(const Real& cuts_factor)
      { solver_options_.cuts_factor(cuts_factor); return *derived(); }

      This_Type& int_feas_tol(const Real& int_feas_tol)
      { solver_options_.int_feas_tol(int_feas_tol); return *derived(); }

      This_Type& feasibility_tol(const Real& feas_tol)
      { solver_options_.feasibility_tol(feas_tol); return *derived(); }

      This_Type& heuristic_time_perc(const Real& heur_perc)
      { solver_options_.heuristic_time_perc(heur_perc); return *derived(); }

      This_Type& pre_sos1_bigM(const Real& bigM)
      { solver_options_.pre_sos1_bigM(bigM); return *derived(); }

      This_Type& presolve(const IntValue& presolve)
      { solver_options_.presolve(presolve); return *derived(); }

      This_Type& node_presolve(const IntValue& node_presolve)
      { solver_options_.node_presolve(node_presolve); return *derived(); }

      This_Type& repeat_presolve(const IntValue& repeat_presolve)
      { solver_options_.repeat_presolve(repeat_presolve); return *derived(); }

      This_Type& num_threads(const IntValue& num_threads)
      { solver_options_.num_threads(num_threads); return *derived(); }

      This_Type& numeric_focus(const IntValue& num_focus)
      { solver_options_.numeric_focus(num_focus); return *derived(); }

      This_Type& mip_focus(const IntValue& mip_focus)
      { solver_options_.mip_focus(mip_focus); return *derived(); }

      This_Type& heuristic_node_freq(const IntValue& heur_freq)
      { solver_options_.heuristic_node_freq(heur_freq); return *derived(); }
      //@}

    private:

      /** @brief  Cast Algo_Options *this to This_Type *this */
      This_Type* derived() { return static_cast<This_Type*>(this); }

      // Solver_Options with config for the MIP solver.
      Solver_Options solver_options_;

    }; // class Solver_Options

  } // namespace util

} // namespace highs::bilevel

#endif // UTIL_SOLVER_OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
