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

namespace bilevel_solver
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
	M_solver_options()
      {}

      /**
       * @brief  Initialize algorithmic options etc.
       */
      This_Type& reset() {M_solver_options.reset(); return *M_this(); }

      /** @name getter for Solver_Options. */
      // this disallows to change the Options by getting the Solver_Options
      // and changing those, so changes to Solver_Options should be taken
      // through the Options setters
      const Solver_Options& solver_options() const { return M_solver_options; }


      /** @name  Wrapped getter methods for Solver_Options. */
      //@{
      Real      cuts_factor()         const { return M_solver_options.cuts_factor(); }
      Real 	int_feas_tol()        const { return M_solver_options.int_feas_tol(); }
      Real 	feasibility_tol()     const { return M_solver_options.feasibility_tol(); }
      Real 	heuristic_time_perc() const { return M_solver_options.heuristic_time_perc(); }
      Real 	pre_sos1_bigM()	      const { return M_solver_options.pre_sos1_bigM(); }
      IntValue  presolve()            const { return M_solver_options.presolve(); }
      IntValue  node_presolve()       const { return M_solver_options.node_presolve(); }
      IntValue  repeat_presolve()     const { return M_solver_options.repeat_presolve(); }
      IntValue  num_threads()         const { return M_solver_options.num_threads(); }
      IntValue 	numeric_focus()       const { return M_solver_options.numeric_focus(); }
      IntValue 	mip_focus()	      const { return M_solver_options.mip_focus(); }
      IntValue 	heuristic_node_freq() const { return M_solver_options.heuristic_node_freq(); }
      //@}

      /** @name  setter for Solver_Options. */
      This_Type& solver_options(const Solver_Options& solver_options)
      { M_solver_options = solver_options; return *M_this(); }

      /** @name  Wrapped setter methods for Solver_Options. */
      //@{
      This_Type& cuts_factor(const Real& cuts_factor)
      { M_solver_options.cuts_factor(cuts_factor); return *M_this(); }

      This_Type& int_feas_tol(const Real& int_feas_tol)
      { M_solver_options.int_feas_tol(int_feas_tol); return *M_this(); }

      This_Type& feasibility_tol(const Real& feas_tol)
      { M_solver_options.feasibility_tol(feas_tol); return *M_this(); }

      This_Type& heuristic_time_perc(const Real& heur_perc)
      { M_solver_options.heuristic_time_perc(heur_perc); return *M_this(); }

      This_Type& pre_sos1_bigM(const Real& bigM)
      { M_solver_options.pre_sos1_bigM(bigM); return *M_this(); }

      This_Type& presolve(const IntValue& presolve)
      { M_solver_options.presolve(presolve); return *M_this(); }

      This_Type& node_presolve(const IntValue& node_presolve)
      { M_solver_options.node_presolve(node_presolve); return *M_this(); }

      This_Type& repeat_presolve(const IntValue& repeat_presolve)
      { M_solver_options.repeat_presolve(repeat_presolve); return *M_this(); }

      This_Type& num_threads(const IntValue& num_threads)
      { M_solver_options.num_threads(num_threads); return *M_this(); }

      This_Type& numeric_focus(const IntValue& num_focus)
      { M_solver_options.numeric_focus(num_focus); return *M_this(); }

      This_Type& mip_focus(const IntValue& mip_focus)
      { M_solver_options.mip_focus(mip_focus); return *M_this(); }

      This_Type& heuristic_node_freq(const IntValue& heur_freq)
      { M_solver_options.heuristic_node_freq(heur_freq); return *M_this(); }
      //@}

    private:

      /** @brief  Cast Algo_Options *this to This_Type *this */
      This_Type* M_this() { return static_cast<This_Type*>(this); }

      // Solver_Options with config for the MIP solver.
      Solver_Options M_solver_options;

    }; // class Solver_Options

  } // namespace util

} // namespace bilevel_solver

#endif // UTIL_SOLVER_OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
