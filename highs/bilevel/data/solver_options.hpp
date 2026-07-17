// -----------------------------------------------------------------------------
/// @file
/// @brief   Abstract Options for Solver Wrapper.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// -----------------------------------------------------------------------------

#ifndef UTIL_SOLVER_OPTIONS_CCT
#define UTIL_SOLVER_OPTIONS_CCT 1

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

    template<typename T_Real, typename T_IntValue, typename T_Count>
    class SolverOptions
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real      = T_Real;
      using IntValue  = T_IntValue;
      using Count     = T_Count;
      //@}

      /**
       * @brief  Initialize algorithmic options etc.
       */
      virtual SolverOptions& reset() = 0;

      /** @name  Getter methods. */
      //@{
      // Real Parameters
      virtual Real cuts_factor()         const = 0;
      virtual Real int_feas_tol()        const = 0;
      virtual Real feasibility_tol()     const = 0;
      virtual Real heuristic_time_perc() const = 0;
      virtual Real pre_sos1_bigM()	 const = 0;

      // Int Parameters
      virtual IntValue presolve()            const = 0;
      virtual IntValue cb_presolved_model()  const = 0;
      virtual IntValue node_presolve()       const = 0;
      virtual IntValue repeat_presolve()     const = 0;
      virtual IntValue num_threads()         const = 0;
      virtual IntValue numeric_focus()       const = 0;
      virtual IntValue mip_focus()	     const = 0;
      virtual IntValue heuristic_node_freq() const = 0;
      //@}

      /** @name  Setter methods. */
      //@{
      // Real Parameters
      virtual SolverOptions& cuts_factor(const Real& cuts_factor)       = 0;
      virtual SolverOptions& int_feas_tol(const Real& int_feas_tol)     = 0;
      virtual SolverOptions& feasibility_tol(const Real& feas_tol)      = 0;
      virtual SolverOptions& heuristic_time_perc(const Real& heur_perc) = 0;
      virtual SolverOptions& pre_sos1_bigM(const Real& bigM)            = 0;

      // Int Parameters
      virtual SolverOptions& presolve(const IntValue& presolve)               = 0;
      virtual SolverOptions& cb_presolved_model(const IntValue& cb_pres_model)= 0;
      virtual SolverOptions& node_presolve(const IntValue& node_presolve)     = 0;
      virtual SolverOptions& repeat_presolve(const IntValue& repeat_presolve) = 0;
      virtual SolverOptions& num_threads(const IntValue& num_threads)         = 0;
      virtual SolverOptions& numeric_focus(const IntValue& num_focus)         = 0;
      virtual SolverOptions& mip_focus(const IntValue& mip_focus)	       = 0;
      virtual SolverOptions& heuristic_node_freq(const IntValue& heur_freq)   = 0;
      //@}

      }; // class SolverOptions

  } // namespace util

} // namespace highs::bilevel

#endif // UTIL_SOLVER_OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
