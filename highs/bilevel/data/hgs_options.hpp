// -----------------------------------------------------------------------------
/// @file
/// @brief  Options for the HiGHS Wrapper.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_HGS_OPTIONS_CCT
#define UTIL_HGS_OPTIONS_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <bilevel/data/solver_options.hpp>
#include <bilevel/data/solver_parameters.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{
  namespace util
  {

    // set HiGHS specific types
    using HGS_Real      = double;
    using HGS_IntValue  = int;
    using HGS_Count     = int;


    class HGS_Options: Solver_Options<HGS_Real, HGS_IntValue, HGS_Count>
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Base = Solver_Options<HGS_Real, HGS_IntValue, HGS_Count>;

      using Real     = typename Base::Real;
      using IntValue = typename Base::IntValue;
      using Count    = typename Base::Count;
      //@}

      /**
       * @brief  Constructor.
       */
      HGS_Options() { reset(); }

      /**
       * @brief  Initialize algorithmic options etc.
       */
      HGS_Options&
      reset()
	override
      {
	M_cuts_factor           = Real(-1);    // HiGHS does not have this
	M_int_feas_tol		= Real(1e-6);  // HiGHS default mip_feasibility_tolerance
	M_feasibility_tol	= Real(1e-7);  // HiGHS default primal_feasibility_tolerance
	M_heuristic_time_perc   = Real(-1);    // HiGHS does not have a direct equivalent
	M_pre_sos1_bigM         = Real(-1);    // HiGHS does not have this

	M_presolve              = IntValue(1); // HiGHS default: on
	M_cb_presolved_model    = IntValue(-1);// HiGHS does not have this
	M_node_presolve         = IntValue(-1);// HiGHS does not have this
	M_repeat_presolve       = IntValue(-1);// HiGHS does not have this
	M_num_threads           = IntValue(0); // HiGHS default: automatic
	M_numeric_focus		= IntValue(-1);// HiGHS does not have this
	M_mip_focus		= IntValue(-1);// HiGHS does not have this
	M_heuristic_node_freq   = IntValue(-1);// HiGHS does not have this

	return *this;
      } // reset


      /** @name  Getter methods. */
      //@{
      Real cuts_factor()         const override { return M_cuts_factor; }
      Real int_feas_tol()	 const override { return M_int_feas_tol; }
      Real feasibility_tol()	 const override { return M_feasibility_tol; }
      Real heuristic_time_perc() const override { return M_heuristic_time_perc; }
      Real pre_sos1_bigM()       const override { return M_pre_sos1_bigM; }

      IntValue presolve()            const override { return M_presolve; }
      IntValue cb_presolved_model()  const override { return M_cb_presolved_model; }
      IntValue node_presolve()       const override { return M_node_presolve; }
      IntValue repeat_presolve()     const override { return M_repeat_presolve; }
      IntValue num_threads()         const override { return M_num_threads; }
      IntValue numeric_focus()	     const override { return M_numeric_focus; }
      IntValue mip_focus()	     const override { return M_mip_focus; }
      IntValue heuristic_node_freq() const override { return M_heuristic_node_freq; }
      //@}

      /** @name  Setter methods. */
      //@{
      HGS_Options& cuts_factor(const Real& cuts_factor) override
      { M_cuts_factor = cuts_factor; return *this; }

      HGS_Options& int_feas_tol(const Real& int_feas_tol) override
      { M_int_feas_tol = int_feas_tol; return *this; }

      HGS_Options& feasibility_tol(const Real& feasibility_tol) override
      { M_feasibility_tol = feasibility_tol; return *this; }

      HGS_Options& heuristic_time_perc(const Real& heur_perc) override
      { M_heuristic_time_perc = heur_perc; return *this; }

      HGS_Options& pre_sos1_bigM(const Real& pre_sos1_bigM) override
      { M_pre_sos1_bigM = pre_sos1_bigM; return *this; }

      HGS_Options& presolve(const IntValue& presolve) override
      { M_presolve = presolve; return *this; }

      HGS_Options& cb_presolved_model(const IntValue& cb_pres_model) override
      { M_cb_presolved_model = cb_pres_model; return *this; }

      HGS_Options& node_presolve(const IntValue& node_presolve) override
      { M_node_presolve = node_presolve; return *this; }

      HGS_Options& repeat_presolve(const IntValue& repeat_presolve) override
      { M_repeat_presolve = repeat_presolve; return *this; }

      HGS_Options& num_threads(const IntValue& num_threads) override
      { M_num_threads = num_threads; return *this; }

      HGS_Options& numeric_focus(const IntValue& numeric_focus) override
      { M_numeric_focus = numeric_focus; return *this; }

      HGS_Options& mip_focus(const IntValue& mip_focus) override
      { M_mip_focus = mip_focus; return *this; }

      HGS_Options& heuristic_node_freq(const IntValue& heur_freq) override
      { M_heuristic_node_freq = heur_freq; return *this; }

      //@}


    private:

      /// blow up factor for solver-added cuts (unused in HiGHS)
      Real M_cuts_factor;
      /// integer feasibility tolerance
      Real M_int_feas_tol;
      /// primal feasibility tolerance
      Real M_feasibility_tol;
      /// heuristic time percentage (unused in HiGHS)
      Real M_heuristic_time_perc;
      /// SOS1 presolve BigM (unused in HiGHS)
      Real M_pre_sos1_bigM;

      /// presolve flag (1 = on, 0 = off)
      IntValue M_presolve;
      /// callback model flag (unused in HiGHS)
      IntValue M_cb_presolved_model;
      /// node presolve flag (unused in HiGHS)
      IntValue M_node_presolve;
      /// repeat presolve flag (unused in HiGHS)
      IntValue M_repeat_presolve;
      /// number of threads (0 = automatic)
      IntValue M_num_threads;
      /// numeric focus (unused in HiGHS)
      IntValue M_numeric_focus;
      /// MIP focus (unused in HiGHS)
      IntValue M_mip_focus;
      /// heuristic node frequency (unused in HiGHS)
      IntValue M_heuristic_node_freq;


      }; // class HGS_Options

  } // namespace util

} // namespace bilevel_solver

#endif // UTIL_HGS_OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
