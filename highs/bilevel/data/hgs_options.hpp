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

namespace highs::bilevel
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
	cuts_factor_           = Real(-1);    // HiGHS does not have this
	int_feas_tol_		= Real(1e-6);  // HiGHS default mip_feasibility_tolerance
	feasibility_tol_	= Real(1e-7);  // HiGHS default primal_feasibility_tolerance
	heuristic_time_perc_   = Real(-1);    // HiGHS does not have a direct equivalent
	pre_sos1_bigM_         = Real(-1);    // HiGHS does not have this

	presolve_              = IntValue(1); // HiGHS default: on
	cb_presolved_model_    = IntValue(-1);// HiGHS does not have this
	node_presolve_         = IntValue(-1);// HiGHS does not have this
	repeat_presolve_       = IntValue(-1);// HiGHS does not have this
	num_threads_           = IntValue(0); // HiGHS default: automatic
	numeric_focus_		= IntValue(-1);// HiGHS does not have this
	mip_focus_		= IntValue(-1);// HiGHS does not have this
	heuristic_node_freq_   = IntValue(-1);// HiGHS does not have this

	return *this;
      } // reset


      /** @name  Getter methods. */
      //@{
      Real cuts_factor()         const override { return cuts_factor_; }
      Real int_feas_tol()	 const override { return int_feas_tol_; }
      Real feasibility_tol()	 const override { return feasibility_tol_; }
      Real heuristic_time_perc() const override { return heuristic_time_perc_; }
      Real pre_sos1_bigM()       const override { return pre_sos1_bigM_; }

      IntValue presolve()            const override { return presolve_; }
      IntValue cb_presolved_model()  const override { return cb_presolved_model_; }
      IntValue node_presolve()       const override { return node_presolve_; }
      IntValue repeat_presolve()     const override { return repeat_presolve_; }
      IntValue num_threads()         const override { return num_threads_; }
      IntValue numeric_focus()	     const override { return numeric_focus_; }
      IntValue mip_focus()	     const override { return mip_focus_; }
      IntValue heuristic_node_freq() const override { return heuristic_node_freq_; }
      //@}

      /** @name  Setter methods. */
      //@{
      HGS_Options& cuts_factor(const Real& cuts_factor) override
      { cuts_factor_ = cuts_factor; return *this; }

      HGS_Options& int_feas_tol(const Real& int_feas_tol) override
      { int_feas_tol_ = int_feas_tol; return *this; }

      HGS_Options& feasibility_tol(const Real& feasibility_tol) override
      { feasibility_tol_ = feasibility_tol; return *this; }

      HGS_Options& heuristic_time_perc(const Real& heur_perc) override
      { heuristic_time_perc_ = heur_perc; return *this; }

      HGS_Options& pre_sos1_bigM(const Real& pre_sos1_bigM) override
      { pre_sos1_bigM_ = pre_sos1_bigM; return *this; }

      HGS_Options& presolve(const IntValue& presolve) override
      { presolve_ = presolve; return *this; }

      HGS_Options& cb_presolved_model(const IntValue& cb_pres_model) override
      { cb_presolved_model_ = cb_pres_model; return *this; }

      HGS_Options& node_presolve(const IntValue& node_presolve) override
      { node_presolve_ = node_presolve; return *this; }

      HGS_Options& repeat_presolve(const IntValue& repeat_presolve) override
      { repeat_presolve_ = repeat_presolve; return *this; }

      HGS_Options& num_threads(const IntValue& num_threads) override
      { num_threads_ = num_threads; return *this; }

      HGS_Options& numeric_focus(const IntValue& numeric_focus) override
      { numeric_focus_ = numeric_focus; return *this; }

      HGS_Options& mip_focus(const IntValue& mip_focus) override
      { mip_focus_ = mip_focus; return *this; }

      HGS_Options& heuristic_node_freq(const IntValue& heur_freq) override
      { heuristic_node_freq_ = heur_freq; return *this; }

      //@}


    private:

      /// blow up factor for solver-added cuts (unused in HiGHS)
      Real cuts_factor_;
      /// integer feasibility tolerance
      Real int_feas_tol_;
      /// primal feasibility tolerance
      Real feasibility_tol_;
      /// heuristic time percentage (unused in HiGHS)
      Real heuristic_time_perc_;
      /// SOS1 presolve BigM (unused in HiGHS)
      Real pre_sos1_bigM_;

      /// presolve flag (1 = on, 0 = off)
      IntValue presolve_;
      /// callback model flag (unused in HiGHS)
      IntValue cb_presolved_model_;
      /// node presolve flag (unused in HiGHS)
      IntValue node_presolve_;
      /// repeat presolve flag (unused in HiGHS)
      IntValue repeat_presolve_;
      /// number of threads (0 = automatic)
      IntValue num_threads_;
      /// numeric focus (unused in HiGHS)
      IntValue numeric_focus_;
      /// MIP focus (unused in HiGHS)
      IntValue mip_focus_;
      /// heuristic node frequency (unused in HiGHS)
      IntValue heuristic_node_freq_;


      }; // class HGS_Options

  } // namespace util

} // namespace highs::bilevel

#endif // UTIL_HGS_OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
