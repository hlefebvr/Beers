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

#include <bilevel/data/solver_parameters.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace util
  {

    // set HiGHS specific types
    using HGSReal      = double;
    using HGSIntValue  = int;
    using HGSCount     = int;


    class HGSOptions
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real     = HGSReal;
      using IntValue = HGSIntValue;
      using Count    = HGSCount;
      //@}

      /**
       * @brief  Constructor.
       */
      HGSOptions() { reset(); }

      /**
       * @brief  Initialize algorithmic options etc.
       */
      HGSOptions&
      reset()
      {
	int_feas_tol_		= Real(1e-6);  // HiGHS default mip_feasibility_tolerance
	feasibility_tol_	= Real(1e-7);  // HiGHS default primal_feasibility_tolerance

	presolve_              = IntValue(1); // HiGHS default: on
	num_threads_           = IntValue(0); // HiGHS default: automatic

	return *this;
      } // reset


      /** @name  Getter methods. */
      //@{
      Real int_feas_tol()	 const { return int_feas_tol_; }
      Real feasibility_tol()	 const { return feasibility_tol_; }

      IntValue presolve()            const { return presolve_; }
      IntValue num_threads()         const { return num_threads_; }
      //@}

      /** @name  Setter methods. */
      //@{
      HGSOptions& int_feas_tol(const Real& int_feas_tol)
      { int_feas_tol_ = int_feas_tol; return *this; }

      HGSOptions& feasibility_tol(const Real& feasibility_tol)
      { feasibility_tol_ = feasibility_tol; return *this; }

      HGSOptions& presolve(const IntValue& presolve)
      { presolve_ = presolve; return *this; }

      HGSOptions& num_threads(const IntValue& num_threads)
      { num_threads_ = num_threads; return *this; }

      //@}


    private:

      /// integer feasibility tolerance
      Real int_feas_tol_;
      /// primal feasibility tolerance
      Real feasibility_tol_;

      /// presolve flag (1 = on, 0 = off)
      IntValue presolve_;
      /// number of threads (0 = automatic)
      IntValue num_threads_;


      }; // class HGSOptions

  } // namespace util

} // namespace highs::bilevel

#endif // UTIL_HGS_OPTIONS_CCT

// Local Variables:
// mode:C++
// End:
