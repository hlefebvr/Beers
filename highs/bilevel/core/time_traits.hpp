// -----------------------------------------------------------------------------
/// @file
/// @brief  Traits for the time measurement of the bilevel solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef TIME_TRAITS_CCT
#define TIME_TRAITS_CCT 1

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

#include <chrono>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{

  /**
   *  @struct  TimeTraits
   *
   *  @brief  Traits for the time measurement of the bilevel solver.
   */
  //  steady_clock, not system_clock: every TimePoint in this solver is used
  //  ONLY as one end of a duration -- elapsed time, remaining budget, a
  //  deadline check -- and none is ever formatted as a calendar time.  A
  //  system_clock step (NTP, manual set, container clock sync) therefore has
  //  no upside here and two failure modes: a backwards step inflates
  //  remaining_time so PADM outlives the caller's -t, and a forwards step
  //  fires the terminator's hard wall stop early.  PadmPortfolio already used
  //  steady_clock, so the two used to disagree about "now".
  struct TimeTraits
  {
    using Real         = double;
    using TimePoint    = std::chrono::time_point<std::chrono::steady_clock>;
    using TimeDuration = std::chrono::duration<Real>;

  }; // struct TimeTraits

} // namespace highs::bilevel

#endif // TIME_TRAITS_CCT

// Local Variables:
// mode:C++
// End:
