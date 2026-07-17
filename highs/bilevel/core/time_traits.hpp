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
  template<class Real>
  struct TimeTraits
  {
    using TimePoint    = std::chrono::time_point<std::chrono::system_clock>;
    using TimeDuration = std::chrono::duration<Real>;

  }; // struct TimeTraits<...>

} // namespace highs::bilevel

#endif // TIME_TRAITS_CCT

// Local Variables:
// mode:C++
// End:
