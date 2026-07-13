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
   *  @struct  Time_Traits
   *
   *  @brief  Traits for the time measurement of the bilevel solver.
   */
  template<class Real>
  struct Time_Traits
  {
    using Time_Point    = std::chrono::time_point<std::chrono::system_clock>;
    using Time_Duration = std::chrono::duration<Real>;

  }; // struct Time_Traits<...>

} // namespace highs::bilevel

#endif // TIME_TRAITS_CCT

// Local Variables:
// mode:C++
// End:
