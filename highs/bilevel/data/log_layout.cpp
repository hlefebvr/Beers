// -----------------------------------------------------------------------------
/// @file
/// @brief  The process-global state behind log_layout.hpp: the log clock and
///         the open phase.  Defined once, in the library, so the
///         highs-bilevel executable and libhighs share it (see log_now()).
// -----------------------------------------------------------------------------
#include "bilevel/data/log_layout.hpp"

namespace highs::bilevel::util
{
  double log_now()
  {
    using clock = std::chrono::steady_clock;
    static const clock::time_point start = clock::now();
    return std::chrono::duration<double>(clock::now() - start).count();
  }

  double& log_phase_mark()
  {
    static double mark = 0.0;
    return mark;
  }

  bool& log_phase_open()
  {
    static bool open = false;
    return open;
  }

  double& log_phase_carry()
  {
    static double carry = 0.0;
    return carry;
  }
}  // namespace highs::bilevel::util
