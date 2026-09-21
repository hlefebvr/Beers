// -----------------------------------------------------------------------------
/// @file
/// @brief  Termination criterion of MIQP-QP bilevel heuristics.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT
#define PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT 1

// ----------------------------------------------------------------------------
// inclcudes
// ----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <bilevel/padm/status_codes.hpp>


// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    class PadmHeuristic;   // definition: padm_heuristic.hpp
    class Options;         // definition: options.hpp

    struct DefaultTerminator
    {
      /**
       * @brief  Empty constructor.
       */
      DefaultTerminator() { }

      /**
       * @brief  Checking the termination criterion.
       */
      // Concrete since the de-templatization: PadmHeuristic is incomplete
      // where this header is included, so the definition lives at the bottom
      // of padm_heuristic.hpp.
      bool
      terminate(StatusCode& status_code,
		const PadmHeuristic& heuristic,
		const Options& options);

    }; // class DefaultTerminator

  } // namespace heuristics

} // namespace miqp_qp_bilevel

#endif // PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT

  // Local Variables:
  // mode:C++
  // End:
