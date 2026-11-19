/** ----------------------------------------------------------------------------
 * @file
 * @brief Programming-by-contract macros (require/ensure/invariant)
 *
 * @author Martin Schmidt (stolen from Marc C. Steinbach)
 * -------------------------------------------------------------------------- */

#ifndef BILEVEL_DATA_PBC_HPP
#define BILEVEL_DATA_PBC_HPP 1

#include <string>

#include <bilevel/data/default_exception.hpp>

// require/ensure guard USER INPUT and cross-object consistency (aux-file
// contents, model-size cross-checks) and are therefore ALWAYS ON: they throw
// DefaultException so a malformed instance fails loudly instead of building a
// silently wrong model.  invariant is for internal consistency checks that may
// be expensive; it compiles to assert and is active only when DEBUG_INVAR (or
// plain assert) is enabled.

namespace highs::bilevel::util {
inline void pbc_fail(const char* kind, const char* expr, const char* file,
                     long line) {
  throw DefaultException(
      std::string(file) + ":" + std::to_string(line),
      std::string(kind) + " violated: " + expr);
}
}  // namespace highs::bilevel::util

// Preconditions

#undef require
#define require(EX)                                                        \
  ((EX) ? (void)0                                                          \
        : ::highs::bilevel::util::pbc_fail("precondition", #EX, __FILE__,  \
                                           __LINE__))

// Postconditions

#undef ensure
#define ensure(EX)                                                         \
  ((EX) ? (void)0                                                          \
        : ::highs::bilevel::util::pbc_fail("postcondition", #EX, __FILE__, \
                                           __LINE__))

// Invariants (potentially expensive; debug builds only)

#undef invariant
#if DEBUG_INVAR
#include <cassert>
#define invariant(EX) assert(EX)
#else
#define invariant(EX) ((void)0)
#endif

#endif  // BILEVEL_DATA_PBC_HPP

// Local Variables:
// mode:C++
// End:
