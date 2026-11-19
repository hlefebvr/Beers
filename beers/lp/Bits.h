// Available under the MIT License; see LICENSE.
// Portable bit helpers of the engine: the GCC/Clang builtin where it
// exists, a plain loop elsewhere (MSVC).
#ifndef LP_IFACE_PIN_BITS_H_
#define LP_IFACE_PIN_BITS_H_

#include <cstdint>

namespace beers { namespace lp {

// Index of the lowest set bit of b; b must be nonzero.
inline int lowestBit(uint64_t b) {
#if defined(__GNUC__)
  return __builtin_ctzll(b);
#else
  int k = 0;
  while (!(b & 1)) {
    b >>= 1;
    ++k;
  }
  return k;
#endif
}

}}  // namespace beers::lp

#endif
