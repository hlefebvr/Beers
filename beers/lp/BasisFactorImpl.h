// Available under the MIT License; see LICENSE.
// Private to the BasisFactor translation units (BasisFactor.cpp,
// BasisFactorCompact.cpp, BasisFactorFt.cpp, BasisFactorLayout.cpp): the
// bounds-check macros and the timer helpers they share.
#ifndef BEERS_LP_BASIS_FACTOR_IMPL_H_
#define BEERS_LP_BASIS_FACTOR_IMPL_H_

#include <cstdio>
#include <cstdlib>

#include "beers/lp/BasisFactor.h"
#include "beers/lp/Timers.h"

// Bounds of the per-epoch arrays (pivotOfRow, slackPos, rowTag, ... are
// sized to the epoch's numRow, which is smaller than the live row count
// after appends and than the shared scratch vectors (sized to the largest
// row count seen, growRows) after deletes; recycled epochs keep the larger
// capacity, so an overrun reads stale data instead of faulting).  Checked
// in debug builds and with -DBEERS_LP_BOUNDS_CHECK.
#if !defined(NDEBUG) || defined(BEERS_LP_BOUNDS_CHECK)
#define BEERS_LP_FACTOR_CHECK(cond, what)                                          \
  do {                                                                        \
    if (!(cond)) {                                                            \
      std::fprintf(stderr, "Beers LP: %s at %s:%d\n", what, __FILE__, __LINE__); \
      std::abort();                                                           \
    }                                                                         \
  } while (0)
#else
#define BEERS_LP_FACTOR_CHECK(cond, what) \
  do {                               \
  } while (0)
#endif
#define BEERS_LP_ROW_CHECK(e, i)                                                                       \
  BEERS_LP_FACTOR_CHECK(size_t(i) < size_t((e).numRow) && (e).pivotOfRow.size() >= size_t((e).numRow), \
                   "epoch row out of range")

namespace beers { namespace lp {
namespace factor_impl {
inline uint64_t tsc() { return readTsc(); }
// The bench-only statistics (FtStats, CompactStats, EtaProfile: read by
// beers-lp-bench, by no decision and no report line) are kept only while the
// kernel timers are on (BEERS_LP_TIMERS, setTimers).
inline bool benchStats() { return timersOn(); }
}  // namespace factor_impl
}}  // namespace beers::lp

#endif
