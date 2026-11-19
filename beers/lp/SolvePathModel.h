// Shared work model of the triangular-solve path choice (hyper-sparse graph
// search vs dense loop), used by the minor factor (MinorFactor.cpp) and its
// Forrest-Tomlin update (MinorUpdate.cpp).  One definition for both, so the
// two passes agree and a unity build sees each symbol once.
// Available under the MIT License; see LICENSE.
#ifndef LP_IFACE_PIN_SOLVE_PATH_MODEL_H_
#define LP_IFACE_PIN_SOLVE_PATH_MODEL_H_

#include <cstdint>
#include <cstring>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

#include "beers/lp/MinorFactor.h"

namespace beers { namespace lp {
namespace pathmodel {

// Work-based path choice (all costs in units of one dense-loop step, i.e.
// the scan of one t).  The numeric work on the nonzero lines is the same on
// both paths, so the hyper path pays only its graph search: kEdgeCost per
// visited edge (stamp test, stack push) and kNodeCost per reached node
// (push/pop, postorder, index write), against k for the dense scan (which
// skips all-zero blocks, so one step is cheap).  Calibrated once on
// recorded trace bases; nearby constants measure within noise.
constexpr double kEdgeCost = 4.0;
constexpr double kNodeCost = 10.0;
constexpr double kEnterRatio = 0.8;
constexpr double kLeaveRatio = 1.2;
// Hyper solves with less work than this do not update the predictor.
constexpr double kTinyWork = 32;

// Exponentially weighted work predictor of one (operation class, pass).
inline void updatePredictor(PathState& ps, double alpha, int64_t edges, int reach, int k) {
  ps.predEdges = (1 - alpha) * ps.predEdges + alpha * double(edges);
  ps.predReach = (1 - alpha) * ps.predReach + alpha * double(reach);
  ps.predicted = (1 - alpha) * ps.predicted + alpha * (double(reach) / double(k));
}

// True iff the kZeroBlock doubles at p are all +0.0 (bit test; -0.0 and any
// other value fall through to the per-entry test).  SSE2 where available:
// the portable form goes through a stack copy on x86 compilers.
constexpr int kZeroBlock = 16;
inline bool zeroBlock(const double* p) {
#if defined(__SSE2__)
  auto ld = [p](int i) { return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p + i)); };
  const __m128i a = _mm_or_si128(_mm_or_si128(ld(0), ld(2)), _mm_or_si128(ld(4), ld(6)));
  const __m128i b = _mm_or_si128(_mm_or_si128(ld(8), ld(10)), _mm_or_si128(ld(12), ld(14)));
  return _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_or_si128(a, b), _mm_setzero_si128())) == 0xFFFF;
#else
  uint64_t w[kZeroBlock];
  std::memcpy(w, p, sizeof(w));
  uint64_t acc = 0;
  for (int i = 0; i < kZeroBlock; ++i) acc |= w[i];
  return acc == 0;
#endif
}

}  // namespace pathmodel
}}  // namespace beers::lp

#endif
