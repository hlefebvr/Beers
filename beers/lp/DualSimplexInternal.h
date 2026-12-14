// Available under the MIT License; see LICENSE.
// Private to the DualSimplex translation units (DualSimplex.cpp,
// DualSimplexBasis.cpp, DualSimplexBound.cpp, DualSimplexCertificates.cpp,
// DualSimplexCheckpoint.cpp, DualSimplexExports.cpp, DualSimplexModel.cpp,
// DualSimplexRecovery.cpp, DualSimplexShifts.cpp, DualSimplexVerify.cpp,
// PrimalPhase2.cpp): the helpers more than one of them uses.  Not installed.
#ifndef BEERS_LP_DUAL_SIMPLEX_INTERNAL_H_
#define BEERS_LP_DUAL_SIMPLEX_INTERNAL_H_

#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

#include "beers/lp/DualSimplex.h"
#include "beers/lp/Timers.h"
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

namespace beers { namespace lp {
namespace {

// Kernel cycle counters (Counters::cycles / extraCycles): runtime switch
// (Timers.h, off by default), compiled out with -DBEERS_LP_CYCLE_TIMERS=0.
inline uint64_t cycles() { return readTsc(); }

struct CycleScope {
  // No counter traffic at all while the timers are off.
  uint64_t* acc;
  uint64_t t0;
  explicit CycleScope(uint64_t& a) : acc(timersOn() ? &a : nullptr), t0(acc ? cycles() : 0) {}
  ~CycleScope() {
    if (acc) *acc += cycles() - t0;
  }
};

// d_j = c_j - sum_i y_i a_ij for every structural j through the
// row-wise copy of A, rows in ascending order, when the rows with y_i != 0
// hold at most frac * nnz(A) entries (node-LP duals are sparse on LPs with
// a dense A).
// mag (optional) receives |c_j| + sum |y_i a_ij|.  The per-column sums
// differ from the column-wise ones only in their order.  False: denser.
template <typename T>
bool rowwiseReducedCosts(const LpData& lp, const double* y, const IndexedVector* yv, const double* cost, double frac,
                         T* out, double* mag) {
  if (!(frac > 0)) return false;
  const int n = lp.numCol(), m = lp.numRow();
  const int32_t* const rs = lp.rowStart();
  const int64_t limit = int64_t(frac * double(lp.numNz()));
  int64_t work = 0;
  if (yv && yv->indexed()) {
    const int32_t* const idx = yv->index();
    for (int a = 0, c = yv->count(); a < c && work <= limit; ++a)
      if (y[idx[a]] != 0) work += rs[idx[a] + 1] - rs[idx[a]];
  } else {
    for (int i = 0; i < m && work <= limit; ++i)
      if (y[i] != 0) work += rs[i + 1] - rs[i];
  }
  if (work > limit) return false;
  const int32_t* const ci = lp.colIndex();
  const double* const rv = lp.rowValue();
  for (int j = 0; j < n; ++j) out[j] = cost[j];
  if (mag)
    for (int j = 0; j < n; ++j) mag[j] = std::fabs(cost[j]);
  for (int i = 0; i < m; ++i) {
    const double yi = y[i];
    if (yi == 0) continue;
    if (mag) {
      for (int32_t k = rs[i]; k < rs[i + 1]; ++k) {
        const int j = ci[k];
        out[j] -= static_cast<T>(yi) * rv[k];
        mag[j] += std::fabs(yi * rv[k]);
      }
    } else {
      for (int32_t k = rs[i]; k < rs[i + 1]; ++k) out[ci[k]] -= static_cast<T>(yi) * rv[k];
    }
  }
  return true;
}

// Pass anatomy: cycles of Counters::passCycles[k].
struct PassScope {
  uint64_t& acc;
  uint64_t t0;
  PassScope(Counters& c, PassCycle k) : acc(c.passCycles[k]), t0(cycles()) {}
  ~PassScope() { acc += cycles() - t0; }
};

inline double normBound(double v) {
  if (v >= kLpInfiniteBound) return kLpInf;
  if (v <= -kLpInfiniteBound) return -kLpInf;
  return v;
}

// Compensated sum (the error of every addition is captured exactly by
// Knuth's branch-free TwoSum; same value as Neumaier's form).
struct CompSum {
  double s = 0, c = 0;
  void add(double v) {
    const double t = s + v;
    const double bp = t - s;
    c += (s - (t - bp)) + (v - bp);
    s = t;
  }
  double value() const { return s + c; }
};

// Wrong-sign sides of a NONBASIC status (dualFeasible, unboxedWrongSign):
// lower d < -tol, upper d > tol, free both; basic and fixed none.
constexpr uint8_t kWrongSideMask[8] = {0, 1, 2, 3, 0, 0, 0, 0};

// The nonbasic variables of [v0, v0 + count) (count <= 64) whose
// reduced cost is wrong-signed against 0 -- lower or free with d < 0, upper
// or free with d > 0 -- as bit k for variable v0 + k.  Status bit 0 is set
// for lower and free, bit 1 for upper and free; basic and fixed have
// neither.  Every wrong-sign test of the O(n + m) scans (beyond tolD, beyond
// the flip impact, the dual infeasibility measure) implies this one when its
// threshold is >= 0, so those scans evaluate their full test only on these
// candidates, in ascending order: the same verdicts, lists and maxima,
// reading the status byte and d (9 bytes per variable) instead of up to six
// arrays.  NaN reduced costs fail every test either way.
static_assert(kVarBasic == 0 && kVarLower == 1 && kVarUpper == 2 && kVarFree == 3 && kVarFixed == 4,
              "wrongSignBits reads the status bits");
inline uint64_t wrongSignBits(const uint8_t* st, const double* d, int count) {
  uint64_t bits = 0;
  int k = 0;
#if defined(__SSE2__)
  const __m128d zero = _mm_setzero_pd();
  for (; k + 16 <= count; k += 16) {
    const __m128i sv = _mm_loadu_si128(reinterpret_cast<const __m128i*>(st + k));
    // Bit 7 of every byte after the shift is its status bit 0 (bit 1).
    const unsigned lowSide = unsigned(_mm_movemask_epi8(_mm_slli_epi16(sv, 7)));
    const unsigned upSide = unsigned(_mm_movemask_epi8(_mm_slli_epi16(sv, 6)));
    unsigned neg = 0, pos = 0;
    for (int a = 0; a < 16; a += 2) {
      const __m128d x = _mm_loadu_pd(d + k + a);
      neg |= unsigned(_mm_movemask_pd(_mm_cmplt_pd(x, zero))) << a;
      pos |= unsigned(_mm_movemask_pd(_mm_cmpgt_pd(x, zero))) << a;
    }
    bits |= uint64_t((lowSide & neg) | (upSide & pos)) << k;
  }
#endif
  for (; k < count; ++k) {
    const unsigned sk = st[k];
    bits |= uint64_t(((sk & unsigned(d[k] < 0)) | ((sk >> 1) & unsigned(d[k] > 0))) & 1u) << k;
  }
  return bits;
}

// The candidate bits of a block: all of them when a threshold is negative.
inline uint64_t scanBits(const uint8_t* st, const double* d, int count, bool all) {
  if (all) return count == 64 ? ~uint64_t(0) : (uint64_t(1) << count) - 1;
  return wrongSignBits(st, d, count);
}

inline bool outside(double x, double lo, double up, double tol) { return (x < lo - tol) | (x > up + tol); }

inline bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

inline uint64_t nextRandom(uint64_t& x) {
  x ^= x >> 12;
  x ^= x << 25;
  x ^= x >> 27;
  return x * 0x2545F4914F6CDD1Dull;
}

// The salt of Config::seed: 0 for seed 0 (the fixed sequences), else a
// splitmix64 hash of it, never 0.
inline uint64_t seedSalt(uint64_t seed) {
  if (seed == 0) return 0;
  uint64_t z = seed + 0x9e3779b97f4a7c15ull;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  z ^= z >> 31;
  return z != 0 ? z : 1;
}

// psi of Koberstein's entry perturbation (2005, section 6.3.1, step 1).
constexpr double kPerturbPsi = 1e-5;

// Old row -> new row of `next` by row id (both ascending), -1 if absent.
inline void mapRowsById(const LpData& from, const LpData& to, std::vector<int32_t>& newOfOld) {
  const int mf = from.numRow(), mt = to.numRow();
  newOfOld.assign(size_t(mf), -1);
  const uint64_t* const a = from.rowIds();
  const uint64_t* const b = to.rowIds();
  int k = 0;
  for (int i = 0; i < mf; ++i) {
    while (k < mt && b[k] < a[i]) ++k;
    if (k < mt && b[k] == a[i]) newOfOld[size_t(i)] = k++;
  }
}

}  // namespace
}}  // namespace beers::lp

#endif  // BEERS_LP_DUAL_SIMPLEX_INTERNAL_H_
