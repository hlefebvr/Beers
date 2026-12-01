// Available under the MIT License; see LICENSE.
#include "beers/lp/DualSimplex.h"

#include <algorithm>
#include <functional>
#include <cmath>
#include <cstdio>

#include "beers/lp/Bits.h"
#include "beers/lp/ExactSign.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#if defined(__SSE2__)
#include <emmintrin.h>
#endif
#include <cstdlib>
#include <cstring>
#include <limits>

namespace beers { namespace lp {
namespace {

// Process-unique on purpose: a basis tag {serial, generation}
// can travel to another backend's cache with a copied backend basis, and the
// generation is what makes a foreign tag never match.  Lock-free atomic:
// engines on different threads draw from it without a race.
std::atomic<uint64_t> g_generation{1};

// Kernel cycle counters (Counters::cycles / extraCycles): runtime switch
// (Timers.h, off by default), compiled out with -DBEERS_LP_CYCLE_TIMERS=0.
inline uint64_t cycles() { return readTsc(); }

// c ? a : b through a bit mask, so that a data-dependent choice in a
// hot loop never becomes a branch (the value is exactly a or b).
inline double selectDouble(bool c, double a, double b) {
#if defined(__SSE2__)
  const __m128d m = _mm_castsi128_pd(_mm_set1_epi32(-int(c)));
  return _mm_cvtsd_f64(_mm_or_pd(_mm_and_pd(m, _mm_set_sd(a)), _mm_andnot_pd(m, _mm_set_sd(b))));
#else
  uint64_t ba, bb;
  std::memcpy(&ba, &a, sizeof ba);
  std::memcpy(&bb, &b, sizeof bb);
  const uint64_t mask = uint64_t(0) - uint64_t(c);
  const uint64_t r = (ba & mask) | (bb & ~mask);
  double out;
  std::memcpy(&out, &r, sizeof out);
  return out;
#endif
}

#if defined(__GNUC__)
#define BEERS_LP_NOINLINE __attribute__((noinline))
#else
#define BEERS_LP_NOINLINE
#endif

// Pass A of the primal ratio test (primalPhase2), out of line so that
// its loop keeps its pointers in registers.  For every entry of alpha (by
// position) it writes position, signed rate, x - bound of the side the rate
// moves to, and the tolerance signed so that (x - up) - tol is computed as
// (x - up) + (-tol) (the same IEEE operation), and keeps the entry when the
// rate is not tiny and that bound is finite -- without a data-dependent
// branch.  With perturbNow it also lists (by candidate index) the kept
// entries that the lazy perturbation will move (degenerate, not yet
// perturbed); the caller perturbs them in this order afterwards (each
// variable occurs once, so the draws and values are those of the scan).
// signChanges: sign changes of the rate along the scan (the variant choice).
BEERS_LP_NOINLINE int primalRatioCandidates(int ac, const int32_t* ai, const double* av, double dir, const int32_t* head,
                                       const double* lo, const double* up, const double* xv, const double* tolP,
                                       bool perturbNow, const uint8_t* pbFlag, int32_t* cPos, double* cRate,
                                       double* cGap, double* cTol, int32_t* pert, int& np, int& signChanges) {
  int nc = 0;
  int npl = 0;
  int changes = 0;
  int prev = 0;
#if defined(__SSE2__)
  const __m128d zero = _mm_setzero_pd();
  const __m128d signBit = _mm_set_sd(-0.0);
#endif
  for (int a = 0; a < ac; ++a) {
    const int i = ai[a];
    const double rate = dir * av[i];
    const int v = head[i];
    const double lv = lo[v], uv = up[v];
    const double xi = xv[v];
    const double tol = tolP[v];
    const bool pos = rate > 0;
    changes += int(pos) ^ prev;
    prev = int(pos);
    const bool fin = (pos & (lv > -kLpInf)) | (!pos & (uv < kLpInf));
    const bool keep = !(std::fabs(rate) <= 1e-9) & fin;
    cPos[nc] = i;
    cRate[nc] = rate;
#if defined(__SSE2__)
    // Mask of rate > 0 (clear for NaN, as the comparison); -tol is tol
    // with the sign bit flipped (unary minus).
    const __m128d m = _mm_cmpgt_sd(_mm_set_sd(rate), zero);
    cGap[nc] = xi - _mm_cvtsd_f64(_mm_or_pd(_mm_and_pd(m, _mm_set_sd(lv)), _mm_andnot_pd(m, _mm_set_sd(uv))));
    cTol[nc] = _mm_cvtsd_f64(_mm_xor_pd(_mm_set_sd(tol), _mm_andnot_pd(m, signBit)));
#else
    cGap[nc] = xi - selectDouble(pos, lv, uv);
    cTol[nc] = selectDouble(pos, tol, -tol);
#endif
    if (perturbNow) {
      const bool degen = (pos & (xi - lv <= tol)) | (!pos & (uv - xi <= tol));
      pert[npl] = nc;
      npl += int(keep & degen & (pbFlag[v] == 0));
    }
    nc += int(keep);
  }
  np = npl;
  signChanges = changes;
  return nc;
}

// Pass B: the two ratios of every candidate (t with the tolerance, the
// exact one into cGap) and the Harris bound, in candidate order.
BEERS_LP_NOINLINE double primalRatioBound(int nc, double* cRate, double* cGap, const double* cTol, double thetaMax) {
  for (int c = 0; c < nc; ++c) {
    const double rate = cRate[c];
    const double gap = cGap[c];
    const double t = (gap + cTol[c]) / rate;
    cGap[c] = gap / rate;
    cRate[c] = std::fabs(rate);
    thetaMax = std::min(thetaMax, t);
  }
  return thetaMax;
}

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

// Pass anatomy: cycles and calls of Counters::passCycles[k].
struct PassScope {
  uint64_t& acc;
  uint64_t t0;
  PassScope(Counters& c, PassCycle k) : acc(c.passCycles[k]), t0(cycles()) { ++c.passCalls[k]; }
  ~PassScope() { acc += cycles() - t0; }
};

// Update columns with at least this many entries mark their
// infeasibilities in a separate branch-free pass.
constexpr int kMarkPassMin = 256;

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

// Sides on which a reduced cost may not point, by status: bit 0 = d < -tol
// violates, bit 1 = d > tol violates (basic and free: both, lower: d < 0,
// upper: d > 0, fixed: none).
constexpr uint8_t kDualSideMask[8] = {3, 1, 2, 3, 0, 0, 0, 0};
inline bool dualViolated(uint8_t st, double d, double tol) {
  const unsigned sides = unsigned(d < -tol) | (unsigned(d > tol) << 1);
  return (kDualSideMask[st & 7] & sides) != 0;
}

// Wrong-sign sides of a NONBASIC status (dualFeasible, unboxedWrongSign):
// lower d < -tol, upper d > tol, free both; basic and fixed none.
constexpr uint8_t kWrongSideMask[8] = {0, 1, 2, 3, 0, 0, 0, 0};

// DualSimplex::phase2Violated without ray exemptions (used while none
// exist) and without data-dependent branches, over arrays the caller
// hoisted out of its loop: the same tolerance product, the same
// comparisons; kWrongSideMask is zero for basic and fixed statuses (not
// eligible).
struct Phase2Test {
  const uint8_t* st;
  const double* lo;
  const double* up;
  const double* tolD;
  double unboxedTol;
  bool operator()(int v, double dj) const {
    const bool boxed = up[v] - lo[v] < kLpInf;
    const double tol = tolD[v] * selectDouble(boxed, 1.0, unboxedTol);
    const unsigned sides = unsigned(dj < -tol) | (unsigned(dj > tol) << 1);
    return (kWrongSideMask[st[v] & 7] & sides) != 0;
  }
};

// fixDualInfeasibility's test: a nonbasic (non-fixed) variable whose reduced
// cost is wrong-signed beyond tol (lower d < -tol, upper d > tol, free both).
inline bool dualFixDue(uint8_t st, double d, double tol) {
  return (st == kVarLower && d < -tol) || (st == kVarUpper && d > tol) || (st == kVarFree && std::fabs(d) > tol);
}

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

}  // namespace

namespace {
// psi of Koberstein's entry perturbation (2005, section 6.3.1, step 1).
constexpr double kPerturbPsi = 1e-5;
}  // namespace

namespace {
std::atomic<uint64_t> engineSerials{0};
}

DualSimplex::DualSimplex() : cfg_(Config::defaults()) { serial_ = ++engineSerials; }

bool DualSimplex::load(const LpModel& model, std::string* why) {
  loaded_ = false;
  state_.valid = false;
  if (!lp_.load(model, why, true)) return false;
  int free = 0;
  for (int j = 0; j < lp_.numCol(); ++j) free += lp_.colLower()[j] <= -kLpInf && lp_.colUpper()[j] >= kLpInf;
  return finishLoad(free);
}

bool DualSimplex::load(const LpData& data, const double* colLower, const double* colUpper) {
  loaded_ = false;
  state_.valid = false;
  if (!data.tableId() || data.numCol() <= 0 || data.numRow() <= 0) return false;
  lp_ = data;
  int free = 0;
  for (int j = 0; j < lp_.numCol(); ++j)
    free += colLower[j] <= -kLpInfiniteBound && colUpper[j] >= kLpInfiniteBound;
  return finishLoad(free);
}

bool DualSimplex::finishLoad(int freeColumns) {
  maximize_ = lp_.maximize();
  n_ = lp_.numCol();
  m_ = lp_.numRow();
  const int nm = n_ + m_;
  generation_ = g_generation.fetch_add(1);
  primalTolerances_.assign(1, tol_.primal);
  toleranceIndex_ = 0;
  {
    // Entry-perturbation bounds (Koberstein 2005, eq. 6.39-6.40):
    // xi_min = min(1e-2 eps_D, psi), xi_max = max(1e3 eps_D, 10 psi
    // mean_j |c_j|), in the units of perturbMagEntry.
    double sumAbs = 0;
    for (int j = 0; j < n_; ++j) sumAbs += std::fabs(lp_.cost()[j]);
    const double meanAbs = n_ > 0 ? sumAbs / double(n_) : 0.0;
    perturbXiMin_ = std::min(1e-2 * tol_.dual, kPerturbPsi);
    perturbXiMax_ = std::max(1e3 * tol_.dual, 10 * kPerturbPsi * meanAbs);
    numFreeColumns_ = freeColumns;
    perturbFreeStructural_ =
        numFreeColumns_ >= cfg_.perturbFreeMin && double(numFreeColumns_) >= cfg_.perturbFreeShare * double(n_);
    perturbFreeSticky_ = false;
    if (cfg_.perturbLog)
      std::fprintf(stderr, "Beers LP perturbation xi in [%.6g, %.6g] (mean |c| %.6g) m=%d n=%d\n", perturbXiMin_,
                   perturbXiMax_, meanAbs, m_, n_);
  }
  rng_ = 0x2545F4914F6CDD1Dull ^ seedSalt(cfg_.seed);
  if (rng_ == 0) rng_ = 0x2545F4914F6CDD1Dull;
  primalDrifted_ = false;
  factor_.setup(lp_, tol_, true);
  // The auto rule picks compact epochs only for engines without the
  // exact-DSE tau FTRAN.  A compact FTRAN costs more per call than a full
  // one (minor solve, compact eta pass, five expansion passes); with a tau
  // FTRAN per iteration the node, probe and face LPs pay for it every
  // iteration, while the cleanup lane's approximate weights leave its
  // compact epochs ahead.
  const bool tauFtran = cfg_.weightUpdate == 1 || (cfg_.weightUpdate == 0 && m_ <= cfg_.approxWeightRows);
  factor_.setEtaMode(cfg_.compactEtas == 1                ? EtaMode::kCompact
                     : cfg_.compactEtas == 2 && !tauFtran ? EtaMode::kAuto
                                                          : EtaMode::kFull);
  // Forrest-Tomlin epochs: per-epoch selection (ftMode, forced only by
  // tests).
  factor_.setFtMode(cfg_.ftMode);
  state_.resize(n_, m_);
  baseCost_.assign(size_t(nm), 0.0);
  costNzDirty_ = true;
  perturbMagValid_ = false;
  scale_.resize(size_t(nm));
  tolP_.resize(size_t(nm));
  tolD_.resize(size_t(nm));
  for (int v = 0; v < nm; ++v) {
    scale_[size_t(v)] = lp_.positionScale(v);
    tolP_[size_t(v)] = tol_.primal / scale_[size_t(v)];
    tolD_[size_t(v)] = tol_.dual * scale_[size_t(v)];
  }
  refreshInverseScales();
  costEdited_.assign(size_t(n_), 0);
  costEditList_.clear();
  pCand_.clear();
  pInCand_.assign(size_t(nm), 0);
  pRej_.assign(size_t(nm), 0);
  pRejList_.clear();
  rayExemptTol_.assign(size_t(nm), 0.0);
  rayExemptList_.clear();
  pWeight_.assign(size_t(nm), 1.0);
  pwStamp_.assign(size_t(nm), 0u);
  pwRun_ = 0;
  pCandComplete_ = false;
  dualFeasibleKnown_ = false;
  costEditSolve_ = false;
  primalPhase2Ran_ = false;
  pbVar_.clear();
  pbSide_.clear();
  pbBound_.clear();
  pbFlag_.assign(size_t(nm), 0);
  diffDirty_.clear();
  diffValid_ = false;
  diffFlag_.assign(size_t(nm), 0);
  for (int j = 0; j < n_; ++j) {
    baseCost_[size_t(j)] = lp_.cost()[j];
    state_.cost[size_t(j)] = lp_.cost()[j];
    state_.lower[size_t(j)] = lp_.colLower()[j];
    state_.upper[size_t(j)] = lp_.colUpper()[j];
  }
  for (int i = 0; i < m_; ++i) {
    state_.lower[size_t(n_ + i)] = lp_.rowLower()[i];
    state_.upper[size_t(n_ + i)] = lp_.rowUpper()[i];
  }
  const double fill = tol_.indexedFill;
  rowRhs_.setup(m_, fill);
  rho_.setup(m_, fill);
  alphaRow_.setup(nm, fill);
  alphaCol_.setup(m_, fill);
  tau_.setup(m_, fill);
  colRhs_.setup(m_, fill);
  flipCol_.setup(m_, fill);
  denseRow_.assign(size_t(m_), 0.0);
  rayDense_.assign(size_t(m_), 0.0);
  refineScratch_.assign(size_t(m_), 0.0);
  actScratch_.assign(size_t(m_), 0.0);
  actAbsScratch_.assign(size_t(m_), 0.0);
  yScratch_.assign(size_t(m_), 0.0);
  boundY_.assign(size_t(m_), 0.0);
  boundD_.assign(size_t(n_), 0.0);
  boundY0_.assign(size_t(m_), 0.0);
  boundYRaw_.assign(size_t(m_), 0.0);
  boundD0_.assign(size_t(n_), 0.0);
  dRowScratch_.assign(size_t(n_), 0.0);
  magRowScratch_.assign(size_t(n_), 0.0);
  dlRowScratch_.assign(size_t(n_), 0.0L);
  zeroCost_.assign(size_t(n_), 0.0);
  denseA_ = double(lp_.numNz()) >= cfg_.denseRatio * double(n_ + m_);
  exportBoundDuals_ = false;
  lastDualBound_ = -kLpInf;
  rowNnz_.assign(size_t(m_), 0);
  vBaseValid_ = false;
  vSinceFull_ = 0;
  vDirtyVars_.clear();
  vDirtyRows_.clear();
  vAct_.assign(size_t(m_), 0.0);
  vActAbs_.assign(size_t(m_), 0.0);
  vUpd_.assign(size_t(m_), 0);
  vX_.assign(size_t(n_), 0.0);
  vVarFlag_.assign(size_t(nm), 0);
  vRowFlag_.assign(size_t(m_), 0);
  vColStamp_.assign(size_t(n_), 0);
  vActRow_.assign(size_t(m_), 0);
  vD_.assign(size_t(n_), 0.0);
  vDAllow_.assign(size_t(n_), 0.0);
  vDErr_.assign(size_t(n_), 0.0);
  vY_.assign(size_t(m_), 0.0);
  for (int32_t e = 0, ne = lp_.colStart()[n_]; e < ne; ++e) ++rowNnz_[size_t(lp_.rowIndex()[e])];
  rejected_.assign(size_t(m_), 0);
  rejectedList_.clear();
  artSide_.assign(size_t(nm), 0);
  needPhase1_ = false;
  // The adaptive phase-1 statistics (shiftCleanupEwma_, shiftSamples_)
  // survive loads: a new epoch of the same tree (cut rows added) keeps what
  // was learned instead of paying 8 shift-path samples again.
  solvePhase1Choice_ = -1;
  phase1Active_ = false;
  phase1Resume_ = false;
  artList_.clear();
  artCount_ = 0;
  artM_ = 0;
  elig_.build(lp_, nullptr);
  hasRay_ = false;
  hasPrimalRay_ = false;
  lastObjective_ = kLpInf;
  loaded_ = true;
  return true;
}

// ---------------------------------------------------------------------------
// Basis installation and from-scratch recomputation (refactor only).

void DualSimplex::placeNonbasic(int v) {
  DualState& s = state_;
  const double l = s.lower[size_t(v)], u = s.upper[size_t(v)];
  const bool lf = l > -kLpInf, uf = u < kLpInf;
  uint8_t st = s.status[size_t(v)];
  if (l == u) {
    st = kVarFixed;
  } else if (st == kVarUpper) {
    st = uf ? kVarUpper : lf ? kVarLower : kVarFree;
  } else if (st == kVarFree) {
    st = (lf && uf) ? (std::fabs(l) <= std::fabs(u) ? kVarLower : kVarUpper)
         : lf       ? kVarLower
         : uf       ? kVarUpper
                    : kVarFree;
  } else {
    st = lf ? kVarLower : uf ? kVarUpper : kVarFree;
  }
  s.status[size_t(v)] = st;
  s.x[size_t(v)] = st == kVarLower || st == kVarFixed ? l : st == kVarUpper ? u : 0.0;
}

void DualSimplex::setStatusFromBasis(const LpBasis& basis) {
  DualState& s = state_;
  const int nm = n_ + m_;
  const bool ok = basis.valid && int(basis.col_status.size()) == n_ && int(basis.row_status.size()) == m_;
  std::vector<int32_t>& basics = refactorScratch_;
  basics.clear();
  for (int v = 0; v < nm; ++v) {
    LpBasisStatus bs;
    if (ok)
      bs = v < n_ ? basis.col_status[size_t(v)] : basis.row_status[size_t(v - n_)];
    else
      bs = v < n_ ? LpBasisStatus::kLower : LpBasisStatus::kBasic;
    s.pos[size_t(v)] = -1;
    switch (bs) {
      case LpBasisStatus::kBasic:
        s.status[size_t(v)] = kVarBasic;
        basics.push_back(v);
        break;
      case LpBasisStatus::kUpper:
        s.status[size_t(v)] = kVarUpper;
        break;
      case LpBasisStatus::kZero:
        s.status[size_t(v)] = kVarFree;
        break;
      default:
        s.status[size_t(v)] = kVarLower;
        break;
    }
  }
  if (int(basics.size()) > m_) {
    for (size_t a = size_t(m_); a < basics.size(); ++a) s.status[size_t(basics[a])] = kVarLower;
    basics.resize(size_t(m_));
  }
  for (int i = 0; i < m_ && int(basics.size()) < m_; ++i)
    if (s.status[size_t(n_ + i)] != kVarBasic) {
      s.status[size_t(n_ + i)] = kVarBasic;
      basics.push_back(n_ + i);
    }
  for (int r = 0; r < m_; ++r) {
    s.head[size_t(r)] = basics[size_t(r)];
    s.pos[size_t(basics[size_t(r)])] = r;
  }
  for (int v = 0; v < nm; ++v) {
    if (s.status[size_t(v)] == kVarBasic) {
      s.d[size_t(v)] = 0;
      continue;
    }
    placeNonbasic(v);
  }
}

bool DualSimplex::refactorAndRecompute(bool computeDuals) {
  DualState& s = state_;
  const RefactorReason why = factor_.hasFactor() ? factor_.refactorReason() : RefactorReason::kNone;
  std::vector<BasisFactor::Replacement> repl;
  invalidateVerifyBase();
  {
    CycleScope fs_(counters_.extraCycles[kXRefactorFactor]);
    if (!factor_.refactor(s.head.data(), nullptr, nullptr, &repl)) return false;
  }
  ++counters_.refactors;
  ++counters_.refactorReasons[int(why)];
  epochUpdates_ = itersSinceRefactor_;
  itersSinceRefactor_ = 0;
  itersSinceFresh_ = 0;
  for (const auto& rp : repl) {
    s.pos[size_t(rp.removed)] = -1;
    s.status[size_t(rp.removed)] = kVarFree;  // nearest-zero finite bound
    placeNonbasic(rp.removed);
    s.pos[size_t(rp.inserted)] = rp.position;
    s.status[size_t(rp.inserted)] = kVarBasic;
    s.d[size_t(rp.inserted)] = 0;
    s.w[size_t(rp.position)] = 1.0;
    if (rp.removed < n_) elig_.setEligible(rp.removed, varEligible(s.status[size_t(rp.removed)]));
  }
  {
    CycleScope ps_(counters_.extraCycles[kXRefactorX]);
    recomputePrimal();
  }
  {
    CycleScope ds_(counters_.extraCycles[kXRefactorD]);
    if (computeDuals) {
      if (s.valid) {
        PassScope p_(counters_, kPassRefactorDuals);
        recomputeDuals();
      } else {
        recomputeDuals();
      }
    }
  }
  CycleScope os_(counters_.extraCycles[kXRefactorObjective]);
  CompSum obj;
  for (int v = 0, nm = n_ + m_; v < nm; ++v)
    if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
  s.objective = obj.value();
  rebuildInfeasibility();
  return true;
}

double DualSimplex::freshFromCurrentFactor() {
  DualState& s = state_;
  ++counters_.ffcRuns;
  recomputePrimal();
  recomputeDuals(true);
  CompSum obj;
  for (int v = 0, nm = n_ + m_; v < nm; ++v)
    if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
  s.objective = obj.value();
  rebuildInfeasibility();
  itersSinceFresh_ = 0;
  const double drift = std::max(lastPrimalDrift_, lastDualDrift_);
  counters_.ffcMaxDrift = std::max(counters_.ffcMaxDrift, drift);
  if (drift > 1) ++counters_.ffcOver1;
  if (drift > 1e3) factor_.flagAccuracyFailure();
  return drift;
}

void DualSimplex::recomputePrimal() {
  DualState& s = state_;
  invalidateVerifyBase();
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  double* const rhs = denseRow_.data();
  for (int j = 0; j < n_; ++j) {
    if (s.status[size_t(j)] == kVarBasic) continue;
    const double xj = s.x[size_t(j)];
    if (xj == 0) continue;
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) rhs[ri[e]] -= cv[e] * xj;
  }
  for (int i = 0; i < m_; ++i)
    if (s.status[size_t(n_ + i)] != kVarBasic) rhs[i] += s.x[size_t(n_ + i)];
  colRhs_.clear();
  for (int i = 0; i < m_; ++i) {
    if (rhs[i] != 0) colRhs_.set(i, rhs[i]);
    rhs[i] = 0;
  }
  factor_.solveColumn(colRhs_, flipCol_, SolveClass::kOther);
  colRhs_.clear();
  const double* const out = flipCol_.values();
  double drift = 0, tolDrift = 0;
  for (int r = 0; r < m_; ++r) {
    const int v = s.head[size_t(r)];
    const double nv = out[r];
    if (s.valid) {
      drift = std::max(drift, std::fabs(nv - s.x[size_t(v)]) / (1 + std::fabs(nv)));
      tolDrift =
          std::max(tolDrift, std::fabs(nv - s.x[size_t(v)]) / (tolP_[size_t(v)] + cfg_.driftRelative * std::fabs(nv)));
    }
    s.x[size_t(v)] = nv;
  }
  lastPrimalDrift_ = tolDrift;
  flipCol_.clear();
  counters_.maxDrift = std::max(counters_.maxDrift, drift);
  if (drift > cfg_.freshPrimalDrift) primalDrifted_ = true;
}

void DualSimplex::recomputeDuals(bool measureDrift) {
  DualState& s = state_;
  invalidateVerifyBase();
  rowRhs_.clear();
  for (int r = 0; r < m_; ++r) {
    const double c = s.cost[size_t(s.head[size_t(r)])];
    if (c != 0) rowRhs_.set(r, c);
  }
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  const double* y = rho_.values();
  const int refineSteps = std::max(dualRefineSteps_, refineFreshDuals_ ? 2 : 0);
  if (refineSteps > 0) {
    // Iterative refinement of y^T B = c_B (ill-conditioned bases: the
    // forward error of y ~ 1e6-1e7 leaves d_j noise of many tolD; large
    // costs: the residual of the solve itself exceeds tolD, see
    // refineFreshDuals_).
    yRefine_.assign(rho_.values(), rho_.values() + m_);
    rho_.clear();
    std::vector<double>& tgt = refineTarget_;
    tgt.resize(size_t(m_));
    for (int r = 0; r < m_; ++r) tgt[size_t(r)] = s.cost[size_t(s.head[size_t(r)])];
    refineRowSolution(yRefine_.data(), tgt.data(), refineSteps);
    y = yRefine_.data();
  }
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  const bool measure = measureDrift && s.valid;
  // Net drift: the part of |d - d_fresh| beyond the fresh
  // value's own rounding bound, as the Optimal verification allows it.
  const bool net = measure;
  // Sparse y -> row-wise sums over its rows (all structurals).
  double* const dRow = dRowScratch_.data();
  double* const magRow = magRowScratch_.data();
  const bool rowwise =
      rowwiseReducedCosts(lp_, y, &rho_, s.cost.data(), rowwiseFraction(), dRow, net ? magRow : nullptr);
  if (rowwise) ++counters_.rowwiseDualPasses;
  constexpr double kU = 1.1102230246251565e-16;
  double drift = 0, netDrift = 0;
  int driftVar = -1;
  double driftOld = 0, driftNew = 0, driftAllow = 0;
  s.wrongSign.clear();
  for (int j = 0; j < n_; ++j) {
    if (s.status[size_t(j)] == kVarBasic) {
      s.d[size_t(j)] = 0;
      continue;
    }
    // Fixed nonbasics are priced too: endPhase1 places the columns that sat
    // on an auxiliary [0, 0] box (status fixed) by these d_j (skipping them
    // costs iterations).
    double dj = s.cost[size_t(j)];
    if (rowwise) {
      dj = dRow[j];
      if (net && s.status[size_t(j)] != kVarFixed) {
        const double allow = double(cs[j + 1] - cs[j] + 64) * kU * magRow[j];
        const double nd = std::max(0.0, std::fabs(dj - s.d[size_t(j)]) - allow) /
                          (tolD_[size_t(j)] + cfg_.driftRelative * std::fabs(dj));
        netDrift = std::max(netDrift, nd);
        const double rd = std::fabs(dj - s.d[size_t(j)]) / tolD_[size_t(j)];
        if (rd > drift) {
          driftVar = j;
          driftOld = s.d[size_t(j)];
          driftNew = dj;
          driftAllow = allow;
        }
      }
    } else if (!net) {
      for (int32_t e = cs[j]; e < cs[j + 1]; ++e) dj -= y[ri[e]] * cv[e];
    } else {
      // Same sum in the same order (identical dj), plus the magnitudes.
      double mag = std::fabs(dj);
      for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
        const double t = y[ri[e]] * cv[e];
        dj -= t;
        mag += std::fabs(t);
      }
      if (s.status[size_t(j)] != kVarFixed) {
        const double allow = double(cs[j + 1] - cs[j] + 64) * kU * mag;
        const double nd = std::max(0.0, std::fabs(dj - s.d[size_t(j)]) - allow) /
                          (tolD_[size_t(j)] + cfg_.driftRelative * std::fabs(dj));
        netDrift = std::max(netDrift, nd);
        const double rd = std::fabs(dj - s.d[size_t(j)]) / tolD_[size_t(j)];
        if (rd > drift) {
          driftVar = j;
          driftOld = s.d[size_t(j)];
          driftNew = dj;
          driftAllow = allow;
        }
      }
    }
    if (measure && s.status[size_t(j)] != kVarFixed) {
      const double rd = std::fabs(dj - s.d[size_t(j)]) / tolD_[size_t(j)];
      if (rd > drift) {
        drift = rd;
        if (!net) driftVar = j;
      }
    }
    s.d[size_t(j)] = dj;
    if ((s.status[size_t(j)] == kVarLower && dj < 0) || (s.status[size_t(j)] == kVarUpper && dj > 0))
      s.wrongSign.push_back(j);
  }
  for (int i = 0; i < m_; ++i) {
    const int v = n_ + i;
    const double dv = s.status[size_t(v)] == kVarBasic ? 0.0 : y[i] + s.cost[size_t(v)];
    if (measure) {
      const double rd = std::fabs(dv - s.d[size_t(v)]) / tolD_[size_t(v)];
      if (net)
        netDrift = std::max(netDrift,
                            std::fabs(dv - s.d[size_t(v)]) / (tolD_[size_t(v)] + cfg_.driftRelative * std::fabs(dv)));
      if (rd > drift) {
        drift = rd;
        driftVar = v;
        driftOld = s.d[size_t(v)];
        driftNew = dv;
        driftAllow = 0;
      }
    }
    s.d[size_t(v)] = dv;
    if ((s.status[size_t(v)] == kVarLower && dv < 0) || (s.status[size_t(v)] == kVarUpper && dv > 0))
      s.wrongSign.push_back(v);
  }
  rho_.clear();
  // Drift in units of the dual tolerance (6.5).
  counters_.maxDualDrift = std::max(counters_.maxDualDrift, drift);
  if (measure) {
    auto bin = [](double x) { return x < 0.01 ? 0 : x < 0.1 ? 1 : x < 1 ? 2 : x < 10 ? 3 : 4; };
    ++counters_.driftMeasures;
    ++counters_.driftHist[bin(drift)];
    if (net) {
      ++counters_.driftNetHist[bin(netDrift)];
      counters_.maxNetDrift = std::max(counters_.maxNetDrift, netDrift);
    }
    if (driftVar >= 0) {
      const int cls = driftVar >= n_ ? 2 : s.cost[size_t(driftVar)] != baseCost_[size_t(driftVar)] ? 1 : 0;
      counters_.driftByClass[cls] = std::max(counters_.driftByClass[cls], drift);
    }
    if (cfg_.driftLog)
      std::fprintf(stderr,
                   "beers-lp-drift solve=%lld it=%lld maxUpd=%d raw=%.3g net=%.3g var=%d st=%d shifted=%d "
                   "old=%.6g new=%.6g allow=%.3g tolD=%.3g\n",
                   (long long)counters_.solves, (long long)epochUpdates_, tol_.maxUpdates, drift, netDrift, driftVar,
                   driftVar >= 0 ? int(s.status[size_t(driftVar)]) : -1,
                   driftVar >= 0 && s.cost[size_t(driftVar)] != baseCost_[size_t(driftVar)] ? 1 : 0, driftOld, driftNew,
                   driftAllow, driftVar >= 0 ? tolD_[size_t(driftVar)] : 0.0);
  }
  // Drift is measured and logged, never a refactor trigger.
  lastDualDrift_ = measure ? netDrift : 0.0;
}

void DualSimplex::computeExactWeights() {
  DualState& s = state_;
  const uint64_t t0 = cycles();
  ++counters_.weightSeeds;
  // Method: forced, or adaptive: 4 trial seeds of each, then the cheaper
  // by mean cycles, re-trying the other for 4 seeds every 256.
  // Method (deterministic): blocked BTRANs when the iterations' unit
  // BTRANs run both triangle passes as dense loops (rows of B^{-1} are
  // dense); unit hyper-sparse BTRANs otherwise.
  int method = cfg_.seedMode == 1 ? 0 : cfg_.seedMode == 2 ? 1 : -1;
  if (method < 0)
    method = !factor_.pathState(SolveClass::kRow, 2).hyper && !factor_.pathState(SolveClass::kRow, 3).hyper ? 0 : 1;
  if (method == 0 && factor_.rowNormsSquared(s.w.data())) {
    for (int r = 0; r < m_; ++r) s.w[size_t(r)] = std::max(s.w[size_t(r)], tol_.weightMin);
    counters_.cycles[kCycWeightSeed] += cycles() - t0;
    return;
  }
  method = 1;
  for (int r = 0; r < m_; ++r) {
    rowRhs_.clear();
    rowRhs_.set(r, 1.0);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kRow);
    const double* const v = rho_.values();
    const int32_t* const idx = rho_.index();
    double w = 0;
    for (int a = 0, c = rho_.count(); a < c; ++a) w += v[idx[a]] * v[idx[a]];
    s.w[size_t(r)] = std::max(w, tol_.weightMin);
    rho_.clear();
  }
  counters_.cycles[kCycWeightSeed] += cycles() - t0;
}

bool DualSimplex::weightAccuracy(bool infeasibleOnly, WeightAccuracy& out) {
  out = WeightAccuracy();
  if (!loaded_ || !state_.valid || !factor_.hasFactor()) return false;
  const DualState& s = state_;
  out.minRatio = kLpInf;
  double sumLog = 0;
  for (int r = 0; r < m_; ++r) {
    if (infeasibleOnly && !(s.inList[size_t(r)] && s.infeasVal[size_t(r)] > 0)) continue;
    rowRhs_.clear();
    rowRhs_.set(r, 1.0);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
    const double* const v = rho_.values();
    const int32_t* const idx = rho_.index();
    double w = 0;
    for (int a = 0, c = rho_.count(); a < c; ++a) w += v[idx[a]] * v[idx[a]];
    rho_.clear();
    w = std::max(w, tol_.weightMin);
    const double ratio = s.w[size_t(r)] / w;
    out.maxRatio = std::max(out.maxRatio, ratio);
    out.minRatio = std::min(out.minRatio, ratio);
    sumLog += std::fabs(std::log10(ratio));
    out.off2x += ratio > 2 || ratio < 0.5;
    ++out.rows;
  }
  rowRhs_.clear();
  if (out.rows)
    out.meanAbsLog10 = sumLog / out.rows;
  else
    out.minRatio = 0;
  return true;
}

void DualSimplex::rebuildInfeasibility() {
  flushPositionX();
  DualState& s = state_;
  s.infeasList.clear();
  for (int r = 0; r < m_; ++r) {
    s.inList[size_t(r)] = 0;
    s.markPosition(r, tolP_[size_t(s.head[size_t(r)])]);
  }
}

void DualSimplex::primalToleranceMoved() {
  posValid_ = false;
  posCarry_ = false;
  rebuildInfeasibility();
  invalidateVerifyBase();
  polishClean_ = false;
  polishCheckClean_ = false;
}

void DualSimplex::setPrimalTolerance(double tolerance) {
  if (tolerance == tol_.primal) return;
  tol_.primal = tolerance;
  if (!loaded_) return;
  size_t k = 0;
  while (k < primalTolerances_.size() && primalTolerances_[k] != tolerance) ++k;
  if (k == primalTolerances_.size()) primalTolerances_.push_back(tolerance);
  toleranceIndex_ = uint32_t(k);
  const int nm = n_ + m_;
  for (int v = 0; v < nm; ++v) tolP_[size_t(v)] = tol_.primal / scale_[size_t(v)];
  if (state_.valid) primalToleranceMoved();
}

double DualSimplex::freshReducedCost(const DualState& s, int v) const {
  if (v >= n_) return s.d[size_t(v)];
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  double dj = s.cost[size_t(v)];
  // y_i = d_{n+i} - cost_{n+i} (logical costs are 0 unless shifted).
  for (int32_t e = cs[v]; e < cs[v + 1]; ++e) {
    const size_t li = size_t(n_ + ri[e]);
    dj -= (s.d[li] - s.cost[li]) * cv[e];
  }
  return dj;
}

void DualSimplex::addColumnTo(int v, double scale, IndexedVector& g) const {
  if (v >= n_) {
    g.add(v - n_, -scale);
    return;
  }
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  for (int32_t e = cs[v]; e < cs[v + 1]; ++e) g.add(ri[e], cv[e] * scale);
}

void DualSimplex::addShift(int v, double amount, int64_t* source) {
  if (source) ++*source;
  if (amount == 0) return;
  DualState& s = state_;
  if (s.cost[size_t(v)] == baseCost_[size_t(v)]) s.shifted.push_back(v);
  // Verification base: the incremental pass runs only without shifts, so
  // a cost shift of a structural is invisible to it once removed (its d_j
  // is checked from y, whose moves mark the rows); a logical's d is y_i.
  if (v >= n_) touchDualRow(v - n_);
  // a shift is undone exactly (removal writes the base cost), so it
  // changes a checkpoint list only if the cost's bits differ from the
  // base's before it (shifted costs are compared at the checkpoint).
  if (!sameBits(s.cost[size_t(v)], baseCost_[size_t(v)])) noteBoundCost(v);
  s.cost[size_t(v)] += amount;
  s.d[size_t(v)] += amount;
  s.objective += amount * s.x[size_t(v)];
  shiftObjective_ += amount * s.x[size_t(v)];
  ++counters_.costShifts;
}

// The DSE weight update of a cold solve (standalone, or from the slack
// basis) pays one tau FTRAN per iteration.  On LPs whose tau results run
// dense while the iteration's other vectors (alphaCol, rho, the pivotal
// row) stay sparse, that FTRAN is most of the solve (73 % on a measured
// heuristic LP, 54 % on another).  Running averages of the densities mark
// an iteration costly when the tau density exceeds kTauDenseRatio times
// the largest of the others (and 1 %); once costly iterations make up
// kTauCostlyShare of a solve past kTauMinShare (n + m) iterations, the
// solve switches to the approximate (Devex-type max-rule) update, from a
// fresh reference framework of unit weights, for its remaining iterations.
// Warm solves keep the exact update (their weights carry across solves).
void DualSimplex::noteTauDensity() {
  const auto dens = [](const IndexedVector& v, int dim) {
    return v.indexed() ? double(v.count()) / double(std::max(1, dim)) : 1.0;
  };
  tauDens_ = (1 - kTauAverage) * tauDens_ + kTauAverage * dens(tau_, m_);
  otherDens_ = (1 - kTauAverage) * otherDens_ +
               kTauAverage * std::max(std::max(dens(alphaCol_, m_), dens(rho_, m_)), dens(alphaRow_, n_));
  if (!(tauDens_ > kTauMinDensity && tauDens_ > kTauDenseRatio * otherDens_)) return;
  ++costlyTau_;
  if (double(costlyTau_) > kTauCostlyShare * double(solveIterations_) &&
      double(solveIterations_) > kTauMinShare * double(n_ + m_)) {
    tauOff_ = true;
    ++counters_.tauSwitches;
    for (int i = 0; i < m_; ++i) state_.w[size_t(i)] = 1.0;
  }
}

void DualSimplex::resetTauSwitch() {
  tauOff_ = false;
  tauDens_ = otherDens_ = 0;
  costlyTau_ = 0;
}

double DualSimplex::drawUniform(int /*v*/, uint64_t /*purpose*/) {
  return double(nextRandom(rng_) >> 11) * (1.0 / 9007199254740992.0);
}

double DualSimplex::shiftTarget(int v, uint8_t st) {
  // Reference-solver cost shifting: the shifted reduced cost lands at
  // (1 + u) tolD on the feasible side instead of exactly 0, so repairs do
  // not manufacture exact dual-degenerate ties.
  if (st == kVarFree) return 0.0;
  const double u = drawUniform(v, 1);
  const double t = (1 + u) * cfg_.shiftMarginScale * tolD_[size_t(v)];
  return st == kVarLower ? t : -t;
}

void DualSimplex::repairUnboxed(int v, double dj, int64_t* shiftSource, IndexedVector& g) {
  // dualPhase1 0 (shifts only) is a test setter; the engine runs 3.
  if (cfg_.dualPhase1 == 0 || phase1Active_ || std::fabs(dj) <= cfg_.phase1ShiftLimit * tolD_[size_t(v)]) {
    addShift(v, -dj, shiftSource);
    return;
  }
  int mode = cfg_.dualPhase1;
  if (mode == 3 && cfg_.phase1LargeRows > 0 && m_ >= cfg_.phase1LargeRows) mode = 2;
  if (mode == 3) {
    if (solvePhase1Choice_ < 0) {
      bool p1 = shiftSamples_ >= 8 && shiftCleanupEwma_ > cfg_.phase1SwitchIters;
      if (p1 && (++phase1Choices_ & 15) == 0) p1 = false;  // keep measuring
      solvePhase1Choice_ = p1 ? 1 : 0;
    }
    if (solvePhase1Choice_ == 0) {
      addShift(v, -dj, shiftSource);
      return;
    }
    mode = cfg_.phase1ArtificialBox ? 1 : 2;
  }
  if (mode == 2) {
    // Left dual infeasible; the next pass of the dual loop runs phase 1.
    needPhase1_ = true;
    ++counters_.phase1Triggers;
    return;
  }
  placeArtificial(v, dj < 0, g);
}

void DualSimplex::shiftUnboxedWrongSigns() {
  DualState& s = state_;
  for (int v = 0, nm = n_ + m_; v < nm; ++v) {
    const uint8_t st = s.status[size_t(v)];
    if (!varEligible(st)) continue;
    const double dj = s.d[size_t(v)], tol = tolD_[size_t(v)];
    if ((st == kVarLower && dj < -tol) || (st == kVarUpper && dj > tol) || (st == kVarFree && std::fabs(dj) > tol)) {
      addShift(v, -dj, &counters_.phase1Leftovers);
    }
  }
  needPhase1_ = false;
}

void DualSimplex::startPhase1() {
  DualState& s = state_;
  const int nm = n_ + m_;
  ++counters_.phase1Runs;
  needPhase1_ = false;
  phase1Active_ = true;
  const bool boxFree =
      cfg_.phase1FreeBox == 1 || (cfg_.phase1FreeBox == 2 && cfg_.phase1LargeRows > 0 && m_ >= cfg_.phase1LargeRows);
  if (boxFree) ++counters_.phase1FreeBoxRuns;
  dropDiffLists();
  p1Lower_.assign(s.lower.data(), s.lower.data() + nm);
  p1Upper_.assign(s.upper.data(), s.upper.data() + nm);
  for (int v = 0; v < nm; ++v) {
    const double l = s.lower[size_t(v)], u = s.upper[size_t(v)];
    const bool lf = l > -kLpInf, uf = u < kLpInf;
    const uint8_t st = s.status[size_t(v)];
    const double dj = s.d[size_t(v)], tol = tolD_[size_t(v)];
    double al, au;
    if (lf && uf) {
      al = au = 0;
    } else if (lf) {
      al = 0, au = 1;
    } else if (uf) {
      al = -1, au = 0;
    } else if (st == kVarFree && std::fabs(dj) <= tol && !boxFree) {
      continue;  // dual feasible free nonbasic: stays free
    } else {
      al = -cfg_.phase1FreeBound, au = cfg_.phase1FreeBound;
    }
    s.lower[size_t(v)] = al;
    s.upper[size_t(v)] = au;
    if (st == kVarBasic) continue;
    // Nonbasic: the aux side its d demands (boxed: fixed at 0; the eligible
    // partition is left as is and restored at the end).
    uint8_t ns;
    if (al == au)
      ns = kVarFixed;
    else if (dj < 0)
      ns = kVarUpper;
    else if (dj > 0)
      ns = kVarLower;
    else
      ns = lf ? kVarLower : uf ? kVarUpper : kVarLower;
    s.status[size_t(v)] = ns;
    s.x[size_t(v)] = ns == kVarUpper ? au : al;
  }
  const bool valid = s.valid;
  s.valid = false;  // no drift measure between the two problems
  recomputePrimal();
  s.valid = valid;
  CompSum obj;
  for (int v = 0; v < nm; ++v)
    if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
  s.objective = obj.value();
  rebuildInfeasibility();
}

void DualSimplex::endPhase1(bool move) {
  DualState& s = state_;
  const int nm = n_ + m_;
  phase1Active_ = false;
  dropDiffLists();
  for (int v = 0; v < nm; ++v) {
    s.lower[size_t(v)] = p1Lower_[size_t(v)];
    s.upper[size_t(v)] = p1Upper_[size_t(v)];
  }
  if (!move) {
    for (int v = 0; v < nm; ++v)
      if (s.status[size_t(v)] != kVarBasic) {
        if (s.status[size_t(v)] == kVarFixed && s.lower[size_t(v)] != s.upper[size_t(v)])
          s.status[size_t(v)] = kVarLower;
        placeNonbasic(v);
      }
    rebuildEligible();
    return;
  }
  // Fresh duals (columns that left the basis onto an aux [0, 0] box were
  // not priced since) and the true-bound placement by d sign.
  recomputeDuals(false);
  for (int v = 0; v < nm; ++v) {
    const uint8_t st = s.status[size_t(v)];
    if (st == kVarBasic) continue;
    const double l = s.lower[size_t(v)], u = s.upper[size_t(v)];
    const bool lf = l > -kLpInf, uf = u < kLpInf;
    const double dj = s.d[size_t(v)];
    uint8_t ns;
    if (l == u)
      ns = kVarFixed;
    else if (lf && uf)
      ns = dj < 0 ? kVarUpper : dj > 0 ? kVarLower : (st == kVarUpper ? kVarUpper : kVarLower);
    else if (lf)
      ns = kVarLower;
    else if (uf)
      ns = kVarUpper;
    else
      ns = kVarFree;
    s.status[size_t(v)] = ns;
    s.x[size_t(v)] = ns == kVarLower || ns == kVarFixed ? l : ns == kVarUpper ? u : 0.0;
    if (v < n_) {
      const bool on = varEligible(ns);
      if (elig_.isEligible(v) != on) elig_.setEligible(v, on);
    }
  }
  const bool valid = s.valid;
  s.valid = false;
  recomputePrimal();
  s.valid = valid;
  CompSum obj;
  for (int v = 0; v < nm; ++v)
    if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
  s.objective = obj.value();
  rebuildInfeasibility();
  // What phase 1 could not fix (the LP is dual infeasible or numerics):
  // cost shifts.
  shiftUnboxedWrongSigns();
  s.wrongSign.clear();
}

void DualSimplex::placeArtificial(int v, bool wantUpper, IndexedVector& g) {
  DualState& s = state_;
  if (artM_ == 0) {
    // M from the data of the running solve: phase1Box times the largest
    // finite value of the current point (scaled units), at least 1.
    double mag = 1;
    for (int u = 0, nm = n_ + m_; u < nm; ++u) {
      const double xu = std::fabs(s.x[size_t(u)]);
      if (xu > mag && xu < kLpInf) mag = xu;
    }
    artM_ = cfg_.phase1Box * mag;
  }
  const double xOld = s.x[size_t(v)];
  double xn;
  noteBoundCost(v);
  if (wantUpper) {
    const double base = s.lower[size_t(v)] > -kLpInf ? s.lower[size_t(v)] : 0.0;
    xn = s.upper[size_t(v)] = base + artM_;
    s.status[size_t(v)] = kVarUpper;
    artSide_[size_t(v)] = 1;
  } else {
    const double base = s.upper[size_t(v)] < kLpInf ? s.upper[size_t(v)] : 0.0;
    xn = s.lower[size_t(v)] = base - artM_;
    s.status[size_t(v)] = kVarLower;
    artSide_[size_t(v)] = 2;
  }
  if (artCount_ == 0) ++counters_.artificialSolves;
  artList_.push_back(v);
  ++artCount_;
  ++counters_.artificialBounds;
  s.x[size_t(v)] = xn;
  const double dx = xn - xOld;
  s.objective += s.cost[size_t(v)] * dx;
  addColumnTo(v, dx, g);
  touchVar(v);
}

void DualSimplex::releaseArtificial(int v) {
  DualState& s = state_;
  const uint8_t side = artSide_[size_t(v)];
  if (side == 0) return;
  noteBoundCost(v);
  if (side == 1)
    s.upper[size_t(v)] = kLpInf;
  else
    s.lower[size_t(v)] = -kLpInf;
  artSide_[size_t(v)] = 0;
  --artCount_;
  ++counters_.artificialReleases;
  touchVar(v);
}

void DualSimplex::releaseAllArtificial(bool move) {
  DualState& s = state_;
  if (move) colRhs_.clear();
  bool moved = false;
  for (int32_t v : artList_) {
    const uint8_t side = artSide_[size_t(v)];
    if (side == 0) continue;
    const uint8_t st = s.status[size_t(v)];
    const bool atArtificial = (side == 1 && st == kVarUpper) || (side == 2 && st == kVarLower);
    releaseArtificial(v);
    if (!atArtificial) continue;
    ++counters_.artificialAtBound;
    // To the true side: the finite opposite bound, else free at 0.
    uint8_t ns;
    double xn;
    if (side == 1) {
      ns = s.lower[size_t(v)] > -kLpInf ? kVarLower : kVarFree;
      xn = ns == kVarLower ? s.lower[size_t(v)] : 0.0;
    } else {
      ns = s.upper[size_t(v)] < kLpInf ? kVarUpper : kVarFree;
      xn = ns == kVarUpper ? s.upper[size_t(v)] : 0.0;
    }
    s.status[size_t(v)] = ns;
    if (!move) {
      s.x[size_t(v)] = xn;
      continue;
    }
    const double dx = xn - s.x[size_t(v)];
    s.x[size_t(v)] = xn;
    if (dx != 0) {
      s.objective += s.cost[size_t(v)] * dx;
      addColumnTo(v, dx, colRhs_);
      moved = true;
    }
    const double dj = s.d[size_t(v)], tol = tolD_[size_t(v)];
    if ((ns == kVarLower && dj < -tol) || (ns == kVarUpper && dj > tol) || (ns == kVarFree && std::fabs(dj) > tol))
      addShift(v, -dj, &counters_.artificialShifts);
  }
  artList_.clear();
  artCount_ = 0;
  if (move && moved)
    applyColumnDelta(colRhs_);
  else if (move)
    colRhs_.clear();
}

bool DualSimplex::removeShifts() {
  CycleScope scope_(counters_.extraCycles[kXRemoveShifts]);
  DualState& s = state_;
  ++counters_.shiftRemovals;
  shiftedScratch_.clear();
  shiftAmountScratch_.clear();
  for (int32_t v : s.shifted) {
    const double amount = s.cost[size_t(v)] - baseCost_[size_t(v)];
    s.objective -= amount * s.x[size_t(v)];
    shiftObjective_ -= amount * s.x[size_t(v)];
    s.cost[size_t(v)] = baseCost_[size_t(v)];
    shiftedScratch_.push_back(v);
    shiftAmountScratch_.push_back(amount);
    if (v >= n_) touchDualRow(v - n_);  // see addShift
  }
  s.shifted.clear();
  // d_j = c_j - y^T a_j: a nonbasic cost change moves only its own d_j;
  // basic ones change c_B, hence y by dy (dy^T B = dc_B) and every d_j by
  // -dy^T a_j (one BTRAN + PRICE, as a dual update).  Exact in exact
  // arithmetic; the Optimal verification checks the result fresh.
  rowRhs_.clear();
  for (size_t a = 0; a < shiftedScratch_.size(); ++a) {
    const int32_t v = shiftedScratch_[a];
    const double amount = shiftAmountScratch_[a];
    if (s.status[size_t(v)] == kVarBasic)
      rowRhs_.add(s.pos[size_t(v)], -amount);
    else
      s.d[size_t(v)] -= amount;
  }
  if (rowRhs_.count() > 0 || !rowRhs_.indexed()) {
    PassScope p_(counters_, kPassShiftRemovalPrice);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
    if (!priceRows(rho_)) price(rho_);
    if (vBaseValid_) {
      const int32_t* const ri = rho_.index();
      for (int a = 0, c = rho_.count(); a < c; ++a) touchDualRow(ri[a]);
    }
    const double* const av = alphaRow_.values();
    const int32_t* const ai = alphaRow_.index();
    for (int a = 0, c = alphaRow_.count(); a < c; ++a) s.d[size_t(ai[a])] -= av[ai[a]];
    alphaRow_.clear();
    rho_.clear();
  }
  rowRhs_.clear();
  bool infeasible = false;
  s.wrongSign.clear();
  // Both outcomes need a wrong sign against 0 (wrongSignBits).
  const bool all = !(unboxedTol() >= 0) || !(tol_.dual >= 0);
  const uint8_t* const stv = s.status.data();
  const double* const dv = s.d.data();
  for (int v0 = 0, nm = n_ + m_; v0 < nm; v0 += 64) {
    uint64_t b = scanBits(stv + v0, dv + v0, std::min(64, nm - v0), all);
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      const uint8_t st = stv[v];
      // A wrong sign within tolD on a column without a finite opposite bound
      // can be worth any objective along its ray (fuzz: 5e-5 relative above
      // the optimum after a tie-perturbation removal): beyond
      // unboxedCleanupTol * tolD it goes to the primal cleanup.  Boxed ones
      // within tolD go to the flip cleanup (wrongSign).
      const bool boxed = s.upper[size_t(v)] - s.lower[size_t(v)] < kLpInf;
      const double dj = dv[v], tol = tolD_[size_t(v)] * (boxed ? 1.0 : unboxedTol());
      if ((st == kVarLower && dj < -tol) || (st == kVarUpper && dj > tol) || (st == kVarFree && std::fabs(dj) > tol)) {
        if (!rayExempt(v, dj)) infeasible = true;
      } else if ((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0))
        s.wrongSign.push_back(v);
    }
  }
  return infeasible;
}

bool DualSimplex::unboxedWrongSign() const {
  // Nonbasic variables without a finite opposite bound whose reduced cost
  // is wrong-signed beyond unboxedCleanupTol * tolD (within tolD, so
  // accepted as dual feasible): each is worth objective along its ray, so
  // a tiny wrong-signed y on an infinite side can leave an Optimal above
  // the optimum.
  // Only wrong-signed nonbasics are tested (wrongSignBits).
  const DualState& s = state_;
  const uint8_t* const st = s.status.data();
  const double* const d = s.d.data();
  const double* const lo = s.lower.data();
  const double* const up = s.upper.data();
  const double* const tolD = tolD_.data();
  const double f = unboxedTol();
  const bool all = !(f >= 0) || !(tol_.dual >= 0);
  for (int v0 = 0, nm = n_ + m_; v0 < nm; v0 += 64) {
    uint64_t b = scanBits(st + v0, d + v0, std::min(64, nm - v0), all);
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      const double tol = tolD[v] * f;
      const unsigned sides = unsigned(d[v] < -tol) | (unsigned(d[v] > tol) << 1);
      if ((kWrongSideMask[st[v] & 7] & sides) && !(up[v] - lo[v] < kLpInf) &&
          (rayExemptList_.empty() || !rayExempt(v, d[v])))
        return true;
    }
  }
  return false;
}

bool DualSimplex::dualFeasible() const {
  // Only wrong-signed nonbasics are tested (wrongSignBits); same
  // predicate per variable as before.
  const DualState& s = state_;
  const uint8_t* const st = s.status.data();
  const double* const d = s.d.data();
  const double* const tolD = tolD_.data();
  const bool all = !(tol_.dual >= 0);
  for (int v0 = 0, nm = n_ + m_; v0 < nm; v0 += 64) {
    uint64_t b = scanBits(st + v0, d + v0, std::min(64, nm - v0), all);
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      const double tol = tolD[v];
      const unsigned sides = unsigned(d[v] < -tol) | (unsigned(d[v] > tol) << 1);
      if ((kWrongSideMask[st[v] & 7] & sides) && (rayExemptList_.empty() || !rayExempt(v, d[v]))) return false;
    }
  }
  return true;
}

namespace {
std::atomic<bool> g_verifyCrossCheck{false};
std::atomic<int64_t> g_crossChecks{0}, g_crossUnsound{0}, g_crossConservative{0};
}  // namespace

void setVerifyCrossCheck(bool on) { g_verifyCrossCheck.store(on, std::memory_order_relaxed); }

VerifyCrossCheckTotals verifyCrossCheckTotals() {
  VerifyCrossCheckTotals t;
  t.checks = g_crossChecks.load();
  t.unsound = g_crossUnsound.load();
  t.conservative = g_crossConservative.load();
  return t;
}

void DualSimplex::crossCheckVerify(bool incrementalOk) {
  // Everything verifyFullPass writes besides scratch.
  const DualState state = state_;
  const Counters counters = counters_;
  const bool baseValid = vBaseValid_;
  const int sinceFull = vSinceFull_;
  const std::vector<double> act = vAct_, actAbs = vActAbs_, x = vX_;
  const std::vector<int32_t> upd = vUpd_;
  const double obj = vObj_, objC = vObjC_, objErr = verifyObjErr_;
  const std::vector<uint8_t> varFlag = vVarFlag_, rowFlag = vRowFlag_;
  const std::vector<int32_t> dirtyVars = vDirtyVars_, dirtyRows = vDirtyRows_;
  const std::vector<double> d = vD_, dAllow = vDAllow_, dErr = vDErr_, y = vY_;
  const bool fullOk = verifyFullPass();
  state_ = state;
  counters_ = counters;
  vBaseValid_ = baseValid;
  vSinceFull_ = sinceFull;
  vAct_ = act;
  vActAbs_ = actAbs;
  vX_ = x;
  vUpd_ = upd;
  vObj_ = obj;
  vObjC_ = objC;
  verifyObjErr_ = objErr;
  vVarFlag_ = varFlag;
  vRowFlag_ = rowFlag;
  vDirtyVars_ = dirtyVars;
  vDirtyRows_ = dirtyRows;
  vD_ = d;
  vDAllow_ = dAllow;
  vDErr_ = dErr;
  vY_ = y;
  ++g_crossChecks;
  if (incrementalOk && !fullOk) ++g_crossUnsound;
  if (!incrementalOk && fullOk) ++g_crossConservative;
}

bool DualSimplex::verifyOptimal() {
  const bool polished = polishCheckClean_;
  polishCheckClean_ = false;
  FullVerifyReason reason = kVerifyNoBase;
  if (cfg_.incrementalVerify && vBaseValid_) {
    if (vSinceFull_ >= kVerifyFullPeriod) {
      reason = kVerifyPeriod;
    } else {
      const int r = verifyIncremental();
      if (r >= 0 && g_verifyCrossCheck.load(std::memory_order_relaxed)) crossCheckVerify(r == 1);
      if (r >= 0) {
        polishClean_ = r == 1 && polished && vBaseValid_;
        return r == 1;
      }
      reason = state_.shifted.empty() ? kVerifyDirty : kVerifyShifts;
    }
  }
  ++counters_.fullVerifyReasons[reason];
  const bool ok = verifyFullPass();
  polishClean_ = ok && polished && vBaseValid_;
  return ok;
}

int DualSimplex::verifyIncremental() {
  // Same checks and tolerances as verifyFullPass, restricted to what can
  // have changed since the last successful verification, whose values all
  // passed.  The pass keeps the structural values x_j^v and the row
  // activities (A x^v)_i with the sums of their terms' magnitudes:
  //  - a structural whose value moved updates the activities of its rows
  //    by a_ij (x_j - x_j^v); those rows and the structural's own bounds are
  //    rechecked (each update charges 4 u |a_ij| (|x_j| + |x_j^v|) on top
  //    of the full pass's rounding allowance);
  //  - a row whose dual moved invalidates d_j of every column meeting it:
  //    those d_j are recomputed from y exactly as the full pass does
  //    (column order from c_j; they are the exported duals) and rechecked,
  //    as is the row's own sign;
  //  - a variable whose bounds, status or cost changed is rechecked.
  // Every other quantity of the full pass is bitwise what it verified.
  // Returns -1 (caller runs the full pass) when shifts are outstanding or
  // the work exceeds kVerifyFullFraction of the full pass's.
  DualState& s = state_;
  if (!s.shifted.empty()) return -1;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  const int32_t* const rs = lp_.rowStart();
  const int32_t* const rci = lp_.colIndex();
  const uint64_t t0 = cycles();
  int64_t fullWork = 2 * int64_t(cs[n_]) + n_ + m_;
  if (rowwiseFraction() > 0) {
    // On dense A the full pass reads A row-wise for the rows with
    // y_i != 0 (when sparse) and column-wise only for x_j != 0; the
    // incremental pass must beat that estimate, not two sweeps of A.
    const int32_t* const rst = lp_.rowStart();
    int64_t dualWork = 0, primalWork = 0;
    for (int i = 0; i < m_; ++i)
      if (s.d[size_t(n_ + i)] != s.cost[size_t(n_ + i)]) dualWork += rst[i + 1] - rst[i];
    if (dualWork > int64_t(rowwiseFraction() * double(cs[n_]))) dualWork = cs[n_];
    for (int j = 0; j < n_; ++j)
      if (s.x[size_t(j)] != 0) primalWork += cs[j + 1] - cs[j];
    fullWork = std::min(fullWork, dualWork + primalWork + n_ + m_);
  }
  const int64_t limit = int64_t(kVerifyFullFraction * double(fullWork));
  vRows_.clear();
  vCols_.clear();
  auto addRow = [&](int i) {
    if (!vActRow_[size_t(i)]) {
      vActRow_[size_t(i)] = 1;
      vRows_.push_back(i);
    }
  };
  int64_t work = 0;
  auto addCol = [&](int j) {
    if (!vColStamp_[size_t(j)]) {
      vColStamp_[size_t(j)] = 1;
      vCols_.push_back(j);
      work += 1 + cs[j + 1] - cs[j];
    }
  };
  // Collect the columns to recheck first (their recomputation dominates);
  // give up early when the full pass is cheaper.
  for (int32_t v : vDirtyVars_)
    if (v < n_) {
      addCol(v);
      work += cs[v + 1] - cs[v];
    }
  // Rows whose dual moved: row-wise delta updates of the verified reduced
  // costs (work = the rows' lengths).
  for (int32_t i : vDirtyRows_) {
    work += rs[i + 1] - rs[i];
    if (work > limit) break;
  }
  if (work > limit) {
    for (int32_t j : vCols_) vColStamp_[size_t(j)] = 0;
    vCols_.clear();
    counters_.cycles[kCycVerify] += cycles() - t0;
    return -1;
  }
  ++counters_.verifications;
  constexpr double kU = 1.1102230246251565e-16;
  unsigned badAll = 0;
  double* const act = vAct_.data();
  double* const actAbs = vActAbs_.data();
  int32_t* const upd = vUpd_.data();
  CompSum obj;
  obj.s = vObj_;
  obj.c = vObjC_;
  for (int32_t v : vDirtyVars_) {
    vVarFlag_[size_t(v)] = 0;
    if (v >= n_) {
      addRow(v - n_);
      continue;
    }
    const double xj = s.x[size_t(v)];
    badAll |= unsigned(outside(xj, s.lower[size_t(v)], s.upper[size_t(v)], tolP_[size_t(v)]));
    const double xo = vX_[size_t(v)];
    if (xj != xo) {
      const double dx = xj - xo;
      const double c = s.cost[size_t(v)];
      if (c != 0) {
        obj.add(c * xj);
        obj.add(-c * xo);
      }
      const double mag = std::fabs(xj) + std::fabs(xo);
      for (int32_t e = cs[v]; e < cs[v + 1]; ++e) {
        const int i = ri[e];
        act[i] += cv[e] * dx;
        actAbs[i] += std::fabs(cv[e]) * mag;
        ++upd[i];
        addRow(i);
      }
      vX_[size_t(v)] = xj;
    }
  }
  vDirtyVars_.clear();
  // Delta updates: d_j^v -= a_ij (y_i - y_i^v) for the non-fixed columns
  // not recomputed fresh; each update's rounding is charged to the column
  // (2 u (|a_ij| (|y_i| + |y_i^v|) + |d_j|)), and a column whose charged
  // drift exceeds deltaDriftFraction * tolD_j is recomputed fresh instead.
  vDeltaCols_.clear();
  {
    // The arrays through local pointers (the stamp stores are byte
    // stores, which otherwise force every member pointer to be reloaded);
    // the same operations per entry in the same order.
    double* const vD = vD_.data();
    double* const vErr = vDErr_.data();
    uint8_t* const stamp = vColStamp_.data();
    const uint8_t* const stat = s.status.data();
    const double* const rv = lp_.rowValue();
    const double* const sd = s.d.data();
    const double* const scost = s.cost.data();
    double* const vy = vY_.data();
    uint8_t* const rowFlag = vRowFlag_.data();
    for (int32_t i : vDirtyRows_) {
      rowFlag[size_t(i)] = 0;
      addRow(i);
      const size_t li = size_t(n_ + i);
      const double yi = sd[li] - scost[li];
      const double yo = vy[size_t(i)];
      vy[size_t(i)] = yi;
      const double dy = yi - yo;
      if (dy == 0) continue;
      const double ymag = std::fabs(yi) + std::fabs(yo);
      for (int32_t k = rs[i], k1 = rs[i + 1]; k < k1; ++k) {
        const int j = rci[k];
        const uint8_t sj = stamp[j];
        if (sj == 1 || stat[j] == kVarFixed) continue;
        const double a = rv[k];
        const double nd = vD[j] - a * dy;
        vD[j] = nd;
        vErr[j] += 2 * kU * (std::fabs(a) * ymag + std::fabs(nd));
        if (sj == 0) {
          stamp[j] = 2;
          vDeltaCols_.push_back(j);
        }
      }
    }
  }
  vDirtyRows_.clear();
  for (int32_t j : vDeltaCols_) {
    if (vDErr_[size_t(j)] > cfg_.deltaDriftFraction * tolD_[size_t(j)]) {
      vColStamp_[size_t(j)] = 0;
      addCol(j);  // fresh below
      ++counters_.deltaRefreshes;
      continue;
    }
    vColStamp_[size_t(j)] = 0;
    const uint8_t st = s.status[size_t(j)];
    const double dj = vD_[size_t(j)];
    const double tolD = tolD_[size_t(j)] + vDAllow_[size_t(j)] + vDErr_[size_t(j)];
    badAll |= unsigned(dualViolated(st, dj, tolD) && !rayExempt(j, dj));
    s.d[size_t(j)] = st == kVarBasic ? 0.0 : dj;
    if (((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0)) &&
        s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf)
      s.wrongSign.push_back(j);
  }
  counters_.deltaColumns += int64_t(vDeltaCols_.size());
  // Reduced costs of the affected columns, as in the full pass.
  for (int32_t j : vCols_) {
    vColStamp_[size_t(j)] = 0;
    const uint8_t st = s.status[size_t(j)];
    const double cj = s.cost[size_t(j)];
    double dj = cj, mag = std::fabs(cj);
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
      const size_t li = size_t(n_ + ri[e]);
      const double t = (s.d[li] - s.cost[li]) * cv[e];
      dj -= t;
      mag += std::fabs(t);
    }
    const double allow = double(cs[j + 1] - cs[j] + 64) * kU * mag;
    const double tolD = tolD_[size_t(j)] + allow;
    badAll |= unsigned(dualViolated(st, dj, tolD) && !rayExempt(j, dj));
    vD_[size_t(j)] = dj;
    vDAllow_[size_t(j)] = allow;
    vDErr_[size_t(j)] = 0;
    const double keep = s.d[size_t(j)];
    s.d[size_t(j)] = st == kVarBasic ? 0.0 : st == kVarFixed ? keep : dj;
    if (((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0)) &&
        s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf)
      s.wrongSign.push_back(j);
  }
  // Activities and logical signs of the affected rows.
  const int32_t* const rowNnz = rowNnz_.data();
  double objErr = 0;
  for (int32_t i : vRows_) {
    vActRow_[size_t(i)] = 0;
    const int v = n_ + i;
    const double tol = tolP_[size_t(v)] + double(rowNnz[i] + 64 + 4 * int64_t(upd[i])) * kU * actAbs[i];
    badAll |=
        unsigned(outside(act[i], s.lower[size_t(v)], s.upper[size_t(v)], tol)) |
        unsigned(std::fabs(act[i] - s.x[size_t(v)]) > tol) |
        unsigned(dualViolated(s.status[size_t(v)], s.d[size_t(v)], tolD_[size_t(v)]) && !rayExempt(v, s.d[size_t(v)]));
    if (s.status[size_t(v)] != kVarBasic)
      objErr += std::fabs((s.d[size_t(v)] - s.cost[size_t(v)]) * (act[i] - s.x[size_t(v)]));
  }
  verifyObjErr_ = objErr;
  const bool ok = badAll == 0;
  if (ok) {
    s.objective = obj.value();
    vObj_ = obj.s;
    vObjC_ = obj.c;
    ++vSinceFull_;
  } else {
    // A violation found from updated sums is settled by the full pass
    // (fresh sums), not declared here.
    vBaseValid_ = false;
  }
  counters_.cycles[kCycVerify] += cycles() - t0;
  return ok ? 1 : -1;
}

bool DualSimplex::verifyFullPass() {
  PassScope p_(counters_, kPassFullVerify);
  // All checks run on the scaled data; every comparison is of the form
  // |q'| <= tol' where q' and tol' are the original-unit quantity and
  // tolerance times the same power of two, so each check is exactly the
  // original-unit check at 1e-7.  The only allowance beyond tolP / tolD is
  // the rounding of the check's own sum, (nnz + 64) 2^-53 times the sum of
  // the magnitudes of its terms (a basic solution cannot be resolved more
  // finely than that).  One pass over the columns, O(nnz(A) + n + m).
  const uint64_t t0 = cycles();
  ++counters_.verifications;
  ++counters_.fullVerifications;
  invalidateVerifyBase();
  DualState& s = state_;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  constexpr double kU = 1.1102230246251565e-16;
  bool ok = true;
  double* const act = actScratch_.data();
  double* const actAbs = actAbsScratch_.data();
  double* const y = yScratch_.data();
  for (int i = 0; i < m_; ++i) {
    act[i] = 0;
    actAbs[i] = 0;
    y[i] = s.d[size_t(n_ + i)] - s.cost[size_t(n_ + i)];
  }
  // One column sweep (A is read once: memory-bound on dense families):
  // bounds, activities A x (from x, not the incremental logical values),
  // reduced costs d_j = c_j - y^T a_j from the row duals (summed in column
  // order from c_j: the exported duals are these values) with the sign
  // their status demands (basic: |d_j| <= tolD; fixed: not checked, d_j is
  // lazy), c^T x.
  CompSum obj;
  unsigned badAll = 0;
  // Sparse row duals -> the reduced costs row-wise over their rows;
  // the column sweep then reads A only for the columns with x_j != 0.
  double* const dRow = dRowScratch_.data();
  double* const magRow = magRowScratch_.data();
  const bool rowwise = rowwiseReducedCosts(lp_, y, nullptr, s.cost.data(), rowwiseFraction(), dRow, magRow);
  ++(rowwise ? counters_.rowwiseDualPasses : counters_.columnwiseDualPasses);
  for (int j = 0; j < n_; ++j) {
    const double xj = s.x[size_t(j)];
    const uint8_t st = s.status[size_t(j)];
    const int32_t b = cs[j], e1 = cs[j + 1];
    badAll |= unsigned(outside(xj, s.lower[size_t(j)], s.upper[size_t(j)], tolP_[size_t(j)]));
    if (xj != 0) {
      obj.add(s.cost[size_t(j)] * xj);
      for (int32_t e = b; e < e1; ++e) {
        const double t = cv[e] * xj;
        act[ri[e]] += t;
        actAbs[ri[e]] += std::fabs(t);
      }
    }
    if (st == kVarFixed) continue;
    double dj = s.cost[size_t(j)], mag = std::fabs(dj);
    if (rowwise) {
      dj = dRow[j];
      mag = magRow[j];
    } else {
      for (int32_t e = b; e < e1; ++e) {
        const double t = y[ri[e]] * cv[e];
        dj -= t;
        mag += std::fabs(t);
      }
    }
    const double allowD = double(e1 - b + 64) * kU * mag;
    const double tolD = tolD_[size_t(j)] + allowD;
    badAll |= unsigned(dualViolated(st, dj, tolD) && !rayExempt(j, dj));
    vD_[size_t(j)] = dj;
    vDAllow_[size_t(j)] = allowD;
    vDErr_[size_t(j)] = 0;
    if (st != kVarBasic) {
      s.d[size_t(j)] = dj;
      // The fresh value may be wrong-signed within tolerance where the
      // incremental one was not: hand boxed ones to the flip cleanup.
      if (((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0)) &&
          s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf)
        s.wrongSign.push_back(j);
    }
  }
  // Row activities within the row bounds; logical reduced costs y_i by
  // status (basic logicals have d = 0 exactly and pass).
  const int32_t* const rowNnz = rowNnz_.data();
  double objErr = 0;
  for (int i = 0; i < m_; ++i) {
    const int v = n_ + i;
    const double tol = tolP_[size_t(v)] + double(rowNnz[i] + 64) * kU * actAbs[i];
    // The logical's value is the exported row activity: it must be A x
    // within the same tolerance (an FT-drifted basic logical 7.6e-6
    // relative off A x passed when only A x was checked against the bounds).
    badAll |=
        unsigned(outside(act[i], s.lower[size_t(v)], s.upper[size_t(v)], tol)) |
        unsigned(std::fabs(act[i] - s.x[size_t(v)]) > tol) |
        unsigned(dualViolated(s.status[size_t(v)], s.d[size_t(v)], tolD_[size_t(v)]) && !rayExempt(v, s.d[size_t(v)]));
    if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
    if (s.status[size_t(v)] != kVarBasic) objErr += std::fabs(y[i] * (act[i] - s.x[size_t(v)]));
  }
  verifyObjErr_ = objErr;
  ok = badAll == 0;
  if (ok) {
    // The exported objective is the recomputed c^T x (+ offset in finish).
    s.objective = obj.value();
    // Base of the incremental verification (logical costs are 0 here: no
    // shifts at an Optimal).
    if (cfg_.incrementalVerify && s.shifted.empty()) {
      vAct_.swap(actScratch_);
      vActAbs_.swap(actAbsScratch_);
      std::copy(yScratch_.begin(), yScratch_.begin() + m_, vY_.begin());
      for (int j = 0; j < n_; ++j) vX_[size_t(j)] = s.x[size_t(j)];
      std::fill(vUpd_.begin(), vUpd_.end(), 0);
      vObj_ = obj.s;
      vObjC_ = obj.c;
      vSinceFull_ = 0;
      vBaseValid_ = true;
    }
  } else {
    ++counters_.verifyFailures;
  }
  counters_.fullVerifyCycles += cycles() - t0;
  counters_.cycles[kCycVerify] += cycles() - t0;
  return ok;
}

bool DualSimplex::cleanupWrongSign() {
  CycleScope scope_(counters_.extraCycles[kXCleanupWrongSign]);
  DualState& s = state_;
  if (s.wrongSign.empty()) return false;
  const double impact = cfg_.cleanupImpact * std::max(1.0, std::fabs(lp_.offset() + s.objective));
  colRhs_.clear();
  bool flipped = false;
  for (int32_t v : s.wrongSign) {
    const uint8_t st = s.status[size_t(v)];
    const double dj = s.d[size_t(v)];
    const double range = s.upper[size_t(v)] - s.lower[size_t(v)];
    if (!(range < kLpInf)) continue;
    if (st == kVarLower && dj < 0 && -dj * range > impact) {
      s.status[size_t(v)] = kVarUpper;
      s.x[size_t(v)] = s.upper[size_t(v)];
      s.objective += s.cost[size_t(v)] * range;
      addColumnTo(v, range, colRhs_);
    } else if (st == kVarUpper && dj > 0 && dj * range > impact) {
      s.status[size_t(v)] = kVarLower;
      s.x[size_t(v)] = s.lower[size_t(v)];
      s.objective -= s.cost[size_t(v)] * range;
      addColumnTo(v, -range, colRhs_);
    } else {
      continue;
    }
    flipped = true;
    touchVar(v);
    ++counters_.cleanupFlips;
  }
  s.wrongSign.clear();
  if (flipped)
    applyColumnDelta(colRhs_);
  else
    colRhs_.clear();
  return flipped;
}

bool DualSimplex::boxedFlip() {
  const int64_t f0 = counters_.cleanupFlips;
  const bool flipped = cleanupWrongSign();
  counters_.boxedScanFlips += counters_.cleanupFlips - f0;
  return flipped;
}

bool DualSimplex::collectBoxedWrongSign() {
  // a flip needs a wrong sign against 0 (wrongSignBits); candidates
  // are collected in ascending order as by the full pass.
  const uint64_t t0 = cycles();
  ++counters_.boxedScans;
  DualState& s = state_;
  const double impact = cfg_.cleanupImpact * std::max(1.0, std::fabs(lp_.offset() + s.objective));
  const uint8_t* const st = s.status.data();
  const double* const d = s.d.data();
  const double* const lo = s.lower.data();
  const double* const up = s.upper.data();
  const bool all = !(impact >= 0);
  bool any = false;
  for (int v0 = 0, nm = n_ + m_; v0 < nm; v0 += 64) {
    uint64_t b = scanBits(st + v0, d + v0, std::min(64, nm - v0), all);
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      if (st[v] != kVarLower && st[v] != kVarUpper) continue;
      const double range = up[v] - lo[v];
      if (!(range < kLpInf)) continue;
      const double dj = d[v];
      if ((st[v] == kVarLower && dj < 0 && -dj * range > impact) ||
          (st[v] == kVarUpper && dj > 0 && dj * range > impact)) {
        s.wrongSign.push_back(v);
        any = true;
      }
    }
  }
  if (any) ++counters_.boxedScanHits;
  counters_.boxedScanCycles += cycles() - t0;
  return any;
}

void DualSimplex::exitScan(ExitScan& out) const {
  const DualState& s = state_;
  const double impact = cfg_.cleanupImpact * std::max(1.0, std::fabs(lp_.offset() + s.objective));
  const double f = unboxedTol();
  const uint8_t* const st = s.status.data();
  const double* const d = s.d.data();
  const double* const lo = s.lower.data();
  const double* const up = s.upper.data();
  const double* const tolD = tolD_.data();
  const double* const sc = scale_.data();
  const int nm = n_ + m_;
  unsigned boxedBits = 0, unboxedBits = 0, plainBits = 0;
  double dual = 0;
  // Only wrong-signed nonbasics can set a bit or the measure.
  const bool all = !(impact >= 0) || !(f >= 0) || !(tol_.dual >= 0);
  for (int v0 = 0; v0 < nm; v0 += 64) {
    uint64_t b = scanBits(st + v0, d + v0, std::min(64, nm - v0), all);
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      const unsigned mask = kWrongSideMask[st[v] & 7];
      const double dv = d[v];
      const double range = up[v] - lo[v];
      const double gain = dv * range;
      const double tol = tolD[v];
      const double tolU = tol * f;
      const unsigned boxed = range < kLpInf;
      boxedBits |= mask & (unsigned(gain < -impact) | (unsigned(gain > impact) << 1)) & (0u - boxed);
      unboxedBits |= mask & (unsigned(dv < -tolU) | (unsigned(dv > tolU) << 1)) & (0u - (boxed ^ 1u));
      plainBits |= mask & (unsigned(dv < -tol) | (unsigned(dv > tol) << 1));
      if (measureDual_ && mask) {
        // infeasibilities(): lower -d, upper d, free |d| (mask 1, 2, 3).
        const double viol = mask == 1 ? -dv : mask == 2 ? dv : std::fabs(dv);
        if (viol > 0) dual = std::max(dual, viol / sc[v]);
      }
    }
  }
  out.boxed = boxedBits != 0;
  out.unboxed = unboxedBits != 0;
  out.plain = plainBits != 0;
  out.measured = measureDual_;
  out.dual = dual;
}

void DualSimplex::finishOptimalScanned(Result& res, const ExitScan& xs) {
  // finish() changes neither d nor statuses on an Optimal exit without
  // artificial bounds or a phase 1 (both end before the exit scans).
  exitScanned_ = artCount_ == 0 && !phase1Active_ && !needPhase1_;
  exitScanMeasured_ = xs.measured;
  exitScanDual_ = xs.dual;
  exitScanPlain_ = xs.plain;
  finish(res, Status::kOptimal, Decline::kNone);
}

void DualSimplex::applyColumnDelta(IndexedVector& g) {
  if (g.count() == 0 && g.indexed()) return;
  DualState& s = state_;
  factor_.solveColumn(g, flipCol_, SolveClass::kFlip);
  g.clear();
  touchPositions(flipCol_);
  const double* const fv = flipCol_.values();
  const int32_t* const fi = flipCol_.index();
  // The objective accumulates in a local (same operations in the same
  // order), so the x stores do not force a store/reload of it.
  double obj = s.objective;
  for (int a = 0, c = flipCol_.count(); a < c; ++a) {
    const int r = fi[a];
    const int v = s.head[size_t(r)];
    s.x[size_t(v)] -= fv[r];
    obj -= s.cost[size_t(v)] * fv[r];
    s.markPosition(r, tolP_[size_t(v)]);
  }
  s.objective = obj;
  flipCol_.clear();
}

// The adaptive phase-1 choice of a solve that meets many large wrong signs
// at once.  The shift path leaves every shifted column that stays nonbasic
// dual infeasible at the shift removal, and each costs the primal cleanup
// at least a pivot: more than phase1SwitchIters of them predict a cleanup
// above the switch level whatever the LP's earlier solves measured (a
// warm solve after new costs for every column, where the wrong signs are
// the LP's own costs, as from the slack basis).
void DualSimplex::choosePhase1ByCount(const std::vector<int32_t>* cand) {
  if (cfg_.dualPhase1 != 3 || phase1Active_ || solvePhase1Choice_ >= 0) return;
  if (cfg_.phase1LargeRows > 0 && m_ >= cfg_.phase1LargeRows) return;  // phase 1 on every large wrong sign
  const DualState& s = state_;
  const double limit = cfg_.phase1SwitchIters;
  int64_t count = 0;
  auto one = [&](int v) {
    const uint8_t st = s.status[size_t(v)];
    const double dj = s.d[size_t(v)], tol = cfg_.phase1ShiftLimit * tolD_[size_t(v)];
    if (st == kVarLower ? (dj < -tol && !(s.upper[size_t(v)] < kLpInf))
                        : st == kVarUpper ? (dj > tol && !(s.lower[size_t(v)] > -kLpInf))
                                          : (st == kVarFree && std::fabs(dj) > tol))
      count += !rayExempt(v, dj);
  };
  if (cand) {
    for (int32_t v : *cand)
      if (varEligible(s.status[size_t(v)])) one(v);
  } else {
    const bool all = !(tol_.dual >= 0);
    for (int v0 = 0, nm = n_ + m_; v0 < nm && double(count) <= limit; v0 += 64) {
      uint64_t b = scanBits(s.status.data() + v0, s.d.data() + v0, std::min(64, nm - v0), all);
      while (b) {
        one(v0 + lowestBit(b));
        b &= b - 1;
      }
    }
  }
  if (double(count) > limit) solvePhase1Choice_ = 1;
}

void DualSimplex::fixDualInfeasibility(bool allowShift) {
  CycleScope scope_(counters_.extraCycles[kXFixDualInfeasibility]);
  const DualState& s = state_;
  if (allowShift) choosePhase1ByCount(nullptr);
  colRhs_.clear();
  // a repair needs a wrong sign against 0 (wrongSignBits); fixDualOne
  // changes only v itself.
  const bool all = !(tol_.dual >= 0);
  for (int v0 = 0, nm = n_ + m_; v0 < nm; v0 += 64) {
    uint64_t b = scanBits(s.status.data() + v0, s.d.data() + v0, std::min(64, nm - v0), all);
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      if (dualFixDue(s.status[size_t(v)], s.d[size_t(v)], tolD_[size_t(v)])) fixDualOne(v, allowShift);
    }
  }
  applyColumnDelta(colRhs_);
}

void DualSimplex::fixDualInfeasibilityIn(const std::vector<int32_t>& cand, bool allowShift) {
  CycleScope scope_(counters_.extraCycles[kXFixDualInfeasibility]);
  // Only violators act in fixDualOne (and they do not change another
  // variable's test): collect them, then repair in ascending order.
  const DualState& s = state_;
  fixCand_.clear();
  for (int32_t v : cand) {
    if (dualFixDue(s.status[size_t(v)], s.d[size_t(v)], tolD_[size_t(v)])) fixCand_.push_back(v);
  }
  std::sort(fixCand_.begin(), fixCand_.end());
  if (allowShift) choosePhase1ByCount(&fixCand_);
  colRhs_.clear();
  for (int32_t v : fixCand_) fixDualOne(v, allowShift);
  applyColumnDelta(colRhs_);
}

// The repair of one variable passing dualFixDue (anything else is a no-op).
void DualSimplex::fixDualOne(int v, bool allowShift) {
  DualState& s = state_;
  {
    const uint8_t st = s.status[size_t(v)];
    if (!varEligible(st)) return;
    const double dj = s.d[size_t(v)], tol = tolD_[size_t(v)];
    if (rayExempt(v, dj)) return;
    if (st == kVarLower && dj < -tol) {
      if (s.upper[size_t(v)] < kLpInf) {
        const double dx = s.upper[size_t(v)] - s.x[size_t(v)];
        s.status[size_t(v)] = kVarUpper;
        s.x[size_t(v)] = s.upper[size_t(v)];
        s.objective += s.cost[size_t(v)] * dx;
        addColumnTo(v, dx, colRhs_);
        touchVar(v);
        ++counters_.sideFlipsAtStart;
      } else if (allowShift) {
        repairUnboxed(v, dj, &counters_.shiftsInstall, colRhs_);
      }
    } else if (st == kVarUpper && dj > tol) {
      if (s.lower[size_t(v)] > -kLpInf) {
        const double dx = s.lower[size_t(v)] - s.x[size_t(v)];
        s.status[size_t(v)] = kVarLower;
        s.x[size_t(v)] = s.lower[size_t(v)];
        s.objective += s.cost[size_t(v)] * dx;
        addColumnTo(v, dx, colRhs_);
        touchVar(v);
        ++counters_.sideFlipsAtStart;
      } else if (allowShift) {
        repairUnboxed(v, dj, &counters_.shiftsInstall, colRhs_);
      }
    } else if (st == kVarFree && std::fabs(dj) > tol && allowShift) {
      repairUnboxed(v, dj, &counters_.shiftsInstall, colRhs_);
    }
  }
}

void DualSimplex::rebuildEligible() {
  std::vector<uint8_t>& flags = eligFlags_;  // no per-call allocation
  flags.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) flags[size_t(j)] = varEligible(state_.status[size_t(j)]) ? 1 : 0;
  if (cfg_.eligDiffCost > 0 && denseA_) {
    // An install changes few columns' eligibility (a cold restore's
    // basis differs from the current one in a few positions), while the
    // full build rewrites the whole row-wise copy.  Move only the changed
    // columns when their
    // entries, weighted by the per-entry cost of a move against a build
    // entry, stay below nnz(A).
    const int32_t* const cs = lp_.colStart();
    const int64_t nnz = int64_t(cs[n_]);
    const int64_t budget = int64_t(double(nnz) / cfg_.eligDiffCost);
    int64_t moved = 0;
    eligDiff_.clear();
    for (int j = 0; j < n_ && moved <= budget; ++j)
      if ((flags[size_t(j)] != 0) != elig_.isEligible(j)) {
        eligDiff_.push_back(j);
        moved += cs[j + 1] - cs[j];
      }
    if (moved <= budget) {
      for (int32_t j : eligDiff_) elig_.setEligible(j, flags[size_t(j)] != 0);
      eligDiff_.clear();
      return;
    }
    eligDiff_.clear();
  }
  elig_.build(lp_, flags.data());
}

bool DualSimplex::exchangeToBasis(const LpBasis& basis) {
  BasisFactor::WorkPause workPause_(factor_);  // install work, not iterations
  PassScope p_(counters_, kPassExchangeSolves);
  DualState& s = state_;
  if (!s.valid || !factor_.hasFactor() || factor_.refactorReason() != RefactorReason::kNone) {
    ++counters_.exchangeDeclines[kExchNoState];
    return false;
  }
  if (!basis.valid || int(basis.col_status.size()) != n_ || int(basis.row_status.size()) != m_) return false;
  const int nm = n_ + m_;
  targetBasic_.assign(size_t(nm), 0);
  enterList_.clear();
  int basics = 0;
  for (int v = 0; v < nm; ++v) {
    const bool b = (v < n_ ? basis.col_status[size_t(v)] : basis.row_status[size_t(v - n_)]) == LpBasisStatus::kBasic;
    if (!b) continue;
    targetBasic_[size_t(v)] = 1;
    ++basics;
    if (s.status[size_t(v)] != kVarBasic) {
      enterList_.push_back(v);
      // Three solves per exchange against a refactor + seed: on small LPs
      // (m / 16 < exchangeMax) only a few exchanges pay.
      if (int(enterList_.size()) > std::min(cfg_.exchangeMax, std::max(2, m_ / 16))) {
        ++counters_.exchangeDeclines[kExchTooMany];
        return false;
      }
    }
  }
  if (basics != m_) return false;  // repairs belong to the refactor path
  const int h = int(enterList_.size());
  const int updateCap = tol_.maxUpdates;
  if (factor_.numUpdates() + h > updateCap) {
    ++counters_.exchangeDeclines[kExchBudget];
    return false;
  }
  leavePos_.clear();
  for (int r = 0; r < m_; ++r)
    if (!targetBasic_[size_t(s.head[size_t(r)])]) leavePos_.push_back(r);
  if (int(leavePos_.size()) != h) return false;
  const double* const colNorm2 = lp_.colNorm2();
  // Entering order: as listed; an entering column whose best leaving pivot
  // is too small is deferred once (another exchange first may raise it).
  int deferred = 0;
  for (size_t a = 0; a < enterList_.size(); ++a) {
    const int q = enterList_[a];
    factor_.solveVariable(q, alphaCol_, SolveClass::kColumn);
    const double* const av = alphaCol_.values();
    double amax = 0;
    {
      const int32_t* const ai = alphaCol_.index();
      for (int k = 0, c = alphaCol_.count(); k < c; ++k) amax = std::max(amax, std::fabs(av[ai[k]]));
    }
    // Leaving position: the largest |alpha_r| among the positions whose
    // variable leaves in the target.
    size_t best = leavePos_.size();
    double bestAbs = 0;
    for (size_t k = 0; k < leavePos_.size(); ++k) {
      const double v = std::fabs(av[leavePos_[k]]);
      if (v > bestAbs) {
        bestAbs = v;
        best = k;
      }
    }
    if (best == leavePos_.size() || bestAbs < 0.01 * amax || bestAbs < tol_.updatePivot) {
      alphaCol_.clear();
      if (deferred < h && a + 1 < enterList_.size()) {
        ++deferred;
        enterList_.push_back(q);
        continue;
      }
      ++counters_.exchangeDeclines[kExchSmallPivot];
      return false;
    }
    const int r = leavePos_[best];
    const int p = s.head[size_t(r)];
    const double acr = av[r];
    // DSE weights through the exchange (6.2 step 10): rho = e_r^T B^{-1},
    // tau = B^{-1} rho.
    rowRhs_.clear();
    rowRhs_.set(r, 1.0);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kRow);
    double wr = 0;
    {
      const double* const v = rho_.values();
      const int32_t* const idx = rho_.index();
      for (int k = 0, c = rho_.count(); k < c; ++k) wr += v[idx[k]] * v[idx[k]];
    }
    factor_.solveColumn(rho_, tau_, SolveClass::kTau);
    {
      const int32_t* const ci = alphaCol_.index();
      const double* const tv = tau_.values();
      double* const w = s.w.data();
      const double pn2 = p < n_ ? colNorm2[p] : 1.0;
      const double inv = 1.0 / acr;
      const double wMin = tol_.weightMin;
      for (int k = 0, c = alphaCol_.count(); k < c; ++k) {
        const int i = ci[k];
        if (i == r) continue;
        const double kk = av[i] * inv;
        w[i] = std::max(std::max(w[i] - 2 * kk * tv[i] + kk * kk * wr, kk * kk / pn2), wMin);
      }
      w[r] = std::max(wr * inv * inv, wMin);
    }
    rho_.clear();
    tau_.clear();
    if (!factor_.update(r, q, alphaCol_)) {
      ++counters_.exchangeDeclines[kExchRejected];
      alphaCol_.clear();
      return false;
    }
    alphaCol_.clear();
    s.head[size_t(r)] = q;
    s.pos[size_t(q)] = r;
    s.pos[size_t(p)] = -1;
    s.status[size_t(q)] = kVarBasic;
    s.status[size_t(p)] = kVarLower;  // placed by finishExchangeInstall
    leavePos_[best] = leavePos_.back();
    leavePos_.pop_back();
    ++counters_.exchangeSwaps;
  }
  itersSinceRefactor_ = factor_.numUpdates();
  return true;
}

void DualSimplex::finishExchangeInstall(const LpBasis& basis) {
  PassScope p_(counters_, kPassExchangeFinish);
  DualState& s = state_;
  invalidateVerifyBase();
  for (int32_t v : s.shifted) s.cost[size_t(v)] = baseCost_[size_t(v)];
  s.shifted.clear();
  s.valid = false;  // no drift measure against the previous basis's values
  const int nm = n_ + m_;
  for (int v = 0; v < nm; ++v) {
    if (s.status[size_t(v)] == kVarBasic) {
      s.d[size_t(v)] = 0;
      continue;
    }
    const LpBasisStatus bs = v < n_ ? basis.col_status[size_t(v)] : basis.row_status[size_t(v - n_)];
    s.status[size_t(v)] = bs == LpBasisStatus::kUpper ? kVarUpper : bs == LpBasisStatus::kZero ? kVarFree : kVarLower;
    placeNonbasic(v);
  }
  recomputePrimal();
  recomputeDuals(false);
  CompSum obj;
  for (int v = 0; v < nm; ++v)
    if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
  s.objective = obj.value();
  rebuildInfeasibility();
  for (int j = 0; j < n_; ++j) {
    const bool on = varEligible(s.status[size_t(j)]);
    if (elig_.isEligible(j) != on) elig_.setEligible(j, on);
  }
  fixDualInfeasibility(true);
  s.valid = true;
}

bool DualSimplex::installBasis(const LpBasis& basis, WeightMode weights, bool fixDual) {
  phase1Resume_ = false;
  BasisFactor::WorkPause workPause_(factor_);  // install work, not iterations
  if (!loaded_) return false;
  exportBoundDuals_ = false;
  DualState& s = state_;
  invalidateVerifyBase();
  const bool exact = weights == WeightMode::kExact || weights == WeightMode::kExactIfSmall;
  const bool carry = !exact && weights != WeightMode::kUnit && s.valid;
  if (carry) {
    carriedWeight_.assign(size_t(n_ + m_), 0.0);
    for (int r = 0; r < m_; ++r) carriedWeight_[size_t(s.head[size_t(r)])] = s.w[size_t(r)];
  }
  for (int32_t v : s.shifted) s.cost[size_t(v)] = baseCost_[size_t(v)];
  s.shifted.clear();
  s.valid = false;
  {
    PassScope p_(counters_, kPassInstallRefactor);
    setStatusFromBasis(basis);
    if (!refactorAndRecompute(true)) return false;
  }
  {
    PassScope p_(counters_, kPassInstallEligible);
    rebuildEligible();
  }
  if (exact) {
    PassScope p_(counters_, kPassInstallWeights);
    computeExactWeights();
  } else if (carry) {
    for (int r = 0; r < m_; ++r) {
      const double cw = carriedWeight_[size_t(s.head[size_t(r)])];
      s.w[size_t(r)] = cw > 0 ? cw : 1.0;
    }
  } else {
    for (int r = 0; r < m_; ++r) s.w[size_t(r)] = 1.0;
  }
  if (fixDual) {
    PassScope p_(counters_, kPassInstallDualRepair);
    fixDualInfeasibility(true);
  }
  s.valid = true;
  return true;
}

// ---------------------------------------------------------------------------
// Bound edits (beers_lp_design.md, section 10).

void DualSimplex::applyBound(int v, double lo, double up, IndexedVector& g) {
  DualState& s = state_;
  // An artificial bound (placed by an activate repair) is replaced by the
  // edit: always take the edit path, which re-places the variable.
  const bool artificial = artCount_ != 0 && artSide_[size_t(v)] != 0;
  if (artificial) releaseArtificial(v);
  if (!artificial && s.lower[size_t(v)] == lo && s.upper[size_t(v)] == up) return;
  ++counters_.edits;
  touchVar(v);
  noteBoundCost(v);
  s.lower[size_t(v)] = lo;
  s.upper[size_t(v)] = up;
  const uint8_t st = s.status[size_t(v)];
  if (st == kVarBasic) {
    s.markPosition(s.pos[size_t(v)], tolP_[size_t(v)]);
    return;
  }
  const double xOld = s.x[size_t(v)];
  uint8_t ns;
  double xn;
  double dj = 0;
  const double tol = tolD_[size_t(v)];
  const bool lf = lo > -kLpInf, uf = up < kLpInf;
  if (lo == up) {
    ns = kVarFixed;
    xn = lo;
  } else {
    if (st == kVarFixed) s.d[size_t(v)] = freshReducedCost(v);
    dj = s.d[size_t(v)];
    if (dj > tol) {
      ns = lf ? kVarLower : uf ? kVarUpper : kVarFree;
    } else if (dj < -tol) {
      ns = uf ? kVarUpper : lf ? kVarLower : kVarFree;
    } else if (st == kVarLower && lf) {
      ns = kVarLower;
    } else if (st == kVarUpper && uf) {
      ns = kVarUpper;
    } else if (lf && uf) {
      ns = std::fabs(xOld - lo) <= std::fabs(xOld - up) ? kVarLower : kVarUpper;
    } else {
      ns = lf ? kVarLower : uf ? kVarUpper : kVarFree;
    }
    xn = ns == kVarLower ? lo : ns == kVarUpper ? up : 0.0;
  }
  s.status[size_t(v)] = ns;
  s.x[size_t(v)] = xn;
  if (v < n_) {
    const bool on = varEligible(ns);
    if (elig_.isEligible(v) != on) elig_.setEligible(v, on);
  }
  const double dx = xn - xOld;
  if (dx != 0) {
    s.objective += s.cost[size_t(v)] * dx;
    addColumnTo(v, dx, g);
    ++counters_.editMoves;
  }
  if ((ns == kVarLower && dj < -tol) || (ns == kVarUpper && dj > tol) || (ns == kVarFree && std::fabs(dj) > tol))
    repairUnboxed(v, dj, &counters_.shiftsEdit, g);
}

// ---------------------------------------------------------------------------
// Entry points.

void DualSimplex::setBoundsRaw(const Edits& b) {
  DualState& s = state_;
  {
    // Costs raw (cold path: d and the objective are recomputed by the
    // install); an outstanding shift amount stays on top.
    auto raw = [&](int j, double c) {
      if (unsigned(j) >= unsigned(n_) || !std::isfinite(c)) return;
      const double nc = c * scale_[size_t(j)];
      const double delta = nc - baseCost_[size_t(j)];
      if (delta == 0) return;
      const bool shifted = s.cost[size_t(j)] != baseCost_[size_t(j)];
      setBaseCost(j, nc);
      noteBoundCost(j);
      s.cost[size_t(j)] = shifted ? s.cost[size_t(j)] + delta : nc;
      costEditSolve_ = true;
    };
    if (b.colCost)
      for (int j = 0; j < n_; ++j) raw(j, b.colCost[j]);
    else
      for (const CostEdit& e : b.costs) raw(int(e.index), e.cost);
    if (costEditSolve_) ++counters_.costEditSolves;
  }
  if (b.full) {
    dropDiffLists();
    for (int j = 0; j < n_; ++j) {
      s.lower[size_t(j)] = normBound(b.colLower[j]) / scale_[size_t(j)];
      s.upper[size_t(j)] = normBound(b.colUpper[j]) / scale_[size_t(j)];
    }
    for (int i = 0; i < m_; ++i) {
      const int v = n_ + i;
      s.lower[size_t(v)] = normBound(b.rowLower[i]) / scale_[size_t(v)];
      s.upper[size_t(v)] = normBound(b.rowUpper[i]) / scale_[size_t(v)];
    }
    return;
  }
  for (const BoundEdit& e : b.cols) {
    if (unsigned(e.index) >= unsigned(n_)) continue;
    noteBoundCost(int(e.index));
    s.lower[size_t(e.index)] = normBound(e.lower) / scale_[size_t(e.index)];
    s.upper[size_t(e.index)] = normBound(e.upper) / scale_[size_t(e.index)];
  }
  for (const BoundEdit& e : b.rows) {
    if (unsigned(e.index) >= unsigned(m_)) continue;
    const int v = n_ + e.index;
    noteBoundCost(v);
    s.lower[size_t(v)] = normBound(e.lower) / scale_[size_t(v)];
    s.upper[size_t(v)] = normBound(e.upper) / scale_[size_t(v)];
  }
}

const Edits& DualSimplex::minEdits(const Edits& edits) {
  if (!maximize_ || !edits.hasCostEdits()) return edits;
  senseEdits_ = edits;
  for (CostEdit& c : senseEdits_.costs) c.cost = -c.cost;
  if (edits.colCost) {
    senseCost_.resize(size_t(n_));
    for (int j = 0; j < n_; ++j) senseCost_[size_t(j)] = -edits.colCost[j];
    senseEdits_.colCost = senseCost_.data();
  }
  return senseEdits_;
}

Request DualSimplex::minRequest(const Request& request) const {
  Request r = request;
  // kLpInf means "no cutoff" in either sense.
  if (maximize_) r.cutoff = request.cutoff < kLpInf ? -request.cutoff : kLpInf;
  return r;
}

Result DualSimplex::callerResult(Result res) const {
  res.objective = toCaller(res.objective);
  res.dualBound = toCaller(res.dualBound);
  return res;
}

Result DualSimplex::solveFromBasis(const LpBasis& basis, const Request& request, WeightMode weights,
                                   const Edits* bounds) {
  toleranceRay_ = false;
  if (!cfg_.recoverDeclines) {
    if (!maximize_) return workMarked(solveFromBasisMin(basis, request, weights, bounds), request);
    return callerResult(workMarked(
        solveFromBasisMin(basis, minRequest(request), weights, bounds ? &minEdits(*bounds) : nullptr), request));
  }
  const Request req = maximize_ ? minRequest(request) : request;
  Result res = solveFromBasisMin(basis, req, weights, bounds && maximize_ ? &minEdits(*bounds) : bounds);
  // The entry basis is the one this start installed afresh: no second
  // start from it.
  if (res.status == Status::kUnreliable) recover(req, res, false, &basis);
  res = workMarked(res, req);
  return maximize_ ? callerResult(res) : res;
}

Result DualSimplex::solve(const Edits& edits, const Request& request) {
  toleranceRay_ = false;
  if (!cfg_.recoverDeclines) {
    if (!maximize_) return workMarked(solveMin(edits, request), request);
    return callerResult(workMarked(solveMin(minEdits(edits), minRequest(request)), request));
  }
  const Request req = maximize_ ? minRequest(request) : request;
  // The statuses the solve starts from, for the chain's second step.
  const bool entry = loaded_ && state_.valid;
  if (entry) entryStatus_ = state_.status;
  Result res = solveMin(maximize_ ? minEdits(edits) : edits, req);
  if (res.status == Status::kUnreliable) recover(req, res, entry, nullptr);
  res = workMarked(res, req);
  return maximize_ ? callerResult(res) : res;
}

bool DualSimplex::recoverable(Decline reason) {
  return reason == Decline::kPivotRejected || reason == Decline::kDualInfeasibleAfterShift ||
         reason == Decline::kStall;
}

// The recovery chain (beers_lp_design.md, section 7.2).  A declined
// attempt leaves its basis and the LP's current bounds and costs; what it
// cannot continue from is the solve's own bookkeeping: cost shifts whose
// removal leaves wrong signs, rows marked rejected, approximate weights,
// the perturbation of a warm entry.  Each step installs a basis afresh
// (refactor, x_B and d recomputed from the unshifted costs, exact weights
// on small LPs, no entry perturbation) and runs the dual loop again with
// the iterations and the time the request has left:
//  1. the basis the declined attempt reached (few pivots from the end);
//  2. the basis the solve started from (a warm solve only);
//  3. the start basis once more (the entry basis of a warm solve, the
//     given basis of a cold one), as a standalone solve: the entry
//     perturbation on whatever the workspace's setting and the LP's size,
//     and the standalone recoveries of the dual loop in place of its
//     early declines (a rejected row is retried from a fresh factor, the
//     rejected rows are cleared after pivots, a second stall perturbs
//     again, a constant Harris tolerance).  The workspace's
//     infeasibility rule and tolerances stay.
// A step that ends Unreliable itself leaves the next step, or the caller's
// fallback, the basis it reached.  Steps 1 and 2 take the reasons of
// recoverable() only: the others are not properties of the attempt's
// bookkeeping (an unproven infeasibility returns from either basis, an
// accuracy failure is the path's conditioning).  Step 3 takes every reason
// that leaves a loaded LP: it is a different path through the LP, not the
// same one again.
void DualSimplex::recover(const Request& request, Result& res, bool entry, const LpBasis* given) {
  const Decline first = res.reason;
  if (first == Decline::kNoModel || first == Decline::kBadEdit || !loaded_) return;
  const bool basisSteps = recoverable(first);
  const bool haveEntry = entry && int(entryStatus_.size()) == n_ + m_;
  const auto start = solveStart_;
  const double workStop = workStop_;
  LpCount used = res.iterations;
  // An attempt's request: the iterations, work and time the solve has left.
  auto attemptRequest = [&]() {
    Request r = request;
    r.method = Method::kAuto;
    r.perturbColdEntry = false;
    if (request.iterationLimit < kLpCountInf) r.iterationLimit = std::max<LpCount>(0, request.iterationLimit - used);
    if (request.workLimit < kLpInf) r.workLimit = std::max(0.0, workStop - factor_.iterationWork());
    if (request.timeLimit < kLpInf)
      r.timeLimit = std::max(
          0.0, request.timeLimit - std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    return r;
  };
  smallPivotStart_.valid = false;
  for (int step = int(Recovery::kFreshBasis); step < kRecoveryCount; ++step) {
    LpBasis& basis = recoveryBasis_;
    const bool standalone = step == int(Recovery::kStandalone);
    if (step == int(Recovery::kFreshBasis)) {
      if (!basisSteps) continue;
      basisFromStatus(state_.status.data(), basis);
    } else if (step == int(Recovery::kEntryBasis)) {
      if (!basisSteps || !haveEntry) continue;
      basisFromStatus(entryStatus_.data(), basis);
    } else if (given) {
      basis = *given;
    } else if (haveEntry) {
      basisFromStatus(entryStatus_.data(), basis);
    } else if (int(state_.status.size()) == n_ + m_) {
      basisFromStatus(state_.status.data(), basis);
    } else {
      continue;
    }
    const Request r = attemptRequest();
    ++counters_.recoveryTried[step][int(first)];
    // The perturbation magnitudes depend on the standalone setting.
    const bool keepStandalone = cfg_.standalone, keepPerturb = cfg_.entryPerturb;
    if (standalone) {
      cfg_.standalone = true;
      cfg_.entryPerturb = true;
      perturbMagValid_ = false;
    }
    lastResort_ = standalone;
    tolClaim_.valid = false;
    Result next = solveFromBasisMin(basis, r, WeightMode::kExactIfSmall, nullptr);
    lastResort_ = false;
    tolRayY_.clear();
    if (standalone) {
      cfg_.standalone = keepStandalone;
      cfg_.entryPerturb = keepPerturb;
      perturbMagValid_ = false;
    }
    used += next.iterations;
    counters_.recoveryIterations[step] += next.iterations;
    if (next.status == Status::kUnreliable) continue;
    ++counters_.recoveryAnswered[step][int(first)];
    next.iterations = used;
    next.recovery = Recovery(step);
    next.recoveredFrom = first;
    next.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    res = next;
    return;
  }
  // The basis step 3 reached, for the tolerance claim below.
  const uint8_t* stepStatus = state_.status.data();
  const bool claimable = tolClaim_.valid && cfg_.toleranceClaim && int(state_.status.size()) == n_ + m_;
  // A claim without unbounded mass and without an entry ignored by its
  // rounding bound is the absolute rule's exact proof: no restart may
  // replace it.
  const bool toleranceOnly = claimable && (tolClaim_.radius < kLpInf || tolClaim_.roundingSkip);
  int8_t restart = 0;
  if (smallPivotStart_.valid && (!claimable || toleranceOnly)) {
    // The standalone step met a leaving row without a ratio-test candidate
    // from a fresh factor whose tableau row has an entry below the
    // candidate tolerance in the scaled LP but not in the LP's own units
    // (noteSmallPivotStart).  Once more from the basis that pivots it in,
    // installed afresh with column floors in the factor: such a basis
    // holds a column whose entries are all small next to the largest
    // entry of the basis, which the default absolute pivot tolerance
    // declares dependent.  The attempt runs as step 3 does (standalone,
    // entry perturbation, the step's last-resort rules), except that it
    // records no restart basis and no tolerance candidate of its own.
    // Without a pending claim its answer stands as any step's.  A pending
    // tolerance claim is replaced only by a proof that the LP is feasible
    // at tolP (smallPivotRefutes): an Optimal point that satisfies every
    // bound and row within tolP in exact arithmetic.  Otherwise the claim
    // answers as without the attempt, from the basis step 3 reached.
    smallPivotStart_.valid = false;
    if (claimable) {
      claimStatus_.assign(state_.status.begin(), state_.status.end());
      stepStatus = claimStatus_.data();
    }
    LpBasis& basis = recoveryBasis_;
    basisFromStatus(smallPivotStart_.status.data(), basis);
    const bool keepStandalone = cfg_.standalone, keepPerturb = cfg_.entryPerturb;
    cfg_.standalone = true;
    cfg_.entryPerturb = true;
    perturbMagValid_ = false;
    factor_.setColumnPivotFloor(true);
    lastResort_ = true;
    smallPivotRestart_ = true;
    ++counters_.smallPivotStarts;
    restart = 1;
    Result next = solveFromBasisMin(basis, attemptRequest(), WeightMode::kExactIfSmall, nullptr);
    used += next.iterations;
    counters_.recoveryIterations[int(Recovery::kStandalone)] += next.iterations;
    bool answers = next.status != Status::kUnreliable && !claimable;
    if (claimable && next.status == Status::kOptimal) {
      const LpCount before = used;
      answers = smallPivotRefutes(attemptRequest, next, used);
      counters_.recoveryIterations[int(Recovery::kStandalone)] += used - before;
    }
    lastResort_ = false;
    smallPivotRestart_ = false;
    tolRayY_.clear();
    factor_.setColumnPivotFloor(false);
    cfg_.standalone = keepStandalone;
    cfg_.entryPerturb = keepPerturb;
    perturbMagValid_ = false;
    if (answers) {
      if (next.status != Status::kUnreliable) {
        ++counters_.smallPivotAnswered;
        ++counters_.recoveryAnswered[int(Recovery::kStandalone)][int(first)];
        restart = 2;
      }
      next.iterations = used;
      next.recovery = Recovery::kStandalone;
      next.recoveredFrom = first;
      next.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
      next.smallPivotRestart = restart;
      res = next;
      if (res.status == Status::kUnreliable) res.reason = first;
      tolClaim_.valid = false;
      toleranceRay_ = false;
      return;
    }
  }
  res.iterations = used;
  // Last resort after the chain: the standalone step met a leaving row with
  // no ratio-test candidate from a fresh factor that passed the tolerance
  // test (toleranceCandidate) but no exact rule.  The ray does not depend on
  // the basis the step ended at; that basis is installed afresh, so the
  // answer leaves a live state as any other (the declined step left none).
  LpBasis& reached = recoveryBasis_;
  if (claimable && (basisFromStatus(stepStatus, reached), installBasis(reached, WeightMode::kExactIfSmall))) {
    tolClaim_.valid = false;
    rayIndex_.swap(tolClaim_.index);
    rayValue_.swap(tolClaim_.value);
    hasRay_ = true;
    // Without an entry on an unbounded side the ray is the absolute rule's
    // exact proof (a workspace with the certified rule refused it).
    proofKind_ = tolClaim_.radius < kLpInf || tolClaim_.roundingSkip ? ProofKind::kTolerance : ProofKind::kExact;
    proofSkipLabel_ = tolClaim_.radius == kLpInf && tolClaim_.roundingSkip;
    ++counters_.toleranceClaims;
    finish(res, Status::kInfeasible, Decline::kNone);
    res.iterations = used;
    res.recovery = Recovery::kStandalone;
    res.recoveredFrom = first;
  } else if (toleranceRay_ && cfg_.toleranceClaim) {
    // Last resort for an unbounded LP: an attempt of this solve ended at an
    // unblocked improving ray whose row residues are each within the
    // rounding bound of their rows but not zero (certifyRay), and no
    // attempt answered.  The ray (original units) does not depend on the
    // point; the basis it was found at is installed afresh and its point
    // verified feasible again, as at any Unbounded answer.
    if (installBasis(toleranceRayBasis_, WeightMode::kExactIfSmall, false) && unboundedPointFeasible()) {
      primalRay_.swap(toleranceRayValue_);
      hasPrimalRay_ = true;
      proofKind_ = ProofKind::kTolerance;
      proofSkipLabel_ = false;
      ++counters_.unboundedToleranceClaims;
      finish(res, Status::kUnbounded, Decline::kNone);
      res.iterations = used;
      res.recovery = Recovery::kStandalone;
      res.recoveredFrom = first;
    } else {
      state_.valid = false;
      invalidateVerifyBase();
    }
  }
  tolClaim_.valid = false;
  toleranceRay_ = false;
  res.smallPivotRestart = restart;
  res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

// The restart's Optimal answer against a pending tolerance claim.  The
// claim states that every point satisfying the rows and the finite bounds
// exactly has an unbounded column beyond its radius, where a check at tolP
// cannot decide feasibility in double precision; the restart's point lies
// beyond that radius too (the claim's identity sum_j z_j x_j = 0 forces it
// there), so its being accepted by the engine's own tests (verifyOptimal:
// tolP plus the rounding bound of each row at the point) says nothing
// against the claim.  What does is a point of the LP at tolP in exact
// arithmetic: every structural within tolP of its bounds and every row
// activity sum_j a_ij x_j, summed exactly over the doubles a_ij and x_j
// (ExactSum), within tolP of the row's bounds.  That is a proof that the
// LP is feasible at the tolerance an Infeasible answer is stated in.
// The vertex the restart reached rarely is one: its tight rows hold only
// up to the rounding of their terms (the issue's model: 4.1e-4 on row 3,
// whose terms are 3e12, with ulp(1e6) times 3e6 = 3.5e-4).  So when it
// is not, the LP is solved once more from that vertex with every finite
// row side moved inwards by the row's rounding bound at the point,
// d_i = 2 (nnz_i + 1) u sum_j |a_ij x_j| (sides of an equality row or a
// row narrower than 2 d_i stay), and that point is tested against the
// LP's own bounds; the row sides are then restored by a third solve from
// the basis it reached, whose answer is the solve's.  true: the claim is
// refuted (next holds the answer: the restart's, or that of the solve on
// the restored LP, which may be Unreliable; the LP is proven feasible and
// no claim is made).  false: the claim stands (the LP's bounds are its
// own again).
bool DualSimplex::smallPivotRefutes(const std::function<Request()>& attemptRequest, Result& next, LpCount& used) {
  if (pointWithinTolerance(nullptr, nullptr)) return true;
  std::vector<double>& lo = refuteRowLower_;
  std::vector<double>& up = refuteRowUpper_;
  lo.resize(size_t(m_));
  up.resize(size_t(m_));
  Edits tighten, restore;
  const int32_t* const rs = lp_.rowStart();
  const int32_t* const ci = lp_.colIndex();
  const double* const rv = lp_.rowValue();
  constexpr double kU = 1.1102230246251565e-16;  // 2^-53
  for (int i = 0; i < m_; ++i) {
    const int v = n_ + i;
    lo[size_t(i)] = trueLower(v) * scale_[size_t(v)];
    up[size_t(i)] = trueUpper(v) * scale_[size_t(v)];
    if (!(lo[size_t(i)] < up[size_t(i)])) continue;
    double mag = 0;
    for (int32_t f = rs[i]; f < rs[i + 1]; ++f) {
      const int j = ci[f];
      mag += std::fabs(rv[f] * scale_[size_t(v)] / scale_[size_t(j)] * colValue(j));
    }
    const double d = 2.0 * double(rs[i + 1] - rs[i] + 1) * kU * mag;
    if (!(d > 0) || !(up[size_t(i)] - lo[size_t(i)] > 2 * d)) continue;
    tighten.rows.push_back({LpIndex(i), lo[size_t(i)] + d, up[size_t(i)] - d});
    restore.rows.push_back({LpIndex(i), lo[size_t(i)], up[size_t(i)]});
  }
  if (tighten.rows.empty()) return false;
  LpBasis& basis = recoveryBasis_;
  basisFromStatus(state_.status.data(), basis);
  const Result inner = solveFromBasisMin(basis, attemptRequest(), WeightMode::kExactIfSmall, &tighten);
  used += inner.iterations;
  const bool proven = inner.status == Status::kOptimal && pointWithinTolerance(lo.data(), up.data());
  if (int(state_.status.size()) == n_ + m_) basisFromStatus(state_.status.data(), basis);
  Result back = solveFromBasisMin(basis, attemptRequest(), WeightMode::kExactIfSmall, &restore);
  used += back.iterations;
  if (!proven) return false;
  ++counters_.smallPivotTightened;
  next = back;
  return true;
}

// Every structural within tol_.primal of its bounds and every row
// activity, summed exactly over the doubles a_ij and x_j (original units),
// within tol_.primal of the row's bounds (rowLower / rowUpper, original
// units; null: the LP's current ones).  false when any sign cannot be
// decided exactly.
bool DualSimplex::pointWithinTolerance(const double* rowLower, const double* rowUpper) {
  const double tol = tol_.primal;
  ExactSum& sum = farkasExactSum_;
  auto within = [&](double lo, double up, const std::function<void()>& terms) {
    if (lo > -kLpInf) {
      sum.clear();
      terms();
      sum.add(-lo);
      sum.add(tol);
      const int sg = sum.sign();
      if (sg == 2 || sg < 0) return false;
    }
    if (up < kLpInf) {
      sum.clear();
      terms();
      sum.add(-up);
      sum.add(-tol);
      const int sg = sum.sign();
      if (sg == 2 || sg > 0) return false;
    }
    return true;
  };
  for (int j = 0; j < n_; ++j) {
    const double x = colValue(j);
    if (!within(trueLower(j) * scale_[size_t(j)], trueUpper(j) * scale_[size_t(j)], [&]() { sum.add(x); }))
      return false;
  }
  const int32_t* const rs = lp_.rowStart();
  const int32_t* const ci = lp_.colIndex();
  const double* const rv = lp_.rowValue();
  for (int i = 0; i < m_; ++i) {
    const int v = n_ + i;
    const double lo = rowLower ? rowLower[i] : trueLower(v) * scale_[size_t(v)];
    const double up = rowUpper ? rowUpper[i] : trueUpper(v) * scale_[size_t(v)];
    auto terms = [&]() {
      for (int32_t f = rs[i]; f < rs[i + 1]; ++f) {
        const int j = ci[f];
        sum.addProduct(rv[f] * scale_[size_t(v)] / scale_[size_t(j)], colValue(j));
      }
    };
    if (!within(lo, up, terms)) return false;
  }
  return true;
}

Result DualSimplex::solveFromBasisMin(const LpBasis& basis, const Request& request, WeightMode weights,
                                      const Edits* bounds) {
  const uint64_t entry0_ = cycles();
  Result res;
  measureDual_ = request.measureDual;
  solveStart_ = std::chrono::steady_clock::now();
  solveIterations_ = 0;
  workStop_ = request.workLimit < kLpInf ? factor_.iterationWork() + request.workLimit : kLpInf;
  stepWork0_ = factor_.iterationWork();
  maxStepWork_ = 0;
  accuracyFailuresThisSolve_ = 0;
  shiftRounds_ = 0;
  noiseRefines_ = 0;
  refineFreshDuals_ = false;
  clearRayExempt();
  verifyFailuresThisSolve_ = 0;
  stallCount_ = 0;
  exactWeightsSolve_ = false;
  primalFinishesThisSolve_ = 0;
  lastCutoffCheck_ = -1000000;
  nextCutoffAt_ = 0;
  cutoffBackoff_ = 1;
  hasRay_ = false;
  hasPrimalRay_ = false;
  exportBoundDuals_ = false;
  lastDualBound_ = -kLpInf;
  ++counters_.solves;
  ++counters_.coldSolves;
  if (!loaded_) {
    finish(res, Status::kUnreliable, Decline::kNoModel);
    return res;
  }
  if (bounds && badCostEdit(*bounds)) {
    state_.valid = false;
    finish(res, Status::kUnreliable, Decline::kBadEdit);
    return res;
  }
  if (artCount_ != 0) releaseAllArtificial(false);  // statuses are reinstalled
  if (phase1Active_) endPhase1(false);
  needPhase1_ = false;
  artM_ = 0;
  // A start from the slack basis carries no history: its large wrong signs
  // are the LP's own costs, not the small edits of a warm or restored
  // solve that the adaptive choice measures, and shifting them away runs
  // the dual loop on another LP.  Dual phase 1 there, as for any LP the
  // adaptive choice sends to phase 1.
  solvePhase1Choice_ = basis.valid ? -1 : 1;
  slackStart_ = !basis.valid;
  resetTauSwitch();
  primalIters0_ = counters_.primalIterations;
  costEditSolve_ = false;
  primalPhase2Ran_ = false;
  dualFeasibleKnown_ = false;
  if (bounds) setBoundsRaw(*bounds);
  if (request.method == Method::kPrimal || (request.method == Method::kPrimalIfFeasible && basis.valid)) {
    // Cold primal start (kPrimal also from the slack basis): install
    // without the dual repair; primal phase 2 from a primal feasible
    // vertex; from an infeasible one primal phase 1 first (kPrimal) or the
    // ordinary dual path (kPrimalIfFeasible).
    if (!installBasis(basis, weights, false)) {
      finish(res, Status::kUnreliable, Decline::kNoFactor);
      return res;
    }
    DualState& s = state_;
    size_t k = 0;
    for (size_t a = 0; a < s.infeasList.size(); ++a) {
      const int r = s.infeasList[a];
      if (s.infeasVal[size_t(r)] == 0) {
        s.inList[size_t(r)] = 0;
        continue;
      }
      s.infeasList[k++] = r;
    }
    s.infeasList.resize(k);
    if (k == 0 && artCount_ == 0 && !needPhase1_) {
      pCandComplete_ = false;
      ++counters_.primalEntries;
      counters_.extraCycles[kXColdEntry] += cycles() - entry0_;
      coldEntry_ = true;
      const int pc = primalPhase2(request);
      primalIters0_ = counters_.primalIterations;
      if (endPrimal(pc, res)) return res;
      return iterate(request, res);
    }
    ++counters_.primalColdInfeasible;
    if (request.method == Method::kPrimal) {
      counters_.extraCycles[kXColdEntry] += cycles() - entry0_;
      coldEntry_ = true;
      return primalFromInfeasible(request, res);
    }
    {
      PassScope p_(counters_, kPassInstallDualRepair);
      fixDualInfeasibility(true);
    }
    return (counters_.extraCycles[kXColdEntry] += cycles() - entry0_, coldEntry_ = true, iterate(request, res));
  }
  if (cfg_.exchangeRestore && exchangeToBasis(basis)) {
    ++counters_.coldExchanges;
    exportBoundDuals_ = false;
    finishExchangeInstall(basis);
    return (counters_.extraCycles[kXColdEntry] += cycles() - entry0_, coldEntry_ = true, iterate(request, res));
  }
  // From the slack basis an LP without costs starts from the singleton
  // crash basis (singletonCrash) when it has one.
  const LpBasis& start = !basis.valid && singletonCrash(crashBasis_) ? crashBasis_ : basis;
  if (!installBasis(start, weights)) {
    finish(res, Status::kUnreliable, Decline::kNoFactor);
    return res;
  }
  return (counters_.extraCycles[kXColdEntry] += cycles() - entry0_, coldEntry_ = true, iterate(request, res));
}

// The crash of a dual start from the slack basis on an LP whose structurals
// all have zero cost.  Such an LP is a pure feasibility problem: every
// basis is dual feasible with y = 0 and every ratio of the dual ratio test
// ties at zero.  A structural with a single entry is a scaled logical of
// its row; made basic in place of the logical of a row the slack basis
// leaves infeasible, at the value that puts the row at its violated bound,
// it keeps y = 0 and every reduced cost (its cost is zero) and leaves the
// row feasible.  The dual simplex makes these pivots one by one at zero
// steps (each row's single-entry column wins the tie, its alpha is a unit
// vector); the crash makes them at once, each row with the single-entry
// column of the largest |a| whose new value lies within its bounds.
// s250r10_0_100's dual selection LP (reduced: 129250 rows, 136737 columns,
// 129135 of them single-entry, 116644 rows infeasible at slack): 112776
// swaps, then 13055 dual iterations, 19 s, against 610891 iterations,
// 873 s from the slack basis (the standard dual simplex: 121732, 67 s;
// 2026-11-24).  false: costs, no swap, or no structural with a single entry.
bool DualSimplex::singletonCrash(LpBasis& out) {
  const DualState& s = state_;
  for (int j = 0; j < n_; ++j)
    if (baseCost_[size_t(j)] != 0) return false;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  // The slack start's nonbasic values (placeNonbasic from the lower side).
  auto slackValue = [&](int v) {
    const double l = s.lower[size_t(v)], u = s.upper[size_t(v)];
    return l > -kLpInf ? l : u < kLpInf ? u : 0.0;
  };
  bool any = false;
  for (int j = 0; j < n_ && !any; ++j) any = cs[j + 1] - cs[j] == 1;
  if (!any) return false;
  std::vector<double>& act = crashActivity_;
  act.assign(size_t(m_), 0.0);
  for (int j = 0; j < n_; ++j) {
    const double xj = slackValue(j);
    if (xj == 0) continue;
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) act[size_t(ri[e])] += cv[e] * xj;
  }
  std::vector<int32_t>& pick = crashPick_;
  pick.assign(size_t(m_), -1);
  for (int j = 0; j < n_; ++j) {
    if (cs[j + 1] - cs[j] != 1) continue;
    const int r = ri[cs[j]];
    const double a = cv[cs[j]];
    if (a == 0) continue;
    const int v = n_ + r;
    const double lo = s.lower[size_t(v)], up = s.upper[size_t(v)], tol = tolP_[size_t(v)];
    const double ar = act[size_t(r)];
    double target;
    if (ar < lo - tol)
      target = lo;
    else if (ar > up + tol)
      target = up;
    else
      continue;
    const double xj = slackValue(j) + (target - ar) / a;
    if (!(xj >= s.lower[size_t(j)] && xj <= s.upper[size_t(j)])) continue;
    const int32_t k = pick[size_t(r)];
    if (k < 0 || std::fabs(a) > std::fabs(cv[cs[k]])) pick[size_t(r)] = j;
  }
  out.clear();
  out.col_status.assign(size_t(n_), LpBasisStatus::kLower);
  out.row_status.assign(size_t(m_), LpBasisStatus::kBasic);  // nonbasic structurals placed as at slack
  int swaps = 0;
  for (int r = 0; r < m_; ++r) {
    const int32_t j = pick[size_t(r)];
    if (j < 0) continue;
    out.col_status[size_t(j)] = LpBasisStatus::kBasic;
    out.row_status[size_t(r)] = act[size_t(r)] < s.lower[size_t(n_ + r)] ? LpBasisStatus::kLower : LpBasisStatus::kUpper;
    ++swaps;
  }
  if (swaps == 0) return false;
  counters_.crashSwaps += swaps;
  out.valid = true;
  return true;
}

// A cost edit the engine cannot take (non-finite).  The solve declines and
// the state is dropped, so no later solve continues from the old costs.
bool DualSimplex::badCostEdit(const Edits& edits) const {
  for (const CostEdit& c : edits.costs)
    if (!std::isfinite(c.cost)) return true;
  if (edits.colCost)
    for (int j = 0; j < n_; ++j)
      if (!std::isfinite(edits.colCost[j])) return true;
  return false;
}

Result DualSimplex::solveMin(const Edits& edits, const Request& request) {
  Result res;
  const uint64_t entry0_ = cycles();
  measureDual_ = request.measureDual;
  solveStart_ = std::chrono::steady_clock::now();
  solveIterations_ = 0;
  workStop_ = request.workLimit < kLpInf ? factor_.iterationWork() + request.workLimit : kLpInf;
  stepWork0_ = factor_.iterationWork();
  maxStepWork_ = 0;
  accuracyFailuresThisSolve_ = 0;
  shiftRounds_ = 0;
  noiseRefines_ = 0;
  refineFreshDuals_ = false;
  clearRayExempt();
  verifyFailuresThisSolve_ = 0;
  stallCount_ = 0;
  exactWeightsSolve_ = false;
  primalFinishesThisSolve_ = 0;
  lastCutoffCheck_ = -1000000;
  nextCutoffAt_ = 0;
  cutoffBackoff_ = 1;
  hasRay_ = false;
  hasPrimalRay_ = false;
  exportBoundDuals_ = false;
  lastDualBound_ = -kLpInf;
  ++counters_.solves;
  ++counters_.warmSolves;
  artM_ = 0;
  solvePhase1Choice_ = -1;
  slackStart_ = false;
  resetTauSwitch();
  primalIters0_ = counters_.primalIterations;
  costEditSolve_ = false;
  primalPhase2Ran_ = false;
  if (loaded_ && badCostEdit(edits)) {
    state_.valid = false;
    dualFeasibleKnown_ = false;
    finish(res, Status::kUnreliable, Decline::kBadEdit);
    return res;
  }
  if (!loaded_ || !state_.valid) {
    // Costs still follow the edits (the caller's cold solve recomputes d).
    if (loaded_ && edits.hasCostEdits()) {
      Edits costsOnly;
      costsOnly.costs = edits.costs;
      costsOnly.colCost = edits.colCost;
      setBoundsRaw(costsOnly);
    }
    dualFeasibleKnown_ = false;
    finish(res, Status::kUnreliable, loaded_ ? Decline::kNoFactor : Decline::kNoModel);
    return res;
  }
  // Cost edits first: edited nonbasics are then placed by the new
  // reduced costs.  The moved reduced costs are the complete phase-2
  // candidate set when the state was dual feasible before (Optimal).
  // The last exit left no violator of fixDualInfeasibility's test and
  // nothing changed the state since (dualFeasibleKnown_): after the edits
  // below, only the cost-edit candidates can violate it (bound edits place
  // or shift their variable; a phase-1 or artificial repair is excluded at
  // the use).
  const bool entryClean = exitDualClean_ && dualFeasibleKnown_;
  exitDualClean_ = false;
  if (edits.hasCostEdits()) {
    const bool wasDualFeasible = dualFeasibleKnown_;
    if (applyCostEdits(edits) > 0) {
      costEditSolve_ = true;
      ++counters_.costEditSolves;
      pCandComplete_ = wasDualFeasible;
    }
  }
  dualFeasibleKnown_ = false;
  colRhs_.clear();
  if (edits.full) {
    for (int j = 0; j < n_; ++j)
      applyBound(j, normBound(edits.colLower[j]) / scale_[size_t(j)], normBound(edits.colUpper[j]) / scale_[size_t(j)],
                 colRhs_);
    for (int i = 0; i < m_; ++i) {
      const int v = n_ + i;
      applyBound(v, normBound(edits.rowLower[i]) / scale_[size_t(v)], normBound(edits.rowUpper[i]) / scale_[size_t(v)],
                 colRhs_);
    }
  } else {
    for (const BoundEdit& e : edits.cols) {
      if (unsigned(e.index) >= unsigned(n_)) continue;
      const int v = e.index;
      applyBound(v, normBound(e.lower) / scale_[size_t(v)], normBound(e.upper) / scale_[size_t(v)], colRhs_);
    }
    for (const BoundEdit& e : edits.rows) {
      if (unsigned(e.index) >= unsigned(m_)) continue;
      const int v = n_ + e.index;
      applyBound(v, normBound(e.lower) / scale_[size_t(v)], normBound(e.upper) / scale_[size_t(v)], colRhs_);
    }
  }
  applyColumnDelta(colRhs_);
  if (phase1Resume_) {
    // The previous solve's limit cut its phase 1 (large LP): its
    // leftover wrong signs were shifted at the exit; take every shift out
    // and repair afresh (phase 1 again for the large ones), as the
    // reference solver re-enters its dual phase 1.
    phase1Resume_ = false;
    ++counters_.phase1Resumes;
    if (!state_.shifted.empty()) removeShifts();
    state_.wrongSign.clear();
    fixDualInfeasibility(true);
  }
  // Primal phase 2 when the edited state is primal feasible and dual
  // infeasible; with primal infeasibility the dual path repairs the
  // cost-edit wrong signs (flip boxed, cost-shift the rest) and iterates.
  const bool primalMethod = request.method == Method::kPrimal || request.method == Method::kPrimalIfFeasible;
  if (request.method != Method::kDual && (costEditSolve_ || primalMethod) && artCount_ == 0 && !needPhase1_) {
    DualState& s = state_;
    size_t k = 0;
    for (size_t a = 0; a < s.infeasList.size(); ++a) {
      const int r = s.infeasList[a];
      if (s.infeasVal[size_t(r)] == 0) {
        s.inList[size_t(r)] = 0;
        continue;
      }
      s.infeasList[k++] = r;
    }
    s.infeasList.resize(k);
    if (k == 0) {
      const bool useCand = costEditSolve_ && pCandComplete_ && !primalMethod;
      const bool dualInf = useCand ? candidatesDualInfeasible() : (!dualFeasible() || unboxedWrongSign());
      if (dualInf) {
        ++counters_.primalEntries;
        if (!useCand) pCandComplete_ = false;
        counters_.extraCycles[kXWarmEntry] += cycles() - entry0_;
        coldEntry_ = false;
        const int pc = primalPhase2(request);
        // The adaptive phase-1 statistic measures shift-path cleanups only.
        primalIters0_ = counters_.primalIterations;
        if (endPrimal(pc, res)) return res;
        return iterate(request, res);
      }
    } else if (request.method == Method::kPrimal) {
      counters_.extraCycles[kXWarmEntry] += cycles() - entry0_;
      coldEntry_ = false;
      return primalFromInfeasible(request, res);
    }
  }
  if (costEditSolve_) {
    if (entryClean && rayExemptList_.empty() && !needPhase1_ && artCount_ == 0)
      fixDualInfeasibilityIn(pCand_, true);
    else
      fixDualInfeasibility(true);
  }
  // Zero-pivot path: no infeasible position, no shift to remove and no
  // pending wrong-sign dual to clean up.
  if (state_.shifted.empty() && state_.wrongSign.empty() && artCount_ == 0 && !needPhase1_) {
    DualState& s = state_;
    size_t k = 0;
    for (size_t a = 0; a < s.infeasList.size(); ++a) {
      const int r = s.infeasList[a];
      if (s.infeasVal[size_t(r)] == 0) {
        s.inList[size_t(r)] = 0;
        continue;
      }
      s.infeasList[k++] = r;
    }
    s.infeasList.resize(k);
    if (k == 0) {
      const bool verified = verifyOptimal();
      if (verified && !state_.wrongSign.empty() && cleanupWrongSign()) {
        // Fresh duals wrong-signed (within tolerance) on boxed columns with
        // objective impact: flipped, the dual loop finishes.
        return (counters_.extraCycles[kXWarmEntry] += cycles() - entry0_, coldEntry_ = false, iterate(request, res));
      }
      state_.wrongSign.clear();
      ExitScan xs;
      if (verified) exitScan(xs);
      if (verified && !xs.boxed) ++counters_.boxedScans;
      if (verified && xs.boxed && collectBoxedWrongSign() && boxedFlip())
        return (counters_.extraCycles[kXWarmEntry] += cycles() - entry0_, coldEntry_ = false, iterate(request, res));
      state_.wrongSign.clear();
      if (verified && xs.unboxed && unboxedWrongSign())
        return (counters_.extraCycles[kXWarmEntry] += cycles() - entry0_, coldEntry_ = false, iterate(request, res));
      if (verified) {
        res.zeroPivot = true;
        ++counters_.zeroPivotSolves;
        finishOptimalScanned(res, xs);
        return res;
      }
      // Fresh values contradict the incremental state: recompute from a
      // fresh factor and let the dual loop finish (6.5 drift path).
      ++verifyFailuresThisSolve_;
      if (!refactorAndRecompute(true)) {
        finish(res, Status::kUnreliable, Decline::kNoFactor);
        return res;
      }
      fixDualInfeasibility(true);
    }
  }
  return (counters_.extraCycles[kXWarmEntry] += cycles() - entry0_, coldEntry_ = false, iterate(request, res));
}

namespace {
// dst[0..bytes) = src[0..bytes) with non-temporal stores where the
// destination is 16-byte aligned (memcpy for the edges and without SSE2).
void streamCopy(void* dst, const void* src, size_t bytes) {
#if defined(__SSE2__)
  char* d = static_cast<char*>(dst);
  const char* s = static_cast<const char*>(src);
  const size_t head = (16 - (reinterpret_cast<uintptr_t>(d) & 15)) & 15;
  if (bytes < head + 64) {
    std::memcpy(d, s, bytes);
    return;
  }
  std::memcpy(d, s, head);
  d += head;
  s += head;
  bytes -= head;
  size_t k = 0;
  for (; k + 64 <= bytes; k += 64) {
    const __m128i a = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s + k));
    const __m128i b = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s + k + 16));
    const __m128i c = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s + k + 32));
    const __m128i e = _mm_loadu_si128(reinterpret_cast<const __m128i*>(s + k + 48));
    _mm_stream_si128(reinterpret_cast<__m128i*>(d + k), a);
    _mm_stream_si128(reinterpret_cast<__m128i*>(d + k + 16), b);
    _mm_stream_si128(reinterpret_cast<__m128i*>(d + k + 32), c);
    _mm_stream_si128(reinterpret_cast<__m128i*>(d + k + 48), e);
  }
  _mm_sfence();
  std::memcpy(d + k, s + k, bytes - k);
#else
  std::memcpy(dst, src, bytes);
#endif
}

// Lean copies of at least this many bytes (half a core's L2 on the bench
// box) are streamed.
constexpr size_t kStreamCopyBytes = size_t(256) << 10;
template <class T>
void streamAssign(std::vector<T>& dst, const std::vector<T>& src) {
  dst.resize(src.size());
  if (!src.empty()) streamCopy(dst.data(), src.data(), src.size() * sizeof(T));
}
void streamAssign(DoubleArray& dst, const DoubleArray& src) {
  dst.resize(src.size());
  if (src.size()) streamCopy(dst.data(), src.data(), src.size() * sizeof(double));
}
}  // namespace

void DualSimplex::checkpoint(Checkpoint& cp) {
  CycleScope scope_(counters_.extraCycles[kXCheckpoint]);
  cp.stamp = ++checkpointStamps_;
  cp.sinceFresh = itersSinceFresh_;
  cp.toleranceIndex = toleranceIndex_;
  cp.boundIdx.clear();
  cp.boundLower.clear();
  cp.boundUpper.clear();
  cp.costIdx.clear();
  cp.costValue.clear();
  cp.infeasValue.clear();
  cp.baseCostIdx.clear();
  cp.baseCostValue.clear();
  for (int32_t j : costEditList_)
    if (baseCost_[size_t(j)] != lp_.cost()[j]) {
      cp.baseCostIdx.push_back(j);
      cp.baseCostValue.push_back(baseCost_[size_t(j)]);
    }
  {
    const DualState& s = state_;
    DualState& c = cp.state;
    c.n = s.n;
    c.m = s.m;
    // Large copies use streaming stores (most snapshots of large
    // LPs are destroyed unread, and a streamed copy does not evict the
    // live state); small ones stay cached (they are often activated soon).
    if ((17 * (size_t(s.n) + size_t(s.m)) + 12 * size_t(s.m)) >= kStreamCopyBytes) {
      streamAssign(c.head, s.head);
      streamAssign(c.status, s.status);
      streamAssign(c.x, s.x);
      streamAssign(c.d, s.d);
      streamAssign(c.w, s.w);
    } else {
      c.head = s.head;
      c.status = s.status;
      c.x = s.x;
      c.d = s.d;
      c.w = s.w;
    }
    c.infeasList = s.infeasList;
    c.shifted = s.shifted;
    c.wrongSign = s.wrongSign;
    c.objective = s.objective;
    c.valid = s.valid;
    c.pos.clear();
    c.lower.resize(0);
    c.upper.resize(0);
    c.cost.resize(0);
    c.infeasVal.resize(0);
    c.inList.clear();
    for (int32_t r : s.infeasList) cp.infeasValue.push_back(s.infeasVal[size_t(r)]);
    const double* const cl = lp_.colLower();
    const double* const cu = lp_.colUpper();
    const double* const rl = lp_.rowLower();
    const double* const ru = lp_.rowUpper();
    // Columns, then rows (two loops instead of a per-variable
    // column/row select; the same differences in the same order).
    const double* const mc = lp_.cost();
    const size_t nm = size_t(n_) + size_t(m_);
    // Outstanding shifts (see addShift) are re-compared.
    for (int32_t v : s.shifted) noteBoundCost(v);
    if (diffValid_ && diffVersion_ == lp_.version() && 2 * diffDirty_.size() <= nm) {
      // The kept lists with the dirty variables re-compared (see
      // diffDirty_), merged in ascending variable order.  A long dirty
      // list (entry cost perturbations touch every perturbed column) is
      // put in order by a scan of its flags instead of a sort.
      if (64 * diffDirty_.size() <= nm) {
        std::sort(diffDirty_.begin(), diffDirty_.end());
      } else {
        const uint8_t* const fl = diffFlag_.data();
        int32_t* const out = diffDirty_.data();
        size_t k = 0, v = 0;
        for (; v + 8 <= nm; v += 8) {
          uint64_t word;
          std::memcpy(&word, fl + v, sizeof word);
          if (!word) continue;
          for (size_t u = v; u < v + 8; ++u)
            if (fl[u]) out[k++] = int32_t(u);
        }
        for (; v < nm; ++v)
          if (fl[v]) out[k++] = int32_t(v);
      }
      const int32_t* const dv = diffDirty_.data();
      const size_t nd = diffDirty_.size();
      // Runs of kept entries between dirty variables are appended whole.
      {
        const std::vector<int32_t>& idx = diffBoundIdx_;
        const size_t nk = idx.size();
        auto run = [&](size_t from, size_t to) {
          if (from == to) return;
          const std::ptrdiff_t f = std::ptrdiff_t(from), t = std::ptrdiff_t(to);
          cp.boundIdx.insert(cp.boundIdx.end(), idx.begin() + f, idx.begin() + t);
          cp.boundLower.insert(cp.boundLower.end(), diffBoundLower_.begin() + f, diffBoundLower_.begin() + t);
          cp.boundUpper.insert(cp.boundUpper.end(), diffBoundUpper_.begin() + f, diffBoundUpper_.begin() + t);
        };
        size_t a = 0;
        for (size_t q = 0; q < nd; ++q) {
          const int32_t w = dv[q];
          const size_t a0 = a;
          while (a < nk && idx[a] < w) ++a;
          run(a0, a);
          if (a < nk && idx[a] == w) ++a;
          const bool col = w < n_;
          const int k = col ? w : w - n_;
          if (std::memcmp(s.lower.data() + w, (col ? cl : rl) + k, sizeof(double)) != 0 ||
              std::memcmp(s.upper.data() + w, (col ? cu : ru) + k, sizeof(double)) != 0) {
            cp.boundIdx.push_back(w);
            cp.boundLower.push_back(s.lower[size_t(w)]);
            cp.boundUpper.push_back(s.upper[size_t(w)]);
          }
        }
        run(a, nk);
      }
      {
        const std::vector<int32_t>& idx = diffCostIdx_;
        const size_t nk = idx.size();
        auto run = [&](size_t from, size_t to) {
          if (from == to) return;
          const std::ptrdiff_t f = std::ptrdiff_t(from), t = std::ptrdiff_t(to);
          cp.costIdx.insert(cp.costIdx.end(), idx.begin() + f, idx.begin() + t);
          cp.costValue.insert(cp.costValue.end(), diffCostValue_.begin() + f, diffCostValue_.begin() + t);
        };
        size_t a = 0;
        for (size_t q = 0; q < nd; ++q) {
          const int32_t w = dv[q];
          const size_t a0 = a;
          while (a < nk && idx[a] < w) ++a;
          run(a0, a);
          if (a < nk && idx[a] == w) ++a;
          if (!sameBits(s.cost[size_t(w)], w < n_ && mc ? mc[w] : 0.0)) {
            cp.costIdx.push_back(w);
            cp.costValue.push_back(s.cost[size_t(w)]);
          }
        }
        run(a, nk);
      }
    } else {
      auto diff = [&](int from, int to, const double* lo0, const double* up0, const double* c0) {
        for (int v = from; v < to; ++v) {
          const int k = v - from;
          // Bitwise: an edit to -0 on a +0 model bound is a difference
          // too, or the restored state is not the checkpointed one bit for
          // bit.
          if (std::memcmp(s.lower.data() + v, lo0 + k, sizeof(double)) != 0 ||
              std::memcmp(s.upper.data() + v, up0 + k, sizeof(double)) != 0) {
            cp.boundIdx.push_back(v);
            cp.boundLower.push_back(s.lower[size_t(v)]);
            cp.boundUpper.push_back(s.upper[size_t(v)]);
          }
          // Bitwise: an edit back to a zero cost may land on +0 where the
          // model holds -0 (the expansion must reproduce the state exactly).
          if (!sameBits(s.cost[size_t(v)], c0 ? c0[k] : 0.0)) {
            cp.costIdx.push_back(v);
            cp.costValue.push_back(s.cost[size_t(v)]);
          }
        }
      };
      diff(0, n_, cl, cu, mc);
      diff(n_, n_ + m_, rl, ru, nullptr);
    }
    keepDiffLists(cp);
  }
  cp.mark = factor_.mark();
  cp.lp = lp_;
  cp.generation = generation_;
  cp.heldBytes = cp.bytes();
  ++counters_.checkpoints;
}

void DualSimplex::keepDiffLists(const Checkpoint& cp) {
  const size_t nm = size_t(n_) + size_t(m_);
  if (diffFlag_.size() != nm) {
    diffFlag_.assign(nm, 0);
    diffDirty_.clear();
  } else {
    clearDiffDirty();
  }
  diffBoundIdx_.assign(cp.boundIdx.begin(), cp.boundIdx.end());
  diffBoundLower_.assign(cp.boundLower.begin(), cp.boundLower.end());
  diffBoundUpper_.assign(cp.boundUpper.begin(), cp.boundUpper.end());
  diffCostIdx_.assign(cp.costIdx.begin(), cp.costIdx.end());
  diffCostValue_.assign(cp.costValue.begin(), cp.costValue.end());
  diffValid_ = true;
  diffVersion_ = lp_.version();
  // Shifts outstanding now are undone to the base cost later: those
  // variables are dirty from the start (see addShift).
  for (int32_t v : state_.shifted) noteBoundCost(v);
}

void DualSimplex::expandCheckpoint(const Checkpoint& cp, DualState& out) const {
  const DualState& c = cp.state;
  const int n = c.n, m = c.m, nm = n + m;
  out.n = n;
  out.m = m;
  out.head = c.head;
  out.status = c.status;
  out.x = c.x;
  out.d = c.d;
  out.w = c.w;
  out.infeasList = c.infeasList;
  out.shifted = c.shifted;
  out.wrongSign = c.wrongSign;
  out.objective = c.objective;
  out.valid = c.valid;
  out.pos.assign(size_t(nm), -1);
  for (int r = 0; r < m; ++r) out.pos[size_t(c.head[size_t(r)])] = r;
  out.lower.resize(size_t(nm));
  out.upper.resize(size_t(nm));
  out.cost.resize(size_t(nm));
  // The model bounds of the checkpoint's own row set.
  const LpData& L = cp.lp.numRow() == m && cp.lp.numCol() == n ? cp.lp : lp_;
  std::copy(L.colLower(), L.colLower() + n, out.lower.data());
  std::copy(L.rowLower(), L.rowLower() + m, out.lower.data() + n);
  std::copy(L.colUpper(), L.colUpper() + n, out.upper.data());
  std::copy(L.rowUpper(), L.rowUpper() + m, out.upper.data() + n);
  std::copy(L.cost(), L.cost() + n, out.cost.data());
  std::fill(out.cost.data() + n, out.cost.data() + nm, 0.0);
  for (size_t a = 0; a < cp.boundIdx.size(); ++a) {
    out.lower[size_t(cp.boundIdx[a])] = cp.boundLower[a];
    out.upper[size_t(cp.boundIdx[a])] = cp.boundUpper[a];
  }
  for (size_t a = 0; a < cp.costIdx.size(); ++a) out.cost[size_t(cp.costIdx[a])] = cp.costValue[a];
  out.infeasVal.resize(0);
  out.infeasVal.resize(size_t(m));
  out.inList.assign(size_t(m), 0);
  for (size_t a = 0; a < c.infeasList.size(); ++a) {
    const size_t r = size_t(c.infeasList[a]);
    out.inList[r] = 1;
    out.infeasVal[r] = cp.infeasValue[a];
  }
}

bool DualSimplex::activateRows(const Checkpoint& cp) {
  CycleScope scope_(counters_.extraCycles[kXActivate]);
  if (!loaded_ || cp.generation != generation_ || !cp.state.valid) return false;
  ++counters_.activations;
  expandCheckpoint(cp, expandScratch_);
  const DualState& src = expandScratch_;
  // Verification base: a restore by tag keeps the incremental
  // base.  Everything the full pass checks is a function of (x, bounds,
  // status, cost, d) per variable; the variables where the checkpoint
  // differs from the live state become dirty (rows whose dual differs:
  // dirty dual rows), so the base stays exact for everything else.  O(n+m)
  // compares against the O(nnz) full pass.  Cold restores (refactor from
  // statuses) and exchange restores keep the full pass.
  if (vBaseValid_ && cfg_.incrementalVerify) {
    const DualState& a = state_;
    const DualState& b = src;
    const int nm = n_ + m_;
    // Two passes: branch-free flags over the six arrays, then the
    // touches in ascending order, as the single fused loop made them
    // (touchVar / touchDualRow read no state).
    if (activateDiff_.size() < size_t(nm)) activateDiff_.resize(size_t(nm));
    uint8_t* const f = activateDiff_.data();
    {
      const double *const ax = a.x.data(), *const bx = b.x.data();
      const double *const al = a.lower.data(), *const bl = b.lower.data();
      const double *const au = a.upper.data(), *const bu = b.upper.data();
      const double *const ac = a.cost.data(), *const bc = b.cost.data();
      const double *const ad = a.d.data(), *const bd = b.d.data();
      const uint8_t *const as = a.status.data(), *const bs = b.status.data();
      int v = 0;
#if defined(__SSE2__)
      // Two variables per step; _mm_cmpneq_pd is C's != (true when
      // unordered), so the flags are the scalar loop's bit for bit.
      for (; v + 2 <= nm; v += 2) {
        __m128d q = _mm_cmpneq_pd(_mm_loadu_pd(ax + v), _mm_loadu_pd(bx + v));
        q = _mm_or_pd(q, _mm_cmpneq_pd(_mm_loadu_pd(al + v), _mm_loadu_pd(bl + v)));
        q = _mm_or_pd(q, _mm_cmpneq_pd(_mm_loadu_pd(au + v), _mm_loadu_pd(bu + v)));
        q = _mm_or_pd(q, _mm_cmpneq_pd(_mm_loadu_pd(ac + v), _mm_loadu_pd(bc + v)));
        q = _mm_or_pd(q, _mm_cmpneq_pd(_mm_loadu_pd(ad + v), _mm_loadu_pd(bd + v)));
        const int bits = _mm_movemask_pd(q);
        f[v] = uint8_t((bits & 1) | (as[v] != bs[v]));
        f[v + 1] = uint8_t((bits >> 1) | (as[v + 1] != bs[v + 1]));
      }
#endif
      for (; v < nm; ++v)
        f[v] = uint8_t((ax[v] != bx[v]) | (al[v] != bl[v]) | (au[v] != bu[v]) | (as[v] != bs[v]) | (ac[v] != bc[v]) |
                       (ad[v] != bd[v]));
    }
    for (int v = 0; v < nm; ++v) {
      if (!f[v]) continue;
      const size_t k = size_t(v);
      touchVar(v);
      if (v >= n_ && a.d[k] != b.d[k]) touchDualRow(v - n_);
    }
    ++counters_.activationDiffs;
  } else {
    invalidateVerifyBase();
  }
  // LP costs of the checkpoint (costs are state, like the bounds).
  if (!costEditList_.empty() || !cp.baseCostIdx.empty()) {
    for (int32_t j : costEditList_) setBaseCost(j, lp_.cost()[j]);
    for (size_t a = 0; a < cp.baseCostIdx.size(); ++a) setBaseCost(cp.baseCostIdx[a], cp.baseCostValue[a]);
    size_t k = 0;
    for (int32_t j : costEditList_) {
      if (baseCost_[size_t(j)] != lp_.cost()[j])
        costEditList_[k++] = j;
      else
        costEdited_[size_t(j)] = 0;
    }
    costEditList_.resize(k);
  }
  dualFeasibleKnown_ = false;
  exportBoundDuals_ = false;
  hasRay_ = false;
  hasPrimalRay_ = false;
  // Artificial bounds belong to the live state, which is replaced (a
  // checkpoint never holds any: finish releases them).
  for (int32_t v : artList_) artSide_[size_t(v)] = 0;
  artList_.clear();
  artCount_ = 0;
  artM_ = 0;
  needPhase1_ = false;
  const uint8_t* const ns = src.status.data();
  for (int j = 0; j < n_; ++j) {
    const bool on = varEligible(ns[j]);
    if (elig_.isEligible(j) != on) elig_.setEligible(j, on);
  }
  std::swap(state_, expandScratch_);
  // The restored bounds and costs differ from the model exactly at
  // the checkpoint's lists (when it was taken on this table).
  if (cp.lp.version() == lp_.version() && cp.state.n == n_ && cp.state.m == m_)
    keepDiffLists(cp);
  else
    dropDiffLists();
  // A restored mark whose epoch cannot serve the live rows (layoutOk()
  // false: header not rebuildable or a ghost slack nonbasic) refactors.
  if (!factor_.restore(cp.mark) || !factor_.layoutOk()) {
    ++counters_.activationRefactors;
    std::vector<BasisFactor::Replacement> repl;
    if (!factor_.refactor(state_.head.data(), nullptr, nullptr, &repl)) {
      state_.valid = false;
      return false;
    }
    ++counters_.refactors;
    itersSinceRefactor_ = 0;
    if (!repl.empty()) {
      // The checkpoint's basis no longer factors cleanly: repair and
      // recompute (the values of the repaired basis differ).
      for (const auto& rp : repl) {
        state_.pos[size_t(rp.removed)] = -1;
        state_.status[size_t(rp.removed)] = kVarFree;
        placeNonbasic(rp.removed);
        state_.pos[size_t(rp.inserted)] = rp.position;
        state_.status[size_t(rp.inserted)] = kVarBasic;
        state_.w[size_t(rp.position)] = 1.0;
        if (rp.removed < n_) elig_.setEligible(rp.removed, varEligible(state_.status[size_t(rp.removed)]));
      }
      invalidateVerifyBase();
      recomputePrimal();
      recomputeDuals();
      rebuildInfeasibility();
      fixDualInfeasibility(true);
    }
  }
  // The Harris ramp and the own refactor trigger count the updates on top
  // of the restored factor (they were left at the
  // pre-activate solve's count).
  itersSinceRefactor_ = factor_.numUpdates();
  // An epoch past the update cap (extendPastCap) had fresh values at
  // least every 64 of its iterations, so the checkpoint's own count stands
  // in for its updates; counting all of them made every solve after such
  // an activation recompute x and d and run the full verification.
  const int stale =
      itersSinceRefactor_ > tol_.maxUpdates ? std::min(itersSinceRefactor_, cp.sinceFresh) : itersSinceRefactor_;
  itersSinceFresh_ = std::max(itersSinceFresh_, stale);
  lastObjective_ = kLpInf;
  // The checkpoint's infeasibility set is the one of the tolerance it was
  // taken under.
  if (cp.toleranceIndex != toleranceIndex_) primalToleranceMoved();
  return true;
}

bool DualSimplex::checkEligible() const {
  if (!loaded_ || !elig_.check(lp_)) return false;
  for (int j = 0; j < n_; ++j)
    if (elig_.isEligible(j) != varEligible(state_.status[size_t(j)])) return false;
  return true;
}

// ---------------------------------------------------------------------------
// Iteration.

void DualSimplex::gatherPositionArrays() {
  flushPositionX();
  const DualState& s = state_;
  const size_t m = size_t(m_);
  if (posX_.size() != m) {
    posX_.resize(m);
    posLower_.resize(m);
    posUpper_.resize(m);
    posTolP_.resize(m);
    posCost_.resize(m);
  }
  const int32_t* const head = s.head.data();
  for (size_t r = 0; r < m; ++r) {
    const size_t v = size_t(head[r]);
    posX_[r] = s.x[v];
    posLower_[r] = s.lower[v];
    posUpper_[r] = s.upper[v];
    posTolP_[r] = tolP_[v];
    posCost_[r] = s.cost[v];
  }
  posValid_ = true;
  ++counters_.positionGathers;
}

bool DualSimplex::tieStepPinned(double sign, double harrisF, double cand) const {
  // The ratio test's tMax is the minimum relaxed ratio over the
  // candidates (RatioTest::run).  Among the candidates the tie ladder
  // leaves alone (free columns, columns already shifted, reduced costs
  // beyond tolD), one with a relaxed ratio <= 0 and an infinite range
  // (no bound flip can pass it) keeps tMax <= 0 and so the step at zero,
  // whatever the ladder shifts.
  const DualState& s = state_;
  const double* const av = alphaRow_.values();
  const int32_t* const ai = alphaRow_.index();
  for (int a = 0, c = alphaRow_.count(); a < c; ++a) {
    const int j = ai[a];
    const uint8_t st = s.status[size_t(j)];
    const double ahat = sign * av[j];
    const double dj = s.d[size_t(j)];
    if (st == kVarFree) {
      if (std::fabs(ahat) <= cand) continue;
      if (dj / ahat <= 0) return true;
      continue;
    }
    double sgn;
    if (st == kVarLower && ahat > cand)
      sgn = 1;
    else if (st == kVarUpper && ahat < -cand)
      sgn = -1;
    else
      continue;
    const double tolDj = tolD_[size_t(j)];
    const bool shiftable = std::fabs(dj) <= tolDj && s.cost[size_t(j)] == baseCost_[size_t(j)];
    if (shiftable) continue;
    // A boxed candidate may be flipped past (BFRT): it pins nothing.
    if (s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf) continue;
    if ((dj + sgn * harrisF * tolDj) / ahat <= 0) return true;
  }
  return false;
}

int DualSimplex::selectLeavingRow() {
  DualState& s = state_;
  int best = -1;
  double bestScore = 0;
  size_t k = 0;
  for (size_t a = 0; a < s.infeasList.size(); ++a) {
    const int r = s.infeasList[a];
    const double iv = s.infeasVal[size_t(r)];
    if (iv == 0) {
      s.inList[size_t(r)] = 0;
      continue;
    }
    s.infeasList[k++] = r;
    if (rejected_[size_t(r)]) continue;
    const double score = iv / s.w[size_t(r)];
    if (score > bestScore || (score == bestScore && r < best)) {
      bestScore = score;
      best = r;
    }
  }
  s.infeasList.resize(k);
  return best;
}

bool DualSimplex::priceRows(const IndexedVector& rho) {
  // The per-solve PRICE passes (entry perturbation, shift removal)
  // price rho = B^-T dc_B over every eligible column.  price() goes
  // row-wise only below 10% of m nonzeros; here the rows are weighted by
  // their eligible lengths (a fairly dense rho may hold few entries of A).
  // Row-wise when they hold at most
  // rowwiseDualFraction of nnz(A); same values up to summation order.
  if (!(rowwiseFraction() > 0)) return false;
  const int32_t* const rs = elig_.rowStart();
  const int32_t* const re = elig_.eligEnd();
  const double* const rv = rho.values();
  const int64_t limit = int64_t(rowwiseFraction() * double(lp_.numNz()));
  int64_t work = 0;
  rowList_.clear();
  if (rho.indexed()) {
    const int32_t* const ri = rho.index();
    for (int a = 0, c = rho.count(); a < c && work <= limit; ++a)
      if (rv[ri[a]] != 0) {
        rowList_.push_back(ri[a]);
        work += re[ri[a]] - rs[ri[a]];
      }
  } else {
    for (int i = 0; i < m_ && work <= limit; ++i)
      if (rv[i] != 0) {
        rowList_.push_back(i);
        work += re[i] - rs[i];
      }
  }
  if (work > limit) return false;
  factor_.noteIterationWork(work + int64_t(rowList_.size()));
  const DualState& s = state_;
  const int32_t* const col = elig_.colOf();
  const double* const val = elig_.value();
  alphaRow_.clear();
  alphaRow_.dropIndex();
  double* const av = alphaRow_.values();
  for (int32_t i : rowList_) {
    const double r = rv[i];
    for (int32_t k = rs[i], end = re[i]; k < end; ++k) av[col[k]] += r * val[k];
  }
  for (int32_t i : rowList_)
    if (s.status[size_t(n_ + i)] != kVarBasic) av[n_ + i] = -rv[i];
  alphaRow_.pack(tol_.drop);
  return true;
}

void DualSimplex::price(const IndexedVector& rho) {
  const DualState& s = state_;
  alphaRow_.clear();
  const double* const rv = rho.values();
  const int32_t* const ri = rho.index();
  const int rc = rho.count();
  if (double(rc) < 0.10 * m_) {
    const int32_t* const rs = elig_.rowStart();
    const int32_t* const re = elig_.eligEnd();
    const int32_t* const col = elig_.colOf();
    const double* const val = elig_.value();
    // Index maintenance only while the result can stay below the indexed
    // fill (bound: the eligible row lengths); else raw accumulation and the
    // final pack rebuilds the index (same sums, same order).
    int64_t bound = 0;
    const int64_t limit = int64_t(tol_.indexedFill * double(alphaRow_.dim()));
    for (int a = 0; a < rc && bound <= limit; ++a) bound += re[ri[a]] - rs[ri[a]];
    factor_.noteIterationWork(bound + rc);
    if (bound <= limit) {
      for (int a = 0; a < rc; ++a) {
        const int i = ri[a];
        const double r = rv[i];
        for (int32_t k = rs[i], end = re[i]; k < end; ++k) alphaRow_.add(col[k], r * val[k]);
      }
    } else {
      alphaRow_.dropIndex();
      double* const av = alphaRow_.values();
      for (int a = 0; a < rc; ++a) {
        const int i = ri[a];
        const double r = rv[i];
        for (int32_t k = rs[i], end = re[i]; k < end; ++k) av[col[k]] += r * val[k];
      }
    }
  } else if (++counters_.priceColumnPasses,
             cfg_.priceAscendingRows && lp_.rowSortedColumns() && priceRowsCheaper(rho)) {
    // The column-wise PRICE below, computed row-wise over the eligible
    // row lists with the rows of rho visited in ascending order: each
    // alphaRow_j is the same sum in the same order (rows ascending, zero
    // rho skipped), the same drop and the same ascending index (dense pack),
    // i.e. bitwise the column-wise result, at the cost of the rho rows
    // instead of every eligible column.  Taken when that is cheaper (a
    // moderately dense rho with short rows).  Work
    // is charged as the column-wise pass (unchanged refactor and tick
    // accounting).
    ++counters_.priceRowsAscending;
    factor_.noteIterationWork(int64_t(lp_.colStart()[n_]) + m_);
    const int32_t* const rs = elig_.rowStart();
    const int32_t* const re = elig_.eligEnd();
    const int32_t* const col = elig_.colOf();
    const double* const val = elig_.value();
    alphaRow_.dropIndex();
    double* const av = alphaRow_.values();
    // The eligible lists may still hold a column fixed by a bound edit
    // (status kVarFixed; the column pass skips it): filter by status.
    const uint8_t* const stv = s.status.data();
    const uint8_t* const st = stv + n_;
    for (int i = 0; i < m_; ++i) {
      const double r = rv[i];
      if (r == 0) continue;
      for (int32_t k = rs[i], end = re[i]; k < end; ++k) {
        const int j = col[k];
        if (stv[j] != kVarFixed) av[j] += r * val[k];
      }
      if (st[i] != kVarBasic) av[n_ + i] = -r;
    }
    alphaRow_.pack(tol_.drop);
    return;
  } else {
    // Column-wise PRICE with the drop and the ascending index of pack()
    // fused in (one sweep instead of two; same values, same index
    // order: structurals ascending, then logicals ascending).
    const int32_t* const cs = lp_.colStart();
    const int32_t* const rix = lp_.rowIndex();
    const double* const cv = lp_.colValue();
    double* const av = alphaRow_.values();
    int32_t* const out = alphaRow_.index();
    const double drop = tol_.drop;
    int cnt = 0;
    factor_.noteIterationWork(int64_t(cs[n_]) + m_);
    for (int j = 0; j < n_; ++j) {
      if (!varEligible(s.status[size_t(j)])) continue;
      double sum = 0;
      for (int32_t e = cs[j]; e < cs[j + 1]; ++e) sum += rv[rix[e]] * cv[e];
      if (!(std::fabs(sum) < drop)) {
        av[j] = sum;
        out[cnt++] = j;
      }
    }
    const uint8_t* const st = s.status.data() + n_;
    for (int i = 0; i < m_; ++i) {
      const double r = rv[i];
      if (r == 0 || st[i] == kVarBasic || std::fabs(r) < drop) continue;
      av[n_ + i] = -r;
      out[cnt++] = n_ + i;
    }
    alphaRow_.adoptIndex(cnt);
    return;
  }
  for (int a = 0; a < rc; ++a) {
    const int i = ri[a];
    if (s.status[size_t(n_ + i)] != kVarBasic) alphaRow_.set(n_ + i, -rv[i]);
  }
  alphaRow_.pack(tol_.drop);
}

bool DualSimplex::priceRowsCheaper(const IndexedVector& rho) const {
  // Row pass: the eligible lengths of the rho rows plus the O(m) scan and
  // the O(n + m) dense pack; column pass: every column (eligible ones are
  // summed; the rest cost the status test) plus the O(m) logical loop.
  const int32_t* const rs = elig_.rowStart();
  const int32_t* const re = elig_.eligEnd();
  const int64_t colWork = int64_t(lp_.colStart()[n_]) + n_ + m_;
  int64_t rowWork = int64_t(m_) + (n_ + m_) / 2;
  const double* const rv = rho.values();
  if (rho.indexed()) {
    const int32_t* const ri = rho.index();
    for (int a = 0, c = rho.count(); a < c && rowWork < colWork; ++a) rowWork += re[ri[a]] - rs[ri[a]];
  } else {
    for (int i = 0; i < m_ && rowWork < colWork; ++i)
      if (rv[i] != 0) rowWork += re[i] - rs[i];
  }
  return double(rowWork) < cfg_.priceRowsShare * double(colWork);
}

void DualSimplex::refineRowSolution(double* y, const double* target, int steps) {
  // Iterative refinement of y^T B = target^T (positions): the residual on
  // the basic columns is computed in long double and solved back through
  // the current factor.  The residual is tiny and the solve kernels drop
  // entries below an absolute tolerance, so it is scaled up by a power of
  // two (exact) and the correction scaled back.
  const DualState& s = state_;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  std::vector<double>& res = refineScratch_;
  for (int step = 0; step < steps; ++step) {
    double resMax = 0;
    for (int q = 0; q < m_; ++q) {
      const int v = s.head[size_t(q)];
      long double z = 0;
      if (v < n_) {
        for (int32_t e = cs[v]; e < cs[v + 1]; ++e) z += static_cast<long double>(y[ri[e]]) * cv[e];
      } else {
        z = -y[v - n_];
      }
      z -= target[q];
      res[size_t(q)] = double(z);
      resMax = std::max(resMax, std::fabs(res[size_t(q)]));
    }
    if (!(resMax > 0) || !std::isfinite(resMax)) return;
    int ex = 0;
    std::frexp(resMax, &ex);
    rowRhs_.clear();
    for (int q = 0; q < m_; ++q)
      if (res[size_t(q)] != 0) rowRhs_.set(q, std::ldexp(res[size_t(q)], -ex));
    factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
    rowRhs_.clear();
    const double* const dv = rho_.values();
    for (int i = 0; i < m_; ++i)
      if (dv[i] != 0) y[i] -= std::ldexp(dv[i], ex);
    rho_.clear();
  }
}

bool DualSimplex::lagrangianBound(double& bound) {
  // y from the ORIGINAL basic costs first: a basic column carrying a
  // cost shift or perturbation gets d~_j = -shift there, and on a column
  // with an infinite side that alone voided every claim (OR: a perturbed
  // basic lambda, cutoff never proven, nodes solved to optimality instead).
  // The shifted-cost y (the dual simplex's own) is the fallback; any y is
  // valid, so the larger finite bound is kept.
  bool shiftedBasic = false;
  for (int r = 0; r < m_ && !shiftedBasic; ++r) {
    const int32_t v = state_.head[size_t(r)];
    shiftedBasic = state_.cost[size_t(v)] != baseCost_[size_t(v)];
  }
  double b0 = -kLpInf;
  const bool c0 = lagrangianBoundFrom(true, b0);
  if (!shiftedBasic) {
    bound = b0;
    return c0;
  }
  if (c0 && b0 > lagrangianTarget_) {
    bound = b0;
    return true;
  }
  // The y0 vectors are kept so that returning b0 after the y' pass
  // needs no third pass: the exported duals (boundY_/boundD_) must be those
  // of the returned bound.
  if (c0) {
    std::copy(boundY_.begin(), boundY_.end(), boundY0_.begin());
    std::copy(boundD_.begin(), boundD_.end(), boundD0_.begin());
  }
  double b1 = -kLpInf;
  const bool c1 = lagrangianBoundFrom(false, b1);
  if (c1 && (!c0 || b1 >= b0)) {
    bound = b1;
    return true;
  }
  if (!c0) {
    bound = -kLpInf;
    return false;
  }
  boundY_.swap(boundY0_);
  boundD_.swap(boundD0_);
  bound = b0;
  return true;
}

bool DualSimplex::lagrangianBoundFrom(bool baseCosts, double& bound) {
  flushPositionX();
  // One consistent set of values: y is solved fresh from
  // the current (possibly shifted) basic costs and refined; rows with a
  // basic logical take their exact value y_i = -cost_{n+i} (a choice of
  // y, so still one vector); then d~_j = c_j - y^T a_j is computed from
  // that y with the ORIGINAL costs for EVERY structural, basics included,
  // and L(y) from those d~ and y only.  Any y gives a valid bound; the
  // only tolerance is that an infinite-side d~_j indistinguishable from
  // zero, |d~_j| <= tau_j = 2 (nnz_j + 2) 2^-53 (|c_j| + sum |y_i a_ij|),
  // is ignored.  The rounding of the sum is subtracted from L.
  // relaxedBound (default): L is the bound of the LP with every bound
  // relaxed by tolP, L - tolP (sum |d~_j| + sum |y_i|): never above the
  // optimum of a tolerance-feasible LP (an LP infeasible only within tolP
  // would otherwise get an arbitrarily large L through huge y_i).
  const DualState& s = state_;
  ++counters_.cutoffPasses;
  double* const y = boundY_.data();
  rowRhs_.clear();
  const double* const yc = baseCosts ? baseCost_.data() : s.cost.data();
  for (int r = 0; r < m_; ++r) {
    const double c = yc[size_t(s.head[size_t(r)])];
    if (c != 0) rowRhs_.set(r, c);
  }
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  rowRhs_.clear();
  {
    const double* const yv = rho_.values();
    for (int i = 0; i < m_; ++i) y[i] = yv[i];
  }
  rho_.clear();
  if (cfg_.boundRefineSteps > 0 && lagrangianTarget_ < kLpInf) {
    // a cutoff check first takes L(y) of the unrefined y (any y is a
    // valid multiplier vector).  Refinement only decided the outcome where
    // that y has no finite bound (an infinite-side d~_j above its rounding
    // threshold); a finite unrefined bound gives the refined one's claim
    // or failure, so it is returned as it is.  Refinement then starts from the same BTRAN y.
    std::copy(y, y + m_, boundYRaw_.begin());
    if (lagrangianBoundOfY(yc, true, bound)) return true;
    ++counters_.cutoffRefines;
    std::copy(boundYRaw_.begin(), boundYRaw_.end(), y);
  }
  if (cfg_.boundRefineSteps > 0) {
    double* const target = yScratch_.data();
    for (int q = 0; q < m_; ++q) target[q] = yc[size_t(s.head[size_t(q)])];
    refineRowSolution(y, target, cfg_.boundRefineSteps);
  }
  return lagrangianBoundOfY(yc, false, bound);
}

bool DualSimplex::lagrangianBoundOfY(const double* yc, bool stopAtNoClaim, double& bound) {
  const DualState& s = state_;
  double* const y = boundY_.data();
  for (int i = 0; i < m_; ++i)
    if (s.status[size_t(n_ + i)] == kVarBasic) y[i] = -yc[size_t(n_ + i)];
  {
    // A different y is still a valid multiplier vector: BTRAN
    // noise on the entries that should vanish (y_i ~ 1e-18 against O(1)
    // entries, on rows whose demanded side is infinite) voids claims after
    // cold restores.  Entries below boundDropRel * max |y| are
    // set to 0, and so is any entry pointing at an infinite side of its
    // row (its term would be -inf); d~ is computed from this y below.
    double ymax = 0;
    for (int i = 0; i < m_; ++i) ymax = std::max(ymax, std::fabs(y[i]));
    const double drop = cfg_.boundDropRel * ymax;
    for (int i = 0; i < m_; ++i) {
      const double yi = y[i];
      if (yi == 0) continue;
      if (std::fabs(yi) <= drop || std::isinf(yi > 0 ? trueLower(n_ + i) : trueUpper(n_ + i))) y[i] = 0;
    }
  }
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  constexpr double kU = 1.1102230246251565e-16;  // 2^-53
  // Products d~ * bound are scale-invariant (powers of two cancel), so the
  // scaled data give the original-unit sum exactly up to rounding.
  CompSum L;
  L.add(lp_.offset());
  double err = 0;
  bool claim = true;
  // Sparse y (after the clean-up above) -> row-wise sums.
  long double* const dlRow = dlRowScratch_.data();
  double* const magRow = magRowScratch_.data();
  const bool rowwise = rowwiseReducedCosts(lp_, y, nullptr, baseCost_.data(), rowwiseFraction(), dlRow, magRow);
  ++(rowwise ? counters_.rowwiseDualPasses : counters_.columnwiseDualPasses);
  for (int j = 0; j < n_; ++j) {
    long double dl = baseCost_[size_t(j)];
    double mag = std::fabs(baseCost_[size_t(j)]);
    if (rowwise) {
      dl = dlRow[j];
      mag = magRow[j];
    } else {
      for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
        const double yv = y[ri[e]];
        if (yv == 0) continue;
        dl -= static_cast<long double>(yv) * cv[e];
        mag += std::fabs(yv * cv[e]);
      }
    }
    const double dj = double(dl);
    boundD_[size_t(j)] = dj;
    if (dj == 0 || !claim) continue;
    const double tau = 2.0 * double(cs[j + 1] - cs[j] + 2) * kU * mag;
    // True bounds: an artificial side (dual phase 1) reads as infinite.
    const double b = dj > 0 ? trueLower(j) : trueUpper(j);
    if (std::isinf(b)) {
      if (std::fabs(dj) > tau) {
        claim = false;
        if (stopAtNoClaim) break;
      }
      continue;
    }
    L.add(dj * b);
    err += (tau + 2 * kU * std::fabs(dj)) * std::fabs(b);
    if (cfg_.relaxedBound) err += std::fabs(dj) * tolP_[size_t(j)];
  }
  for (int i = 0; i < m_ && claim; ++i) {
    const double yi = y[i];
    if (yi == 0) continue;
    const double b = yi > 0 ? trueLower(n_ + i) : trueUpper(n_ + i);
    if (std::isinf(b)) {
      claim = false;
      break;
    }
    L.add(yi * b);
    err += 2 * kU * std::fabs(yi * b);
    if (cfg_.relaxedBound) err += std::fabs(yi) * tolP_[size_t(n_ + i)];
  }
  // The rounding of the compensated sum's value itself
  // (at most u |L|) and of the subtraction below are charged too.
  const double Lv = L.value();
  bound = claim ? Lv - (err + 2 * kU * std::fabs(Lv)) : -kLpInf;
  return claim;
}

double DualSimplex::cutoffScreen() {
  flushPositionX();
  // L(y0) with y0 from the original basic costs: sum_j d~0_j x_j = c^T x
  // for every x with A x = s and d~0 = 0 on the basics, so L(y0) = c^T x
  // (original costs, current point) less the wrong-sign charges of d~0 and
  // the relaxed-bound charge.  The screen is c^T x: an upper estimate of
  // the y0 bound without a matrix pass (the shifted incremental objective
  // c~^T x would include the perturbation).
  // O(number of nonzero original costs).
  if (costNzDirty_) {
    costNz_.clear();
    for (int v = 0, nm = n_ + m_; v < nm; ++v)
      if (baseCost_[size_t(v)] != 0) costNz_.push_back(v);
    costNzDirty_ = false;
  }
  const double* const x = state_.x.data();
  const double* const c0 = baseCost_.data();
  double L = lp_.offset();
  for (int32_t v : costNz_) L += c0[v] * x[v];
  return L;
}

bool DualSimplex::cutoffTrigger(double cutoff, bool atShiftRemoval) {
  // Screen when the shifted objective is above the cutoff (every
  // iteration); full check only when the screen clears the cutoff; a failed full check
  // backs the next one off geometrically (1, 2, 4, ... cutoffBackoffCap).
  if (atShiftRemoval ? solveIterations_ == lastCutoffCheck_ : solveIterations_ < nextCutoffAt_) return false;
  bool full;
  double est = -kLpInf;
  {
    PassScope p_(counters_, kPassCutoffScreen);
    ++counters_.cutoffScreens;
    est = cutoffScreen();
    full = est > cutoff + cfg_.cutoffScreenMargin * (1 + std::fabs(cutoff));
  }
  if (!full) {
    ++counters_.cutoffScreenSkips;
    nextCutoffAt_ = solveIterations_ + 1;
    return false;
  }
  lastCutoffCheck_ = solveIterations_;
  // The estimate costs O(n + m); it runs only where the last full check's
  // charges (screen less bound) were of the size of the screen's margin.
  if (est == -kLpInf || !(est - cutoff < 2 * proofCharge_) || !cutoffPredictedBelow(est, cutoff)) {
    const bool claimed = cutoffProven(cutoff);
    if (est != -kLpInf && lastCheckBound_ > -kLpInf) proofCharge_ = std::max(0.0, est - lastCheckBound_);
    if (claimed) return true;
  }
  nextCutoffAt_ = solveIterations_ + cutoffBackoff_;
  cutoffBackoff_ = std::min(2 * cutoffBackoff_, cfg_.cutoffBackoffCap);
  return false;
}

void DualSimplex::debugGap(FILE* out) {
  const DualState& s = state_;
  double L = -kLpInf, Lx = -kLpInf;
  const bool keepRelaxed = cfg_.relaxedBound;
  cfg_.relaxedBound = false;
  lagrangianBoundFrom(true, Lx);
  cfg_.relaxedBound = keepRelaxed;
  std::fprintf(out, "gap: unrelaxed L0=%.12g\n", Lx);
  const bool ok = lagrangianBoundFrom(true, L);
  double ctx = lp_.offset();
  for (int v = 0; v < n_ + m_; ++v) ctx += baseCost_[size_t(v)] * s.x[size_t(v)];
  std::fprintf(out, "gap: ctx=%.12g L0=%.12g ok=%d obj=%.12g shifted=%zu valid=%d\n", ctx, L, int(ok),
               lp_.offset() + s.objective, s.shifted.size(), int(s.valid));
  std::vector<std::pair<double, int>> top;
  for (int v = 0; v < n_ + m_; ++v) {
    const uint8_t st = s.status[size_t(v)];
    const double dt = v < n_ ? boundD_[size_t(v)] : boundY_[size_t(v - n_)];
    const double lo = s.lower[size_t(v)], up = s.upper[size_t(v)], x = s.x[size_t(v)];
    double charge = 0;
    if (st == kVarBasic) {
      charge = std::fabs(dt) * std::max(std::fabs(x - lo), std::fabs(up - x));
      if (std::isinf(charge)) charge = std::fabs(dt) * 1e30;
    } else if (dt != 0) {
      const double b = dt > 0 ? lo : up;
      charge = std::isinf(b) ? 1e30 * std::fabs(dt) : dt * (x - b);
    }
    double pinf = 0;
    if (x < lo) pinf = lo - x;
    if (x > up) pinf = x - up;
    if (charge > 1e-6 || pinf > 0) top.push_back({std::max(charge, pinf), v});
  }
  std::sort(top.begin(), top.end(),
            [](const std::pair<double, int>& a, const std::pair<double, int>& b) { return a.first > b.first; });
  for (size_t k = 0; k < top.size() && k < 15; ++k) {
    const int v = top[k].second;
    const double dt = v < n_ ? boundD_[size_t(v)] : boundY_[size_t(v - n_)];
    std::fprintf(out,
                 "  v=%d%s st=%d x=%.9g lo=%.9g up=%.9g d~=%.3e dmaint=%.3e tolD=%.2e tolP=%.2e cost=%.4g base=%.4g "
                 "scale=%.3g score=%.3e\n",
                 v, v < n_ ? "" : "(row)", int(s.status[size_t(v)]), s.x[size_t(v)], s.lower[size_t(v)],
                 s.upper[size_t(v)], dt, s.d[size_t(v)], tolD_[size_t(v)], tolP_[size_t(v)], s.cost[size_t(v)],
                 baseCost_[size_t(v)], scale_[size_t(v)], top[k].first);
  }
}

bool DualSimplex::cutoffPredictedBelow(double screen, double cutoff) {
  // L(y) = c^T x - sum_v d~_v (x_v - b_v) - tolP sum_v |d~_v| (+ the
  // rounding charge) with b_v the side the sign of d~_v selects.  With the
  // maintained reduced costs less the cost edits standing in for d~ on the
  // nonbasic variables (d~ = 0 on the basics), the wrong-sign and the
  // relaxed-bound charges are estimated in O(n + m) without a BTRAN or a
  // matrix pass.  The relaxed-bound charge is what usually fails the
  // proofs.  Below
  // only when the estimate clears the cutoff by a margin of its own size
  // and the wrong-sign part is small next to the relaxed-bound part (where
  // the basic cost edits make y differ from the maintained duals, the
  // wrong-sign estimate is the unreliable part).
  const DualState& s = state_;
  const int nm = n_ + m_;
  double ws = 0, rel = 0;
  for (int v = 0; v < nm; ++v) {
    if (s.status[size_t(v)] == kVarBasic) continue;
    const double dt = s.d[size_t(v)] - (s.cost[size_t(v)] - baseCost_[size_t(v)]);
    if (dt == 0) continue;
    const double b = dt > 0 ? trueLower(v) : trueUpper(v);
    // An infinite side voids the claim or is ignored (|d~| within the
    // rounding threshold): either way no charge that could make the
    // estimate fall below a bound the full check would prove.
    if (std::isinf(b)) continue;
    ws += dt * (s.x[size_t(v)] - b);
    rel += std::fabs(dt) * tolP_[size_t(v)];
  }
  const double fuzz = kCutoffPredictFuzz * (rel + std::fabs(ws));
  if (!(std::fabs(ws) <= kCutoffPredictFuzz * rel) || !(screen - ws - rel + fuzz < cutoff)) return false;
  ++counters_.cutoffPredicted;
  return true;
}

bool DualSimplex::cutoffProven(double cutoff) {
  flushPositionX();
  CycleScope scope_(counters_.extraCycles[kXCutoffProven]);
  ++counters_.cutoffChecks;
  double L;
  lagrangianTarget_ = cutoff;
  const bool ok = lagrangianBound(L);
  lagrangianTarget_ = kLpInf;
  lastCheckBound_ = ok ? L : -kLpInf;
  if (!ok) {
    ++counters_.cutoffNoClaim;
    return false;
  }
  lastDualBound_ = L;
  if (L <= cutoff)
    ++counters_.cutoffBelow;
  else
    ++counters_.cutoffClaims;
  return L > cutoff;
}

DualSimplex::Farkas DualSimplex::farkasTest(int r, double sign) {
  flushPositionX();
  CycleScope scope_(counters_.extraCycles[kXFarkasProven]);
  ++counters_.infeasibleChecks;
  hasRay_ = false;
  hasPrimalRay_ = false;
  const DualState& s = state_;
  const double* const y = rho_.values();
  const int p = s.head[size_t(r)];
  std::vector<double>& yb = rayDense_;
  for (int i = 0; i < m_; ++i) yb[size_t(i)] = sign * y[i];
  rho_.clear();

  if (cfg_.farkasRefineSteps > 0) {
    // Refinement towards ybar^T B = sign e_r^T reduces BTRAN noise on
    // basic columns with an infinite side to rounding level.
    double* const target = yScratch_.data();
    for (int q = 0; q < m_; ++q) target[q] = q == r ? sign : 0.0;
    refineRowSolution(yb.data(), target, cfg_.farkasRefineSteps);
  }
  // The standalone step keeps the fixed vector for the tolerance test
  // (toleranceCandidate), which checks it again after the exact rules.
  if (lastResort_ && cfg_.toleranceClaim) tolRayY_.assign(yb.begin(), yb.end());
  return farkasCheck(p, sign, nullptr);
}

// A structural j with an infinite side whose z_j = ybar^T a_j is beyond
// the rounding bound voids the ray (farkasCheck).  When z_j is the
// residue of a cancellation between rows (BTRAN error of ybar on a
// nonbasic column the ratio test passed over), moving one multiplier of
// a row through j cancels it: ybar_i -= z_j / a_ij.  The result is just
// another multiplier vector, which farkasCheck then evaluates and certifies
// exactly as any other, so the repair cannot make an unsound claim; it
// only gives the check a vector without the residue.  The row is chosen
// among j's rows whose logical then pairs with a finite row bound,
// preferring rows whose other columns the change leaves off their infinite
// sides (any such column would void the new vector), then rows already in
// the ray, then the largest |a_ij| (the smallest change).  false: no such
// row.
bool DualSimplex::farkasRepairColumn(int j, double zj) {
  constexpr double kRepairU = 1.1102230246251565e-16;  // 2^-53
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  const int32_t* const rs = lp_.rowStart();
  const int32_t* const ci = lp_.colIndex();
  const double* const rv = lp_.rowValue();
  std::vector<double>& yb = rayDense_;
  int best = -1;
  double bestA = 0, bestY = 0;
  int bestScore = 0;
  for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
    const int i = ri[e];
    const double a = cv[e];
    if (a == 0) continue;
    const double yi = yb[size_t(i)] - zj / a;
    const int v = n_ + i;
    if (yi != 0 && std::isinf(-yi > 0 ? trueUpper(v) : trueLower(v))) continue;
    // Columns of row i that the change ybar_i += delta leaves on an
    // infinite side beyond their rounding bound (z_k + delta a_ik, z_k
    // evaluated as in farkasCheck): each would void the new vector.
    const double delta = yi - yb[size_t(i)];
    int unbounded = 0;
    for (int32_t f = rs[i]; f < rs[i + 1]; ++f) {
      const int k = ci[f];
      if (k == j || (trueLower(k) > -kLpInf && trueUpper(k) < kLpInf)) continue;
      long double z = static_cast<long double>(delta) * rv[f];
      double zabs = std::fabs(delta * rv[f]);
      for (int32_t e = cs[k]; e < cs[k + 1]; ++e) {
        const double yv = yb[size_t(ri[e])];
        if (yv == 0) continue;
        z += static_cast<long double>(yv) * cv[e];
        zabs += std::fabs(yv * cv[e]);
      }
      const double zd = double(z);
      const double tau = 2.0 * double(cs[k + 1] - cs[k] + 2) * kRepairU * zabs;
      if (std::fabs(zd) > tau && std::isinf(zd > 0 ? trueUpper(k) : trueLower(k))) ++unbounded;
    }
    const int score = 2 * unbounded + (yb[size_t(i)] == 0 ? 1 : 0);
    if (best < 0 || score < bestScore || (score == bestScore && std::fabs(a) > std::fabs(bestA))) {
      best = i;
      bestA = a;
      bestY = yi;
      bestScore = score;
    }
  }
  if (best < 0) return false;
  if (yb[size_t(best)] == 0) rayIndex_.push_back(best);
  yb[size_t(best)] = bestY;
  ++counters_.farkasRepairs;
  return true;
}

int DualSimplex::farkasExactSign(int j) {
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  const std::vector<double>& yb = rayDense_;
  ExactSum& sum = farkasExactSum_;
  sum.clear();
  for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
    const double yv = yb[size_t(ri[e])];
    if (yv != 0) sum.addProduct(yv, cv[e]);
  }
  return sum.sign();
}

DualSimplex::Farkas DualSimplex::farkasCheck(int p, double sign, const int8_t* keepPos, bool relativeDrop) {
  const DualState& s = state_;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  // The multiplier vector ybar (scaled rows) is fixed FIRST; every quantity
  // of the check is then computed from it, and exactly this vector is
  // exported.  Choosing which entries to keep is a
  // heuristic; soundness only needs the check below to be honest about the
  // vector it certifies:
  //  - rows with a basic logical (other than the leaving one and those
  //    keepPos marks) are 0 in exact arithmetic (z_{n+i} = -ybar_i must
  //    vanish): set to 0;
  //  - nonbasic logical entries the ratio test rejected as candidates
  //    (|ahat| <= candidate tolerance) that point at an infinite side are
  //    set to 0 (they cannot be certified either way);
  //  - with relativeDrop, the other nonbasic logical entries below
  //    farkasDropRel * max|ybar| are set to 0 as well.  This drop only
  //    conditions the vector; the check does not need it.  It moves z_j =
  //    ybar^T a_j off zero on the basic columns of the dropped rows, by
  //    the dropped multiplier times a_ij; on a basic column with an
  //    infinite side that residue can exceed tau_j (below) many times and
  //    void the vector or, in the tolerance test, enter the unbounded mass
  //    (toleranceCandidate then tests the vector without the drop).
  rayIndex_.clear();
  rayValue_.clear();
  std::vector<double>& yb = rayDense_;
  double ymax = 0;
  for (int i = 0; i < m_; ++i) ymax = std::max(ymax, std::fabs(yb[size_t(i)]));
  const double yDrop = relativeDrop ? cfg_.farkasDropRel * ymax : 0.0;
  farkasRelativeDrops_ = false;
  farkasMassVars_.clear();
  for (int i = 0; i < m_; ++i) {
    const int v = n_ + i;
    const double yv = yb[size_t(i)];
    if (yv == 0) continue;
    bool keep = true;
    if (v != p) {
      const uint8_t st = s.status[size_t(v)];
      if (st == kVarBasic) {
        keep = keepPos && keepPos[size_t(s.pos[size_t(v)])] != 0;
      } else {
        const double z = -yv;
        const double b = z > 0 ? trueUpper(v) : trueLower(v);
        if (std::isinf(b) && (farkasTolerant_ || std::fabs(yv) <= tol_.candidate)) {
          keep = false;
          if (farkasTolerant_) farkasMassVars_.push_back(v);
        } else if (std::fabs(yv) <= yDrop) {
          keep = false;
          if (!std::isinf(b)) farkasRelativeDrops_ = true;
        }
      }
    }
    if (keep)
      rayIndex_.push_back(i);
    else
      yb[size_t(i)] = 0;
  }
  // z_j = ybar^T a_j for EVERY structural (basic ones included), in long
  // double.  An entry on an infinite side may be ignored only when it is
  // indistinguishable from zero at working precision: |z_j| <= tau_j =
  // 2 (nnz_j + 1) 2^-53 sum_i |ybar_i a_ij| (a rigorous bound on the rounding
  // of a double evaluation of the product, with safety factor 2).  The
  // ratio |z_j| / sum |ybar_i a_ij| is invariant under the power-of-two
  // scaling, so the test is the same in original units.  Anything larger
  // voids the claim: the ratio test treated such a column as
  // a non-candidate (|ahat| <= 1e-9), but it would also have failed the
  // pivot acceptance (|ahat_q| >= 1e-7), so the correct outcome is "not
  // certified" (refactor and retry, then Unreliable), never Infeasible.
  // An entry with |z_j| <= tau_j on a column with both sides finite is
  // not ignored: its sign is uncertain.  The exact value lies within
  // tau_j + 2^-53 |z_j| of the double z_j (the long double sum, then its
  // conversion), and over that interval the maximum of z x on [l_j, u_j]
  // (slope l_j or u_j in z) exceeds z_j b_j by at most that distance
  // times max(|l_j|, |u_j|); with the rounding of the product z_j b_j,
  // (tau_j + 2^-53 2 |z_j|) max(|l_j|, |u_j|) is charged in place of the
  // same factor times |b_j|, the charge of an entry whose sign is
  // certain (for z_j = 0, tau_j max(|l_j|, |u_j|)).  Such an entry
  // that points at its finite side while the other is infinite is
  // charged against the finite side only: its exact sign is tested like
  // an ignored entry's value (farkasSignUnsure_), and a proof is a
  // tolerance proof unless that sign is the evaluated one or zero.
  // An entry so ignored whose exact value z_j (ExactSum over the products
  // ybar_i a_ij as stored) is not zero makes the vector no exact
  // certificate: it is one only up to that rounding, and every proof
  // built on it is reported as a tolerance proof (farkasRoundingSkip_).
  // The test that ignores the entry, and so every claim, is unchanged.
  // The pass only lists the ignored entries (farkasIgnored_); their exact
  // values are decided after it, and only for a vector a proof can be
  // built on.
  constexpr double kU = 1.1102230246251565e-16;  // 2^-53
  CompSum M, absSum;
  double errM = 0;
  bool claim = true;
  long double* const zRow = dlRowScratch_.data();
  double* const zabsRow = magRowScratch_.data();
  for (int repairs = 0;; ++repairs) {
    M = CompSum();
    absSum = CompSum();
    errM = 0;
    farkasInfMass_ = 0;
    farkasRoundingSkip_ = false;
    farkasIgnored_.clear();
    farkasSignUnsure_.clear();
    claim = true;
    int voidCol = -1;
    double voidZ = 0;
    // Sparse ybar -> row-wise sums (0 - sum = -z exactly).
    const bool rowwise =
        rowwiseReducedCosts(lp_, yb.data(), nullptr, zeroCost_.data(), rowwiseFraction(), zRow, zabsRow);
    ++(rowwise ? counters_.rowwiseDualPasses : counters_.columnwiseDualPasses);
    for (int j = 0; j < n_ && claim; ++j) {
      long double z = 0;
      double zabs = 0;
      if (rowwise) {
        z = -zRow[j];
        zabs = zabsRow[j];
      } else {
        for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
          const double yv = yb[size_t(ri[e])];
          if (yv == 0) continue;
          z += static_cast<long double>(yv) * cv[e];
          zabs += std::fabs(yv * cv[e]);
        }
      }
      if (zabs == 0) continue;
      const double zd = double(z);
      const double tau = 2.0 * double(cs[j + 1] - cs[j] + 1) * kU * zabs;
      if (zd == 0) {
        // Either sign of an exact z_j != 0 may pair with an infinite side.
        // With both sides finite, |z_j| <= tau_j pairs with either bound:
        // its contribution is at most tau_j max(|l_j|, |u_j|), charged like
        // the rounding of a nonzero entry (and tau_j to the relaxation).
        const double lo = trueLower(j), up = trueUpper(j);
        if (std::isinf(lo) || std::isinf(up)) {
          farkasIgnored_.push_back(j);
        } else {
          errM += tau * std::max(std::fabs(lo), std::fabs(up));
          absSum.add(tau / scale_[size_t(j)]);
        }
        continue;
      }
      const double b = zd > 0 ? trueUpper(j) : trueLower(j);
      if (std::isinf(b)) {
        if (std::fabs(zd) <= tau) {
          farkasIgnored_.push_back(j);
          continue;
        }
        if (farkasTolerant_) {
          // The tolerance test: the entry is not charged, its mass is
          // summed (toleranceCandidate bounds it).
          farkasInfMass_ += std::fabs(zd);
          if (s.status[size_t(j)] != kVarBasic) farkasMassVars_.push_back(j);
          continue;
        }
        claim = false;
        voidCol = j;
        voidZ = zd;
        break;
      }
      double reach = std::fabs(b);
      if (std::fabs(zd) <= tau) {
        const double other = zd > 0 ? trueLower(j) : trueUpper(j);
        if (std::isinf(other))
          farkasSignUnsure_.push_back(zd > 0 ? j : ~j);
        else
          reach = std::max(reach, std::fabs(other));
      }
      M.add(zd * b);
      errM += (tau + 2 * kU * std::fabs(zd)) * reach;
      absSum.add(std::fabs(zd) / scale_[size_t(j)]);
    }
    // Logical columns: z_{n+i} = -ybar_i exactly.
    for (size_t a = 0; a < rayIndex_.size() && claim; ++a) {
      const int i = rayIndex_[a];
      const int v = n_ + i;
      const double z = -yb[size_t(i)];
      if (z == 0) continue;
      const double b = z > 0 ? trueUpper(v) : trueLower(v);
      if (std::isinf(b)) {
        claim = false;
        break;
      }
      M.add(z * b);
      errM += 2 * kU * std::fabs(z * b);
      absSum.add(std::fabs(z) / scale_[size_t(v)]);
    }
    if (claim || voidCol < 0 || repairs >= kFarkasRepairs || !farkasRepairColumn(voidCol, voidZ)) break;
  }
  // Certified: infeasible even with every bound relaxed by tolP.
  // Relaxing bound b_j by tolP in original units (tolP_j = tolP / scale_j
  // here) raises the certificate's maximum by |z_j| tolP_j, so it needs
  // M + tolP sum |z_j| / scale_j < 0 with the rounding of M (errM) charged
  // as well.  A finite ray failing it (kMargin) is kept: the absolute rule
  // (chooseColumn) may still claim with it, and its consumers re-check
  // the proof against their own tolerances.
  const bool finite = claim;
  const double lhs = M.value() + errM + tol_.primal * absSum.value();
  if (cfg_.debugObjective && finite && !(lhs < 0) && p >= 0)
    std::fprintf(stderr, "uncertified: M=%.6g err=%.3g abs=%.6g delta=%.6g tolP_p=%.3g cands=%d flips=%zu\n",
                 M.value(), errM, absSum.value(),
                 s.x[size_t(p)] - (sign < 0 ? s.lower[size_t(p)] : s.upper[size_t(p)]), tolP_[size_t(p)],
                 ratio_.candidates(), ratio_.flips().size());
  // The label of a proof on this vector: read by the certified test
  // (lhs < 0), the absolute rule (chooseColumn, without the certified
  // rule) and the tolerance claim with no unbounded mass (tolClaim_).
  // ybar is still in yb here.
  const bool labelRead = farkasTolerant_ ? farkasInfMass_ == 0 : lhs < 0 || !cfg_.certifiedInfeasible;
  if (finite && labelRead) {
    for (int j : farkasIgnored_)
      if (farkasExactSign(j) != 0) {
        farkasRoundingSkip_ = true;
        break;
      }
    for (size_t a = 0; a < farkasSignUnsure_.size() && !farkasRoundingSkip_; ++a) {
      const int32_t k = farkasSignUnsure_[a];
      const int exact = farkasExactSign(k >= 0 ? k : ~k);
      if (exact != 0 && exact != (k >= 0 ? 1 : -1)) farkasRoundingSkip_ = true;
    }
  }
  if (finite) {
    rayValue_.reserve(rayIndex_.size());
    for (int32_t i : rayIndex_) rayValue_.push_back(-yb[size_t(i)] / scale_[size_t(n_ + i)]);
  }
  for (int32_t i : rayIndex_) yb[size_t(i)] = 0;
  if (!finite) {
    rayIndex_.clear();
    rayValue_.clear();
    return Farkas::kVoid;
  }
  farkasGap_ = -M.value();
  farkasGapError_ = errM;
  if (farkasTolerant_) {
    // Not a certificate of any kind by itself (toleranceCandidate decides).
    hasRay_ = false;
    return Farkas::kMargin;
  }
  hasRay_ = lhs < 0;
  if (hasRay_) {
    proofKind_ = farkasRoundingSkip_ ? ProofKind::kTolerance : ProofKind::kCertified;
    proofSkipLabel_ = farkasRoundingSkip_;
  }
  return hasRay_ ? Farkas::kProven : Farkas::kMargin;
}

// The tolerance test (toleranceCandidate, conditions (2) to (4)) of the
// vector in rayDense_ for the leaving variable p; relativeDrop as in
// farkasCheck.  gap, err, mu: those of the check (mu infinite for a void
// vector).
bool DualSimplex::toleranceTest(int p, double sign, bool relativeDrop, double& gap, double& err, double& mu) {
  // (4) R >= t / u (u = 2^-53): a point that the claim excludes has a
  // column at a magnitude where the rounding of one product a_ij x_j alone
  // exceeds the tolerance t, i.e. beyond what a feasibility check at t
  // resolves in double precision.
  constexpr double kU = 1.1102230246251565e-16;  // 2^-53
  const double tol = tolP_[size_t(p)];
  farkasTolerant_ = true;
  const Farkas f = farkasCheck(p, sign, nullptr, relativeDrop);
  farkasTolerant_ = false;
  gap = farkasGap_;
  err = farkasGapError_;
  mu = f == Farkas::kVoid ? kLpInf : farkasInfMass_;
  return f != Farkas::kVoid && mu <= tol_.candidate && gap - err >= (1 - kAbsoluteRoundingShare) * tol &&
         gap - err >= mu * (tol / kU);
}

// One round of the mass move of toleranceCandidate.  The nonbasic
// variables j that carried the last tolerance test's unbounded mass
// (farkasMassVars_: structurals on an infinite side above their rounding
// bound, logicals dropped for an infinite row side) have z_j = y^T a_j
// != 0 (y: the vector that test checked, as given).  Adding t_q times row q
// of B^{-1} to y moves z_j by t_q alpha_qj (alpha_j = B^{-1} a_j), sets z
// on the basic variable of position q to t_q and leaves z zero on every
// other basic variable.  Eligible positions hold a variable with a finite
// bound that t_q pairs with (t_q < 0 with a lower bound, t_q > 0 with an
// upper one; either sign when both are finite); the leaving row and basic
// logicals are not.
// One variable: t_q = -z_j / alpha_qj for each eligible q, by decreasing
// |alpha_qj| down to kToleranceMixPivot, at most kToleranceMixTrials of
// them.  Several (at most kToleranceMixVars): one t from Gauss-Jordan with
// complete pivoting on alpha_{Q,j}^T t = -z_j over the eligible positions
// (rows without a pivot are left to the next round).  Each t is added to
// target, the right-hand side of y^T B = target, y is refined towards it
// (refineRowSolution, residual in long double) and the result tested
// (toleranceTest without the relative drop).  Every vector is only
// proposed; the test decides on each as on any other.
// 1: a vector passed (the last check is its check; y, target hold it).
// 0: none passed; y, target hold the one with the least mass, and the
// last check is its check (farkasMassVars_ for the next round).
// -1: nothing to propose; y, target unchanged.
int DualSimplex::toleranceMix(int p, double sign, std::vector<double>& y, std::vector<double>& target, double& gap,
                              double& err, double& mu) {
  const int k = int(farkasMassVars_.size());
  if (k == 0 || k > kToleranceMixVars || alphaCol_.count() != 0) return -1;
  const DualState& s = state_;
  const int r = s.pos[size_t(p)];
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  // Rows of the system: alpha_j by position, then -z_j.
  const size_t w = size_t(m_) + 1;
  std::vector<double>& M = tolMixMatrix_;
  M.assign(size_t(k) * w, 0.0);
  for (int a = 0; a < k; ++a) {
    const int j = farkasMassVars_[size_t(a)];
    double* const row = M.data() + size_t(a) * w;
    factor_.solveVariable(j, alphaCol_, SolveClass::kOther);
    const double* const av = alphaCol_.values();
    for (int q = 0; q < m_; ++q) row[q] = av[q];
    alphaCol_.clear();
    long double z = 0;
    if (j < n_) {
      for (int32_t e = cs[j]; e < cs[j + 1]; ++e) z += static_cast<long double>(y[size_t(ri[e])]) * cv[e];
    } else {
      z = -y[size_t(j - n_)];
    }
    row[m_] = -double(z);
  }
  constexpr uint8_t kMixBoth = 1, kMixLower = 2, kMixUpper = 3;
  std::vector<uint8_t>& eligible = tolMixEligible_;
  eligible.assign(size_t(m_), 0);
  for (int q = 0; q < m_; ++q) {
    // Structurals only: farkasCheck sets the multiplier of a row with a
    // basic logical to zero.
    const int v = s.head[size_t(q)];
    const bool lo = std::isfinite(trueLower(v)), up = std::isfinite(trueUpper(v));
    if (q != r && v < n_) eligible[size_t(q)] = lo && up ? kMixBoth : lo ? kMixLower : up ? kMixUpper : 0;
  }
  auto fits = [&](int q, double t) {
    const uint8_t e = eligible[size_t(q)];
    return e != 0 && !(e == kMixLower && t > 0) && !(e == kMixUpper && t < 0);
  };
  // Proposals: (position, t) lists, one list per proposal.
  std::vector<std::pair<int, double>>& props = tolMixProposals_;
  std::vector<int>& propEnd = tolMixProposalEnd_;
  props.clear();
  propEnd.clear();
  if (k == 1) {
    std::vector<std::pair<double, int>>& order = tolMixOrder_;
    order.clear();
    for (int q = 0; q < m_; ++q)
      if (std::fabs(M[size_t(q)]) >= kToleranceMixPivot && fits(q, M[size_t(m_)] / M[size_t(q)]))
        order.push_back({-std::fabs(M[size_t(q)]), q});
    std::sort(order.begin(), order.end());
    for (size_t c = 0; c < order.size() && int(c) < kToleranceMixTrials; ++c) {
      const int q = order[c].second;
      props.push_back({q, M[size_t(m_)] / M[size_t(q)]});
      propEnd.push_back(int(props.size()));
    }
  } else {
    std::vector<uint8_t>& rowDone = tolMixRowDone_;
    rowDone.assign(size_t(k), 0);
    std::vector<std::pair<int, int>>& piv = tolMixPivots_;  // (row, position)
    piv.clear();
    for (int step = 0; step < k; ++step) {
      int ba = -1, bq = -1;
      double best = 0;
      for (int a = 0; a < k; ++a) {
        if (rowDone[size_t(a)]) continue;
        const double* const row = M.data() + size_t(a) * w;
        for (int q = 0; q < m_; ++q)
          if (std::fabs(row[q]) > best && fits(q, row[m_] / row[q])) {
            best = std::fabs(row[q]);
            ba = a;
            bq = q;
          }
      }
      if (ba < 0 || !(best >= kToleranceMixPivot)) break;
      rowDone[size_t(ba)] = 1;
      eligible[size_t(bq)] = 0;
      piv.push_back({ba, bq});
      const double* const prow = M.data() + size_t(ba) * w;
      for (int a = 0; a < k; ++a) {
        if (a == ba) continue;
        double* const row = M.data() + size_t(a) * w;
        const double f = row[bq] / prow[bq];
        if (f == 0) continue;
        for (size_t q = 0; q < w; ++q) row[q] -= f * prow[q];
        row[bq] = 0;
      }
    }
    for (const auto& pq : piv) {
      const double* const row = M.data() + size_t(pq.first) * w;
      const double t = row[m_] / row[pq.second];
      if (std::isfinite(t)) props.push_back({pq.second, t});
    }
    if (!props.empty()) propEnd.push_back(int(props.size()));
  }
  if (propEnd.empty()) return -1;
  std::vector<double>& ty = tolMixTryY_;
  std::vector<double>& tt = tolMixTryTarget_;
  std::vector<double>& by = tolMixBestY_;
  std::vector<double>& bt = tolMixBestTarget_;
  double bestMu = kLpInf;
  bool bestLast = false;
  for (size_t c = 0; c < propEnd.size(); ++c) {
    ty.assign(y.begin(), y.end());
    tt.assign(target.begin(), target.end());
    for (int e = c == 0 ? 0 : propEnd[c - 1]; e < propEnd[c]; ++e)
      tt[size_t(props[size_t(e)].first)] += props[size_t(e)].second;
    refineRowSolution(ty.data(), tt.data(), 2);
    ++counters_.toleranceMixes;
    std::copy(ty.begin(), ty.end(), rayDense_.begin());
    double g = 0, er = 0, mm = 0;
    const bool ok = toleranceTest(p, sign, false, g, er, mm);
    bestLast = false;
    if (ok) {
      y.swap(ty);
      target.swap(tt);
      gap = g;
      err = er;
      mu = mm;
      return 1;
    }
    if (mm < bestMu && !farkasMassVars_.empty()) {
      bestMu = mm;
      by.swap(ty);
      bt.swap(tt);
      bestLast = true;
    }
  }
  if (!(bestMu < kLpInf)) return -1;
  y.swap(by);
  target.swap(bt);
  if (!bestLast) {
    std::copy(y.begin(), y.end(), rayDense_.begin());
    toleranceTest(p, sign, false, gap, err, mu);
  } else {
    gap = farkasGap_;
    err = farkasGapError_;
    mu = farkasInfMass_;
  }
  return 0;
}

// A leaving row (basic variable p, sign as in the ratio test) without a
// ratio-test candidate from a fresh factor in the standalone step, before
// any rule decides it.  The candidate tolerance is absolute in the scaled
// LP, where alpha'_pj = alpha_pj scale_j / scale_p; the scaling balances
// rows and columns as a whole and can leave one row whose only entering
// column there is far below the tolerance while it is not in the LP's own
// units.  The issue's model: a column with entries 1 and 1e13 is scaled
// by 2^-6, the leaving row by 2^-26, and the column's entry of the row
// 1.00 is 2.3e-10 scaled; every feasible basis holds that column.  Of the
// nonbasic columns that would move p towards its bound along an unbounded
// side (the boxed ones flipped already), the one with the largest
// |alpha_pj| in original units, if that passes the ratio test's pivot
// acceptance there (|alpha| >= 1e-7, RatioTest::Input::pivotAbs), is kept
// with the basis that pivots it in for p (recover()).  Entries that are
// small in original units as well are no such column (most rows of
// neos-3754480-nidda_0_100 under lp-lp have 1e-9 to 6e-9 there): the bar
// keeps the restart from running where it cannot help.  It is no
// soundness rule; what replaces a pending claim is decided in recover()
// (smallPivotRefutes).  It is only a start basis: the attempt from it
// decides.
void DualSimplex::noteSmallPivotStart(int p, double sign) {
  const DualState& s = state_;
  const double* const av = alphaRow_.values();
  const double accept = RatioTest::Input().pivotAbs;
  int q = -1;
  double best = 0;
  for (int j = 0; j < n_ + m_; ++j) {
    const double a = av[j];
    if (a == 0 || std::fabs(a) == kCancelled) continue;
    const uint8_t st = s.status[size_t(j)];
    if (!varEligible(st) || s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf) continue;
    const double ahat = sign * a;
    if ((st == kVarLower && !(ahat > 0)) || (st == kVarUpper && !(ahat < 0))) continue;
    const double original = std::fabs(a) * scale_[size_t(p)] / scale_[size_t(j)];
    if (original >= accept && original > best) {
      best = original;
      q = j;
    }
  }
  if (q < 0) return;
  smallPivotStart_.valid = true;
  smallPivotStart_.status.assign(s.status.begin(), s.status.end());
  smallPivotStart_.status[size_t(q)] = kVarBasic;
  smallPivotStart_.status[size_t(p)] = sign > 0 ? kVarUpper : kVarLower;
}

// The tolerance test of a leaving row r (basic variable p) that has no
// ratio-test candidate from a fresh factor and no exact proof (the
// standalone step of the recovery chain only).  The multiplier vector the
// exact tests checked (tolRayY_) is checked again with farkasTolerant_:
// logical entries pointing at an infinite row side are dropped (z is then
// evaluated from the vector without them) and structurals on an infinite
// side are not charged but their |z_j| summed into the mass mu.  With
// t = tolP_[p], the candidate needs
//   (1) p beyond its true bound by the row selection's comparison;
//   (2) mu <= the candidate tolerance (1e-9): every column that could move
//       the row on an unbounded side has |alpha_j| below the tolerance the
//       ratio test used, in sum (the dual simplex's tolerance-based
//       dual-ray test);
//   (3) gap - errM >= (1 - kAbsoluteRoundingShare) t over the finite part.
// What it proves: on the LP, sum_j z_j x_j = 0, the finite part is at most
// -(gap - errM) inside the true bounds, so sum over the unbounded columns
// of |z_j| |x_j| >= gap - errM: every point satisfying the rows and every
// finite bound has some such column with |x_j| >= R = (gap - errM) / mu
// (scaled units), and the claim needs (4) R >= t / u below.  With mu = 0
// (a finite ray that the certified rule refused) it is the absolute rule's
// guarantee, an exact proof.  The candidate with the largest R is kept in
// tolClaim_.
void DualSimplex::toleranceCandidate(int p, double sign) {
  if (tolRayY_.size() != size_t(m_)) return;
  const double tol = tolP_[size_t(p)];
  const DualState& s = state_;
  const bool violated = sign < 0 ? DualState::violation(s.x[size_t(p)], trueLower(p), kLpInf, tol) > 0
                                 : DualState::violation(s.x[size_t(p)], -kLpInf, trueUpper(p), tol) > 0;
  if (!violated) return;
  // farkasCheck replaces the exact test's ray and gap: keep them.
  const double gap0 = farkasGap_, err0 = farkasGapError_;
  // The vector is tested (toleranceTest) as farkasCheck forms it by
  // default first.  When the test refuses it and the check dropped small
  // multipliers of rows with a finite side (the relative drop), the same
  // refined vector is tested once more with those entries kept.  The drop
  // moved z off zero on the basic columns of those rows by the dropped
  // multipliers: on a basic column with an infinite side (a free one) that
  // residue is summed into mu, far above the rounding bound of the column,
  // although ybar^T B = e_r^T holds there to rounding.  Either vector is a
  // multiplier vector: the test evaluates every quantity from the vector
  // it checks, and its conditions are the same on both passes, so the
  // second pass proposes another vector and decides nothing by itself.
  // When neither passes and the mass sits on nonbasic variables, rows of
  // B^{-1} whose basic variables pair with a finite bound are added to
  // move it off them (toleranceMix, at most kToleranceMixRounds rounds),
  // and each result is tested in the same way.  These are more multiplier
  // vectors, nothing else: the first one to pass is the candidate.
  double gap = 0, err = 0, mu = 0;
  std::copy(tolRayY_.begin(), tolRayY_.end(), rayDense_.begin());
  bool pass = toleranceTest(p, sign, true, gap, err, mu);
  const bool extra = !pass;
  if (!pass && farkasRelativeDrops_) {
    std::copy(tolRayY_.begin(), tolRayY_.end(), rayDense_.begin());
    pass = toleranceTest(p, sign, false, gap, err, mu);
    if (pass) ++counters_.toleranceUndropped;
  }
  if (!pass && !farkasMassVars_.empty()) {
    // The last test ran without a relative drop (none was made, or the
    // second pass): its mass is that of tolRayY_ as given.
    std::vector<double>& y = tolMixY_;
    std::vector<double>& target = tolMixTarget_;
    y.assign(tolRayY_.begin(), tolRayY_.end());
    target.assign(size_t(m_), 0.0);
    target[size_t(s.pos[size_t(p)])] = sign;
    for (int round = 0; round < kToleranceMixRounds && !pass && !farkasMassVars_.empty(); ++round) {
      const int moved = toleranceMix(p, sign, y, target, gap, err, mu);
      if (moved < 0) break;
      pass = moved > 0;
    }
    if (pass) ++counters_.toleranceMixed;
  }
  tolRayY_.clear();
  farkasGap_ = gap0;
  farkasGapError_ = err0;
  if (!pass) return;
  const double radius = mu > 0 ? (gap - err) / mu : kLpInf;
  ++counters_.toleranceCandidates;
  // A candidate of the default vector is preferred to one of the further
  // vectors, whatever their radii: a step with a candidate of the default
  // vector claims the same ray as without the further vectors.
  if (tolClaim_.valid && (extra ? !tolClaim_.extra || !(radius > tolClaim_.radius)
                                : !tolClaim_.extra && !(radius > tolClaim_.radius)))
    return;
  tolClaim_.valid = true;
  tolClaim_.extra = extra;
  tolClaim_.radius = radius;
  tolClaim_.roundingSkip = farkasRoundingSkip_;
  tolClaim_.index = rayIndex_;
  tolClaim_.value = rayValue_;
}

double DualSimplex::scaledObjectiveToOriginal() const { return lp_.offset() + state_.objective; }

void DualSimplex::finish(Result& res, Status status, Decline reason) {
  flushPositionX();
  CycleScope scope_(counters_.extraCycles[kXFinish]);
  // No state with artificial bounds is returned: the next solve diffs
  // bounds against the state, and checkpoints copy it.
  {
    const bool move =
        state_.valid && status != Status::kUnreliable && factor_.refactorReason() == RefactorReason::kNone;
    if (artCount_ != 0) releaseAllArtificial(move);
    // a limit exit inside phase 1 on a large LP: the next warm solve
    // removes the shifts and runs phase 1 again (phase1Resume_).
    phase1Resume_ = move && cfg_.phase1LargeRows > 0 && m_ >= cfg_.phase1LargeRows && (phase1Active_ || needPhase1_) &&
                    (status == Status::kIterationLimit || status == Status::kTimeLimit ||
                     status == Status::kInterrupted);
    if (phase1Active_) endPhase1(move);
    if (needPhase1_ && move) shiftUnboxedWrongSigns();
    needPhase1_ = false;
    if (solvePhase1Choice_ == 0) {
      // Adaptive phase 1: cleanup cost of the shift path in this solve.
      const double x = double(counters_.primalIterations - primalIters0_);
      shiftCleanupEwma_ = shiftSamples_ == 0 ? x : 0.875 * shiftCleanupEwma_ + 0.125 * x;
      ++shiftSamples_;
      ++counters_.phase1ShiftSamples;
    } else if (solvePhase1Choice_ == 1) {
      ++counters_.phase1Samples;
    }
    solvePhase1Choice_ = -1;
  }
  res.status = status;
  res.reason = reason;
  res.iterations = solveIterations_;
  res.dualInfeasibility = exitScanned_ && exitScanMeasured_ && status == Status::kOptimal ? exitScanDual_ : -1;
  exitDualClean_ = exitScanned_ && status == Status::kOptimal && !exitScanPlain_;
  exitScanned_ = false;
  res.hasRay = status == Status::kInfeasible && hasRay_;
  res.proof = res.hasRay || (status == Status::kUnbounded && hasPrimalRay_) ? proofKind_ : ProofKind::kNone;
  if (res.proof != ProofKind::kNone) {
    ++counters_.proofs[int(status == Status::kUnbounded)][int(res.proof)];
    if (proofSkipLabel_) ++counters_.roundingSkipProofs;
  }
  res.objective = state_.valid ? scaledObjectiveToOriginal() : kLpInf;
  res.objectiveIsBound = false;
  res.dualBound = -kLpInf;
  exportBoundDuals_ = false;
  // Exported objective by status (see Result).
  switch (status) {
    case Status::kOptimal:
      res.objectiveIsBound = true;
      break;
    case Status::kInfeasible:
      res.objective = kLpInf;
      res.objectiveIsBound = true;
      break;
    case Status::kUnbounded:
      res.objective = -kLpInf;
      break;
    case Status::kCutoff:
      // The verified Lagrangian bound of the claim, not the shifted
      // incremental objective.
      res.objective = res.dualBound = lastDualBound_;
      res.objectiveIsBound = true;
      exportBoundDuals_ = true;
      break;
    case Status::kIterationLimit:
    case Status::kTimeLimit:
    case Status::kInterrupted: {
      double L = -kLpInf;
      if (state_.valid && lagrangianBound(L)) {
        lastDualBound_ = L;
        res.objective = res.dualBound = L;
        res.objectiveIsBound = true;
        exportBoundDuals_ = true;
      } else {
        res.objective = -kLpInf;
      }
      break;
    }
    default:
      break;
  }
  if (cfg_.debugObjective && state_.valid) {
    double ex = 0;
    for (int v = 0; v < n_ + m_; ++v) ex += state_.cost[size_t(v)] * state_.x[size_t(v)];
    if (std::fabs(ex - state_.objective) > 1e-9 * (1 + std::fabs(ex)))
      std::fprintf(stderr, "objective drift: inc=%.12g exact=%.12g status=%d iters=%lld\n", state_.objective, ex,
                   int(status), (long long)solveIterations_);
  }
  lastObjective_ = res.objective;
  // The next solve's cost edits move the only reduced costs that can turn
  // wrong-signed iff this state is dual feasible (Optimal).
  dualFeasibleKnown_ = status == Status::kOptimal && state_.valid;
  {
    // Diagnostic (BEERS_LP_SOLVE_LOG=<path>): one line per solve -- cold
    // entry, primal infeasibilities at entry, columns perturbed at entry,
    // iterations, status.
    if (FILE* solveLog = cfg_.solveLog)
      std::fprintf(solveLog, "%lld cold=%d infeas=%d perturbed=%lld it=%lld st=%d obj=%.12g\n",
                   (long long)counters_.solves, int(logEntryCold_), logEntryInfeas_,
                   (long long)(counters_.entryShifts - logEntryShifts_), (long long)solveIterations_, int(status),
                   res.objective);
  }
  res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - solveStart_).count();
  if (status == Status::kUnreliable) {
    // The fallback answers this solve; our state is no longer a valid warm
    // start (it may be dual infeasible without shifts).  The caller reseeds.
    state_.valid = false;
    invalidateVerifyBase();
  }
  for (int32_t r : rejectedList_) rejected_[size_t(r)] = 0;
  rejectedList_.clear();
  rowRhs_.clear();
  rho_.clear();
  alphaRow_.clear();
  alphaCol_.clear();
  tau_.clear();
  colRhs_.clear();
  flipCol_.clear();
}

void DualSimplex::perturbMagEntry(int j) {
  // |xi_j| of the entry perturbation, after Koberstein, "The dual simplex
  // method, techniques for a fast and stable implementation", PhD thesis,
  // Universitaet Paderborn 2005, section 6.3.1, steps 1-4 (p. 83):
  //   1. magnitude 100 eps_D + psi |c_j|, psi = 1e-5;
  //   2. randomised to 0.5 (1 + mu_j) of it, mu_j in [0, 1) (eq. 6.36; the
  //      sign is applied at use, see perturbAtEntry);
  //   3. (the column-density weight w[nu_j], eq. 6.37-6.38, is not applied);
  //   4. scaled by powers of 10 into [xi_min, xi_max] (eq. 6.39-6.40, set
  //      at load).
  // mu_j is a persistent seeded hash of j (salted by Config::seed), so a
  // column gets the same value in every solve.  eps_D is the engine's dual
  // feasibility tolerance.
  // Units: the costs as stored.  Only zero-cost structurals are perturbed
  // (the dual block of a KKT model), except on a standalone engine, which
  // perturbs every structural as the recipe does (a cold LP whose costed
  // columns tie, such as 0/1 costs on 0/1 rows, is as dual degenerate as
  // the zero-cost block), with one exception on LPs with at least
  // Config::perturbMaxRows rows: a structural with a single entry.  Such a
  // column is a scaled logical of its row (d_j = c_j - a_ij y_i), and the
  // logicals are not perturbed.  Left at d_j = 0, the zero-cost ones enter
  // on degenerate pivots that clear their own row only (B^-1 a_q is a unit
  // vector), which on LPs with many of them is a cheap crash from the slack
  // basis; perturbed, the ratio test picks among them by the random
  // magnitudes, and the bases those choices build give dense FTRANs for
  // the rest of the solve (B^-1 a_q at up to 96 % of m on the measured
  // LPs, all above 20000 rows, against a single entry unperturbed).
  // Below that size the single-entry columns are perturbed with the rest:
  // in a KKT model they are multipliers (the dual of a bound, of a row
  // with one follower column), and left unperturbed they keep whatever
  // mass the pivot order gave them.  The cold route's root vertex then
  // carried 12 to 20 % more multiplier mass than the standard solver's on
  // the bmilplib models and violated a quarter fewer pairs, which moves
  // every rule that reads the root vertex (the size bound is the one of
  // the entry perturbation of the warm solves: the vertex decides trees on
  // small LPs only).
  const bool singleEntry = lp_.colStart()[j + 1] - lp_.colStart()[j] <= 1;
  const bool largeLp = cfg_.perturbMaxRows > 0 && m_ >= cfg_.perturbMaxRows;
  const bool every = cfg_.standalone || cfg_.perturbCosted;
  if ((baseCost_[size_t(j)] != 0 && !every) || (every && singleEntry && largeLp)) {
    perturbMag_[size_t(j)] = 0;
    return;
  }
  const double c = std::fabs(baseCost_[size_t(j)]);
  uint64_t h = 0x9e3779b97f4a7c15ull ^ (uint64_t(j) * 0xbf58476d1ce4e5b9ull) ^ seedSalt(cfg_.seed);
  h ^= h >> 31;
  h *= 0x94d049bb133111ebull;
  h ^= h >> 29;
  const double mu = double(h >> 11) * (1.0 / 9007199254740992.0);
  double xi = (100 * tol_.dual + kPerturbPsi * c) * 0.5 * (1 + mu);
  for (int k = 0; k < 64 && xi > perturbXiMax_; ++k) xi *= 0.1;
  for (int k = 0; k < 64 && xi < perturbXiMin_; ++k) xi *= 10;
  perturbMag_[size_t(j)] = xi * cfg_.entryPerturbMultiplier;
}

void DualSimplex::perturbMagRefresh() {
  const bool every = cfg_.standalone || cfg_.perturbCosted;
  if (perturbMagValid_ && perturbMag_.size() == size_t(n_) && perturbMagKey_[0] == perturbXiMax_ &&
      perturbMagKey_[1] == cfg_.entryPerturbMultiplier && perturbMagEvery_ == every &&
      perturbMagNnz_ == lp_.numNz() && perturbMagSeed_ == cfg_.seed) {
    if (!perturbCandValid_) {
      perturbCand_.clear();
      for (int j = 0; j < n_; ++j)
        if (perturbMag_[size_t(j)] != 0) perturbCand_.push_back(j);
      perturbCandValid_ = true;
    }
    return;
  }
  perturbMag_.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) perturbMagEntry(j);
  perturbMagKey_[0] = perturbXiMax_;
  perturbMagKey_[1] = cfg_.entryPerturbMultiplier;
  perturbMagEvery_ = every;
  perturbMagNnz_ = lp_.numNz();
  perturbMagSeed_ = cfg_.seed;
  perturbMagValid_ = true;
  perturbCand_.clear();
  for (int j = 0; j < n_; ++j)
    if (perturbMag_[size_t(j)] != 0) perturbCand_.push_back(j);
  perturbCandValid_ = true;
}

void DualSimplex::perturbAtEntry(bool repair) {
  CycleScope scope_(counters_.extraCycles[kXPerturbAtEntry]);
  // Entry cost perturbation (Koberstein 2005, section 6.3.1; magnitude in
  // perturbMagEntry): c~_j = c_j + sigma_j |xi_j| on every perturbable
  // structural (not fixed, not free, cost not already shifted).  Sign: +1
  // iff l_j is finite (not Koberstein's eq. 6.36, -1 iff u_j is finite,
  // which measured slower), except on a boxed column with a negative cost,
  // which gets -1: the perturbation then adds to |c_j| in the direction of
  // the bound the cost sends the column to (its dual feasible side), as
  // for every other costed column, instead of taking part of its cost
  // away.  Only costed columns are concerned (standalone engines and
  // perturbCosted solves); the zero-cost block keeps +1.  On cold roots
  // whose optimal face is degenerate in the costed columns the lower-bound
  // sign led the dual path to a vertex with many basic integer columns at
  // fractional values (trento1_0_100 under -r mip-lp: about 400 against 0
  // to 5 with the cost sign, the standard solver's rule for boxed columns).
  // Applied as cost shifts: nonbasic ones move their own d_j,
  // basic ones move y (one BTRAN of dc_B + PRICE).  Dual infeasibility this
  // creates is repaired as at install (boxed columns move to their other
  // bound, others are shifted); here by shifts only.
  // Removed at optimality with every other shift; certificates use the
  // original costs.
  DualState& s = state_;
  perturbFreeAborted_ = false;
  perturbMagRefresh();
  const double* const pmag = perturbMag_.data();
  auto shiftOf = [&](int j) -> double {
    const double mag = pmag[j];
    if (mag == 0) return 0;
    const uint8_t st = s.status[size_t(j)];
    if (st == kVarFixed || st == kVarFree) return 0;
    if (s.cost[size_t(j)] != baseCost_[size_t(j)]) return 0;
    const double lo = s.lower[size_t(j)], up = s.upper[size_t(j)];
    const bool lf = lo > -kLpInf, uf = up < kLpInf;
    if (!lf && !uf) return 0;
    if (lf && uf && lo == up) return 0;
    if (lf && uf && baseCost_[size_t(j)] < 0) return -mag;
    return lf ? mag : -mag;
  };
  rowRhs_.clear();
  bool deltaReady = false;  // alphaRow_ holds the d change of the basic shifts
  if (cfg_.perturbFreeAbort == 4) {
    // The reference solver never perturbs free columns, and when its
    // perturbation turns a nonbasic free column dual infeasible it goes to
    // dual phase 1, which ends "unbounded" and removes the perturbation:
    // the solve runs unperturbed.
    // Same decision here, from the d change of the basic shifts.
    bool anyFree = false;
    for (int j = 0; j < n_ && !anyFree; ++j) anyFree = s.status[size_t(j)] == kVarFree;
    if (anyFree) {
      for (int j = 0; j < n_; ++j)
        if (s.status[size_t(j)] == kVarBasic) {
          const double xi = shiftOf(j);
          if (xi != 0) rowRhs_.add(s.pos[size_t(j)], xi);
        }
      if (rowRhs_.count() > 0 || !rowRhs_.indexed()) {
        PassScope p_(counters_, kPassEntryPerturbPrice);
        factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
        if (!priceRows(rho_)) price(rho_);
      }
      deltaReady = true;
      const double* const av = alphaRow_.values();
      bool abort = false;
      for (int j = 0; j < n_ && !abort; ++j)
        if (s.status[size_t(j)] == kVarFree) abort = std::fabs(s.d[size_t(j)] - av[j]) > tolD_[size_t(j)];
      if (abort) {
        alphaRow_.clear();
        rho_.clear();
        rowRhs_.clear();
        perturbFreeAborted_ = true;
        perturbFreeSticky_ = true;
        ++counters_.perturbFreeAborts;
        return;
      }
    }
  }
  ++counters_.entryPerturbations;
  for (const int32_t j : perturbCand_) {
    const double xi = shiftOf(j);
    if (xi == 0) continue;
    if (s.status[size_t(j)] == kVarBasic) {
      // Cost of a basic variable: y moves, its own d stays 0.
      s.shifted.push_back(j);
      if (!sameBits(s.cost[size_t(j)], baseCost_[size_t(j)])) noteBoundCost(j);  // see addShift
      s.cost[size_t(j)] += xi;
      s.objective += xi * s.x[size_t(j)];
      shiftObjective_ += xi * s.x[size_t(j)];
      ++counters_.costShifts;
      ++counters_.entryShifts;
      if (!deltaReady) rowRhs_.add(s.pos[size_t(j)], xi);
    } else {
      addShift(j, xi, &counters_.entryShifts);
    }
  }
  if (deltaReady || rowRhs_.count() > 0 || !rowRhs_.indexed()) {
    if (!deltaReady) {
      PassScope p_(counters_, kPassEntryPerturbPrice);
      factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
      if (!priceRows(rho_)) price(rho_);
    }
    if (vBaseValid_) {
      const int32_t* const ri = rho_.index();
      for (int a = 0, c = rho_.count(); a < c; ++a) touchDualRow(ri[a]);
    }
    const double* const av = alphaRow_.values();
    const int32_t* const ai = alphaRow_.index();
    for (int a = 0, c = alphaRow_.count(); a < c; ++a) s.d[size_t(ai[a])] -= av[ai[a]];
    alphaRow_.clear();
    rho_.clear();
  }
  rowRhs_.clear();
  if (repair) {
    // As the reference solver after its cost perturbation (it forces phase
    // 2 and corrects the first duals by cost shifts, never by flipping a
    // boxed variable): every wrong sign the perturbation created through
    // y (basic perturbed costs move all d_j) becomes a cost shift, removed
    // at optimality with the perturbation.  Flipping instead moves boxed
    // columns across big-M ranges and turns a few infeasible rows into many.
    // A repair needs a wrong sign against 0 (wrongSignBits); addShift
    // changes only v's own d (nonbasic), so later blocks read what the
    // full pass read.
    const bool all = !(tol_.dual >= 0);
    for (int v0 = 0, nm = n_ + m_; v0 < nm; v0 += 64) {
      uint64_t b = scanBits(s.status.data() + v0, s.d.data() + v0, std::min(64, nm - v0), all);
      while (b) {
        const int v = v0 + lowestBit(b);
        b &= b - 1;
        const uint8_t st = s.status[size_t(v)];
        if (!varEligible(st)) continue;
        const double dj = s.d[size_t(v)], tol = tolD_[size_t(v)];
        if ((st == kVarLower && dj < -tol) || (st == kVarUpper && dj > tol) || (st == kVarFree && std::fabs(dj) > tol))
          addShift(v, shiftTarget(v, st) - dj, &counters_.perturbRepairShifts);
      }
    }
  } else if (repair) {
    const int64_t f0 = counters_.sideFlipsAtStart;
    fixDualInfeasibility(true);
    counters_.perturbRepairFlips += counters_.sideFlipsAtStart - f0;
  }
}

// The entry of the dual loop: the entry perturbation, the tie-ladder gate of
// the solve and the entry diagnostics.
void DualSimplex::iterateEntry(const Request& req) {
  DualState& s = state_;
  logEntryInfeas_ = int(s.infeasList.size());
  logEntryShifts_ = counters_.entryShifts;
  logEntryCold_ = coldEntry_;
  perturbFreeAborted_ = false;
  perturbAfterPhase1_ = false;
  const bool freeSticky =
      (cfg_.perturbFreeAbort >= 4 && perturbFreeStructural_) || (cfg_.perturbFreeAbort == 4 && perturbFreeSticky_);
  if (freeSticky && cfg_.entryPerturb && s.valid && !s.infeasList.empty()) {
    perturbFreeAborted_ = true;  // as dropped: no tie ladder either
    ++counters_.perturbFreeSkips;
  } else if (cfg_.entryPerturb && s.valid && !s.infeasList.empty() &&
             (cfg_.perturbColdSolves || req.perturbColdEntry || !coldEntry_ || cfg_.standalone) &&
             (cfg_.perturbMaxRows <= 0 || m_ < cfg_.perturbMaxRows || cfg_.standalone || cfg_.perturbCosted)) {
    // With a dual phase 1 pending, the perturbation waits for its end:
    // its repair turns every wrong sign into a cost shift, the pending
    // phase 1's as well, and the dual loop then runs on distorted costs
    // whose removal leaves a long primal cleanup.
    if (needPhase1_)
      perturbAfterPhase1_ = true;
    else
      perturbAtEntry();
  }
  tieLadderOff_ = cfg_.tiePerturbedMinInfeas > 0 && counters_.entryShifts > logEntryShifts_ && !perturbFreeAborted_ &&
                  logEntryInfeas_ >= cfg_.tiePerturbedMinInfeas;
  counters_.tieLadderGated += tieLadderOff_;
  if (cfg_.itLog)
    std::fprintf(cfg_.itLog, "OS cold=%d entryInfeas=%d pertShifts=%lld m=%d ladderOff=%d\n", int(coldEntry_),
                 logEntryInfeas_, (long long)(counters_.entryShifts - logEntryShifts_), m_, int(tieLadderOff_));
  if (cfg_.itLog) {
    const std::vector<int>& watch = cfg_.itLogVars;
    if (!watch.empty()) {
      std::vector<int> pos(size_t(n_ + m_), -1);
      for (int r = 0; r < m_; ++r) pos[size_t(s.head[size_t(r)])] = r;
      for (int v : watch) {
        if (v < 0 || v >= n_ + m_) continue;
        const int r = pos[size_t(v)];
        std::fprintf(cfg_.itLog, "OV v=%d st=%d r=%d x=%.6e lo=%.6e up=%.6e scale=%.6e infeas=%.6e w=%.6e\n", v,
                     int(s.status[size_t(v)]), r,
                     r >= 0 ? (posValid_ ? posX_[size_t(r)] : s.x[size_t(v)]) : s.x[size_t(v)], s.lower[size_t(v)],
                     s.upper[size_t(v)], scale_[size_t(v)], r >= 0 ? s.infeasVal[size_t(r)] : -1.0,
                     r >= 0 ? s.w[size_t(r)] : -1.0);
      }
    }
  }
}

// Limits, the refactor trigger, the auxiliary phase 1 start and the cutoff
// check at the top of every pass.
DualSimplex::LoopStep DualSimplex::passChecks(IterLoop& L) {
  DualState& s = state_;
  const Request& req = L.req;
  Result& res = L.res;
  bool& removalHolds = L.removalHolds;
  bool& afterCleanRemoval = L.afterCleanRemoval;
  const int64_t hardCap = L.hardCap;
  removalHolds = afterCleanRemoval;
  afterCleanRemoval = false;
  if (testDeclineAttempts > 0 && solveIterations_ >= testDeclineAfter) {
    --testDeclineAttempts;
    finish(res, Status::kUnreliable, testDeclineReason);
    return LoopStep::kReturn;
  }
  // The position arrays carry over only from an ordinary iteration
  // straight into the next one.
  if (!posCarry_) {
    flushPositionX();
    posValid_ = false;
  }
  posCarry_ = false;
  // Limits.
  if (solveIterations_ >= req.iterationLimit || stepWorkDue()) {
    finish(res, Status::kIterationLimit, Decline::kNone);
    return LoopStep::kReturn;
  }
  if (req.poll && req.poll(req.pollData, solveIterations_)) {
    finish(res, Status::kInterrupted, Decline::kNone);
    return LoopStep::kReturn;
  }
  if ((solveIterations_ & 15) == 15) {
    if (req.interrupt && req.interrupt->load(std::memory_order_relaxed)) {
      finish(res, Status::kInterrupted, Decline::kNone);
      return LoopStep::kReturn;
    }
    if (req.timeLimit < kLpInf &&
        std::chrono::duration<double>(std::chrono::steady_clock::now() - solveStart_).count() > req.timeLimit) {
      finish(res, Status::kTimeLimit, Decline::kNone);
      return LoopStep::kReturn;
    }
  }
  // The engine's own iteration cap: an iteration limit like the request's,
  // marked as the engine's (Result::internalCap).
  if (solveIterations_ >= hardCap) {
    res.internalCap = true;
    finish(res, Status::kIterationLimit, Decline::kNone);
    return LoopStep::kReturn;
  }
  // A long solve under the approximate weight update: exact weights from
  // here on (Request::exactWeightsAfter).
  if (!exactWeightsSolve_ && solveIterations_ >= req.exactWeightsAfter) {
    exactWeightsSolve_ = true;
    if (!(cfg_.weightUpdate == 1 || (cfg_.weightUpdate == 0 && m_ <= cfg_.approxWeightRows))) {
      ++counters_.exactWeightSwitches;
      if (solveIterations_ > 0) computeExactWeights();
    }
  }
  // Refactor trigger (5.4): recompute x_B and d from scratch.
  if (factor_.refactorReason() != RefactorReason::kNone || updateCapDue()) {
    flushPositionX();
    posValid_ = false;
    removalHolds = false;
    const uint64_t tf_ = cycles();
    const bool okf_ = refactorAndRecompute(true);
    counters_.cycles[kCycRefactor] += cycles() - tf_;
    if (!okf_) {
      s.valid = false;
      finish(res, Status::kUnreliable, Decline::kNoFactor);
      return LoopStep::kReturn;
    }
    fixDualInfeasibility(true);
  }
  // Auxiliary dual phase 1 (dualPhase1 = 2) for wrong signs left by the
  // repairs above or at entry.
  if (needPhase1_ && !phase1Active_) {
    flushPositionX();
    posValid_ = false;
    removalHolds = false;
    startPhase1();
  }
  // Cutoff: exact Lagrangian bound once the objective passes it.
  if (!phase1Active_ && req.cutoff < kLpInf && lp_.offset() + s.objective > req.cutoff &&
      (removalHolds = false, cutoffTrigger(req.cutoff, false))) {
    finish(res, Status::kCutoff, Decline::kNone);
    return LoopStep::kReturn;
  }
  return LoopStep::kNext;
}

// CHUZR: the leaving row (P.r; < 0: none, the pass ends in optimalityExit).
DualSimplex::LoopStep DualSimplex::chooseRow(IterLoop& L, Pivot& P) {
  DualState& s = state_;
  const Request& req = L.req;
  Result& res = L.res;
  int& r = P.r;
  // CHUZR.
  r = -1;
  // Last resort before an unproven decline: the queued rows, each right
  // after a refactor while it is still beyond its bound.
  while (!L.recheckRows.empty() && factor_.numUpdates() == 0) {
    const int32_t q = L.recheckRows.back();
    L.recheckRows.pop_back();
    if (!rejected_[size_t(q)] && s.infeasVal[size_t(q)] > 0) {
      r = q;
      break;
    }
  }
  if (r < 0) {
    CycleScope cs_(counters_.cycles[kCycChuzr]);
    r = selectLeavingRow();
  }
  if (r >= 0 && factor_.isBlockPosition(r)) {
    // The slack of a row appended after the epoch leaves:
    // refactor (the new epoch holds every live row), then CHUZR again.
    flushPositionX();
    ++counters_.blockRefactors;
    if (!refactorAndRecompute(true)) {
      s.valid = false;
      finish(res, Status::kUnreliable, Decline::kNoFactor);
      return LoopStep::kReturn;
    }
    fixDualInfeasibility(true);
    return LoopStep::kContinue;
  }
  (void)req;
  return LoopStep::kNext;
}

// No leaving row: the phase-1 and artificial-bound endings, shift removal,
// the wrong-sign cleanups, polish, fresh values, the final dual check and
// the Optimal verification.  Never kNext.
// The last step before the Optimal exit gives up on wrong-signed reduced
// costs (the round caps of the shift removal and of the flip cleanup): the
// point is primal feasible and carries no shift, so primal phase 2 over
// every candidate finishes the solve as the textbook does,
// followed by a ratio-tested primal clean-up under the exit's own rule for
// boxed columns (a wrong sign whose impact |d_j| * range exceeds
// cleanupImpact, also inside tolD): a bound flip there keeps the point
// primal feasible, where the exit's plain flips do not.
// The rounds before it pair a short primal cleanup or bound flips with
// more dual iterations, and on a dual degenerate vertex with boxed
// columns those can return to the same pivots until the caps are used up:
// the vertex is optimal within the tolerances, the flips of sub-tolerance
// wrong signs make it primal infeasible, and the dual iterations bring it
// back.  The restarts of the recovery chain reach the same vertex and the
// same flips (strong-branching trials of network interdiction models: 21
// of 21 declined requests of one run end Optimal here, at the standard
// solver's objective).
// The finish can end primal infeasible (the removal of its bound
// perturbation leaves basics beyond their bounds, code 2): the dual loop
// then continues from its dual feasible basis, and when that run's shift
// removal fails again the solve finishes in primal phase 2 once more, up to
// kPrimalFinishes times.  From the first finish on, the dual ratio test runs
// without the tie ladder (tieLadder): the ladder's cost shifts are what the
// next removal leaves wrong-signed.  On the cleanup LPs of drayage-25-23
// (5545 rows, feastol-widened equality rows, tolP 1e-9) each round removes
// a part of the wrong signs: of 16 dumped declined requests one finish
// answers 6, three 10, ten 12 (a hundred no more), every answer at the
// standard solver's objective (1e-10 relative).
// false: not applicable or used up (the caller declines); true:
// `done` says whether the solve ended inside (a limit, a failure) or the
// loop continues to the exit checks.
bool DualSimplex::primalFinish(const Request& req, Result& res, bool& done) {
  DualState& s = state_;
  done = false;
  if (primalFinishesThisSolve_ >= kPrimalFinishes || !s.shifted.empty() || !s.infeasList.empty() || artCount_ != 0 ||
      phase1Active_)
    return false;
  ++primalFinishesThisSolve_;
  ++counters_.primalFinishes;
  s.wrongSign.clear();
  primalFailReason_ = Decline::kDualInfeasibleAfterShift;
  pCandComplete_ = false;
  int pc = primalPhase2(req);
  if (pc == 0) pc = primalCleanup(req, true);
  done = endPrimal(pc, res);
  return true;
}

// The last resort before an unproven decline (lastResort_, once per
// solve): the unproven rows were met after pivots since the last refactor
// (the retries of chooseColumn refactor, but CHUZR then picks other rows
// first), where the absolute rule cannot claim.  Every rejected row is
// queued for CHUZR right after a refactor, so each is met again from a
// fresh factor: claimed, pivoted or rejected once more.
bool DualSimplex::recheckRejected(IterLoop& L) {
  if (!lastResort_ || L.recheckDone || rejectedList_.empty()) return false;
  L.recheckDone = true;
  ++counters_.unprovenRechecks;
  L.recheckRows.assign(rejectedList_.rbegin(), rejectedList_.rend());
  for (int32_t q : rejectedList_) rejected_[size_t(q)] = 0;
  rejectedList_.clear();
  L.unprovenRejected = false;
  factor_.flagAccuracyFailure();
  return true;
}

DualSimplex::LoopStep DualSimplex::optimalityExit(IterLoop& L) {
  DualState& s = state_;
  const Request& req = L.req;
  Result& res = L.res;
  bool& removalHolds = L.removalHolds;
  bool& afterCleanRemoval = L.afterCleanRemoval;
  const bool unprovenRejected = L.unprovenRejected;
  bool done = false;
  flushPositionX();
  if (!s.infeasList.empty() && cfg_.standalone && !unprovenRejected && !rejectedList_.empty() &&
      solveIterations_ > L.rejectClearAt) {
    // Every infeasible row left is rejected: the pivots since moved the
    // rows' tableau entries, so retry them all from a fresh factor.  A
    // clear needs a pivot since the last one, so a row set that rejects
    // again unchanged declines below.
    ++counters_.rejectClears;
    for (int32_t r : rejectedList_) rejected_[size_t(r)] = 0;
    rejectedList_.clear();
    L.rejectClearAt = solveIterations_;
    if (factor_.numUpdates() > 0) factor_.flagAccuracyFailure();
    return LoopStep::kContinue;
  }
  if (!s.infeasList.empty() && unprovenRejected && recheckRejected(L)) return LoopStep::kContinue;
  if (!s.infeasList.empty()) {
    finish(res, Status::kUnreliable,
           unprovenRejected ? Decline::kUnprovenInfeasible : Decline::kPivotRejected);
    return LoopStep::kReturn;
  }
  if (phase1Active_) {
    // Optimal for the auxiliary LP: true bounds, phase 2.
    endPhase1(true);
    // The entry perturbation deferred by iterateEntry, now on the dual
    // feasible basis phase 1 reached.
    if (perturbAfterPhase1_) {
      perturbAfterPhase1_ = false;
      if (!s.infeasList.empty()) {
        perturbAtEntry();
        // The tie-ladder gate of iterateEntry, for the perturbation taken.
        if (!tieLadderOff_ && cfg_.tiePerturbedMinInfeas > 0 && counters_.entryShifts > logEntryShifts_ &&
            !perturbFreeAborted_ && logEntryInfeas_ >= cfg_.tiePerturbedMinInfeas) {
          tieLadderOff_ = true;
          ++counters_.tieLadderGated;
        }
      }
    }
    return LoopStep::kContinue;
  }
  if (artCount_ != 0) {
    // Optimal for the boxed LP: release the artificial bounds; the ones
    // still at their bound move to the true side (primal infeasibility,
    // the loop continues) and are shifted when wrong-signed.
    releaseAllArtificial(true);
    return LoopStep::kContinue;
  }
  if (!s.shifted.empty()) {
    // A cutoff claim does not need the shifts removed (L(y) charges them).
    if (req.cutoff < kLpInf && lp_.offset() + s.objective > req.cutoff && cutoffTrigger(req.cutoff, true)) {
      finish(res, Status::kCutoff, Decline::kNone);
      return LoopStep::kReturn;
    }
    const bool dualInfeasible = removeShifts();
    if (dualInfeasible) {
      if (shiftRounds_ >= 3 && primalFinish(req, res, done)) return done ? LoopStep::kReturn : LoopStep::kContinue;
      if (shiftRounds_ >= 3) {
        finish(res, Status::kUnreliable, Decline::kDualInfeasibleAfterShift);
        return LoopStep::kReturn;
      }
      ++shiftRounds_;
      // Iteration limit inside the cleanup (3): a limit, not a
      // decline.  The state is dual infeasible without shifts; the
      // exported objective is L(y) or "no bound", and the next solve
      // repairs the duals (final check / verification).  Primal
      // infeasibility appeared before the cleanup finished (2): the
      // remaining dual infeasibilities are repaired (flip boxed, shift
      // the rest) before the dual loop resumes, or the loop could end
      // "optimal" with |d_j| > tolD.
      const int pc = cleanupPrimal(req);
      if (endPrimal(pc, res)) return LoopStep::kReturn;
    } else {
      // removeShifts' test implies dualFeasible()'s: the same statuses
      // and exemptions, tolD on boxed columns and unboxedTol() * tolD
      // (<= tolD) on the others.
      afterCleanRemoval = unboxedTol() <= 1;
    }
    return LoopStep::kContinue;
  }
  if (cleanupRounds_ < 4 && cleanupWrongSign()) {
    ++cleanupRounds_;
    return LoopStep::kContinue;
  }
  s.wrongSign.clear();
  // Primal polish: basics still beyond a bound by more than
  // polishFraction * tolP (within tolP, so accepted by CHUZR; left by
  // Harris steps of the primal cleanup after shift removal or of the
  // dual ratio test) are pivoted out by more dual iterations at the
  // tight tolerance, so an Optimal point does not buy objective with
  // tolerated infeasibility (a basic just inside tolP beyond its bound
  // can put the objective below the optimum).  A polish row that
  // cannot be pivoted (no ratio-test candidate, rejected pivot) ends
  // the polish; it never yields an infeasibility claim.
  bool polishCheckClean = false;
  if (cfg_.polishFraction < 1 && polishRounds_ < 2 && s.shifted.empty()) {
    bool any = false;
    // After a clean check and a successful verification, only
    // basics changed since (the verification's dirty variables) can be
    // beyond the polish tolerance; the marking pass below runs only
    // when one is (with no violator it writes the zeros already there).
    bool full = true;
    if (polishClean_ && vBaseValid_) {
      full = false;
      for (const int32_t v : vDirtyVars_)
        if (s.status[size_t(v)] == kVarBasic &&
            DualState::violation(s.x[size_t(v)], s.lower[size_t(v)], s.upper[size_t(v)],
                                 cfg_.polishFraction * tolP_[size_t(v)]) > 0) {
          full = true;
          break;
        }
    }
    if (full)
      for (int r2 = 0; r2 < m_; ++r2) {
        s.markPosition(r2, cfg_.polishFraction * tolP_[size_t(s.head[size_t(r2)])]);
        any |= s.infeasVal[size_t(r2)] > 0;
      }
    polishCheckClean = !any;
    if (any) {
      ++polishRounds_;
      polishing_ = true;
      ++counters_.polishRounds;
      return LoopStep::kContinue;
    }
  }
  // Fresh values before Optimal on LPs whose incremental values drift:
  // x_B = B^{-1}(-N x_N) and y = B^{-T} c_B, d from y.  The
  // verification checks rows from A x within a rounding allowance that
  // is large on rows of huge range, so drifted basic values cost
  // objective through rows at their bounds: an Optimal can end above
  // the optimum with exactly optimal duals.  Fresh values when the last
  // measured drift exceeds 1, or after 64 iterations without fresh
  // values (the epochs are not bounded by 64 updates), or once primal
  // values drifted on this LP (the case above).
  const bool freshDue = std::max(lastPrimalDrift_, lastDualDrift_) > 1 || itersSinceFresh_ >= 64 || primalDrifted_;
  if (freshDue && freshRounds_ < 2 && itersSinceFresh_ > 0) {
    polishCheckClean = false;
    ++freshRounds_;
    ++counters_.freshChecks;
    removalHolds = false;
    {
      const double drift = freshFromCurrentFactor();
      if (drift > 1e3) {
        // The solves, not the accumulation, are inaccurate.
        ++counters_.ffcRefactors;
        factor_.flagAccuracyFailure();
        polishRounds_ = 0;
        return LoopStep::kContinue;
      }
    }
    if (!s.infeasList.empty() || !dualFeasible()) {
      ++counters_.freshRepairs;
      if (!dualFeasible()) fixDualInfeasibility(true);
      polishRounds_ = 0;
      return LoopStep::kContinue;
    }
  }
  // Final dual-feasibility check before any Optimal return (implied
  // right after a clean shift removal: this pass changed no d and no
  // status before here -- no refactor, phase 1, cutoff check, pivot,
  // flip, polish pivot or fresh values).
  if (!removalHolds && !dualFeasible()) {
    if (shiftRounds_ >= 3) {
      finish(res, Status::kUnreliable, Decline::kDualInfeasibleAfterShift);
      return LoopStep::kReturn;
    }
    ++shiftRounds_;
    fixDualInfeasibility(true);
    return LoopStep::kContinue;
  }
  // Verification from fresh values in original units (6.5); on
  // failure refactor, recompute and continue once, then decline.
  polishCheckClean_ = polishCheckClean;
  const bool verified = verifyOptimal();
  // Objective error of the basic values: rows at a bound whose
  // activity from x differs from the bound cost |y_i| |A x - s|_i of
  // objective, within tolP each but large on big-dual rows.  Measured by
  // the verification
  // (no extra pass): above freshObjError relative, the LP is marked as
  // primal-drifting and the Optimal exit takes fresh values (above).
  if (verified && cfg_.freshObjError > 0 && freshRounds_ < 2 && itersSinceFresh_ > 0 &&
      verifyObjErr_ > cfg_.freshObjError * std::max(1.0, std::fabs(lp_.offset() + s.objective))) {
    ++counters_.freshObjErrors;
    primalDrifted_ = true;
    invalidateVerifyBase();
    return LoopStep::kContinue;
  }
  if (verified && !s.wrongSign.empty()) {
    if (cleanupRounds_ < 4 && cleanupWrongSign()) {
      ++cleanupRounds_;
      return LoopStep::kContinue;
    }
    s.wrongSign.clear();
  }
  if (!verified) {
    if (++verifyFailuresThisSolve_ >= 2) {
      // The refactor after the first failure did not help: the residual of
      // y^T B = c_B is the solve's own, not accumulated.  Once per solve
      // the duals are refined from here on (recomputeDuals); the answer
      // still has to pass the same verification, and the next failure
      // declines.
      if (refineFreshDuals_) {
        finish(res, Status::kUnreliable, Decline::kDrift);
        return LoopStep::kReturn;
      }
      refineFreshDuals_ = true;
      ++counters_.verifyRefines;
    }
    const bool okf = refactorAndRecompute(true);
    if (!okf) {
      finish(res, Status::kUnreliable, Decline::kNoFactor);
      return LoopStep::kReturn;
    }
    fixDualInfeasibility(true);
    return LoopStep::kContinue;
  }
  ExitScan xs;
  exitScan(xs);
  const bool boxedDue = cleanupRounds_ < 4;
  if (boxedDue && !xs.boxed) ++counters_.boxedScans;  // as collectBoxedWrongSign without a hit
  if (boxedDue && xs.boxed && collectBoxedWrongSign()) {
    const bool flipped = boxedFlip();
    s.wrongSign.clear();
    if (flipped) {
      ++cleanupRounds_;
      return LoopStep::kContinue;
    }
  }
  if (unboxedRounds_ < 2 && xs.unboxed && unboxedWrongSign()) {
    ++unboxedRounds_;
    const int pc = cleanupPrimal(req);
    if (endPrimal(pc, res)) return LoopStep::kReturn;
    return LoopStep::kContinue;
  }
  // The cleanup round caps end the loop, not the wrong signs.  A
  // boxed nonbasic still wrong-signed with impact above cleanupImpact,
  // or an unboxed one beyond unboxedCleanupTol * tolD, is objective the
  // point leaves on the table: after the caps the solve is no Optimal
  // claim: the flips and the dual iterations they cause can cycle
  // through the same pivots until the rounds are used up.
  if (cleanupRounds_ >= 4 && !xs.boxed) ++counters_.boxedScans;
  if ((cleanupRounds_ >= 4 && xs.boxed && collectBoxedWrongSign()) ||
      (unboxedRounds_ >= 2 && xs.unboxed && unboxedWrongSign())) {
    s.wrongSign.clear();
    if (primalFinish(req, res, done)) return done ? LoopStep::kReturn : LoopStep::kContinue;
    finish(res, Status::kUnreliable, Decline::kDualInfeasibleAfterShift);
    return LoopStep::kReturn;
  }
  finishOptimalScanned(res, xs);
  return LoopStep::kReturn;
}

// The leaving variable's infeasibility, BTRAN e_r with the exact weight of
// row r, PRICE.
void DualSimplex::prepareRow(Pivot& P) {
  DualState& s = state_;
  const int r = P.r;
  const int p = s.head[size_t(r)];
  const double xp0 = posValid_ ? posX_[size_t(r)] : s.x[size_t(p)];
  const double delta = xp0 < s.lower[size_t(p)] ? xp0 - s.lower[size_t(p)] : xp0 - s.upper[size_t(p)];
  const double sign = delta > 0 ? 1.0 : -1.0;
  // BTRAN e_r and exact weight.
  rowRhs_.clear();
  rowRhs_.set(r, 1.0);
  {
    CycleScope cs_(counters_.cycles[kCycBtran]);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kRow);
  }
  double wr = 0;
  {
    const double* const v = rho_.values();
    const int32_t* const idx = rho_.index();
    for (int a = 0, c = rho_.count(); a < c; ++a) wr += v[idx[a]] * v[idx[a]];
  }
  s.w[size_t(r)] = std::max(wr, tol_.weightMin);
  // PRICE.
  {
    CycleScope cs_(counters_.cycles[kCycPrice]);
    price(rho_);
  }
  P.p = p;
  P.delta = delta;
  P.sign = sign;
  P.wr = wr;
}

// Cost perturbation of tied ratio-test candidates (the degeneracy ladder)
// and the ratio-test tolerances of this iteration.
void DualSimplex::tieLadder(Pivot& P) {
  DualState& s = state_;
  const double sign = P.sign;
  // Cost perturbation of tied ratio-test candidates (degeneracy ladder).
  const double candTol = tol_.candidate;
  // The Harris tolerance ramps from 0.5 to 0.99 tolD with the iterations
  // since the refactor.  After a shift removal of this solve left dual
  // infeasibility the ratio test is the textbook one for the rest of the
  // solve (a tolerance of kHarrisAfterFailedRemoval tolD): the dual step is
  // the smallest ratio, so it turns no reduced cost of the group
  // wrong-signed and needs no cost shift to repair one.  With the slack
  // the loop can repeat itself: the Harris steps leave wrong signs within
  // tolD, shifts repair them, the removal of the shifts leaves the same
  // dual infeasibility, the primal clean-up returns at the first primal
  // infeasibility, and the dual loop makes the same pivots and the same
  // shifts again until the removal rounds are used up.  The price is the
  // pivot size the slack buys; the acceptance threshold of the pivot is
  // unchanged.
  // A standalone solve keeps the factor at the ramp's start, 0.5, for the
  // whole solve: a member the step leaves wrong-signed sits within
  // harrisF tolD, and with a factor that never falls below the one that
  // admitted it its relaxed ratio stays non-negative, so it does not pin
  // later steps at zero.  With the ramp, the wrong signs made at 0.99 tolD
  // before a refactor give negative relaxed ratios after it (zero steps on
  // degenerate LPs); shifting each of them back at once instead costs a
  // cost shift per group member and iteration (millions on the measured
  // degenerate LPs) and distorts the costs the solve runs on.
  const double harrisF = shiftRounds_ > 0     ? kHarrisAfterFailedRemoval
                         : cfg_.standalone    ? kHarrisStandalone
                                              : 0.5 + 0.49 * std::min(itersSinceRefactor_, 100) / 100.0;
  // The free-column rule drops the tie ladder with the entry perturbation
  // (the reference solver's tree outcome on such LPs); a standalone solve
  // keeps the ladder: without both it runs wholly unperturbed (93 % zero
  // steps on a measured root LP with many free columns).
  // No ladder after a primal finish (primalFinish): its shifts are the
  // wrong signs the next removal would leave.
  bool ties = degenerateSteps_ >= cfg_.perturbAfterDegenerate &&
              (cfg_.standalone || !(cfg_.perturbFreeAbort >= 4 && perturbFreeAborted_)) && !tieLadderOff_ &&
              primalFinishesThisSolve_ == 0;
  const bool pinGate = ties && cfg_.tiePinnedGate && (cfg_.tiePinnedMinRows <= 0 || m_ >= cfg_.tiePinnedMinRows);
  bool ladderDone = false;
  if (pinGate) {
    // One pass collects the ladder's shifts and looks for a
    // candidate the ladder does not shift that pins the dual step at zero
    // (tieStepPinned); the shifts are applied only when nothing pins it.
    CycleScope ts_(counters_.extraCycles[kXTiePerturb]);
    const double tieScale = cfg_.perturbScaleLarge > 0 && cfg_.perturbMaxRows > 0 && m_ >= cfg_.perturbMaxRows
                                ? cfg_.perturbScaleLarge
                                : cfg_.perturbScale;
    const double* const av = alphaRow_.values();
    const int32_t* const ai = alphaRow_.index();
    const double cand = tol_.candidate;
    tieShiftList_.clear();
    bool pinned = false;
    // With tiePinnedMaxFree >= 0 the scan goes on after a pin to
    // count the pinning free columns.
    const bool scanOn = cfg_.tiePinnedMaxFree >= 0;
    int pinFree = 0;
    for (int a = 0, c = alphaRow_.count();
         a < c && (!pinned || (scanOn && (cfg_.tiePinnedMaxFree < 0 || pinFree <= cfg_.tiePinnedMaxFree))); ++a) {
      const int j = ai[a];
      const uint8_t st = s.status[size_t(j)];
      const double ahat = sign * av[j];
      const double dj = s.d[size_t(j)];
      if (st == kVarFree) {
        if (std::fabs(ahat) <= candTol) continue;
        if (dj / ahat <= 0) {
          pinned = true;
          ++pinFree;
        }
        continue;
      }
      const double tolDj = tolD_[size_t(j)];
      const bool fresh = s.cost[size_t(j)] == baseCost_[size_t(j)];
      if ((st == kVarLower && ahat > cand) || (st == kVarUpper && ahat < -cand)) {
        if (fresh && std::fabs(dj) <= tolDj) {
          // The draw waits for the decision: drawUniform advances the
          // engine's generator.
          tieShiftList_.push_back({j, st == kVarLower ? 1.0 : -1.0});
          continue;
        }
      }
      double sgn;
      if (st == kVarLower && ahat > candTol)
        sgn = 1;
      else if (st == kVarUpper && ahat < -candTol)
        sgn = -1;
      else
        continue;
      if (fresh && std::fabs(dj) <= tolDj) continue;                   // shiftable (candidate within candTol only)
      if (s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf) continue;  // BFRT may pass it
      if (!pinned) pinned = (dj + sgn * harrisF * tolDj) / ahat <= 0;
    }
    if (pinned && cfg_.tiePinnedMaxFree >= 0 && pinFree > cfg_.tiePinnedMaxFree) {
      // A large tie: the ladder runs (and must see every shift).
      pinned = false;
      ++counters_.tiePinnedLargeTies;
      tieShiftList_.clear();
      for (int a = 0, c = alphaRow_.count(); a < c; ++a) {
        const int j = ai[a];
        const uint8_t st = s.status[size_t(j)];
        const double ahat = sign * av[j];
        if (!((st == kVarLower && ahat > cand) || (st == kVarUpper && ahat < -cand))) continue;
        if (s.cost[size_t(j)] != baseCost_[size_t(j)]) continue;
        if (std::fabs(s.d[size_t(j)]) > tolD_[size_t(j)]) continue;
        tieShiftList_.push_back({j, st == kVarLower ? 1.0 : -1.0});
      }
    }
    if (pinned) {
      ties = false;
      ++counters_.tiePinnedSkips;
    } else {
      for (const auto& sh : tieShiftList_) {
        // Same draw order and the same expression as the plain ladder.
        const double xi = (1 + drawUniform(sh.first, 2)) * tieScale * tolD_[size_t(sh.first)];
        addShift(sh.first, sh.second > 0 ? xi : -xi, &counters_.tiePerturbations);
      }
    }
    ladderDone = true;
  } else if (pinGate && tieStepPinned(sign, harrisF, candTol)) {
    ties = false;
    ++counters_.tiePinnedSkips;
  }
  if (ties) {
    ++counters_.tieLadderIterations;
    if (!tieLadderEngaged_) {
      tieLadderEngaged_ = true;
      ++counters_.tieLadderSolves;
    }
  }
  if (ties && !ladderDone) {
    CycleScope ts_(counters_.extraCycles[kXTiePerturb]);
    const double tieScale = cfg_.perturbScaleLarge > 0 && cfg_.perturbMaxRows > 0 && m_ >= cfg_.perturbMaxRows
                                ? cfg_.perturbScaleLarge
                                : cfg_.perturbScale;
    const double* const av = alphaRow_.values();
    const int32_t* const ai = alphaRow_.index();
    const double cand = tol_.candidate;
    for (int a = 0, c = alphaRow_.count(); a < c; ++a) {
      const int j = ai[a];
      const uint8_t st = s.status[size_t(j)];
      const double ahat = sign * av[j];
      if (!((st == kVarLower && ahat > cand) || (st == kVarUpper && ahat < -cand))) continue;
      if (s.cost[size_t(j)] != baseCost_[size_t(j)]) continue;
      const double tolDj = tolD_[size_t(j)];
      if (std::fabs(s.d[size_t(j)]) > tolDj) continue;
      const double u = drawUniform(j, 2);
      const double xi = (1 + u) * tieScale * tolDj;
      addShift(j, st == kVarLower ? xi : -xi, &counters_.tiePerturbations);
    }
  }
  P.candTol = candTol;
  P.harrisF = harrisF;
  P.ties = ties;
}

// CHUZC (BFRT ratio test) and its outcomes without an entering variable:
// polish end, rejected row, phase-1 ending, Farkas certificate.
DualSimplex::LoopStep DualSimplex::chooseColumn(IterLoop& L, Pivot& P) {
  DualState& s = state_;
  const Request& req = L.req;
  Result& res = L.res;
  bool& infeasRetried = L.infeasRetried;
  bool& unprovenRejected = L.unprovenRejected;
  int& pivotRejections = L.pivotRejections;
  const int nm = L.nm;
  const int r = P.r, p = P.p;
  const double delta = P.delta, sign = P.sign, harrisF = P.harrisF, candTol = P.candTol;
  // CHUZC.
  RatioTest::Input in;
  in.alphaRow = &alphaRow_;
  in.status = s.status.data();
  in.d = s.d.data();
  in.lower = s.lower.data();
  in.upper = s.upper.data();
  in.dualTol = tolD_.data();
  in.sign = sign;
  in.slope = std::fabs(delta);
  in.primalTol = tolP_[size_t(p)];
  in.harrisFactor = harrisF;
  in.candidateTol = candTol;
  in.seed = (uint64_t(counters_.iterations) * 0x9e3779b97f4a7c15ull + uint64_t(r)) ^ seedSalt(cfg_.seed);
  in.passSmall = cfg_.standalone;
  const bool largeLp = cfg_.tiePinnedMinRows <= 0 || m_ >= cfg_.tiePinnedMinRows;
  const int tbMode = largeLp && cfg_.tieBreakLarge >= 0 ? cfg_.tieBreakLarge : !cfg_.tieBreak ? 0 : 1;
  in.tieBreak = tbMode != 0;
  if (tbMode == 2) {
    if (colNnz_.size() != size_t(nm) || colNnzEntries_ != lp_.numNz()) {
      colNnz_.assign(size_t(nm), 1);
      const int32_t* const cs = lp_.colStart();
      for (int j = 0; j < n_; ++j) colNnz_[size_t(j)] = cs[j + 1] - cs[j];
      colNnzEntries_ = lp_.numNz();
    }
    in.colNnz = colNnz_.data();
  }
  RatioTest::Result rt;
  {
    CycleScope cs_(counters_.cycles[kCycRatio]);
    rt = ratio_.run(in);
  }
  if (rt == RatioTest::kRejected || rt == RatioTest::kNoCandidate) flushPositionX();
  if (polishing_ && (rt == RatioTest::kRejected || rt == RatioTest::kNoCandidate)) {
    // End the polish: back to the ordinary tolerance (the row's
    // violation is within tolP).
    rho_.clear();
    alphaRow_.clear();
    polishing_ = false;
    polishRounds_ = 2;
    ++counters_.polishAborts;
    rebuildInfeasibility();
    return LoopStep::kContinue;
  }
  // The standalone step passes the candidates below the pivot threshold;
  // when one of them has an infinite range, the bound flips can take every
  // other candidate and the row ends without one although it has one (its
  // ray leans on that infinite side and proves nothing).  Such a row takes
  // the small pivot of a rejected row below.
  bool passedUnbounded = false;
  if (rt == RatioTest::kNoCandidate && lastResort_ && factor_.numUpdates() == 0)
    for (int32_t j : ratio_.passed())
      if (!(s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf)) passedUnbounded = true;
  if ((rt == RatioTest::kRejected || passedUnbounded) && lastResort_ && factor_.numUpdates() == 0) {
    // The recovery chain's standalone step, from a fresh factor: the row's
    // candidates are all below the pivot threshold, so take its largest one
    // down to the update tolerance rather than leave the row unresolved.
    const RatioTest::Input first = in;
    in.pivotAbs = tol_.updatePivot;
    in.pivotRel = 0;
    in.passSmall = false;
    if (ratio_.run(in) == RatioTest::kEntering) {
      ++counters_.smallPivots;
      smallPivotTaken_ = true;
      return LoopStep::kNext;
    }
    // Otherwise the row ends as the first ratio test left it.
    rt = passedUnbounded ? ratio_.run(first) : RatioTest::kRejected;
  }
  if (rt == RatioTest::kRejected) {
    ++counters_.rejectedRows;
    rho_.clear();
    alphaRow_.clear();
    if (cfg_.standalone && factor_.numUpdates() > 0) {
      // The small pivots may be error of the updated factor: the same
      // row again from a fresh factor, x_B and d.
      ++counters_.rejectRefactors;
      factor_.flagAccuracyFailure();
      return LoopStep::kContinue;
    }
    rejected_[size_t(r)] = 1;
    rejectedList_.push_back(r);
    if (++pivotRejections >= 3 && !cfg_.standalone) {
      finish(res, Status::kUnreliable, Decline::kPivotRejected);
      return LoopStep::kReturn;
    }
    return LoopStep::kContinue;
  }
  if (rt == RatioTest::kNoCandidate && phase1Active_) {
    // The auxiliary LP is feasible (x = 0): numerical trouble.  Phase 2
    // with the leftovers shifted.
    rho_.clear();
    alphaRow_.clear();
    endPhase1(true);
    return LoopStep::kContinue;
  }
  if (rt == RatioTest::kNoCandidate) {
    const Farkas ray = farkasTest(r, sign);
    if (ray == Farkas::kProven) {
      finish(res, Status::kInfeasible, Decline::kNone);
      return LoopStep::kReturn;
    }
    if (lastResort_ && !smallPivotRestart_ && artCount_ == 0 && infeasRetried && factor_.numUpdates() == 0 &&
        !smallPivotStart_.valid)
      noteSmallPivotStart(p, sign);
    rho_.clear();
    alphaRow_.clear();
    // The absolute rule (the native dual simplex's infeasibility proof
    // after a fresh rebuild).  Once the artificial bounds are released and
    // a fresh factor has been retried (below), the leaving row r with
    // basic variable p has no ratio-test candidate (|ahat_j| <= the
    // candidate tolerance on every column that could move it; the boxed
    // ones flipped and the row still violated).  With t = tolP_[p], the
    // tolerance by which the row was selected as infeasible, the LP is
    // claimed Infeasible when all three hold:
    //   (1) p violates its true bound beyond t by the row selection's
    //       own comparison (DualState::violation, x_p against bound -+ t);
    //   (2) gap  > t:  gap = -M, the violation left with every column at
    //                  its best true bound, as computed from the ray;
    //   (3) errM <= kAbsoluteRoundingShare * gap:  the rounding bound of
    //                  M is a negligible share of the gap.
    // Why this cannot claim a feasible LP.  The ray ybar is fixed before
    // the check and z = ybar^T [A, -I] is evaluated from it, so every
    // point of the LP satisfies sum_j z_j x_j = 0, and no point inside
    // the true bounds can exceed M* = sum_j z_j b_j (b_j the bound z_j
    // pairs with).  M is the computed M* and errM bounds |M - M*|: the
    // rounding of every z_j (tau_j) and of every product, each times its
    // bound.  (2) and (3) give -M* >= gap - errM >= (1 -
    // kAbsoluteRoundingShare) t > 0: the maximum of an expression that is
    // 0 on the LP is negative over the box, with the whole rounding of the
    // evaluation charged.  Nothing but rounding is charged: the claim is
    // exact infeasibility of the LP as given, not infeasibility of a
    // tolerance-relaxed LP (that is the certified test above).
    // Units.  z_p = +-1, so gap and errM are in p's scaled units, and t =
    // tolP / scale_p is the feasibility tolerance of p's original units
    // expressed there.  The scale factors are powers of two, so (1)-(3)
    // read the same in original units: violation and gap above tolP.
    // One threshold.  The row selection marks p infeasible beyond t, and
    // an Optimal answer needs every row within it.  A stricter claim
    // threshold (the rounding bound subtracted from the gap, or the
    // tolerance also required in scaled units) leaves rows that are
    // selected, can never be claimed and can never be accepted: a bound
    // at v - tolP on a column the LP holds at v is violated by tolP (1 +
    // 1e-10) after rounding and sent every such node LP down the decline
    // path.  (3) instead of a subtraction keeps the comparison with t
    // exact where the gap is resolved to rounding, and refuses where it
    // is not (large bounds or a large ray, whose errM is no longer small
    // next to a gap near t).
    // An absolute gap, not one relaxed by tolP times the ray's norm: a
    // badly scaled ray (|ybar| ~ 1e6) is no reason to decline.  A ray on
    // an infinite side (kVoid) never claims.
    // Cost shifts and perturbations do not enter: kNoCandidate depends on
    // the pivotal row and the bounds only, and no bound perturbation is
    // live in the dual loop.  Fresh: the retry's refactor (with x_B and d
    // recomputed) and no basis update since.
    const bool absolute = !cfg_.certifiedInfeasible && ray == Farkas::kMargin;
    const bool fresh = infeasRetried && factor_.numUpdates() == 0;
    if (absolute && artCount_ == 0 && fresh) {
      const double tol = tolP_[size_t(p)];
      const bool violated = sign < 0 ? DualState::violation(s.x[size_t(p)], trueLower(p), kLpInf, tol) > 0
                                     : DualState::violation(s.x[size_t(p)], -kLpInf, trueUpper(p), tol) > 0;
      // In the recovery chain's standalone step the claim takes the
      // guarantee itself, -M* >= gap - errM >= (1 - kAbsoluteRoundingShare)
      // t, in place of its two sufficient conditions (2) and (3): (2) fails
      // on a gap equal to t up to rounding (a bound at v - tolP on a value
      // v the LP holds, selected by the comparison of (1)), and (3) on a
      // gap far above t whose rounding bound exceeds the share of it.  The
      // LP is infeasible in exact arithmetic either way.
      const bool claim = lastResort_ ? farkasGap_ - farkasGapError_ >= (1 - kAbsoluteRoundingShare) * tol
                                     : farkasGap_ > tol && farkasGapError_ <= kAbsoluteRoundingShare * farkasGap_;
      if (violated && claim) {
        ++counters_.absoluteClaims;
        hasRay_ = true;
        proofKind_ = farkasRoundingSkip_ ? ProofKind::kTolerance : ProofKind::kExact;
        proofSkipLabel_ = farkasRoundingSkip_;
        finish(res, Status::kInfeasible, Decline::kNone);
        return LoopStep::kReturn;
      }
      ++counters_.absoluteRefused;
    }
    // The standalone step: no exact proof from a fresh factor; the row's
    // vector is tested by the tolerance rule and kept for recover().
    if (lastResort_ && !smallPivotRestart_ && cfg_.toleranceClaim && artCount_ == 0 && fresh)
      toleranceCandidate(p, sign);
    rayIndex_.clear();
    rayValue_.clear();
    if (artCount_ != 0) {
      // The boxed LP is infeasible along this row but the ray leans on an
      // artificial bound (the true-bound check failed): release them all
      // (cost shifts for the ones still at their bound) and continue.
      releaseAllArtificial(true);
      return LoopStep::kContinue;
    }
    if (!infeasRetried || (absolute && !fresh && L.absoluteRetries < 2)) {
      // Recompute from a fresh factor and retry: once per solve, and for
      // the absolute rule up to twice more (a later row after pivots).
      if (infeasRetried) ++L.absoluteRetries;
      infeasRetried = true;
      factor_.flagAccuracyFailure();
      return LoopStep::kContinue;
    }
    // Certified rule (or a row not violated beyond tolP): the ray's
    // margin does not survive the tolP relaxation.  Skip the row for this
    // solve; other rows may still prove or resolve.
    ++counters_.unprovenRows;
    unprovenRejected = true;
    rejected_[size_t(r)] = 1;
    rejectedList_.push_back(r);
    if (rejectedList_.size() >= 8 && recheckRejected(L)) return LoopStep::kContinue;
    if (rejectedList_.size() >= 8) {
      finish(res, Status::kUnreliable, Decline::kUnprovenInfeasible);
      return LoopStep::kReturn;
    }
    return LoopStep::kContinue;
  }
  (void)req;
  return LoopStep::kNext;
}

// FTRAN a_q and the alpha consistency check (P.q, P.acr).
DualSimplex::LoopStep DualSimplex::ftranColumn(IterLoop& L, Pivot& P) {
  DualState& s = state_;
  const Request& req = L.req;
  Result& res = L.res;
  const int r = P.r, p = P.p;
  const bool ties = P.ties;
  const int q = ratio_.entering();
  // FTRAN a_q, consistency check (6.5).
  {
    CycleScope cs_(counters_.cycles[kCycFtran]);
    factor_.solveVariable(q, alphaCol_, SolveClass::kColumn);
  }
  const double acr = alphaCol_[r];
  const double arq = alphaRow_[q];
  const bool small = smallPivotTaken_;
  smallPivotTaken_ = false;
  if (small && !(std::fabs(acr - arq) <= tol_.alphaConsistency * std::fabs(acr))) {
    // The pivot below the threshold is not resolved by the factor: the row
    // is rejected as the ratio test would have rejected it (no accuracy
    // failure: the factor is fresh, the entries are only small).
    rho_.clear();
    alphaRow_.clear();
    alphaCol_.clear();
    ++counters_.rejectedRows;
    rejected_[size_t(r)] = 1;
    rejectedList_.push_back(r);
    return LoopStep::kContinue;
  }
  if (!(std::fabs(acr - arq) <= tol_.alphaConsistency * (1 + std::fabs(acr))) ||
      !(std::fabs(acr) >= tol_.updatePivot)) {
    ++counters_.accuracyFailures;
    ++accuracyFailuresThisSolve_;
    rho_.clear();
    alphaRow_.clear();
    alphaCol_.clear();
    if (accuracyFailuresThisSolve_ >= 3) {
      finish(res, Status::kUnreliable, Decline::kAccuracy);
      return LoopStep::kReturn;
    }
    if (accuracyFailuresThisSolve_ == 2) factor_.setRaisedThreshold(true);
    factor_.flagAccuracyFailure();
    return LoopStep::kContinue;
  }
  if (cfg_.itLog) {
    int aq = 0;
    const double* const cv = alphaCol_.values();
    if (alphaCol_.indexed()) {
      const int32_t* const ci = alphaCol_.index();
      for (int a = 0, c = alphaCol_.count(); a < c; ++a) aq += cv[ci[a]] != 0;
    } else {
      for (int i = 0; i < m_; ++i) aq += cv[i] != 0;
    }
    std::fprintf(cfg_.itLog,
                 "O it=%lld r=%d out=%d in=%d ep=%d ap=%d aq=%d w=%.6e infeas=%.6e ratio=%.6e step=%.6e alpha=%.6e "
                 "ties=%d qshift=%d g=%zu flips=%zu cand=%d passes=%d qst=%d qc0=%d\n",
                 (long long)solveIterations_, r, p, q, rho_.count(), alphaRow_.count(), aq, s.w[size_t(r)],
                 s.infeasVal[size_t(r)], ratio_.ratio(), ratio_.step(), acr, int(ties),
                 int(s.cost[size_t(q)] != baseCost_[size_t(q)]), ratio_.group().size(), ratio_.flips().size(),
                 ratio_.candidates(), ratio_.passes(), int(s.status[size_t(q)]), int(baseCost_[size_t(q)] == 0));
  }
  P.q = q;
  P.acr = acr;
  (void)req;
  return LoopStep::kNext;
}

// The DSE tau FTRAN (exact update), the entering cost shift, the dual step.
void DualSimplex::prepareUpdate(Pivot& P) {
  DualState& s = state_;
  const int q = P.q;
  const double sign = P.sign;
  // DSE FTRAN tau = B^{-1} rho (exact update only).
  // A solve under Request::exactWeightsAfter keeps the exact update to its
  // end; the dense-tau switch of a cold solve applies to the configured
  // exact update only.
  const bool exactUpdate =
      exactWeightsSolve_ ||
      ((cfg_.weightUpdate == 1 || (cfg_.weightUpdate == 0 && m_ <= cfg_.approxWeightRows)) && !tauOff_);
  if (exactUpdate) {
    CycleScope cs_(counters_.cycles[kCycTau]);
    factor_.solveColumn(rho_, tau_, SolveClass::kTau);
    if (!exactWeightsSolve_ && (cfg_.standalone || slackStart_)) noteTauDensity();
  }
  // Wrong-sign entering reduced cost: shift its cost (6.3).
  if (ratio_.ratio() < 0) addShift(q, -s.d[size_t(q)], &counters_.shiftsRatio);
  const double thetaD = sign * ratio_.step();
  double logThetaP = 0;
  // Zero dual steps (dual degenerate vertex); after perturbAfterDegenerate
  // of them tied candidates are perturbed.
  degenerateSteps_ += ratio_.step() == 0;
  P.exactUpdate = exactUpdate;
  P.thetaD = thetaD;
  P.logThetaP = logThetaP;
}

// Bound flips of the ratio test (BFRT): statuses, values, the flip FTRAN.
void DualSimplex::flipBounds() {
  DualState& s = state_;
  // Bound flips (BFRT).
  const std::vector<int32_t>& flips = ratio_.flips();
  if (!flips.empty()) {
    colRhs_.clear();
    for (int32_t j : flips) {
      const double range = s.upper[size_t(j)] - s.lower[size_t(j)];
      double dx;
      if (s.status[size_t(j)] == kVarLower) {
        dx = range;
        s.status[size_t(j)] = kVarUpper;
        s.x[size_t(j)] = s.upper[size_t(j)];
      } else {
        dx = -range;
        s.status[size_t(j)] = kVarLower;
        s.x[size_t(j)] = s.lower[size_t(j)];
      }
      s.objective += s.cost[size_t(j)] * dx;
      addColumnTo(j, dx, colRhs_);
      touchVar(j);
      // Flipped off its artificial bound to the true side.
      if (artCount_ != 0) releaseArtificial(j);
    }
    counters_.boundFlips += int64_t(flips.size());
    {
      CycleScope fs_(counters_.extraCycles[kXFlipFtran]);
      factor_.solveColumn(colRhs_, flipCol_, SolveClass::kFlip);
    }
    colRhs_.clear();
    touchPositions(flipCol_);
    const double* const fv = flipCol_.values();
    const int32_t* const fi = flipCol_.index();
    if (posValid_) {
      double* const bx = posX_.data();
      const double* const bc = posCost_.data();
      xStale_ = true;
      double obj = s.objective;  // Register accumulation
      for (int a = 0, c = flipCol_.count(); a < c; ++a) {
        const int i = fi[a];
        const double xi = bx[i] - fv[i];
        bx[i] = xi;
        obj -= bc[i] * fv[i];
      }
      s.objective = obj;
    } else {
      double obj = s.objective;  // Register accumulation
      for (int a = 0, c = flipCol_.count(); a < c; ++a) {
        const int i = fi[a];
        const int v = s.head[size_t(i)];
        s.x[size_t(v)] -= fv[i];
        obj -= s.cost[size_t(v)] * fv[i];
      }
      s.objective = obj;
    }
  }
}

// Dual, primal and DSE weight updates with the infeasibility marks of the
// alphaCol positions (P.logThetaP).
void DualSimplex::updateIterate(IterLoop& L, Pivot& P) {
  DualState& s = state_;
  const double* const colNorm2 = L.colNorm2;
  const int r = P.r, p = P.p, q = P.q;
  const double delta = P.delta, wr = P.wr, acr = P.acr, thetaD = P.thetaD;
  const bool exactUpdate = P.exactUpdate;
  double& logThetaP = P.logThetaP;
  {
    CycleScope us_(counters_.extraCycles[kXUpdates]);
    const uint64_t tu0_ = timersOn() ? cycles() : 0;
    // Dual update.
    if (vBaseValid_) {
      // Verification base: y moves on supp(rho) (and on the rows of a
      // logical p / q); x moves on supp(alphaCol) and at p, q.
      if (thetaD != 0) {
        const int32_t* const ri = rho_.index();
        for (int a = 0, c = rho_.count(); a < c; ++a) touchDualRow(ri[a]);
      }
      touchPositions(alphaCol_);
      touchVar(p);
      touchVar(q);
      if (p >= n_) touchDualRow(p - n_);
      if (q >= n_) touchDualRow(q - n_);
    }
    if (thetaD != 0) {
      const double* const av = alphaRow_.values();
      const int32_t* const ai = alphaRow_.index();
      double* const d = s.d.data();
      for (int a = 0, c = alphaRow_.count(); a < c; ++a) d[ai[a]] -= thetaD * av[ai[a]];
    }
    s.d[size_t(q)] = 0;
    s.d[size_t(p)] = -thetaD;
    for (int32_t j : ratio_.group()) {
      const uint8_t st = s.status[size_t(j)];
      const double dj = s.d[size_t(j)];
      if ((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0)) {
        s.wrongSign.push_back(j);
      }
    }
    // Candidates the ratio test passed below the pivot threshold
    // (standalone solves): a cost shift puts their reduced cost back on
    // the feasible side; it is removed with every other shift.
    for (int32_t j : ratio_.passed()) {
      const uint8_t st = s.status[size_t(j)];
      const double dj = s.d[size_t(j)];
      if ((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0) || (st == kVarFree && dj != 0))
        addShift(j, shiftTarget(j, st) - dj, &counters_.shiftsPassed);
    }
    // Primal update, DSE weights and the infeasibility marks of the
    // alphaCol positions in one pass (the same
    // operations per position as the former three passes).  Position r is
    // marked after the basis change.
    const double bound = delta < 0 ? s.lower[size_t(p)] : s.upper[size_t(p)];
    const double thetaP = ((posValid_ ? posX_[size_t(r)] : s.x[size_t(p)]) - bound) / acr;
    logThetaP = thetaP;
    {
      const double* const cv = alphaCol_.values();
      const int32_t* const ci = alphaCol_.index();
      double* const x = s.x.data();
      const double* const cost = s.cost.data();
      const int32_t* const head = s.head.data();
      const double* const tv = tau_.values();
      double* const w = s.w.data();
      const double* const tolP = tolP_.data();
      const double pn2 = p < n_ ? colNorm2[p] : 1.0;
      const double inv = 1.0 / acr;
      const double wMin = tol_.weightMin;
      double dobj = 0;
      const int c = alphaCol_.count();
      // On long columns the infeasibility marks run as a second,
      // branch-free pass (DualState::markPositions: same values, same list
      // order; a position's mark reads only its own variable).
      const bool marksAfter = c >= kMarkPassMin;
      uint64_t tu1_ = 0;
      if (timersOn()) {
        tu1_ = cycles();
        counters_.updateCycles[kUpdDual] += tu1_ - tu0_;
        counters_.updateEntries += c;
      }
      // Long columns (or carried arrays) run on the position arrays.
      if (!posValid_ && marksAfter) {
        gatherPositionArrays();
        if (timersOn()) {
          const uint64_t t = cycles();
          counters_.updateCycles[kUpdGather] += t - tu1_;
          tu1_ = t;
        }
      }
      if (posValid_) {
        double* const bx = posX_.data();
        const double* const bc = posCost_.data();
        const double* const blo = posLower_.data();
        const double* const bup = posUpper_.data();
        const double* const btol = posTolP_.data();
        xStale_ = true;
        if (exactUpdate && marksAfter) {
          // One pass: update, weight and branch-free mark per position (the
          // values and list appends of the two-pass form, same order).
          double* const iv = s.infeasVal.data();
          uint8_t* const in = s.inList.data();
          size_t sz = s.infeasList.size();
          s.infeasList.resize(sz + size_t(c));
          int32_t* const out = s.infeasList.data();
          for (int a = 0; a < c; ++a) {
            const int i = ci[a];
            const double step = thetaP * cv[i];
            const double xi = bx[i] - step;
            bx[i] = xi;
            dobj -= bc[i] * step;
            if (i == r) continue;
            const double k = cv[i] * inv;
            const double wi = w[i] - 2 * k * tv[i] + k * k * wr;
            w[i] = std::max(std::max(wi, k * k / pn2), wMin);
            const double viol = DualState::violation(xi, blo[i], bup[i], btol[i]);
            iv[i] = viol * viol;
            const uint32_t add = uint32_t(viol > 0) & uint32_t(in[i] == 0);
            in[i] = uint8_t(in[i] | add);
            out[sz] = i;
            sz += add;
          }
          s.infeasList.resize(sz);
        } else if (exactUpdate) {
          for (int a = 0; a < c; ++a) {
            const int i = ci[a];
            const double step = thetaP * cv[i];
            const double xi = bx[i] - step;
            bx[i] = xi;
            dobj -= bc[i] * step;
            if (i == r) continue;
            const double k = cv[i] * inv;
            const double wi = w[i] - 2 * k * tv[i] + k * k * wr;
            w[i] = std::max(std::max(wi, k * k / pn2), wMin);
            if (!marksAfter) s.markPositionWith(i, xi, blo[i], bup[i], btol[i]);
          }
        } else {
          for (int a = 0; a < c; ++a) {
            const int i = ci[a];
            const double step = thetaP * cv[i];
            const double xi = bx[i] - step;
            bx[i] = xi;
            dobj -= bc[i] * step;
            if (i == r) continue;
            const double k = cv[i] * inv;
            w[i] = std::max(w[i], std::max(k * k * wr, wMin));
            if (!marksAfter) s.markPositionWith(i, xi, blo[i], bup[i], btol[i]);
          }
        }
        uint64_t tu2_ = 0;
        if (timersOn()) {
          tu2_ = cycles();
          counters_.updateCycles[kUpdPrimalWeight] += tu2_ - tu1_;
        }
        if (marksAfter && !exactUpdate) s.markPositionsAt(ci, c, r, bx, blo, bup, btol);
        if (timersOn()) counters_.updateCycles[kUpdMarks] += cycles() - tu2_;
      } else if (exactUpdate) {
        for (int a = 0; a < c; ++a) {
          const int i = ci[a];
          const int v = head[i];
          const double step = thetaP * cv[i];
          x[v] -= step;
          dobj -= cost[v] * step;
          if (i == r) continue;
          const double k = cv[i] * inv;
          const double wi = w[i] - 2 * k * tv[i] + k * k * wr;
          w[i] = std::max(std::max(wi, k * k / pn2), wMin);
          if (!marksAfter) s.markPosition(i, tolP[v]);
        }
      } else {
        for (int a = 0; a < c; ++a) {
          const int i = ci[a];
          const int v = head[i];
          const double step = thetaP * cv[i];
          x[v] -= step;
          dobj -= cost[v] * step;
          if (i == r) continue;
          const double k = cv[i] * inv;
          w[i] = std::max(w[i], std::max(k * k * wr, wMin));
          if (!marksAfter) s.markPosition(i, tolP[v]);
        }
      }
      if (!posValid_) {
        uint64_t tu2_ = 0;
        if (timersOn()) {
          tu2_ = cycles();
          counters_.updateCycles[kUpdPrimalWeight] += tu2_ - tu1_;
        }
        if (marksAfter) s.markPositions(ci, c, r, tolP);
        if (timersOn()) counters_.updateCycles[kUpdMarks] += cycles() - tu2_;
      }
      s.objective += dobj;
      s.objective += s.cost[size_t(p)] * (bound - (posValid_ ? posX_[size_t(r)] : x[p]));
      x[p] = bound;
      x[q] += thetaP;
      s.objective += s.cost[size_t(q)] * thetaP;
      w[r] = std::max(wr * inv * inv, wMin);
    }
  }
}

// Basis change, factor update, the marks of the touched positions and the
// iteration counts.
void DualSimplex::changeBasis(const Pivot& P) {
  DualState& s = state_;
  const int r = P.r, p = P.p, q = P.q;
  const double delta = P.delta, logThetaP = P.logThetaP;
  const std::vector<int32_t>& flips = ratio_.flips();
  // Basis change.
  s.head[size_t(r)] = q;
  s.pos[size_t(q)] = r;
  s.pos[size_t(p)] = -1;
  s.status[size_t(q)] = kVarBasic;
  if (artCount_ != 0) releaseArtificial(q);
  s.status[size_t(p)] = s.lower[size_t(p)] == s.upper[size_t(p)] ? kVarFixed : delta < 0 ? kVarLower : kVarUpper;
  if (q < n_) elig_.setEligible(q, false);
  if (p < n_ && s.status[size_t(p)] != kVarFixed) elig_.setEligible(p, true);
  if (posValid_) {
    posX_[size_t(r)] = s.x[size_t(q)];
    posLower_[size_t(r)] = s.lower[size_t(q)];
    posUpper_[size_t(r)] = s.upper[size_t(q)];
    posTolP_[size_t(r)] = tolP_[size_t(q)];
    posCost_[size_t(r)] = s.cost[size_t(q)];
  }
  {
    CycleScope cs_(counters_.cycles[kCycEta]);
    factor_.update(r, q, alphaCol_);
  }
  counters_.dualDegenerate += ratio_.step() == 0;
  counters_.primalDegenerate += logThetaP == 0;
  counters_.flipIterations += !flips.empty();
  // Infeasibility of touched positions.
  {
    CycleScope ms_(counters_.extraCycles[kXMarks]);
    if (!flips.empty()) {
      const int32_t* const fi = flipCol_.index();
      if (posValid_) {
        for (int a = 0, c = flipCol_.count(); a < c; ++a) {
          const int i = fi[a];
          s.markPositionWith(i, posX_[size_t(i)], posLower_[size_t(i)], posUpper_[size_t(i)], posTolP_[size_t(i)]);
        }
      } else {
        for (int a = 0, c = flipCol_.count(); a < c; ++a) s.markPosition(fi[a], tolP_[size_t(s.head[size_t(fi[a])])]);
      }
    }
    s.markPosition(r, tolP_[size_t(q)]);
  }
  rho_.clear();
  alphaRow_.clear();
  alphaCol_.clear();
  tau_.clear();
  flipCol_.clear();
  ++solveIterations_;
  ++itersSinceRefactor_;
  ++itersSinceFresh_;
  ++counters_.iterations;
  if (phase1Active_) ++counters_.phase1Iterations;
  posCarry_ = posValid_;
}

// Stall detection (beers_lp_design.md, section 7): every window
// iterations without dual-objective gain or primal progress perturbs the
// tied nonbasics once; the second stall declines.
DualSimplex::LoopStep DualSimplex::checkStall(IterLoop& L) {
  DualState& s = state_;
  const Request& req = L.req;
  Result& res = L.res;
  const int nm = L.nm;
  const int window = L.window;
  int64_t& windowStart = L.windowStart;
  double& windowObj = L.windowObj;
  double& windowInfeas = L.windowInfeas;
  // Stall detection (beers_lp_design.md, section 7).
  if (solveIterations_ - windowStart >= window) {
    double infeasSum = 0;
    for (int32_t rr : s.infeasList) infeasSum += std::sqrt(s.infeasVal[size_t(rr)]);
    // Gain of the dual objective by the iterations only: cost shifts
    // (perturbations) move the incremental objective by amount * x_v,
    // which is not progress (nor regress) of the dual simplex.
    const double netObj = s.objective - shiftObjective_;
    const bool noGain = netObj - windowObj <= 1e-12 * std::max(1.0, std::fabs(s.objective));
    const bool noProgress = infeasSum >= 0.99 * windowInfeas;
    if (noGain && noProgress) {
      flushPositionX();
      posCarry_ = false;
      ++counters_.stalls;
      if (++stallCount_ >= 2 && !cfg_.standalone) {
        finish(res, Status::kUnreliable, Decline::kStall);
        return LoopStep::kReturn;
      }
      ++counters_.perturbations;
      for (int v = 0; v < nm; ++v) {
        const uint8_t st = s.status[size_t(v)];
        if (st != kVarLower && st != kVarUpper) continue;
        if (std::fabs(s.d[size_t(v)]) > tolD_[size_t(v)]) continue;
        const double u = drawUniform(v, 3);
        const double xi = (1 + u) * 1e-7 * (scale_[size_t(v)] + std::fabs(baseCost_[size_t(v)]));
        addShift(v, st == kVarLower ? xi : -xi, nullptr);
      }
    }
    windowStart = solveIterations_;
    windowObj = s.objective - shiftObjective_;
    windowInfeas = infeasSum;
  }
  (void)req;
  return LoopStep::kNext;
}

Result DualSimplex::iterate(const Request& req, Result res) {
  iterateEntry(req);
  DualState& s = state_;
  IterLoop L(req, res);
  L.nm = n_ + m_;
  L.hardCap = testIterationCap >= 0 ? testIterationCap : 50 * int64_t(L.nm) + 10000;
  L.window = std::max(cfg_.stallWindowMin, m_ / 20);
  L.windowObj = s.objective - shiftObjective_;
  cleanupRounds_ = 0;
  polishRounds_ = 0;
  polishing_ = false;
  freshRounds_ = 0;
  unboxedRounds_ = 0;
  degenerateSteps_ = 0;
  tieLadderEngaged_ = false;
  L.colNorm2 = lp_.colNorm2();
  flushPositionX();
  posValid_ = false;
  posCarry_ = false;
  for (;;) {
    if (passChecks(L) == LoopStep::kReturn) return res;
    Pivot P;
    LoopStep step = chooseRow(L, P);
    if (step == LoopStep::kReturn) return res;
    if (step == LoopStep::kContinue) continue;
    if (P.r < 0) {
      if (optimalityExit(L) == LoopStep::kReturn) return res;
      continue;
    }
    prepareRow(P);
    tieLadder(P);
    step = chooseColumn(L, P);
    if (step == LoopStep::kReturn) return res;
    if (step == LoopStep::kContinue) continue;
    step = ftranColumn(L, P);
    if (step == LoopStep::kReturn) return res;
    if (step == LoopStep::kContinue) continue;
    prepareUpdate(P);
    flipBounds();
    updateIterate(L, P);
    changeBasis(P);
    if (checkStall(L) == LoopStep::kReturn) return res;
  }
}

int DualSimplex::primalCleanup(const Request& req, bool boxedImpact) {
  CycleScope scope_(counters_.extraCycles[kXPrimalCleanup]);
  DualState& s = state_;
  ++counters_.primalCleanups;
  invalidateVerifyBase();
  const int nm = n_ + m_;
  const int maxIter = 10 * (m_ + 10);
  const double* const colNorm2 = lp_.colNorm2();
  const double impact = cfg_.cleanupImpact * std::max(1.0, std::fabs(lp_.offset() + s.objective));
  // Dantzig pricing without an anti-degeneracy measure: a run of zero
  // steps can circle a primal degenerate vertex until the iteration limit.
  // After kCleanupZeroRun of them in a row the engine's primal phase 2
  // takes over from the reached basis (its lazy bound perturbation acts
  // after primalPerturbAfter zero steps).
  int zeroRun = 0;
  for (int it = 0; it < maxIter; ++it) {
    if (zeroRun >= kCleanupZeroRun) {
      ++counters_.cleanupHandovers;
      pCandComplete_ = false;
      return primalPhase2(req);
    }
    if (faultPrimalCleanupAfter >= 0 && it >= faultPrimalCleanupAfter) {
      faultPrimalCleanupAfter = -1;  // one-shot test hook
      return 2;
    }
    if (solveIterations_ >= req.iterationLimit || stepWorkDue()) return 3;
    if (factor_.refactorReason() != RefactorReason::kNone || updateCapDue()) {
      if (!refactorAndRecompute(true)) return 1;
    }
    // Primal infeasibility (numerical) sends us back to the dual loop.
    for (int32_t r : s.infeasList)
      if (s.infeasVal[size_t(r)] > 0) return 2;
    // CHUZC (Dantzig on scaled infeasibility relative to the tolerance).
    int q = -1;
    double best = 0;
    for (int v = 0; v < nm; ++v) {
      const uint8_t st = s.status[size_t(v)];
      if (!varEligible(st)) continue;
      const bool boxed = s.upper[size_t(v)] - s.lower[size_t(v)] < kLpInf;
      const double dj = s.d[size_t(v)], tol = tolD_[size_t(v)] * (boxed ? 1.0 : unboxedTol());
      double viol = 0;
      if (st == kVarLower && dj < -tol)
        viol = -dj;
      else if (st == kVarUpper && dj > tol)
        viol = dj;
      else if (st == kVarFree && std::fabs(dj) > tol)
        viol = std::fabs(dj);
      // The exit's rule for boxed columns: a wrong sign against 0 whose
      // objective impact |d_j| * range exceeds cleanupImpact, also inside
      // tolD.
      else if (boxedImpact && boxed &&
               ((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0)) &&
               std::fabs(dj) * (s.upper[size_t(v)] - s.lower[size_t(v)]) > impact)
        viol = std::fabs(dj);
      if (viol > 0 && !rayExempt(v, dj)) {
        viol /= tol;
        if (viol > best) {
          best = viol;
          q = v;
        }
      }
    }
    if (q < 0) return 0;
    const double dir = s.d[size_t(q)] < 0 ? 1.0 : -1.0;  // x_q moves this way
    factor_.solveVariable(q, alphaCol_, SolveClass::kColumn);
    // Harris two-pass primal ratio test: x_B(theta) = x_B - theta*dir*alpha.
    // In the recovery chain's standalone step rows with |alpha| below the
    // pivot tolerance do not block: when only such rows block, the pivot
    // check below ends the cleanup and the solve declines.  Passed over,
    // the rows the step leaves beyond their bounds return the solve to the
    // dual loop (code 2), which pivots them out.
    const double rateMin = lastResort_ ? 1e-7 : 1e-9;
    const double* const av = alphaCol_.values();
    const int32_t* const ai = alphaCol_.index();
    const int ac = alphaCol_.count();
    double thetaMax = s.upper[size_t(q)] - s.lower[size_t(q)];  // bound flip
    for (int a = 0; a < ac; ++a) {
      const int i = ai[a];
      const double rate = dir * av[i];
      if (std::fabs(rate) <= rateMin) continue;
      const int v = s.head[size_t(i)];
      const double tol = tolP_[size_t(v)];
      double t;
      if (rate > 0) {
        if (!(s.lower[size_t(v)] > -kLpInf)) continue;
        t = (s.x[size_t(v)] - s.lower[size_t(v)] + tol) / rate;
      } else {
        if (!(s.upper[size_t(v)] < kLpInf)) continue;
        t = (s.x[size_t(v)] - s.upper[size_t(v)] - tol) / rate;
      }
      thetaMax = std::min(thetaMax, t);
    }
    if (!(thetaMax < kLpInf)) {
      if (noiseRay(q, dir) != 0 || exemptSmallPivot(q)) {
        alphaCol_.clear();
        continue;
      }
      alphaCol_.clear();
      return 1;  // unbounded direction: not expected in tree LPs
    }
    int r = -1;
    double bestAlpha = 0, theta = 0;
    for (int a = 0; a < ac; ++a) {
      const int i = ai[a];
      const double rate = dir * av[i];
      if (std::fabs(rate) <= rateMin) continue;
      const int v = s.head[size_t(i)];
      double t;
      if (rate > 0) {
        if (!(s.lower[size_t(v)] > -kLpInf)) continue;
        t = (s.x[size_t(v)] - s.lower[size_t(v)]) / rate;
      } else {
        if (!(s.upper[size_t(v)] < kLpInf)) continue;
        t = (s.x[size_t(v)] - s.upper[size_t(v)]) / rate;
      }
      if (t <= thetaMax && std::fabs(rate) > bestAlpha) {
        bestAlpha = std::fabs(rate);
        r = i;
        theta = std::max(t, 0.0);
      }
    }
    const double range = s.upper[size_t(q)] - s.lower[size_t(q)];
    if (r < 0 || range <= theta) {
      if (!(range < kLpInf)) {
        alphaCol_.clear();
        return 1;
      }
      // Bound flip of q: basis unchanged.
      const double step = dir * range;
      double obj = s.objective;  // Register accumulation
      for (int a = 0; a < ac; ++a) {
        const int i = ai[a];
        const int v = s.head[size_t(i)];
        s.x[size_t(v)] -= step * av[i];
        obj -= s.cost[size_t(v)] * step * av[i];
        s.markPosition(i, tolP_[size_t(v)]);
      }
      s.objective = obj;
      s.x[size_t(q)] += step;
      s.objective += s.cost[size_t(q)] * step;
      s.status[size_t(q)] = dir > 0 ? kVarUpper : kVarLower;
      alphaCol_.clear();
      ++solveIterations_;
      ++counters_.primalIterations;
      continue;
    }
    const double acr = av[r];
    if (std::fabs(acr) < 1e-7) {
      // Blocked only below the pivot tolerance: a zero-cost ray, or a
      // wrong sign within tolD (exemptSmallPivot)?
      if (noiseRay(q, dir) != 0 || exemptSmallPivot(q)) {
        alphaCol_.clear();
        continue;
      }
      alphaCol_.clear();
      return 1;
    }
    const int p = s.head[size_t(r)];
    // Row r of the tableau for the dual update and the DSE weights.
    rowRhs_.clear();
    rowRhs_.set(r, 1.0);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kRow);
    double wr = 0;
    {
      const double* const v = rho_.values();
      const int32_t* const idx = rho_.index();
      for (int a = 0, c = rho_.count(); a < c; ++a) wr += v[idx[a]] * v[idx[a]];
    }
    price(rho_);
    const double arq = alphaRow_[q];
    if (!(std::fabs(arq - acr) <= tol_.alphaConsistency * (1 + std::fabs(acr)))) {
      rho_.clear();
      alphaRow_.clear();
      alphaCol_.clear();
      factor_.flagAccuracyFailure();
      ++counters_.accuracyFailures;
      if (++accuracyFailuresThisSolve_ >= 3) return 1;
      continue;
    }
    factor_.solveColumn(rho_, tau_, SolveClass::kTau);
    // Primal update.
    const double step = dir * theta;
    double obj = s.objective;  // Register accumulation
    for (int a = 0; a < ac; ++a) {
      const int i = ai[a];
      const int v = s.head[size_t(i)];
      s.x[size_t(v)] -= step * av[i];
      obj -= s.cost[size_t(v)] * step * av[i];
    }
    s.objective = obj;
    const bool toLower = dir * acr > 0;
    const double bound = toLower ? s.lower[size_t(p)] : s.upper[size_t(p)];
    s.objective += s.cost[size_t(p)] * (bound - s.x[size_t(p)]);
    s.x[size_t(p)] = bound;
    s.x[size_t(q)] += step;
    s.objective += s.cost[size_t(q)] * step;
    // Dual update.
    const double thetaD = s.d[size_t(q)] / acr;
    {
      const double* const rv = alphaRow_.values();
      const int32_t* const ri = alphaRow_.index();
      for (int a = 0, c = alphaRow_.count(); a < c; ++a) s.d[size_t(ri[a])] -= thetaD * rv[ri[a]];
    }
    s.d[size_t(q)] = 0;
    s.d[size_t(p)] = -thetaD;
    // DSE weights (same basis-change formula as the dual iteration).
    {
      const double* const tv = tau_.values();
      double* const w = s.w.data();
      const double pn2 = p < n_ ? colNorm2[p] : 1.0;
      const double inv = 1.0 / acr;
      for (int a = 0; a < ac; ++a) {
        const int i = ai[a];
        if (i == r) continue;
        const double k = av[i] * inv;
        w[i] = std::max(std::max(w[i] - 2 * k * tv[i] + k * k * wr, k * k / pn2), tol_.weightMin);
      }
      w[r] = std::max(wr * inv * inv, tol_.weightMin);
    }
    s.head[size_t(r)] = q;
    s.pos[size_t(q)] = r;
    s.pos[size_t(p)] = -1;
    s.status[size_t(q)] = kVarBasic;
    if (artCount_ != 0) releaseArtificial(q);
    s.status[size_t(p)] = s.lower[size_t(p)] == s.upper[size_t(p)] ? kVarFixed : toLower ? kVarLower : kVarUpper;
    if (q < n_) elig_.setEligible(q, false);
    if (p < n_ && s.status[size_t(p)] != kVarFixed) elig_.setEligible(p, true);
    factor_.update(r, q, alphaCol_);
    for (int a = 0; a < ac; ++a) s.markPosition(ai[a], tolP_[size_t(s.head[size_t(ai[a])])]);
    rho_.clear();
    alphaRow_.clear();
    alphaCol_.clear();
    tau_.clear();
    ++solveIterations_;
    ++itersSinceRefactor_;
    ++itersSinceFresh_;
    ++counters_.primalIterations;
    zeroRun = theta == 0 ? zeroRun + 1 : 0;
  }
  return 1;
}

// ---------------------------------------------------------------------------
// Cost edits and primal phase 2.

void DualSimplex::setBaseCost(int j, double c) {
  const double old = baseCost_[size_t(j)];
  if (c == old) return;
  baseCost_[size_t(j)] = c;
  costNzDirty_ = true;
  if (perturbMagValid_ && size_t(j) < perturbMag_.size()) {
    perturbMagEntry(j);
    perturbCandValid_ = false;
  }
  if (!costEdited_[size_t(j)]) {
    costEdited_[size_t(j)] = 1;
    costEditList_.push_back(j);
  }
  if (vBaseValid_) {
    // The verified objective is sum base cost * verified value: keep it so
    // for the new cost; the column's reduced cost is rechecked fresh.
    CompSum o;
    o.s = vObj_;
    o.c = vObjC_;
    o.add(c * vX_[size_t(j)]);
    o.add(-old * vX_[size_t(j)]);
    vObj_ = o.s;
    vObjC_ = o.c;
    touchVar(j);
  }
}

int DualSimplex::applyCostEdits(const Edits& edits) {
  CycleScope scope_(counters_.primalCycles[kPrimCostEntry]);
  DualState& s = state_;
  for (int32_t v : pCand_) pInCand_[size_t(v)] = 0;
  pCand_.clear();
  auto addCand = [&](int v) {
    if (!pInCand_[size_t(v)]) {
      pInCand_[size_t(v)] = 1;
      pCand_.push_back(v);
    }
  };
  rowRhs_.clear();
  int changed = 0;
  auto one = [&](int j, double c) {
    if (unsigned(j) >= unsigned(n_) || !std::isfinite(c)) return;
    const double nc = c * scale_[size_t(j)];
    const double delta = nc - baseCost_[size_t(j)];
    if (delta == 0) return;
    // An outstanding shift or perturbation stays on top of the new
    // cost; an unshifted column takes the new cost exactly (old + delta can
    // miss it by an ulp, and shift membership is cost != base cost).
    const bool shifted = s.cost[size_t(j)] != baseCost_[size_t(j)];
    setBaseCost(j, nc);
    noteBoundCost(j);
    s.cost[size_t(j)] = shifted ? s.cost[size_t(j)] + delta : nc;
    s.objective += delta * s.x[size_t(j)];
    ++changed;
    if (s.status[size_t(j)] == kVarBasic) {
      // dc_B moves y by dy (dy^T B = dc_B) and every d_k by -dy^T a_k.
      rowRhs_.add(s.pos[size_t(j)], delta);
    } else {
      s.d[size_t(j)] += delta;  // fixed columns: d is lazy, as everywhere
      addCand(j);
    }
  };
  if (edits.colCost) {
    for (int j = 0; j < n_; ++j) one(j, edits.colCost[j]);
  } else {
    for (const CostEdit& e : edits.costs) one(int(e.index), e.cost);
  }
  if (rowRhs_.count() > 0 || !rowRhs_.indexed()) {
    factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
    price(rho_);
    if (vBaseValid_) {
      const int32_t* const ri = rho_.index();
      for (int a = 0, c = rho_.count(); a < c; ++a) touchDualRow(ri[a]);
    }
    const double* const av = alphaRow_.values();
    const int32_t* const ai = alphaRow_.index();
    for (int a = 0, c = alphaRow_.count(); a < c; ++a) {
      s.d[size_t(ai[a])] -= av[ai[a]];
      addCand(ai[a]);
    }
    alphaRow_.clear();
    rho_.clear();
  }
  rowRhs_.clear();
  return changed;
}

bool DualSimplex::phase2Violated(int v) const {
  // The dual loop's exit rule: tolD_v on boxed columns (dualFeasible),
  // unboxedCleanupTol * tolD_v without a finite opposite bound
  // (unboxedWrongSign).
  const DualState& s = state_;
  const uint8_t st = s.status[size_t(v)];
  if (!varEligible(st)) return false;
  const bool boxed = s.upper[size_t(v)] - s.lower[size_t(v)] < kLpInf;
  const double tol = tolD_[size_t(v)] * (boxed ? 1.0 : unboxedTol());
  const double dj = s.d[size_t(v)];
  return ((st == kVarLower && dj < -tol) || (st == kVarUpper && dj > tol) || (st == kVarFree && std::fabs(dj) > tol)) &&
         !rayExempt(v, dj);
}

bool DualSimplex::candidatesDualInfeasible() {
  for (int32_t v : pCand_)
    if (phase2Violated(v)) return true;
  return false;
}

int DualSimplex::cleanupPrimal(const Request& req) {
  primalFailReason_ = Decline::kDualInfeasibleAfterShift;
  if (costEditSolve_) {
    pCandComplete_ = false;  // shift removal moved reduced costs untracked
    return primalPhase2(req);
  }
  return primalCleanup(req);
}

bool DualSimplex::endPrimal(int code, Result& res) {
  switch (code) {
    case 0:
      return false;
    case 2:
      fixDualInfeasibility(true);
      return false;
    case 3:
      finish(res, Status::kIterationLimit, Decline::kNone);
      return true;
    case 4:
      proofKind_ = ProofKind::kExact;
      proofSkipLabel_ = false;
      finish(res, Status::kUnbounded, Decline::kNone);
      return true;
    case 5:
      finish(res, Status::kUnreliable, Decline::kUnprovenUnbounded);
      return true;
    case 6:
      finish(res, Status::kTimeLimit, Decline::kNone);
      return true;
    case 7:
      finish(res, Status::kInterrupted, Decline::kNone);
      return true;
    case 8:
      res.internalCap = true;
      finish(res, Status::kIterationLimit, Decline::kNone);
      return true;
    default:
      finish(res, Status::kUnreliable, primalFailReason_);
      return true;
  }
}

void DualSimplex::removeBoundPerturbation() {
  DualState& s = state_;
  colRhs_.clear();
  bool moved = false;
  for (size_t a = 0; a < pbVar_.size(); ++a) {
    const int v = pbVar_[a];
    const double tb = pbBound_[a];
    pbFlag_[size_t(v)] = 0;
    noteBoundCost(v);
    if (pbSide_[a] == 1)
      s.lower[size_t(v)] = tb;
    else
      s.upper[size_t(v)] = tb;
    touchVar(v);
    const uint8_t st = s.status[size_t(v)];
    if (st == kVarBasic) {
      s.markPosition(s.pos[size_t(v)], tolP_[size_t(v)]);
      continue;
    }
    // A nonbasic that left at its perturbed bound moves back to the true
    // one (same side, so its reduced cost keeps its sign).
    if ((pbSide_[a] == 1 && st == kVarLower) || (pbSide_[a] == 2 && st == kVarUpper)) {
      const double dx = tb - s.x[size_t(v)];
      s.x[size_t(v)] = tb;
      if (dx != 0) {
        s.objective += s.cost[size_t(v)] * dx;
        addColumnTo(v, dx, colRhs_);
        moved = true;
      }
    }
    if (s.lower[size_t(v)] == s.upper[size_t(v)] && st != kVarFixed) {
      s.status[size_t(v)] = kVarFixed;
      if (v < n_ && elig_.isEligible(v)) elig_.setEligible(v, false);
    }
  }
  pbVar_.clear();
  pbSide_.clear();
  pbBound_.clear();
  if (moved)
    applyColumnDelta(colRhs_);
  else
    colRhs_.clear();
}

int DualSimplex::rayCertificate(int q, double dir) {
  // The ray r (scaled): r_q = dir, r_head(i) = -dir alpha_i (alphaCol_).
  // Components at or below 1e-9 max |alpha| are dropped (as the ratio
  // tests do).  0: some kept component is blocked, or A r_x - r_s fails
  // the 1e-9 relative residual check; 1: c^T r < 0 beyond its rounding and
  // tolD_q (verifyUnbounded's improving test); 2: |c^T r| within
  // max(1e-9 sum |c_j r_j|, rayZeroFraction tolD_q), i.e. d_q = c^T r / dir
  // is zero up to noise; 0 otherwise as well.
  const DualState& s = state_;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  double* const act = actScratch_.data();
  double* const actAbs = actAbsScratch_.data();
  const double* const av = alphaCol_.values();
  const int32_t* const ai = alphaCol_.index();
  const int ac = alphaCol_.count();
  auto unblocked = [&](int v, double rv) {
    return rv > 0 ? !(s.upper[size_t(v)] < kLpInf) : !(s.lower[size_t(v)] > -kLpInf);
  };
  if (!unblocked(q, dir)) return 0;
  std::vector<double>& rx = refineScratch_;  // m scratch: logical components by row
  for (int i = 0; i < m_; ++i) rx[size_t(i)] = 0;
  long double cr = 0;
  double crAbs = 0, rmax = 1;
  for (int a = 0; a < ac; ++a) rmax = std::max(rmax, std::fabs(av[ai[a]]));
  auto structural = [&](int j, double rj) {
    cr += static_cast<long double>(baseCost_[size_t(j)]) * rj;
    crAbs += std::fabs(baseCost_[size_t(j)] * rj);
  };
  if (q < n_)
    structural(q, dir);
  else
    rx[size_t(q - n_)] = dir;
  for (int a = 0; a < ac; ++a) {
    const int i = ai[a];
    const double rate = dir * av[i];
    if (std::fabs(rate) <= 1e-9 * rmax) continue;
    const int v = s.head[size_t(i)];
    if (!unblocked(v, -rate)) {
      for (int k = 0; k < m_; ++k) rx[size_t(k)] = 0;
      return 0;
    }
    if (v < n_)
      structural(v, -rate);
    else
      rx[size_t(v - n_)] = -rate;
  }
  for (int i = 0; i < m_; ++i) act[i] = actAbs[i] = 0;
  auto addCol = [&](int j, double rj) {
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
      act[ri[e]] += cv[e] * rj;
      actAbs[ri[e]] += std::fabs(cv[e] * rj);
    }
  };
  if (q < n_) addCol(q, dir);
  for (int a = 0; a < ac; ++a) {
    const int i = ai[a];
    const double rate = dir * av[i];
    if (std::fabs(rate) <= 1e-9 * rmax) continue;
    const int v = s.head[size_t(i)];
    if (v < n_) addCol(v, -rate);
  }
  bool ok = true;
  for (int i = 0; i < m_; ++i) {
    const double res = act[i] - rx[size_t(i)];
    if (std::fabs(res) > 1e-9 * (actAbs[i] + std::fabs(rx[size_t(i)]) + 1e-300)) ok = false;
    rx[size_t(i)] = 0;
  }
  if (!ok) return 0;
  const double c = double(cr);
  const double tq = tolD_[size_t(q)];
  if (c < 0 && -c > 1e-9 * crAbs && -c > tq) return 1;
  if (std::fabs(c) <= std::max(1e-9 * crAbs, cfg_.rayZeroFraction * tq)) return 2;
  return 0;
}

void DualSimplex::refineDuals() {
  dualRefineSteps_ = 2;
  recomputeDuals(false);
  dualRefineSteps_ = 0;
  ++noiseRefines_;
  ++counters_.dualRefines;
}

int DualSimplex::noiseRay(int q, double dir) {
  // An unblocked primal direction.  A zero-cost ray (certificate 2)
  // says d_q is noise of y's forward error (ill-conditioned bases with
  // large y): the duals are recomputed with
  // iterative refinement (1: the caller re-prices; one refinement step
  // takes such d_q from ~100 tolD to ~1e-9 tolD).  After maxNoiseRefines
  // refinements in a solve, a d_q within tolD (only the unboxed cleanup
  // threshold of 0.01 tolD flags it) is exempted for the rest of the solve
  // (2); beyond tolD the refinements continue up to 4 x maxNoiseRefines.
  // 0: not a zero-cost ray, or out of refinements (the caller's
  // unboundedness / decline path).
  if (!cfg_.rayExemptOn || rayCertificate(q, dir) != 2) return 0;
  const bool within = std::fabs(state_.d[size_t(q)]) <= tolD_[size_t(q)];
  if (noiseRefines_ >= cfg_.maxNoiseRefines && within) return exemptRay(q, dir) ? 2 : 0;
  if (noiseRefines_ >= 4 * std::max(1, cfg_.maxNoiseRefines)) return 0;
  refineDuals();
  return 1;
}

bool DualSimplex::exemptSmallPivot(int q) {
  // The only improving pivots of q are below the pivot tolerance, which
  // every simplex pivot test treats as zero (the dual ratio test's
  // pivotAbs, the update's updatePivot).  They come from columns that are
  // near-dependent up to the rounding of the input data: on the
  // lambda-cleanup LPs of neos-3754480-nidda two lambda columns are
  // negatives of each other to 3e-11, so B^-1 a_q has entries of 5e-9 and
  // d_q = -1.35e-9 (0.027 tolD).  Pivoting there needs x_q ~ 1e7 and gains
  // objective only through that rounding residue; the standard solver
  // stops at the same point (objective equal to 1e-12 on 60 of 60 dumped
  // declines).  Within tolD the point is optimal by the solver's own
  // criterion, so the tighter unboxed rule stops asking for q.
  if (!cfg_.rayExemptOn || !(std::fabs(state_.d[size_t(q)]) <= tolD_[size_t(q)])) return false;
  exemptRay(q, 0);
  ++counters_.smallPivotExempts;
  return true;
}

bool DualSimplex::exemptRay(int q, double dir) {
  (void)dir;
  const double dq = state_.d[size_t(q)];
  if (rayExemptTol_[size_t(q)] == 0) rayExemptList_.push_back(q);
  rayExemptTol_[size_t(q)] = tolD_[size_t(q)];
  ++counters_.rayExempts;
  return true;
}

bool DualSimplex::unboundedPointFeasible() {
  // The current point is primal feasible, fresh, in original units (the
  // checks of verifyFullPass's primal part).
  const DualState& s = state_;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  constexpr double kU = 1.1102230246251565e-16;
  double* const act = actScratch_.data();
  double* const actAbs = actAbsScratch_.data();
  for (int i = 0; i < m_; ++i) act[i] = actAbs[i] = 0;
  bool ok = true;
  for (int j = 0; j < n_ && ok; ++j) {
    const double xj = s.x[size_t(j)];
    ok = !outside(xj, s.lower[size_t(j)], s.upper[size_t(j)], tolP_[size_t(j)]);
    if (xj == 0) continue;
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
      act[ri[e]] += cv[e] * xj;
      actAbs[ri[e]] += std::fabs(cv[e] * xj);
    }
  }
  for (int i = 0; i < m_ && ok; ++i) {
    const int v = n_ + i;
    const double tol = tolP_[size_t(v)] + double(rowNnz_[size_t(i)] + 64) * kU * actAbs[i];
    ok = !outside(act[i], s.lower[size_t(v)], s.upper[size_t(v)], tol);
  }
  return ok;
}

bool DualSimplex::verifyUnbounded(int q, double dir) {
  // (1) The current point is primal feasible (unboundedPointFeasible).
  if (!unboundedPointFeasible()) return false;
  // (2) + (3): the ray is unblocked, a recession direction and strictly
  // improving (rayCertificate).
  if (rayCertificate(q, dir) != 1) return false;
  // (4) the same ray certified exactly, or within the rounding of its rows
  // (kept for the recovery chain's tolerance claim).
  return certifyRay(q, dir);
}

void DualSimplex::rayFromColumn(int q, double dir, const IndexedVector& alpha, std::vector<int32_t>& support) {
  // r_q = dir, r_head(i) = -dir alpha_i (structurals only; a logical's
  // component is its row's activity (A r)_i by definition), components at
  // or below 1e-9 max |alpha| dropped as in rayCertificate.
  const DualState& s = state_;
  const double* const av = alpha.values();
  const int32_t* const ai = alpha.index();
  const int ac = alpha.count();
  for (int32_t j : support) primalRay_[size_t(j)] = 0;
  support.clear();
  double rmax = 1;
  for (int a = 0; a < ac; ++a) rmax = std::max(rmax, std::fabs(av[ai[a]]));
  if (q < n_) {
    primalRay_[size_t(q)] = dir;
    support.push_back(q);
  }
  for (int a = 0; a < ac; ++a) {
    const int i = ai[a];
    const double rate = dir * av[i];
    if (std::fabs(rate) <= 1e-9 * rmax) continue;
    const int v = s.head[size_t(i)];
    if (v < n_ && v != q) {
      primalRay_[size_t(v)] = -rate;
      support.push_back(v);
    }
  }
}

int DualSimplex::checkRay(int q, const std::vector<int32_t>& support) {
  // The structural part r of the ray (primalRay_ on support, scaled units)
  // in exact arithmetic (ExactSum): every r_j moves towards an infinite
  // bound and c^T r < 0, else 0.  Then every row activity (A r)_i whose
  // exact sign moves the row's logical towards a finite bound (0 on a row
  // bounded on both sides) is a residue: none, 1 (exact); each within
  // gamma_k sum_j |a_ij r_j| (k the row's terms on the support, gamma_k =
  // k u / (1 - k u), the a-priori rounding bound of evaluating the row's
  // activity in double precision), with c^T r below -max(1e-9 sum |c_j
  // r_j|, tolD_q), 2 (tolerance); otherwise 3 when no sign was
  // undecidable (a refined ray may pass), else 0.  Scaling is by powers
  // of two: every ratio here is that of the original data.
  const DualState& s = state_;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  constexpr double kU = 1.1102230246251565e-16;
  auto blocked = [&](int v, double rv) { return rv > 0 ? s.upper[size_t(v)] < kLpInf : s.lower[size_t(v)] > -kLpInf; };
  ExactSum sum;
  double costAbs = 0;
  for (int32_t j : support) {
    const double rj = primalRay_[size_t(j)];
    if (blocked(j, rj)) return 0;
    sum.addProduct(baseCost_[size_t(j)], rj);
    costAbs += std::fabs(baseCost_[size_t(j)] * rj);
  }
  if (sum.sign() != -1) return 0;
  const double cost = sum.value();
  // Row activities: terms grouped by row.
  std::vector<RayTerm>& terms = rayTerms_;
  terms.clear();
  for (int32_t j : support)
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) terms.push_back({ri[e], cv[e], primalRay_[size_t(j)]});
  std::sort(terms.begin(), terms.end(), [](const RayTerm& x, const RayTerm& y) { return x.row < y.row; });
  bool exact = true, within = true;
  for (size_t k = 0; k < terms.size();) {
    const int32_t i = terms[k].row;
    sum.clear();
    double absSum = 0;
    int count = 0;
    for (; k < terms.size() && terms[k].row == i; ++k) {
      sum.addProduct(terms[k].a, terms[k].r);
      absSum += std::fabs(terms[k].a * terms[k].r);
      ++count;
    }
    const int sg = sum.sign();
    if (sg == 2) return 0;
    if (sg == 0 || !blocked(n_ + i, double(sg))) continue;
    exact = false;
    // The computed absSum may exceed the exact one by count u of itself:
    // the bound is taken at its low end.
    const double gamma = double(count) * kU / (1 - double(count) * kU);
    if (!(std::fabs(sum.value()) <= gamma * (1 - double(count) * kU) * absSum)) within = false;
  }
  if (exact) return 1;
  if (within && -cost > std::max(1e-9 * costAbs, tolD_[size_t(q)])) return 2;
  return 3;
}

bool DualSimplex::refineRayColumn(int q, IndexedVector& alpha) {
  // One step of iterative refinement of alpha = B^{-1} a_q (by position):
  // the residual a_q - B alpha by row in exact arithmetic, rounded once,
  // then alpha += B^{-1} residual.  B's columns are a_j for structurals,
  // -e_i for the logical of row i.  false: a residual not finite.
  const DualState& s = state_;
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  std::vector<RayTerm>& terms = rayTerms_;
  terms.clear();
  auto addColumn = [&](int v, double coef) {
    if (v < n_) {
      for (int32_t e = cs[v]; e < cs[v + 1]; ++e) terms.push_back({ri[e], cv[e], coef});
    } else {
      terms.push_back({int32_t(v - n_), -1.0, coef});
    }
  };
  addColumn(q, 1.0);
  const double* const av = alpha.values();
  const int32_t* const ai = alpha.index();
  for (int a = 0, c = alpha.count(); a < c; ++a)
    if (std::fabs(av[ai[a]]) > kCancelled) addColumn(s.head[size_t(ai[a])], -av[ai[a]]);
  std::sort(terms.begin(), terms.end(), [](const RayTerm& x, const RayTerm& y) { return x.row < y.row; });
  IndexedVector& rhs = rayRhs_;
  IndexedVector& delta = rayDelta_;
  rhs.setup(m_, 1.0);
  delta.setup(m_, 1.0);
  ExactSum sum;
  double resMax = 0;
  for (size_t k = 0; k < terms.size();) {
    const int32_t i = terms[k].row;
    sum.clear();
    for (; k < terms.size() && terms[k].row == i; ++k) sum.addProduct(terms[k].a, terms[k].r);
    if (sum.sign() == 2) return false;
    const double res = sum.value();
    if (!std::isfinite(res)) return false;
    if (res != 0) rhs.set(i, res);
    resMax = std::max(resMax, std::fabs(res));
  }
  // The residual is of the order of the rounding of alpha, below the
  // solves' drop tolerance: it is solved scaled to a largest entry in
  // [1, 2) by a power of two (exact both ways).
  int ex = 0;
  if (resMax > 0) std::frexp(resMax, &ex);
  const double up = std::ldexp(1.0, 1 - ex), down = std::ldexp(1.0, ex - 1);
  if (!(up > 0 && down > 0 && std::isfinite(up) && std::isfinite(down))) return false;
  {
    double* const rv = rhs.values();
    const int32_t* const rix = rhs.index();
    for (int a = 0, c = rhs.count(); a < c; ++a) rv[rix[a]] *= up;
  }
  if (rhs.count() == 0) return true;
  factor_.solveColumn(rhs, delta, SolveClass::kOther);
  const double* const dv = delta.values();
  if (delta.indexed()) {
    const int32_t* const di = delta.index();
    for (int a = 0, c = delta.count(); a < c; ++a) alpha.add(di[a], dv[di[a]] * down);
  } else {
    for (int i = 0; i < m_; ++i) alpha.add(i, dv[i] * down);
  }
  rhs.clear();
  delta.clear();
  return true;
}

bool DualSimplex::certifyRay(int q, double dir) {
  // rayCertificate accepts residuals of 1e-9 relative, so a ray of an
  // ill-conditioned basis can pass on an LP that is bounded.  Here the
  // ray's structural part (scaled units) is checked by checkRay in exact
  // arithmetic.  Exact (1): Unbounded with this ray (Result::proof kExact).
  // A float ray rarely satisfies an equality row exactly: its residue there
  // is at least the rounding of its own components.  Otherwise B^{-1} a_q
  // is refined (refineRayColumn, at most kMaxRayRefines steps) and the ray
  // rebuilt and checked again; exact after a refinement is kExact as well.
  // A ray whose residues are all within the rounding bound of their rows
  // (2) is kept for the recovery chain's tolerance claim
  // (toleranceRay_; DualSimplex::recover): false, as for a ray that fails.
  // Exported in original units (primalRay).
  hasPrimalRay_ = false;
  primalRay_.assign(size_t(n_), 0.0);
  std::vector<int32_t>& support = raySupport_;
  support.clear();
  // B^{-1} a_q, copied into an always indexed vector (alphaCol_ leaves
  // indexed mode when dense).
  IndexedVector& alpha = rayAlpha_;
  alpha.setup(m_, 1.0);
  {
    const double* const av = alphaCol_.values();
    if (alphaCol_.indexed()) {
      const int32_t* const ai = alphaCol_.index();
      for (int a = 0, c = alphaCol_.count(); a < c; ++a) alpha.set(ai[a], av[ai[a]]);
    } else {
      for (int i = 0; i < m_; ++i) alpha.set(i, av[i]);
    }
  }
  rayFromColumn(q, dir, alpha, support);
  int verdict = checkRay(q, support);
  if (verdict == 3) {
    for (int step = 0; step < kMaxRayRefines && verdict == 3; ++step) {
      if (!refineRayColumn(q, alpha)) {
        verdict = 0;
        break;
      }
      ++counters_.rayRefines;
      rayFromColumn(q, dir, alpha, support);
      verdict = checkRay(q, support);
    }
  }
  alpha.clear();
  if (verdict != 1 && verdict != 2) {
    for (int32_t j : support) primalRay_[size_t(j)] = 0;
    return false;
  }
  for (int32_t j : support) primalRay_[size_t(j)] *= scale_[size_t(j)];
  if (verdict == 2) {
    // Kept with the basis it was found at until the solve ends (a later
    // attempt of the chain may replace it): recover() claims it only if no
    // attempt answers.
    toleranceRay_ = true;
    toleranceRayValue_ = primalRay_;
    basisFromStatus(state_.status.data(), toleranceRayBasis_);
    ++counters_.toleranceRays;
    return false;
  }
  hasPrimalRay_ = true;
  return true;
}

bool DualSimplex::primalRay(std::vector<double>& ray) const {
  if (!hasPrimalRay_) {
    ray.clear();
    return false;
  }
  ray = primalRay_;
  return true;
}

// The primal phase 2 run's candidate set (variables violating their
// reduced-cost sign, maintained over the run), its rejected entering
// candidates and the Devex reference weights (stamped by run).
inline void DualSimplex::primalAddCand(int v) {
  if (!pInCand_[size_t(v)]) {
    pInCand_[size_t(v)] = 1;
    pCand_.push_back(v);
  }
}

void DualSimplex::primalRebuild() {
  DualState& s = state_;
  const int nm = n_ + m_;
  for (int32_t v : pCand_) pInCand_[size_t(v)] = 0;
  pCand_.clear();
  // The full test only on the variables wrongSignBits flags (every
  // violation beyond a tolerance >= 0 is wrong-signed against 0), in
  // ascending order: the same list.
  const uint8_t* const st = s.status.data();
  const double* const d = s.d.data();
  const bool all = !(unboxedTol() >= 0) || !(tol_.dual >= 0);
  for (int v0 = 0; v0 < nm; v0 += 64) {
    uint64_t b = scanBits(st + v0, d + v0, std::min(64, nm - v0), all);
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      if (phase2Violated(v)) primalAddCand(v);
    }
  }
  ++counters_.primalRebuilds;
}

inline void DualSimplex::primalClearRejected() {
  for (int32_t v : pRejList_) pRej_[size_t(v)] = 0;
  pRejList_.clear();
}

inline double DualSimplex::primalWeight(int v) const {
  return pwStamp_[size_t(v)] == pwRun_ ? pWeight_[size_t(v)] : 1.0;
}

inline void DualSimplex::primalSetWeight(int v, double w) {
  pWeight_[size_t(v)] = w;
  pwStamp_[size_t(v)] = pwRun_;
}

// Limits, the refactor trigger and the primal-infeasibility exit at the
// top of every primal iteration.
DualSimplex::LoopStep DualSimplex::primalChecks(PrimalLoop& L) {
  DualState& s = state_;
  const Request& req = L.req;
  int& code = L.code;
  const int64_t maxIter = L.maxIter;
  const int64_t runIt = L.runIt;
  if (solveIterations_ >= req.iterationLimit || stepWorkDue()) {
    code = 3;
    return LoopStep::kReturn;
  }
  if (req.poll && req.poll(req.pollData, solveIterations_)) {
    code = 7;
    return LoopStep::kReturn;
  }
  if ((runIt & 15) == 15) {
    if (req.interrupt && req.interrupt->load(std::memory_order_relaxed)) {
      code = 7;
      return LoopStep::kReturn;
    }
    if (req.timeLimit < kLpInf &&
        std::chrono::duration<double>(std::chrono::steady_clock::now() - solveStart_).count() > req.timeLimit) {
      code = 6;
      return LoopStep::kReturn;
    }
  }
  if (runIt >= maxIter) {
    code = 8;
    return LoopStep::kReturn;
  }
  if (factor_.refactorReason() != RefactorReason::kNone || updateCapDue()) {
    if (!refactorAndRecompute(true)) {
      primalFailReason_ = Decline::kNoFactor;
      code = 1;
      return LoopStep::kReturn;
    }
    primalRebuild();  // d recomputed from scratch
  }
  // Primal infeasibility (numerical, or a recompute) sends us back to the
  // dual loop.
  bool infeasible = false;
  for (int32_t r : s.infeasList)
    if (s.infeasVal[size_t(r)] > 0) {
      infeasible = true;
      break;
    }
  if (infeasible) {
    code = 2;
    return LoopStep::kReturn;
  }
  return LoopStep::kNext;
}

// Pricing over the candidate set (P.q; none: the run ends).
DualSimplex::LoopStep DualSimplex::primalPrice(PrimalLoop& L, PrimalPivot& P) {
  DualState& s = state_;
  const Request& req = L.req;
  int& code = L.code;
  // Pricing over the candidate set (lazily compacted).
  int& q = P.q;
  {
    CycleScope ps_(counters_.primalCycles[kPrimPricing]);
    double best = 0;
    size_t k = 0;
    const bool exempt = !rayExemptList_.empty();  // Else the branch-free test
    const Phase2Test violated{s.status.data(), s.lower.data(), s.upper.data(), tolD_.data(), unboxedTol()};
    for (size_t a = 0; a < pCand_.size(); ++a) {
      const int v = pCand_[a];
      const double dj = s.d[size_t(v)];
      if (!(exempt ? phase2Violated(v) : violated(v, dj))) {
        pInCand_[size_t(v)] = 0;
        continue;
      }
      pCand_[k++] = v;
      if (pRej_[size_t(v)]) continue;
      const double score = cfg_.primalPricing == 1 ? dj * dj / primalWeight(v) : std::fabs(dj) / tolD_[size_t(v)];
      if (score > best || (score == best && v < q)) {
        best = score;
        q = v;
      }
    }
    pCand_.resize(k);
  }
  if (q < 0) {
    // Only candidates whose pivots were below the pivot tolerance are left
    // (primalPivotRow): the run ends there when each one's wrong sign is
    // within tolD (exemptSmallPivot), else it declines.
    bool rejected = false;
    for (int32_t v : pRejList_)
      if (phase2Violated(v) && !exemptSmallPivot(v)) rejected = true;
    if (rejected) {
      primalFailReason_ = Decline::kPivotRejected;
      code = 1;
    } else {
      code = 0;
    }
    return LoopStep::kReturn;
  }
  (void)req;
  return LoopStep::kNext;
}

// FTRAN a_q and the Harris two-pass ratio test with the lazy bound
// perturbation of degenerate blockers (P.dir, P.r, P.theta).
void DualSimplex::primalRatio(PrimalLoop& L, PrimalPivot& P) {
  DualState& s = state_;
  const int q = P.q;
  const int zeroSteps = L.zeroSteps;
  const double dir = P.dir = s.d[size_t(q)] < 0 ? 1.0 : -1.0;  // x_q moves this way
  {
    CycleScope fs_(counters_.primalCycles[kPrimFtran]);
    factor_.solveVariable(q, alphaCol_, SolveClass::kColumn);
  }
  const double* const av = alphaCol_.values();
  const int32_t* const ai = alphaCol_.index();
  const int ac = alphaCol_.count();
  // Harris two-pass ratio test on x_B(theta) = x_B - theta dir alpha with
  // the lazy bound perturbation of degenerate blockers.
  int& r = P.r;
  double& theta = P.theta;
  {
    CycleScope rs_(counters_.primalCycles[kPrimRatio]);
    const bool perturbNow = cfg_.primalPerturb && zeroSteps >= cfg_.primalPerturbAfter;
    double thetaMax = s.upper[size_t(q)] - s.lower[size_t(q)];  // bound flip
    // Pass 1 keeps the blocking candidates (position, exact ratio) so
    // pass 2 scans only them (same expressions, same results).
    if (prPos_.size() < size_t(ac)) {
      prPos_.resize(size_t(ac));
      prT_.resize(size_t(ac));
      prRate_.resize(size_t(ac));
      prTol_.resize(size_t(ac));
    }
    int32_t* const cPos = prPos_.data();
    double* const cT = prT_.data();
    double* const cRate = prRate_.data();
    int nc = 0;
    const int32_t* const head = s.head.data();
    double* const lo = s.lower.data();
    double* const up = s.upper.data();
    const double* const xv = s.x.data();
    const double* const tolP = tolP_.data();
    // Two forms of pass 1 with the same expressions, the same
    // candidate order and the same perturbation draws (bitwise).  Where
    // the rate's sign changes often along alpha (the side, the finiteness
    // and the tiny-rate tests then mispredict), two out-of-line loops: A
    // keeps the blocking candidates without a data-dependent branch and
    // lists the degenerate ones the lazy perturbation moves (perturbed here
    // afterwards in scan order, their gaps recomputed from the moved
    // bound); B divides.  Elsewhere the branching scan below is cheaper.
    // The branch-free form counts the sign changes; it runs while they
    // exceed 0.4 per entry (where it starts to pay) and on every
    // 16th scan to re-measure.
    // In the recovery chain's standalone step rows with |alpha| below the
    // pivot tolerance do not block (as in primalCleanup); only the
    // branching scan has that threshold.
    int signChanges = 0;
    const bool branchFree = (prBranchFree_ || (++prScans_ & 15) == 0) && !lastResort_;
    const double rateMin = lastResort_ ? 1e-7 : 1e-9;
    if (branchFree) {
      if (prPert_.size() < size_t(ac)) prPert_.resize(size_t(ac));
      int np = 0;
      nc = primalRatioCandidates(ac, ai, av, dir, head, lo, up, xv, tolP, perturbNow, pbFlag_.data(), cPos, cRate, cT,
                                 prTol_.data(), prPert_.data(), np, signChanges);
      for (int k = 0; k < np; ++k) {
        const int c = prPert_[size_t(k)];
        const int v = head[cPos[c]];
        const double tol = tolP[v];
        const double u = double(nextRandom(rng_) >> 11) * (1.0 / 9007199254740992.0);
        pbFlag_[size_t(v)] = 1;
        pbVar_.push_back(v);
        noteBoundCost(v);
        if (cRate[c] > 0) {
          pbSide_.push_back(1);
          pbBound_.push_back(lo[v]);
          lo[v] -= (1 + u) * cfg_.primalPerturbScale * tol;
          cT[c] = xv[v] - lo[v];
        } else {
          pbSide_.push_back(2);
          pbBound_.push_back(up[v]);
          up[v] += (1 + u) * cfg_.primalPerturbScale * tol;
          cT[c] = xv[v] - up[v];
        }
        touchVar(v);
        ++counters_.boundPerturbations;
      }
      thetaMax = primalRatioBound(nc, cRate, cT, prTol_.data(), thetaMax);
    } else {
      for (int a = 0; a < ac; ++a) {
        const int i = ai[a];
        const double rate = dir * av[i];
        if (std::fabs(rate) <= rateMin) continue;
        const int v = head[i];
        const double tol = tolP[v];
        double t;
        if (rate > 0) {
          if (!(lo[v] > -kLpInf)) continue;
          if (perturbNow && !pbFlag_[size_t(v)] && xv[v] - lo[v] <= tol) {
            const double u = double(nextRandom(rng_) >> 11) * (1.0 / 9007199254740992.0);
            pbFlag_[size_t(v)] = 1;
            pbVar_.push_back(v);
            noteBoundCost(v);
            pbSide_.push_back(1);
            pbBound_.push_back(lo[v]);
            lo[v] -= (1 + u) * cfg_.primalPerturbScale * tol;
            touchVar(v);
            ++counters_.boundPerturbations;
          }
          t = (xv[v] - lo[v] + tol) / rate;
          cT[nc] = (xv[v] - lo[v]) / rate;
        } else {
          if (!(up[v] < kLpInf)) continue;
          if (perturbNow && !pbFlag_[size_t(v)] && up[v] - xv[v] <= tol) {
            const double u = double(nextRandom(rng_) >> 11) * (1.0 / 9007199254740992.0);
            pbFlag_[size_t(v)] = 1;
            pbVar_.push_back(v);
            noteBoundCost(v);
            pbSide_.push_back(2);
            pbBound_.push_back(up[v]);
            up[v] += (1 + u) * cfg_.primalPerturbScale * tol;
            touchVar(v);
            ++counters_.boundPerturbations;
          }
          t = (xv[v] - up[v] - tol) / rate;
          cT[nc] = (xv[v] - up[v]) / rate;
        }
        cPos[nc] = i;
        cRate[nc] = std::fabs(rate);
        ++nc;
        thetaMax = std::min(thetaMax, t);
      }
    }
    if (branchFree) prBranchFree_ = 5 * int64_t(signChanges) > 2 * int64_t(ac);
    double bestAlpha = 0;
    if (thetaMax < kLpInf) {
      for (int c = 0; c < nc; ++c) {
        const double t = cT[c];
        if (t <= thetaMax && cRate[c] > bestAlpha) {
          bestAlpha = cRate[c];
          r = cPos[c];
          theta = std::max(t, 0.0);
        }
      }
    }
  }
}

// No blocking basic: the bound flip of q, or the ray (noise exemption,
// one retry from a fresh factor, then the unbounded claim).
DualSimplex::LoopStep DualSimplex::primalFlipOrRay(PrimalLoop& L, PrimalPivot& P) {
  DualState& s = state_;
  const Request& req = L.req;
  int& code = L.code;
  bool& unboundedRetried = L.unboundedRetried;
  int& unboundedQ = L.unboundedQ;
  double& unboundedDir = L.unboundedDir;
  int64_t& runIt = L.runIt;
  const int q = P.q, r = P.r;
  const double dir = P.dir, theta = P.theta;
  const double* const av = alphaCol_.values();
  const int32_t* const ai = alphaCol_.index();
  const int ac = alphaCol_.count();
  const double range = s.upper[size_t(q)] - s.lower[size_t(q)];
  if (r < 0 && !(range < kLpInf)) {
    // No blocking bound: a zero-cost ray (noise wrong sign) is exempted;
    // otherwise once more from a fresh factor, then the ray.
    if (const int nr = noiseRay(q, dir)) {
      alphaCol_.clear();
      if (nr == 1) primalRebuild();  // d recomputed (refined)
      return LoopStep::kContinue;
    }
    if (!unboundedRetried) {
      unboundedRetried = true;
      alphaCol_.clear();
      factor_.flagAccuracyFailure();
      return LoopStep::kContinue;
    }
    unboundedQ = q;
    unboundedDir = dir;
    code = 4;  // verified after the bound perturbation is removed
    return LoopStep::kReturn;
  }
  if (r < 0 || range <= theta) {
    // Bound flip of q: basis unchanged, reduced costs unchanged.
    CycleScope us_(counters_.primalCycles[kPrimUpdate]);
    const double step = dir * range;
    // The verification touches (touchPositions, then q) in the same
    // pass, in the same order.
    const bool touch = vBaseValid_;
    const int32_t* const head = s.head.data();
    double* const xv = s.x.data();
    const double* const lo = s.lower.data();
    const double* const up = s.upper.data();
    const double* const cost = s.cost.data();
    const double* const tolP = tolP_.data();
    double* const iv = s.infeasVal.data();
    uint8_t* const inList = s.inList.data();
    const uint8_t* const vflag = touch ? vVarFlag_.data() : nullptr;
    double obj = s.objective;  // Register accumulation
    for (int a = 0; a < ac; ++a) {
      const int i = ai[a];
      const int v = head[i];
      if (touch && !vflag[v]) touchVar(v);
      const double xi = xv[v] - step * av[i];
      xv[v] = xi;
      obj -= cost[v] * step * av[i];
      const double viol = DualState::violation(xi, lo[v], up[v], tolP[v]);
      iv[i] = viol * viol;
      if (viol > 0 && !inList[i]) {
        inList[i] = 1;
        s.infeasList.push_back(i);
      }
    }
    s.objective = obj;
    touchVar(q);
    s.x[size_t(q)] = dir > 0 ? s.upper[size_t(q)] : s.lower[size_t(q)];
    s.objective += s.cost[size_t(q)] * step;
    s.status[size_t(q)] = dir > 0 ? kVarUpper : kVarLower;
    alphaCol_.clear();
    ++solveIterations_;
    ++runIt;
    ++counters_.primalIterations;
    ++counters_.primalPhase2Iterations;
    ++counters_.primalFlips;
    return LoopStep::kContinue;
  }
  (void)req;
  return LoopStep::kNext;
}

// The pivot: tiny-pivot handling, BTRAN e_r with the exact weight, PRICE
// and the alpha consistency check (P.acr, P.p, P.wr).
DualSimplex::LoopStep DualSimplex::primalPivotRow(PrimalLoop& L, PrimalPivot& P) {
  DualState& s = state_;
  const Request& req = L.req;
  int& code = L.code;
  const int q = P.q, r = P.r;
  const double dir = P.dir;
  const double* const av = alphaCol_.values();
  const double acr = P.acr = av[r];
  if (std::fabs(acr) < 1e-7) {
    // Blocked only by entries below the pivot tolerance (tiny alpha at a
    // huge theta): with those dropped the
    // direction is a zero-cost ray -> d_q is noise (refine / exempt).
    if (const int nr = noiseRay(q, dir)) {
      alphaCol_.clear();
      if (nr == 1) primalRebuild();
      return LoopStep::kContinue;
    }
  }
  if (std::fabs(acr) < 1e-7 && pRejList_.size() < 8) {
    // Another entering candidate first (the run declined here).
    alphaCol_.clear();
    pRej_[size_t(q)] = 1;
    pRejList_.push_back(q);
    return LoopStep::kContinue;
  }
  if (std::fabs(acr) < 1e-7) {
    alphaCol_.clear();
    if (exemptSmallPivot(q)) return LoopStep::kContinue;
    primalFailReason_ = Decline::kPivotRejected;
    code = 1;
    return LoopStep::kReturn;
  }
  const int p = P.p = s.head[size_t(r)];
  double& wr = P.wr;
  {
    CycleScope bs_(counters_.primalCycles[kPrimBtranPrice]);
    rowRhs_.clear();
    rowRhs_.set(r, 1.0);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kRow);
    const double* const v = rho_.values();
    const int32_t* const idx = rho_.index();
    for (int a = 0, c = rho_.count(); a < c; ++a) wr += v[idx[a]] * v[idx[a]];
    price(rho_);
  }
  const double arq = alphaRow_[q];
  if (!(std::fabs(arq - acr) <= tol_.alphaConsistency * (1 + std::fabs(acr)))) {
    rho_.clear();
    alphaRow_.clear();
    alphaCol_.clear();
    factor_.flagAccuracyFailure();
    ++counters_.accuracyFailures;
    if (++accuracyFailuresThisSolve_ >= 3) {
      primalFailReason_ = Decline::kAccuracy;
      code = 1;
      return LoopStep::kReturn;
    }
    if (accuracyFailuresThisSolve_ == 2) factor_.setRaisedThreshold(true);
    return LoopStep::kContinue;
  }
  (void)req;
  return LoopStep::kNext;
}

// The tau FTRAN (exact weights), the primal, weight, dual and Devex
// updates, the candidate set, the basis change and the factor update.
void DualSimplex::primalUpdate(PrimalLoop& L, const PrimalPivot& P) {
  DualState& s = state_;
  const double* const colNorm2 = L.colNorm2;
  const bool exactWeights = L.exactWeights;
  const int q = P.q, r = P.r, p = P.p;
  const double dir = P.dir, theta = P.theta, acr = P.acr, wr = P.wr;
  const double* const av = alphaCol_.values();
  const int32_t* const ai = alphaCol_.index();
  const int ac = alphaCol_.count();
  if (exactWeights) {
    CycleScope ts_(counters_.primalCycles[kPrimTau]);
    factor_.solveColumn(rho_, tau_, SolveClass::kTau);
  }
  {
    CycleScope us_(counters_.primalCycles[kPrimUpdate]);
    const double thetaD = s.d[size_t(q)] / acr;
    const bool touch = vBaseValid_;
    if (touch) {
      if (thetaD != 0) {
        const int32_t* const rri = rho_.index();
        for (int a = 0, c = rho_.count(); a < c; ++a) touchDualRow(rri[a]);
      }
      if (p >= n_) touchDualRow(p - n_);
      if (q >= n_) touchDualRow(q - n_);
    }
    // Primal update.  One pass over alpha also records the
    // verification touches (touchPositions, then p and q: the same list
    // order), sets the infeasibility marks of the new basis (the values
    // and list order the factor update would see: a position other than r
    // keeps its variable, whose value this pass writes last; position r
    // gets q at x_q + step) and updates the DSE weights (the basis-change
    // formula of the dual iteration; no other step reads or writes w).
    const double step = dir * theta;
    {
      const int32_t* const head = s.head.data();
      double* const xv = s.x.data();
      const double* const lo = s.lower.data();
      const double* const up = s.upper.data();
      const double* const cost = s.cost.data();
      const double* const tolP = tolP_.data();
      double* const w = s.w.data();
      const double pn2 = p < n_ ? colNorm2[p] : 1.0;
      const double inv = 1.0 / acr;
      const double* const tv = tau_.values();
      const double wMin = tol_.weightMin;
      const double xq1 = xv[q] + step;
      // Every array through a local pointer: the stores to x, w and the
      // marks would otherwise force the member pointers to be reloaded per
      // entry.  The list appends and first touches are rare.
      double* const iv = s.infeasVal.data();
      uint8_t* const inList = s.inList.data();
      const uint8_t* const vflag = touch ? vVarFlag_.data() : nullptr;
      double obj = s.objective;  // Register accumulation
      for (int a = 0; a < ac; ++a) {
        const int i = ai[a];
        const int v = head[i];
        if (touch && !vflag[v]) touchVar(v);
        const double xi = xv[v] - step * av[i];
        xv[v] = xi;
        obj -= cost[v] * step * av[i];
        double viol;
        if (i != r) {
          viol = DualState::violation(xi, lo[v], up[v], tolP[v]);
          const double k = av[i] * inv;
          w[i] = exactWeights ? std::max(std::max(w[i] - 2 * k * tv[i] + k * k * wr, k * k / pn2), wMin)
                              : std::max(w[i], std::max(k * k * wr, wMin));
        } else {
          viol = DualState::violation(xq1, lo[q], up[q], tolP[q]);
        }
        iv[i] = viol * viol;
        if (viol > 0 && !inList[i]) {
          inList[i] = 1;
          s.infeasList.push_back(i);
        }
      }
      w[r] = std::max(wr * inv * inv, wMin);
      s.objective = obj;
      if (touch) {
        touchVar(p);
        touchVar(q);
      }
    }
    const bool toLower = dir * acr > 0;
    const double bound = toLower ? s.lower[size_t(p)] : s.upper[size_t(p)];
    s.objective += s.cost[size_t(p)] * (bound - s.x[size_t(p)]);
    s.x[size_t(p)] = bound;
    s.x[size_t(q)] += step;
    s.objective += s.cost[size_t(q)] * step;
    // Dual update, candidates and Devex weights from the pivot row.
    const double wq = primalWeight(q);
    {
      // The Devex weight and the candidate test without
      // data-dependent branches (same values: a weight is stored as the
      // max of the new and the current one, which is what weight() would
      // return anyway; Phase2Test is phase2Violated without ray
      // exemptions, used while none exist).
      const double* const rv = alphaRow_.values();
      const int32_t* const rix = alphaRow_.index();
      const double inv2 = 1.0 / (acr * acr);
      double* const d = s.d.data();
      double* const pw = pWeight_.data();
      uint32_t* const pws = pwStamp_.data();
      const uint8_t* const inCand = pInCand_.data();
      const uint32_t run = pwRun_;
      const bool devex = cfg_.primalPricing == 1;
      const bool exempt = !rayExemptList_.empty();
      const Phase2Test violated{s.status.data(), s.lower.data(), s.upper.data(), tolD_.data(), unboxedTol()};
      for (int a = 0, c = alphaRow_.count(); a < c; ++a) {
        const int j = rix[a];
        const double dj = d[j] - thetaD * rv[j];
        d[j] = dj;
        if (j == q) continue;
        if (devex) {
          const double wj = rv[j] * rv[j] * inv2 * wq;
          const double cur = selectDouble(pws[j] == run, pw[j], 1.0);
          pw[j] = selectDouble(wj > cur, wj, cur);
          pws[j] = run;
        }
        if (!inCand[j] && (exempt ? phase2Violated(j) : violated(j, dj))) primalAddCand(j);
      }
    }
    s.d[size_t(q)] = 0;
    s.d[size_t(p)] = -thetaD;
    if (cfg_.primalPricing == 1) primalSetWeight(p, std::max(wq / (acr * acr), 1.0));
    s.head[size_t(r)] = q;
    s.pos[size_t(q)] = r;
    s.pos[size_t(p)] = -1;
    s.status[size_t(q)] = kVarBasic;
    s.status[size_t(p)] = s.lower[size_t(p)] == s.upper[size_t(p)] ? kVarFixed : toLower ? kVarLower : kVarUpper;
    if (q < n_) elig_.setEligible(q, false);
    if (p < n_ && s.status[size_t(p)] != kVarFixed) elig_.setEligible(p, true);
    if (!pInCand_[size_t(p)] && phase2Violated(p)) primalAddCand(p);
    primalClearRejected();
    factor_.update(r, q, alphaCol_);
  }
}

// The end of a pivoting primal iteration: zero-step count, scratch, counts.
void DualSimplex::primalEndIteration(PrimalLoop& L, const PrimalPivot& P) {
  int& zeroSteps = L.zeroSteps;
  int64_t& runIt = L.runIt;
  const double theta = P.theta;
  if (theta == 0) {
    ++zeroSteps;
  }
  rho_.clear();
  alphaRow_.clear();
  alphaCol_.clear();
  tau_.clear();
  ++solveIterations_;
  ++runIt;
  ++itersSinceRefactor_;
  ++itersSinceFresh_;
  ++counters_.primalIterations;
  ++counters_.primalPhase2Iterations;
}

// After the loop: scratch, the bound perturbation's removal, the unbounded
// verification and the stale infeasibility entries; the run's code.
int DualSimplex::primalExit(PrimalLoop& L) {
  DualState& s = state_;
  int& code = L.code;
  const int unboundedQ = L.unboundedQ;
  const double unboundedDir = L.unboundedDir;
  rho_.clear();
  alphaRow_.clear();
  tau_.clear();
  primalClearRejected();
  if (code != 4) alphaCol_.clear();
  if (!pbVar_.empty()) {
    removeBoundPerturbation();
    // Basics outside their true bounds: the dual loop finishes (the basis
    // is dual feasible when the run ended with code 0).
    if (code == 0 || code == 4) {
      for (int32_t r : s.infeasList)
        if (s.infeasVal[size_t(r)] > 0) {
          if (code == 4) alphaCol_.clear();
          code = 2;
          break;
        }
    }
  }
  if (code == 4) {
    ++counters_.unboundedClaims;
    code = verifyUnbounded(unboundedQ, unboundedDir) ? 4 : 5;
    alphaCol_.clear();
  }
  if (code == 0) {
    // Drop stale (feasible) entries so the dual loop's entry sees an empty
    // list (no entry perturbation of a primal feasible state).
    size_t k = 0;
    for (size_t a = 0; a < s.infeasList.size(); ++a) {
      const int r = s.infeasList[a];
      if (s.infeasVal[size_t(r)] == 0) {
        s.inList[size_t(r)] = 0;
        continue;
      }
      s.infeasList[k++] = r;
    }
    s.infeasList.resize(k);
  }
  return code;
}

int DualSimplex::primalPhase2(const Request& req) {
  CycleScope scope_(counters_.extraCycles[kXPrimalCleanup]);
  DualState& s = state_;
  ++counters_.primalRuns;
  primalPhase2Ran_ = true;
  PrimalLoop L(req);
  L.nm = n_ + m_;
  L.colNorm2 = lp_.colNorm2();
  L.exactWeights = cfg_.primalExactWeights > 0 ||
                   (cfg_.primalExactWeights < 0 &&
                    (cfg_.weightUpdate == 1 || (cfg_.weightUpdate == 0 && m_ <= cfg_.approxWeightRows)) && !tauOff_);
  if (!pCandComplete_) primalRebuild();
  pCandComplete_ = false;  // maintained only inside this run
  primalClearRejected();
  // Devex reference framework: the nonbasics at the start of this run
  // (weights 1), stamped instead of cleared.
  if (++pwRun_ == 0) {
    std::fill(pwStamp_.begin(), pwStamp_.end(), 0u);
    pwRun_ = 1;
  }
  L.maxIter = testIterationCap >= 0 ? testIterationCap : 50 * int64_t(L.nm) + 10000;
  for (;;) {
    if (primalChecks(L) == LoopStep::kReturn) break;
    PrimalPivot P;
    if (primalPrice(L, P) == LoopStep::kReturn) break;
    primalRatio(L, P);
    LoopStep step = primalFlipOrRay(L, P);
    if (step == LoopStep::kReturn) break;
    if (step == LoopStep::kContinue) continue;
    step = primalPivotRow(L, P);
    if (step == LoopStep::kReturn) break;
    if (step == LoopStep::kContinue) continue;
    primalUpdate(L, P);
    primalEndIteration(L, P);
  }
  return primalExit(L);
}

// ---------------------------------------------------------------------------
// Exports (original units).

bool DualSimplex::refinePrimal() {
  // As refineRowSolution for y: the residual is tiny and the solve kernels
  // drop entries below an absolute tolerance, so it is scaled up by a power
  // of two (exact) and the correction scaled back.
  DualState& s = state_;
  if (!s.valid || !factor_.hasFactor() || m_ <= 0) return false;
  flushPositionX();
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  std::vector<long double> res(size_t(m_), 0.0L);
  for (int j = 0; j < n_; ++j) {
    const double xj = s.x[size_t(j)];
    if (xj == 0) continue;
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) res[size_t(ri[e])] += static_cast<long double>(cv[e]) * xj;
  }
  double resMax = 0;
  for (int i = 0; i < m_; ++i) {
    res[size_t(i)] -= s.x[size_t(n_ + i)];
    resMax = std::max(resMax, std::fabs(double(res[size_t(i)])));
  }
  if (!(resMax > 0) || !std::isfinite(resMax)) return false;
  int ex = 0;
  std::frexp(resMax, &ex);
  colRhs_.clear();
  for (int i = 0; i < m_; ++i) {
    const double r = double(res[size_t(i)]);
    if (r != 0) colRhs_.set(i, std::ldexp(-r, -ex));
  }
  factor_.solveColumn(colRhs_, flipCol_, SolveClass::kOther);
  colRhs_.clear();
  const double* const dx = flipCol_.values();
  bool moved = false;
  for (int r = 0; r < m_; ++r) {
    if (dx[r] == 0) continue;
    s.x[size_t(s.head[size_t(r)])] += std::ldexp(dx[r], ex);
    moved = true;
  }
  flipCol_.clear();
  if (moved) {
    // As after a primal tolerance change: the position store and the
    // infeasibility marks follow the new values, the next verification is
    // a full pass.
    posValid_ = false;
    posCarry_ = false;
    rebuildInfeasibility();
    invalidateVerifyBase();
    polishClean_ = false;
    polishCheckClean_ = false;
    CompSum obj;
    for (int v = 0, nm = n_ + m_; v < nm; ++v)
      if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
    s.objective = obj.value();
    ++counters_.primalRefines;
  }
  return moved;
}

double DualSimplex::colValue(int j) const { return state_.x[size_t(j)] * scale_[size_t(j)]; }

double DualSimplex::rowValue(int i) const { return state_.x[size_t(n_ + i)] * scale_[size_t(n_ + i)]; }

double DualSimplex::colDual(int j) const {
  if (exportBoundDuals_) return toCaller(boundD_[size_t(j)] / scale_[size_t(j)]);
  const uint8_t st = state_.status[size_t(j)];
  if (st == kVarBasic) return 0.0;
  const double dj = st == kVarFixed ? freshReducedCost(j) : state_.d[size_t(j)];
  return toCaller(dj / scale_[size_t(j)]);
}

double DualSimplex::rowDual(int i) const {
  const size_t v = size_t(n_ + i);
  if (exportBoundDuals_) return toCaller(boundY_[size_t(i)] / scale_[v]);
  return toCaller((state_.d[v] - state_.cost[v]) / scale_[v]);
}

void DualSimplex::getColValues(std::vector<double>& out) const {
  out.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) out[size_t(j)] = colValue(j);
}

void DualSimplex::getRowValues(std::vector<double>& out) const {
  out.resize(size_t(m_));
  for (int i = 0; i < m_; ++i) out[size_t(i)] = rowValue(i);
}

void DualSimplex::getColDuals(std::vector<double>& out) const {
  out.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) out[size_t(j)] = colDual(j);
}

void DualSimplex::getRowDuals(std::vector<double>& out) const {
  out.resize(size_t(m_));
  for (int i = 0; i < m_; ++i) out[size_t(i)] = rowDual(i);
}

void DualSimplex::basisFromStatus(const uint8_t* status, LpBasis& basis) const {
  basis.clear();
  basis.col_status.resize(size_t(n_));
  basis.row_status.resize(size_t(m_));
  auto map = [](uint8_t st) {
    switch (st) {
      case kVarBasic:
        return LpBasisStatus::kBasic;
      case kVarUpper:
        return LpBasisStatus::kUpper;
      case kVarFree:
        return LpBasisStatus::kZero;
      default:
        return LpBasisStatus::kLower;
    }
  };
  for (int j = 0; j < n_; ++j) basis.col_status[size_t(j)] = map(status[j]);
  for (int i = 0; i < m_; ++i) basis.row_status[size_t(i)] = map(status[n_ + i]);
  basis.valid = true;
}

void DualSimplex::getBasis(LpBasis& basis) const {
  basisFromStatus(state_.status.data(), basis);
  basis.valid = state_.valid;
}

bool DualSimplex::farkasRay(LpSparseVector& ray) const {
  ray.setup(m_);
  if (!hasRay_) return false;
  for (size_t a = 0; a < rayIndex_.size(); ++a) {
    ray.index[size_t(ray.count)] = rayIndex_[a];
    ray.array[size_t(rayIndex_[a])] = rayValue_[a];
    ++ray.count;
  }
  return true;
}

// ---------------------------------------------------------------------------
// Exports of an arbitrary state (live or checkpoint), original units.

void DualSimplex::exportColValues(const DualState& s, std::vector<double>& out) const {
  out.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) out[size_t(j)] = s.x[size_t(j)] * scale_[size_t(j)];
}

void DualSimplex::exportRowValues(const DualState& s, std::vector<double>& out, const LpData* lp) const {
  const int m = s.m;
  out.resize(size_t(m));
  if (!lp || lp->version() == lp_.version()) {
    for (int i = 0; i < m; ++i) out[size_t(i)] = s.x[size_t(n_ + i)] * scale_[size_t(n_ + i)];
    return;
  }
  // a state of another row set (its own row scales).
  for (int i = 0; i < m; ++i) out[size_t(i)] = s.x[size_t(n_ + i)] / lp->rowScale(i);
}

double DualSimplex::exportColDual(const DualState& s, int j, const LpData* lp) const {
  const uint8_t st = s.status[size_t(j)];
  if (st == kVarBasic) return 0.0;
  double dj = s.d[size_t(j)];
  if (st == kVarFixed) {
    if (!lp || lp->version() == lp_.version()) {
      dj = freshReducedCost(s, j);
    } else {
      const int32_t* const cs = lp->colStart();
      const int32_t* const ri = lp->rowIndex();
      const double* const cv = lp->colValue();
      dj = s.cost[size_t(j)];
      for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
        const size_t li = size_t(n_ + ri[e]);
        dj -= (s.d[li] - s.cost[li]) * cv[e];
      }
    }
  }
  return toCaller(invScaleExact_ ? dj * invScale_[size_t(j)] : dj / scale_[size_t(j)]);
}

double DualSimplex::exportRowDual(const DualState& s, int i, const LpData* lp) const {
  const size_t v = size_t(n_ + i);
  if (!lp || lp->version() == lp_.version())
    return toCaller(invScaleExact_ ? (s.d[v] - s.cost[v]) * invScale_[v] : (s.d[v] - s.cost[v]) / scale_[v]);
  return toCaller((s.d[v] - s.cost[v]) * lp->rowScale(i));
}

bool DualSimplex::exportFixedRowwise(const DualState& s) const {
  if (!lp_.rowSortedColumns()) return false;
  const int32_t* const rs = lp_.rowStart();
  int64_t work = 0;
  fixedRows_.clear();
  fixedRowY_.clear();
  for (int i = 0; i < m_; ++i) {
    const size_t li = size_t(n_ + i);
    const double yi = s.d[li] - s.cost[li];
    if (yi == 0) continue;
    work += rs[i + 1] - rs[i];
    fixedRows_.push_back(i);
    fixedRowY_.push_back(yi);
  }
  // Row-wise when the fixed columns hold at least fixedRowwiseShare times
  // its nonzeros.
  const int32_t* const cs = lp_.colStart();
  const uint8_t* const st = s.status.data();
  // The count also runs up to the try threshold, so a row-wise export
  // leaves lastFixedNnz_ at or above it when the fixed part is that large.
  const int64_t need = int64_t(std::ceil(cfg_.fixedRowwiseShare * double(work)));
  const int64_t stop = std::max(need, int64_t(std::ceil(cfg_.fixedRowwiseTry * double(m_))));
  int64_t fixedNnz = 0;
  for (int j = 0; j < n_ && fixedNnz < stop; ++j)
    if (st[j] == kVarFixed) fixedNnz += cs[j + 1] - cs[j];
  lastFixedNnz_ = fixedNnz;
  if (fixedNnz < need) return false;
  ++fixedRowwiseExports_;
  // Every column is summed (branch-free scatter); only the fixed ones are
  // read.
  fixedRc_.resize(size_t(n_));
  double* const rc = fixedRc_.data();
  std::copy(s.cost.data(), s.cost.data() + n_, rc);
  const int32_t* const ci = lp_.colIndex();
  const double* const rv = lp_.rowValue();
  for (size_t a = 0; a < fixedRows_.size(); ++a) {
    const int i = fixedRows_[a];
    const double yi = fixedRowY_[a];
    for (int32_t k = rs[i], k1 = rs[i + 1]; k < k1; ++k) rc[ci[k]] -= yi * rv[k];
  }
  return true;
}

void DualSimplex::exportColDuals(const DualState& s, std::vector<double>& out, const LpData* lp) const {
  out.resize(size_t(n_));
  const bool sameRows = (!lp || lp->version() == lp_.version()) && s.m == m_;
  // The row-wise sums are tried only when the last export's fixed columns
  // held at least fixedRowwiseTry m nonzeros (its y pass is O(m); on small
  // fixed parts it would only add to the column-wise pass).
  if (sameRows && double(lastFixedNnz_) >= cfg_.fixedRowwiseTry * double(m_) && exportFixedRowwise(s)) {
    // exportColDual with the fixed columns' sums from fixedRc_ (a column
    // with c_j = -0 is summed column-wise, see exportFixedRowwise).
    const uint8_t* const st = s.status.data();
    const double* const d = s.d.data();
    const double* const rc = fixedRc_.data();
    const double* const sc = scale_.data();
    const double* const inv = invScale_.data();
    const double* const cost = s.cost.data();
    const bool mul = invScaleExact_;
    for (int j = 0; j < n_; ++j) {
      const uint8_t k = st[j];
      double dj = d[j];
      if (k == kVarFixed) {
        dj = rc[j];
        if (cost[j] == 0 && std::signbit(cost[j])) dj = freshReducedCost(s, j);
      }
      out[size_t(j)] = k == kVarBasic ? 0.0 : mul ? dj * inv[j] : dj / sc[j];
    }
    if (maximize_)
      for (int j = 0; j < n_; ++j) out[size_t(j)] = -out[size_t(j)];
    return;
  }
  const int32_t* const cs = lp_.colStart();
  int64_t fixedNnz = 0;
  for (int j = 0; j < n_; ++j) {
    out[size_t(j)] = exportColDual(s, j, lp);
    if (s.status[size_t(j)] == kVarFixed) fixedNnz += cs[j + 1] - cs[j];
  }
  if (sameRows) lastFixedNnz_ = fixedNnz;
}

void DualSimplex::exportRowDuals(const DualState& s, std::vector<double>& out, const LpData* lp) const {
  out.resize(size_t(s.m));
  for (int i = 0; i < s.m; ++i) out[size_t(i)] = exportRowDual(s, i, lp);
}

double DualSimplex::primalInfeasibility(const DualState& s) const {
  if (!s.valid) return kLpInf;
  double primal = 0;
  for (int r = 0; r < m_; ++r) {
    const size_t v = size_t(s.head[size_t(r)]);
    const double xv = s.x[v];
    double viol = 0;
    if (xv < s.lower[v])
      viol = s.lower[v] - xv;
    else if (xv > s.upper[v])
      viol = xv - s.upper[v];
    if (viol > 0) primal = std::max(primal, viol * scale_[v]);
  }
  return primal;
}

void DualSimplex::infeasibilities(const DualState& s, double& primal, double& dual) const {
  primal = 0;
  dual = 0;
  if (!s.valid) {
    primal = dual = kLpInf;
    return;
  }
  primal = primalInfeasibility(s);
  // Viol > 0 only on wrong-signed nonbasics (wrongSignBits).
  const uint8_t* const stv = s.status.data();
  const double* const d = s.d.data();
  for (int v0 = 0, nm = n_ + m_; v0 < nm; v0 += 64) {
    uint64_t b = wrongSignBits(stv + v0, d + v0, std::min(64, nm - v0));
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      const uint8_t st = stv[v];
      const double dv = d[v];
      double viol = 0;
      if (st == kVarLower)
        viol = -dv;
      else if (st == kVarUpper)
        viol = dv;
      else
        viol = std::fabs(dv);
      if (viol > 0) dual = std::max(dual, viol / scale_[size_t(v)]);
    }
  }
}

// ---------------------------------------------------------------------------
// Basis matrix queries (live state).  B' = R B diag(p) with p = positionScale
// (LpData), so B^{-1} = diag(p) B'^{-1} R.

bool DualSimplex::basisInverseRow(int r, double* out) {
  if (!state_.valid || !factor_.hasFactor() || r < 0 || r >= m_ || !out) return false;
  rowRhs_.clear();
  rowRhs_.set(r, 1.0);
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  const double pr = scale_[size_t(state_.head[size_t(r)])];
  const double* const v = rho_.values();
  for (int i = 0; i < m_; ++i) {
    const double x = std::fabs(v[i]) <= kCancelled ? 0.0 : v[i];
    out[i] = x * pr * lp_.rowScale(i);
  }
  rho_.clear();
  rowRhs_.clear();
  return true;
}

bool DualSimplex::replacementLogicals(const int32_t* cols, int k, int32_t* rows) {
  if (!state_.valid || !factor_.hasFactor() || k < 0 || (k > 0 && (!cols || !rows))) return false;
  const DualState& s = state_;
  std::vector<uint8_t> taken(size_t(m_), 0);
  for (int a = 0; a < k; ++a) {
    rows[a] = -1;
    const int j = cols[a];
    if (unsigned(j) >= unsigned(n_) || s.status[size_t(j)] != kVarBasic) continue;
    // The logical -e_i replaces the column at position r with the pivot
    // -(B^{-1})_{r i}: row r of B^{-1} lists every candidate.
    rowRhs_.clear();
    rowRhs_.set(s.pos[size_t(j)], 1.0);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
    const double* const v = rho_.values();
    int best = -1;
    double bestAbs = 0;
    for (int i = 0; i < m_; ++i) {
      if (s.status[size_t(n_ + i)] == kVarBasic || taken[size_t(i)]) continue;
      const double x = std::fabs(v[i]);
      if (x > kCancelled && x > bestAbs) {
        bestAbs = x;
        best = i;
      }
    }
    rho_.clear();
    rowRhs_.clear();
    if (best >= 0) {
      taken[size_t(best)] = 1;
      rows[a] = best;
    }
  }
  return true;
}

bool DualSimplex::basisTableauRow(int r, double* out) {
  if (!state_.valid || !factor_.hasFactor() || r < 0 || r >= m_ || !out) return false;
  rowRhs_.clear();
  rowRhs_.set(r, 1.0);
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  const double pr = scale_[size_t(state_.head[size_t(r)])];
  const double* const v = rho_.values();
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  for (int j = 0; j < n_; ++j) {
    double sum = 0;
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) sum += v[ri[e]] * cv[e];
    out[j] = std::fabs(sum) <= kCancelled ? 0.0 : sum * pr / scale_[size_t(j)];
  }
  rho_.clear();
  rowRhs_.clear();
  return true;
}

bool DualSimplex::basisSolve(const double* rhs, double* out, bool transpose) {
  if (!state_.valid || !factor_.hasFactor() || !rhs || !out) return false;
  // B (original units) = R^{-1} B_s S^{-1}, with R the row scales and S the
  // scales of the basic variables by position, so B^{-1} = S B_s^{-1} R and
  // B^{-T} = R B_s^{-T} S.
  rowRhs_.clear();
  if (!transpose) {
    for (int i = 0; i < m_; ++i)
      if (rhs[i] != 0) rowRhs_.set(i, rhs[i] * lp_.rowScale(i));
    factor_.solveColumn(rowRhs_, alphaCol_, SolveClass::kOther);
    const double* const v = alphaCol_.values();
    for (int r = 0; r < m_; ++r) {
      const double x = std::fabs(v[r]) <= kCancelled ? 0.0 : v[r];
      out[r] = x * scale_[size_t(state_.head[size_t(r)])];
    }
    alphaCol_.clear();
    rowRhs_.clear();
    return true;
  }
  for (int r = 0; r < m_; ++r)
    if (rhs[r] != 0) rowRhs_.set(r, rhs[r] * scale_[size_t(state_.head[size_t(r)])]);
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  const double* const v = rho_.values();
  for (int i = 0; i < m_; ++i) {
    const double x = std::fabs(v[i]) <= kCancelled ? 0.0 : v[i];
    out[i] = x * lp_.rowScale(i);
  }
  rho_.clear();
  rowRhs_.clear();
  return true;
}

bool DualSimplex::basisTableauColumn(int j, double* out) {
  if (!state_.valid || !factor_.hasFactor() || j < 0 || j >= n_ || !out) return false;
  factor_.solveVariable(j, alphaCol_, SolveClass::kOther);
  const double* const v = alphaCol_.values();
  const double cj = scale_[size_t(j)];
  for (int r = 0; r < m_; ++r) {
    const double x = std::fabs(v[r]) <= kCancelled ? 0.0 : v[r];
    out[r] = x * scale_[size_t(state_.head[size_t(r)])] / cj;
  }
  alphaCol_.clear();
  return true;
}

// ---------------------------------------------------------------------------
// Row events.  The LP's row set changes in place: appended
// rows get basic slacks, deleted rows are removed after their slacks
// were made basic.  The state never holds ghost rows: the factor keeps
// its epoch and translates (BasisFactor: block rows, ghosts), so exports,
// edits and positions are always in live rows.  Checkpoints carry their row
// set (Checkpoint::lp); activation on another row set reconciles.

namespace {
// Old row -> new row of `next` by row id (both ascending), -1 if absent.
void mapRowsById(const LpData& from, const LpData& to, std::vector<int32_t>& newOfOld) {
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

void DualSimplex::refreshInverseScales() {
  // x / 2^k and x * 2^-k are the same real number, so both round to the
  // same double (subnormal, overflow and NaN cases included) whenever 2^-k
  // is itself a double: the exports then multiply.
  const size_t nm = scale_.size();
  invScale_.resize(nm);
  invScaleExact_ = true;
  for (size_t v = 0; v < nm; ++v) {
    const double sc = scale_[v];
    int e = 0;
    const double inv = 1.0 / sc;
    invScale_[v] = inv;
    if (!(std::frexp(sc, &e) == 0.5 && inv * sc == 1.0 && std::frexp(inv, &e) == 0.5)) invScaleExact_ = false;
  }
}

void DualSimplex::resizeRowArrays() {
  invalidateVerifyBase();
  const int nm = n_ + m_;
  scale_.resize(size_t(nm));
  tolP_.resize(size_t(nm));
  tolD_.resize(size_t(nm));
  for (int v = n_; v < nm; ++v) {
    scale_[size_t(v)] = lp_.positionScale(v);
    tolP_[size_t(v)] = tol_.primal / scale_[size_t(v)];
    tolD_[size_t(v)] = tol_.dual * scale_[size_t(v)];
  }
  refreshInverseScales();
  baseCost_.resize(size_t(nm));
  for (int v = n_; v < nm; ++v) baseCost_[size_t(v)] = 0;
  perturbMagValid_ = false;
  pCand_.clear();
  pInCand_.assign(size_t(nm), 0);
  pCandComplete_ = false;
  pRej_.assign(size_t(nm), 0);
  pRejList_.clear();
  clearRayExempt();
  rayExemptTol_.assign(size_t(nm), 0.0);
  pWeight_.assign(size_t(nm), 1.0);
  pwStamp_.assign(size_t(nm), 0u);
  pwRun_ = 0;
  pbVar_.clear();
  pbSide_.clear();
  pbBound_.clear();
  pbFlag_.assign(size_t(nm), 0);
  diffDirty_.clear();
  diffValid_ = false;
  diffFlag_.assign(size_t(nm), 0);
  dualFeasibleKnown_ = false;
  const double fill = tol_.indexedFill;
  rowRhs_.setup(m_, fill);
  rho_.setup(m_, fill);
  alphaRow_.setup(nm, fill);
  alphaCol_.setup(m_, fill);
  tau_.setup(m_, fill);
  colRhs_.setup(m_, fill);
  flipCol_.setup(m_, fill);
  denseRow_.assign(size_t(m_), 0.0);
  rayDense_.assign(size_t(m_), 0.0);
  refineScratch_.assign(size_t(m_), 0.0);
  actScratch_.assign(size_t(m_), 0.0);
  actAbsScratch_.assign(size_t(m_), 0.0);
  yScratch_.assign(size_t(m_), 0.0);
  boundY_.assign(size_t(m_), 0.0);
  boundY0_.assign(size_t(m_), 0.0);
  boundYRaw_.assign(size_t(m_), 0.0);
  // State that depends on the rows: the dense-A gate and the cost list.
  denseA_ = double(lp_.numNz()) >= cfg_.denseRatio * double(n_ + m_);
  costNzDirty_ = true;
  exportBoundDuals_ = false;
  lastDualBound_ = -kLpInf;
  hasRay_ = false;
  hasPrimalRay_ = false;
  rowNnz_.assign(size_t(m_), 0);
  for (int32_t e = 0, ne = lp_.colStart()[n_]; e < ne; ++e) ++rowNnz_[size_t(lp_.rowIndex()[e])];
  vSinceFull_ = 0;
  vAct_.assign(size_t(m_), 0.0);
  vActAbs_.assign(size_t(m_), 0.0);
  vUpd_.assign(size_t(m_), 0);
  vVarFlag_.assign(size_t(nm), 0);
  vRowFlag_.assign(size_t(m_), 0);
  vActRow_.assign(size_t(m_), 0);
  vY_.assign(size_t(m_), 0.0);
  rejected_.assign(size_t(m_), 0);
  rejectedList_.clear();
  artSide_.assign(size_t(nm), 0);
  artList_.clear();
  artCount_ = 0;
  lastObjective_ = kLpInf;
}

// The eligible partition rebuilt on the live LP (after a row event the old
// partition belongs to another table: the diff path does not apply).
void DualSimplex::buildEligibleFull() {
  std::vector<uint8_t>& flags = eligFlags_;
  flags.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) flags[size_t(j)] = varEligible(state_.status[size_t(j)]) ? 1 : 0;
  elig_.build(lp_, flags.data());
}

void DualSimplex::relayout(const LpData& next, const std::vector<int32_t>& newOfOld) {
  phase1Resume_ = false;
  DualState& s = state_;
  const int n = n_, mOld = m_, mNew = next.numRow();
  std::vector<uint8_t> hit(size_t(mNew), 0);
  for (int i = 0; i < mOld; ++i)
    if (newOfOld[size_t(i)] >= 0) hit[size_t(newOfOld[size_t(i)])] = 1;
  auto mapVar = [&](int v) { return v < n ? v : newOfOld[size_t(v - n)] >= 0 ? n + newOfOld[size_t(v - n)] : -1; };
  DualState& t = expandScratch_;
  t.resize(n, mNew);
  bool valid = s.valid && int(s.head.size()) == mOld;
  for (int j = 0; j < n; ++j) {
    t.status[size_t(j)] = s.status[size_t(j)];
    t.x[size_t(j)] = s.x[size_t(j)];
    t.d[size_t(j)] = s.d[size_t(j)];
    t.lower[size_t(j)] = s.lower[size_t(j)];
    t.upper[size_t(j)] = s.upper[size_t(j)];
    t.cost[size_t(j)] = s.cost[size_t(j)];
  }
  for (int i = 0; i < mOld; ++i) {
    const int k = newOfOld[size_t(i)];
    const size_t vo = size_t(n + i);
    if (k < 0) {
      if (s.status[vo] != kVarBasic) valid = false;  // caller exchanges active rows first
      continue;
    }
    const size_t vn = size_t(n + k);
    t.status[vn] = s.status[vo];
    t.x[vn] = s.x[vo];
    t.d[vn] = s.d[vo];
    t.lower[vn] = s.lower[vo];
    t.upper[vn] = s.upper[vo];
    t.cost[vn] = s.cost[vo];
  }
  const double* const rl = next.rowLower();
  const double* const ru = next.rowUpper();
  for (int k = 0; k < mNew; ++k) {
    if (hit[size_t(k)]) continue;
    const size_t vn = size_t(n + k);
    t.status[vn] = kVarBasic;
    t.lower[vn] = rl[k];
    t.upper[vn] = ru[k];
  }
  // Positions: kept order, dropped slacks removed, appended slacks last.
  bool dualsStale = false;
  CompSum objDrop;
  int r2 = 0;
  if (valid) {
    for (int r = 0; r < mOld; ++r) {
      const int v = s.head[size_t(r)];
      const int nv = mapVar(v);
      if (nv < 0) {
        // Exactly y_i = -c_s, but the maintained reduced costs carry the
        // computed y_i of the factor (rounding noise when the slack entered
        // through an eta, e.g. the exchange of an active delete): with the
        // row gone that noise would stay in d.  Fresh duals on the new rows
        // (one BTRAN + PRICE per delete batch).
        dualsStale = true;
        if (s.cost[size_t(v)] != 0) objDrop.add(s.cost[size_t(v)] * s.x[size_t(v)]);
        continue;
      }
      if (r2 >= mNew) {
        valid = false;
        break;
      }
      t.head[size_t(r2)] = nv;
      t.w[size_t(r2)] = s.w[size_t(r)];
      ++r2;
    }
    for (int k = 0; k < mNew && valid; ++k)
      if (!hit[size_t(k)]) {
        if (r2 >= mNew) {
          valid = false;
          break;
        }
        t.head[size_t(r2)] = n + k;
        t.w[size_t(r2)] = 1.0;
        ++r2;
      }
    valid = valid && r2 == mNew;
  }
  if (valid) {
    for (int r = 0; r < mNew; ++r) t.pos[size_t(t.head[size_t(r)])] = r;
    for (int32_t v : s.shifted) {
      const int nv = mapVar(v);
      if (nv >= 0) t.shifted.push_back(nv);
    }
    for (int32_t v : s.wrongSign) {
      const int nv = mapVar(v);
      if (nv >= 0) t.wrongSign.push_back(nv);
    }
    t.objective = s.objective - objDrop.value();
  }
  t.valid = valid;
  std::swap(state_, t);
  lp_ = next;
  m_ = mNew;
  resizeRowArrays();
  factor_.noteLayoutChange();
  buildEligibleFull();
  if (!state_.valid) return;
  DualState& u = state_;
  // Ghost rows above ghostRefactorShare (10%) of the live rows (and
  // above ghostRefactorMin) force a compaction refactor: the epoch's factor
  // still carries them in every solve.
  const bool compact = factor_.hasFactor() && factor_.layoutOk() &&
                       factor_.ghostRows() > std::max(double(cfg_.ghostRefactorMin), cfg_.ghostRefactorShare * m_);
  if (!factor_.hasFactor() || !factor_.layoutOk() || compact) {
    if (compact) ++counters_.compactionRefactors;
    if (!refactorAndRecompute(true)) {
      u.valid = false;
      return;
    }
    fixDualInfeasibility(true);
    dualsStale = false;
  }
  // Appended slacks: value = activity; DSE weight 1 + ||B^{-T} n_i||^2 with
  // n_i the row on the basic structurals (by position).
  {
    BasisFactor::WorkPause workPause_(factor_);
    const int32_t* const rs = lp_.rowStart();
    const int32_t* const ci = lp_.colIndex();
    const double* const rv = lp_.rowValue();
    for (int k = 0; k < mNew; ++k) {
      if (hit[size_t(k)]) continue;
      CompSum act;
      rowRhs_.clear();
      for (int32_t q = rs[k]; q < rs[k + 1]; ++q) {
        const int j = ci[q];
        act.add(rv[q] * u.x[size_t(j)]);
        if (u.pos[size_t(j)] >= 0) rowRhs_.add(u.pos[size_t(j)], rv[q]);
      }
      u.x[size_t(n + k)] = act.value();
      factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
      double w = 1.0;
      const double* const yv = rho_.values();
      if (rho_.indexed()) {
        const int32_t* const idx = rho_.index();
        for (int a = 0, c = rho_.count(); a < c; ++a) w += yv[idx[a]] * yv[idx[a]];
      } else {
        for (int i = 0; i < m_; ++i) w += yv[i] * yv[i];
      }
      rho_.clear();
      u.w[size_t(u.pos[size_t(n + k)])] = std::max(w, tol_.weightMin);
    }
  }
  if (dualsStale) {
    recomputeDuals(false);
    CompSum obj;
    for (int v = 0, nm = n_ + m_; v < nm; ++v)
      if (u.cost[size_t(v)] != 0) obj.add(u.cost[size_t(v)] * u.x[size_t(v)]);
    u.objective = obj.value();
    fixDualInfeasibility(true);
  }
  rebuildInfeasibility();
}

bool DualSimplex::exchangeInSlacks(const std::vector<int32_t>& rows, const uint8_t* del) {
  BasisFactor::WorkPause workPause_(factor_);
  DualState& s = state_;
  const double* const colNorm2 = lp_.colNorm2();
  for (int32_t i : rows) {
    const int sv = n_ + i;
    if (s.status[size_t(sv)] == kVarBasic) continue;
    bool done = false;
    for (int attempt = 0; attempt < 2 && !done; ++attempt) {
      if (attempt == 1) {
        if (!refactorAndRecompute(true)) return false;
      }
      factor_.solveVariable(sv, alphaCol_, SolveClass::kColumn);
      const double* const av = alphaCol_.values();
      // Leaving position: the largest |alpha_r| whose variable has a finite
      // bound to rest at, never a block slack (cannot leave) nor the slack
      // of another row being deleted.
      // A free variable may leave too (it rests at 0, nonbasic free), when
      // no finite one has a usable pivot.
      int r = -1, rFree = -1;
      double best = 0, bestFree = 0, amax = 0;
      auto consider = [&](int p) {
        const double a = std::fabs(av[p]);
        amax = std::max(amax, a);
        if (a <= best && a <= bestFree) return;
        const int v = s.head[size_t(p)];
        if (v >= n_ && del[v - n_]) return;
        if (factor_.isBlockPosition(p)) return;
        if (!(s.lower[size_t(v)] > -kLpInf || s.upper[size_t(v)] < kLpInf)) {
          if (a > bestFree) {
            bestFree = a;
            rFree = p;
          }
          return;
        }
        if (a > best) {
          best = a;
          r = p;
        }
      };
      if (alphaCol_.indexed()) {
        const int32_t* const idx = alphaCol_.index();
        for (int a = 0, c = alphaCol_.count(); a < c; ++a) consider(idx[a]);
      } else {
        for (int p = 0; p < m_; ++p) consider(p);
      }
      if ((r < 0 || best < tol_.updatePivot || best < 1e-3 * amax) && rFree >= 0 && bestFree > best) {
        r = rFree;
        best = bestFree;
      }
      if (r < 0 || best < tol_.updatePivot || best < 1e-9 * amax) {
        alphaCol_.clear();
        continue;
      }
      const int p = s.head[size_t(r)];
      const double acr = av[r];
      // DSE weights through the exchange (as exchangeToBasis).
      rowRhs_.clear();
      rowRhs_.set(r, 1.0);
      factor_.solveRow(rowRhs_, rho_, SolveClass::kRow);
      double wr = 0;
      {
        const double* const v = rho_.values();
        if (rho_.indexed()) {
          const int32_t* const idx = rho_.index();
          for (int k = 0, c = rho_.count(); k < c; ++k) wr += v[idx[k]] * v[idx[k]];
        } else {
          for (int k = 0; k < m_; ++k) wr += v[k] * v[k];
        }
      }
      factor_.solveColumn(rho_, tau_, SolveClass::kTau);
      {
        const double* const tv = tau_.values();
        double* const w = s.w.data();
        const double pn2 = p < n_ ? colNorm2[p] : 1.0;
        const double inv = 1.0 / acr;
        const double wMin = tol_.weightMin;
        auto upd = [&](int k) {
          if (k == r || av[k] == 0) return;
          const double kk = av[k] * inv;
          w[k] = std::max(std::max(w[k] - 2 * kk * tv[k] + kk * kk * wr, kk * kk / pn2), wMin);
        };
        if (alphaCol_.indexed()) {
          const int32_t* const idx = alphaCol_.index();
          for (int a = 0, c = alphaCol_.count(); a < c; ++a) upd(idx[a]);
        } else {
          for (int k = 0; k < m_; ++k) upd(k);
        }
        w[r] = std::max(wr * inv * inv, wMin);
      }
      rho_.clear();
      tau_.clear();
      // p rests at its bound nearest its value.
      const double lo = s.lower[size_t(p)], up = s.upper[size_t(p)], xp = s.x[size_t(p)];
      uint8_t st;
      if (lo == up)
        st = kVarFixed;
      else if (lo > -kLpInf && up < kLpInf)
        st = std::fabs(xp - lo) <= std::fabs(xp - up) ? kVarLower : kVarUpper;
      else if (lo > -kLpInf || up < kLpInf)
        st = lo > -kLpInf ? kVarLower : kVarUpper;
      else
        st = kVarFree;
      const double bound = st == kVarUpper ? up : st == kVarFree ? 0.0 : lo;
      // Delete exchange: preserve A*x - slack = 0 while p moves to its bound.
      // Otherwise the final reconstruction compares against stale basic
      // values and mistakes this intended displacement for numerical drift.
      // Do this before update's possible refactor/recompute fallback too.
      const double step = (xp - bound) / acr;
      auto moveBasic = [&](int k) { s.x[size_t(s.head[size_t(k)])] -= av[k] * step; };
      if (alphaCol_.indexed()) {
        const int32_t* const idx = alphaCol_.index();
        for (int a = 0, c = alphaCol_.count(); a < c; ++a) moveBasic(idx[a]);
      } else {
        for (int k = 0; k < m_; ++k) moveBasic(k);
      }
      s.x[size_t(sv)] += step;
      s.x[size_t(p)] = bound;
      const bool updated = factor_.update(r, sv, alphaCol_);
      alphaCol_.clear();
      s.head[size_t(r)] = sv;
      s.pos[size_t(sv)] = r;
      s.pos[size_t(p)] = -1;
      s.status[size_t(sv)] = kVarBasic;
      s.d[size_t(sv)] = 0;
      s.status[size_t(p)] = st;
      if (p < n_) elig_.setEligible(p, varEligible(st));
      ++counters_.activeDeletes;
      ++itersSinceRefactor_;
      done = true;
      if (!updated) {
        if (!refactorAndRecompute(true)) return false;
      }
    }
    if (!done) {
      return false;
    }
  }
  // Fresh values and duals of the exchanged basis (rare event: O(nnz)).
  invalidateVerifyBase();
  recomputePrimal();
  recomputeDuals(false);
  CompSum obj;
  for (int v = 0, nm = n_ + m_; v < nm; ++v)
    if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
  s.objective = obj.value();
  rebuildInfeasibility();
  fixDualInfeasibility(true);
  return true;
}

bool DualSimplex::appendRows(int k, const double* lower, const double* upper, const LpIndex* start,
                             const LpIndex* index, const double* value) {
  if (!loaded_ || k < 0) return false;
  if (k == 0) return true;
  LpData next = lp_;
  if (!next.appendRows(k, lower, upper, start, index, value)) return false;
  std::vector<int32_t> newOfOld(static_cast<size_t>(m_));
  for (int i = 0; i < m_; ++i) newOfOld[size_t(i)] = i;
  relayout(next, newOfOld);
  return true;
}

bool DualSimplex::deleteRows(const uint8_t* del) {
  if (!loaded_) return false;
  int count = 0;
  for (int i = 0; i < m_; ++i) count += del[i] != 0;
  if (count == 0) return true;
  bool ok = true;
  if (state_.valid && factor_.hasFactor()) {
    std::vector<int32_t> active;
    for (int i = 0; i < m_; ++i)
      if (del[i] && state_.status[size_t(n_ + i)] != kVarBasic) active.push_back(i);
    if (!active.empty() && !exchangeInSlacks(active, del)) {
      ok = false;
      state_.valid = false;
    }
  } else {
    state_.valid = false;
  }
  LpData next = lp_;
  next.deleteRows(del);
  std::vector<int32_t> newOfOld;
  mapRowsById(lp_, next, newOfOld);
  relayout(next, newOfOld);
  return ok;
}

bool DualSimplex::reconcileTo(const LpData& live) {
  // state_ (valid) is on the checkpoint's rows (lp_): rows deleted since get
  // their slacks into the basis, then the state moves onto the live rows.
  std::vector<int32_t> newOfOld;
  mapRowsById(lp_, live, newOfOld);
  std::vector<uint8_t> del(size_t(m_), 0);
  std::vector<int32_t> active;
  int drops = 0;
  for (int i = 0; i < m_; ++i)
    if (newOfOld[size_t(i)] < 0) {
      del[size_t(i)] = 1;
      ++drops;
      if (state_.status[size_t(n_ + i)] != kVarBasic) active.push_back(i);
    }
  ++counters_.reconciles;
  counters_.reconcileDrops += drops;
  counters_.reconcileActive += int64_t(active.size());
  counters_.reconcileAppends += live.numRow() - (m_ - drops);
  bool ok = true;
  if (!active.empty() && !exchangeInSlacks(active, del.data())) {
    ok = false;
    state_.valid = false;
  }
  relayout(live, newOfOld);
  return ok && state_.valid;
}

bool DualSimplex::activate(const Checkpoint& cp) {
  phase1Resume_ = false;
  if (!loaded_ || cp.generation != generation_ || !cp.state.valid) return false;
  if (cp.lp.sameRows(lp_)) return activateRows(cp);
  // Activate on the checkpoint's rows, then reconcile onto the live ones.
  LpData live = lp_;
  invalidateVerifyBase();
  lp_ = cp.lp;
  m_ = lp_.numRow();
  resizeRowArrays();
  factor_.noteLayoutChange();
  buildEligibleFull();
  const bool a1 = activateRows(cp);
  const bool a2 = a1 && reconcileTo(live);
  if (!a1 || !a2) {
    if (!lp_.sameRows(live)) {
      std::vector<int32_t> newOfOld;
      mapRowsById(lp_, live, newOfOld);
      state_.valid = false;
      relayout(live, newOfOld);
    }
    state_.valid = false;
    return false;
  }
  return true;
}

void DualSimplex::checkpointBasis(const Checkpoint& cp, LpBasis& out) const {
  const DualState& s = cp.state;
  std::vector<int32_t> newOfOld;
  mapRowsById(cp.lp.numRow() == s.m ? cp.lp : lp_, lp_, newOfOld);
  out.clear();
  out.valid = true;
  out.exact = false;
  out.col_status.resize(size_t(n_));
  out.row_status.assign(size_t(m_), LpBasisStatus::kBasic);
  auto conv = [](uint8_t st) {
    return st == kVarBasic   ? LpBasisStatus::kBasic
           : st == kVarUpper ? LpBasisStatus::kUpper
           : st == kVarFree  ? LpBasisStatus::kZero
                             : LpBasisStatus::kLower;
  };
  for (int j = 0; j < n_; ++j) out.col_status[size_t(j)] = conv(s.status[size_t(j)]);
  for (int i = 0; i < s.m; ++i) {
    const int k = newOfOld[size_t(i)];
    if (k >= 0) out.row_status[size_t(k)] = conv(s.status[size_t(n_ + i)]);
  }
}

int64_t DualSimplex::boundDifferences(const DualState& s, const double* colLower, const double* colUpper,
                                      const double* rowLower, const double* rowUpper) const {
  // The scaled bound of an edit, as applying the edit writes it.
  int64_t count = 0;
  for (int j = 0; j < n_; ++j)
    count += int64_t(s.lower[size_t(j)] != normBound(colLower[j]) / scale_[size_t(j)] ||
                     s.upper[size_t(j)] != normBound(colUpper[j]) / scale_[size_t(j)]);
  for (int i = 0; i < m_; ++i) {
    const size_t v = size_t(n_ + i);
    count += int64_t(s.lower[v] != normBound(rowLower[i]) / scale_[v] || s.upper[v] != normBound(rowUpper[i]) / scale_[v]);
  }
  return count;
}

}}  // namespace beers::lp
