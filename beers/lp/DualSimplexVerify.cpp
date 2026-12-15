// Beers LP dual simplex: Optimal verification (incremental and full pass)
// and the exit scan (DualSimplex members).
// Available under the MIT License; see LICENSE.
#include "beers/lp/DualSimplex.h"

#include <algorithm>
#include <functional>
#include <cmath>
#include <cstdio>

#include "beers/lp/Bits.h"
#include "beers/lp/DualSimplexInternal.h"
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

// Sides on which a reduced cost may not point, by status: bit 0 = d < -tol
// violates, bit 1 = d > tol violates (basic and free: both, lower: d < 0,
// upper: d > 0, fixed: none).
constexpr uint8_t kDualSideMask[8] = {3, 1, 2, 3, 0, 0, 0, 0};
inline bool dualViolated(uint8_t st, double d, double tol) {
  const unsigned sides = unsigned(d < -tol) | (unsigned(d > tol) << 1);
  return (kDualSideMask[st & 7] & sides) != 0;
}

}  // namespace

bool DualSimplex::unboxedWrongSign() const {
  // Nonbasic variables without a finite opposite bound whose reduced cost
  // is wrong-signed beyond kUnboxedCleanupTol * tolD (within tolD, so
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
  const bool baseValid = verify_.baseValid;
  const int sinceFull = verify_.sinceFull;
  const std::vector<double> act = verify_.act, actAbs = verify_.actAbs, x = verify_.x;
  const std::vector<int32_t> upd = verify_.upd;
  const double obj = verify_.obj, objC = verify_.objC, objErr = verifyObjErr_;
  const std::vector<uint8_t> varFlag = verify_.varFlag, rowFlag = verify_.rowFlag;
  const std::vector<int32_t> dirtyVars = verify_.dirtyVars, dirtyRows = verify_.dirtyRows;
  const std::vector<double> d = verify_.d, dAllow = verify_.dAllow, dErr = verify_.dErr, y = verify_.y;
  const bool fullOk = verifyFullPass();
  state_ = state;
  counters_ = counters;
  verify_.baseValid = baseValid;
  verify_.sinceFull = sinceFull;
  verify_.act = act;
  verify_.actAbs = actAbs;
  verify_.x = x;
  verify_.upd = upd;
  verify_.obj = obj;
  verify_.objC = objC;
  verifyObjErr_ = objErr;
  verify_.varFlag = varFlag;
  verify_.rowFlag = rowFlag;
  verify_.dirtyVars = dirtyVars;
  verify_.dirtyRows = dirtyRows;
  verify_.d = d;
  verify_.dAllow = dAllow;
  verify_.dErr = dErr;
  verify_.y = y;
  ++g_crossChecks;
  if (incrementalOk && !fullOk) ++g_crossUnsound;
  if (!incrementalOk && fullOk) ++g_crossConservative;
}

bool DualSimplex::verifyOptimal() {
  const bool polished = polishCheckClean_;
  polishCheckClean_ = false;
  if (cfg_.incrementalVerify && verify_.baseValid && verify_.sinceFull < kVerifyFullPeriod) {
    const int r = verifyIncremental();
    if (r >= 0 && g_verifyCrossCheck.load(std::memory_order_relaxed)) crossCheckVerify(r == 1);
    if (r >= 0) {
      polishClean_ = r == 1 && polished && verify_.baseValid;
      return r == 1;
    }
  }
  const bool ok = verifyFullPass();
  polishClean_ = ok && polished && verify_.baseValid;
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
  verify_.rows.clear();
  verify_.cols.clear();
  auto addRow = [&](int i) {
    if (!verify_.actRow[size_t(i)]) {
      verify_.actRow[size_t(i)] = 1;
      verify_.rows.push_back(i);
    }
  };
  int64_t work = 0;
  auto addCol = [&](int j) {
    if (!verify_.colStamp[size_t(j)]) {
      verify_.colStamp[size_t(j)] = 1;
      verify_.cols.push_back(j);
      work += 1 + cs[j + 1] - cs[j];
    }
  };
  // Collect the columns to recheck first (their recomputation dominates);
  // give up early when the full pass is cheaper.
  for (int32_t v : verify_.dirtyVars)
    if (v < n_) {
      addCol(v);
      work += cs[v + 1] - cs[v];
    }
  // Rows whose dual moved: row-wise delta updates of the verified reduced
  // costs (work = the rows' lengths).
  for (int32_t i : verify_.dirtyRows) {
    work += rs[i + 1] - rs[i];
    if (work > limit) break;
  }
  if (work > limit) {
    for (int32_t j : verify_.cols) verify_.colStamp[size_t(j)] = 0;
    verify_.cols.clear();
    counters_.cycles[kCycVerify] += cycles() - t0;
    return -1;
  }
  ++counters_.verifications;
  constexpr double kU = 1.1102230246251565e-16;
  unsigned badAll = 0;
  double* const act = verify_.act.data();
  double* const actAbs = verify_.actAbs.data();
  int32_t* const upd = verify_.upd.data();
  CompSum obj;
  obj.s = verify_.obj;
  obj.c = verify_.objC;
  for (int32_t v : verify_.dirtyVars) {
    verify_.varFlag[size_t(v)] = 0;
    if (v >= n_) {
      addRow(v - n_);
      continue;
    }
    const double xj = s.x[size_t(v)];
    badAll |= unsigned(outside(xj, s.lower[size_t(v)], s.upper[size_t(v)], tolP_[size_t(v)]));
    const double xo = verify_.x[size_t(v)];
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
      verify_.x[size_t(v)] = xj;
    }
  }
  verify_.dirtyVars.clear();
  // Delta updates: d_j^v -= a_ij (y_i - y_i^v) for the non-fixed columns
  // not recomputed fresh; each update's rounding is charged to the column
  // (2 u (|a_ij| (|y_i| + |y_i^v|) + |d_j|)), and a column whose charged
  // drift exceeds kDeltaDriftFraction * tolD_j is recomputed fresh instead.
  verify_.deltaCols.clear();
  {
    // The arrays through local pointers (the stamp stores are byte
    // stores, which otherwise force every member pointer to be reloaded);
    // the same operations per entry in the same order.
    double* const vD = verify_.d.data();
    double* const vErr = verify_.dErr.data();
    uint8_t* const stamp = verify_.colStamp.data();
    const uint8_t* const stat = s.status.data();
    const double* const rv = lp_.rowValue();
    const double* const sd = s.d.data();
    const double* const scost = s.cost.data();
    double* const vy = verify_.y.data();
    uint8_t* const rowFlag = verify_.rowFlag.data();
    for (int32_t i : verify_.dirtyRows) {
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
          verify_.deltaCols.push_back(j);
        }
      }
    }
  }
  verify_.dirtyRows.clear();
  for (int32_t j : verify_.deltaCols) {
    if (verify_.dErr[size_t(j)] > kDeltaDriftFraction * tolD_[size_t(j)]) {
      verify_.colStamp[size_t(j)] = 0;
      addCol(j);  // fresh below
      continue;
    }
    verify_.colStamp[size_t(j)] = 0;
    const uint8_t st = s.status[size_t(j)];
    const double dj = verify_.d[size_t(j)];
    const double tolD = tolD_[size_t(j)] + verify_.dAllow[size_t(j)] + verify_.dErr[size_t(j)];
    badAll |= unsigned(dualViolated(st, dj, tolD) && !rayExempt(j, dj));
    s.d[size_t(j)] = st == kVarBasic ? 0.0 : dj;
    if (((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0)) &&
        s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf)
      s.wrongSign.push_back(j);
  }
  // Reduced costs of the affected columns, as in the full pass.
  for (int32_t j : verify_.cols) {
    verify_.colStamp[size_t(j)] = 0;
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
    verify_.d[size_t(j)] = dj;
    verify_.dAllow[size_t(j)] = allow;
    verify_.dErr[size_t(j)] = 0;
    const double keep = s.d[size_t(j)];
    s.d[size_t(j)] = st == kVarBasic ? 0.0 : st == kVarFixed ? keep : dj;
    if (((st == kVarLower && dj < 0) || (st == kVarUpper && dj > 0)) &&
        s.upper[size_t(j)] - s.lower[size_t(j)] < kLpInf)
      s.wrongSign.push_back(j);
  }
  // Activities and logical signs of the affected rows.
  const int32_t* const rowNnz = rowNnz_.data();
  double objErr = 0;
  for (int32_t i : verify_.rows) {
    verify_.actRow[size_t(i)] = 0;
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
    verify_.obj = obj.s;
    verify_.objC = obj.c;
    ++verify_.sinceFull;
  } else {
    // A violation found from updated sums is settled by the full pass
    // (fresh sums), not declared here.
    verify_.baseValid = false;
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
    verify_.d[size_t(j)] = dj;
    verify_.dAllow[size_t(j)] = allowD;
    verify_.dErr[size_t(j)] = 0;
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
      verify_.act.swap(actScratch_);
      verify_.actAbs.swap(actAbsScratch_);
      std::copy(yScratch_.begin(), yScratch_.begin() + m_, verify_.y.begin());
      for (int j = 0; j < n_; ++j) verify_.x[size_t(j)] = s.x[size_t(j)];
      std::fill(verify_.upd.begin(), verify_.upd.end(), 0);
      verify_.obj = obj.s;
      verify_.objC = obj.c;
      verify_.sinceFull = 0;
      verify_.baseValid = true;
    }
  } else {
    ++counters_.verifyFailures;
  }
  counters_.cycles[kCycVerify] += cycles() - t0;
  return ok;
}

bool DualSimplex::cleanupWrongSign() {
  CycleScope scope_(counters_.extraCycles[kXCleanupWrongSign]);
  DualState& s = state_;
  if (s.wrongSign.empty()) return false;
  const double impact = kCleanupImpact * std::max(1.0, std::fabs(lp_.offset() + s.objective));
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

bool DualSimplex::collectBoxedWrongSign() {
  // a flip needs a wrong sign against 0 (wrongSignBits); candidates
  // are collected in ascending order as by the full pass.
  const uint64_t t0 = cycles();
  ++counters_.boxedScans;
  DualState& s = state_;
  const double impact = kCleanupImpact * std::max(1.0, std::fabs(lp_.offset() + s.objective));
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
  const double impact = kCleanupImpact * std::max(1.0, std::fabs(lp_.offset() + s.objective));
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

}}  // namespace beers::lp
