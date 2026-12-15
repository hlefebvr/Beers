// Beers LP dual simplex: the Lagrangian bound and the cutoff tests
// (DualSimplex members).
// Available under the MIT License; see LICENSE.
#include "beers/lp/DualSimplex.h"

#include <algorithm>
#include <functional>
#include <cmath>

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
  if (c0 && b0 > bound_.target) {
    bound = b0;
    return true;
  }
  // The y0 vectors are kept so that returning b0 after the y' pass
  // needs no third pass: the exported duals (bound_.y/bound_.d) must be those
  // of the returned bound.
  if (c0) {
    std::copy(bound_.y.begin(), bound_.y.end(), bound_.y0.begin());
    std::copy(bound_.d.begin(), bound_.d.end(), bound_.d0.begin());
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
  bound_.y.swap(bound_.y0);
  bound_.d.swap(bound_.d0);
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
  // L is the bound of the LP with every bound
  // relaxed by tolP, L - tolP (sum |d~_j| + sum |y_i|): never above the
  // optimum of a tolerance-feasible LP (an LP infeasible only within tolP
  // would otherwise get an arbitrarily large L through huge y_i).
  const DualState& s = state_;
  ++counters_.cutoffPasses;
  double* const y = bound_.y.data();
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
  if (bound_.target < kLpInf) {
    // a cutoff check first takes L(y) of the unrefined y (any y is a
    // valid multiplier vector).  Refinement only decided the outcome where
    // that y has no finite bound (an infinite-side d~_j above its rounding
    // threshold); a finite unrefined bound gives the refined one's claim
    // or failure, so it is returned as it is.  Refinement then starts from the same BTRAN y.
    std::copy(y, y + m_, bound_.yRaw.begin());
    if (lagrangianBoundOfY(yc, true, bound)) return true;
    ++counters_.cutoffRefines;
    std::copy(bound_.yRaw.begin(), bound_.yRaw.end(), y);
  }
  double* const target = yScratch_.data();
  for (int q = 0; q < m_; ++q) target[q] = yc[size_t(s.head[size_t(q)])];
  refineRowSolution(y, target, kBoundRefineSteps);
  return lagrangianBoundOfY(yc, false, bound);
}

bool DualSimplex::lagrangianBoundOfY(const double* yc, bool stopAtNoClaim, double& bound) {
  const DualState& s = state_;
  double* const y = bound_.y.data();
  for (int i = 0; i < m_; ++i)
    if (s.status[size_t(n_ + i)] == kVarBasic) y[i] = -yc[size_t(n_ + i)];
  {
    // A different y is still a valid multiplier vector: BTRAN
    // noise on the entries that should vanish (y_i ~ 1e-18 against O(1)
    // entries, on rows whose demanded side is infinite) voids claims after
    // cold restores.  Entries below kBoundDropRel * max |y| are
    // set to 0, and so is any entry pointing at an infinite side of its
    // row (its term would be -inf); d~ is computed from this y below.
    double ymax = 0;
    for (int i = 0; i < m_; ++i) ymax = std::max(ymax, std::fabs(y[i]));
    const double drop = kBoundDropRel * ymax;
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
    bound_.d[size_t(j)] = dj;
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
    err += std::fabs(dj) * tolP_[size_t(j)];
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
    err += std::fabs(yi) * tolP_[size_t(n_ + i)];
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
  if (bound_.costNzDirty) {
    bound_.costNz.clear();
    for (int v = 0, nm = n_ + m_; v < nm; ++v)
      if (baseCost_[size_t(v)] != 0) bound_.costNz.push_back(v);
    bound_.costNzDirty = false;
  }
  const double* const x = state_.x.data();
  const double* const c0 = baseCost_.data();
  double L = lp_.offset();
  for (int32_t v : bound_.costNz) L += c0[v] * x[v];
  return L;
}

bool DualSimplex::cutoffTrigger(double cutoff, bool atShiftRemoval) {
  // Screen when the shifted objective is above the cutoff (every
  // iteration); full check only when the screen clears the cutoff; a failed full check
  // backs the next one off geometrically (1, 2, 4, ... kCutoffBackoffCap).
  if (atShiftRemoval ? solveIterations_ == bound_.lastCutoffCheck : solveIterations_ < bound_.nextCutoffAt) return false;
  bool full;
  double est = -kLpInf;
  {
    PassScope p_(counters_, kPassCutoffScreen);
    ++counters_.cutoffScreens;
    est = cutoffScreen();
    full = est > cutoff + kCutoffScreenMargin * (1 + std::fabs(cutoff));
  }
  if (!full) {
    ++counters_.cutoffScreenSkips;
    bound_.nextCutoffAt = solveIterations_ + 1;
    return false;
  }
  bound_.lastCutoffCheck = solveIterations_;
  // The estimate costs O(n + m); it runs only where the last full check's
  // charges (screen less bound) were of the size of the screen's margin.
  if (est == -kLpInf || !(est - cutoff < 2 * bound_.proofCharge) || !cutoffPredictedBelow(est, cutoff)) {
    const bool claimed = cutoffProven(cutoff);
    if (est != -kLpInf && bound_.lastCheck > -kLpInf) bound_.proofCharge = std::max(0.0, est - bound_.lastCheck);
    if (claimed) return true;
  }
  bound_.nextCutoffAt = solveIterations_ + bound_.cutoffBackoff;
  bound_.cutoffBackoff = std::min(2 * bound_.cutoffBackoff, kCutoffBackoffCap);
  return false;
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
  bound_.target = cutoff;
  const bool ok = lagrangianBound(L);
  bound_.target = kLpInf;
  bound_.lastCheck = ok ? L : -kLpInf;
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

}}  // namespace beers::lp
