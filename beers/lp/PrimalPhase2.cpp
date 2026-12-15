// Beers LP: primal clean-up, cost edits and primal phase 2 (DualSimplex
// members).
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

}  // namespace

int DualSimplex::primalCleanup(const Request& req, bool boxedImpact) {
  CycleScope scope_(counters_.extraCycles[kXPrimalCleanup]);
  DualState& s = state_;
  ++counters_.primalCleanups;
  invalidateVerifyBase();
  const int nm = n_ + m_;
  const int maxIter = 10 * (m_ + 10);
  const double* const colNorm2 = lp_.colNorm2();
  const double impact = kCleanupImpact * std::max(1.0, std::fabs(lp_.offset() + s.objective));
  // Dantzig pricing without an anti-degeneracy measure: a run of zero
  // steps can circle a primal degenerate vertex until the iteration limit.
  // After kCleanupZeroRun of them in a row the engine's primal phase 2
  // takes over from the reached basis (its lazy bound perturbation acts
  // after primalPerturbAfter zero steps).
  int zeroRun = 0;
  for (int it = 0; it < maxIter; ++it) {
    if (zeroRun >= kCleanupZeroRun) {
      primal_.candComplete = false;
      return primalPhase2(req);
    }
    if (faults_.primalCleanupAfter >= 0 && it >= faults_.primalCleanupAfter) {
      faults_.primalCleanupAfter = -1;  // one-shot test hook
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
      // objective impact |d_j| * range exceeds kCleanupImpact, also inside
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
  bound_.costNzDirty = true;
  if (perturb_.valid && size_t(j) < perturb_.mag.size()) {
    perturbMagEntry(j);
    perturb_.candValid = false;
  }
  if (!costEdited_[size_t(j)]) {
    costEdited_[size_t(j)] = 1;
    costEditList_.push_back(j);
  }
  if (verify_.baseValid) {
    // The verified objective is sum base cost * verified value: keep it so
    // for the new cost; the column's reduced cost is rechecked fresh.
    CompSum o;
    o.s = verify_.obj;
    o.c = verify_.objC;
    o.add(c * verify_.x[size_t(j)]);
    o.add(-old * verify_.x[size_t(j)]);
    verify_.obj = o.s;
    verify_.objC = o.c;
    touchVar(j);
  }
}

int DualSimplex::applyCostEdits(const Edits& edits) {
  CycleScope scope_(counters_.primalCycles[kPrimCostEntry]);
  DualState& s = state_;
  for (int32_t v : primal_.cand) primal_.inCand[size_t(v)] = 0;
  primal_.cand.clear();
  auto addCand = [&](int v) {
    if (!primal_.inCand[size_t(v)]) {
      primal_.inCand[size_t(v)] = 1;
      primal_.cand.push_back(v);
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
    if (verify_.baseValid) {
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
  // kUnboxedCleanupTol * tolD_v without a finite opposite bound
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
  for (int32_t v : primal_.cand)
    if (phase2Violated(v)) return true;
  return false;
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
  for (size_t a = 0; a < primal_.boundVar.size(); ++a) {
    const int v = primal_.boundVar[a];
    const double tb = primal_.boundTrue[a];
    primal_.boundFlag[size_t(v)] = 0;
    noteBoundCost(v);
    if (primal_.boundSide[a] == 1)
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
    if ((primal_.boundSide[a] == 1 && st == kVarLower) || (primal_.boundSide[a] == 2 && st == kVarUpper)) {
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
  primal_.boundVar.clear();
  primal_.boundSide.clear();
  primal_.boundTrue.clear();
  if (moved)
    applyColumnDelta(colRhs_);
  else
    colRhs_.clear();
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
  if (!primal_.inCand[size_t(v)]) {
    primal_.inCand[size_t(v)] = 1;
    primal_.cand.push_back(v);
  }
}

void DualSimplex::primalRebuild() {
  DualState& s = state_;
  const int nm = n_ + m_;
  for (int32_t v : primal_.cand) primal_.inCand[size_t(v)] = 0;
  primal_.cand.clear();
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
  for (int32_t v : primal_.rejList) primal_.rej[size_t(v)] = 0;
  primal_.rejList.clear();
}

inline double DualSimplex::primalWeight(int v) const {
  return primal_.weightStamp[size_t(v)] == primal_.weightRun ? primal_.weight[size_t(v)] : 1.0;
}

inline void DualSimplex::primalSetWeight(int v, double w) {
  primal_.weight[size_t(v)] = w;
  primal_.weightStamp[size_t(v)] = primal_.weightRun;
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
    for (size_t a = 0; a < primal_.cand.size(); ++a) {
      const int v = primal_.cand[a];
      const double dj = s.d[size_t(v)];
      if (!(exempt ? phase2Violated(v) : violated(v, dj))) {
        primal_.inCand[size_t(v)] = 0;
        continue;
      }
      primal_.cand[k++] = v;
      if (primal_.rej[size_t(v)]) continue;
      const double score = cfg_.primalPricing == 1 ? dj * dj / primalWeight(v) : std::fabs(dj) / tolD_[size_t(v)];
      if (score > best || (score == best && v < q)) {
        best = score;
        q = v;
      }
    }
    primal_.cand.resize(k);
  }
  if (q < 0) {
    // Only candidates whose pivots were below the pivot tolerance are left
    // (primalPivotRow): the run ends there when each one's wrong sign is
    // within tolD (exemptSmallPivot), else it declines.
    bool rejected = false;
    for (int32_t v : primal_.rejList)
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
    if (primal_.ratioPos.size() < size_t(ac)) {
      primal_.ratioPos.resize(size_t(ac));
      primal_.ratioT.resize(size_t(ac));
      primal_.ratioRate.resize(size_t(ac));
      primal_.ratioTol.resize(size_t(ac));
    }
    int32_t* const cPos = primal_.ratioPos.data();
    double* const cT = primal_.ratioT.data();
    double* const cRate = primal_.ratioRate.data();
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
    const bool branchFree = (primal_.branchFree || (++primal_.scans & 15) == 0) && !lastResort_;
    const double rateMin = lastResort_ ? 1e-7 : 1e-9;
    if (branchFree) {
      if (primal_.ratioPert.size() < size_t(ac)) primal_.ratioPert.resize(size_t(ac));
      int np = 0;
      nc = primalRatioCandidates(ac, ai, av, dir, head, lo, up, xv, tolP, perturbNow, primal_.boundFlag.data(), cPos, cRate, cT,
                                 primal_.ratioTol.data(), primal_.ratioPert.data(), np, signChanges);
      for (int k = 0; k < np; ++k) {
        const int c = primal_.ratioPert[size_t(k)];
        const int v = head[cPos[c]];
        const double tol = tolP[v];
        const double u = double(nextRandom(rng_) >> 11) * (1.0 / 9007199254740992.0);
        primal_.boundFlag[size_t(v)] = 1;
        primal_.boundVar.push_back(v);
        noteBoundCost(v);
        if (cRate[c] > 0) {
          primal_.boundSide.push_back(1);
          primal_.boundTrue.push_back(lo[v]);
          lo[v] -= (1 + u) * kPrimalPerturbScale * tol;
          cT[c] = xv[v] - lo[v];
        } else {
          primal_.boundSide.push_back(2);
          primal_.boundTrue.push_back(up[v]);
          up[v] += (1 + u) * kPrimalPerturbScale * tol;
          cT[c] = xv[v] - up[v];
        }
        touchVar(v);
        ++counters_.boundPerturbations;
      }
      thetaMax = primalRatioBound(nc, cRate, cT, primal_.ratioTol.data(), thetaMax);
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
          if (perturbNow && !primal_.boundFlag[size_t(v)] && xv[v] - lo[v] <= tol) {
            const double u = double(nextRandom(rng_) >> 11) * (1.0 / 9007199254740992.0);
            primal_.boundFlag[size_t(v)] = 1;
            primal_.boundVar.push_back(v);
            noteBoundCost(v);
            primal_.boundSide.push_back(1);
            primal_.boundTrue.push_back(lo[v]);
            lo[v] -= (1 + u) * kPrimalPerturbScale * tol;
            touchVar(v);
            ++counters_.boundPerturbations;
          }
          t = (xv[v] - lo[v] + tol) / rate;
          cT[nc] = (xv[v] - lo[v]) / rate;
        } else {
          if (!(up[v] < kLpInf)) continue;
          if (perturbNow && !primal_.boundFlag[size_t(v)] && up[v] - xv[v] <= tol) {
            const double u = double(nextRandom(rng_) >> 11) * (1.0 / 9007199254740992.0);
            primal_.boundFlag[size_t(v)] = 1;
            primal_.boundVar.push_back(v);
            noteBoundCost(v);
            primal_.boundSide.push_back(2);
            primal_.boundTrue.push_back(up[v]);
            up[v] += (1 + u) * kPrimalPerturbScale * tol;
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
    if (branchFree) primal_.branchFree = 5 * int64_t(signChanges) > 2 * int64_t(ac);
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
    const bool touch = verify_.baseValid;
    const int32_t* const head = s.head.data();
    double* const xv = s.x.data();
    const double* const lo = s.lower.data();
    const double* const up = s.upper.data();
    const double* const cost = s.cost.data();
    const double* const tolP = tolP_.data();
    double* const iv = s.infeasVal.data();
    uint8_t* const inList = s.inList.data();
    const uint8_t* const vflag = touch ? verify_.varFlag.data() : nullptr;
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
  if (std::fabs(acr) < 1e-7 && primal_.rejList.size() < 8) {
    // Another entering candidate first (the run declined here).
    alphaCol_.clear();
    primal_.rej[size_t(q)] = 1;
    primal_.rejList.push_back(q);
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
    const bool touch = verify_.baseValid;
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
      const uint8_t* const vflag = touch ? verify_.varFlag.data() : nullptr;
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
      double* const pw = primal_.weight.data();
      uint32_t* const pws = primal_.weightStamp.data();
      const uint8_t* const inCand = primal_.inCand.data();
      const uint32_t run = primal_.weightRun;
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
    if (!primal_.inCand[size_t(p)] && phase2Violated(p)) primalAddCand(p);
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
  if (!primal_.boundVar.empty()) {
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
  L.exactWeights = primalExactWeightsRule();
  if (!primal_.candComplete) primalRebuild();
  primal_.candComplete = false;  // maintained only inside this run
  primalClearRejected();
  // Devex reference framework: the nonbasics at the start of this run
  // (weights 1), stamped instead of cleared.
  restampDevexReference();
  L.maxIter = iterationCap(L.nm);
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

}}  // namespace beers::lp
