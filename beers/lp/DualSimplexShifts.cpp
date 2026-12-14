// Beers LP dual simplex: cost shifts of unboxed wrong signs, dual phase 1
// (artificial bounds) and shift removal (DualSimplex members).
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

void DualSimplex::repairUnboxed(int v, double dj, int64_t* shiftSource, IndexedVector& g) {
  // dualPhase1 0 (shifts only) is a test setter; the engine runs 3.
  if (cfg_.dualPhase1 == 0 || phase1Active_ || std::fabs(dj) <= cfg_.phase1ShiftLimit * tolD_[size_t(v)]) {
    addShift(v, -dj, shiftSource);
    return;
  }
  // Wrong signs after a basis repair are shifted, never handed to phase 1.
  // The repair made a column nonbasic because the basis holding it was
  // singular (a near-parallel twin is basic); its reduced cost and the
  // duals the inserted logical moved carry the wrong signs.  Phase 1
  // prices exactly those, pivots the removed column back in, and the next
  // refactor removes it again: an alternation that restarts phase 1, and
  // moves every nonbasic to its auxiliary bound, at each round.  The shifts
  // keep the dual loop in phase 2; their removal at the end is the usual
  // shift cleanup.
  if (basisRepaired_) {
    ++counters_.repairShifts;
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
      addShift(v, -dj, nullptr);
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

}}  // namespace beers::lp
