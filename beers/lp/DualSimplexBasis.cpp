// Beers LP dual simplex: refactor and fresh values, DSE weights, dual
// infeasibility repair, basis install and bound edits (DualSimplex members).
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

// fixDualInfeasibility's test: a nonbasic (non-fixed) variable whose reduced
// cost is wrong-signed beyond tol (lower d < -tol, upper d > tol, free both).
inline bool dualFixDue(uint8_t st, double d, double tol) {
  return (st == kVarLower && d < -tol) || (st == kVarUpper && d > tol) || (st == kVarFree && std::fabs(d) > tol);
}

}  // namespace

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
  basisRepaired_ = !repl.empty();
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
  recomputePrimal();
  recomputeDuals(true);
  CompSum obj;
  for (int v = 0, nm = n_ + m_; v < nm; ++v)
    if (s.cost[size_t(v)] != 0) obj.add(s.cost[size_t(v)] * s.x[size_t(v)]);
  s.objective = obj.value();
  rebuildInfeasibility();
  itersSinceFresh_ = 0;
  const double drift = std::max(lastPrimalDrift_, lastDualDrift_);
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
  basisRepaired_ = false;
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
  basisRepaired_ = false;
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
        return false;
      }
    }
  }
  if (basics != m_) return false;  // repairs belong to the refactor path
  const int h = int(enterList_.size());
  const int updateCap = tol_.maxUpdates;
  if (factor_.numUpdates() + h > updateCap) {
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

}}  // namespace beers::lp
