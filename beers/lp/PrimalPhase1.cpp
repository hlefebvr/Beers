// Primal phase 1 of Beers LP: a primal feasible basis from any factored
// basis, or a verified proof that none exists.
// Available under the MIT License; see LICENSE.
//
// Design: beers_lp_design.md, section 7.1.
//
// Method.  The phase-1 objective is the sum of the basic variables' bound
// violations, f(x) = sum_B max(0, l_v - x_v) + max(0, x_v - u_v), in the
// scaled space (any positive weights give a valid phase 1).  Nonbasic
// variables sit at a bound, so only basics violate.  Around the current
// point f is linear with the composite costs c1_v = -1 (x_v below l_v -
// tolP_v), +1 (above u_v + tolP_v), 0 otherwise (basics; nonbasics 0); its
// duals are y1 = B^-T c1_B and its reduced costs d1_j = -y1^T a_j
// (structurals), d1_{n+i} = y1_i (logicals).  Pricing (Devex on d1, the
// sign rules of phase 2) picks an entering q whose move decreases f at
// rate |d1_q|.
//
// Ratio test (piecewise linear).  Along x_B(t) = x_B - t dir B^{-1} a_q the
// slope of f starts at dir d1_q < 0 and changes only where a violating basic
// reaches the bound it violates: from there on it is feasible, and the
// slope grows by its rate |dir alpha_i| (breakpoints).  Basics moving away
// from their violated bound keep their (already priced) contribution.
// Feasible basics, and violating ones that have become feasible, must not
// leave their box: their bound in the direction of motion blocks (Harris
// two-pass with the tolerance tolP_v, as in phase 2), and so does the range
// of q (a bound flip).  The step is the first breakpoint at which the
// slope becomes non-negative (f is convex along the ray, so this is its
// minimiser) if it comes before every block; otherwise the block.  The
// violating basics pass through their violated bound on the way, so one
// iteration can repair many of them; the number of violations never grows,
// and f strictly decreases on every non-degenerate step.  A breakpoint
// leaving variable leaves at the bound it reached; among the breakpoints
// within its Harris window the largest |alpha| is taken.
//
// Updates.  x_B, the DSE weights (exact or the max rule, as phase 2) and the
// Devex weights are updated as in phase 2.  d1 is updated by the pivot row
// while the composite costs of the basics do not change; when some basic's
// cost changes (it became feasible, or the leaving variable was a violating
// one) y1 and d1 are recomputed (BTRAN of c1_B + PRICE).  Degeneracy: the
// lazy bound perturbation of phase 2 (after primalPerturbAfter zero steps
// degenerate feasible blockers' bounds move outward by (1 + u) scale
// tolP_v); it is removed before the run ends, and a violation it hid lets
// phase 1 continue unperturbed.
//
// Infeasibility.  At a phase-1 optimum with f > 0 (no d1 of the wrong sign,
// on a fresh factor and without perturbation) z_v = y1^T col_v satisfies
// z_v = c1_v on the basics and z_v = -d1_v of the sign its status allows
// on the nonbasics, so max over the bounds of sum_v z_v x_v = -f < 0 while
// every point with A x - s = 0 gives 0: y1 is a Farkas ray.  It is refined
// on the basic columns and certified exactly as the dual loop's rays
// (farkasCheck: infeasible even with every bound relaxed by tolP, rounding
// charged); a ray failing that test declines the solve as
// Unreliable(kUnprovenInfeasible), it never claims.
#include <algorithm>
#include <chrono>
#include <cmath>

#include "beers/lp/DualSimplex.h"

namespace beers { namespace lp {

namespace {

// Compensated sum_v cost_v x_v (the state's objective after a phase-1 run).
double stateObjective(const DualState& s, int nm) {
  double sum = 0, comp = 0;
  for (int v = 0; v < nm; ++v) {
    const double c = s.cost[size_t(v)];
    if (c == 0) continue;
    const double t = c * s.x[size_t(v)];
    const double y = t - comp;
    const double u = sum + y;
    comp = (u - sum) - y;
    sum = u;
  }
  return sum;
}

}  // namespace

int8_t DualSimplex::phase1Sign(int v) const {
  const DualState& s = state_;
  const double x = s.x[size_t(v)], tol = tolP_[size_t(v)];
  if (x < s.lower[size_t(v)] - tol) return -1;
  if (x > s.upper[size_t(v)] + tol) return 1;
  return 0;
}

int DualSimplex::phase1Signs() {
  const DualState& s = state_;
  p1Sign_.resize(size_t(m_));
  int count = 0;
  for (int r = 0; r < m_; ++r) {
    const int8_t sg = phase1Sign(s.head[size_t(r)]);
    p1Sign_[size_t(r)] = sg;
    count += sg != 0;
  }
  return count;
}

void DualSimplex::phase1Duals() {
  ++counters_.primalPhase1Recomputes;
  rowRhs_.clear();
  for (int r = 0; r < m_; ++r)
    if (p1Sign_[size_t(r)] != 0) rowRhs_.set(r, double(p1Sign_[size_t(r)]));
  // Iteration work (charged like the pivot row's BTRAN).
  factor_.solveRow(rowRhs_, rho_, SolveClass::kRow);
  rowRhs_.clear();
  price(rho_);
  std::fill(p1D_.begin(), p1D_.end(), 0.0);
  const double* const av = alphaRow_.values();
  const int32_t* const ai = alphaRow_.index();
  for (int a = 0, c = alphaRow_.count(); a < c; ++a) p1D_[size_t(ai[a])] = -av[ai[a]];
  rho_.clear();
  alphaRow_.clear();
}

void DualSimplex::phase1Ratio(int q, double dir, double slope0, bool perturb, int& r, double& theta,
                              bool& leaveUpper) {
  DualState& s = state_;
  r = -1;
  theta = 0;
  leaveUpper = false;
  const double* const av = alphaCol_.values();
  const int32_t* const ai = alphaCol_.index();
  const int ac = alphaCol_.count();
  // Phase 2's ratio-test scratch (it sizes the four arrays together).
  if (prPos_.size() < size_t(ac)) {
    prPos_.resize(size_t(ac));
    prT_.resize(size_t(ac));
    prRate_.resize(size_t(ac));
    prTol_.resize(size_t(ac));
  }
  int32_t* const cPos = prPos_.data();
  double* const cT = prT_.data();
  double* const cRate = prRate_.data();  // signed rate
  int nc = 0;
  p1Breaks_.clear();
  double thetaMax = s.upper[size_t(q)] - s.lower[size_t(q)];  // bound flip
  auto perturbBound = [&](int v, bool lowerSide) {
    const double tol = tolP_[size_t(v)];
    const double u = drawUniform(v, 2);
    pbFlag_[size_t(v)] = 1;
    pbVar_.push_back(v);
    noteBoundCost(v);
    if (lowerSide) {
      pbSide_.push_back(1);
      pbBound_.push_back(s.lower[size_t(v)]);
      s.lower[size_t(v)] -= (1 + u) * cfg_.primalPerturbScale * tol;
    } else {
      pbSide_.push_back(2);
      pbBound_.push_back(s.upper[size_t(v)]);
      s.upper[size_t(v)] += (1 + u) * cfg_.primalPerturbScale * tol;
    }
    touchVar(v);
    ++counters_.boundPerturbations;
  };
  for (int a = 0; a < ac; ++a) {
    const int i = ai[a];
    const double rate = dir * av[i];
    if (std::fabs(rate) <= 1e-9) continue;
    const int v = s.head[size_t(i)];
    const double tol = tolP_[size_t(v)];
    const double x = s.x[size_t(v)];
    const int8_t sg = p1Sign_[size_t(i)];
    if (rate > 0) {
      // x_v decreases.
      if (sg < 0) continue;  // below its lower bound, moving away
      if (sg > 0) {
        const double up = s.upper[size_t(v)];
        p1Breaks_.push_back({(x - up) / rate, rate, (x - up + tol) / rate, i});
      } else if (perturb && !pbFlag_[size_t(v)] && s.lower[size_t(v)] > -kLpInf && x - s.lower[size_t(v)] <= tol) {
        perturbBound(v, true);
      }
      const double lo = s.lower[size_t(v)];
      if (!(lo > -kLpInf)) continue;
      thetaMax = std::min(thetaMax, (x - lo + tol) / rate);
      cT[nc] = (x - lo) / rate;
    } else {
      // x_v increases.
      if (sg > 0) continue;  // above its upper bound, moving away
      if (sg < 0) {
        const double lo = s.lower[size_t(v)];
        p1Breaks_.push_back({(x - lo) / rate, -rate, (x - lo - tol) / rate, i});
      } else if (perturb && !pbFlag_[size_t(v)] && s.upper[size_t(v)] < kLpInf && s.upper[size_t(v)] - x <= tol) {
        perturbBound(v, false);
      }
      const double up = s.upper[size_t(v)];
      if (!(up < kLpInf)) continue;
      thetaMax = std::min(thetaMax, (x - up - tol) / rate);
      cT[nc] = (x - up) / rate;
    }
    cPos[nc] = i;
    cRate[nc] = rate;
    ++nc;
  }
  // Breakpoints in step order; the slope after each passed one.
  std::sort(p1Breaks_.begin(), p1Breaks_.end(), [](const Phase1Break& a, const Phase1Break& b) {
    return a.theta < b.theta || (a.theta == b.theta && a.pos < b.pos);
  });
  double slope = slope0;
  size_t stop = p1Breaks_.size();
  for (size_t k = 0; k < p1Breaks_.size(); ++k) {
    if (p1Breaks_[k].theta > thetaMax) break;
    slope += p1Breaks_[k].rate;
    if (slope >= 0) {
      stop = k;
      break;
    }
  }
  if (stop < p1Breaks_.size()) {
    // The minimiser along the ray: the breakpoint where the slope turns,
    // or one within its Harris window with a larger pivot.
    const double cap = std::min(thetaMax, p1Breaks_[stop].relax);
    size_t best = stop;
    for (size_t k = stop + 1; k < p1Breaks_.size() && p1Breaks_[k].theta <= cap; ++k)
      if (p1Breaks_[k].rate > p1Breaks_[best].rate) best = k;
    r = p1Breaks_[best].pos;
    theta = std::max(p1Breaks_[best].theta, 0.0);
    leaveUpper = p1Sign_[size_t(r)] > 0;  // leaves at the bound it violated
    return;
  }
  // The slope stays negative up to the first block: Harris pass 2.
  if (thetaMax < kLpInf) {
    double bestAlpha = 0;
    for (int c = 0; c < nc; ++c) {
      const double t = cT[c];
      if (t <= thetaMax && std::fabs(cRate[c]) > bestAlpha) {
        bestAlpha = std::fabs(cRate[c]);
        r = cPos[c];
        theta = std::max(t, 0.0);
        leaveUpper = cRate[c] < 0;
      }
    }
    return;
  }
  // No block at all and the slope still negative after every breakpoint:
  // impossible in exact arithmetic (f >= 0); rounding on tiny rates.  The
  // last breakpoint ends the move (r stays -1 without one).
  if (!p1Breaks_.empty()) {
    const Phase1Break& b = p1Breaks_.back();
    r = b.pos;
    theta = std::max(b.theta, 0.0);
    leaveUpper = p1Sign_[size_t(r)] > 0;
  }
}

bool DualSimplex::phase1Certify() {
  ++counters_.infeasibleChecks;
  hasRay_ = false;
  hasPrimalRay_ = false;
  rowRhs_.clear();
  for (int r = 0; r < m_; ++r)
    if (p1Sign_[size_t(r)] != 0) rowRhs_.set(r, double(p1Sign_[size_t(r)]));
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  rowRhs_.clear();
  std::vector<double>& yb = rayDense_;
  const double* const y = rho_.values();
  for (int i = 0; i < m_; ++i) yb[size_t(i)] = y[i];
  rho_.clear();
  if (cfg_.farkasRefineSteps > 0) {
    p1Target_.resize(size_t(m_));
    for (int r = 0; r < m_; ++r) p1Target_[size_t(r)] = double(p1Sign_[size_t(r)]);
    refineRowSolution(yb.data(), p1Target_.data(), cfg_.farkasRefineSteps);
  }
  if (farkasCheck(-1, 1.0, p1Sign_.data()) == Farkas::kProven) {
    ++counters_.primalPhase1Infeasible;
    return true;
  }
  rayIndex_.clear();
  rayValue_.clear();
  hasRay_ = false;
  ++counters_.primalPhase1Unproven;
  return false;
}

int DualSimplex::phase1Exit(int code) {
  DualState& s = state_;
  rho_.clear();
  alphaRow_.clear();
  alphaCol_.clear();
  tau_.clear();
  for (int32_t v : pRejList_) pRej_[size_t(v)] = 0;
  pRejList_.clear();
  if (!pbVar_.empty()) removeBoundPerturbation();
  if (code == 1) return code;  // the solve declines (the state is dropped)
  // The LP's reduced costs (phase 1 left them stale), the objective and the
  // infeasibility marks of the true bounds.
  recomputeDuals(false);
  s.objective = stateObjective(s, n_ + m_);
  rebuildInfeasibility();
  if (code == 0) {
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
    return code;
  }
  // A limit or Infeasible: the state a dual solve continues from is dual
  // feasible up to cost shifts (flip boxed, shift the rest).
  fixDualInfeasibility(true);
  return code;
}

int DualSimplex::primalPhase1(const Request& req) {
  DualState& s = state_;
  // Devex reference weights of this run (stamped, as in phase 2).
  auto weight = [&](int v) { return pwStamp_[size_t(v)] == pwRun_ ? pWeight_[size_t(v)] : 1.0; };
  auto setWeight = [&](int v, double w) {
    pWeight_[size_t(v)] = w;
    pwStamp_[size_t(v)] = pwRun_;
  };
  auto clearRejected = [&]() {
    for (int32_t v : pRejList_) pRej_[size_t(v)] = 0;
    pRejList_.clear();
  };
  flushPositionX();
  posValid_ = false;
  posCarry_ = false;
  invalidateVerifyBase();
  ++counters_.primalPhase1Runs;
  const int nm = n_ + m_;
  p1D_.assign(size_t(nm), 0.0);
  const double* const colNorm2 = lp_.colNorm2();
  const bool exactWeights = cfg_.primalExactWeights > 0 ||
                            (cfg_.primalExactWeights < 0 &&
                             (cfg_.weightUpdate == 1 || (cfg_.weightUpdate == 0 && m_ <= cfg_.approxWeightRows)) &&
                             !tauOff_);
  clearRejected();
  if (++pwRun_ == 0) {
    std::fill(pwStamp_.begin(), pwStamp_.end(), 0u);
    pwRun_ = 1;
  }
  const int64_t maxIter = testIterationCap >= 0 ? testIterationCap : 50 * int64_t(nm) + 10000;
  int64_t runIt = 0;
  int zeroSteps = 0;
  bool perturbOff = !cfg_.primalPerturb;
  bool freshRetried = false;
  int infeas = phase1Signs();
  if (infeas > 0) phase1Duals();
  for (;;) {
    // Limits and the refactor trigger.
    if (solveIterations_ >= req.iterationLimit || stepWorkDue()) return phase1Exit(3);
    if (req.poll && req.poll(req.pollData, solveIterations_)) return phase1Exit(7);
    if ((runIt & 15) == 15) {
      if (req.interrupt && req.interrupt->load(std::memory_order_relaxed)) return phase1Exit(7);
      if (req.timeLimit < kLpInf &&
          std::chrono::duration<double>(std::chrono::steady_clock::now() - solveStart_).count() > req.timeLimit)
        return phase1Exit(6);
    }
    if (runIt >= maxIter) return phase1Exit(8);
    if (factor_.refactorReason() != RefactorReason::kNone || updateCapDue()) {
      if (!refactorAndRecompute(false)) {
        primalFailReason_ = Decline::kNoFactor;
        return phase1Exit(1);
      }
      infeas = phase1Signs();
      if (infeas > 0) phase1Duals();
    }
    if (infeas == 0) {
      // Feasible; a violation the bound perturbation hid continues the run
      // unperturbed.
      if (!pbVar_.empty()) {
        removeBoundPerturbation();
        perturbOff = true;
        infeas = phase1Signs();
        if (infeas > 0) {
          phase1Duals();
          continue;
        }
      }
      return phase1Exit(0);
    }
    // Pricing: Devex on the phase-1 reduced costs.  Their tolerance is
    // tol_.dual in the units of the phase-1 objective (scaled violations
    // per scaled unit of x_v), not tolD_v: that one converts the LP's cost
    // units and grows with the variable's scale (a logical scaled by 2^24
    // would hide a phase-1 reduced cost of order 1).
    int q = -1;
    {
      double best = 0;
      const uint8_t* const st = s.status.data();
      const double* const d1 = p1D_.data();
      const double tol = tol_.dual;
      for (int v = 0; v < nm; ++v) {
        const uint8_t sv = st[v];
        if (!varEligible(sv)) continue;
        const double dj = d1[v];
        if (!((sv == kVarLower && dj < -tol) || (sv == kVarUpper && dj > tol) ||
              (sv == kVarFree && std::fabs(dj) > tol)))
          continue;
        if (pRej_[size_t(v)]) continue;
        const double score = dj * dj / weight(v);
        if (score > best) {
          best = score;
          q = v;
        }
      }
    }
    if (q < 0) {
      if (!pRejList_.empty()) {
        primalFailReason_ = Decline::kPivotRejected;
        return phase1Exit(1);
      }
      // A phase-1 optimum with violations left: without perturbation, on
      // a fresh factor, then the certificate.
      if (!pbVar_.empty()) {
        removeBoundPerturbation();
        perturbOff = true;
        infeas = phase1Signs();
        if (infeas > 0) phase1Duals();
        continue;
      }
      if (!freshRetried) {
        freshRetried = true;
        if (factor_.numUpdates() > 0) {
          factor_.flagAccuracyFailure();
          continue;
        }
      }
      if (phase1Certify()) return phase1Exit(9);
      primalFailReason_ = Decline::kUnprovenInfeasible;
      return phase1Exit(1);
    }
    const double dir = p1D_[size_t(q)] < 0 ? 1.0 : -1.0;
    factor_.solveVariable(q, alphaCol_, SolveClass::kColumn);
    const bool perturb = !perturbOff && zeroSteps >= cfg_.primalPerturbAfter;
    int r = -1;
    double theta = 0;
    bool leaveUpper = false;
    phase1Ratio(q, dir, dir * p1D_[size_t(q)], perturb, r, theta, leaveUpper);
    const double range = s.upper[size_t(q)] - s.lower[size_t(q)];
    const double* const av = alphaCol_.values();
    const int32_t* const ai = alphaCol_.index();
    const int ac = alphaCol_.count();
    if (r < 0 && !(range < kLpInf)) {
      // No block: d1_q is rounding (the slope cannot stay negative).
      alphaCol_.clear();
      if (pRejList_.size() < 8) {
        pRej_[size_t(q)] = 1;
        pRejList_.push_back(q);
        continue;
      }
      primalFailReason_ = Decline::kPivotRejected;
      return phase1Exit(1);
    }
    if (r < 0 || range <= theta) {
      // Bound flip of q: the basis stays; d1 changes only with the costs.
      const double step = dir * range;
      for (int a = 0; a < ac; ++a) {
        const int i = ai[a];
        const int v = s.head[size_t(i)];
        s.x[size_t(v)] -= step * av[i];
      }
      s.x[size_t(q)] = dir > 0 ? s.upper[size_t(q)] : s.lower[size_t(q)];
      s.status[size_t(q)] = dir > 0 ? kVarUpper : kVarLower;
      bool changed = false;
      for (int a = 0; a < ac; ++a) {
        const int i = ai[a];
        const int8_t ns = phase1Sign(s.head[size_t(i)]);
        if (ns != p1Sign_[size_t(i)]) {
          infeas += (ns != 0) - (p1Sign_[size_t(i)] != 0);
          p1Sign_[size_t(i)] = ns;
          changed = true;
        }
      }
      alphaCol_.clear();
      if (changed && infeas > 0) phase1Duals();
      ++solveIterations_;
      ++runIt;
      ++counters_.primalIterations;
      ++counters_.primalPhase1Iterations;
      ++counters_.primalPhase1Flips;
      continue;
    }
    const double acr = av[r];
    if (std::fabs(acr) < 1e-7) {
      alphaCol_.clear();
      if (pRejList_.size() < 8) {
        pRej_[size_t(q)] = 1;
        pRejList_.push_back(q);
        continue;
      }
      primalFailReason_ = Decline::kPivotRejected;
      return phase1Exit(1);
    }
    const int p = s.head[size_t(r)];
    // Pivot row: BTRAN e_r with its weight, PRICE, alpha consistency.
    double wr = 0;
    rowRhs_.clear();
    rowRhs_.set(r, 1.0);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kRow);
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
      if (++accuracyFailuresThisSolve_ >= 3) {
        primalFailReason_ = Decline::kAccuracy;
        return phase1Exit(1);
      }
      if (accuracyFailuresThisSolve_ == 2) factor_.setRaisedThreshold(true);
      continue;
    }
    if (exactWeights) factor_.solveColumn(rho_, tau_, SolveClass::kTau);
    // Primal and DSE weight update (as phase 2).
    const double step = dir * theta;
    {
      double* const w = s.w.data();
      const double pn2 = p < n_ ? colNorm2[p] : 1.0;
      const double inv = 1.0 / acr;
      const double* const tv = tau_.values();
      const double wMin = tol_.weightMin;
      for (int a = 0; a < ac; ++a) {
        const int i = ai[a];
        const int v = s.head[size_t(i)];
        s.x[size_t(v)] -= step * av[i];
        if (i == r) continue;
        const double k = av[i] * inv;
        w[i] = exactWeights ? std::max(std::max(w[i] - 2 * k * tv[i] + k * k * wr, k * k / pn2), wMin)
                            : std::max(w[i], std::max(k * k * wr, wMin));
      }
      w[r] = std::max(wr * inv * inv, wMin);
    }
    s.x[size_t(p)] = leaveUpper ? s.upper[size_t(p)] : s.lower[size_t(p)];
    s.x[size_t(q)] += step;
    // Phase-1 reduced costs by the pivot row and the Devex weights.
    const double thetaD = p1D_[size_t(q)] / acr;
    const double wq = weight(q);
    {
      const double* const rv = alphaRow_.values();
      const int32_t* const rix = alphaRow_.index();
      const double inv2 = 1.0 / (acr * acr);
      for (int a = 0, c = alphaRow_.count(); a < c; ++a) {
        const int j = rix[a];
        p1D_[size_t(j)] -= thetaD * rv[j];
        if (j == q) continue;
        const double wj = rv[j] * rv[j] * inv2 * wq;
        if (wj > weight(j)) setWeight(j, wj);
      }
    }
    p1D_[size_t(q)] = 0;
    p1D_[size_t(p)] = -thetaD;
    setWeight(p, std::max(wq / (acr * acr), 1.0));
    // Basis change.
    s.head[size_t(r)] = q;
    s.pos[size_t(q)] = r;
    s.pos[size_t(p)] = -1;
    s.status[size_t(q)] = kVarBasic;
    s.d[size_t(q)] = 0;
    s.status[size_t(p)] = s.lower[size_t(p)] == s.upper[size_t(p)] ? kVarFixed : leaveUpper ? kVarUpper : kVarLower;
    if (q < n_) elig_.setEligible(q, false);
    if (p < n_ && s.status[size_t(p)] != kVarFixed) elig_.setEligible(p, true);
    clearRejected();
    factor_.update(r, q, alphaCol_);
    // The composite costs of the moved basics.
    bool changed = false;
    for (int a = 0; a < ac; ++a) {
      const int i = ai[a];
      const int8_t ns = phase1Sign(s.head[size_t(i)]);
      if (ns != p1Sign_[size_t(i)]) {
        infeas += (ns != 0) - (p1Sign_[size_t(i)] != 0);
        p1Sign_[size_t(i)] = ns;
        changed = true;
      }
    }
    if (theta == 0) ++zeroSteps;
    rho_.clear();
    alphaRow_.clear();
    alphaCol_.clear();
    tau_.clear();
    ++solveIterations_;
    ++runIt;
    ++itersSinceRefactor_;
    ++itersSinceFresh_;
    ++counters_.primalIterations;
    ++counters_.primalPhase1Iterations;
    if (changed && infeas > 0) phase1Duals();
  }
}

Result DualSimplex::primalFromInfeasible(const Request& request, Result res) {
  const int c1 = primalPhase1(request);
  primalIters0_ = counters_.primalIterations;
  if (c1 == 9) {
    finish(res, Status::kInfeasible, Decline::kNone);
    return res;
  }
  if (c1 != 0) {
    endPrimal(c1, res);
    return res;
  }
  pCandComplete_ = false;
  ++counters_.primalEntries;
  const int pc = primalPhase2(request);
  primalIters0_ = counters_.primalIterations;
  if (endPrimal(pc, res)) return res;
  return iterate(request, res);
}

}}  // namespace beers::lp
