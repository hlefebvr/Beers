// Beers LP dual simplex: Farkas certificates, tolerance-based infeasibility
// claims and unbounded-ray certificates (DualSimplex members).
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

  // Refinement towards ybar^T B = sign e_r^T reduces BTRAN noise on
  // basic columns with an infinite side to rounding level.
  double* const target = yScratch_.data();
  for (int q = 0; q < m_; ++q) target[q] = q == r ? sign : 0.0;
  refineRowSolution(yb.data(), target, kFarkasRefineSteps);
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
  ExactSum& sum = farkas_.exactSum;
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
  //    kFarkasDropRel * max|ybar| are set to 0 as well.  This drop only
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
  const double yDrop = relativeDrop ? kFarkasDropRel * ymax : 0.0;
  farkas_.relativeDrops = false;
  farkas_.massVars.clear();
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
        if (std::isinf(b) && (farkas_.tolerant || std::fabs(yv) <= tol_.candidate)) {
          keep = false;
          if (farkas_.tolerant) farkas_.massVars.push_back(v);
        } else if (std::fabs(yv) <= yDrop) {
          keep = false;
          if (!std::isinf(b)) farkas_.relativeDrops = true;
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
  // an ignored entry's value (farkas_.signUnsure), and a proof is a
  // tolerance proof unless that sign is the evaluated one or zero.
  // An entry so ignored whose exact value z_j (ExactSum over the products
  // ybar_i a_ij as stored) is not zero makes the vector no exact
  // certificate: it is one only up to that rounding, and every proof
  // built on it is reported as a tolerance proof (farkas_.roundingSkip).
  // The test that ignores the entry, and so every claim, is unchanged.
  // The pass only lists the ignored entries (farkas_.ignored); their exact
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
    farkas_.infMass = 0;
    farkas_.roundingSkip = false;
    farkas_.ignored.clear();
    farkas_.signUnsure.clear();
    claim = true;
    int voidCol = -1;
    double voidZ = 0;
    // Sparse ybar -> row-wise sums (0 - sum = -z exactly).
    const bool rowwise =
        rowwiseReducedCosts(lp_, yb.data(), nullptr, zeroCost_.data(), rowwiseFraction(), zRow, zabsRow);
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
          farkas_.ignored.push_back(j);
        } else {
          errM += tau * std::max(std::fabs(lo), std::fabs(up));
          absSum.add(tau / scale_[size_t(j)]);
        }
        continue;
      }
      const double b = zd > 0 ? trueUpper(j) : trueLower(j);
      if (std::isinf(b)) {
        if (std::fabs(zd) <= tau) {
          farkas_.ignored.push_back(j);
          continue;
        }
        if (farkas_.tolerant) {
          // The tolerance test: the entry is not charged, its mass is
          // summed (toleranceCandidate bounds it).
          farkas_.infMass += std::fabs(zd);
          if (s.status[size_t(j)] != kVarBasic) farkas_.massVars.push_back(j);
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
          farkas_.signUnsure.push_back(zd > 0 ? j : ~j);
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
  const bool labelRead = farkas_.tolerant ? farkas_.infMass == 0 : lhs < 0 || !cfg_.certifiedInfeasible;
  if (finite && labelRead) {
    for (int j : farkas_.ignored)
      if (farkasExactSign(j) != 0) {
        farkas_.roundingSkip = true;
        break;
      }
    for (size_t a = 0; a < farkas_.signUnsure.size() && !farkas_.roundingSkip; ++a) {
      const int32_t k = farkas_.signUnsure[a];
      const int exact = farkasExactSign(k >= 0 ? k : ~k);
      if (exact != 0 && exact != (k >= 0 ? 1 : -1)) farkas_.roundingSkip = true;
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
  farkas_.gap = -M.value();
  farkas_.gapError = errM;
  if (farkas_.tolerant) {
    // Not a certificate of any kind by itself (toleranceCandidate decides).
    hasRay_ = false;
    return Farkas::kMargin;
  }
  hasRay_ = lhs < 0;
  if (hasRay_) {
    proofKind_ = farkas_.roundingSkip ? ProofKind::kTolerance : ProofKind::kCertified;
    proofSkipLabel_ = farkas_.roundingSkip;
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
  farkas_.tolerant = true;
  const Farkas f = farkasCheck(p, sign, nullptr, relativeDrop);
  farkas_.tolerant = false;
  gap = farkas_.gap;
  err = farkas_.gapError;
  mu = f == Farkas::kVoid ? kLpInf : farkas_.infMass;
  return f != Farkas::kVoid && mu <= tol_.candidate && gap - err >= (1 - kAbsoluteRoundingShare) * tol &&
         gap - err >= mu * (tol / kU);
}

// One round of the mass move of toleranceCandidate.  The nonbasic
// variables j that carried the last tolerance test's unbounded mass
// (farkas_.massVars: structurals on an infinite side above their rounding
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
// last check is its check (farkas_.massVars for the next round).
// -1: nothing to propose; y, target unchanged.
int DualSimplex::toleranceMix(int p, double sign, std::vector<double>& y, std::vector<double>& target, double& gap,
                              double& err, double& mu) {
  const int k = int(farkas_.massVars.size());
  if (k == 0 || k > kToleranceMixVars || alphaCol_.count() != 0) return -1;
  const DualState& s = state_;
  const int r = s.pos[size_t(p)];
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  // Rows of the system: alpha_j by position, then -z_j.
  const size_t w = size_t(m_) + 1;
  std::vector<double>& M = farkas_.mixMatrix;
  M.assign(size_t(k) * w, 0.0);
  for (int a = 0; a < k; ++a) {
    const int j = farkas_.massVars[size_t(a)];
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
  std::vector<uint8_t>& eligible = farkas_.mixEligible;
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
  std::vector<std::pair<int, double>>& props = farkas_.mixProposals;
  std::vector<int>& propEnd = farkas_.mixProposalEnd;
  props.clear();
  propEnd.clear();
  if (k == 1) {
    std::vector<std::pair<double, int>>& order = farkas_.mixOrder;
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
    std::vector<uint8_t>& rowDone = farkas_.mixRowDone;
    rowDone.assign(size_t(k), 0);
    std::vector<std::pair<int, int>>& piv = farkas_.mixPivots;  // (row, position)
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
  std::vector<double>& ty = farkas_.mixTryY;
  std::vector<double>& tt = farkas_.mixTryTarget;
  std::vector<double>& by = farkas_.mixBestY;
  std::vector<double>& bt = farkas_.mixBestTarget;
  double bestMu = kLpInf;
  bool bestLast = false;
  for (size_t c = 0; c < propEnd.size(); ++c) {
    ty.assign(y.begin(), y.end());
    tt.assign(target.begin(), target.end());
    for (int e = c == 0 ? 0 : propEnd[c - 1]; e < propEnd[c]; ++e)
      tt[size_t(props[size_t(e)].first)] += props[size_t(e)].second;
    refineRowSolution(ty.data(), tt.data(), 2);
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
    if (mm < bestMu && !farkas_.massVars.empty()) {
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
    gap = farkas_.gap;
    err = farkas_.gapError;
    mu = farkas_.infMass;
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
// exact tests checked (tolRayY_) is checked again with farkas_.tolerant:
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
  const double gap0 = farkas_.gap, err0 = farkas_.gapError;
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
  if (!pass && farkas_.relativeDrops) {
    std::copy(tolRayY_.begin(), tolRayY_.end(), rayDense_.begin());
    pass = toleranceTest(p, sign, false, gap, err, mu);
    if (pass) ++counters_.toleranceUndropped;
  }
  if (!pass && !farkas_.massVars.empty()) {
    // The last test ran without a relative drop (none was made, or the
    // second pass): its mass is that of tolRayY_ as given.
    std::vector<double>& y = farkas_.mixY;
    std::vector<double>& target = farkas_.mixTarget;
    y.assign(tolRayY_.begin(), tolRayY_.end());
    target.assign(size_t(m_), 0.0);
    target[size_t(s.pos[size_t(p)])] = sign;
    for (int round = 0; round < kToleranceMixRounds && !pass && !farkas_.massVars.empty(); ++round) {
      const int moved = toleranceMix(p, sign, y, target, gap, err, mu);
      if (moved < 0) break;
      pass = moved > 0;
    }
    if (pass) ++counters_.toleranceMixed;
  }
  tolRayY_.clear();
  farkas_.gap = gap0;
  farkas_.gapError = err0;
  if (!pass) return;
  const double radius = mu > 0 ? (gap - err) / mu : kLpInf;
  // A candidate of the default vector is preferred to one of the further
  // vectors, whatever their radii: a step with a candidate of the default
  // vector claims the same ray as without the further vectors.
  if (tolClaim_.valid && (extra ? !tolClaim_.extra || !(radius > tolClaim_.radius)
                                : !tolClaim_.extra && !(radius > tolClaim_.radius)))
    return;
  tolClaim_.valid = true;
  tolClaim_.extra = extra;
  tolClaim_.radius = radius;
  tolClaim_.roundingSkip = farkas_.roundingSkip;
  tolClaim_.index = rayIndex_;
  tolClaim_.value = rayValue_;
}

int DualSimplex::rayCertificate(int q, double dir) {
  // The ray r (scaled): r_q = dir, r_head(i) = -dir alpha_i (alphaCol_).
  // Components at or below 1e-9 max |alpha| are dropped (as the ratio
  // tests do).  0: some kept component is blocked, or A r_x - r_s fails
  // the 1e-9 relative residual check; 1: c^T r < 0 beyond its rounding and
  // tolD_q (verifyUnbounded's improving test); 2: |c^T r| within
  // max(1e-9 sum |c_j r_j|, kRayZeroFraction tolD_q), i.e. d_q = c^T r / dir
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
  if (std::fabs(c) <= std::max(1e-9 * crAbs, kRayZeroFraction * tq)) return 2;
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
  // takes such d_q from ~100 tolD to ~1e-9 tolD).  After kMaxNoiseRefines
  // refinements in a solve, a d_q within tolD (only the unboxed cleanup
  // threshold of 0.01 tolD flags it) is exempted for the rest of the solve
  // (2); beyond tolD the refinements continue up to 4 x kMaxNoiseRefines.
  // 0: not a zero-cost ray, or out of refinements (the caller's
  // unboundedness / decline path).
  if (!cfg_.rayExemptOn || rayCertificate(q, dir) != 2) return 0;
  const bool within = std::fabs(state_.d[size_t(q)]) <= tolD_[size_t(q)];
  if (noiseRefines_ >= kMaxNoiseRefines && within) return exemptRay(q, dir) ? 2 : 0;
  if (noiseRefines_ >= 4 * kMaxNoiseRefines) return 0;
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
    return false;
  }
  hasPrimalRay_ = true;
  return true;
}

}}  // namespace beers::lp
