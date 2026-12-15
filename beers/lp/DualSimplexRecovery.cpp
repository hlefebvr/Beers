// Beers LP dual simplex: the solve entry points, the recovery chain and the
// slack-basis crash (DualSimplex members).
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

void DualSimplex::resetTauSwitch() {
  tauOff_ = false;
  tauDens_ = otherDens_ = 0;
  costlyTau_ = 0;
}

bool DualSimplex::boxedFlip() {
  const int64_t f0 = counters_.cleanupFlips;
  const bool flipped = cleanupWrongSign();
  counters_.boxedScanFlips += counters_.cleanupFlips - f0;
  return flipped;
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
DualSimplex::StandaloneAttempt::StandaloneAttempt(DualSimplex& ds, bool on)
    : ds_(ds), on_(on), keepStandalone_(ds.cfg_.standalone), keepPerturb_(ds.cfg_.entryPerturb) {
  if (!on_) return;
  ds_.cfg_.standalone = true;
  ds_.cfg_.entryPerturb = true;
  ds_.perturbMagValid_ = false;
}

DualSimplex::StandaloneAttempt::~StandaloneAttempt() {
  if (!on_) return;
  ds_.cfg_.standalone = keepStandalone_;
  ds_.cfg_.entryPerturb = keepPerturb_;
  ds_.perturbMagValid_ = false;
}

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
    Result next;
    {
      const StandaloneAttempt attempt(*this, standalone);
      lastResort_ = standalone;
      tolClaim_.valid = false;
      next = solveFromBasisMin(basis, r, WeightMode::kExactIfSmall, nullptr);
      lastResort_ = false;
      tolRayY_.clear();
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
    Result next;
    bool answers = false;
    {
      const StandaloneAttempt attempt(*this, true);
      factor_.setColumnPivotFloor(true);
      lastResort_ = true;
      smallPivotRestart_ = true;
      ++counters_.smallPivotStarts;
      restart = 1;
      next = solveFromBasisMin(basis, attemptRequest(), WeightMode::kExactIfSmall, nullptr);
      used += next.iterations;
      counters_.recoveryIterations[int(Recovery::kStandalone)] += next.iterations;
      answers = next.status != Status::kUnreliable && !claimable;
      if (claimable && next.status == Status::kOptimal) {
        const LpCount before = used;
        answers = smallPivotRefutes(attemptRequest, next, used);
        counters_.recoveryIterations[int(Recovery::kStandalone)] += used - before;
      }
      lastResort_ = false;
      smallPivotRestart_ = false;
      tolRayY_.clear();
      factor_.setColumnPivotFloor(false);
    }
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
  bound_.lastCutoffCheck = -1000000;
  bound_.nextCutoffAt = 0;
  bound_.cutoffBackoff = 1;
  hasRay_ = false;
  hasPrimalRay_ = false;
  exportBoundDuals_ = false;
  lastDualBound_ = -kLpInf;
  ++counters_.solves;
  ++counters_.coldSolves;
  basisRepaired_ = false;  // set again by this solve's own factorization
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
      primal_.candComplete = false;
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
  bound_.lastCutoffCheck = -1000000;
  bound_.nextCutoffAt = 0;
  bound_.cutoffBackoff = 1;
  hasRay_ = false;
  hasPrimalRay_ = false;
  exportBoundDuals_ = false;
  lastDualBound_ = -kLpInf;
  ++counters_.solves;
  ++counters_.warmSolves;
  artM_ = 0;
  solvePhase1Choice_ = -1;
  // A repaired factorization of an earlier solve does not reach this
  // solve's dual repairs: that solve can end (a primal finish) without the
  // dual repair the flag is meant for, and the wrong signs here come from
  // this solve's edits.
  basisRepaired_ = false;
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
      primal_.candComplete = wasDualFeasible;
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
      const bool useCand = costEditSolve_ && primal_.candComplete && !primalMethod;
      const bool dualInf = useCand ? candidatesDualInfeasible() : (!dualFeasible() || unboxedWrongSign());
      if (dualInf) {
        ++counters_.primalEntries;
        if (!useCand) primal_.candComplete = false;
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
      fixDualInfeasibilityIn(primal_.cand, true);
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

}}  // namespace beers::lp
