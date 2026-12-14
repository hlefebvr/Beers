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

// Update columns with at least this many entries mark their
// infeasibilities in a separate branch-free pass.
constexpr int kMarkPassMin = 256;

}  // namespace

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

void DualSimplex::finishOptimalScanned(Result& res, const ExitScan& xs) {
  // finish() changes neither d nor statuses on an Optimal exit without
  // artificial bounds or a phase 1 (both end before the exit scans).
  exitScanned_ = artCount_ == 0 && !phase1Active_ && !needPhase1_;
  exitScanMeasured_ = xs.measured;
  exitScanDual_ = xs.dual;
  exitScanPlain_ = xs.plain;
  finish(res, Status::kOptimal, Decline::kNone);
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
  } else if (cfg_.priceAscendingRows && lp_.rowSortedColumns() && priceRowsCheaper(rho)) {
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
    fixDualInfeasibility(true);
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
        factor_.flagAccuracyFailure();
        polishRounds_ = 0;
        return LoopStep::kContinue;
      }
    }
    if (!s.infeasList.empty() || !dualFeasible()) {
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
  basisRepaired_ = false;  // no dual repair followed the last factorization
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
      // Long columns (or carried arrays) run on the position arrays.
      if (!posValid_ && marksAfter) gatherPositionArrays();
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
        if (marksAfter && !exactUpdate) s.markPositionsAt(ci, c, r, bx, blo, bup, btol);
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
      if (!posValid_ && marksAfter) s.markPositions(ci, c, r, tolP);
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

int DualSimplex::cleanupPrimal(const Request& req) {
  primalFailReason_ = Decline::kDualInfeasibleAfterShift;
  if (costEditSolve_) {
    pCandComplete_ = false;  // shift removal moved reduced costs untracked
    return primalPhase2(req);
  }
  return primalCleanup(req);
}

}}  // namespace beers::lp
