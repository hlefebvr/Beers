// Beers LP dual simplex: construction, model load and sizing, row events
// and the row layout (DualSimplex members).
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

// Process-unique on purpose: a basis tag {serial, generation}
// can travel to another backend's cache with a copied backend basis, and the
// generation is what makes a foreign tag never match.  Lock-free atomic:
// engines on different threads draw from it without a race.
std::atomic<uint64_t> g_generation{1};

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

// ---------------------------------------------------------------------------
// Row events.  The LP's row set changes in place: appended
// rows get basic slacks, deleted rows are removed after their slacks
// were made basic.  The state never holds ghost rows: the factor keeps
// its epoch and translates (BasisFactor: block rows, ghosts), so exports,
// edits and positions are always in live rows.  Checkpoints carry their row
// set (Checkpoint::lp); activation on another row set reconciles.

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

}}  // namespace beers::lp
