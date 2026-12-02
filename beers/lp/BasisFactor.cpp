// Available under the MIT License; see LICENSE.
#include "beers/lp/BasisFactor.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "beers/lp/BasisFactorImpl.h"

namespace beers { namespace lp {

using factor_impl::benchStats;
using factor_impl::tsc;

namespace {
constexpr int kMaxSpareEpochs = 8;
// Released epochs kept for reuse (EpochPool).
constexpr int kMaxPooledEpochs = 8;
}  // namespace

// An epoch sleeps only when that stops holding at least this much.
constexpr size_t kMinSleepBytes = 16384;

void BasisFactor::setup(const LpData& lp, const Tolerances& tol, bool rowIndex) {
  lp_ = &lp;
  cur_ = &lp;
  maxRows_ = 0;
  layout_ = RowLayout();
  headFKey_ = HeadKey();
  tol_ = tol;
  rowIndex_ = rowIndex;
  current_.reset();
  spare_.clear();
  // A new LP: epochs of the old one (other column count) are not reused.
  pool_ = std::make_shared<EpochPool>();
  const int m = lp.numRow();
  work_.setup(m, tol_.indexedFill);
  minorRowOfRow_.assign(size_t(m), -1);
  const int n = lp.numCol();
  headT_.assign(size_t(m), -1);
  posT_.assign(size_t(n + m), -1);
  stateValid_ = dirtyValid_ = false;
  cv_.setup(n, tol_.indexedFill);
  bRow_.setup(m, tol_.indexedFill);
  posStamp_.setup(m);
  cstats_ = CompactStats();
  ftWork_.setup(m + 64, tol_.indexedFill);
  ftSpike_.setup(m + 64, tol_.indexedFill);
  ftEta_.setup(m + 64, tol_.indexedFill);
  ftSpikeVar_ = -1;
  ftAutoNext_ = false;
  ftAvgInit_[0] = ftAvgInit_[1] = false;
  epc_ = EpochCounters();
  ftShadowSkip_ = ftShadowBackoff_ = 0;
  // ftStats_ accumulate over the object lifetime (a model reload calls setup again).
  ftPath_[0] = ftPath_[1] = PathState();
  for (auto& line : paths_)
    for (PathState& ps : line) ps = PathState();
  growRows(m);
}

void BasisFactor::EpochRecycler::operator()(FactorEpoch* e) const {
  if (const std::shared_ptr<EpochPool> p = pool.lock()) {
    std::lock_guard<std::mutex> lock(p->mu);
    if (int(p->free.size()) < kMaxPooledEpochs) {
      p->free.push_back(e);
      return;
    }
  }
  delete e;
}

size_t FactorEpoch::trySleep() {
  if (!retired() || asleep()) return 0;
  const size_t gain = etas.sleepGain() + cetas.sleepGain();
  const size_t pools = etas.sleepableBytes() + cetas.sleepableBytes();
  if (gain < kMinSleepBytes || 2 * gain < pools) return 0;
  etas.sleep();
  cetas.sleep();
  return gain;
}

void BasisFactor::retireEpoch(std::shared_ptr<FactorEpoch>&& e) {
  e->retiredFlag = true;
  spare_.push_back(std::move(e));
}

void BasisFactor::wakeEpoch(FactorEpoch& e, bool content) {
  e.retiredFlag = false;
  if (!e.asleep()) return;
  const uint64_t c0 = tsc();
  e.etas.wake(content);
  e.cetas.wake(content);
  sleepStats_.wakeCycles += tsc() - c0;
  ++sleepStats_.wakes;
}

std::shared_ptr<FactorEpoch> BasisFactor::obtainEpoch() {
  for (size_t a = 0; a < spare_.size(); ++a) {
    if (spare_[a].use_count() != 1) continue;
    std::shared_ptr<FactorEpoch> e = std::move(spare_[a]);
    spare_.erase(spare_.begin() + long(a));
    wakeEpoch(*e, false);
    // Clear the structural map through the previous pivots only.
    for (int32_t j : e->varOfPivot) e->pivotOfVar[size_t(j)] = -1;
    e->varOfPivot.clear();
    return e;
  }
  FactorEpoch* raw = nullptr;
  {
    std::lock_guard<std::mutex> lock(pool_->mu);
    if (!pool_->free.empty()) {
      raw = pool_->free.back();
      pool_->free.pop_back();
    }
  }
  if (raw) {
    wakeEpoch(*raw, false);
    for (int32_t j : raw->varOfPivot) raw->pivotOfVar[size_t(j)] = -1;
    raw->varOfPivot.clear();
  } else {
    raw = new FactorEpoch();
    raw->pivotOfVar.assign(size_t(lp_->numCol()), -1);
    ++epochAllocs_;
  }
  return std::shared_ptr<FactorEpoch>(raw, EpochRecycler{pool_});
}

bool BasisFactor::refactor(int32_t* head, const double* rowLower, const double* rowUpper,
                           std::vector<Replacement>* repaired) {
  // The new epoch is built on the live LP (row events since the last
  // build are absorbed here: compaction of deleted rows, appended rows join).
  lp_ = cur_;
  growRows(cur_->numRow());
  const int n = lp_->numCol(), m = lp_->numRow();
  const uint64_t r0 = tsc();
  uint64_t rMinor = 0, rMaps = 0;
  ++rprof_.calls;
  if (ftMode_ == FtMode::kAuto && current_) ftDecide(*current_);
  lastEndedFt_ = current_ && current_->ft;
  accuracyFailure_ = deferredActivation_ = updateRejected_ = false;
  etaWork_ = 0;
  clearCompactState();
  if (current_) {
    retireEpoch(std::move(current_));
    current_.reset();
  }
  if (int(spare_.size()) > kMaxSpareEpochs) {
    // Drop references to epochs held by marks first (the marks keep them).
    for (size_t a = 0; a < spare_.size() && int(spare_.size()) > kMaxSpareEpochs;) {
      if (spare_[a].use_count() > 1)
        spare_.erase(spare_.begin() + long(a));
      else
        ++a;
    }
  }
  std::shared_ptr<FactorEpoch> ep = obtainEpoch();
  FactorEpoch& e = *ep;
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  const double* const cval = lp_->colValue();
  const double threshold = raised_ ? tol_.pivotThresholdRaised : tol_.pivotThreshold;

  for (int attempt = 0; attempt < 2; ++attempt) {
    // Classify positions and rows.
    e.numCol = n;
    e.numRow = m;
    e.head0.assign(head, head + m);
    e.logicalPos.assign(size_t(m), -1);
    // Duplicate check without an (n + m) stamp: logicals through
    // logicalPos, structurals through a -2 mark in pivotOfVar (cleared via
    // varOfPivot, which lists the marked structurals until the pivot maps
    // overwrite it).
    for (int32_t j : e.varOfPivot) e.pivotOfVar[size_t(j)] = -1;
    // Sized m (an upper bound of k) and trimmed below: no push_back in the
    // loop.  pivotOfPos is reset here too (logical positions keep -1).
    e.varOfPivot.resize(size_t(m));
    posOfMinorCol_.resize(size_t(m));
    e.pivotOfPos.resize(size_t(m));
    bool bad = false;
    int32_t* const pov = e.pivotOfVar.data();
    int32_t* const lpos = e.logicalPos.data();
    int32_t* const vop = e.varOfPivot.data();
    int32_t* const pomc = posOfMinorCol_.data();
    int32_t* const pop = e.pivotOfPos.data();
    int nS = 0;
    for (int r = 0; r < m; ++r) {
      const int j = head[r];
      pop[r] = -1;
      if (unsigned(j) >= unsigned(n + m)) {
        bad = true;
        break;
      }
      if (j >= n) {
        if (lpos[j - n] >= 0) {
          bad = true;
          break;
        }
        lpos[j - n] = r;
      } else {
        if (pov[j] == -2) {
          bad = true;
          break;
        }
        pov[j] = -2;
        vop[nS] = j;
        pomc[nS] = r;
        ++nS;
      }
    }
    e.varOfPivot.resize(size_t(nS));
    posOfMinorCol_.resize(size_t(nS));
    if (bad) {
      spare_.push_back(std::move(ep));
      lp_ = current_ ? &current_->lpv : cur_;
      return false;
    }
    const int k = nS;
    e.k = k;
    e.rowTag.resize(size_t(m));
    e.slackPos.resize(size_t(m));
    e.numDeferred = 0;
    // Branch-free row split (the minor/slack pattern is irregular).
    rowOfMinorRow_.resize(size_t(m) + 1);
    {
      int32_t* const mrr = minorRowOfRow_.data();
      int32_t* const rmr = rowOfMinorRow_.data();
      int8_t* const tag = e.rowTag.data();
      int32_t* const sp = e.slackPos.data();
      int cnt = 0;
      for (int i = 0; i < m; ++i) {
        const int32_t lp = lpos[i];
        const int minor = lp < 0;
        mrr[i] = minor ? cnt : -2 - lp;  // slack rows spill to their position
        rmr[cnt] = i;
        cnt += minor;
        tag[i] = minor ? kRowMinor : kRowSlack;
        sp[i] = lp;
      }
      rowOfMinorRow_.resize(size_t(cnt));
    }
    if (rowLower && rowUpper) {
      for (int i = 0; i < m; ++i)
        if (lpos[i] >= 0 && rowLower[i] == -kLpInf && rowUpper[i] == kLpInf) {
          e.rowTag[size_t(i)] = kRowDeferred;
          e.slackPos[size_t(i)] = -1;
          minorRowOfRow_[size_t(i)] = -1;
          ++e.numDeferred;
        }
    }
    if (int(rowOfMinorRow_.size()) != k) {
      spare_.push_back(std::move(ep));
      lp_ = current_ ? &current_->lpv : cur_;
      return false;
    }
    // The minor is read straight from the CSC through the row map.
    mStart_.resize(size_t(k));
    mEnd_.resize(size_t(k));
    e.structuralNnz = 0;
    for (int c = 0; c < k; ++c) {
      const int j = head[posOfMinorCol_[size_t(c)]];
      mStart_[size_t(c)] = cstart[j];
      mEnd_[size_t(c)] = cstart[j + 1];
      e.structuralNnz += cstart[j + 1] - cstart[j];
    }
    const uint64_t rb0 = tsc();
    const bool full = e.minor.build(k, mStart_.data(), mEnd_.data(), rindex, cval, minorRowOfRow_.data(), tol_,
                                    threshold, ws_, &e.a21Col, columnFloor_);
    const uint64_t rb1 = tsc();
    rMinor += rb1 - rb0;
    e.a21Nnz = int64_t(e.a21Col.target.size());
    if (!full) {
      if (attempt == 1) break;
      // Replace dependent structurals by logicals of the dependent rows.
      const auto& dc = e.minor.dependentCols();
      const auto& dr = e.minor.dependentRows();
      for (size_t d = 0; d < dc.size() && d < dr.size(); ++d) {
        const int r = posOfMinorCol_[size_t(dc[d])];
        const int32_t inserted = n + rowOfMinorRow_[size_t(dr[d])];
        if (repaired) repaired->push_back({r, head[r], inserted});
        head[r] = inserted;
      }
      continue;
    }
    // Pivot maps.
    e.posOfPivot.resize(size_t(k));
    e.varOfPivot.resize(size_t(k));
    e.rowOfPivot.resize(size_t(k));
    e.pivotOfRow.resize(size_t(m));
    const auto& colOfPiv = e.minor.colOfPivot();
    const auto& rowOfPiv = e.minor.rowOfPivot();
    for (int t = 0; t < k; ++t) {
      const int r = posOfMinorCol_[size_t(colOfPiv[size_t(t)])];
      e.posOfPivot[size_t(t)] = r;
      e.varOfPivot[size_t(t)] = head[r];
      e.pivotOfVar[size_t(head[r])] = t;
      e.rowOfPivot[size_t(t)] = rowOfMinorRow_[size_t(rowOfPiv[size_t(t)])];
      e.pivotOfPos[size_t(r)] = t;
    }
    const auto& pivOfRow = e.minor.pivotOfRow();
    for (int i = 0; i < m; ++i) {
      const int lr = minorRowOfRow_[size_t(i)];
      e.pivotOfRow[size_t(i)] = lr >= 0 ? pivOfRow[size_t(lr)] : -1;
    }
    // Row-wise A21 by logical position (counting sort of the spill).
    {
      const auto& sp = e.a21Col;
      const size_t nnz = sp.target.size();
      e.a21RowStart.assign(size_t(m) + 1, 0);
      int32_t* const rs = e.a21RowStart.data();
      for (size_t q = 0; q < nnz; ++q) ++rs[sp.target[q] + 1];
      for (int r = 0; r < m; ++r) rs[r + 1] += rs[r];
      e.a21RowPivot.resize(nnz);
      e.a21RowValue.resize(nnz);
      std::vector<int32_t>& next = mStart_;
      next.assign(e.a21RowStart.begin(), e.a21RowStart.end() - 1);
      const auto& pivOfCol = e.minor.pivotOfCol();
      for (int c = 0; c < k; ++c) {
        const int t = pivOfCol[size_t(c)];
        for (int32_t q = sp.start[size_t(c)]; q < sp.start[size_t(c) + 1]; ++q) {
          const int32_t p = next[size_t(sp.target[size_t(q)])]++;
          e.a21RowPivot[size_t(p)] = t;
          e.a21RowValue[size_t(p)] = sp.value[size_t(q)];
        }
      }
      e.a21Pivots.clear();
      for (int t = 0; t < k; ++t) {
        const int c = colOfPiv[size_t(t)];
        if (sp.start[size_t(c) + 1] > sp.start[size_t(c)]) e.a21Pivots.push_back(t);
      }
    }
    const uint64_t rRest0 = tsc();
    rMaps += rRest0 - rb1;
    e.compact = etaMode_ == EtaMode::kCompact ||
                (etaMode_ == EtaMode::kAuto && double(e.a21Nnz) >= compactShare * double(e.structuralNnz) &&
                 e.structuralNnz > 0);
    for (int32_t i : e.actRows) e.actOfRow[size_t(i)] = -1;
    e.actRows.clear();
    e.actStart.assign(1, 0);
    e.actVar.clear();
    e.actVal.clear();
    if (e.actOfRow.size() != size_t(m)) e.actOfRow.assign(size_t(m), -1);
    // The full file is reset in both modes: the B0 kernels of a compact
    // epoch (t = 0) apply it, and a recycled epoch may carry old slots.
    {
      // Forrest-Tomlin epochs: no deferred rows (their
      // components are never produced) and a full-rank minor.
      const bool ftOk = e.numDeferred == 0 && e.minor.rank() == k;
      // Before the first decision (no ratio sample yet) a large
      // minor starts in FT: PFI epochs there store dense alpha columns
      // (eta-work refactors after a few dozen updates) and the sampled
      // start (shadow, backoff) spends the first epochs of a short run in
      // PFI.  The rule may leave FT as usual.
      const bool ftFirst = ftMode_ == FtMode::kAuto && !ftAvgInit_[0] && !ftAvgInit_[1] && tol_.ftLargeMinor > 0 &&
                           k >= tol_.ftLargeMinor;
      e.ft = ftOk && (ftMode_ == FtMode::kOn || (ftMode_ == FtMode::kAuto && (ftAutoNext_ || ftFirst)));
      e.ftAltCompact = e.compact;
      if (e.ft) e.compact = true;
      // kAuto: PFI epochs sample the shadow structure (mode ratio) unless
      // the backoff pauses it.
      const bool sample =
          ftMode_ == FtMode::kAuto && !e.ft && ftShadowSkip_ == 0 && epc_.samples < tol_.ftAutoMinUpdates;
      if (ftMode_ == FtMode::kAuto && !e.ft && ftShadowSkip_ > 0) --ftShadowSkip_;
      e.ftShadow = ftOk && !e.ft && sample;
      if (e.ft || e.ftShadow)
        e.ftu.reset(e.minor, e.pivotOfPos.data(), m, n);
      else
        e.ftu.deactivate();
      if (benchStats()) {
        ++ftStats_.epochs;
        ftStats_.ftEpochs += e.ft;
      }
    }
    e.etas.reset(m, rowIndex_ && !e.compact);
    if (e.compact) e.cetas.reset(n);
    {
      // Build cost R in eta-entry units.
      const MinorFactor::Stats& st = e.minor.stats();
      rprof_.parts[0] += double(st.schurUpdates);
      rprof_.parts[1] += double(st.markowitzPivots);
      rprof_.parts[2] += double(st.singletonPivots);
      rprof_.parts[3] += double(st.densePivots);
      rprof_.parts[4] += double(e.structuralNnz);
      rprof_.parts[5] += double(m);
      e.buildWork = tol_.refactorWeightEntry * double(st.schurUpdates) +
                    tol_.refactorWeightPivot * double(st.markowitzPivots) +
                    tol_.refactorWeightSingleton * double(st.singletonPivots) +
                    tol_.refactorWeightDensePivot * double(st.densePivots) +
                    tol_.refactorWeightInput * double(e.structuralNnz) + tol_.refactorWeightRow * double(m);
      // The recompute every rule refactor runs (one FTRAN + one BTRAN
      // through the fresh factor, PRICE over the nonbasic columns) and the
      // full verification pass it forces at the next Optimal claim.
      const double nnzA = double(lp_->colStart()[n]);
      const double ftran = double(e.minor.fill()) + double(e.a21Nnz) + double(m);
      const double recompute = 2 * ftran + (nnzA - double(e.structuralNnz)) + (nnzA + double(n) + double(m));
      rprof_.parts[6] += recompute;
      rprof_.parts[7] += e.buildWork;  // weighted build part
      e.buildCost = e.buildWork;
      e.buildWork += tol_.refactorWeightRecompute * recompute + tol_.refactorWeightRecomputeRow * double(m);
    }
    e.lpv = *cur_;
    current_ = std::move(ep);
    lp_ = &current_->lpv;
    layout_.valid = false;
    // Factor-space header of the fresh epoch (row-event layout translation).
    setHeadF(e.head0.data(), m);
    if (e.compact && !e.ft) rebuildCompactState();
    ++builds_;
    buildFill_ += e.minor.fill();
    lastFill_ = e.minor.fill();
    const uint64_t r1 = tsc();
    rprof_.cycles[0] += (rRest0 - r0) - rMinor - rMaps;
    rprof_.cycles[1] += rMinor;
    rprof_.cycles[2] += rMaps;
    rprof_.cycles[3] += r1 - rRest0;
    return true;
  }
  spare_.push_back(std::move(ep));
  lp_ = current_ ? &current_->lpv : cur_;
  return false;
}

inline void BasisFactor::scatterRhs(int i, double v, IndexedVector& out) {
  const FactorEpoch& e = *current_;
  BEERS_LP_ROW_CHECK(e, i);
  const int t = e.pivotOfRow[size_t(i)];
  if (t >= 0)
    work_.add(t, v);
  else if (e.slackPos[size_t(i)] >= 0)
    out.add(e.slackPos[size_t(i)], -v);
}

void BasisFactor::finishColumn(IndexedVector& out, SolveClass cls) {
  const FactorEpoch& e = *current_;
  PathState* const ps = paths_[int(cls)];
  const uint64_t m0 = tsc();
  uint64_t m1 = m0, m2 = m0;
  if (e.k) {
    e.minor.solveLower(work_, ps[0], tol_, pathMode_, ws_);
    m1 = tsc();
    e.minor.solveUpper(work_, ps[1], tol_, pathMode_, ws_);
    m2 = tsc();
    noteMinor();
  }
  if (benchStats()) {
    eprof_.minorCycles[0] += m1 - m0;
    eprof_.minorCycles[1] += m2 - m1;
  }
  // x_S into positions, then x_L += A21 x_S over the compact copy.
  const int32_t* const posOfPivot = e.posOfPivot.data();
  const int32_t* const colOfPiv = e.minor.colOfPivot().data();
  const int32_t* const aStart = e.a21Col.start.data();
  const int32_t* const aTarget = e.a21Col.target.data();
  const double* const aValue = e.a21Col.value.data();
  double* const w = work_.values();
  // Index maintenance only pays when the result stays sparse: bound the
  // result size by the touched x_S and their A21 lengths (O(count)).
  bool sparse = work_.indexed();
  if (sparse) {
    const int32_t* const idx = work_.index();
    int64_t bound = out.count();
    const int64_t limit = int64_t(tol_.indexedFill * out.dim());
    for (int a = 0, na = work_.count(); a < na && bound <= limit; ++a) {
      const int c = colOfPiv[idx[a]];
      bound += 1 + aStart[c + 1] - aStart[c];
    }
    sparse = bound <= limit;
  }
  if (sparse) {
    const int32_t* const idx = work_.index();
    for (int a = 0, na = work_.count(); a < na; ++a) {
      const int t = idx[a];
      const double wt = w[t];
      if (wt == 0) continue;
      w[t] = 0;  // The pivot-space vector is cleared on the way
      out.add(posOfPivot[t], wt);
      const int c = colOfPiv[t];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q) out.add(aTarget[q], aValue[q] * wt);
    }
  } else {
    // Dense result: accumulate without index maintenance.
    out.dropIndex();
    double* const ov = out.values();
    auto expand = [&](int t) {
      const double wt = w[t];
      if (wt == 0) return;
      w[t] = 0;
      ov[posOfPivot[t]] += wt;
      const int c = colOfPiv[t];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q) ov[aTarget[q]] += aValue[q] * wt;
    };
    if (work_.indexed()) {
      const int32_t* const idx = work_.index();
      for (int a = 0, na = work_.count(); a < na; ++a) expand(idx[a]);
    } else {
      for (int t = 0, k = e.k; t < k; ++t) expand(t);
    }
  }
  work_.markCleared();
  {
    const uint64_t c0 = tsc();
    const int64_t w = e.etas.applyForward(out);
    if (benchStats()) eprof_.cycles += tsc() - c0;
    noteEtaWork(w, cls);
  }
  out.pack(tol_.drop);
  if (benchStats()) eprof_.minorCycles[2] += tsc() - m2;
}

void BasisFactor::solveColumnE(const IndexedVector& rhs, IndexedVector& out, SolveClass cls) {
  if (current_->ft && current_->ftu.count() > 0) {
    solveColumnFt(rhs, out, cls, -1);
    noteSolve(out, cls);
    return;
  }
  if (current_->compact && (current_->cetas.count() > 0 || !current_->actRows.empty())) {
    solveColumnCompact(rhs, out, cls);
    noteSolve(out, cls);
    return;
  }
  out.clear();
  work_.setDim(current_->k);
  const double* const v = rhs.values();
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a)
      if (v[idx[a]] != 0) scatterRhs(idx[a], v[idx[a]], out);
  } else {
    // Epoch rows only (rhs may be a scratch vector of a larger dimension).
    for (int i = 0, m = std::min(rhs.dim(), current_->numRow); i < m; ++i)
      if (v[i] != 0) scatterRhs(i, v[i], out);
  }
  finishColumn(out, cls);
  noteSolve(out, cls);
}

void BasisFactor::solveVariableE(int j, IndexedVector& out, SolveClass cls) {
  const int n = lp_->numCol();
  if (current_->ft && current_->ftu.count() > 0) {
    if (j >= n) {
      bRow_.set(j - n, -1.0);
    } else {
      const int32_t* const cstart = lp_->colStart();
      const int32_t* const rindex = lp_->rowIndex();
      const double* const cval = lp_->colValue();
      for (int32_t q = cstart[j]; q < cstart[j + 1]; ++q) bRow_.add(rindex[q], cval[q]);
    }
    solveColumnFt(bRow_, out, cls, j);
    bRow_.clear();
    noteSolve(out, cls);
    return;
  }
  if (current_->compact && (current_->cetas.count() > 0 || !current_->actRows.empty())) {
    if (j >= n) {
      bRow_.set(j - n, -1.0);
    } else {
      const int32_t* const cstart = lp_->colStart();
      const int32_t* const rindex = lp_->rowIndex();
      const double* const cval = lp_->colValue();
      for (int32_t q = cstart[j]; q < cstart[j + 1]; ++q) bRow_.add(rindex[q], cval[q]);
    }
    solveColumnCompact(bRow_, out, cls);
    bRow_.clear();
    noteSolve(out, cls);
    return;
  }
  out.clear();
  work_.setDim(current_->k);
  if (j >= n) {
    scatterRhs(j - n, -1.0, out);
  } else {
    const int32_t* const cstart = lp_->colStart();
    const int32_t* const rindex = lp_->rowIndex();
    const double* const cval = lp_->colValue();
    for (int32_t q = cstart[j]; q < cstart[j + 1]; ++q) scatterRhs(rindex[q], cval[q], out);
  }
  finishColumn(out, cls);
  noteSolve(out, cls);
}

void BasisFactor::solveRowE(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  if (current_->ft && current_->ftu.count() > 0) {
    solveRowFt(c, y, cls);
    noteSolve(y, cls);
    return;
  }
  if (current_->compact && (current_->cetas.count() > 0 || !current_->actRows.empty())) {
    solveRowCompact(c, y, cls);
    noteSolve(y, cls);
    return;
  }
  const FactorEpoch& e = *current_;
  const int m = lp_->numRow(), n = lp_->numCol();
  y.clear();
  // Eta pass first (B_t^T = E_t^T ... E_1^T B0^T).
  const EtaFile& etas = e.etas;
  if (etas.count()) {
    const bool rowPath =
        etas.hasRowIndex() && c.indexed() &&
        (double(etas.liveEntries()) > tol_.rowIndexEtaFactor * m || etas.count() > tol_.rowIndexMinUpdates) &&
        double(c.count()) < tol_.rowIndexRhsDensity * m;
    const uint64_t c0 = tsc();
    const int64_t w = etas.applyBackward(c, rowPath);
    if (benchStats()) eprof_.cycles += tsc() - c0;
    noteEtaWork(w, cls);
  }
  work_.setDim(e.k);
  const int32_t* const pivotOfPos = e.pivotOfPos.data();
  const int32_t* const head0 = e.head0.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  double* const cv = c.values();
  // y's entries are written once each (the logical rows of R2 here,
  // the R1 rows of the pivots below: disjoint), so the final drop of tiny
  // entries is applied as they are written.  nw counts the writes the
  // unfused form appended (v != 0): beyond y's index capacity that form
  // ended non-indexed and its pack rebuilt the index by position, which
  // the end of this function then repeats.
  const double drop = tol_.drop;
  int nw = 0;
  auto putY = [&](int i, double v) {
    if (v == 0) return;
    ++nw;
    if (std::fabs(v) < drop) return;
    y.addFresh(i, v);
  };
  auto gather = [&](int r) {
    const double v = cv[r];
    const int t0 = pivotOfPos[r];
    if (t0 >= 0) {
      work_.add(t0, v);
    } else {
      putY(head0[r] - n, -v);
      for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q) work_.add(aPivot[q], aValue[q] * v);
    }
  };
  if (c.indexed()) {
    // c is consumed: its listed positions are zeroed on the way.
    const int32_t* const idx = c.index();
    for (int a = 0, na = c.count(); a < na; ++a) {
      const int r = idx[a];
      if (cv[r] != 0) gather(r);
      cv[r] = 0;
    }
    c.markCleared();
  } else {
    for (int r = 0; r < m; ++r)
      if (cv[r] != 0) gather(r);
    c.clear();
  }
  PathState* const ps = paths_[int(cls)];
  if (e.k) {
    const uint64_t m0 = tsc();
    e.minor.solveUpperT(work_, ps[2], tol_, pathMode_, ws_);
    const uint64_t m1 = tsc();
    e.minor.solveLowerT(work_, ps[3], tol_, pathMode_, ws_);
    if (benchStats()) {
      eprof_.minorCycles[3] += m1 - m0;
      eprof_.minorCycles[4] += tsc() - m1;
    }
    noteMinor();
  }
  double* const w = work_.values();
  const int32_t* const rowOfPivot = e.rowOfPivot.data();
  // The pivot-space vector is cleared on the way.
  if (work_.indexed()) {
    const int32_t* const idx = work_.index();
    for (int a = 0, na = work_.count(); a < na; ++a) {
      const int t = idx[a];
      putY(rowOfPivot[t], w[t]);
      w[t] = 0;
    }
  } else {
    for (int t = 0; t < e.k; ++t) {
      putY(rowOfPivot[t], w[t]);
      w[t] = 0;
    }
  }
  work_.markCleared();
  if (nw > y.limit()) {
    y.dropIndex();
    y.pack(drop);
  }
  noteSolve(y, cls);
}

bool BasisFactor::update(int position, const IndexedVector& alphaCol) {
  // Untranslated (no entering variable to map): refused while rows were
  // appended or deleted since the epoch was built (the caller refactors).
  if (ensureLayout()) {
    ++lstats_.blockRejects;
    updateRejected_ = true;
    return false;
  }
  return updateFullE(position, alphaCol);
}

bool BasisFactor::updateFullE(int position, const IndexedVector& alphaCol) {
  if (current_->compact) {  // the entering variable is required
    updateRejected_ = true;
    return false;
  }
  sampleKappa();
  const int64_t s0 = current_->etas.liveEntries();
  if (!current_->etas.append(position, alphaCol, tol_)) {
    updateRejected_ = true;
    return false;
  }
  {
    // Entering variable unknown here (the three-argument update records it).
    FactorEpoch& e = *current_;
    const int t = etaCount(e);
    if (int(e.slotPos.size()) <= t) {
      e.slotPos.resize(size_t(t) + 16, -1);
      e.slotEnter.resize(size_t(t) + 16, -1);
    }
    e.slotPos[size_t(t)] = position;
    e.slotEnter[size_t(t)] = -1;
  }
  return true;
}

bool BasisFactor::exchange(int position, int q, IndexedVector& alpha, double minRelPivot) {
  solveVariable(q, alpha, SolveClass::kColumn);
  double amax = 0;
  const double* const v = alpha.values();
  if (alpha.indexed()) {
    for (int a = 0; a < alpha.count(); ++a) amax = std::max(amax, std::fabs(v[alpha.index()[a]]));
  } else {
    for (int i = 0; i < alpha.dim(); ++i) amax = std::max(amax, std::fabs(v[i]));
  }
  if (std::fabs(v[position]) < minRelPivot * amax) return false;
  return update(position, q, alpha);
}

bool BasisFactor::rowNormsSquared(double* w) {
  if (!current_ || etaCount(*current_) != 0 || !current_->actRows.empty()) return false;
  if (ensureLayout()) return false;  // The block-diagonal seeding runs on the epoch's rows only
  const FactorEpoch& e = *current_;
  const int m = lp_->numRow();
  const int k = e.minor.rank();
  if (k != e.k) return false;
  constexpr int NB = MinorFactor::kSeedBlock;
  seedBlock_.assign(size_t(k) * NB, 0.0);
  double* const X = seedBlock_.data();
  const int32_t* const pivotOfPos = e.pivotOfPos.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  // Row r of B^{-1} is y = B^{-T} e_r: a structural position (pivot t0)
  // puts e_{t0} into the minor's BTRAN; a logical position of row i gives
  // y_i = -1 and the minor rhs a21_i (its row of A on the basic
  // structurals).  ||y||^2 = (logical ? 1 : 0) + ||minor result||^2 (the
  // minor's rows map one to one onto rows).
  //
  // Positions are processed in the order of the first pivot their
  // minor rhs touches (counting sort), so each block's U^T pass starts at
  // its smallest first pivot; a logical position without A21 entries needs
  // no solve (w = 1).  Each column's arithmetic is unchanged by the
  // blocking (solveTransposedBlock), so the weights are bitwise those of
  // positional blocks.
  seedKey_.resize(size_t(m));
  seedOrder_.resize(size_t(m));
  seedCount_.assign(size_t(k) + 2, 0);
  int32_t* const key = seedKey_.data();
  int32_t* const cnt = seedCount_.data();
  for (int r = 0; r < m; ++r) {
    const int t0 = pivotOfPos[r];
    int kr = t0;
    if (t0 < 0) {
      kr = k;  // no minor rhs
      for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q) kr = std::min(kr, int(aPivot[q]));
    }
    key[r] = kr;
    ++cnt[kr + 1];
  }
  for (int t = 0; t <= k; ++t) cnt[t + 1] += cnt[t];
  int32_t* const order = seedOrder_.data();
  for (int r = 0; r < m; ++r) order[cnt[key[r]]++] = r;
  // cnt[k] now = number of positions with a minor rhs (keys < k).
  const int solved = k > 0 ? cnt[k - 1] : 0;
  for (int a = solved; a < m; ++a) w[order[a]] = 1.0;  // logical, empty A21 row
  for (int a0 = 0; a0 < solved; a0 += NB) {
    const int nb = std::min(NB, solved - a0);
    double base[NB];
    for (int b = 0; b < NB; ++b) base[b] = 0;
    for (int b = 0; b < nb; ++b) {
      const int r = order[a0 + b];
      const int t0 = pivotOfPos[r];
      if (t0 >= 0) {
        X[size_t(t0) * NB + b] = 1.0;
      } else {
        base[b] = 1.0;
        for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q) X[size_t(aPivot[q]) * NB + b] += aValue[q];
      }
    }
    e.minor.solveTransposedBlock(X, key[order[a0]]);
    double acc[NB];
    for (int b = 0; b < NB; ++b) acc[b] = 0;
    for (int t = 0; t < k; ++t) {
      double* const xt = X + size_t(t) * NB;
      for (int b = 0; b < NB; ++b) {
        acc[b] += xt[b] * xt[b];
        xt[b] = 0;
      }
    }
    for (int b = 0; b < nb; ++b) w[order[a0 + b]] = base[b] + acc[b];
  }
  return true;
}

FactorMark BasisFactor::mark() const {
  FactorMark mk;
  if (!current_) return mk;
  mk.epoch = current_;
  mk.t = etaCount(*current_);
  mk.serial = etaSerial(*current_, mk.t);
  mk.epochId = etaSerial(*current_, 0);
  return mk;
}

bool BasisFactor::restore(const FactorMark& mk) {
  if (!mk.epoch || mk.t < 0) return false;
  FactorEpoch& me = *mk.epoch;
  if (mk.t > etaCount(me) || etaSerial(me, mk.t) != mk.serial || etaSerial(me, 0) != mk.epochId) return false;
  const bool sameEpoch = mk.epoch == current_;
  if (!sameEpoch) {
    for (size_t a = 0; a < spare_.size(); ++a)
      if (spare_[a] == mk.epoch) {
        spare_.erase(spare_.begin() + long(a));
        break;
      }
    if (current_) retireEpoch(std::move(current_));
    current_ = mk.epoch;
    wakeEpoch(*current_, true);
    lp_ = &current_->lpv;
  }
  layout_.valid = false;
  if (me.ft) {
    me.ftu.truncate(mk.t);
    me.cetas.truncate(mk.t);
    clearCompactState();
    updateRejected_ = false;
    return true;
  } else if (me.ftShadow) {
    if (me.ftu.count() >= mk.t)
      me.ftu.truncate(mk.t);
    else
      me.ftShadow = false;
  }
  if (me.compact) {
    CompactEtaFile& ce = me.cetas;
    if (sameEpoch && stateValid_) {
      // Undo the dropped exchanges on the tracked header.
      for (int j = ce.count(); j > mk.t; --j) {
        const int p = ce.pivotPosition(j);
        const int32_t lv = ce.leaving(j), q = ce.entering(j);
        posT_[size_t(q)] = -1;
        posT_[size_t(lv)] = p;
        headT_[size_t(p)] = lv;
      }
      ce.truncate(mk.t);
      dirtyValid_ = false;
    } else {
      ce.truncate(mk.t);
      rebuildCompactState();
    }
  } else {
    me.etas.truncate(mk.t);
    clearCompactState();
  }
  updateRejected_ = false;
  return true;
}

void BasisFactor::sampleKappa() {
  if (workPaused_) return;
  const int64_t S = storedS();
  if (S > 0) {
    const double k = double(etaWork_) / double(S);
    kappa_ = kappaInit_ ? (1 - tol_.kappaAlpha) * kappa_ + tol_.kappaAlpha * k : k;
    kappaInit_ = true;
  }
  etaWork_ = 0;
}

// Each slot also counts one unit (the per-slot test every pass pays), so
// S_t = entries + t and P_t = entry prefixes + t (t + 1) / 2: still exact
// integer functions of the slot state.
int64_t BasisFactor::nonzeros(const IndexedVector& v) {
  const double* const x = v.values();
  int64_t c = 0;
  if (v.indexed()) {
    for (int a = 0; a < v.count(); ++a) c += x[v.index()[a]] != 0;
  } else {
    for (int i = 0; i < v.dim(); ++i) c += x[i] != 0;
  }
  return c;
}

int64_t BasisFactor::storedS() const {
  if (!current_) return 0;
  const int64_t t = etaCount(*current_);
  if (current_->ft) return current_->ftu.storedS() + current_->cetas.storedS() + t;
  return (current_->compact ? current_->cetas.storedS() : current_->etas.storedS()) + t;
}

int64_t BasisFactor::prefixP() const {
  if (!current_) return 0;
  const int64_t t = etaCount(*current_);
  if (current_->ft) return current_->ftu.prefixP() + current_->cetas.prefixP() + t * (t + 1) / 2;
  return (current_->compact ? current_->cetas.prefixP() : current_->etas.prefixP()) + t * (t + 1) / 2;
}

double BasisFactor::costLhs() const {
  if (!current_) return 0;
  const int64_t t = etaCount(*current_);
  // t S_t - P_t exactly in integers (S_t, P_t are per-slot values).
  return kappa() * double(t * storedS() - prefixP());
}

bool BasisFactor::costDue() const {
  if (!current_ || etaCount(*current_) < tol_.refactorMinUpdates) return false;
  return costLhs() >= costR();
}

bool BasisFactor::extendPastCap(int t) const {
  // A Forrest-Tomlin or full PFI epoch
  // runs past the update cap until the cost rule is due or
  // extendMaxUpdates.
  if (!current_) return false;
  const FactorEpoch& e = *current_;
  const bool kind = e.ft || !e.compact;
  if (!kind || t >= tol_.extendMaxUpdates) return false;
  if (e.buildCost >= tol_.extendMinBuild) return !costDue();
  // Tolerances::extendRelative: smaller builds run on while the
  // update overhead stays below a growing share of the build part.
  if (e.buildCost < tol_.extendRelativeFloor) return false;
  const double x = double(t) / double(tol_.maxUpdates);
  return costLhs() < std::min(1.0, tol_.extendRelative * x * x) * e.buildCost;
}

RefactorReason BasisFactor::refactorReason() const {
  if (!current_) return RefactorReason::kUpdateCount;
  if (accuracyFailure_) return RefactorReason::kAccuracy;
  if (updateRejected_) return RefactorReason::kUpdateRejected;
  if (deferredActivation_) return RefactorReason::kDeferredActivation;
  const FactorEpoch& e = *current_;
  if (e.ft && e.ftu.count() > 0) {
    // Bordering growth, dead base entries, stability.
    const MinorUpdate& f = e.ftu;
    const int k0 = f.baseDim();
    const double base = double(e.minor.fill() + e.structuralNnz);
    const double dr = f.detRatio();
    if (f.borderedRows() > std::max(32, k0 / 4) || double(f.deadEntries()) > tol_.ftDeadFraction * base ||
        f.multMax() > tol_.ftMultLimit || dr < 1.0 / tol_.ftDetRange || dr > tol_.ftDetRange)
      return RefactorReason::kFtLimit;
  }
  {
    const int t = etaCount(e);
    if (t >= tol_.maxUpdates && !extendPastCap(t))
      return t > tol_.maxUpdates && t < tol_.extendMaxUpdates ? RefactorReason::kCost : RefactorReason::kUpdateCount;
  }
  const double base = double(e.minor.fill() + e.structuralNnz);
  if (double(etaLive(e)) > tol_.workTrigger * base) return RefactorReason::kEtaWork;
  if (!e.compact && e.etas.hasRowIndex() &&
      double(e.etas.rowIndexEntries()) > tol_.rowIndexPoolTrigger * (double(e.minor.fill()) + e.numRow))
    return RefactorReason::kRowIndexPool;
  return RefactorReason::kNone;
}

bool BasisFactor::updateE(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
  return e.ft ? updateFt(position, q, alphaCol) : updateCompactOrFull(position, q, alphaCol);
}

bool BasisFactor::updateCompactOrFull(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
  const int64_t s0 = etaLive(e);
  const bool ok = e.compact ? updateCompact(position, q, alphaCol) : updateFullE(position, alphaCol);
  if (!ok) return ok;
  const bool autoMode = ftMode_ == FtMode::kAuto;
  if (autoMode) ++epc_.updates;
  if (e.ftShadow) {
    const int64_t pfi = etaLive(e) - s0;
    const int64_t f0 = e.ftu.appendedEntries();
    if (benchStats()) {
      ftStats_.pfiStored += pfi;
      ftStats_.alphaNnz += nonzeros(alphaCol);
    }
    ftShadowUpdate(e, position, q, alphaCol);
    if (autoMode && e.ftShadow) {
      ++epc_.samples;
      epc_.rNum += double(pfi);
      epc_.rDen += double(e.ftu.appendedEntries() - f0);
      // Enough samples for the next decision: the shadow stops (its
      // structure is no longer used by this epoch).
      if (epc_.samples >= tol_.ftAutoMinUpdates) e.ftShadow = false;
    }
  }
  return ok;
}

void BasisFactor::solveColumn(const IndexedVector& rhs, IndexedVector& out, SolveClass cls) {
  if (!ensureLayout()) {
    solveColumnE(rhs, out, cls);
    return;
  }
  solveColumnT(rhs, out, cls, -1);
}

void BasisFactor::solveVariable(int j, IndexedVector& out, SolveClass cls) {
  if (!ensureLayout()) {
    solveVariableE(j, out, cls);
    return;
  }
  solveColumnT(out, out, cls, j);
}

void BasisFactor::solveRow(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  if (!ensureLayout()) {
    solveRowE(c, y, cls);
    return;
  }
  solveRowT(c, y, cls);
}

bool BasisFactor::update(int position, int q, const IndexedVector& alphaCol) {
  if (!ensureLayout()) {
    if (!updateE(position, q, alphaCol)) return false;
    recordSlot(position, q);
    return true;
  }
  const RowLayout& L = layout_;
  const int n = cur_->numCol();
  ++lstats_.updates;
  const int fp = L.facPosOfCur[size_t(position)];
  const int qf = q < n ? q : L.facRowOfCur[size_t(q - n)] >= 0 ? n + L.facRowOfCur[size_t(q - n)] : -1;
  if (fp < 0 || qf < 0 || layoutError_) {
    ++lstats_.blockRejects;
    updateRejected_ = true;
    return false;
  }
  // alpha in epoch positions (block components dropped: the eta of an
  // exchange at an epoch position is the epoch part of B'^{-1} a_q; ghost
  // slacks get none: no eta pivots there and BTRAN rhs vectors are zero
  // there, so their components are never read).
  alphaF_.setDim(L.mE);
  const double* const av = alphaCol.values();
  const int32_t* const fpos = L.facPosOfCur.data();
  if (alphaCol.indexed()) {
    const int32_t* const idx = alphaCol.index();
    for (int a = 0, c = alphaCol.count(); a < c; ++a) {
      const int cp = idx[a];
      if (av[cp] != 0 && fpos[cp] >= 0) alphaF_.add(fpos[cp], av[cp]);
    }
  } else {
    for (int cp = 0; cp < L.m; ++cp)
      if (av[cp] != 0 && fpos[cp] >= 0) alphaF_.add(fpos[cp], av[cp]);
  }
  const bool ok = updateE(fp, qf, alphaF_);
  alphaF_.clear();
  if (!ok) return false;
  recordSlot(fp, qf);
  // The epoch and live version are unchanged and no ghost slack moved: the
  // layout stays valid.
  return true;
}

}}  // namespace beers::lp
