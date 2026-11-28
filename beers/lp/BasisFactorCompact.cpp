// Available under the MIT License; see LICENSE.
// BasisFactor: compact eta epochs (structural-only etas keyed by variable;
// EtaMode::kCompact), their updates and solves.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "beers/lp/BasisFactorImpl.h"

namespace beers { namespace lp {

using factor_impl::benchStats;
using factor_impl::tsc;

// ---- compact etas ---------------------------------------------

bool BasisFactor::activateDeferredRow(int i) {
  if (ensureLayout()) return false;
  if (!current_ || !current_->compact) return false;
  FactorEpoch& e = *current_;
  if (i < 0 || i >= e.numRow || e.rowTag[size_t(i)] != kRowDeferred) return false;
  e.rowTag[size_t(i)] = kRowSlack;
  e.slackPos[size_t(i)] = e.logicalPos[size_t(i)];
  --e.numDeferred;
  e.actOfRow[size_t(i)] = int32_t(e.actRows.size());
  e.actRows.push_back(i);
  const int32_t* const rstart = lp_->rowStart();
  const int32_t* const cindex = lp_->colIndex();
  const double* const rval = lp_->rowValue();
  for (int32_t k = rstart[i]; k < rstart[i + 1]; ++k)
    if (e.pivotOfVar[size_t(cindex[k])] >= 0) {
      e.actVar.push_back(cindex[k]);
      e.actVal.push_back(rval[k]);
    }
  e.actStart.push_back(int32_t(e.actVar.size()));
  return true;
}

void BasisFactor::clearCompactState() {
  if (stateValid_)
    for (int32_t v : headT_)
      if (v >= 0) posT_[size_t(v)] = -1;
  stateValid_ = false;
  dirtyValid_ = false;
}

void BasisFactor::rebuildCompactState() {
  clearCompactState();
  const FactorEpoch& e = *current_;
  const int m = lp_->numRow();
  for (int r = 0; r < m; ++r) {
    headT_[size_t(r)] = e.head0[size_t(r)];
    posT_[size_t(e.head0[size_t(r)])] = r;
  }
  const CompactEtaFile& ce = e.cetas;
  for (int j = 1, t = ce.count(); j <= t; ++j) {
    const int p = ce.pivotPosition(j);
    posT_[size_t(ce.leaving(j))] = -1;
    posT_[size_t(ce.entering(j))] = p;
    headT_[size_t(p)] = ce.entering(j);
  }
  stateValid_ = true;
  dirtyValid_ = false;
}

void BasisFactor::ensureDirty() {
  if (dirtyValid_) return;
  const FactorEpoch& e = *current_;
  const CompactEtaFile& ce = e.cetas;
  dirtyPos_.clear();
  dirtySlot_.clear();
  posStamp_.reset();
  for (int j = ce.count(); j >= 1; --j) {
    const int p = ce.pivotPosition(j);
    if (posStamp_.marked(p)) continue;
    posStamp_.mark(p);
    if (headT_[size_t(p)] == e.head0[size_t(p)]) continue;
    dirtyPos_.push_back(p);
    dirtySlot_.push_back(j);
  }
  dirtyValid_ = true;
}

bool BasisFactor::updateCompact(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
  sampleKappa();
  const uint64_t a0 = tsc();
  const double* const av = alphaCol.values();
  const double pv = av[position];
  if (!std::isfinite(pv) || std::fabs(pv) < tol_.updatePivot) {
    updateRejected_ = true;
    return false;
  }
  const int n = lp_->numCol();
  const int32_t* const head = headT_.data();
  const int32_t* const posT = posT_.data();
  CompactEtaFile& ce = e.cetas;
  ce.begin();
  const double drop = tol_.drop;
  int64_t etaCountNew = 0, patCountNew = 0;
  auto put = [&](int r) {
    const double a = av[r];
    if (r == position || !(std::fabs(a) >= drop)) return;
    const int32_t var = head[r];
    if (var >= n) return;
    ce.pushEta(var, a);
    ++etaCountNew;
  };
  if (alphaCol.indexed()) {
    ce.reserveEta(size_t(alphaCol.count()));
    const int32_t* const idx = alphaCol.index();
    for (int a = 0, c = alphaCol.count(); a < c; ++a) put(idx[a]);
  } else {
    // Dense alpha: visit the structural positions only (epoch structural
    // positions still holding their variable, then dirty positions).
    ensureDirty();
    ce.reserveEta(size_t(e.k) + dirtyPos_.size());
    const int32_t* const head0 = e.head0.data();
    for (int32_t r : e.posOfPivot)
      if (head[r] == head0[r]) put(r);
    for (int32_t r : dirtyPos_) put(r);
  }
  const int32_t lv = head[position];
  const int32_t* const rstart = lp_->rowStart();
  const int32_t* const cindex = lp_->colIndex();
  const double* const rval = lp_->rowValue();
  if (lv >= n) {
    const int i = lv - n;
    ce.reservePattern(size_t(rstart[i + 1] - rstart[i]));
    for (int32_t k = rstart[i]; k < rstart[i + 1]; ++k)
      if (posT[cindex[k]] >= 0) {
        ce.pushPattern(cindex[k], rval[k]);
        ++patCountNew;
      }
  }
  ce.endLeavePattern();
  if (q >= n) {
    const int i = q - n;
    const int32_t* const pov = e.pivotOfVar.data();
    ce.reservePattern(size_t(rstart[i + 1] - rstart[i]));
    for (int32_t k = rstart[i]; k < rstart[i + 1]; ++k)
      if (pov[cindex[k]] >= 0) {
        ce.pushPattern(cindex[k], rval[k]);
        ++patCountNew;
      }
  }
  ce.commit(position, lv, q, pv);
  posT_[size_t(lv)] = -1;
  posT_[size_t(q)] = position;
  headT_[size_t(position)] = q;
  dirtyValid_ = false;
  if (benchStats()) {
    ++cstats_.appends;
    cstats_.etaEntries += etaCountNew;
    cstats_.patternEntries += patCountNew;
    cstats_.cycles[6] += tsc() - a0;
  }
  return true;
}

void BasisFactor::solveColumnCompact(const IndexedVector& rhs, IndexedVector& out, SolveClass cls) {
  const FactorEpoch& e = *current_;
  const int n = lp_->numCol(), m = lp_->numRow();
  if (benchStats()) ++cstats_.compactColumns;
  uint64_t c0 = tsc();
  out.clear();
  work_.setDim(e.k);
  const double* const b = rhs.values();
  const int32_t* const pivotOfRow = e.pivotOfRow.data();
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a) {
      const int i = idx[a];
      BEERS_LP_ROW_CHECK(e, i);
      const int t = pivotOfRow[i];
      if (t >= 0 && b[i] != 0) work_.add(t, b[i]);
    }
  } else {
    for (int i = 0; i < m; ++i) {
      const int t = pivotOfRow[i];
      if (t >= 0 && b[i] != 0) work_.add(t, b[i]);
    }
  }
  PathState* const ps = paths_[int(cls)];
  if (e.k) {
    e.minor.solveLower(work_, ps[0], tol_, pathMode_, ws_);
    e.minor.solveUpper(work_, ps[1], tol_, pathMode_, ws_);
    noteMinor();
  }
  IndexedVector& v = cv_;
  {
    // v is clear and the pivots' variables are distinct: each add() would
    // store into a zero slot (addFresh).  The pivot-space vector is
    // cleared on the way.
    double* const w = work_.values();
    const int32_t* const varOfPivot = e.varOfPivot.data();
    if (work_.indexed()) {
      const int32_t* const idx = work_.index();
      for (int a = 0, na = work_.count(); a < na; ++a) {
        const int t = idx[a];
        const double x = w[t];
        if (x == 0) continue;
        w[t] = 0;
        v.addFresh(varOfPivot[t], x);
      }
    } else {
      for (int t = 0; t < e.k; ++t) {
        const double x = w[t];
        if (x == 0) continue;
        w[t] = 0;
        v.addFresh(varOfPivot[t], x);
      }
    }
    work_.markCleared();
  }
  uint64_t c1 = tsc();
  if (benchStats()) cstats_.cycles[0] += c1 - c0;
  noteEtaWork(e.cetas.applyForward(v, b), cls);
  ensureDirty();
  c0 = tsc();
  if (benchStats()) {
    cstats_.cycles[1] += c0 - c1;
    if (!v.indexed()) ++cstats_.vDense;
  }
  // Expansion into positions.
  const double* const vv = v.values();
  const int32_t* const posT = posT_.data();
  const int32_t* const pivotOfVar = e.pivotOfVar.data();
  const int32_t* const colOfPiv = e.minor.colOfPivot().data();
  const int32_t* const aStart = e.a21Col.start.data();
  const int32_t* const aTarget = e.a21Col.target.data();
  const double* const aValue = e.a21Col.value.data();
  const int8_t* const tag = e.rowTag.data();
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  const double* const cval = lp_->colValue();
  const bool vIndexed = v.indexed();
  const int32_t* const vIdx = v.index();
  const int vCount = vIndexed ? v.count() : n;
  // Pass 1: structural values, epoch logical rows over S_0 columns
  // (compact A21, written to every epoch slack position, also dirty ones),
  // current logical rows over structurals new in this epoch (full columns).
  // As in finishColumn, index maintenance only when a bound of the result
  // size fits the indexed fill; else raw accumulation (dense result).
  bool sparse = true;
  {
    int64_t bound = 0;
    const int64_t limit = int64_t(tol_.indexedFill * out.dim());
    for (int a = 0; a < vCount && bound <= limit; ++a) {
      const int c = vIndexed ? vIdx[a] : a;
      if (vv[c] == 0) continue;
      const int t0 = pivotOfVar[c];
      bound += 1 + (t0 >= 0 ? aStart[colOfPiv[t0] + 1] - aStart[colOfPiv[t0]] : cstart[c + 1] - cstart[c]);
    }
    sparse = bound <= limit;
  }
  if (!sparse) out.dropIndex();
  double* const ov = out.values();
  {
    // One loop per mode (indexed adds / raw accumulation), the
    // statistics counted in registers; same terms in the same order.
    int64_t vCountAdd = 0, termBAdd = 0;
    if (sparse) {
      for (int a = 0; a < vCount; ++a) {
        const int c = vIndexed ? vIdx[a] : a;
        const double val = vv[c];
        if (val == 0) continue;
        const int p = posT[c];
        if (p < 0) continue;  // cancelled leaving structural
        out.add(p, val);
        const int t0 = pivotOfVar[c];
        ++vCountAdd;
        if (t0 >= 0) {
          const int cl = colOfPiv[t0];
          termBAdd += aStart[cl + 1] - aStart[cl];
          for (int32_t q = aStart[cl], end = aStart[cl + 1]; q < end; ++q) out.add(aTarget[q], aValue[q] * val);
        } else {
          for (int32_t q = cstart[c]; q < cstart[c + 1]; ++q) {
            const int i = rindex[q];
            const int pp = posT[n + i];
            if (pp >= 0 && tag[i] != kRowDeferred) out.add(pp, cval[q] * val);
          }
        }
      }
    } else {
      for (int a = 0; a < vCount; ++a) {
        const int c = vIndexed ? vIdx[a] : a;
        const double val = vv[c];
        if (val == 0) continue;
        const int p = posT[c];
        if (p < 0) continue;  // cancelled leaving structural
        ov[p] += val;
        const int t0 = pivotOfVar[c];
        ++vCountAdd;
        if (t0 >= 0) {
          const int cl = colOfPiv[t0];
          termBAdd += aStart[cl + 1] - aStart[cl];
          for (int32_t q = aStart[cl], end = aStart[cl + 1]; q < end; ++q) ov[aTarget[q]] += aValue[q] * val;
        } else {
          for (int32_t q = cstart[c]; q < cstart[c + 1]; ++q) {
            const int i = rindex[q];
            const int pp = posT[n + i];
            if (pp >= 0 && tag[i] != kRowDeferred) ov[pp] += cval[q] * val;
          }
        }
      }
    }
    if (benchStats()) {
      cstats_.vCount += vCountAdd;
      cstats_.termB += termBAdd;
    }
  }
  // Pass 2: a dirty position whose epoch variable was a logical received
  // that row's A21 product in pass 1: subtract it (row-wise A21 copy).
  {
    const int32_t* const rStart = e.a21RowStart.data();
    const int32_t* const rPivot = e.a21RowPivot.data();
    const double* const rValue = e.a21RowValue.data();
    const int32_t* const varOfPivot = e.varOfPivot.data();
    const int32_t* const head0 = e.head0.data();
    for (int32_t p : dirtyPos_) {
      if (head0[p] < n || rStart[p] == rStart[p + 1]) continue;
      double g = 0;
      for (int32_t q = rStart[p]; q < rStart[p + 1]; ++q) g += rValue[q] * vv[varOfPivot[rPivot[q]]];
      if (g != 0) out.add(p, -g);
    }
  }
  // Pass 3: activated rows (deferred at the refactor) over S_0 columns at
  // their epoch position while it still holds them.
  for (size_t a = 0; a < e.actRows.size(); ++a) {
    const int p = e.logicalPos[size_t(e.actRows[a])];
    if (headT_[size_t(p)] != e.head0[size_t(p)]) continue;
    double s = 0;
    for (int32_t q = e.actStart[a]; q < e.actStart[a + 1]; ++q) s += e.actVal[size_t(q)] * vv[e.actVar[size_t(q)]];
    out.add(p, s);
  }
  // Pass 4: logicals that entered in this epoch, over S_0 columns.
  {
    const CompactEtaFile& ce = e.cetas;
    const int32_t* const pVar = ce.patternVar();
    const double* const pVal = ce.patternValue();
    for (size_t d = 0; d < dirtyPos_.size(); ++d) {
      const int p = dirtyPos_[d];
      if (headT_[size_t(p)] < n) continue;
      const int j = dirtySlot_[d];
      double s = 0;
      for (int32_t q = ce.enterPatternBegin(j), end = ce.enterPatternEnd(j); q < end; ++q) s += pVal[q] * vv[pVar[q]];
      out.add(p, s);
    }
  }
  // Pass 5: - b on the current logical rows.
  auto minusB = [&](int i) {
    const double bi = b[i];
    if (bi == 0 || tag[i] == kRowDeferred) return;
    const int pp = posT[n + i];
    if (pp >= 0) out.add(pp, -bi);
  };
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a) minusB(idx[a]);
  } else {
    for (int i = 0; i < m; ++i) minusB(i);
  }
  v.clear();
  out.pack(tol_.drop);
  if (benchStats()) {
    cstats_.outDense += !sparse;
    cstats_.exp[0] += uint64_t(out.count());
    cstats_.cycles[2] += tsc() - c0;
  }
}

void BasisFactor::solveRowCompact(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  const FactorEpoch& e = *current_;
  const int n = lp_->numCol(), m = lp_->numRow();
  if (benchStats()) ++cstats_.compactRows;
  uint64_t c0 = tsc();
  y.clear();
  ensureDirty();
  IndexedVector& tv = cv_;
  const double* const cv = c.values();
  const int32_t* const head = headT_.data();
  const int32_t* const head0 = e.head0.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  const int32_t* const varOfPivot = e.varOfPivot.data();
  bool anyLogical = false;
  auto gather = [&](int r) {
    const double val = cv[r];
    if (val == 0) return;
    const int32_t var = head[r];
    if (var < n) {
      tv.add(var, val);
      return;
    }
    anyLogical = true;
    y.add(var - n, -val);
    if (head0[r] != var) return;  // entered logical: enter pattern below
    for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q) tv.add(varOfPivot[aPivot[q]], aValue[q] * val);
    const int32_t act = e.actOfRow[size_t(var - n)];
    if (act >= 0)
      for (int32_t q = e.actStart[size_t(act)]; q < e.actStart[size_t(act) + 1]; ++q)
        tv.add(e.actVar[size_t(q)], e.actVal[size_t(q)] * val);
  };
  if (c.indexed()) {
    const int32_t* const idx = c.index();
    for (int a = 0, na = c.count(); a < na; ++a) gather(idx[a]);
  } else {
    for (int r = 0; r < m; ++r) gather(r);
  }
  const int32_t* const pivotOfVar = e.pivotOfVar.data();
  {
    const CompactEtaFile& ce = e.cetas;
    const int32_t* const pVar = ce.patternVar();
    const double* const pVal = ce.patternValue();
    const int32_t* const posT = posT_.data();
    const int8_t* const tag = e.rowTag.data();
    const int32_t* const cstart = lp_->colStart();
    const int32_t* const rindex = lp_->rowIndex();
    const double* const cval = lp_->colValue();
    for (size_t d = 0; d < dirtyPos_.size(); ++d) {
      const int p = dirtyPos_[d];
      const int32_t var = head[p];
      if (var >= n) {
        const double cp = cv[p];
        if (cp == 0) continue;
        const int j = dirtySlot_[d];
        for (int32_t q = ce.enterPatternBegin(j), end = ce.enterPatternEnd(j); q < end; ++q)
          tv.add(pVar[q], pVal[q] * cp);
      } else if (anyLogical && pivotOfVar[var] < 0) {
        double s = 0;
        for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
          const int i = rindex[q];
          const int pp = posT[n + i];
          if (pp >= 0 && tag[i] != kRowDeferred) s += cval[q] * cv[pp];
        }
        if (s != 0) tv.add(var, s);
      }
    }
  }
  uint64_t c1 = tsc();
  if (benchStats()) cstats_.cycles[3] += c1 - c0;
  noteEtaWork(e.cetas.applyBackward(tv, y), cls);
  c0 = tsc();
  if (benchStats()) cstats_.cycles[4] += c0 - c1;
  work_.setDim(e.k);
  {
    // work_ is clear and the variables' pivots are distinct: each add()
    // would store into a zero slot (addFresh).  tv is cleared on the
    // way (every listed entry; every entry when not indexed).
    double* const tvv = tv.values();
    if (tv.indexed()) {
      const int32_t* const idx = tv.index();
      for (int a = 0, na = tv.count(); a < na; ++a) {
        const int var = idx[a];
        const double x = tvv[var];
        tvv[var] = 0;
        const int t0 = pivotOfVar[var];
        if (t0 >= 0 && x != 0) work_.addFresh(t0, x);
      }
    } else {
      for (int var = 0; var < n; ++var) {
        const double x = tvv[var];
        tvv[var] = 0;
        const int t0 = pivotOfVar[var];
        if (t0 >= 0 && x != 0) work_.addFresh(t0, x);
      }
    }
    tv.markCleared();
  }
  PathState* const ps = paths_[int(cls)];
  if (e.k) {
    e.minor.solveUpperT(work_, ps[2], tol_, pathMode_, ws_);
    e.minor.solveLowerT(work_, ps[3], tol_, pathMode_, ws_);
    noteMinor();
  }
  // The pivot-space vector is cleared on the way.
  double* const w = work_.values();
  const int32_t* const rowOfPivot = e.rowOfPivot.data();
  if (work_.indexed()) {
    const int32_t* const idx = work_.index();
    for (int a = 0, na = work_.count(); a < na; ++a) {
      const int t = idx[a];
      const double x = w[t];
      if (x == 0) continue;
      w[t] = 0;
      y.add(rowOfPivot[t], x);
    }
  } else {
    for (int t = 0; t < e.k; ++t) {
      const double x = w[t];
      if (x == 0) continue;
      w[t] = 0;
      y.add(rowOfPivot[t], x);
    }
  }
  work_.markCleared();
  c.clear();
  y.pack(tol_.drop);
  if (benchStats()) cstats_.cycles[5] += tsc() - c0;
}

}}  // namespace beers::lp
