// Available under the MIT License; see LICENSE.
// BasisFactor: the live row layout on top of an older epoch (rows appended
// or deleted since the factor), its translated FTRAN / BTRAN.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "beers/lp/BasisFactorImpl.h"

namespace beers { namespace lp {

using factor_impl::benchStats;
using factor_impl::tsc;

// ---------------------------------------------------------------------------
// Live rows and positions on top of an older epoch.

void BasisFactor::growRows(int m) {
  if (m <= maxRows_) return;
  maxRows_ = m;
  const int n = cur_->numCol();
  minorRowOfRow_.resize(size_t(m), -1);
  headT_.resize(size_t(m), -1);
  posT_.resize(size_t(n + m), -1);
  posF_.resize(size_t(n + m), -1);
  bRow_.setup(m, tol_.indexedFill);
  posStamp_.setup(m);
  ftWork_.setup(m + 64, tol_.indexedFill);
  ftSpike_.setup(m + 64, tol_.indexedFill);
  ftEta_.setup(m + 64, tol_.indexedFill);
  ftSpikeVar_ = -1;
  rhsF_.setup(m, tol_.indexedFill);
  outF_.setup(m, tol_.indexedFill);
  cF_.setup(m, tol_.indexedFill);
  yF_.setup(m, tol_.indexedFill);
  alphaF_.setup(m, tol_.indexedFill);
  dirtyValid_ = false;
}

void BasisFactor::noteLayoutChange() {
  growRows(cur_->numRow());
  layout_.valid = false;
}

void BasisFactor::setHeadF(const int32_t* head, int m) {
  // Clear the previous header's marks (posF_ holds only basic variables).
  for (int32_t v : headF_)
    if (v >= 0 && size_t(v) < posF_.size()) posF_[size_t(v)] = -1;
  headF_.assign(head, head + m);
  for (int r = 0; r < m; ++r) posF_[size_t(headF_[size_t(r)])] = r;
  headFKey_.epoch = current_.get();
  headFKey_.t = current_ ? etaCount(*current_) : -1;
  headFKey_.serial = current_ ? etaSerial(*current_, headFKey_.t) : 0;
}

bool BasisFactor::ensureHeadF() {
  if (headFCurrent()) return true;
  const FactorEpoch& e = *current_;
  const int t = etaCount(e);
  // t = 0 (e.g. a restored mark of an epoch without updates): the header
  // is head0 even if no slot was ever recorded.
  if (t > 0 && int(e.slotEnter.size()) <= t) return false;
  for (int j = 1; j <= t; ++j)
    if (e.slotEnter[size_t(j)] < 0) return false;
  setHeadF(e.head0.data(), e.numRow);
  for (int j = 1; j <= t; ++j) {
    const int p = e.slotPos[size_t(j)];
    const int32_t q = e.slotEnter[size_t(j)];
    posF_[size_t(headF_[size_t(p)])] = -1;
    headF_[size_t(p)] = q;
    posF_[size_t(q)] = p;
  }
  return true;
}

void BasisFactor::recordSlot(int position, int q) {
  FactorEpoch& e = *current_;
  const int t = etaCount(e);
  const bool track =
      headFKey_.epoch == current_.get() && headFKey_.t == t - 1 && headFKey_.serial == etaSerial(e, t - 1);
  if (int(e.slotPos.size()) <= t) {
    e.slotPos.resize(size_t(t) + 16, -1);
    e.slotEnter.resize(size_t(t) + 16, -1);
  }
  e.slotPos[size_t(t)] = position;
  e.slotEnter[size_t(t)] = q;
  if (track && q >= 0) {
    posF_[size_t(headF_[size_t(position)])] = -1;
    headF_[size_t(position)] = q;
    posF_[size_t(q)] = position;
    headFKey_.t = t;
    headFKey_.serial = etaSerial(e, t);
  }
}

bool BasisFactor::buildLayout() {
  RowLayout& L = layout_;
  L.valid = true;
  L.active = false;
  L.epoch = current_.get();
  L.liveVersion = cur_->version();
  layoutError_ = false;
  if (!current_) return false;
  const FactorEpoch& e = *current_;
  const LpData& E = e.lpv;
  if (E.version() == cur_->version() || E.sameRows(*cur_)) return false;
  const int n = cur_->numCol(), mE = E.numRow(), m = cur_->numRow();
  L.mE = mE;
  L.m = m;
  L.facRowOfCur.assign(size_t(m), -1);
  L.curRowOfFac.assign(size_t(mE), -1);
  L.blockRow.clear();
  L.blockPos.clear();
  // Merge by row id (both ascending).
  const uint64_t* const idE = E.rowIds();
  const uint64_t* const idC = cur_->rowIds();
  int f = 0;
  for (int i = 0; i < m; ++i) {
    while (f < mE && idE[f] < idC[i]) ++f;
    if (f < mE && idE[f] == idC[i]) {
      L.facRowOfCur[size_t(i)] = f;
      L.curRowOfFac[size_t(f)] = i;
      ++f;
    } else {
      L.facRowOfCur[size_t(i)] = -1 - int(L.blockRow.size());
      L.blockRow.push_back(i);
    }
  }
  L.nb = int(L.blockRow.size());
  L.ghosts = 0;
  for (int g = 0; g < mE; ++g) L.ghosts += L.curRowOfFac[size_t(g)] < 0;
  L.active = true;
  ++lstats_.builds;
  if (!ensureHeadF()) {
    layoutError_ = true;
    ++lstats_.errors;
    return true;
  }
  // Ghost slacks: their epoch positions drop out of the live order.
  L.curPosOfFac.assign(size_t(mE), 0);
  for (int g = 0; g < mE; ++g) {
    if (L.curRowOfFac[size_t(g)] >= 0) continue;
    const int p = posF_[size_t(n + g)];
    if (p < 0) {
      layoutError_ = true;
      ++lstats_.errors;
      return true;
    }
    L.curPosOfFac[size_t(p)] = -1;
  }
  L.facPosOfCur.assign(size_t(m), -1);
  int cp = 0;
  for (int p = 0; p < mE; ++p) {
    if (L.curPosOfFac[size_t(p)] < 0) continue;
    L.curPosOfFac[size_t(p)] = cp;
    L.facPosOfCur[size_t(cp)] = p;
    ++cp;
  }
  for (int b = 0; b < L.nb; ++b) {
    L.blockPos.push_back(cp);
    L.facPosOfCur[size_t(cp)] = -1 - b;
    ++cp;
  }
  if (cp != m) {
    layoutError_ = true;
    ++lstats_.errors;
    return true;
  }
  if (blockVal_.size() < size_t(L.nb)) blockVal_.resize(size_t(L.nb), 0.0);
  return true;
}

// FTRAN on the live rows: the epoch part through the untranslated kernels
// (rhs restricted to epoch rows; ghost rows carry their entries, which only
// reach the ghost slacks' components), then the block rows' slacks from
// x_i = a_i^T x_S - b_i over the basic structurals.  var >= 0: the rhs
// is the column of that LIVE variable (rhs ignored).
void BasisFactor::solveColumnT(const IndexedVector& rhs, IndexedVector& out, SolveClass cls, int var) {
  const RowLayout& L = layout_;
  const int n = cur_->numCol();
  // An unserved layout (layoutOk() false) has no position maps: the
  // caller refactors before solving.
  BEERS_LP_FACTOR_CHECK(!layoutError_ && int(L.blockPos.size()) == L.nb && int(L.facPosOfCur.size()) >= L.m,
                   "translated FTRAN on an unserved layout");
  ++lstats_.columnSolves;
  double* const bv = blockVal_.data();
  outF_.setDim(L.mE);
  if (var >= 0) {
    if (var < n) {
      const int32_t* const cs = cur_->colStart();
      const int32_t* const ri = cur_->rowIndex();
      const double* const cvv = cur_->colValue();
      for (int32_t q = cs[var]; q < cs[var + 1]; ++q) {
        const int f = L.facRowOfCur[size_t(ri[q])];
        if (f < 0) bv[-1 - f] += cvv[q];
      }
      solveVariableE(var, outF_, cls);
    } else {
      const int f = L.facRowOfCur[size_t(var - n)];
      if (f < 0)
        bv[-1 - f] -= 1.0;  // the block slack's own column: x = e_position
      else
        solveVariableE(n + f, outF_, cls);
    }
  } else {
    rhsF_.setDim(L.mE);
    const double* const v = rhs.values();
    auto take = [&](int i) {
      const double a = v[i];
      if (a == 0) return;
      const int f = L.facRowOfCur[size_t(i)];
      if (f >= 0)
        rhsF_.add(f, a);
      else
        bv[-1 - f] += a;
    };
    if (rhs.indexed()) {
      const int32_t* const idx = rhs.index();
      for (int a = 0, c = rhs.count(); a < c; ++a) take(idx[a]);
    } else {
      for (int i = 0; i < L.m; ++i) take(i);
    }
    solveColumnE(rhsF_, outF_, cls);
    rhsF_.clear();
  }
  out.clear();
  const double* const ov = outF_.values();
  const int32_t* const cpos = L.curPosOfFac.data();
  if (outF_.indexed()) {
    const int32_t* const idx = outF_.index();
    for (int a = 0, c = outF_.count(); a < c; ++a) {
      const int p = idx[a];
      if (ov[p] != 0 && cpos[p] >= 0) out.add(cpos[p], ov[p]);
    }
  } else {
    for (int p = 0; p < L.mE; ++p)
      if (ov[p] != 0 && cpos[p] >= 0) out.add(cpos[p], ov[p]);
  }
  if (L.nb) {
    const int32_t* const rs = cur_->rowStart();
    const int32_t* const ci = cur_->colIndex();
    const double* const rv = cur_->rowValue();
    const int32_t* const pf = posF_.data();
    for (int b = 0; b < L.nb; ++b) {
      const int i = L.blockRow[size_t(b)];
      double x = -bv[b];
      bv[b] = 0;
      for (int32_t k = rs[i]; k < rs[i + 1]; ++k) {
        const int p = pf[ci[k]];
        if (p >= 0) x += rv[k] * ov[p];
      }
      lstats_.blockEntries += rs[i + 1] - rs[i];
      if (x != 0) out.add(L.blockPos[size_t(b)], x);
    }
  }
  outF_.clear();
  // Callers walk index()/count() (as after the untranslated kernels, whose
  // pack rebuilds the index of a dense result).
  out.pack(tol_.drop);
}

void BasisFactor::solveRowT(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  const RowLayout& L = layout_;
  BEERS_LP_FACTOR_CHECK(!layoutError_ && int(L.blockPos.size()) == L.nb && int(L.facPosOfCur.size()) >= L.m,
                   "translated BTRAN on an unserved layout");
  ++lstats_.rowSolves;
  double* const bv = blockVal_.data();
  cF_.setDim(L.mE);
  const int32_t* const rs = cur_->rowStart();
  const int32_t* const ci = cur_->colIndex();
  const double* const rv = cur_->rowValue();
  const int32_t* const pf = posF_.data();
  const double* const v = c.values();
  bool anyBlock = false;
  auto take = [&](int cp) {
    const double a = v[cp];
    if (a == 0) return;
    const int fp = L.facPosOfCur[size_t(cp)];
    if (fp >= 0) {
      cF_.add(fp, a);
      return;
    }
    // Block slack: y_i = -c_r; its row's entries on the basic structurals
    // move into their positions' rhs (B^T y_old = c_old + N^T c_block).
    const int b = -1 - fp;
    const int i = L.blockRow[size_t(b)];
    bv[b] = -a;
    anyBlock = true;
    for (int32_t k = rs[i]; k < rs[i + 1]; ++k) {
      const int p = pf[ci[k]];
      if (p >= 0) cF_.add(p, rv[k] * a);
    }
    lstats_.blockEntries += rs[i + 1] - rs[i];
  };
  if (c.indexed()) {
    const int32_t* const idx = c.index();
    for (int a = 0, cnt = c.count(); a < cnt; ++a) take(idx[a]);
  } else {
    for (int cp = 0; cp < L.m; ++cp) take(cp);
  }
  c.clear();
  yF_.setDim(L.mE);
  solveRowE(cF_, yF_, cls);
  y.clear();
  const double* const yv = yF_.values();
  const int32_t* const crow = L.curRowOfFac.data();
  if (yF_.indexed()) {
    const int32_t* const idx = yF_.index();
    for (int a = 0, cnt = yF_.count(); a < cnt; ++a) {
      const int f = idx[a];
      if (yv[f] != 0 && crow[f] >= 0) y.add(crow[f], yv[f]);
    }
  } else {
    for (int f = 0; f < L.mE; ++f)
      if (yv[f] != 0 && crow[f] >= 0) y.add(crow[f], yv[f]);
  }
  yF_.clear();
  if (anyBlock)
    for (int b = 0; b < L.nb; ++b)
      if (bv[b] != 0) {
        y.add(L.blockRow[size_t(b)], bv[b]);
        bv[b] = 0;
      }
  y.pack(tol_.drop);
}

}}  // namespace beers::lp
