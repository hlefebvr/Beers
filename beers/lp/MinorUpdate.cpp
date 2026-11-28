// Available under the MIT License; see LICENSE.
#include "beers/lp/MinorUpdate.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>

#include "beers/lp/SolvePathModel.h"

namespace beers { namespace lp {

namespace {
// Path model shared with MinorFactor.cpp (one predictor per pass).
using pathmodel::kEdgeCost;
using pathmodel::kEnterRatio;
using pathmodel::kLeaveRatio;
using pathmodel::kNodeCost;
using pathmodel::kTinyWork;
using pathmodel::updatePredictor;
constexpr int kInitialSlots = 64;

bool chooseHyper(const IndexedVector& x, PathState& ps, SolvePath mode, int64_t nnz, int k) {
  if (mode == SolvePath::kHyper) return x.indexed();
  if (mode == SolvePath::kDense || !x.indexed()) return false;
  const double cnt = double(x.count());
  const double dk = double(k);
  const double edgesK = std::max(ps.predEdges * dk, cnt * double(nnz));
  const double reach = std::max(ps.predReach, cnt);
  const double costK = kEdgeCost * edgesK + kNodeCost * reach * dk;
  const double dk2 = dk * dk;
  if (ps.hyper) {
    if (costK > kLeaveRatio * dk2) ps.hyper = false;
  } else if (costK < kEnterRatio * dk2) {
    ps.hyper = true;
  }
  return ps.hyper;
}

template <class F>
void forEachNonzero(const IndexedVector& v, int d, F f) {
  if (v.indexed()) {
    const int32_t* const idx = v.index();
    for (int a = 0, c = v.count(); a < c; ++a) f(idx[a]);
  } else {
    const double* const x = v.values();
    for (int i = 0; i < d; ++i)
      if (x[i] != 0) f(i);
  }
}

inline bool zeroBlock16(const double* p) { return pathmodel::zeroBlock(p); }
}  // namespace

void FtScratch::grow(int dim) {
  visited.setup(dim);
  stackNode.resize(size_t(dim));
  stackPos.resize(size_t(dim));
  stackLink.resize(size_t(dim));
  reach.resize(size_t(dim));
}

void MinorUpdate::growSlots(int j) {
  if (size_t(j) < slotPos_.size()) return;
  const size_t n = std::max(size_t(j) + 1, 2 * slotPos_.size());
  slotPos_.resize(n);
  slotDead_.resize(n);
  slotRow_.resize(n);
  slotLeave_.resize(n);
  slotEnter_.resize(n);
  slotDelta_.resize(n);
  slotInvDelta_.resize(n);
  spStart_.resize(n);
  reStart_.resize(n);
  borders_.resize(n);
  stored_.resize(n);
  dead_.resize(n);
  prefixP_.resize(n);
  multMax_.resize(n);
  detRatio_.resize(n);
}

void MinorUpdate::growIds(int dim) {
  if (size_t(dim) <= alive_.size()) return;
  const size_t n = std::max(size_t(dim), alive_.size() + size_t(kInitialSlots));
  alive_.resize(n, 0);
  rowHead_.resize(n, -1);
}

void MinorUpdate::reset(const MinorFactor& minor, const int32_t* pivotOfPos, int numRow, int numCol) {
  // Clear the structural overlay through the previous slots.
  if (ovl_.size() != size_t(numCol)) {
    ovl_.assign(size_t(numCol), -1);
  } else {
    for (int j = 1; j <= t_; ++j) {
      if (slotEnter_[size_t(j)] < numCol) ovl_[size_t(slotEnter_[size_t(j)])] = -1;
      if (slotLeave_[size_t(j)] < numCol) ovl_[size_t(slotLeave_[size_t(j)])] = -1;
    }
  }
  minor_ = &minor;
  k0_ = minor.rank();
  t_ = 0;
  deadBase_.clear();
  numCol_ = numCol;
  alive_.assign(size_t(k0_ + kInitialSlots), 0);
  std::fill(alive_.begin(), alive_.begin() + k0_, uint8_t(1));
  rowHead_.assign(size_t(k0_ + kInitialSlots), -1);
  pivOfPos_.assign(pivotOfPos, pivotOfPos + numRow);
  growSlots(kInitialSlots);
  spStart_[0] = reStart_[0] = borders_[0] = 0;
  stored_[0] = dead_[0] = prefixP_[0] = 0;
  multMax_[0] = 0;
  detRatio_[0] = 1;
  spIdx_.clear();
  spNext_.clear();
  spCol_.clear();
  spVal_.clear();
  reIdx_.clear();
  reVal_.clear();
}

void MinorUpdate::deactivate() {
  if (!minor_) return;
  for (int j = 1; j <= t_; ++j) {
    if (slotEnter_[size_t(j)] < numCol_) ovl_[size_t(slotEnter_[size_t(j)])] = -1;
    if (slotLeave_[size_t(j)] < numCol_) ovl_[size_t(slotLeave_[size_t(j)])] = -1;
  }
  t_ = 0;
  deadBase_.clear();
  minor_ = nullptr;
}

int64_t MinorUpdate::unionNnz() const { return minor_->upperByCol().nnz() + int64_t(spStart_[size_t(t_)]); }

int64_t MinorUpdate::forward(IndexedVector& z, const double* b) const {
  double* const zv = z.values();
  int64_t work = 0;
  const int32_t* const ri = reIdx_.data();
  const double* const rv = reVal_.data();
  for (int j = 1; j <= t_; ++j) {
    const int id = k0_ + j - 1;
    const int p = slotDead_[size_t(j)];
    const int row = slotRow_[size_t(j)];
    double v = row >= 0 ? b[row] : zv[p];
    const int32_t e0 = reStart_[size_t(j - 1)], e1 = reStart_[size_t(j)];
    for (int32_t e = e0; e < e1; ++e) v -= rv[e] * zv[ri[e]];
    work += 1 + (e1 - e0);
    if (p >= 0) z.set(p, 0.0);
    z.set(id, v);
  }
  return work;
}

int64_t MinorUpdate::backward(IndexedVector& z, IndexedVector& y) const {
  double* const zv = z.values();
  int64_t work = 0;
  const int32_t* const ri = reIdx_.data();
  const double* const rv = reVal_.data();
  for (int j = t_; j >= 1; --j) {
    const int id = k0_ + j - 1;
    const double w = zv[id];
    ++work;
    if (w == 0) continue;
    zv[id] = 0;                           // still listed; dropped by the caller's resizeKeep
    if (std::fabs(w) < 1e-280) continue;  // kCancelled
    const int32_t e0 = reStart_[size_t(j - 1)], e1 = reStart_[size_t(j)];
    for (int32_t e = e0; e < e1; ++e) z.add(ri[e], -rv[e] * w);
    work += e1 - e0;
    if (slotRow_[size_t(j)] >= 0)
      y.add(slotRow_[size_t(j)], w);
    else
      z.add(slotDead_[size_t(j)], w);
  }
  return work;
}

// ---- U pass (FTRAN): column graph, descending id --------------------------

int MinorUpdate::reachU(const IndexedVector& x, int64_t budget, FtScratch& ws, int64_t& edgesOut) const {
  const int d = dim();
  if (ws.visited.dim() < d) ws.grow(d);
  ws.visited.reset();
  const TriangleView& uc = minor_->upperByCol();
  const int32_t* const st = uc.start.data();
  const int32_t* const ix = uc.index.data();
  const int32_t* const sp = spIdx_.data();
  int32_t* const node = ws.stackNode.data();
  int32_t* const pos = ws.stackPos.data();
  int32_t* const out = ws.reach.data();
  const uint8_t* const alive = alive_.data();
  auto range = [&](int id, const int32_t*& ixp, int32_t& b, int32_t& e) {
    if (!alive[id]) {
      ixp = ix;
      b = e = 0;
    } else if (id < k0_) {
      ixp = ix;
      b = st[id];
      e = st[id + 1];
    } else {
      const int j = id - k0_ + 1;
      ixp = sp;
      b = spStart_[size_t(j - 1)];
      e = spStart_[size_t(j)];
    }
  };
  int n = 0;
  int64_t edges = 0;
  const int32_t* const rhs = x.index();
  for (int a = 0, na = x.count(); a < na; ++a) {
    const int s = rhs[a];
    if (ws.visited.marked(s)) continue;
    ws.visited.mark(s);
    int top = 0;
    node[0] = s;
    {
      const int32_t* ixp;
      int32_t b, e;
      range(s, ixp, b, e);
      pos[0] = b;
    }
    while (top >= 0) {
      const int t = node[top];
      const int32_t* ixp;
      int32_t b, end;
      range(t, ixp, b, end);
      int32_t p = pos[top];
      bool pushed = false;
      while (p < end) {
        const int nx = ixp[p++];
        ++edges;
        if (!ws.visited.marked(nx)) {
          ws.visited.mark(nx);
          const int32_t* ixq;
          int32_t b2, e2;
          range(nx, ixq, b2, e2);
          if (b2 == e2) {
            out[n++] = nx;
            continue;
          }
          pos[top] = p;
          ++top;
          node[top] = nx;
          pos[top] = b2;
          pushed = true;
          break;
        }
      }
      if (edges > budget) {
        edgesOut = edges;
        return -1;
      }
      if (!pushed) {
        out[n++] = t;
        --top;
      }
    }
  }
  edgesOut = edges;
  return n;
}

int64_t MinorUpdate::solveU(IndexedVector& z, PathState& ps, const Tolerances& tol, SolvePath mode, FtScratch& ws,
                            double* posOut, const int32_t* posOfBase, bool* posWritten) const {
  if (posWritten) *posWritten = false;
  const int d = dim();
  if (d == 0) return 0;
  double* const zv = z.values();
  const TriangleView& uc = minor_->upperByCol();
  const int32_t* const st = uc.start.data();
  const int32_t* const ix = uc.index.data();
  const double* const vl = uc.value.data();
  const double* const inv = minor_->invDiag().data();
  const uint8_t* const alive = alive_.data();
  const int32_t* const sp = spIdx_.data();
  const double* const sv = spVal_.data();
  const double drop = tol.drop;
  int64_t edges = 0;
  int32_t* const out = z.index();
  int m = 0;
  auto process = [&](int id) {
    double x = zv[id];
    if (x == 0) return;
    if (!alive[id] || std::fabs(x) < drop) {
      zv[id] = 0;
      return;
    }
    int32_t b, e;
    const int32_t* ixp;
    const double* vp;
    if (id < k0_) {
      x *= inv[id];
      b = st[id];
      e = st[id + 1];
      ixp = ix;
      vp = vl;
    } else {
      const int j = id - k0_ + 1;
      x *= slotInvDelta_[size_t(j)];
      b = spStart_[size_t(j - 1)];
      e = spStart_[size_t(j)];
      ixp = sp;
      vp = sv;
    }
    zv[id] = x;
    out[m++] = id;
    edges += e - b;
    for (int32_t q = b; q < e; ++q) zv[ixp[q]] -= vp[q] * x;
  };
  if (chooseHyper(z, ps, mode, unionNnz(), d)) {
    const int64_t budget = mode == SolvePath::kHyper ? INT64_MAX : int64_t(kLeaveRatio * double(d) / kEdgeCost) + 16;
    int64_t searched = 0;
    const int n = reachU(z, budget, ws, searched);
    if (n >= 0) {
      const int32_t* const list = ws.reach.data();
      for (int a = n - 1; a >= 0; --a) process(list[a]);
      z.adoptIndex(m);
      ++ps.hyperSolves;
      if (double(searched) + double(n) >= kTinyWork) updatePredictor(ps, tol.predictorAlpha, searched, n, d);
      return searched + edges;
    }
    ++ps.dfsAborts;
    updatePredictor(ps, tol.predictorAlpha, searched, z.count(), d);
  }
  if (posOut) {
    // The dense pass with the results stored at their positions too.
    *posWritten = true;
    const int32_t* const slotPos = slotPos_.data();
    auto processAt = [&](int id) {
      double x = zv[id];
      if (x == 0) return;
      if (!alive[id] || std::fabs(x) < drop) {
        zv[id] = 0;
        return;
      }
      const int j = id - k0_ + 1;
      x *= slotInvDelta_[size_t(j)];
      const int32_t b = spStart_[size_t(j - 1)], e = spStart_[size_t(j)];
      zv[id] = x;
      posOut[slotPos[j]] = x;
      out[m++] = id;
      edges += e - b;
      for (int32_t q = b; q < e; ++q) zv[sp[q]] -= sv[q] * x;
    };
    for (int id = d - 1; id >= k0_; --id) processAt(id);
    auto baseAt = [&](int t) {
      double x = zv[t];
      if (x == 0) return;
      if (std::fabs(x) < drop) {
        zv[t] = 0;
        return;
      }
      x *= inv[t];
      zv[t] = x;
      posOut[posOfBase[t]] = x;
      out[m++] = t;
      const int32_t b = st[t], e = st[t + 1];
      edges += e - b;
      for (int32_t q = b; q < e; ++q) zv[ix[q]] -= vl[q] * x;
    };
    int hi = k0_;
    for (int di = int(deadBase_.size()) - 1; di >= -1; --di) {
      const int lo = di >= 0 ? deadBase_[size_t(di)] + 1 : 0;
      int t = hi;
      for (; t - 16 >= lo; t -= 16) {
        if (zeroBlock16(zv + t - 16)) continue;
        for (int b = 1; b <= 16; ++b) baseAt(t - b);
      }
      while (t > lo) baseAt(--t);
      if (di >= 0) {
        zv[deadBase_[size_t(di)]] = 0;
        hi = deadBase_[size_t(di)];
      }
    }
    z.adoptIndex(m);
    ++ps.denseSolves;
    if (mode == SolvePath::kAuto) updatePredictor(ps, tol.predictorAlpha, edges, m, d);
    return edges + (d - k0_);
  }
  for (int id = d - 1; id >= k0_; --id) process(id);
  // Base ids: the tight loop of MinorFactor's dense pass between the dead
  // base pivots (sorted), which are zeroed when reached.
  auto base = [&](int t) {
    double x = zv[t];
    if (x == 0) return;
    if (std::fabs(x) < drop) {
      zv[t] = 0;
      return;
    }
    x *= inv[t];
    zv[t] = x;
    out[m++] = t;
    const int32_t b = st[t], e = st[t + 1];
    edges += e - b;
    for (int32_t q = b; q < e; ++q) zv[ix[q]] -= vl[q] * x;
  };
  int hi = k0_;
  for (int di = int(deadBase_.size()) - 1; di >= -1; --di) {
    const int lo = di >= 0 ? deadBase_[size_t(di)] + 1 : 0;
    int t = hi;
    for (; t - 16 >= lo; t -= 16) {
      if (zeroBlock16(zv + t - 16)) continue;
      for (int b = 1; b <= 16; ++b) base(t - b);
    }
    while (t > lo) base(--t);
    if (di >= 0) {
      zv[deadBase_[size_t(di)]] = 0;
      hi = deadBase_[size_t(di)];
    }
  }
  z.adoptIndex(m);
  ++ps.denseSolves;
  if (mode == SolvePath::kAuto) updatePredictor(ps, tol.predictorAlpha, edges, m, d);
  return edges + (d - k0_);
}

// ---- U^T pass (BTRAN): row graph, ascending id ----------------------------

int MinorUpdate::reachUT(const IndexedVector& x, int64_t budget, FtScratch& ws, int64_t& edgesOut) const {
  const int d = dim();
  if (ws.visited.dim() < d) ws.grow(d);
  ws.visited.reset();
  const TriangleView& ur = minor_->upperByRow();
  const int32_t* const st = ur.start.data();
  const int32_t* const ix = ur.index.data();
  const int32_t* const next = spNext_.data();
  const int32_t* const col = spCol_.data();
  const int32_t* const head = rowHead_.data();
  int32_t* const node = ws.stackNode.data();
  int32_t* const pos = ws.stackPos.data();
  int32_t* const link = ws.stackLink.data();
  int32_t* const out = ws.reach.data();
  const uint8_t* const alive = alive_.data();
  auto start = [&](int id, int32_t& b, int32_t& lk) {
    if (!alive[id]) {
      b = 0;
      lk = -1;
    } else {
      b = id < k0_ ? st[id] : 0;
      lk = head[id];
    }
  };
  auto endOf = [&](int id) -> int32_t { return id < k0_ && alive[id] ? st[id + 1] : 0; };
  auto empty = [&](int id) {
    if (!alive[id]) return true;
    return head[id] < 0 && (id >= k0_ || st[id] == st[id + 1]);
  };
  int n = 0;
  int64_t edges = 0;
  const int32_t* const rhs = x.index();
  for (int a = 0, na = x.count(); a < na; ++a) {
    const int s = rhs[a];
    if (ws.visited.marked(s)) continue;
    ws.visited.mark(s);
    int top = 0;
    node[0] = s;
    start(s, pos[0], link[0]);
    while (top >= 0) {
      const int t = node[top];
      const int32_t end = endOf(t);
      int32_t p = pos[top];
      int32_t lk = link[top];
      bool pushed = false;
      for (;;) {
        int nx;
        if (p < end) {
          nx = ix[p++];
        } else if (lk >= 0) {
          nx = col[lk];
          lk = next[lk];
        } else {
          break;
        }
        ++edges;
        if (!ws.visited.marked(nx)) {
          ws.visited.mark(nx);
          if (empty(nx)) {
            out[n++] = nx;
            continue;
          }
          pos[top] = p;
          link[top] = lk;
          ++top;
          node[top] = nx;
          start(nx, pos[top], link[top]);
          pushed = true;
          break;
        }
      }
      if (edges > budget) {
        edgesOut = edges;
        return -1;
      }
      if (!pushed) {
        out[n++] = t;
        --top;
      }
    }
  }
  edgesOut = edges;
  return n;
}

int64_t MinorUpdate::solveUT(IndexedVector& z, PathState& ps, const Tolerances& tol, SolvePath mode,
                             FtScratch& ws) const {
  const int d = dim();
  if (d == 0) return 0;
  double* const zv = z.values();
  const TriangleView& ur = minor_->upperByRow();
  const int32_t* const st = ur.start.data();
  const int32_t* const ix = ur.index.data();
  const double* const vl = ur.value.data();
  const double* const inv = minor_->invDiag().data();
  const uint8_t* const alive = alive_.data();
  const int32_t* const next = spNext_.data();
  const int32_t* const col = spCol_.data();
  const double* const sv = spVal_.data();
  const int32_t* const head = rowHead_.data();
  const double drop = tol.drop;
  int64_t edges = 0;
  int32_t* const out = z.index();
  int m = 0;
  auto process = [&](int id) {
    double x = zv[id];
    if (x == 0) return;
    if (!alive[id] || std::fabs(x) < drop) {
      zv[id] = 0;
      return;
    }
    if (id < k0_) {
      x *= inv[id];
      const int32_t b = st[id], e = st[id + 1];
      edges += e - b;
      zv[id] = x;
      out[m++] = id;
      for (int32_t q = b; q < e; ++q) zv[ix[q]] -= vl[q] * x;
    } else {
      x *= slotInvDelta_[size_t(id - k0_ + 1)];
      zv[id] = x;
      out[m++] = id;
    }
    for (int32_t e = head[id]; e >= 0; e = next[e]) {
      zv[col[e]] -= sv[e] * x;
      ++edges;
    }
  };
  if (chooseHyper(z, ps, mode, unionNnz(), d)) {
    const int64_t budget = mode == SolvePath::kHyper ? INT64_MAX : int64_t(kLeaveRatio * double(d) / kEdgeCost) + 16;
    int64_t searched = 0;
    const int n = reachUT(z, budget, ws, searched);
    if (n >= 0) {
      const int32_t* const list = ws.reach.data();
      for (int a = n - 1; a >= 0; --a) process(list[a]);
      z.adoptIndex(m);
      ++ps.hyperSolves;
      if (double(searched) + double(n) >= kTinyWork) updatePredictor(ps, tol.predictorAlpha, searched, n, d);
      return searched + edges;
    }
    ++ps.dfsAborts;
    updatePredictor(ps, tol.predictorAlpha, searched, z.count(), d);
  }
  auto base = [&](int t) {
    double x = zv[t];
    if (x == 0) return;
    if (std::fabs(x) < drop) {
      zv[t] = 0;
      return;
    }
    x *= inv[t];
    zv[t] = x;
    out[m++] = t;
    const int32_t b = st[t], e = st[t + 1];
    edges += e - b;
    for (int32_t q = b; q < e; ++q) zv[ix[q]] -= vl[q] * x;
    for (int32_t l = head[t]; l >= 0; l = next[l]) {
      zv[col[l]] -= sv[l] * x;
      ++edges;
    }
  };
  int lo = 0;
  for (size_t di = 0; di <= deadBase_.size(); ++di) {
    const int hi = di < deadBase_.size() ? deadBase_[di] : k0_;
    int t = lo;
    for (; t + 16 <= hi; t += 16) {
      if (zeroBlock16(zv + t)) continue;
      for (int b = 0; b < 16; ++b) base(t + b);
    }
    for (; t < hi; ++t) base(t);
    if (di < deadBase_.size()) {
      zv[hi] = 0;
      lo = hi + 1;
    }
  }
  for (int id = k0_; id < d; ++id) process(id);
  z.adoptIndex(m);
  ++ps.denseSolves;
  if (mode == SolvePath::kAuto) updatePredictor(ps, tol.predictorAlpha, edges, m, d);
  return edges + (d - k0_);
}

// ---- update and truncation -------------------------------------------------

FtAppend MinorUpdate::append(int position, int deadPivot, int borderRow, int32_t leaving, int32_t entering,
                             const IndexedVector& spike, const IndexedVector& eta, double spikeBorder, double alpha,
                             const Tolerances& tol, double* deltaOut) {
  const int d = dim();
  const double* const sv = spike.values();
  const double* const ev = eta.values();
  const double drop = tol.drop;
  const uint8_t* const alive = alive_.data();
  const double uOld = deadPivot >= 0 ? diagonal(deadPivot) : -1.0;
  const double multScale = deadPivot >= 0 ? -1.0 : 1.0;
  double delta = deadPivot >= 0 ? sv[deadPivot] : spikeBorder;
  double sMax = std::fabs(delta), mMax = 0;
  forEachNonzero(eta, d, [&](int c) {
    if (c == deadPivot || !alive[c]) return;
    const double mu = multScale * ev[c];
    if (!(std::fabs(mu) >= drop)) return;
    delta -= mu * sv[c];
    mMax = std::max(mMax, std::fabs(mu));
  });
  forEachNonzero(spike, d, [&](int c) {
    if (c == deadPivot || !alive[c]) return;
    sMax = std::max(sMax, std::fabs(sv[c]));
  });
  if (deltaOut) *deltaOut = delta;
  if (!std::isfinite(delta) || !std::isfinite(mMax) || std::fabs(delta) < tol.updatePivot ||
      std::fabs(delta) < 1e-9 * sMax)
    return FtAppend::kSmallPivot;
  if (std::fabs(delta - alpha * uOld) > tol.alphaConsistency * (1 + std::fabs(delta))) return FtAppend::kAccuracy;
  const int j = t_ + 1;
  const int id = k0_ + t_;
  growSlots(j);
  growIds(id + 1);
  int64_t nSpike = 0, nEta = 0;
  forEachNonzero(spike, d, [&](int c) {
    if (c == deadPivot || !alive_[size_t(c)]) return;
    const double s = sv[c];
    if (!(std::fabs(s) >= drop)) return;
    const int32_t e = int32_t(spIdx_.size());
    spIdx_.push_back(c);
    spVal_.push_back(s);
    spCol_.push_back(id);
    spNext_.push_back(rowHead_[size_t(c)]);
    rowHead_[size_t(c)] = e;
    ++nSpike;
  });
  forEachNonzero(eta, d, [&](int c) {
    if (c == deadPivot || !alive_[size_t(c)]) return;
    const double mu = multScale * ev[c];
    if (!(std::fabs(mu) >= drop)) return;
    reIdx_.push_back(c);
    reVal_.push_back(mu);
    ++nEta;
  });
  int64_t deadAdd = 0;
  if (deadPivot >= 0) {
    alive_[size_t(deadPivot)] = 0;
    if (deadPivot < k0_) {
      deadBase_.insert(std::upper_bound(deadBase_.begin(), deadBase_.end(), int32_t(deadPivot)), int32_t(deadPivot));
      const TriangleView& ur = minor_->upperByRow();
      const TriangleView& uc = minor_->upperByCol();
      deadAdd = (ur.start[size_t(deadPivot) + 1] - ur.start[size_t(deadPivot)]) +
                (uc.start[size_t(deadPivot) + 1] - uc.start[size_t(deadPivot)]);
    }
  }
  alive_[size_t(id)] = 1;
  rowHead_[size_t(id)] = -1;
  pivOfPos_[size_t(position)] = id;
  if (entering < numCol_) ovl_[size_t(entering)] = id;
  if (leaving < numCol_ && deadPivot >= k0_) ovl_[size_t(leaving)] = -1;
  slotPos_[size_t(j)] = position;
  slotDead_[size_t(j)] = deadPivot;
  slotRow_[size_t(j)] = borderRow;
  slotLeave_[size_t(j)] = leaving;
  slotEnter_[size_t(j)] = entering;
  slotDelta_[size_t(j)] = delta;
  slotInvDelta_[size_t(j)] = 1.0 / delta;
  spStart_[size_t(j)] = int32_t(spIdx_.size());
  reStart_[size_t(j)] = int32_t(reIdx_.size());
  borders_[size_t(j)] = borders_[size_t(j - 1)] + (borderRow >= 0);
  stored_[size_t(j)] = stored_[size_t(j - 1)] + 2 * nSpike + nEta;
  dead_[size_t(j)] = dead_[size_t(j - 1)] + deadAdd;
  prefixP_[size_t(j)] = prefixP_[size_t(j - 1)] + stored_[size_t(j)] + dead_[size_t(j)];
  multMax_[size_t(j)] = std::max(multMax_[size_t(j - 1)], mMax);
  detRatio_[size_t(j)] = detRatio_[size_t(j - 1)] * std::fabs(delta / uOld);
  t_ = j;
  return FtAppend::kOk;
}

void MinorUpdate::truncate(int t) {
  if (t >= t_) return;
  for (int j = t_; j > t; --j) {
    const int id = k0_ + j - 1;
    alive_[size_t(id)] = 0;
    for (int32_t e = spStart_[size_t(j)] - 1; e >= spStart_[size_t(j - 1)]; --e)
      rowHead_[size_t(spIdx_[size_t(e)])] = spNext_[size_t(e)];
    const int p = slotDead_[size_t(j)];
    if (p >= 0) alive_[size_t(p)] = 1;
    if (p >= 0 && p < k0_) deadBase_.erase(std::lower_bound(deadBase_.begin(), deadBase_.end(), int32_t(p)));
    pivOfPos_[size_t(slotPos_[size_t(j)])] = p;
    const int32_t q = slotEnter_[size_t(j)], lv = slotLeave_[size_t(j)];
    if (q < numCol_) ovl_[size_t(q)] = -1;
    if (lv < numCol_ && p >= k0_) ovl_[size_t(lv)] = p;
  }
  const size_t sp = size_t(spStart_[size_t(t)]), re = size_t(reStart_[size_t(t)]);
  spIdx_.resize(sp);
  spNext_.resize(sp);
  spCol_.resize(sp);
  spVal_.resize(sp);
  reIdx_.resize(re);
  reVal_.resize(re);
  t_ = t;
}

}}  // namespace beers::lp
