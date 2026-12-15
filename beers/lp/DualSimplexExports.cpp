// Beers LP dual simplex: solution exports and basis queries (DualSimplex
// members).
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

double DualSimplex::colValue(int j) const { return state_.x[size_t(j)] * scale_[size_t(j)]; }

double DualSimplex::rowValue(int i) const { return state_.x[size_t(n_ + i)] * scale_[size_t(n_ + i)]; }

double DualSimplex::colDual(int j) const {
  if (exportBoundDuals_) return toCaller(bound_.d[size_t(j)] / scale_[size_t(j)]);
  const uint8_t st = state_.status[size_t(j)];
  if (st == kVarBasic) return 0.0;
  const double dj = st == kVarFixed ? freshReducedCost(j) : state_.d[size_t(j)];
  return toCaller(dj / scale_[size_t(j)]);
}

double DualSimplex::rowDual(int i) const {
  const size_t v = size_t(n_ + i);
  if (exportBoundDuals_) return toCaller(bound_.y[size_t(i)] / scale_[v]);
  return toCaller((state_.d[v] - state_.cost[v]) / scale_[v]);
}

void DualSimplex::getColValues(std::vector<double>& out) const {
  out.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) out[size_t(j)] = colValue(j);
}

void DualSimplex::getRowValues(std::vector<double>& out) const {
  out.resize(size_t(m_));
  for (int i = 0; i < m_; ++i) out[size_t(i)] = rowValue(i);
}

void DualSimplex::getColDuals(std::vector<double>& out) const {
  out.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) out[size_t(j)] = colDual(j);
}

void DualSimplex::getRowDuals(std::vector<double>& out) const {
  out.resize(size_t(m_));
  for (int i = 0; i < m_; ++i) out[size_t(i)] = rowDual(i);
}

void DualSimplex::basisFromStatus(const uint8_t* status, LpBasis& basis) const {
  basis.clear();
  basis.col_status.resize(size_t(n_));
  basis.row_status.resize(size_t(m_));
  auto map = [](uint8_t st) {
    switch (st) {
      case kVarBasic:
        return LpBasisStatus::kBasic;
      case kVarUpper:
        return LpBasisStatus::kUpper;
      case kVarFree:
        return LpBasisStatus::kZero;
      default:
        return LpBasisStatus::kLower;
    }
  };
  for (int j = 0; j < n_; ++j) basis.col_status[size_t(j)] = map(status[j]);
  for (int i = 0; i < m_; ++i) basis.row_status[size_t(i)] = map(status[n_ + i]);
  basis.valid = true;
}

void DualSimplex::getBasis(LpBasis& basis) const {
  basisFromStatus(state_.status.data(), basis);
  basis.valid = state_.valid;
}

bool DualSimplex::farkasRay(LpSparseVector& ray) const {
  ray.setup(m_);
  if (!hasRay_) return false;
  for (size_t a = 0; a < rayIndex_.size(); ++a) {
    ray.index[size_t(ray.count)] = rayIndex_[a];
    ray.array[size_t(rayIndex_[a])] = rayValue_[a];
    ++ray.count;
  }
  return true;
}

// ---------------------------------------------------------------------------
// Exports of an arbitrary state (live or checkpoint), original units.

void DualSimplex::exportColValues(const DualState& s, std::vector<double>& out) const {
  out.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) out[size_t(j)] = s.x[size_t(j)] * scale_[size_t(j)];
}

void DualSimplex::exportRowValues(const DualState& s, std::vector<double>& out, const LpData* lp) const {
  const int m = s.m;
  out.resize(size_t(m));
  if (!lp || lp->version() == lp_.version()) {
    for (int i = 0; i < m; ++i) out[size_t(i)] = s.x[size_t(n_ + i)] * scale_[size_t(n_ + i)];
    return;
  }
  // a state of another row set (its own row scales).
  for (int i = 0; i < m; ++i) out[size_t(i)] = s.x[size_t(n_ + i)] / lp->rowScale(i);
}

double DualSimplex::exportColDual(const DualState& s, int j, const LpData* lp) const {
  const uint8_t st = s.status[size_t(j)];
  if (st == kVarBasic) return 0.0;
  double dj = s.d[size_t(j)];
  if (st == kVarFixed) {
    if (!lp || lp->version() == lp_.version()) {
      dj = freshReducedCost(s, j);
    } else {
      const int32_t* const cs = lp->colStart();
      const int32_t* const ri = lp->rowIndex();
      const double* const cv = lp->colValue();
      dj = s.cost[size_t(j)];
      for (int32_t e = cs[j]; e < cs[j + 1]; ++e) {
        const size_t li = size_t(n_ + ri[e]);
        dj -= (s.d[li] - s.cost[li]) * cv[e];
      }
    }
  }
  return toCaller(invScaleExact_ ? dj * invScale_[size_t(j)] : dj / scale_[size_t(j)]);
}

double DualSimplex::exportRowDual(const DualState& s, int i, const LpData* lp) const {
  const size_t v = size_t(n_ + i);
  if (!lp || lp->version() == lp_.version())
    return toCaller(invScaleExact_ ? (s.d[v] - s.cost[v]) * invScale_[v] : (s.d[v] - s.cost[v]) / scale_[v]);
  return toCaller((s.d[v] - s.cost[v]) * lp->rowScale(i));
}

bool DualSimplex::exportFixedRowwise(const DualState& s) const {
  if (!lp_.rowSortedColumns()) return false;
  const int32_t* const rs = lp_.rowStart();
  int64_t work = 0;
  fixedRows_.clear();
  fixedRowY_.clear();
  for (int i = 0; i < m_; ++i) {
    const size_t li = size_t(n_ + i);
    const double yi = s.d[li] - s.cost[li];
    if (yi == 0) continue;
    work += rs[i + 1] - rs[i];
    fixedRows_.push_back(i);
    fixedRowY_.push_back(yi);
  }
  // Row-wise when the fixed columns hold at least fixedRowwiseShare times
  // its nonzeros.
  const int32_t* const cs = lp_.colStart();
  const uint8_t* const st = s.status.data();
  // The count also runs up to the try threshold, so a row-wise export
  // leaves lastFixedNnz_ at or above it when the fixed part is that large.
  const int64_t need = int64_t(std::ceil(cfg_.fixedRowwiseShare * double(work)));
  const int64_t stop = std::max(need, int64_t(std::ceil(cfg_.fixedRowwiseTry * double(m_))));
  int64_t fixedNnz = 0;
  for (int j = 0; j < n_ && fixedNnz < stop; ++j)
    if (st[j] == kVarFixed) fixedNnz += cs[j + 1] - cs[j];
  lastFixedNnz_ = fixedNnz;
  if (fixedNnz < need) return false;
  ++fixedRowwiseExports_;
  // Every column is summed (branch-free scatter); only the fixed ones are
  // read.
  fixedRc_.resize(size_t(n_));
  double* const rc = fixedRc_.data();
  std::copy(s.cost.data(), s.cost.data() + n_, rc);
  const int32_t* const ci = lp_.colIndex();
  const double* const rv = lp_.rowValue();
  for (size_t a = 0; a < fixedRows_.size(); ++a) {
    const int i = fixedRows_[a];
    const double yi = fixedRowY_[a];
    for (int32_t k = rs[i], k1 = rs[i + 1]; k < k1; ++k) rc[ci[k]] -= yi * rv[k];
  }
  return true;
}

void DualSimplex::exportColDuals(const DualState& s, std::vector<double>& out, const LpData* lp) const {
  out.resize(size_t(n_));
  const bool sameRows = (!lp || lp->version() == lp_.version()) && s.m == m_;
  // The row-wise sums are tried only when the last export's fixed columns
  // held at least fixedRowwiseTry m nonzeros (its y pass is O(m); on small
  // fixed parts it would only add to the column-wise pass).
  if (sameRows && double(lastFixedNnz_) >= cfg_.fixedRowwiseTry * double(m_) && exportFixedRowwise(s)) {
    // exportColDual with the fixed columns' sums from fixedRc_ (a column
    // with c_j = -0 is summed column-wise, see exportFixedRowwise).
    const uint8_t* const st = s.status.data();
    const double* const d = s.d.data();
    const double* const rc = fixedRc_.data();
    const double* const sc = scale_.data();
    const double* const inv = invScale_.data();
    const double* const cost = s.cost.data();
    const bool mul = invScaleExact_;
    for (int j = 0; j < n_; ++j) {
      const uint8_t k = st[j];
      double dj = d[j];
      if (k == kVarFixed) {
        dj = rc[j];
        if (cost[j] == 0 && std::signbit(cost[j])) dj = freshReducedCost(s, j);
      }
      out[size_t(j)] = k == kVarBasic ? 0.0 : mul ? dj * inv[j] : dj / sc[j];
    }
    if (maximize_)
      for (int j = 0; j < n_; ++j) out[size_t(j)] = -out[size_t(j)];
    return;
  }
  const int32_t* const cs = lp_.colStart();
  int64_t fixedNnz = 0;
  for (int j = 0; j < n_; ++j) {
    out[size_t(j)] = exportColDual(s, j, lp);
    if (s.status[size_t(j)] == kVarFixed) fixedNnz += cs[j + 1] - cs[j];
  }
  if (sameRows) lastFixedNnz_ = fixedNnz;
}

void DualSimplex::exportRowDuals(const DualState& s, std::vector<double>& out, const LpData* lp) const {
  out.resize(size_t(s.m));
  for (int i = 0; i < s.m; ++i) out[size_t(i)] = exportRowDual(s, i, lp);
}

double DualSimplex::primalInfeasibility(const DualState& s) const {
  if (!s.valid) return kLpInf;
  double primal = 0;
  for (int r = 0; r < m_; ++r) {
    const size_t v = size_t(s.head[size_t(r)]);
    const double xv = s.x[v];
    double viol = 0;
    if (xv < s.lower[v])
      viol = s.lower[v] - xv;
    else if (xv > s.upper[v])
      viol = xv - s.upper[v];
    if (viol > 0) primal = std::max(primal, viol * scale_[v]);
  }
  return primal;
}

void DualSimplex::infeasibilities(const DualState& s, double& primal, double& dual) const {
  primal = 0;
  dual = 0;
  if (!s.valid) {
    primal = dual = kLpInf;
    return;
  }
  primal = primalInfeasibility(s);
  // Viol > 0 only on wrong-signed nonbasics (wrongSignBits).
  const uint8_t* const stv = s.status.data();
  const double* const d = s.d.data();
  for (int v0 = 0, nm = n_ + m_; v0 < nm; v0 += 64) {
    uint64_t b = wrongSignBits(stv + v0, d + v0, std::min(64, nm - v0));
    while (b) {
      const int v = v0 + lowestBit(b);
      b &= b - 1;
      const uint8_t st = stv[v];
      const double dv = d[v];
      double viol = 0;
      if (st == kVarLower)
        viol = -dv;
      else if (st == kVarUpper)
        viol = dv;
      else
        viol = std::fabs(dv);
      if (viol > 0) dual = std::max(dual, viol / scale_[size_t(v)]);
    }
  }
}

// ---------------------------------------------------------------------------
// Basis matrix queries (live state).  B' = R B diag(p) with p = positionScale
// (LpData), so B^{-1} = diag(p) B'^{-1} R.

bool DualSimplex::basisInverseRow(int r, double* out) {
  if (!state_.valid || !factor_.hasFactor() || r < 0 || r >= m_ || !out) return false;
  rowRhs_.clear();
  rowRhs_.set(r, 1.0);
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  const double pr = scale_[size_t(state_.head[size_t(r)])];
  const double* const v = rho_.values();
  for (int i = 0; i < m_; ++i) {
    const double x = std::fabs(v[i]) <= kCancelled ? 0.0 : v[i];
    out[i] = x * pr * lp_.rowScale(i);
  }
  rho_.clear();
  rowRhs_.clear();
  return true;
}

bool DualSimplex::replacementLogicals(const int32_t* cols, int k, int32_t* rows) {
  if (!state_.valid || !factor_.hasFactor() || k < 0 || (k > 0 && (!cols || !rows))) return false;
  const DualState& s = state_;
  std::vector<uint8_t> taken(size_t(m_), 0);
  for (int a = 0; a < k; ++a) {
    rows[a] = -1;
    const int j = cols[a];
    if (unsigned(j) >= unsigned(n_) || s.status[size_t(j)] != kVarBasic) continue;
    // The logical -e_i replaces the column at position r with the pivot
    // -(B^{-1})_{r i}: row r of B^{-1} lists every candidate.
    rowRhs_.clear();
    rowRhs_.set(s.pos[size_t(j)], 1.0);
    factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
    const double* const v = rho_.values();
    int best = -1;
    double bestAbs = 0;
    for (int i = 0; i < m_; ++i) {
      if (s.status[size_t(n_ + i)] == kVarBasic || taken[size_t(i)]) continue;
      const double x = std::fabs(v[i]);
      if (x > kCancelled && x > bestAbs) {
        bestAbs = x;
        best = i;
      }
    }
    rho_.clear();
    rowRhs_.clear();
    if (best >= 0) {
      taken[size_t(best)] = 1;
      rows[a] = best;
    }
  }
  return true;
}

bool DualSimplex::basisTableauRow(int r, double* out) {
  if (!state_.valid || !factor_.hasFactor() || r < 0 || r >= m_ || !out) return false;
  rowRhs_.clear();
  rowRhs_.set(r, 1.0);
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  const double pr = scale_[size_t(state_.head[size_t(r)])];
  const double* const v = rho_.values();
  const int32_t* const cs = lp_.colStart();
  const int32_t* const ri = lp_.rowIndex();
  const double* const cv = lp_.colValue();
  for (int j = 0; j < n_; ++j) {
    double sum = 0;
    for (int32_t e = cs[j]; e < cs[j + 1]; ++e) sum += v[ri[e]] * cv[e];
    out[j] = std::fabs(sum) <= kCancelled ? 0.0 : sum * pr / scale_[size_t(j)];
  }
  rho_.clear();
  rowRhs_.clear();
  return true;
}

bool DualSimplex::basisSolve(const double* rhs, double* out, bool transpose) {
  if (!state_.valid || !factor_.hasFactor() || !rhs || !out) return false;
  // B (original units) = R^{-1} B_s S^{-1}, with R the row scales and S the
  // scales of the basic variables by position, so B^{-1} = S B_s^{-1} R and
  // B^{-T} = R B_s^{-T} S.
  rowRhs_.clear();
  if (!transpose) {
    for (int i = 0; i < m_; ++i)
      if (rhs[i] != 0) rowRhs_.set(i, rhs[i] * lp_.rowScale(i));
    factor_.solveColumn(rowRhs_, alphaCol_, SolveClass::kOther);
    const double* const v = alphaCol_.values();
    for (int r = 0; r < m_; ++r) {
      const double x = std::fabs(v[r]) <= kCancelled ? 0.0 : v[r];
      out[r] = x * scale_[size_t(state_.head[size_t(r)])];
    }
    alphaCol_.clear();
    rowRhs_.clear();
    return true;
  }
  for (int r = 0; r < m_; ++r)
    if (rhs[r] != 0) rowRhs_.set(r, rhs[r] * scale_[size_t(state_.head[size_t(r)])]);
  factor_.solveRow(rowRhs_, rho_, SolveClass::kOther);
  const double* const v = rho_.values();
  for (int i = 0; i < m_; ++i) {
    const double x = std::fabs(v[i]) <= kCancelled ? 0.0 : v[i];
    out[i] = x * lp_.rowScale(i);
  }
  rho_.clear();
  rowRhs_.clear();
  return true;
}

bool DualSimplex::basisTableauColumn(int j, double* out) {
  if (!state_.valid || !factor_.hasFactor() || j < 0 || j >= n_ || !out) return false;
  factor_.solveVariable(j, alphaCol_, SolveClass::kOther);
  const double* const v = alphaCol_.values();
  const double cj = scale_[size_t(j)];
  for (int r = 0; r < m_; ++r) {
    const double x = std::fabs(v[r]) <= kCancelled ? 0.0 : v[r];
    out[r] = x * scale_[size_t(state_.head[size_t(r)])] / cj;
  }
  alphaCol_.clear();
  return true;
}

}}  // namespace beers::lp
