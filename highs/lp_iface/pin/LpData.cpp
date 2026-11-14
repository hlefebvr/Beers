// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/LpData.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

#include "lp_iface/pin/PinEnv.h"

namespace pinlp {

namespace {
double normalizedBound(double v) {
  if (v >= kLpInfiniteBound) return kLpInf;
  if (v <= -kLpInfiniteBound) return -kLpInf;
  return v;
}
bool fail(std::string* why, const char* text) {
  if (why) *why = text;
  return false;
}
// Dense-row thresholds (HBS_PIN_SCALE_DENSE, 0 = off; ..._MINNZ): a row
// is dense when it has more than max(dense * n, minNz) entries.
double denseFraction() {
  static const double v = [] {
    const char* e = pinEnv("HBS_PIN_SCALE_DENSE");
    return e ? std::atof(e) : 0.3;
  }();
  return v;
}
int denseMinEntries() {
  static const int v = [] {
    const char* e = pinEnv("HBS_PIN_SCALE_DENSE_MINNZ");
    return e ? std::atoi(e) : 200;
  }();
  return v;
}
}  // namespace

double LpTable::originalValue(int32_t e, int col) const {
  return std::ldexp(colValue_[size_t(e)], -(rowExp_[size_t(rowIndex_[size_t(e)])] + colExp_[size_t(col)]));
}

void LpTable::computeScaling(bool scale) {
  rowExp_.assign(size_t(m_), 0);
  colExp_.assign(size_t(n_), 0);
  scalePasses_ = 0;
  const size_t nnz = rowIndex_.size();
  if (scale && nnz) {
    // log2 |a| from frexp: exact exponent + log2 of the mantissa.
    std::vector<double> la(nnz);
    for (size_t e = 0; e < nnz; ++e) {
      int ex = 0;
      const double mant = std::frexp(std::fabs(colValue_[e]), &ex);
      la[e] = double(ex) + std::log2(mant);
    }
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> lo(size_t(std::max(m_, n_))), hi(lo.size());
    // Dense block (HBS_PIN_SCALE_DENSE): when the LP carries a block
    // of dense rows (at least denseMin rows with more than max(dense * n,
    // denseMinNz) entries, at most denseMaxShare of the rows; defaults 8,
    // 0.3, 200, 0.1), those rows take no part
    // in the equilibration passes; their exponents follow from the column
    // scaling at the end, as appendRows scales rows added later.  Such
    // rows are aggregates (strong-duality cuts of the pair trees, long and
    // spanning many orders of magnitude): equilibrated with the rest, they
    // set the column scales of every column they touch and slow the dual
    // iterations of the node LPs down.
    const double dense = denseFraction();
    static const int denseMin = [] {
      const char* e = pinEnv("HBS_PIN_SCALE_DENSE_MIN");
      return e ? std::atoi(e) : 8;
    }();
    const int denseMinNz = denseMinEntries();
    static const double denseMaxShare = [] {
      const char* e = pinEnv("HBS_PIN_SCALE_DENSE_MAXSHARE");
      return e ? std::atof(e) : 0.1;
    }();
    std::vector<uint8_t> out;
    int numOut = 0;
    if (dense > 0) {
      std::vector<int32_t> rn(size_t(m_), 0);
      for (size_t e = 0; e < nnz; ++e) ++rn[size_t(rowIndex_[e])];
      out.assign(size_t(m_), 0);
      for (int i = 0; i < m_; ++i)
        if (double(rn[size_t(i)]) > std::max(dense * double(n_), double(denseMinNz))) {
          out[size_t(i)] = 1;
          ++numOut;
        }
      if (numOut < denseMin || double(numOut) > denseMaxShare * double(m_)) {
        std::fill(out.begin(), out.end(), uint8_t(0));
        numOut = 0;
      }
      if (numOut > 0)
        for (size_t e = 0; e < nnz; ++e)
          if (out[size_t(rowIndex_[e])]) la[e] = std::numeric_limits<double>::quiet_NaN();
    }
    auto worstRowRatio = [&]() {
      std::fill(lo.begin(), lo.begin() + m_, inf);
      std::fill(hi.begin(), hi.begin() + m_, -inf);
      for (int j = 0; j < n_; ++j)
        for (int32_t e = colStart_[size_t(j)]; e < colStart_[size_t(j) + 1]; ++e) {
          if (numOut > 0 && std::isnan(la[size_t(e)])) continue;
          const int i = rowIndex_[size_t(e)];
          const double v = la[size_t(e)] + rowExp_[size_t(i)] + colExp_[size_t(j)];
          lo[size_t(i)] = std::min(lo[size_t(i)], v);
          hi[size_t(i)] = std::max(hi[size_t(i)], v);
        }
      double worst = 0;
      for (int i = 0; i < m_; ++i)
        if (hi[size_t(i)] >= lo[size_t(i)]) worst = std::max(worst, hi[size_t(i)] - lo[size_t(i)]);
      return worst;
    };
    auto clampExp = [](double v) { return int32_t(std::max(-30.0, std::min(30.0, std::round(v)))); };
    double before = worstRowRatio();
    for (int pass = 0; pass < 4; ++pass) {
      // Rows (lo/hi hold the row extremes of the current scaling, from the
      // initial or the previous pass's ratio evaluation).
      for (int i = 0; i < m_; ++i)
        if (hi[size_t(i)] >= lo[size_t(i)])
          rowExp_[size_t(i)] = clampExp(rowExp_[size_t(i)] - 0.5 * (lo[size_t(i)] + hi[size_t(i)]));
      // Columns.
      for (int j = 0; j < n_; ++j) {
        double l = inf, h = -inf;
        for (int32_t e = colStart_[size_t(j)]; e < colStart_[size_t(j) + 1]; ++e) {
          if (numOut > 0 && std::isnan(la[size_t(e)])) continue;
          const double v = la[size_t(e)] + rowExp_[size_t(rowIndex_[size_t(e)])];
          l = std::min(l, v);
          h = std::max(h, v);
        }
        if (h >= l) colExp_[size_t(j)] = clampExp(-0.5 * (l + h));
      }
      scalePasses_ = pass + 1;
      const double after = worstRowRatio();
      // Ratios are log2 values: a 10% improvement of the ratio itself is
      // a decrease of log2(1/0.9) in log2 units.
      const bool small = after > before - std::log2(1.0 / 0.9);
      before = after;
      if (pass >= 1 && small) break;
    }
    if (numOut > 0) {
      // Left-out rows: exponent from their entries under the column scaling.
      std::fill(lo.begin(), lo.begin() + m_, inf);
      std::fill(hi.begin(), hi.begin() + m_, -inf);
      for (int j = 0; j < n_; ++j)
        for (int32_t e = colStart_[size_t(j)]; e < colStart_[size_t(j) + 1]; ++e) {
          const int i = rowIndex_[size_t(e)];
          if (!out[size_t(i)]) continue;
          int ex = 0;
          const double mant = std::frexp(std::fabs(colValue_[size_t(e)]), &ex);
          const double v = double(ex) + std::log2(mant) + colExp_[size_t(j)];
          lo[size_t(i)] = std::min(lo[size_t(i)], v);
          hi[size_t(i)] = std::max(hi[size_t(i)], v);
        }
      // Exponent by the row's largest entry (max |a| -> about 1), not its
      // geometric centre: a dense row spans up to 1e7 and, centred, puts
      // entries of ~1e3 into most columns, which the LU's threshold
      // pivoting then prefers.
      // HBS_PIN_SCALE_DENSE_ROWMAX = weight of the max (0.5 = centre).
      static const double denseRowMax = [] {
        const char* e = pinEnv("HBS_PIN_SCALE_DENSE_ROWMAX");
        return e ? std::atof(e) : 1.0;
      }();
      for (int i = 0; i < m_; ++i)
        if (out[size_t(i)])
          rowExp_[size_t(i)] = hi[size_t(i)] >= lo[size_t(i)]
                                   ? clampExp(-(denseRowMax * hi[size_t(i)] + (1 - denseRowMax) * lo[size_t(i)]))
                                   : 0;
    }
  }
  rowScale_.resize(size_t(m_));
  colScale_.resize(size_t(n_));
  for (int i = 0; i < m_; ++i) rowScale_[size_t(i)] = std::ldexp(1.0, rowExp_[size_t(i)]);
  for (int j = 0; j < n_; ++j) colScale_[size_t(j)] = std::ldexp(1.0, colExp_[size_t(j)]);
  // Apply (exact: powers of two).
  maxAbs_ = 0;
  minAbs_ = nnz ? std::numeric_limits<double>::infinity() : 0.0;
  for (int j = 0; j < n_; ++j) {
    const int cj = colExp_[size_t(j)];
    double norm2 = 0;
    for (int32_t e = colStart_[size_t(j)]; e < colStart_[size_t(j) + 1]; ++e) {
      const double a = std::ldexp(colValue_[size_t(e)], rowExp_[size_t(rowIndex_[size_t(e)])] + cj);
      colValue_[size_t(e)] = a;
      norm2 += a * a;
      maxAbs_ = std::max(maxAbs_, std::fabs(a));
      minAbs_ = std::min(minAbs_, std::fabs(a));
    }
    colNorm2_[j] = norm2;
    cost_[j] = std::ldexp(cost_[j], cj);
    colLower_[j] = std::ldexp(colLower_[j], -cj);
    colUpper_[j] = std::ldexp(colUpper_[j], -cj);
  }
  for (int i = 0; i < m_; ++i) {
    rowLower_[i] = std::ldexp(rowLower_[i], rowExp_[size_t(i)]);
    rowUpper_[i] = std::ldexp(rowUpper_[i], rowExp_[size_t(i)]);
  }
}

bool LpTable::load(const LpModel& model, std::string* why, bool scale) {
  if (!model.consistent()) return fail(why, "inconsistent model");
  if (model.a_value.size() >= size_t(std::numeric_limits<int32_t>::max())) return fail(why, "nnz(A) too large");
  n_ = model.num_col;
  m_ = model.num_row;
  maximize_ = model.sense == LpSense::kMaximize;
  offset_ = model.offset;
  const double sign = maximize_ ? -1.0 : 1.0;

  cost_.resize(0);
  cost_.resize(size_t(n_));
  colLower_.resize(size_t(n_));
  colUpper_.resize(size_t(n_));
  rowLower_.resize(size_t(m_));
  rowUpper_.resize(size_t(m_));
  for (int j = 0; j < n_; ++j) {
    const double c = model.col_cost[j];
    if (!std::isfinite(c)) return fail(why, "non-finite cost");
    cost_[j] = sign * c;
    const double l = model.col_lower[j], u = model.col_upper[j];
    if (std::isnan(l) || std::isnan(u)) return fail(why, "NaN bound");
    colLower_[j] = normalizedBound(l);
    colUpper_[j] = normalizedBound(u);
  }
  for (int i = 0; i < m_; ++i) {
    const double l = model.row_lower[i], u = model.row_upper[i];
    if (std::isnan(l) || std::isnan(u)) return fail(why, "NaN bound");
    rowLower_[i] = normalizedBound(l);
    rowUpper_[i] = normalizedBound(u);
  }

  // CSC copy with zeros dropped and duplicates summed (stamp per column).
  colStart_.assign(size_t(n_) + 1, 0);
  rowIndex_.clear();
  rowIndex_.reserve(model.a_value.size());
  colValue_.clear();
  colValue_.reserve(model.a_value.size());
  std::vector<int32_t> where(size_t(m_), -1);
  maxAbs_ = 0;
  minAbs_ = std::numeric_limits<double>::infinity();
  colNorm2_.resize(size_t(n_));
  for (int j = 0; j < n_; ++j) {
    const int32_t begin = int32_t(rowIndex_.size());
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; ++k) {
      const double a = model.a_value[k];
      if (!std::isfinite(a)) return fail(why, "non-finite coefficient");
      if (a == 0) continue;
      const int i = model.a_index[k];
      if (where[i] >= begin) {
        colValue_[size_t(where[i])] += a;
      } else {
        where[i] = int32_t(rowIndex_.size());
        rowIndex_.push_back(i);
        colValue_.push_back(a);
      }
    }
    // Remove entries that cancelled to zero through summation.
    int32_t out = begin;
    double norm2 = 0;
    for (int32_t k = begin; k < int32_t(rowIndex_.size()); ++k) {
      const double a = colValue_[size_t(k)];
      if (a == 0) continue;
      rowIndex_[size_t(out)] = rowIndex_[size_t(k)];
      colValue_[size_t(out)] = a;
      ++out;
      norm2 += a * a;
      maxAbs_ = std::max(maxAbs_, std::fabs(a));
      minAbs_ = std::min(minAbs_, std::fabs(a));
    }
    rowIndex_.resize(size_t(out));
    colValue_.resize(size_t(out));
    colStart_[size_t(j) + 1] = out;
    colNorm2_[j] = norm2;
  }
  if (rowIndex_.empty()) minAbs_ = 0;
  rowSortedColumns_ = true;
  for (int j = 0; j < n_ && rowSortedColumns_; ++j)
    for (int32_t k = colStart_[size_t(j)] + 1; k < colStart_[size_t(j) + 1]; ++k)
      if (rowIndex_[size_t(k) - 1] > rowIndex_[size_t(k)]) {
        rowSortedColumns_ = false;
        break;
      }
  computeScaling(scale);

  rowId_.resize(size_t(m_));
  const uint64_t first = LpData::drawRowIds(uint64_t(m_));
  for (int i = 0; i < m_; ++i) rowId_[size_t(i)] = first + uint64_t(i);
  buildCsr();
  return true;
}

void LpTable::buildCsr() {
  // CSR by counting sort, with cross maps.
  const size_t nnz = rowIndex_.size();
  rowStart_.assign(size_t(m_) + 1, 0);
  for (size_t k = 0; k < nnz; ++k) ++rowStart_[size_t(rowIndex_[k]) + 1];
  for (int i = 0; i < m_; ++i) rowStart_[size_t(i) + 1] += rowStart_[size_t(i)];
  colIndex_.resize(nnz);
  rowValue_.resize(0);
  rowValue_.resize(nnz);
  cscToCsr_.resize(nnz);
  csrToCsc_.resize(nnz);
  std::vector<int32_t> next(rowStart_.begin(), rowStart_.end() - 1);
  for (int j = 0; j < n_; ++j)
    for (int32_t k = colStart_[size_t(j)]; k < colStart_[size_t(j) + 1]; ++k) {
      const int32_t p = next[size_t(rowIndex_[size_t(k)])]++;
      colIndex_[size_t(p)] = j;
      rowValue_[size_t(p)] = colValue_[size_t(k)];
      cscToCsr_[size_t(k)] = p;
      csrToCsc_[size_t(p)] = k;
    }
}

bool LpTable::rebuild(const LpTable& b, const uint8_t* del, int k, const double* lower, const double* upper,
                      const LpIndex* start, const LpIndex* index, const double* value, uint64_t firstId,
                      std::string* why) {
  n_ = b.n_;
  maximize_ = b.maximize_;
  offset_ = b.offset_;
  cost_ = b.cost_;
  colLower_ = b.colLower_;
  colUpper_ = b.colUpper_;
  colExp_ = b.colExp_;
  colScale_ = b.colScale_;
  scalePasses_ = b.scalePasses_;
  // Kept rows and their new indices.
  std::vector<int32_t> newOf(size_t(b.m_), -1);
  int kept = 0;
  for (int i = 0; i < b.m_; ++i)
    if (!del || !del[i]) newOf[size_t(i)] = kept++;
  m_ = kept + k;
  rowLower_.resize(0);
  rowLower_.resize(size_t(m_));
  rowUpper_.resize(0);
  rowUpper_.resize(size_t(m_));
  rowExp_.resize(size_t(m_));
  rowScale_.resize(size_t(m_));
  rowId_.resize(size_t(m_));
  for (int i = 0; i < b.m_; ++i) {
    const int r = newOf[size_t(i)];
    if (r < 0) continue;
    rowLower_[size_t(r)] = b.rowLower_[size_t(i)];
    rowUpper_[size_t(r)] = b.rowUpper_[size_t(i)];
    rowExp_[size_t(r)] = b.rowExp_[size_t(i)];
    rowScale_[size_t(r)] = b.rowScale_[size_t(i)];
    rowId_[size_t(r)] = b.rowId_[size_t(i)];
  }
  // Appended rows: duplicates summed, zeros dropped (stamp per row).
  std::vector<int32_t> aCol;
  std::vector<double> aVal;
  std::vector<int32_t> aStart(size_t(k) + 1, 0);
  {
    std::vector<int32_t> where(size_t(n_), -1);
    for (int a = 0; a < k; ++a) {
      const int32_t begin = int32_t(aCol.size());
      for (LpIndex q = start[a]; q < start[a + 1]; ++q) {
        const double v = value[q];
        const LpIndex j = index[q];
        if (!std::isfinite(v)) return fail(why, "non-finite coefficient");
        if (j < 0 || j >= n_) return fail(why, "column index out of range");
        if (v == 0) continue;
        if (where[size_t(j)] >= begin) {
          aVal[size_t(where[size_t(j)])] += v;
        } else {
          where[size_t(j)] = int32_t(aCol.size());
          aCol.push_back(int32_t(j));
          aVal.push_back(v);
        }
      }
      int32_t out = begin;
      for (int32_t q = begin; q < int32_t(aCol.size()); ++q)
        if (aVal[size_t(q)] != 0) {
          aCol[size_t(out)] = aCol[size_t(q)];
          aVal[size_t(out)] = aVal[size_t(q)];
          ++out;
        }
      aCol.resize(size_t(out));
      aVal.resize(size_t(out));
      aStart[size_t(a) + 1] = out;
      const double l = lower[a], u = upper[a];
      if (std::isnan(l) || std::isnan(u)) return fail(why, "NaN bound");
    }
  }
  const bool scaled = b.scalePasses_ > 0;
  auto clampExp = [](double v) { return int32_t(std::max(-30.0, std::min(30.0, std::round(v)))); };
  // Appended rows never touch the column scaling (kept from the base); the
  // row exponent centres the row's entries, except for a dense row, which
  // takes its exponent from its largest entry under the kept column scaling
  // (max |a| -> about 1), the rule computeScaling gives the dense block.
  const double denseAppendNz = denseFraction() > 0 ? std::max(denseFraction() * double(n_), double(denseMinEntries()))
                                                   : std::numeric_limits<double>::infinity();
  for (int a = 0; a < k; ++a) {
    const int r = kept + a;
    int32_t ex = 0;
    const bool denseRow = double(aStart[size_t(a) + 1] - aStart[size_t(a)]) > denseAppendNz;
    if (scaled && aStart[size_t(a) + 1] > aStart[size_t(a)]) {
      double lo = std::numeric_limits<double>::infinity(), hi = -lo;
      for (int32_t q = aStart[size_t(a)]; q < aStart[size_t(a) + 1]; ++q) {
        int e2 = 0;
        const double mant = std::frexp(std::fabs(aVal[size_t(q)]), &e2);
        const double la = double(e2) + std::log2(mant) + colExp_[size_t(aCol[size_t(q)])];
        lo = std::min(lo, la);
        hi = std::max(hi, la);
      }
      ex = clampExp(denseRow ? -hi : -0.5 * (lo + hi));
    }
    rowExp_[size_t(r)] = ex;
    rowScale_[size_t(r)] = std::ldexp(1.0, ex);
    rowLower_[size_t(r)] = std::ldexp(normalizedBound(lower[a]), ex);
    rowUpper_[size_t(r)] = std::ldexp(normalizedBound(upper[a]), ex);
    rowId_[size_t(r)] = firstId + uint64_t(a);
  }
  // CSC: kept entries in the base order (renumbered), then the appended
  // rows' entries in ascending row order.
  std::vector<int32_t> addCount(size_t(n_) + 1, 0);
  for (int32_t c : aCol) ++addCount[size_t(c) + 1];
  for (int j = 0; j < n_; ++j) addCount[size_t(j) + 1] += addCount[size_t(j)];
  colStart_.assign(size_t(n_) + 1, 0);
  rowIndex_.clear();
  colValue_.clear();
  rowIndex_.reserve(b.rowIndex_.size() + aCol.size());
  colValue_.reserve(b.rowIndex_.size() + aCol.size());
  // Appended entries grouped by column (stable in row order).
  std::vector<int32_t> addRow(aCol.size());
  std::vector<double> addVal(aCol.size());
  {
    std::vector<int32_t> next(addCount.begin(), addCount.end() - 1);
    for (int a = 0; a < k; ++a)
      for (int32_t q = aStart[size_t(a)]; q < aStart[size_t(a) + 1]; ++q) {
        const int32_t p = next[size_t(aCol[size_t(q)])]++;
        addRow[size_t(p)] = kept + a;
        addVal[size_t(p)] = std::ldexp(aVal[size_t(q)], rowExp_[size_t(kept + a)] + colExp_[size_t(aCol[size_t(q)])]);
      }
  }
  colNorm2_.resize(size_t(n_));
  maxAbs_ = 0;
  minAbs_ = std::numeric_limits<double>::infinity();
  rowSortedColumns_ = b.rowSortedColumns_;
  for (int j = 0; j < n_; ++j) {
    double norm2 = 0;
    for (int32_t e = b.colStart_[size_t(j)]; e < b.colStart_[size_t(j) + 1]; ++e) {
      const int r = newOf[size_t(b.rowIndex_[size_t(e)])];
      if (r < 0) continue;
      const double a = b.colValue_[size_t(e)];
      rowIndex_.push_back(r);
      colValue_.push_back(a);
      norm2 += a * a;
      maxAbs_ = std::max(maxAbs_, std::fabs(a));
      minAbs_ = std::min(minAbs_, std::fabs(a));
    }
    for (int32_t p = addCount[size_t(j)]; p < addCount[size_t(j) + 1]; ++p) {
      const double a = addVal[size_t(p)];
      rowIndex_.push_back(addRow[size_t(p)]);
      colValue_.push_back(a);
      norm2 += a * a;
      maxAbs_ = std::max(maxAbs_, std::fabs(a));
      minAbs_ = std::min(minAbs_, std::fabs(a));
    }
    colStart_[size_t(j) + 1] = int32_t(rowIndex_.size());
    colNorm2_[j] = norm2;
  }
  if (rowIndex_.empty()) minAbs_ = 0;
  if (rowIndex_.size() >= size_t(std::numeric_limits<int32_t>::max())) return fail(why, "nnz(A) too large");
  buildCsr();
  return true;
}

void EligibleRows::build(const LpData& lp, const uint8_t* eligible) {
  lp_ = &lp;
  const int n = lp.numCol(), m = lp.numRow();
  const size_t nnz = size_t(lp.numNz());
  eligible_.assign(size_t(n), 1);
  if (eligible)
    for (int j = 0; j < n; ++j) eligible_[size_t(j)] = eligible[j] ? 1 : 0;
  rowStart_.assign(lp.rowStart(), lp.rowStart() + m + 1);
  eligEnd_.resize(size_t(m));
  // Every slot below is written by the fill (one per CSC entry), so no
  // clearing and no per-call allocation (cold restores rebuild the
  // partition).
  colOf_.resize(nnz);
  val_.resize(nnz);
  cscToRow_.resize(nnz);
  rowToCsc_.resize(nnz);
  const int32_t* const cstart = lp.colStart();
  const int32_t* const rindex = lp.rowIndex();
  const double* const cval = lp.colValue();
  // Eligible entries fill each row from the front, ineligible from the back.
  front_.assign(rowStart_.begin(), rowStart_.end() - 1);
  back_.assign(rowStart_.begin() + 1, rowStart_.end());
  int32_t* const front = front_.data();
  int32_t* const back = back_.data();
  int32_t* const colOf = colOf_.data();
  double* const val = val_.data();
  int32_t* const cscToRow = cscToRow_.data();
  int32_t* const rowToCsc = rowToCsc_.data();
  const uint8_t* const elig = eligible_.data();
  for (int j = 0; j < n; ++j) {
    const bool on = elig[j] != 0;
    for (int32_t e = cstart[j]; e < cstart[j + 1]; ++e) {
      const int i = rindex[e];
      const int32_t p = on ? front[i]++ : --back[i];
      colOf[p] = j;
      val[p] = cval[e];
      cscToRow[e] = p;
      rowToCsc[p] = e;
    }
  }
  for (int i = 0; i < m; ++i) eligEnd_[size_t(i)] = front[i];
}

void EligibleRows::setEligible(int j, bool on) {
  if ((eligible_[size_t(j)] != 0) == on) return;
  eligible_[size_t(j)] = on ? 1 : 0;
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  for (int32_t e = cstart[j]; e < cstart[j + 1]; ++e) {
    const int i = rindex[e];
    const int32_t p = cscToRow_[size_t(e)];
    // on: swap with the first ineligible entry; off: with the last eligible.
    const int32_t q = on ? eligEnd_[size_t(i)] : eligEnd_[size_t(i)] - 1;
    if (p != q) {
      const int32_t eq = rowToCsc_[size_t(q)];
      std::swap(colOf_[size_t(p)], colOf_[size_t(q)]);
      std::swap(val_[size_t(p)], val_[size_t(q)]);
      rowToCsc_[size_t(p)] = eq;
      rowToCsc_[size_t(q)] = e;
      cscToRow_[size_t(eq)] = p;
      cscToRow_[size_t(e)] = q;
    }
    eligEnd_[size_t(i)] += on ? 1 : -1;
  }
}

bool EligibleRows::check(const LpData& lp) const {
  const int m = lp.numRow();
  for (int i = 0; i < m; ++i) {
    if (eligEnd_[size_t(i)] < rowStart_[size_t(i)] || eligEnd_[size_t(i)] > rowStart_[size_t(i) + 1]) return false;
    for (int32_t p = rowStart_[size_t(i)]; p < rowStart_[size_t(i) + 1]; ++p) {
      const int j = colOf_[size_t(p)];
      const bool inPrefix = p < eligEnd_[size_t(i)];
      if (inPrefix != (eligible_[size_t(j)] != 0)) return false;
      const int32_t e = rowToCsc_[size_t(p)];
      if (cscToRow_[size_t(e)] != p || lp.rowIndex()[e] != i || lp.colValue()[e] != val_[size_t(p)]) return false;
      if (e < lp.colStart()[j] || e >= lp.colStart()[j + 1]) return false;
    }
  }
  return true;
}

namespace {
// Process-unique row ids and table versions (lock-free atomics, safe from
// any thread): checkpoints reconcile row sets by id and compare table
// versions, so ids must never collide across tables.
std::atomic<uint64_t> g_rowIds{1};
std::atomic<uint64_t> g_tableVersion{1};
}  // namespace

uint64_t LpData::drawRowIds(uint64_t count) { return g_rowIds.fetch_add(count == 0 ? 1 : count); }

LpData::LpData() : t_(std::make_shared<LpTable>()) {}

bool LpData::load(const LpModel& model, std::string* why, bool scale) {
  auto t = std::make_shared<LpTable>();
  if (!t->load(model, why, scale)) return false;
  t->version_ = g_tableVersion.fetch_add(1);
  t_ = std::move(t);
  return true;
}

bool LpData::sameRows(const LpData& other) const {
  if (t_ == other.t_ || t_->version_ == other.t_->version_) return true;
  return t_->m_ == other.t_->m_ && t_->n_ == other.t_->n_ &&
         std::equal(t_->rowId_.begin(), t_->rowId_.end(), other.t_->rowId_.begin());
}

bool LpData::appendRows(int k, const double* lower, const double* upper, const LpIndex* start, const LpIndex* index,
                        const double* value, std::string* why) {
  if (k <= 0) return k == 0;
  auto t = std::make_shared<LpTable>();
  if (!t->rebuild(*t_, nullptr, k, lower, upper, start, index, value, drawRowIds(uint64_t(k)), why)) return false;
  t->version_ = g_tableVersion.fetch_add(1);
  t_ = std::move(t);
  return true;
}

void LpData::deleteRows(const uint8_t* del) {
  bool any = false;
  for (int i = 0; i < t_->m_ && !any; ++i) any = del[i] != 0;
  if (!any) return;
  auto t = std::make_shared<LpTable>();
  const LpIndex zero = 0;
  t->rebuild(*t_, del, 0, nullptr, nullptr, &zero, nullptr, nullptr, 0, nullptr);
  t->version_ = g_tableVersion.fetch_add(1);
  t_ = std::move(t);
}

}  // namespace pinlp
