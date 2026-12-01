// Available under the MIT License; see LICENSE.
#include "beers/lp/MinorFactor.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>

#include "beers/lp/Timers.h"
#include "beers/lp/SolvePathModel.h"
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

namespace beers { namespace lp {

namespace {
enum : uint8_t { kActive = 0, kPivoted = 1, kDependent = 2 };
inline uint64_t buildTsc() { return readTsc(); }
// Columns of A requested ahead of the input pass of a build.
constexpr int kInputPrefetch = 8;

// Index of the first p[q] == v, q < n, or -1.  Same result as the plain
// loop; SSE2 compares 16 entries per step (the Markowitz phase spent
// most of its time in these scans when a few long rows -- dense cut rows --
// lose one entry per pivot).
// The lane of a hit and the tail of fewer than 16 entries are resolved
// with 4-entry compares instead of a scalar rescan.
inline int findIndex(const int32_t* p, int n, int32_t v) {
  int q = 0;
#if defined(__SSE2__) && defined(__GNUC__)
  const __m128i key = _mm_set1_epi32(v);
  for (; q + 16 <= n; q += 16) {
    const __m128i a = _mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q)), key);
    const __m128i b = _mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q + 4)), key);
    const __m128i c = _mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q + 8)), key);
    const __m128i d = _mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q + 12)), key);
    if (_mm_movemask_epi8(_mm_or_si128(_mm_or_si128(a, b), _mm_or_si128(c, d))) != 0) {
      const unsigned m =
          unsigned(_mm_movemask_ps(_mm_castsi128_ps(a))) | unsigned(_mm_movemask_ps(_mm_castsi128_ps(b))) << 4 |
          unsigned(_mm_movemask_ps(_mm_castsi128_ps(c))) << 8 | unsigned(_mm_movemask_ps(_mm_castsi128_ps(d))) << 12;
      return q + __builtin_ctz(m);
    }
  }
  for (; q + 4 <= n; q += 4) {
    const unsigned m = unsigned(_mm_movemask_ps(
        _mm_castsi128_ps(_mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q)), key))));
    if (m != 0) return q + __builtin_ctz(m);
  }
#elif defined(__SSE2__)
  const __m128i key = _mm_set1_epi32(v);
  for (; q + 16 <= n; q += 16) {
    const __m128i a = _mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q)), key);
    const __m128i b = _mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q + 4)), key);
    const __m128i c = _mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q + 8)), key);
    const __m128i d = _mm_cmpeq_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p + q + 12)), key);
    if (_mm_movemask_epi8(_mm_or_si128(_mm_or_si128(a, b), _mm_or_si128(c, d))) != 0) break;
  }
#endif
  for (; q < n; ++q)
    if (p[q] == v) return q;
  return -1;
}
}  // namespace

// Elimination state machine for one build.
class MinorBuilder {
 public:
  MinorBuilder(MinorFactor& f, MinorWorkspace& w, const Tolerances& tol, double u, bool columnFloor)
      : f_(f), w_(w), tol_(tol), u_(u), columnFloor_(columnFloor) {}

  bool run(int k, const int32_t* cbeg, const int32_t* cend, const int32_t* ri, const double* va, const int32_t* rowMap,
           MinorFactor::Spill* spill);

 private:
  // ---- the build's steps (run) ---------------------------------------------
  // Factor maps and workspace sized for a k x k minor.
  void setup(int k);
  // The column file (50% slack) and the A21 spill from the source columns,
  // the absolute pivot tolerance, the row file.
  void loadInput(const int32_t* cbeg, const int32_t* cend, const int32_t* ri, const double* va, const int32_t* rowMap,
                 MinorFactor::Spill* spill);
  // Phase A: column and row singletons with lazy deletion.
  void phaseSingletons();
  // Both files compacted to the active submatrix, lines linked.
  void compactActive();
  // Phase B: Markowitz with the dense tail switch; the dense tail's cycles.
  uint64_t phaseMarkowitz();

  // ---- line storage -------------------------------------------------------
  void colReserve(int c, int need);
  void rowReserve(int i, int need);
  void compactCols(size_t extra);
  void compactRows(size_t extra);
  int findInCol(int c, int r) const { return findIndex(&w_.colIdx[size_t(w_.colStart[c])], w_.colLen[c], r); }
  void rowRemove(int i, int c) {
    int32_t* p = &w_.rowIdx[size_t(w_.rowStart[i])];
    const int n = w_.rowLen[i];
    const int q = findIndex(p, n, c);
    if (q >= 0) {
      p[q] = p[n - 1];
      --w_.rowLen[i];
    }
  }
  // Removes row r from column c and returns its value.
  double colTake(int c, int r) {
    const size_t s = size_t(w_.colStart[c]);
    const int q = findInCol(c, r);
    const double v = w_.colVal[s + size_t(q)];
    const int last = --w_.colLen[c];
    w_.colIdx[s + size_t(q)] = w_.colIdx[s + size_t(last)];
    w_.colVal[s + size_t(q)] = w_.colVal[s + size_t(last)];
    return v;
  }
  double colMax(int c) {
    if (w_.colMaxStale[c]) {
      double m = 0;
      const size_t s = size_t(w_.colStart[c]);
      for (int q = 0, n = w_.colLen[c]; q < n; ++q) m = std::max(m, std::fabs(w_.colVal[s + size_t(q)]));
      w_.colMax[c] = m;
      w_.colMaxStale[c] = 0;
    }
    return w_.colMax[c];
  }
  // ---- buckets ------------------------------------------------------------
  void colLink(int c) {
    const int b = w_.colLen[c];
    const int h = w_.colHead[size_t(b)];
    w_.colNext[c] = h;
    w_.colPrev[c] = -1;
    if (h >= 0) w_.colPrev[h] = c;
    w_.colHead[size_t(b)] = c;
    w_.colBucket[c] = b;
  }
  void colUnlink(int c) {
    const int b = w_.colBucket[c];
    if (b < 0) return;
    const int p = w_.colPrev[c], n = w_.colNext[c];
    if (p >= 0)
      w_.colNext[p] = n;
    else
      w_.colHead[size_t(b)] = n;
    if (n >= 0) w_.colPrev[n] = p;
    w_.colBucket[c] = -1;
  }
  void rowLink(int i) {
    const int b = w_.rowLen[i];
    const int h = w_.rowHead[size_t(b)];
    w_.rowNext[i] = h;
    w_.rowPrev[i] = -1;
    if (h >= 0) w_.rowPrev[h] = i;
    w_.rowHead[size_t(b)] = i;
    w_.rowBucket[i] = b;
  }
  void rowUnlink(int i) {
    const int b = w_.rowBucket[i];
    if (b < 0) return;
    const int p = w_.rowPrev[i], n = w_.rowNext[i];
    if (p >= 0)
      w_.rowNext[p] = n;
    else
      w_.rowHead[size_t(b)] = n;
    if (n >= 0) w_.rowPrev[n] = p;
    w_.rowBucket[i] = -1;
  }
  void colRebucket(int c) {
    if (w_.colState[c] != kActive) return;
    const int len = w_.colLen[c];
    if (len == 0) {
      colUnlink(c);
      w_.colState[c] = kDependent;
      --activeCols_;
      return;
    }
    if (w_.colBucket[c] != len) {
      colUnlink(c);
      colLink(c);
    }
    if (len == 1 && phaseA_) w_.colQueue.push_back(c);
  }
  void rowRebucket(int i) {
    if (w_.rowState[i] != kActive) return;
    const int len = w_.rowLen[i];
    if (len == 0) {
      rowUnlink(i);
      w_.rowState[i] = kDependent;
      --activeRows_;
      return;
    }
    if (w_.rowBucket[i] != len) {
      rowUnlink(i);
      rowLink(i);
    }
    if (len == 1 && phaseA_) w_.rowQueue.push_back(i);
  }
  // ---- elimination output ---------------------------------------------------
  // The L / U entry files only grow: nl_ / nu_ count the entries of this
  // build, so no build clears and re-zeroes them.
  void pushL(int i, double v) {
    if (nl_ == w_.lIdx.size()) growOut(w_.lIdx, w_.lVal, nl_);
    w_.lIdx[nl_] = i;
    w_.lVal[nl_] = v;
    ++nl_;
  }
  void pushU(int c, double v) {
    if (nu_ == w_.uIdx.size()) growOut(w_.uIdx, w_.uVal, nu_);
    w_.uIdx[nu_] = c;
    w_.uVal[nu_] = v;
    ++nu_;
  }
  static void growOut(std::vector<int32_t>& idx, std::vector<double>& val, size_t n) {
    const size_t size = std::max<size_t>(16, 2 * n);
    idx.resize(size);
    val.resize(size);
  }
  // ---- elimination --------------------------------------------------------
  void killCol(int c);
  void eliminate(int r, int s);
  // 1: candidate found; 0: a column was killed, retry; -1: none.
  int search(int& r, int& s);
  void denseTail();
  void finish();

  MinorFactor& f_;
  MinorWorkspace& w_;
  const Tolerances& tol_;
  const double u_;
  int k_ = 0;
  int next_ = 0;  // next pivot index
  int activeCols_ = 0, activeRows_ = 0;
  int64_t nnzActive_ = 0;
  size_t nl_ = 0, nu_ = 0;  // L / U entries emitted
  double absTol_ = 0;
  const bool columnFloor_;
  bool phaseA_ = false;
  // The absolute pivot tolerance of column c (MinorFactor::build).
  double absTolOf(int c) const { return columnFloor_ ? w_.colFloor[size_t(c)] : absTol_; }
};

void MinorBuilder::compactCols(size_t extra) {
  size_t total = extra;
  for (int c = 0; c < k_; ++c)
    if (w_.colState[c] == kActive) total += size_t(w_.colLen[c]) + size_t(w_.colLen[c]) / 2 + 4;
  std::vector<int32_t> idx(std::max(total + total / 2, w_.colIdx.size()));
  std::vector<double> val(idx.size());
  size_t end = 0;
  for (int c = 0; c < k_; ++c) {
    if (w_.colState[c] != kActive) {
      w_.colLen[c] = w_.colCap[c] = 0;
      w_.colStart[c] = 0;
      continue;
    }
    const size_t s = size_t(w_.colStart[c]);
    const int n = w_.colLen[c];
    std::memcpy(&idx[end], &w_.colIdx[s], size_t(n) * sizeof(int32_t));
    std::memcpy(&val[end], &w_.colVal[s], size_t(n) * sizeof(double));
    w_.colStart[c] = int32_t(end);
    w_.colCap[c] = n + n / 2 + 4;
    end += size_t(w_.colCap[c]);
  }
  w_.colIdx.swap(idx);
  w_.colVal.swap(val);
  w_.colEnd = int32_t(end);
}

void MinorBuilder::compactRows(size_t extra) {
  size_t total = extra;
  for (int i = 0; i < k_; ++i)
    if (w_.rowState[i] == kActive) total += size_t(w_.rowLen[i]) + size_t(w_.rowLen[i]) / 2 + 4;
  std::vector<int32_t> idx(std::max(total + total / 2, w_.rowIdx.size()));
  size_t end = 0;
  for (int i = 0; i < k_; ++i) {
    if (w_.rowState[i] != kActive) {
      w_.rowLen[i] = w_.rowCap[i] = 0;
      w_.rowStart[i] = 0;
      continue;
    }
    const size_t s = size_t(w_.rowStart[i]);
    const int n = w_.rowLen[i];
    std::memcpy(&idx[end], &w_.rowIdx[s], size_t(n) * sizeof(int32_t));
    w_.rowStart[i] = int32_t(end);
    w_.rowCap[i] = n + n / 2 + 4;
    end += size_t(w_.rowCap[i]);
  }
  w_.rowIdx.swap(idx);
  w_.rowEnd = int32_t(end);
}

void MinorBuilder::colReserve(int c, int need) {
  if (w_.colCap[c] >= need) return;
  const int cap = need + need / 2 + 4;
  if (w_.colStart[c] + w_.colCap[c] == w_.colEnd && size_t(w_.colStart[c]) + size_t(cap) <= w_.colIdx.size()) {
    // Last line in the pool: grow in place.
    w_.colEnd = w_.colStart[c] + cap;
    w_.colCap[c] = cap;
    return;
  }
  if (size_t(w_.colEnd) + size_t(cap) > w_.colIdx.size()) compactCols(size_t(cap));
  const size_t s = size_t(w_.colStart[c]), d = size_t(w_.colEnd);
  const int n = w_.colLen[c];
  std::memmove(&w_.colIdx[d], &w_.colIdx[s], size_t(n) * sizeof(int32_t));
  std::memmove(&w_.colVal[d], &w_.colVal[s], size_t(n) * sizeof(double));
  w_.colStart[c] = int32_t(d);
  w_.colCap[c] = cap;
  w_.colEnd += cap;
}

void MinorBuilder::rowReserve(int i, int need) {
  if (w_.rowCap[i] >= need) return;
  const int cap = need + need / 2 + 4;
  if (w_.rowStart[i] + w_.rowCap[i] == w_.rowEnd && size_t(w_.rowStart[i]) + size_t(cap) <= w_.rowIdx.size()) {
    w_.rowEnd = w_.rowStart[i] + cap;
    w_.rowCap[i] = cap;
    return;
  }
  if (size_t(w_.rowEnd) + size_t(cap) > w_.rowIdx.size()) compactRows(size_t(cap));
  const size_t s = size_t(w_.rowStart[i]), d = size_t(w_.rowEnd);
  std::memmove(&w_.rowIdx[d], &w_.rowIdx[s], size_t(w_.rowLen[i]) * sizeof(int32_t));
  w_.rowStart[i] = int32_t(d);
  w_.rowCap[i] = cap;
  w_.rowEnd += cap;
}

void MinorBuilder::killCol(int c) {
  const size_t s = size_t(w_.colStart[c]);
  for (int q = 0, n = w_.colLen[c]; q < n; ++q) {
    const int i = w_.colIdx[s + size_t(q)];
    rowRemove(i, c);
    rowRebucket(i);
  }
  nnzActive_ -= w_.colLen[c];
  w_.colLen[c] = 0;
  colUnlink(c);
  w_.colState[c] = kDependent;
  --activeCols_;
}

void MinorBuilder::eliminate(int r, int s) {
  const int t = next_++;
  const size_t cs = size_t(w_.colStart[s]);
  const int pq = findInCol(s, r);
  const double piv = w_.colVal[cs + size_t(pq)];
  f_.diag_[size_t(t)] = piv;
  f_.pivOfRow_[size_t(r)] = t;
  f_.pivOfCol_[size_t(s)] = t;
  f_.rowOfPiv_[size_t(t)] = r;
  f_.colOfPiv_[size_t(t)] = s;

  // L column t: the other entries of column s, divided by the pivot.
  const size_t lBegin = nl_;
  w_.lStart[size_t(t)] = int32_t(lBegin);
  const double inv = 1.0 / piv;
  for (int q = 0, n = w_.colLen[s]; q < n; ++q) {
    const int i = w_.colIdx[cs + size_t(q)];
    if (i == r) continue;
    pushL(i, w_.colVal[cs + size_t(q)] * inv);
    rowRemove(i, s);
  }
  nnzActive_ -= w_.colLen[s];
  w_.colLen[s] = 0;
  colUnlink(s);
  w_.colState[s] = kPivoted;
  --activeCols_;

  // U row t: the other entries of row r, taken out of their columns.
  const size_t uBegin = nu_;
  w_.uStart[size_t(t)] = int32_t(uBegin);
  {
    const size_t rs = size_t(w_.rowStart[r]);
    for (int q = 0, n = w_.rowLen[r]; q < n; ++q) {
      const int c = w_.rowIdx[rs + size_t(q)];
      if (c == s) continue;
      pushU(c, colTake(c, r));
      --nnzActive_;
    }
  }
  w_.rowLen[r] = 0;
  rowUnlink(r);
  w_.rowState[r] = kPivoted;
  --activeRows_;

  const size_t lEnd = nl_, uEnd = nu_;
  f_.stats_.schurUpdates += int64_t(lEnd - lBegin) * int64_t(uEnd - uBegin);
  // Schur complement update a_ic -= l_i * u_c.
  if (lEnd > lBegin) {
    const int nL = int(lEnd - lBegin);
    for (size_t e = uBegin; e < uEnd; ++e) {
      const int c = w_.uIdx[e];
      const double uv = w_.uVal[e];
      // Position of each L row in column c: a scatter of the column (two
      // stores per entry) or, for a short L column against a long column, a
      // vector search per L row (marking costs a full column for very few
      // L rows).  Rows are unique in a column and
      // the fill entries appended below belong to other L rows, so both
      // give the same position.
      const int len0 = w_.colLen[c];
      const bool scan = len0 >= 32 && int64_t(nL) * (len0 / 4 + 16) < int64_t(len0) * 3 / 2;
      if (!scan) {
        w_.mark.reset();
        const size_t s0 = size_t(w_.colStart[c]);
        for (int q = 0; q < len0; ++q) {
          const int i = w_.colIdx[s0 + size_t(q)];
          w_.mark.mark(i);
          w_.posMap[size_t(i)] = q;
        }
      }
      bool cancelled = false;
      for (size_t g = lBegin; g < lEnd; ++g) {
        const int i = w_.lIdx[g];
        const double delta = w_.lVal[g] * uv;
        const int q = scan ? findIndex(&w_.colIdx[size_t(w_.colStart[c])], len0, i)
                           : (w_.mark.marked(i) ? w_.posMap[size_t(i)] : -1);
        if (q >= 0) {
          double& a = w_.colVal[size_t(w_.colStart[c]) + size_t(q)];
          a -= delta;
          if (std::fabs(a) < tol_.drop) {
            a = 0;
            cancelled = true;
          }
        } else if (std::fabs(delta) >= tol_.drop) {
          colReserve(c, w_.colLen[c] + 1);
          const size_t p = size_t(w_.colStart[c]) + size_t(w_.colLen[c]);
          w_.colIdx[p] = i;
          w_.colVal[p] = -delta;
          ++w_.colLen[c];
          rowReserve(i, w_.rowLen[i] + 1);
          w_.rowIdx[size_t(w_.rowStart[i]) + size_t(w_.rowLen[i])] = c;
          ++w_.rowLen[i];
          ++nnzActive_;
        }
      }
      if (cancelled) {
        const size_t s0 = size_t(w_.colStart[c]);
        for (int q = 0; q < w_.colLen[c];) {
          if (w_.colVal[s0 + size_t(q)] != 0) {
            ++q;
            continue;
          }
          const int i = w_.colIdx[s0 + size_t(q)];
          rowRemove(i, c);
          const int last = --w_.colLen[c];
          w_.colIdx[s0 + size_t(q)] = w_.colIdx[s0 + size_t(last)];
          w_.colVal[s0 + size_t(q)] = w_.colVal[s0 + size_t(last)];
          --nnzActive_;
        }
      }
      w_.colMaxStale[c] = 1;
      ++w_.colVersion[c];
      colRebucket(c);
    }
  } else {
    for (size_t e = uBegin; e < uEnd; ++e) {
      const int c = w_.uIdx[e];
      w_.colMaxStale[c] = 1;
      ++w_.colVersion[c];
      colRebucket(c);
    }
  }
  for (size_t g = lBegin; g < lEnd; ++g) rowRebucket(w_.lIdx[g]);
}

int MinorBuilder::search(int& br, int& bs) {
  int64_t best = -1;
  double bestAbs = 0;
  int examined = 0;
  const int limit = tol_.searchLimit;
  for (int cnt = 1; cnt <= k_; ++cnt) {
    for (int c = w_.colHead[size_t(cnt)]; c >= 0; c = w_.colNext[c]) {
      if (best >= 0 && examined >= limit) break;
      const double cm = colMax(c);
      if (cm < absTolOf(c)) {
        killCol(c);
        return 0;
      }
      const double thr = u_ * cm;
      const size_t s0 = size_t(w_.colStart[c]);
      int bi = -1, bl = 0;
      double ba = 0;
      for (int q = 0; q < cnt; ++q) {
        const double a = std::fabs(w_.colVal[s0 + size_t(q)]);
        if (a < thr || a < absTolOf(c)) continue;
        const int i = w_.colIdx[s0 + size_t(q)];
        const int len = w_.rowLen[i];
        if (bi < 0 || len < bl || (len == bl && a > ba)) {
          bi = i;
          bl = len;
          ba = a;
        }
      }
      ++examined;
      if (bi < 0) continue;
      const int64_t merit = int64_t(bl - 1) * (cnt - 1);
      if (best < 0 || merit < best || (merit == best && ba > bestAbs)) {
        best = merit;
        bestAbs = ba;
        br = bi;
        bs = c;
      }
    }
    if (best >= 0 && best <= int64_t(cnt - 1) * (cnt - 1)) return 1;
    // A row candidate's merit needs no value: a column longer than lenCap
    // cannot win against best (merit > best) and is skipped before its
    // entry is searched (colMax is a cache of the current column, so
    // leaving it stale changes no later value).
    auto capOf = [cnt](int64_t b) {
      return b < 0 || cnt == 1 ? INT_MAX : int(std::min<int64_t>(b / (cnt - 1) + 1, INT_MAX));
    };
    int lenCap = capOf(best);
    for (int r = w_.rowHead[size_t(cnt)]; r >= 0; r = w_.rowNext[r]) {
      if (best >= 0 && examined >= limit) break;
      const size_t r0 = size_t(w_.rowStart[r]);
      for (int q = 0; q < cnt; ++q) {
        const int s = w_.rowIdx[r0 + size_t(q)];
        const int len = w_.colLen[s];
        if (len > lenCap) continue;
        // A row singleton whose entry failed the threshold test fails it
        // again while its column is unchanged (the test reads only that
        // column), so it is not rescanned.
        if (cnt == 1 && w_.rowFailCol[r] == s && w_.rowFailVersion[r] == w_.colVersion[s]) continue;
        const int p = findIndex(&w_.colIdx[size_t(w_.colStart[s])], len, r);
        const double a = std::fabs(w_.colVal[size_t(w_.colStart[s]) + size_t(p)]);
        if (a < absTolOf(s) || a < u_ * colMax(s)) {
          if (cnt == 1) {
            w_.rowFailCol[r] = s;
            w_.rowFailVersion[r] = w_.colVersion[s];
          }
          continue;
        }
        const int64_t merit = int64_t(cnt - 1) * (len - 1);
        if (best < 0 || merit < best || (merit == best && a > bestAbs)) {
          best = merit;
          bestAbs = a;
          br = r;
          bs = s;
          lenCap = capOf(best);
        }
      }
      ++examined;
    }
    if (best >= 0 && best <= int64_t(cnt) * (cnt - 1)) return 1;
    if (best >= 0 && examined >= limit) return 1;
  }
  return best >= 0 ? 1 : -1;
}

void MinorBuilder::denseTail() {
  // Columns in ascending count order, rows: every active row.
  w_.denseCols.clear();
  for (int cnt = 1; cnt <= k_; ++cnt)
    for (int c = w_.colHead[size_t(cnt)]; c >= 0; c = w_.colNext[c]) w_.denseCols.push_back(c);
  w_.denseRows.clear();
  for (int i = 0; i < k_; ++i)
    if (w_.rowState[i] == kActive) {
      w_.posMap[size_t(i)] = int32_t(w_.denseRows.size());
      w_.denseRows.push_back(i);
    }
  const int rA = int(w_.denseRows.size()), cA = int(w_.denseCols.size());
  f_.stats_.denseRows = rA;
  f_.stats_.denseCols = cA;
  w_.dense.assign(size_t(rA) * size_t(cA), 0.0);
  double* const D = w_.dense.data();
  for (int cc = 0; cc < cA; ++cc) {
    const int c = w_.denseCols[size_t(cc)];
    const size_t s0 = size_t(w_.colStart[c]);
    for (int q = 0, n = w_.colLen[c]; q < n; ++q)
      D[size_t(cc) * rA + size_t(w_.posMap[size_t(w_.colIdx[s0 + size_t(q)])])] = w_.colVal[s0 + size_t(q)];
  }
  w_.denseDone.assign(size_t(rA), 0);
  // Multipliers of the current pivot by dense row (0 for done rows and zero
  // entries): the Schur update of a column is one contiguous loop over the
  // multiplier range (the same a -= l * u per updated entry as the
  // former list loop, and a zero multiplier leaves an entry's value as it
  // is, so the factor is bitwise the same).
  w_.denseL.assign(size_t(rA), 0.0);
  double* const lf = w_.denseL.data();
  for (int cc = 0; cc < cA; ++cc) {
    const int c = w_.denseCols[size_t(cc)];
    double* const col = D + size_t(cc) * rA;
    int pr = -1;
    double pa = 0;
    for (int rr = 0; rr < rA; ++rr) {
      if (w_.denseDone[size_t(rr)]) continue;
      const double a = std::fabs(col[rr]);
      if (a > pa) {
        pa = a;
        pr = rr;
      }
    }
    w_.colState[c] = kDependent;  // overwritten below when pivoted
    colUnlink(c);
    if (pr < 0 || pa < absTolOf(c)) continue;
    const int r = w_.denseRows[size_t(pr)];
    const double piv = col[pr];
    const int t = next_++;
    ++f_.stats_.densePivots;
    f_.diag_[size_t(t)] = piv;
    f_.pivOfRow_[size_t(r)] = t;
    f_.pivOfCol_[size_t(c)] = t;
    f_.rowOfPiv_[size_t(t)] = r;
    f_.colOfPiv_[size_t(t)] = c;
    w_.colState[c] = kPivoted;
    w_.rowState[r] = kPivoted;
    w_.denseDone[size_t(pr)] = 1;
    w_.lStart[size_t(t)] = int32_t(nl_);
    const double inv = 1.0 / piv;
    int lo = rA, hi = -1;
    for (int rr = 0; rr < rA; ++rr) {
      lf[rr] = 0;
      if (w_.denseDone[size_t(rr)] || col[rr] == 0) continue;
      const double l = col[rr] * inv;
      lf[rr] = l;
      lo = std::min(lo, rr);
      hi = rr;
      if (std::fabs(l) >= tol_.drop) {
        pushL(w_.denseRows[size_t(rr)], l);
      }
    }
    w_.uStart[size_t(t)] = int32_t(nu_);
    if (hi >= lo) f_.stats_.schurUpdates += int64_t(hi - lo + 1) * int64_t(cA - cc - 1);
    for (int cc2 = cc + 1; cc2 < cA; ++cc2) {
      double* const col2 = D + size_t(cc2) * rA;
      const double uv = col2[pr];
      if (uv == 0) continue;
      if (std::fabs(uv) >= tol_.drop) {
        pushU(w_.denseCols[size_t(cc2)], uv);
      }
      for (int rr = lo; rr <= hi; ++rr) col2[rr] -= lf[rr] * uv;
    }
  }
  for (int i = 0; i < k_; ++i)
    if (w_.rowState[i] == kActive) {
      w_.rowState[i] = kDependent;
      rowUnlink(i);
    }
  activeCols_ = activeRows_ = 0;
}

void MinorBuilder::finish() {
  MinorFactor& f = f_;
  const int k = k_;
  const int rank = next_;
  f.rank_ = rank;
  f.depCols_.clear();
  f.depRows_.clear();
  if (rank < k) {
    for (int c = 0; c < k; ++c)
      if (f.pivOfCol_[size_t(c)] < 0) f.depCols_.push_back(c);
    for (int i = 0; i < k; ++i)
      if (f.pivOfRow_[size_t(i)] < 0) f.depRows_.push_back(i);
  }
  w_.lStart[size_t(rank)] = int32_t(nl_);
  w_.uStart[size_t(rank)] = int32_t(nu_);

  // Column view of L and row view of U directly (remapped, dependent
  // targets dropped); the transposed views by counting sort.
  auto emit = [&](const std::vector<int32_t>& start, const std::vector<int32_t>& idx, const std::vector<double>& val,
                  size_t total, const std::vector<int32_t>& map, TriangleView& line, TriangleView& cross) {
    line.start.resize(size_t(rank) + 1);
    line.index.resize(total);
    line.value.resize(total);
    cross.start.assign(size_t(rank) + 1, 0);
    int32_t* const ls = line.start.data();
    int32_t* const li = line.index.data();
    double* const lv = line.value.data();
    int32_t* const cs2 = cross.start.data();
    const int32_t* const st = start.data();
    const int32_t* const ix = idx.data();
    const double* const vl = val.data();
    const int32_t* const mp = map.data();
    int32_t out = 0;
    ls[0] = 0;
    for (int t = 0; t < rank; ++t) {
      for (int32_t e = st[t], end = st[t + 1]; e < end; ++e) {
        const int tt = mp[ix[e]];
        if (tt < 0) continue;
        li[out] = tt;
        lv[out] = vl[e];
        ++out;
        ++cs2[tt + 1];
      }
      ls[t + 1] = out;
    }
    line.index.resize(size_t(out));
    line.value.resize(size_t(out));
    for (int t = 0; t < rank; ++t) cs2[t + 1] += cs2[t];
    cross.index.resize(size_t(out));
    cross.value.resize(size_t(out));
    int32_t* const ci = cross.index.data();
    double* const cv = cross.value.data();
    std::vector<int32_t>& nextv = w_.stackPos;
    nextv.assign(cross.start.begin(), cross.start.end() - 1);
    int32_t* const nx = nextv.data();
    for (int t = 0; t < rank; ++t)
      for (int32_t e = ls[t], end = ls[t + 1]; e < end; ++e) {
        const int32_t p = nx[li[e]]++;
        ci[p] = t;
        cv[p] = lv[e];
      }
  };
  emit(w_.lStart, w_.lIdx, w_.lVal, nl_, f.pivOfRow_, f.lCol_, f.lRow_);
  emit(w_.uStart, w_.uIdx, w_.uVal, nu_, f.pivOfCol_, f.uRow_, f.uCol_);
  // Reciprocal pivots for the solves: a multiply instead of a divide on
  // the dependency chain of every nonzero line.
  f.invDiag_.resize(size_t(rank));
  for (int t = 0; t < rank; ++t) f.invDiag_[size_t(t)] = 1.0 / f.diag_[size_t(t)];
}

void MinorBuilder::setup(int k) {
  k_ = k;
  MinorFactor& f = f_;
  f.k_ = k;
  f.stats_ = MinorFactor::Stats();
  f.rowOfPiv_.assign(size_t(k), -1);
  f.colOfPiv_.assign(size_t(k), -1);
  f.pivOfRow_.assign(size_t(k), -1);
  f.pivOfCol_.assign(size_t(k), -1);
  f.diag_.resize(0);
  f.diag_.resize(size_t(k));
  const size_t ku = size_t(k);
  w_.colStart.resize(ku);
  w_.colLen.resize(ku);
  w_.colCap.resize(ku);
  w_.rowStart.resize(ku);
  w_.rowLen.assign(ku, 0);
  w_.rowCap.resize(ku);
  w_.colHead.assign(ku + 1, -1);
  w_.colNext.resize(ku);
  w_.colPrev.resize(ku);
  w_.colBucket.assign(ku, -1);
  w_.rowHead.assign(ku + 1, -1);
  w_.rowNext.resize(ku);
  w_.rowPrev.resize(ku);
  w_.rowBucket.assign(ku, -1);
  w_.colMax.resize(ku);
  w_.colMaxStale.assign(ku, 1);
  w_.colVersion.assign(ku, 0);
  w_.rowFailCol.assign(ku, -1);
  w_.rowFailVersion.resize(ku);
  w_.colState.assign(ku, kActive);
  w_.rowState.assign(ku, kActive);
  w_.posMap.resize(ku);
  if (w_.mark.dim() < k) w_.mark.setup(k);
  w_.lStart.resize(ku + 1);
  w_.uStart.resize(ku + 1);
  nl_ = nu_ = 0;
  w_.colQueue.clear();
  w_.rowQueue.clear();
}

void MinorBuilder::loadInput(const int32_t* cbeg, const int32_t* cend, const int32_t* ri, const double* va,
                             const int32_t* rowMap, MinorFactor::Spill* spill) {
  const int k = k_;
  MinorFactor& f = f_;
  // Column file with 50% slack (sized from the source lengths, an upper
  // bound of the kept entries), filled straight from the source; row file
  // by counting.
  size_t need = 0, raw = 0;
  for (int c = 0; c < k; ++c) {
    const int n = cend[c] - cbeg[c];
    need += size_t(n) + size_t(n) / 2 + 4;
    raw += size_t(n);
  }
  if (w_.colIdx.size() < 2 * need) {
    w_.colIdx.resize(2 * need);
    w_.colVal.resize(2 * need);
  }
  double maxAbs = 0;
  if (columnFloor_) w_.colFloor.assign(size_t(k), 0.0);
  f.inputNnz_ = 0;
  int32_t* spillTarget = nullptr;
  double* spillValue = nullptr;
  int32_t spillCount = 0;
  if (spill) {
    spill->start.resize(size_t(k) + 1);
    if (spill->target.size() < raw) spill->target.resize(raw);
    if (spill->value.size() < raw) spill->value.resize(raw);
    spillTarget = spill->target.data();
    spillValue = spill->value.data();
  }
  {
    int32_t* const cidx = w_.colIdx.data();
    double* const cval = w_.colVal.data();
    int32_t* const rlen = w_.rowLen.data();
    size_t end = 0;
    for (int c = 0; c < k; ++c) {
      const int n = cend[c] - cbeg[c];
      // The basic columns sit anywhere in A and the input pass is the first
      // touch of them since the last build: request a column a few ahead
      // (the copy waited on these loads; no effect on the values).
#if defined(__GNUC__)
      if (c + kInputPrefetch < k) {
        __builtin_prefetch(ri + cbeg[c + kInputPrefetch]);
        __builtin_prefetch(va + cbeg[c + kInputPrefetch]);
      }
#endif
      w_.colStart[size_t(c)] = int32_t(end);
      size_t p = end;
      if (spill) spill->start[size_t(c)] = spillCount;
      for (int32_t e = cbeg[c], ee = cend[c]; e < ee; ++e) {
        const int i = rowMap ? rowMap[ri[e]] : ri[e];
        if (i < 0) {
          if (i <= -2 && spillTarget) {
            spillTarget[spillCount] = -2 - i;
            spillValue[spillCount] = va[e];
            ++spillCount;
          }
          continue;
        }
        const double v = va[e];
        cidx[p] = i;
        cval[p] = v;
        ++p;
        ++rlen[i];
        maxAbs = std::max(maxAbs, std::fabs(v));
        if (columnFloor_) w_.colFloor[size_t(c)] = std::max(w_.colFloor[size_t(c)], std::fabs(v));
      }
      w_.colLen[size_t(c)] = int32_t(p - end);
      f.inputNnz_ += int64_t(p - end);
      w_.colCap[size_t(c)] = n + n / 2 + 4;
      end += size_t(w_.colCap[size_t(c)]);
    }
    w_.colEnd = int32_t(end);
    if (spill) {
      spill->start[size_t(k)] = spillCount;
      spill->target.resize(size_t(spillCount));
      spill->value.resize(size_t(spillCount));
    }
  }
  absTol_ = tol_.absPivotRelative * std::max(1.0, maxAbs);
  f.absPivotTol_ = absTol_;
  if (columnFloor_)
    for (int c = 0; c < k; ++c) w_.colFloor[size_t(c)] = tol_.absPivotRelative * std::max(1.0, w_.colFloor[size_t(c)]);
  size_t rneed = 0;
  for (int i = 0; i < k; ++i) rneed += size_t(w_.rowLen[size_t(i)]) * 3 / 2 + 4;
  if (w_.rowIdx.size() < 2 * rneed) w_.rowIdx.resize(2 * rneed);
  if (w_.rowVal.size() < w_.rowIdx.size()) w_.rowVal.resize(w_.rowIdx.size());
  {
    size_t end = 0;
    for (int i = 0; i < k; ++i) {
      w_.rowStart[size_t(i)] = int32_t(end);
      w_.rowCap[size_t(i)] = w_.rowLen[size_t(i)] * 3 / 2 + 4;
      end += size_t(w_.rowCap[size_t(i)]);
      w_.rowLen[size_t(i)] = 0;
    }
    w_.rowEnd = int32_t(end);
    const int32_t* const cidx = w_.colIdx.data();
    const double* const cval = w_.colVal.data();
    int32_t* const ridx = w_.rowIdx.data();
    double* const rval = w_.rowVal.data();
    int32_t* const rlen = w_.rowLen.data();
    const int32_t* const rst = w_.rowStart.data();
    for (int c = 0; c < k; ++c) {
      const size_t s0 = size_t(w_.colStart[size_t(c)]);
      for (size_t p = s0, pe = s0 + size_t(w_.colLen[size_t(c)]); p < pe; ++p) {
        const int i = cidx[p];
        const size_t q = size_t(rst[i]) + size_t(rlen[i]++);
        ridx[q] = c;
        rval[q] = cval[p];
      }
    }
  }
  activeCols_ = activeRows_ = k;
  next_ = 0;
  phaseA_ = false;
}

void MinorBuilder::phaseSingletons() {
  const int k = k_;
  const size_t ku = size_t(k);
  MinorFactor& f = f_;
  // Phase A (singletons) with lazy deletion: only active counts change;
  // entries of pivoted lines stay in the files (skipped by state) until the
  // compaction below.  No arithmetic happens, so the row file values (kept
  // for this phase only) equal the column file values.
  //
  // Everything is read through local pointers and counters: the state
  // arrays are byte arrays, and a byte store may alias any memory, so
  // member and vector accesses would be reloaded after every state change.
  // Each line enters its queue at most once (counts only fall) and each
  // input entry yields at most one L or U entry here, so the outputs are
  // preallocated and trimmed afterwards.
  {
    const size_t nnzIn = size_t(f.inputNnz_);
    w_.colCnt.assign(w_.colLen.begin(), w_.colLen.begin() + k);
    w_.rowCnt.assign(w_.rowLen.begin(), w_.rowLen.begin() + k);
    w_.colQueue.resize(ku);
    w_.rowQueue.resize(ku);
    if (w_.lIdx.size() < nnzIn) {
      w_.lIdx.resize(nnzIn);
      w_.lVal.resize(nnzIn);
    }
    if (w_.uIdx.size() < nnzIn) {
      w_.uIdx.resize(nnzIn);
      w_.uVal.resize(nnzIn);
    }
    int32_t* const colCnt = w_.colCnt.data();
    int32_t* const rowCnt = w_.rowCnt.data();
    uint8_t* const colState = w_.colState.data();
    uint8_t* const rowState = w_.rowState.data();
    int32_t* const colQueue = w_.colQueue.data();
    int32_t* const rowQueue = w_.rowQueue.data();
    const int32_t* const colStart = w_.colStart.data();
    const int32_t* const colLen = w_.colLen.data();
    const int32_t* const colIdx = w_.colIdx.data();
    const double* const colVal = w_.colVal.data();
    const int32_t* const rowStart = w_.rowStart.data();
    const int32_t* const rowLen = w_.rowLen.data();
    const int32_t* const rowIdx = w_.rowIdx.data();
    const double* const rowVal = w_.rowVal.data();
    int32_t* const lIdx = w_.lIdx.data();
    double* const lVal = w_.lVal.data();
    int32_t* const uIdx = w_.uIdx.data();
    double* const uVal = w_.uVal.data();
    int32_t* const lStart = w_.lStart.data();
    int32_t* const uStart = w_.uStart.data();
    double* const diag = f.diag_.data();
    int32_t* const pivOfRow = f.pivOfRow_.data();
    int32_t* const pivOfCol = f.pivOfCol_.data();
    int32_t* const rowOfPiv = f.rowOfPiv_.data();
    int32_t* const colOfPiv = f.colOfPiv_.data();
    const double absTol = absTol_, u = u_;
    int activeCols = k, activeRows = k, next = 0, singletons = 0;
    int ncq = 0, nrq = 0, nl = 0, nu = 0;
    for (int c = 0; c < k; ++c) {
      if (colCnt[c] == 0) {
        colState[c] = kDependent;
        --activeCols;
      } else if (colCnt[c] == 1) {
        colQueue[ncq++] = c;
      }
    }
    for (int i = 0; i < k; ++i) {
      if (rowCnt[i] == 0) {
        rowState[i] = kDependent;
        --activeRows;
      } else if (rowCnt[i] == 1) {
        rowQueue[nrq++] = i;
      }
    }
    auto dropRowCount = [&](int i) {
      const int cnt = --rowCnt[i];
      if (cnt == 1) {
        rowQueue[nrq++] = i;
      } else if (cnt == 0) {
        rowState[i] = kDependent;
        --activeRows;
      }
    };
    auto dropColCount = [&](int c) {
      const int cnt = --colCnt[c];
      if (cnt == 1) {
        colQueue[ncq++] = c;
      } else if (cnt == 0) {
        colState[c] = kDependent;
        --activeCols;
      }
    };
    auto newPivot = [&](int r, int c, double piv) {
      const int t = next++;
      diag[t] = piv;
      pivOfRow[r] = t;
      pivOfCol[c] = t;
      rowOfPiv[t] = r;
      colOfPiv[t] = c;
      lStart[t] = nl;
      uStart[t] = nu;
      colState[c] = kPivoted;
      rowState[r] = kPivoted;
      --activeCols;
      --activeRows;
      ++singletons;
    };
    int cq = 0, rq = 0;
    while (cq < ncq || rq < nrq) {
      while (cq < ncq) {
        const int c = colQueue[cq++];
        if (colState[c] != kActive || colCnt[c] != 1) continue;
        const int32_t s0 = colStart[c];
        int r = -1;
        double a = 0;
        for (int32_t q = s0, qe = s0 + colLen[c]; q < qe; ++q) {
          const int i = colIdx[q];
          if (rowState[i] == kActive) {
            r = i;
            a = colVal[q];
            break;
          }
        }
        if (std::fabs(a) < (columnFloor_ ? w_.colFloor[size_t(c)] : absTol)) {
          colState[c] = kDependent;
          --activeCols;
          if (r >= 0) dropRowCount(r);
          continue;
        }
        newPivot(r, c, a);
        // U row: the other active entries of row r.
        const int32_t r0 = rowStart[r];
        for (int32_t q = r0, qe = r0 + rowLen[r]; q < qe; ++q) {
          const int cc = rowIdx[q];
          if (colState[cc] != kActive) continue;
          uIdx[nu] = cc;
          uVal[nu] = rowVal[q];
          ++nu;
          dropColCount(cc);
        }
      }
      while (rq < nrq) {
        const int r = rowQueue[rq++];
        if (rowState[r] != kActive || rowCnt[r] != 1) continue;
        const int32_t r0 = rowStart[r];
        int sc = -1;
        double a = 0;
        for (int32_t q = r0, qe = r0 + rowLen[r]; q < qe; ++q) {
          const int c = rowIdx[q];
          if (colState[c] == kActive) {
            sc = c;
            a = rowVal[q];
            break;
          }
        }
        if (sc < 0) continue;
        // Threshold against the active entries of column sc.
        const int32_t s0 = colStart[sc], se = s0 + colLen[sc];
        double cm = 0;
        for (int32_t q = s0; q < se; ++q)
          if (rowState[colIdx[q]] == kActive) cm = std::max(cm, std::fabs(colVal[q]));
        if (std::fabs(a) < (columnFloor_ ? w_.colFloor[size_t(sc)] : absTol) || std::fabs(a) < u * cm) continue;
        newPivot(r, sc, a);
        // L column: the other active entries of column sc over the pivot.
        const double inv = 1.0 / a;
        for (int32_t q = s0; q < se; ++q) {
          const int i = colIdx[q];
          if (rowState[i] != kActive) continue;
          lIdx[nl] = i;
          lVal[nl] = colVal[q] * inv;
          ++nl;
          dropRowCount(i);
        }
      }
    }
    nl_ = size_t(nl);
    nu_ = size_t(nu);
    w_.colQueue.clear();
    w_.rowQueue.clear();
    activeCols_ = activeCols;
    activeRows_ = activeRows;
    next_ = next;
    f.stats_.singletonPivots += singletons;
  }
}

void MinorBuilder::compactActive() {
  const int k = k_;
  // Compact both files to the active submatrix (forward, in place: a line
  // never grows, so its new region ends before the next line's old one).
  // Nothing to compact when phase A pivoted every column.
  if (activeCols_ > 0) {
    size_t endc = 0;
    nnzActive_ = 0;
    for (int c = 0; c < k; ++c) {
      const size_t s0 = size_t(w_.colStart[size_t(c)]);
      const int n = w_.colLen[size_t(c)];
      w_.colStart[size_t(c)] = int32_t(endc);
      if (w_.colState[size_t(c)] != kActive) {
        w_.colLen[size_t(c)] = w_.colCap[size_t(c)] = 0;
        continue;
      }
      int len = 0;
      for (int q = 0; q < n; ++q) {
        const int i = w_.colIdx[s0 + size_t(q)];
        if (w_.rowState[size_t(i)] != kActive) continue;
        w_.colIdx[endc + size_t(len)] = i;
        w_.colVal[endc + size_t(len)] = w_.colVal[s0 + size_t(q)];
        ++len;
      }
      w_.colLen[size_t(c)] = len;
      w_.colCap[size_t(c)] = len + len / 2 + 4;
      endc += size_t(w_.colCap[size_t(c)]);
      nnzActive_ += len;
    }
    w_.colEnd = int32_t(endc);
    size_t endr = 0;
    for (int i = 0; i < k; ++i) {
      const size_t r0 = size_t(w_.rowStart[size_t(i)]);
      const int n = w_.rowLen[size_t(i)];
      w_.rowStart[size_t(i)] = int32_t(endr);
      if (w_.rowState[size_t(i)] != kActive) {
        w_.rowLen[size_t(i)] = w_.rowCap[size_t(i)] = 0;
        continue;
      }
      int len = 0;
      for (int q = 0; q < n; ++q) {
        const int c = w_.rowIdx[r0 + size_t(q)];
        if (w_.colState[size_t(c)] != kActive) continue;
        w_.rowIdx[endr + size_t(len)] = c;
        ++len;
      }
      w_.rowLen[size_t(i)] = len;
      w_.rowCap[size_t(i)] = len + len / 2 + 4;
      endr += size_t(w_.rowCap[size_t(i)]);
    }
    w_.rowEnd = int32_t(endr);
    for (int c = 0; c < k; ++c)
      if (w_.colState[size_t(c)] == kActive) colLink(c);
    for (int i = 0; i < k; ++i)
      if (w_.rowState[size_t(i)] == kActive) rowLink(i);
  }
}

uint64_t MinorBuilder::phaseMarkowitz() {
  uint64_t denseCycles = 0;
  MinorWorkspace::BuildProfile& prof = w_.profile;
  MinorFactor& f = f_;
  while (activeCols_ > 0) {
    if (activeCols_ >= tol_.denseMinSize &&
        double(nnzActive_) > tol_.denseSwitch * double(activeCols_) * double(activeRows_)) {
      ++prof.denseBuilds;
      prof.denseArea += int64_t(activeCols_) * int64_t(activeRows_);
      const uint64_t td = buildTsc();
      denseTail();
      denseCycles = buildTsc() - td;
      break;
    }
    int r = -1, s = -1;
    const int found = search(r, s);
    if (found == 0) continue;
    if (found < 0) break;
    eliminate(r, s);
    ++f.stats_.markowitzPivots;
  }
  return denseCycles;
}

bool MinorBuilder::run(int k, const int32_t* cbeg, const int32_t* cend, const int32_t* ri, const double* va,
                       const int32_t* rowMap, MinorFactor::Spill* spill) {
  const uint64_t tStart = buildTsc();
  setup(k);
  loadInput(cbeg, cend, ri, va, rowMap, spill);
  const uint64_t tInput = buildTsc();
  phaseSingletons();
  const uint64_t tPhaseA = buildTsc();
  compactActive();
  const uint64_t tCompact = buildTsc();
  const uint64_t denseCycles = phaseMarkowitz();
  const uint64_t tPhaseB = buildTsc();
  MinorFactor& f = f_;
  MinorWorkspace::BuildProfile& prof = w_.profile;
  finish();
  const uint64_t tEnd = buildTsc();
  prof.cycles[0] += tInput - tStart;
  prof.cycles[1] += tPhaseA - tInput;
  prof.cycles[2] += tCompact - tPhaseA;
  prof.cycles[3] += tPhaseB - tCompact - denseCycles;
  prof.cycles[4] += denseCycles;
  prof.cycles[5] += tEnd - tPhaseB;
  ++prof.builds;
  prof.dim += k;
  prof.inputNnz += f.inputNnz_;
  prof.fill += f.fill();
  prof.singletons += f.stats_.singletonPivots;
  prof.markowitz += f.stats_.markowitzPivots;
  prof.densePivots += f.stats_.densePivots;
  prof.schurUpdates += f.stats_.schurUpdates;
  return f.rank_ == k;
}

bool MinorFactor::build(int k, const int32_t* colBegin, const int32_t* colEnd, const int32_t* rowIndex,
                        const double* value, const int32_t* rowMap, const Tolerances& tol, double threshold,
                        MinorWorkspace& ws, Spill* spill, bool columnFloor) {
  MinorBuilder b(*this, ws, tol, threshold, columnFloor);
  return b.run(k, colBegin, colEnd, rowIndex, value, rowMap, spill);
}

// ---- triangular solves ------------------------------------------------------

namespace {

using pathmodel::kEdgeCost;
using pathmodel::kEnterRatio;
using pathmodel::kLeaveRatio;
using pathmodel::kNodeCost;
using pathmodel::kTinyWork;
using pathmodel::updatePredictor;
using pathmodel::zeroBlock;
constexpr int kBlock = pathmodel::kZeroBlock;

// Dense loop over all t in the given direction.  x[t] is final when t is
// visited, so the index of the result is recorded on the fly (no separate
// rebuild pass).  Returns the edges of the nonzero lines (predictor input).
inline int64_t denseLoop(const TriangleView& v, const double* invDiag, bool ascending, double drop, IndexedVector& x) {
  double* const xv = x.values();
  int32_t* const out = x.index();
  const int k = x.dim();
  const int32_t* const st = v.start.data();
  const int32_t* const ix = v.index.data();
  const double* const vl = v.value.data();
  int n = 0;
  int64_t edges = 0;
  auto process = [&](int t) {
    double xt = xv[t];
    if (xt == 0) return;
    if (std::fabs(xt) < drop) {
      xv[t] = 0;
      return;
    }
    if (invDiag) xv[t] = xt = xt * invDiag[t];
    out[n++] = t;
    const int32_t begin = st[t], end = st[t + 1];
    edges += end - begin;
    for (int32_t e = begin; e < end; ++e) xv[ix[e]] -= vl[e] * xt;
  };
  // The scan skips all-zero blocks with one test.  A block is tested before
  // any of its entries is processed and updates only go forward in the scan
  // direction, so a zero block stays zero until the scan has passed it.
  if (ascending) {
    int t = 0;
    for (; t + kBlock <= k; t += kBlock) {
      if (zeroBlock(xv + t)) continue;
      for (int b = 0; b < kBlock; ++b) process(t + b);
    }
    for (; t < k; ++t) process(t);
  } else {
    int t = k;
    for (; t - kBlock >= 0; t -= kBlock) {
      if (zeroBlock(xv + t - kBlock)) continue;
      for (int b = 1; b <= kBlock; ++b) process(t - b);
    }
    while (t > 0) process(--t);
  }
  x.adoptIndex(n);
  return edges;
}

void growSolveScratch(MinorWorkspace& ws, int k) {
  ws.visited.setup(k);
  ws.stackNode.resize(size_t(k));
  ws.stackPos.resize(size_t(k));
  ws.reach.resize(size_t(k));
}

// Reach of the support of x in the graph of v (edge t -> index of line t),
// in postorder.  Returns -1 if the edge budget is exceeded; edges receives
// the visited edges either way.
inline int computeReach(const TriangleView& v, const IndexedVector& x, int64_t budget, MinorWorkspace& ws,
                        int64_t& edgesOut) {
  // The scratch arrays always grow together (growSolveScratch).
  if (ws.visited.dim() < x.dim()) growSolveScratch(ws, x.dim());
  ws.visited.reset();
  const int32_t* const st = v.start.data();
  const int32_t* const ix = v.index.data();
  int32_t* const node = ws.stackNode.data();
  int32_t* const pos = ws.stackPos.data();
  int32_t* const out = ws.reach.data();
  int n = 0;
  int64_t edges = 0;
  const int32_t* const rhs = x.index();
  for (int a = 0, na = x.count(); a < na; ++a) {
    const int s = rhs[a];
    if (ws.visited.marked(s)) continue;
    ws.visited.mark(s);
    int top = 0;
    node[0] = s;
    pos[0] = st[s];
    while (top >= 0) {
      const int t = node[top];
      int32_t p = pos[top];
      const int32_t end = st[t + 1];
      bool pushed = false;
      while (p < end) {
        const int nx = ix[p++];
        ++edges;
        if (!ws.visited.marked(nx)) {
          ws.visited.mark(nx);
          // Leaves (empty lines; most nodes of singleton-heavy factors) go
          // to the postorder at once, without a stack round trip.
          if (st[nx] == st[nx + 1]) {
            out[n++] = nx;
            continue;
          }
          pos[top] = p;
          ++top;
          node[top] = nx;
          pos[top] = st[nx];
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

void triangleSolve(const TriangleView& v, const double* invDiag, bool ascending, IndexedVector& x, PathState& ps,
                   const Tolerances& tol, SolvePath mode, MinorWorkspace& ws) {
  const int k = x.dim();
  if (k == 0) return;
  double* const xv = x.values();
  const int64_t nnz = v.nnz();
  if (nnz == 0) {
    // Diagonal-only pass (e.g. an all-singleton L): no graph, no predictor.
    if (invDiag) {
      if (x.indexed()) {
        const int32_t* const idx = x.index();
        for (int a = 0, na = x.count(); a < na; ++a) xv[idx[a]] *= invDiag[idx[a]];
      } else {
        for (int t = 0; t < k; ++t)
          if (xv[t] != 0) xv[t] *= invDiag[t];
      }
    }
    return;
  }
  const int32_t* const st = v.start.data();
  const int32_t* const ix = v.index.data();
  const double* const vl = v.value.data();
  bool useHyper;
  if (mode == SolvePath::kHyper) {
    useHyper = x.indexed();
  } else if (mode == SolvePath::kDense) {
    useHyper = false;
  } else if (!x.indexed()) {
    useHyper = false;
  } else {
    // Single decision: predicted hyper cost (at least what the rhs itself
    // implies with average line length) vs the dense scan.
    // Scaled by k to stay free of divisions (this runs on every pass).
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
    useHyper = ps.hyper;
  }
  if (useHyper) {
    // Lean case: every rhs line is empty, so the reach is the support.
    {
      const int32_t* const idx = x.index();
      const int na = x.count();
      int a = 0;
      while (a < na && st[idx[a]] == st[idx[a] + 1]) ++a;
      if (a == na) {
        if (invDiag)
          for (int b = 0; b < na; ++b) xv[idx[b]] *= invDiag[idx[b]];
        ++ps.hyperSolves;
        return;
      }
    }
    // Abort when the search alone would cost kLeaveRatio dense scans; a
    // misprediction then costs at most about twice the dense path.
    const int64_t budget = mode == SolvePath::kHyper ? INT64_MAX : int64_t(kLeaveRatio * double(k) / kEdgeCost) + 16;
    int64_t edges = 0;
    const int n = computeReach(v, x, budget, ws, edges);
    if (n < 0) {
      // An ordinary observation (at least budget edges): a single large
      // solve in a stream of small ones must not pin the class to dense.
      ++ps.dfsAborts;
      updatePredictor(ps, tol.predictorAlpha, edges, x.count(), k);
    } else {
      const int32_t* const list = ws.reach.data();
      const double drop = tol.drop;
      // x[t] is final when t is processed (reverse postorder), so the result
      // index is recorded on the fly, straight into x's index array (the
      // rhs support it held was consumed by the search).
      int32_t* const out = x.index();
      int m = 0;
      for (int a = n - 1; a >= 0; --a) {
        const int t = list[a];
        double xt = xv[t];
        if (std::fabs(xt) < drop) {
          // Round-off residue of a cancellation: dropping it here keeps it
          // from spreading through the remaining lines.
          xv[t] = 0;
          continue;
        }
        if (invDiag) xv[t] = xt = xt * invDiag[t];
        out[m++] = t;
        for (int32_t e = st[t], end = st[t + 1]; e < end; ++e) xv[ix[e]] -= vl[e] * xt;
      }
      x.adoptIndex(m);
      ++ps.hyperSolves;
      if (double(edges) + double(n) >= kTinyWork) updatePredictor(ps, tol.predictorAlpha, edges, n, k);
      return;
    }
  }
  const int64_t edges = denseLoop(v, invDiag, ascending, tol.drop, x);
  ++ps.denseSolves;
  if (mode == SolvePath::kAuto) updatePredictor(ps, tol.predictorAlpha, edges, x.count(), k);
}

}  // namespace

void MinorFactor::solveLower(IndexedVector& x, PathState& st, const Tolerances& tol, SolvePath mode,
                             MinorWorkspace& ws) const {
  triangleSolve(lCol_, nullptr, true, x, st, tol, mode, ws);
}
void MinorFactor::solveUpper(IndexedVector& x, PathState& st, const Tolerances& tol, SolvePath mode,
                             MinorWorkspace& ws) const {
  triangleSolve(uCol_, invDiag_.data(), false, x, st, tol, mode, ws);
}
void MinorFactor::solveUpperT(IndexedVector& x, PathState& st, const Tolerances& tol, SolvePath mode,
                              MinorWorkspace& ws) const {
  triangleSolve(uRow_, invDiag_.data(), true, x, st, tol, mode, ws);
}
void MinorFactor::solveTransposedBlock(double* X, int tStart) const {
  constexpr int NB = kSeedBlock;
  const int k = rank_;
  {
    const int32_t* const st = uRow_.start.data();
    const int32_t* const ix = uRow_.index.data();
    const double* const vl = uRow_.value.data();
    const double* const inv = invDiag_.data();
    for (int t = std::max(0, tStart); t < k; ++t) {
      double* const xt = X + size_t(t) * NB;
      double any = 0;
      for (int b = 0; b < NB; ++b) {
        xt[b] *= inv[t];
        any += std::fabs(xt[b]);
      }
      if (any == 0) continue;
      for (int32_t e = st[t], end = st[t + 1]; e < end; ++e) {
        double* const xi = X + size_t(ix[e]) * NB;
        const double a = vl[e];
        for (int b = 0; b < NB; ++b) xi[b] -= a * xt[b];
      }
    }
  }
  {
    const int32_t* const st = lRow_.start.data();
    const int32_t* const ix = lRow_.index.data();
    const double* const vl = lRow_.value.data();
    for (int t = k - 1; t >= 0; --t) {
      const double* const xt = X + size_t(t) * NB;
      double any = 0;
      for (int b = 0; b < NB; ++b) any += std::fabs(xt[b]);
      if (any == 0) continue;
      for (int32_t e = st[t], end = st[t + 1]; e < end; ++e) {
        double* const xi = X + size_t(ix[e]) * NB;
        const double a = vl[e];
        for (int b = 0; b < NB; ++b) xi[b] -= a * xt[b];
      }
    }
  }
}

void MinorFactor::solveLowerT(IndexedVector& x, PathState& st, const Tolerances& tol, SolvePath mode,
                              MinorWorkspace& ws) const {
  triangleSolve(lRow_, nullptr, false, x, st, tol, mode, ws);
}

}}  // namespace beers::lp
