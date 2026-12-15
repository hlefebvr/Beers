// Private to BeersLpRoutes: the edit bookkeeping both engine lanes
// share -- the node route (cols, rows) and the cleanup lane (cols, rows,
// costs) -- and the engine implementation's own engine (BeersSimplex:
// cols, rows, costs) uses.  MIT License.
#ifndef LP_IFACE_BEERS_LP_EDIT_LOG_H_
#define LP_IFACE_BEERS_LP_EDIT_LOG_H_

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"

namespace beers { namespace lp {
struct Edits;
}}

// Width of the routes' counters indexed by LpStatus.
constexpr int kLpStatusCount = int(LpStatus::kError) + 1;

// The indices edited since the last solve, per kind, each once (a mark per
// index).  Overflow: once the entries of all kinds exceed a quarter of
// total (n + m), the set stops recording and the next solve takes a full
// diff instead.
class DirtySet {
 public:
  static const int kMaxKinds = 3;
  explicit DirtySet(int kinds) : kinds_(kinds) {}

  // Records the indices of `set` in [0, dim) not yet recorded.
  void note(int kind, LpIndex num, const LpIndex* set, LpIndex dim,
            size_t total) {
    if (overflow_ || !set) return;
    std::vector<uint8_t>& mark = mark_[kind];
    if (mark.size() != size_t(dim)) mark.assign(size_t(dim), 0);
    for (LpIndex a = 0; a < num; ++a) {
      const LpIndex i = set[a];
      if (i < 0 || i >= dim || mark[size_t(i)]) continue;
      mark[size_t(i)] = 1;
      list_[kind].push_back(i);
    }
    if (4 * entries() > total) overflow_ = true;
  }
  // [from, to]: an overflow at once when the range alone exceeds the share.
  void noteRange(int kind, LpIndex from, LpIndex to, LpIndex dim,
                 size_t total) {
    if (overflow_) return;
    if (4 * size_t(std::max<LpIndex>(0, to - from + 1)) > total) {
      overflow_ = true;
      return;
    }
    for (LpIndex i = std::max<LpIndex>(from, 0); i <= to; ++i)
      note(kind, 1, &i, dim, total);
  }
  void clear() {
    for (int k = 0; k < kinds_; ++k) {
      for (LpIndex i : list_[k])
        if (size_t(i) < mark_[k].size()) mark_[k][size_t(i)] = 0;
      list_[k].clear();
    }
    overflow_ = false;
  }
  bool overflow() const { return overflow_; }
  const std::vector<LpIndex>& list(int kind) const { return list_[kind]; }
  // Row deletion: the rows' indices shift.  newIndex[i] is row i's new
  // index (-1: deleted); the marks are rebuilt for numRows rows.
  void remap(int kind, const std::vector<LpIndex>& newIndex, LpIndex dim) {
    std::vector<LpIndex>& dirty = list_[kind];
    std::vector<uint8_t>& mark = mark_[kind];
    for (LpIndex i : dirty)
      if (size_t(i) < mark.size()) mark[size_t(i)] = 0;
    size_t k = 0;
    for (LpIndex i : dirty)
      if (size_t(i) < newIndex.size() && newIndex[size_t(i)] >= 0)
        dirty[k++] = newIndex[size_t(i)];
    dirty.resize(k);
    mark.assign(size_t(dim), 0);
    for (LpIndex i : dirty) mark[size_t(i)] = 1;
  }

 private:
  size_t entries() const {
    size_t e = 0;
    for (int k = 0; k < kinds_; ++k) e += list_[k].size();
    return e;
  }
  int kinds_;
  bool overflow_ = false;
  std::vector<LpIndex> list_[kMaxKinds];
  std::vector<uint8_t> mark_[kMaxKinds];
};

// Wall calibration of an engine tick (2026-11-15 tick rescale report):
// the engine's work units match the native solver's ticks per iteration
// (0.5-1.2x), but the engine runs those iterations 1.3-2.1x faster, so the
// clamped node-route charge ran 1.03-2.41x native's ticks per wall second on
// the lambda-probe cells (seed 0, same binary engine on / off; median 1.70,
// geomean 1.58; OR / general30 1.55-1.80, sento1 1.18, pb6 1.05,
// interKP-500-100-4-1 1.03, lseu-0.9 2.41).  Every charge is multiplied by
// 1 / 1.70, so one engine tick costs about the wall of one native tick on
// the median tree (OR / general30 0.95-1.06x after the scale).  The
// residual spread is the native clock's own: no deterministic engine
// counter predicts native's per-tree rate (best leave-one-out 6.1x over 28
// cells), hence one constant.  The node route applies it; the cleanup lane
// (BeersLpCleanupLane) does not: its unscaled charge already runs 0.72-1.01x
// native's ticks per wall second on the lane's OR30x100 / sento1 / OR30x250
// / nursesched trees and 1.27-1.70x on cmflsp50 / air05-0.5 / co-100
// (geomean 1.03 over 10 cells, 2026-11-15 lane census), because its work
// units cover only 0.26-0.52 of native's ticks per iteration on the small
// cleanup LPs, cancelling its 2.8-3.4x per-iteration speed.
constexpr double kBeersLpTickScale = 0.59;

// The engine edits of the entries the log lists, appended in its order:
// the bounds of the columns (kind 0) and rows (kind 1), read from the
// edits' own bound arrays (colLower .. rowUpper, set by the caller), and
// with with_costs the costs of the columns of kind 2, read from col_cost.
void editsFromLog(const DirtySet& dirty, bool with_costs,
                  const double* col_cost, beers::lp::Edits& edits);

// An engine's iteration solve work (BasisFactor::iterationWork, cumulative
// per workspace) charged since the last charge; a smaller figure than the
// last one is a new workspace.
struct WorkMeter {
  double seen = 0;
  double charge(double work) {
    if (work < seen) seen = 0;
    const double ticks = work - seen;
    seen = work;
    return ticks;
  }
};

#endif
