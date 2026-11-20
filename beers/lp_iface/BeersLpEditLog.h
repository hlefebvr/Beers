// Private to BeersLpBackend: the edit bookkeeping both engine lanes
// share -- the node route (cols, rows) and the cleanup lane (cols, rows,
// costs).  MIT License.
#ifndef LP_IFACE_BEERS_LP_EDIT_LOG_H_
#define LP_IFACE_BEERS_LP_EDIT_LOG_H_

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"

// Width of the composite's counters indexed by LpStatus.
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

// The node route's cap on the raw charge (2026-11-15 tick-clock follow-up
// report): at most kBeersLpTickCap x (iterations + 1) x
// the backend's native ticks per iteration (its seed and fallback solves),
// once kBeersLpTickCapMinIterations native iterations were sampled; applied
// before kBeersLpTickScale.  It arms only on large-LP trees (seed-0 census, 28
// cells: nursesched-medium, co-100, supportcase6, h80x6320d; never on the
// lambda-probe's OR / sento / pb6 / general30 / lseu / interKP trees, which
// sample under 2000 native iterations).  There it clips 65-82 % of the raw
// charge on co-100 / supportcase6, whose unclamped charge runs 1.85x /
// 3.39x native's ticks per wall second (0.64x / 0.61x capped), so the cap
// stays.  The former floor (0.7 x the same unit, M8b: the work counter
// under-charged native's ticks per iteration 2-3x) is gone: a native-tick
// parity per iteration is no wall measure once the engine runs those
// iterations faster.  On h80x6320d it bound on 99 % of the charges,
// doubled them and held the clock at 2.29x native's ticks per wall second
// (1.14x without it); on nursesched-medium it added 13 % (0.56x -> 0.49x
// without it).  Panel without the floor (20 cells x seeds 0-4, node caps):
// B&B geomean 0.999, trees identical everywhere but h80x6320d (lambda-probe
// pins 89 -> 47 per run, B&B 0.989; at 300 s nodes +0.3-1.5 % and gap
// 0.625 -> 0.622 % on every seed).
constexpr double kBeersLpTickCap = 1.5;
constexpr double kBeersLpTickCapMinIterations = 2000;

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
