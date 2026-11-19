// Forrest-Tomlin update of the structural minor, append-only and
// truncatable (pin_engine_design.md, section 5).
// Available under the MIT License; see LICENSE.
//
// The base factor M0 = L U (MinorFactor, pivot space 0..k0-1) is never
// modified.  Slot j (1..t) of an epoch appends pivot id n_j = k0 + j - 1:
//  - a spike column: entries (c, s_c) of s = (R_{j-1} ... R_1) L^{-1} a for
//    the alive pivots c other than the dead one (U entries U[c, n_j]), each
//    also linked into row c's list (pool link + column id), so U^T passes
//    and later eliminations see it;
//  - a row eta R_j = {(c, mult_c)}: the elimination of the old row of the
//    dead pivot p_j against the alive rows (S -> S, or S/L leaves with a
//    logical of a minor row entering), or of the new row A[i, S_t] of a
//    bordered row i (logical of an R2 row leaves; the minor gains row i and
//    pivot n_j, no pivot dies);
//  - delta_j, the diagonal of n_j (its row holds nothing else).
// Pivot ids are keys of the triangular order: base ids, then appended ids
// in slot order, so "right of p" is id > p and dense loops run base ids
// then appended ids.
//
// FTRAN (minor part): z = L^{-1} b[R1_0] (base, unchanged), forward():
// z[n_j] = (bordered ? b_i : z[p_j]) - R_j . z, z[p_j] = 0; solveU() over
// the alive pivots in descending id (base column lines plus spike columns;
// dead pivots are zeroed when visited).  BTRAN: solveUT() in ascending id
// (base row lines plus row lists), backward(): z[c] -= mult_c z[n_j],
// bordered ? y_i += z[n_j] : z[p_j] += z[n_j]; then L^T (base).
//
// Truncation: all state is appended in slot order and every slot records
// what it changed (dead pivot, position's previous pivot, leaving
// variable), so truncate(t') walks the dropped slots back (O(dropped
// entries): kills revived, row-list heads popped) and the solves after it
// are those at count t'.  No base line is ever edited and no undo log of
// values is kept.
#ifndef LP_IFACE_PIN_MINOR_UPDATE_H_
#define LP_IFACE_PIN_MINOR_UPDATE_H_

#include <cstdint>
#include <vector>

#include "beers/lp/IndexedVector.h"
#include "beers/lp/MinorFactor.h"
#include "beers/lp/Tolerances.h"

namespace beers { namespace lp {

// Solve scratch of the union-graph DFS (workspace, not epoch state).
struct FtScratch {
  StampSet visited;
  std::vector<int32_t> stackNode, stackPos, stackLink, reach;
  void grow(int dim);
};

enum class FtAppend : int { kOk = 0, kAccuracy, kSmallPivot };

class MinorUpdate {
 public:
  // New epoch over minor (full rank, k0 = minor.rank()); pivotOfPos (m)
  // maps positions to base pivots (-1: logical position).  numCol sizes
  // the structural overlay.
  void reset(const MinorFactor& minor, const int32_t* pivotOfPos, int numRow, int numCol);
  // Leaves FT mode (the epoch is rebuilt in another representation).
  void deactivate();
  bool active() const { return minor_ != nullptr; }
  int count() const { return t_; }
  int baseDim() const { return k0_; }
  int dim() const { return k0_ + t_; }
  bool alive(int id) const { return alive_[size_t(id)] != 0; }
  // Current pivot of a position (-1: an R2 logical sits there).
  int pivotOfPosition(int r) const { return pivOfPos_[size_t(r)]; }
  // Current pivot of structural var given the epoch's base map (-1: not
  // basic).
  int pivotOfVariable(int var, const int32_t* basePivotOfVar) const {
    const int32_t o = ovl_[size_t(var)];
    if (o >= 0) return o;
    const int32_t b = basePivotOfVar[var];
    return b >= 0 && alive_[size_t(b)] ? b : -1;
  }
  // Variable of an appended pivot id (>= k0).
  int32_t enteringOfPivot(int id) const { return slotEnter_[size_t(id - k0_ + 1)]; }
  // Position of an appended pivot id (>= k0).
  int32_t positionOfPivot(int id) const { return slotPos_[size_t(id - k0_ + 1)]; }
  int32_t leavingOfSlot(int j) const { return slotLeave_[size_t(j)]; }
  const int32_t* pivotOfPositionData() const { return pivOfPos_.data(); }
  double diagonal(int id) const { return id < k0_ ? minor_->diag()[size_t(id)] : slotDelta_[size_t(id - k0_ + 1)]; }
  int borderedRows() const { return borders_[size_t(t_)]; }

  // FTRAN step 2: z (dim() entries, base part = L^{-1} b[R1_0]) through the
  // row etas; b is the right-hand side by row (bordered rows).  Returns
  // the row-eta entries touched.
  int64_t forward(IndexedVector& z, const double* b) const;
  // FTRAN U pass over the alive pivots (descending id).  Returns work.
  // With posOut, the dense pass (not the hyper-sparse one) also
  // stores every listed result at its basis position (posOfBase[id] for
  // base ids, the slot position for appended ids; posOut must be zero
  // there) and sets *posWritten.
  int64_t solveU(IndexedVector& z, PathState& ps, const Tolerances& tol, SolvePath mode, FtScratch& ws,
                 double* posOut = nullptr, const int32_t* posOfBase = nullptr, bool* posWritten = nullptr) const;
  // BTRAN U^T pass over the alive pivots (ascending id).  Returns work.
  int64_t solveUT(IndexedVector& z, PathState& ps, const Tolerances& tol, SolvePath mode, FtScratch& ws) const;
  // BTRAN step 3: row etas backward; bordered rows go to y (by row).
  // Leaves zeros (still listed) at the appended ids.
  int64_t backward(IndexedVector& z, IndexedVector& y) const;

  // Appends the update at position.  deadPivot = pivotOfPosition(position)
  // (or -1: bordering of row borderRow); leaving = the variable leaving
  // there (structural or logical id, numCol + row for logicals); entering =
  // q.  spike = forward() result for the entering column (dim()); eta =
  // solveUT() of u_pp e_{deadPivot} (S -> S; scaled so that the solve's
  // drop acts on the multipliers' own scale) or of the row A[borderRow, S_t] in
  // pivot space (bordering); spikeBorder = a_q[borderRow].  alpha = the
  // simplex pivot B_{t-1}^{-1} a_q at position.  On kOk the slot is stored;
  // otherwise nothing changes.  *delta receives the new diagonal.
  FtAppend append(int position, int deadPivot, int borderRow, int32_t leaving, int32_t entering,
                  const IndexedVector& spike, const IndexedVector& eta, double spikeBorder, double alpha,
                  const Tolerances& tol, double* delta = nullptr);
  void truncate(int t);

  // Per-slot counters (exact under truncation).  Stored entries of the
  // live slots: spike + links + row eta, plus the base line entries of
  // dead base pivots (still scanned and skipped).
  int64_t storedS() const { return stored_[size_t(t_)] + dead_[size_t(t_)]; }
  int64_t prefixP() const { return prefixP_[size_t(t_)]; }
  int64_t appendedEntries() const { return stored_[size_t(t_)]; }
  int64_t deadEntries() const { return dead_[size_t(t_)]; }
  double multMax() const { return multMax_[size_t(t_)]; }
  // Running product of |delta_j| / |u_old,j| (det(M_t) / det(M_0) up to sign).
  double detRatio() const { return detRatio_[size_t(t_)]; }
  int64_t spikeEntries() const { return int64_t(spStart_[size_t(t_)]); }
  int64_t rowEtaEntries() const { return int64_t(reStart_[size_t(t_)]); }
  // Entries of the union view (base U + appended spikes), for the path
  // predictor.
  int64_t unionNnz() const;

  // Heap bytes held.
  size_t bytes() const {
    return heapBytes(alive_) + heapBytes(deadBase_) + heapBytes(rowHead_) + heapBytes(pivOfPos_) + heapBytes(ovl_) +
           heapBytes(slotPos_) + heapBytes(slotDead_) + heapBytes(slotRow_) + heapBytes(slotLeave_) +
           heapBytes(slotEnter_) + heapBytes(slotDelta_) + heapBytes(slotInvDelta_) + heapBytes(spStart_) +
           heapBytes(reStart_) + heapBytes(borders_) + heapBytes(stored_) + heapBytes(dead_) + heapBytes(prefixP_) +
           heapBytes(multMax_) + heapBytes(detRatio_) + heapBytes(spIdx_) + heapBytes(spNext_) + heapBytes(spCol_) +
           heapBytes(spVal_) + heapBytes(reIdx_) + heapBytes(reVal_);
  }

 private:
  void growSlots(int j);
  void growIds(int dim);
  int reachU(const IndexedVector& x, int64_t budget, FtScratch& ws, int64_t& edges) const;
  int reachUT(const IndexedVector& x, int64_t budget, FtScratch& ws, int64_t& edges) const;

  const MinorFactor* minor_ = nullptr;
  int k0_ = 0;
  int t_ = 0;
  int numCol_ = 0;
  // Per id (k0 + capacity).
  std::vector<uint8_t> alive_;
  std::vector<int32_t> deadBase_;  // dead base ids, ascending
  std::vector<int32_t> rowHead_;   // row list head (spike entry) or -1
  // Per position (m) and structural overlay (n).
  std::vector<int32_t> pivOfPos_;
  std::vector<int32_t> ovl_;
  // Per slot j (index 0: sentinel).
  std::vector<int32_t> slotPos_, slotDead_, slotRow_, slotLeave_, slotEnter_;
  std::vector<double> slotDelta_, slotInvDelta_;
  std::vector<int32_t> spStart_, reStart_, borders_;
  std::vector<int64_t> stored_, dead_, prefixP_;
  std::vector<double> multMax_, detRatio_;
  // Spike pool: row id, value, next entry of the same row, column id.
  std::vector<int32_t> spIdx_, spNext_, spCol_;
  DoubleArray spVal_;
  // Row-eta pool.
  std::vector<int32_t> reIdx_;
  DoubleArray reVal_;
};

}}  // namespace beers::lp

#endif
