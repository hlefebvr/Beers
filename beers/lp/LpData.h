// Immutable LP data of Beers LP: CSC and CSR of A, costs, bounds, norms.
// Available under the MIT License; see LICENSE.
//
// Spec sections 2 and 7.  Form: min c^T x + offset s.t. A x - s = 0,
// rowLower <= s <= rowUpper, colLower <= x <= colUpper; s is the row
// activity and the logical column of row i is -e_i.  A maximize model is
// loaded with c and the offset negated (maximize() remembers it; the
// solver negates what it exports, see DualSimplex.h).  Bounds with |v| >= kLpInfiniteBound become +-inf.
// Explicit zeros are dropped and duplicate (row, column) entries are summed
// at load (simplest well-defined choice; the neutral LpModel allows both).
// Index and value arrays are separate (SoA); double arrays are 64-byte
// aligned.  The cross maps cscToCsr / csrToCsc serve EligibleRows (6.1).
//
// The load declines (returns false) when nnz(A) >= 2^31 - 1, a coefficient
// or cost is not finite, a bound is NaN or an index is out of range.
//
// Scaling (mandatory by default): A' = R A C with R_i, C_j
// powers of two from geometric equilibration (rows then columns per pass;
// 2 passes minimum, 4 maximum, stopping early when the worst row max/min
// ratio improves by less than 10%; exponents clamped to [-30, 30]).  Every
// array of this class holds SCALED data only: a'_ij = a_ij R_i C_j,
// c'_j = C_j c_j, l'_j = l_j / C_j, u'_j = u_j / C_j, row bounds times R_i.
// Scaling by powers of two is exact, so originals are recovered bitwise by
// dividing by the scales (originalValue()).  Internal variables: x'_j =
// x_j / C_j, s'_i = R_i s_i; logical columns stay -e_i, so y = R y' and
// d_j = d'_j / C_j.  positionScale(v) = C_j for structural v = j and
// 1 / R_i for the logical v = n + i: B' = R B diag(positionScale(head)).
// The log2 of |a| used by the equilibration comes from frexp (exact
// exponent plus mantissa), so the scales are deterministic.
#ifndef BEERS_LP_LP_DATA_H_
#define BEERS_LP_LP_DATA_H_

#include <atomic>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"
#include "beers/lp/IndexedVector.h"

namespace beers { namespace lp {

// Immutable table of one LP version (the data of LpData).  Shared by every
// holder of that version: the DualSimplex's live LpData, factor epochs built
// on it and checkpoints taken on it (row events make a NEW table, so old
// epochs and checkpoints keep the rows they were built on).  A second
// DualSimplex loaded from the handle (DualSimplex::load(const LpData&))
// shares the table too, possibly on another thread: holders only read it.
class LpTable {
 public:
  bool load(const LpModel& model, std::string* why, bool scale);
  // Rows of `base` without the rows marked in del (may be null), followed by
  // k appended rows given row-wise in ORIGINAL units (start[k + 1], index,
  // value; zeros dropped, duplicates summed).  Existing scales and scaled
  // values are kept bitwise; an appended row gets the power-of-two scale
  // of one geometric pass over its entries with the existing column scales
  // (the load-time rule applied to that row alone).  Appended rows take the ids firstId,
  // firstId + 1, ...  false (why set) for a non-finite coefficient, a NaN
  // bound or an index out of range.
  bool rebuild(const LpTable& base, const uint8_t* del, int k, const double* lower, const double* upper,
               const LpIndex* start, const LpIndex* index, const double* value, uint64_t firstId, std::string* why);
  double originalValue(int32_t e, int col) const;
  // Heap bytes held.
  size_t bytes() const {
    return sizeof(*this) + heapBytes(colStart_) + heapBytes(rowIndex_) + heapBytes(colValue_) + heapBytes(rowStart_) +
           heapBytes(colIndex_) + heapBytes(rowValue_) + heapBytes(cscToCsr_) + heapBytes(csrToCsc_) +
           heapBytes(cost_) + heapBytes(colLower_) + heapBytes(colUpper_) + heapBytes(rowLower_) +
           heapBytes(rowUpper_) + heapBytes(colNorm2_) + heapBytes(rowExp_) + heapBytes(colExp_) +
           heapBytes(rowScale_) + heapBytes(colScale_) + heapBytes(rowId_);
  }

  int n_ = 0;
  int m_ = 0;
  bool maximize_ = false;
  double offset_ = 0;
  std::vector<int32_t> colStart_, rowIndex_;
  bool rowSortedColumns_ = true;
  DoubleArray colValue_;
  std::vector<int32_t> rowStart_, colIndex_;
  DoubleArray rowValue_;
  std::vector<int32_t> cscToCsr_, csrToCsc_;
  DoubleArray cost_, colLower_, colUpper_, rowLower_, rowUpper_, colNorm2_;
  double maxAbs_ = 0;
  double minAbs_ = 0;
  std::vector<int32_t> rowExp_, colExp_;
  std::vector<double> rowScale_, colScale_;
  int scalePasses_ = 0;
  // Stable row ids (ascending in row order: rows are only appended at
  // the end, deletions keep the order) and the process-unique version.
  std::vector<uint64_t> rowId_;
  uint64_t version_ = 0;
  // MemoryTally's mark.  Atomic: workspaces on different threads may share
  // the table, and each tallies on its own thread.
  mutable std::atomic<uint64_t> tallyMark_{0};

 private:
  void computeScaling(bool scale);
  void buildCsr();
};

// Handle of an immutable LpTable (cheap to copy: copies share the table).
// load() and the row events (appendRows / deleteRows) install a new table;
// copies made before keep the old one.
class LpData {
 public:
  LpData();
  // scale = false keeps R = C = I (tests and A/B only).
  bool load(const LpModel& model, std::string* why = nullptr, bool scale = true);

  int numCol() const { return t_->n_; }
  int numRow() const { return t_->m_; }
  int64_t numNz() const { return int64_t(t_->rowIndex_.size()); }
  bool maximize() const { return t_->maximize_; }
  double offset() const { return t_->offset_; }

  // CSC: column j holds rowIndex/colValue [colStart[j], colStart[j+1]).
  const int32_t* colStart() const { return t_->colStart_.data(); }
  const int32_t* rowIndex() const { return t_->rowIndex_.data(); }
  const double* colValue() const { return t_->colValue_.data(); }
  // Every column lists its rows in ascending order (a row-wise pass in
  // ascending rows then sums each column in the CSC order).
  bool rowSortedColumns() const { return t_->rowSortedColumns_; }
  // CSR: row i holds colIndex/rowValue [rowStart[i], rowStart[i+1]).
  const int32_t* rowStart() const { return t_->rowStart_.data(); }
  const int32_t* colIndex() const { return t_->colIndex_.data(); }
  const double* rowValue() const { return t_->rowValue_.data(); }
  // Entry e of the CSC sits at cscToCsr[e] in the CSR, and back.
  const int32_t* cscToCsr() const { return t_->cscToCsr_.data(); }
  const int32_t* csrToCsc() const { return t_->csrToCsc_.data(); }

  // Cost in minimize convention.
  const double* cost() const { return t_->cost_.data(); }
  const double* colLower() const { return t_->colLower_.data(); }
  const double* colUpper() const { return t_->colUpper_.data(); }
  const double* rowLower() const { return t_->rowLower_.data(); }
  const double* rowUpper() const { return t_->rowUpper_.data(); }
  // ||a_j||^2 for structurals (logicals have norm 1).
  const double* colNorm2() const { return t_->colNorm2_.data(); }

  // Of the scaled matrix.
  double maxAbsValue() const { return t_->maxAbs_; }
  double minAbsValue() const { return t_->minAbs_; }

  // Scale factors (powers of two) and their exponents.
  double rowScale(int i) const { return t_->rowScale_[size_t(i)]; }
  double colScale(int j) const { return t_->colScale_[size_t(j)]; }
  int rowScaleExp(int i) const { return t_->rowExp_[size_t(i)]; }
  // C_j for a structural, 1 / R_i for the logical n + i.
  double positionScale(int var) const {
    return var < t_->n_ ? t_->colScale_[size_t(var)] : 1.0 / t_->rowScale_[size_t(var - t_->n_)];
  }
  // Original coefficient of CSC entry e (exact).
  double originalValue(int32_t e, int col) const { return t_->originalValue(e, col); }
  int scalePasses() const { return t_->scalePasses_; }

  // ---- Row events ----
  // Process-unique version of the table (changes at load and row events).
  uint64_t version() const { return t_->version_; }
  // Stable id of row i (ascending in i).
  const uint64_t* rowIds() const { return t_->rowId_.data(); }
  // Same row set (ids) as other (true for the same table).
  bool sameRows(const LpData& other) const;
  // Appends k rows (original units, row-wise; see LpTable::rebuild) with
  // fresh ids.  false: nothing changed.
  bool appendRows(int k, const double* lower, const double* upper, const LpIndex* start, const LpIndex* index,
                  const double* value, std::string* why = nullptr);
  // Deletes the rows i with del[i] != 0 (order of the rest kept).
  void deleteRows(const uint8_t* del);
  // Monotone process-wide row-id source (load and appends draw from it).
  static uint64_t drawRowIds(uint64_t count);
  // Memory accounting: identity and bytes of the shared table.
  const void* tableId() const { return t_.get(); }
  size_t tableBytes() const { return t_ ? t_->bytes() : 0; }
  // The tally mark of the shared table, mutable through a const table.  A
  // table shared across workspaces is counted by each workspace's tally
  // (once per tally, unless another thread's tally marked it in between,
  // which counts it again: the figure errs on the high side).
  std::atomic<uint64_t>& tallyMark() const { return t_->tallyMark_; }

 private:
  std::shared_ptr<const LpTable> t_;
};

// Partitioned row-wise copy of the structural columns.  The
// eligible entries of row i are [rowStart[i], eligEnd[i]); setEligible
// moves a column's entries across the boundary in O(nnz(a_j)).  Logical
// columns are priced separately and are not stored here.
class EligibleRows {
 public:
  // eligible[j] != 0 marks structural j eligible (nullptr: all eligible).
  void build(const LpData& lp, const uint8_t* eligible);
  void setEligible(int j, bool on);
  bool isEligible(int j) const { return eligible_[j] != 0; }

  const int32_t* rowStart() const { return rowStart_.data(); }
  const int32_t* eligEnd() const { return eligEnd_.data(); }
  const int32_t* colOf() const { return colOf_.data(); }
  const double* value() const { return val_.data(); }
  // Consistency check of the partition and cross pointers (tests).
  bool check(const LpData& lp) const;

 private:
  const LpData* lp_ = nullptr;
  std::vector<int32_t> rowStart_, eligEnd_, colOf_;
  DoubleArray val_;
  std::vector<int32_t> cscToRow_, rowToCsc_;
  std::vector<uint8_t> eligible_;
  std::vector<int32_t> front_, back_;  // build scratch (fill pointers per row)
};

}}  // namespace beers::lp

#endif
