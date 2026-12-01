// Sparse LU of the structural basis minor A11 and its triangular solves.
// Available under the MIT License; see LICENSE.
//
// See beers_lp_design.md, sections 3-4.  P A11 Q = L (D + U) with L unit
// lower, D = diag, U strict upper, all in pivot space t = 0..rank-1.
//
// Build: phase A eliminates column and row singletons from two queues (no
// arithmetic, no fill); phase B is Markowitz with threshold u over count
// buckets with a search limit; when the active block is denser than
// denseSwitch (and has >= denseMinSize columns) the remainder is copied to a
// column-major array and finished by partial pivoting (columns by ascending
// count, row interchange by max |a|).  No LAPACK.
//
// Implementation choices:
//  - The Markowitz search limit applies only once a candidate exists; while
//    none exists the search continues to higher counts (otherwise a few
//    numerically empty columns could end the factorization early).
//  - A column whose largest active entry is below absPivotTol (or that has
//    no active entries) is declared dependent at once and removed; a row
//    left without entries is declared dependent.  absPivotTol is
//    absPivotRelative * max(1, max|A11|) for every column, or, in a build
//    with column floors, absPivotRelative * max(1, max|a_c|) of column c's
//    own input entries: a column whose entries are all small next to the
//    largest entry of the minor (a badly scaled column, the power-of-two
//    scaling cannot balance every row and column) keeps a pivot far above
//    its own rounding instead of being declared dependent.  Dependent
//    rows/columns are reported in dependentRows()/dependentCols() (equal
//    sizes); entries that point at them are dropped from L/U, so the factor
//    covers the rank x rank nonsingular part.  BasisFactor repairs the basis and rebuilds.
//  - Fill entries with |value| < drop are not created; updated entries that
//    fall below drop are removed from both files.
//  - Dense tail emission drops |l|, |u| < drop like the sparse phase.
//  - Phase A uses lazy deletion: only the active counts change, entries of
//    pivoted lines stay in the files (skipped by state) and are purged by
//    one O(nnz) compaction before phase B.  During phase A the row file also
//    carries values (no arithmetic happens there, so they equal the column
//    file's), which gives U rows of column singletons without a column
//    search; from phase B on the row file is pattern only, as specified.
//  - The DFS abort budget is the edge count at which the search alone would
//    cost 1.2 dense scans (work model in MinorFactor.cpp); the dense loop
//    costs O(k) plus flops.  Tolerances::hyperRhsDensity, hyperEnter,
//    hyperLeave and dfsAbortFraction are not read (kept for API
//    stability); predictorAlpha weights the work predictor.
//  - Both solve paths treat |x_t| < drop as zero (and store 0): round-off
//    residue of a cancellation would otherwise spread through every later
//    line.
//  - Solves multiply by stored reciprocal pivots (a divide on the
//    dependency chain of every nonzero line costs ~13 cycles).
//  - The dense loop records the result index on the fly (x[t] is final
//    when t is visited), so no separate index rebuild is needed, and skips
//    all-zero blocks of 16 entries with one test.
//
// Solves operate on an IndexedVector x of dim rank in pivot space, in push
// form: solveLower / solveUpper (FTRAN) and solveUpperT / solveLowerT
// (BTRAN).  Per pass the path is chosen by PathState from a work model
// (MinorFactor.cpp): exponentially weighted edges and reached nodes per
// solve, at least what the rhs count times the view's average line length
// implies, priced against the k-step dense scan, with hysteresis (density
// alone mispredicts on long lines).  The hyper-sparse path computes the
// reach of the support by iterative DFS (explicit stack, StampSet) and
// processes it in reverse postorder; it aborts to the dense loop once the
// search alone would cost more than the dense scan.  Diagonal-only views
// and rhs whose lines are all empty skip the search entirely.  The dense
// loop scans all t and records the index on the fly.
#ifndef BEERS_LP_MINOR_FACTOR_H_
#define BEERS_LP_MINOR_FACTOR_H_

#include <cstdint>
#include <vector>

#include "beers/lp/IndexedVector.h"
#include "beers/lp/Tolerances.h"

namespace beers { namespace lp {

// Path selection: automatic or forced, for tests and benches.
enum class SolvePath { kAuto = 0, kHyper, kDense };

// Per (operation class, triangle pass) work predictor and path statistics.
struct PathState {
  double predicted = 0;  // result density (statistics only)
  double predEdges = 0;  // edges visited per solve (work predictor)
  double predReach = 0;  // reached nodes per solve (work predictor)
  bool hyper = true;
  uint64_t hyperSolves = 0;
  uint64_t denseSolves = 0;
  uint64_t dfsAborts = 0;
};

// One static triangle view, SoA: line t holds index/value[start[t],
// start[t+1]).
struct TriangleView {
  std::vector<int32_t> start;
  std::vector<int32_t> index;
  DoubleArray value;
  int64_t nnz() const { return int64_t(index.size()); }
  size_t bytes() const { return heapBytes(start) + heapBytes(index) + heapBytes(value); }
};

// Build and solve scratch shared by all factors of one BasisFactor (not
// part of an epoch, so old epochs do not keep it alive).
struct MinorWorkspace {
  // Active column file (indices + values) and row file (pattern only).
  std::vector<int32_t> colStart, colLen, colCap, colIdx;
  std::vector<double> colVal;
  int32_t colEnd = 0;
  std::vector<int32_t> rowStart, rowLen, rowCap, rowIdx;
  int32_t rowEnd = 0;
  // Count buckets (doubly linked), bucket of each line (-1: unlinked).
  std::vector<int32_t> colHead, colNext, colPrev, colBucket;
  std::vector<int32_t> rowHead, rowNext, rowPrev, rowBucket;
  std::vector<double> colMax;
  // Per column, the absolute pivot tolerance of a build with column
  // floors (MinorFactor::build).
  std::vector<double> colFloor;
  std::vector<uint8_t> colMaxStale, colState, rowState;
  // Change count of each active column in phase B, and per row singleton
  // the column and change count of its last failed threshold test.
  std::vector<uint32_t> colVersion, rowFailVersion;
  std::vector<int32_t> rowFailCol;
  std::vector<int32_t> colQueue, rowQueue;
  // Phase A only: active counts and row file values (lazy deletion).
  std::vector<int32_t> colCnt, rowCnt;
  std::vector<double> rowVal;
  // Elimination output in local indices, remapped at the end.
  std::vector<int32_t> lStart, lIdx, uStart, uIdx;
  std::vector<double> lVal, uVal;
  // Scatter map for the Schur update.
  StampSet mark;
  std::vector<int32_t> posMap;
  // Dense tail.
  std::vector<double> dense, denseL;
  std::vector<int32_t> denseRows, denseCols;
  std::vector<uint8_t> denseDone;
  // Solve scratch: DFS stack and reach list.
  StampSet visited;
  std::vector<int32_t> stackNode, stackPos, reach;
  // Build profile, accumulated over the builds of this workspace:
  // rdtsc cycles of 0 input files, 1 phase A (singletons), 2 compaction and
  // bucket links, 3 Markowitz pivots, 4 dense tail, 5 views (finish).
  struct BuildProfile {
    uint64_t cycles[6] = {};
    int64_t builds = 0;
    int64_t dim = 0;       // sum of k
    int64_t inputNnz = 0;  // sum of minor entries
    int64_t fill = 0;      // sum of nnz(L) + nnz(U) + rank
    int64_t singletons = 0, markowitz = 0, densePivots = 0;
    int64_t schurUpdates = 0;
    int64_t denseBuilds = 0;  // builds that switched to the dense tail
    int64_t denseArea = 0;    // sum of rows x cols of the dense blocks
  } profile;
};

class MinorFactor {
 public:
  struct Stats {
    int singletonPivots = 0;
    int markowitzPivots = 0;
    int densePivots = 0;
    int denseRows = 0;  // active block at the dense switch (0: none)
    int denseCols = 0;
    // Schur complement entries updated (sparse eliminations: |L col| x
    // |U row|; dense tail: L entries x remaining columns), the build work
    // count of the refactor cost rule.
    int64_t schurUpdates = 0;
  };

  // Factors the k x k minor (local rows and columns 0..k-1); true iff full
  // rank.  threshold is the Markowitz u (tol.pivotThreshold or the raised
  // value).  Local column c is read from entries [colBegin[c], colEnd[c]) of
  // global arrays through rowMap: >= 0 local row; -1 skip; <= -2 spill the
  // entry to spill (if given) with target -2 - rowMap, grouped by local
  // column (spill->start has k + 1 entries).  The spill lets BasisFactor
  // collect the off-minor block (A21) in the same pass, without a gather
  // copy of the minor.
  struct Spill {
    std::vector<int32_t> start, target;
    DoubleArray value;
    size_t bytes() const { return heapBytes(start) + heapBytes(target) + heapBytes(value); }
  };
  // columnFloor: the absolute pivot tolerance of each column is
  // absPivotRelative * max(1, its largest input entry) instead of one
  // tolerance from the largest entry of the whole minor (header comment).
  bool build(int k, const int32_t* colBegin, const int32_t* colEnd, const int32_t* rowIndex, const double* value,
             const int32_t* rowMap, const Tolerances& tol, double threshold, MinorWorkspace& ws,
             Spill* spill = nullptr, bool columnFloor = false);

  int dim() const { return k_; }
  int rank() const { return rank_; }
  const std::vector<int32_t>& dependentCols() const { return depCols_; }
  const std::vector<int32_t>& dependentRows() const { return depRows_; }
  const Stats& stats() const { return stats_; }
  double absPivotTol() const { return absPivotTol_; }
  // nnz(L) + nnz(U) + rank (diagonal).
  int64_t fill() const { return lCol_.nnz() + uRow_.nnz() + rank_; }
  int64_t inputNnz() const { return inputNnz_; }
  int64_t lowerNnz() const { return lCol_.nnz(); }
  int64_t upperNnz() const { return uRow_.nnz(); }

  // Pivot permutation: local row/column of pivot t and back (-1: dependent).
  const std::vector<int32_t>& rowOfPivot() const { return rowOfPiv_; }
  const std::vector<int32_t>& colOfPivot() const { return colOfPiv_; }
  const std::vector<int32_t>& pivotOfRow() const { return pivOfRow_; }
  const std::vector<int32_t>& pivotOfCol() const { return pivOfCol_; }
  const DoubleArray& diag() const { return diag_; }
  const DoubleArray& invDiag() const { return invDiag_; }
  const TriangleView& upperByRow() const { return uRow_; }
  const TriangleView& upperByCol() const { return uCol_; }

  // x in pivot space, dim rank().  FTRAN: solveLower then solveUpper;
  // BTRAN: solveUpperT then solveLowerT.
  void solveLower(IndexedVector& x, PathState& st, const Tolerances& tol, SolvePath mode, MinorWorkspace& ws) const;
  void solveUpper(IndexedVector& x, PathState& st, const Tolerances& tol, SolvePath mode, MinorWorkspace& ws) const;
  void solveUpperT(IndexedVector& x, PathState& st, const Tolerances& tol, SolvePath mode, MinorWorkspace& ws) const;
  void solveLowerT(IndexedVector& x, PathState& st, const Tolerances& tol, SolvePath mode, MinorWorkspace& ws) const;
  // BTRAN of kSeedBlock right-hand sides at once (DSE weight seeding):
  // X is rank() x kSeedBlock row-major in pivot space; on return it holds
  // (L (D + U))^{-T} X (solveUpperT then solveLowerT, no drop).  Rows of X
  // below tStart must be zero: the U^T pass starts there (U^T only pushes
  // to later pivots, so they stay zero).  Every column's arithmetic is the
  // same sequence of operations whatever the block size and the other
  // columns of the block (a skipped all-zero line only changes signs of
  // zeros), so the results do not depend on the blocking.
  static constexpr int kSeedBlock = 16;
  void solveTransposedBlock(double* X, int tStart = 0) const;
  // Heap bytes held.
  size_t bytes() const {
    return heapBytes(depCols_) + heapBytes(depRows_) + heapBytes(rowOfPiv_) + heapBytes(colOfPiv_) +
           heapBytes(pivOfRow_) + heapBytes(pivOfCol_) + heapBytes(diag_) + heapBytes(invDiag_) + lCol_.bytes() +
           lRow_.bytes() + uRow_.bytes() + uCol_.bytes();
  }

 private:
  friend class MinorBuilder;
  int k_ = 0;
  int rank_ = 0;
  double absPivotTol_ = 0;
  int64_t inputNnz_ = 0;
  Stats stats_;
  std::vector<int32_t> depCols_, depRows_;
  std::vector<int32_t> rowOfPiv_, colOfPiv_, pivOfRow_, pivOfCol_;
  DoubleArray diag_;
  DoubleArray invDiag_;  // 1 / diag_, used by the solves
  TriangleView lCol_, lRow_, uRow_, uCol_;
};

}}  // namespace beers::lp

#endif
