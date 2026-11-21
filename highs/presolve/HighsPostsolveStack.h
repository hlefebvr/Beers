/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file HighsPostsolveStack.h
 * @brief Class to hold all information for postsolve and can transform back
 * primal and dual solutions.
 */

#ifndef PRESOLVE_HIGHS_POSTSOLVE_STACK_H_
#define PRESOLVE_HIGHS_POSTSOLVE_STACK_H_

#include <algorithm>
#include <cassert>
#include <cmath>
#include <map>
#include <numeric>
#include <tuple>
#include <vector>

#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsOptions.h"
#include "util/HighsCDouble.h"
#include "util/HighsDataStack.h"
#include "util/HighsMatrixSlice.h"

// class HighsOptions;
namespace presolve {
class HighsPostsolveStack {
  // now a section of individual classes for each type of each transformation
  // step that requires postsolve starts each class gets as first argument the
  // current stack of ReductionValues and custom arguments that contain the
  // necessary information that is required to undo the transformation. The
  // constructor is responsible for storing all necessary information in class
  // members and the reduction value stack. The class members should be as slim
  // as possible and putting values on the reduction value stack should be
  // preferred, because the classes are stored in a discriminated union and the
  // largest size counts. The classes should implement an undo() function which
  // gets the ReductionValues as argument and can be expected to be called such
  // that the stack is in the state as after the constructor has been called.
  // The undo() call must pop all values from the stack that were added during
  // the constructor call, and should restore primal/dual solution values, as
  // well as the basis status as appropriate.
 public:
  enum class RowType {
    kGeq,
    kLeq,
    kEq,
  };
  struct Nonzero {
    HighsInt index;
    double value;

    Nonzero(HighsInt index_, double value_) : index(index_), value(value_) {}
    Nonzero() = default;
  };

  size_t debug_prev_numreductions = 0;
  double debug_prev_col_lower = 0;
  double debug_prev_col_upper = 0;
  double debug_prev_row_lower = 0;
  double debug_prev_row_upper = 0;

 private:
  /// transform a column x by a linear mapping with a new column x'.
  /// I.e. substitute x = a * x' + b
  struct LinearTransform {
    double scale;
    double constant;
    HighsInt col;

    void undo(const HighsOptions& options, HighsSolution& solution) const;

    void transformToPresolvedSpace(std::vector<double>& primalSol) const;
  };

  struct FreeColSubstitution {
    double rhs;
    double colCost;
    HighsInt row;
    HighsInt col;
    RowType rowType;

    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& rowValues,
              const std::vector<Nonzero>& colValues, HighsSolution& solution,
              HighsBasis& basis);
  };

  struct DoubletonEquation {
    double coef;
    double coefSubst;
    double rhs;
    double substLower;
    double substUpper;
    double substCost;
    HighsInt row;
    HighsInt colSubst;
    HighsInt col;
    bool lowerTightened;
    bool upperTightened;
    RowType rowType;

    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& colValues, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  struct EqualityRowAddition {
    HighsInt row;
    HighsInt addedEqRow;
    double eqRowScale;

    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& eqRowValues, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  struct EqualityRowAdditions {
    HighsInt addedEqRow;

    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& eqRowValues,
              const std::vector<Nonzero>& targetRows, HighsSolution& solution,
              HighsBasis& basis) const;
  };
  struct SingletonRow {
    double coef;
    HighsInt row;
    HighsInt col;
    bool colLowerTightened;
    bool colUpperTightened;

    void undo(const HighsOptions& options, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  // column fixed to lower or upper bound
  struct FixedCol {
    double fixValue;
    double colCost;
    HighsInt col;
    HighsBasisStatus fixType;

    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& colValues, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  struct RedundantRow {
    HighsInt row;

    void undo(const HighsOptions& options, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  struct ForcingRow {
    double side;
    HighsInt row;
    RowType rowType;

    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& rowValues, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  struct ForcingColumn {
    double colCost;
    double colBound;
    HighsInt col;
    bool atInfiniteUpper;
    bool colIntegral;

    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& colValues, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  struct ForcingColumnRemovedRow {
    double rhs;
    HighsInt row;
    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& rowValues, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  struct DuplicateRow {
    double duplicateRowScale;
    HighsInt duplicateRow;
    HighsInt row;
    bool rowLowerTightened;
    bool rowUpperTightened;

    void undo(const HighsOptions& options, HighsSolution& solution,
              HighsBasis& basis) const;
  };

  struct DuplicateColumn {
    double colScale;
    double colLower;
    double colUpper;
    double duplicateColLower;
    double duplicateColUpper;
    HighsInt col;
    HighsInt duplicateCol;
    bool colIntegral;
    bool duplicateColIntegral;

    void undo(const HighsOptions& options, HighsSolution& solution,
              HighsBasis& basis) const;
    bool okMerge(const double tolerance) const;
    void undoFix(const HighsOptions& options, HighsSolution& solution,
                 const double mergeValue) const;
    void transformToPresolvedSpace(std::vector<double>& primalSol) const;
  };

  // Forward map of a parallel-column dominance fix (detectParallelRowsAndCols
  // fixes `fixedCol` at fixValue because the parallel column `col` can take
  // over its contribution: a_fixed = scale * a_col).  Postsolve has nothing to
  // undo -- the FixedCol record restores fixedCol, and col's presolved value
  // already carries the contribution.  It exists for
  // getReducedPrimalSolution: an ORIGINAL point with fixedCol != fixValue
  // maps to col += scale * (fixedCol - fixValue), which keeps every row
  // activity up to rounding; without it the image loses that contribution
  // and is infeasible in the presolved model.  The absorbing column always
  // moves in the direction of a bound presolve proved implied, so the
  // image respects col's bounds whenever the original point respects the
  // other columns' presolve bounds.  When both columns are integer the
  // shift is rounded, so integrality noise in fixedCol is not amplified by
  // |scale| (an integer here).
  struct ParallelColAbsorb {
    double scale;
    double fixValue;
    HighsInt col;
    HighsInt fixedCol;
    bool integral;

    void transformToPresolvedSpace(std::vector<double>& primalSol) const {
      double delta = primalSol[fixedCol] - fixValue;
      if (integral) delta = std::round(delta);
      primalSol[col] += scale * delta;
      primalSol[fixedCol] = fixValue;
    }
  };

  struct SlackColSubstitution {
    double rhs;
    HighsInt row;
    HighsInt col;

    void undo(const HighsOptions& options,
              const std::vector<Nonzero>& rowValues, HighsSolution& solution,
              HighsBasis& basis);
  };

  /// tags for reduction
  enum class ReductionType : uint8_t {
    kLinearTransform,
    kFreeColSubstitution,
    kDoubletonEquation,
    kEqualityRowAddition,
    kEqualityRowAdditions,
    kSingletonRow,
    kFixedCol,
    kRedundantRow,
    kForcingRow,
    kForcingColumn,
    kForcingColumnRemovedRow,
    kDuplicateRow,
    kDuplicateColumn,
    kSlackColSubstitution,
    kParallelColAbsorb,
  };

  HighsDataStack reductionValues;
  std::vector<std::pair<ReductionType, size_t>> reductions;
  std::vector<HighsInt> origColIndex;
  // per ORIGINAL column: presolve applied a linear transform (see
  // linearTransform / origColTransformed)
  std::vector<uint8_t> origColTransformed_;
  // per ORIGINAL column: presolve changed the column's ZERO SET -- a linear
  // transform with nonzero constant (x = scale*x' + c shifts the zero
  // point), or a duplicate-column absorption (the kept column's value mixes
  // in the duplicate's).  A pure scaling keeps x == 0 <=> x' == 0 and is
  // deliberately excluded, unlike origColTransformed_.  Consumers whose
  // annotation depends on a column's zero set (complementarity pairs:
  // s*lambda = 0) must drop the annotation when this is set.
  std::vector<uint8_t> origColZeroSetChanged_;
  // per ORIGINAL column: a bound of this column was committed by an
  // OPTIMALITY argument (presolve keeps SOME optimal solution, not every
  // feasible point) -- today HPresolve::complRedundancyRelease's
  // lambda := 0.  The affine map reports any recovery through such a column
  // as CHOSEN (AffinePrimalMap::Expr::chosen), even when the column later
  // leaves via removedFixedCol.
  std::vector<uint8_t> origColOptimalityFix_;
  std::vector<HighsInt> origRowIndex;
  std::vector<uint8_t> linearlyTransformable;

  std::vector<Nonzero> rowValues;
  std::vector<Nonzero> colValues;
  HighsInt origNumCol = -1;
  HighsInt origNumRow = -1;
  // Temporary restart cuts take the final indices after all model rows.
  // Their indices are reused after removal. Appended model rows keep theirs.
  HighsInt numCutRows = 0;

  void reductionAdded(ReductionType type) {
    size_t position = reductionValues.getCurrentDataSize();
    reductions.emplace_back(type, position);
  }

 public:
  const HighsInt* getOrigRowsIndex() const { return origRowIndex.data(); }

  const HighsInt* getOrigColsIndex() const { return origColIndex.data(); }

  HighsInt getNumRowIndex() const { return (HighsInt)origRowIndex.size(); }

  HighsInt getOrigRowIndex(HighsInt row) const {
    assert(static_cast<size_t>(row) < origRowIndex.size());
    return origRowIndex[row];
  }

  HighsInt getOrigColIndex(HighsInt col) const {
    assert(static_cast<size_t>(col) < origColIndex.size());
    return origColIndex[col];
  }

  void appendCutsToModel(HighsInt numCuts) {
    appendRowsToModel(numCuts);
    numCutRows = numCuts;
  }

  void appendRowsToModel(HighsInt numRows) {
    assert(numCutRows == 0);
    size_t currNumRow = origRowIndex.size();
    size_t newNumRow = currNumRow + numRows;
    origRowIndex.resize(newNumRow);
    for (size_t i = currNumRow; i != newNumRow; ++i)
      origRowIndex[i] = origNumRow++;
  }

  bool isCutRow(HighsInt row) const {
    return getOrigRowIndex(row) >= origNumRow - numCutRows;
  }

  void removeCutsFromModel() {
    origNumRow -= numCutRows;
    numCutRows = 0;

    // Presolve preserves row order when compacting the index map.
    size_t origRowIndexSize = origRowIndex.size();
    for (size_t i = origRowIndex.size(); i > 0; --i) {
      if (origRowIndex[i - 1] < origNumRow) break;
      --origRowIndexSize;
    }

    origRowIndex.resize(origRowIndexSize);
  }

  HighsInt getOrigNumRow() const { return origNumRow; }

  HighsInt getOrigNumCol() const { return origNumCol; }

  void initializeIndexMaps(HighsInt numRow, HighsInt numCol);

  void compressIndexMaps(const std::vector<HighsInt>& newRowIndex,
                         const std::vector<HighsInt>& newColIndex);

  /// transform a column x by a linear mapping with a new column x'.
  /// I.e. substitute x = scale * x' + constant
  void linearTransform(HighsInt col, double scale, double constant) {
    // Record the transform against the ORIGINAL column: consumers that map
    // original-space data onto surviving presolved columns 1:1 (seeded
    // cuts) must not treat a transformed column as identity-mapped.
    if (origColIndex[col] >= 0 &&
        origColIndex[col] < (HighsInt)origColTransformed_.size()) {
      origColTransformed_[origColIndex[col]] = true;
      // Only a nonzero constant moves the zero point; pure scalings keep
      // the zero set intact (see origColZeroSetChanged_).
      if (constant != 0.0)
        origColZeroSetChanged_[origColIndex[col]] = true;
    }
    reductionValues.push(LinearTransform{scale, constant, origColIndex[col]});
    reductionAdded(ReductionType::kLinearTransform);
  }

  /// mark the current column `col` as fixed/bounded by an OPTIMALITY argument
  /// (see origColOptimalityFix_)
  void markOptimalityFix(HighsInt col) {
    if (col < 0 || col >= (HighsInt)origColIndex.size()) return;
    const HighsInt oc = origColIndex[col];
    if (oc >= 0 && oc < (HighsInt)origColOptimalityFix_.size())
      origColOptimalityFix_[oc] = 1;
  }
  bool origColOptimalityFix(HighsInt origCol) const {
    return origCol >= 0 &&
           origCol < (HighsInt)origColOptimalityFix_.size() &&
           origColOptimalityFix_[origCol];
  }

  /// whether presolve applied a linear transform to this ORIGINAL column
  /// (its surviving counterpart is then not an identity image)
  bool origColTransformed(HighsInt origCol) const {
    return origCol >= 0 && origCol < (HighsInt)origColTransformed_.size() &&
           origColTransformed_[origCol];
  }

  /// whether presolve changed this ORIGINAL column's zero set (shifting
  /// transform or duplicate-column absorption); complementarity-pair
  /// annotations on such a column are meaningless and must be dropped
  bool origColZeroSetChanged(HighsInt origCol) const {
    return origCol >= 0 &&
           origCol < (HighsInt)origColZeroSetChanged_.size() &&
           origColZeroSetChanged_[origCol];
  }

  template <typename RowStorageFormat, typename ColStorageFormat>
  void freeColSubstitution(HighsInt row, HighsInt col, double rhs,
                           double colCost, RowType rowType,
                           const HighsMatrixSlice<RowStorageFormat>& rowVec,
                           const HighsMatrixSlice<ColStorageFormat>& colVec) {
    rowValues.clear();
    for (const HighsSliceNonzero& rowVal : rowVec)
      rowValues.emplace_back(origColIndex[rowVal.index()], rowVal.value());

    colValues.clear();
    for (const HighsSliceNonzero& colVal : colVec)
      colValues.emplace_back(origRowIndex[colVal.index()], colVal.value());

    reductionValues.push(FreeColSubstitution{rhs, colCost, origRowIndex[row],
                                             origColIndex[col], rowType});
    reductionValues.push(rowValues);
    reductionValues.push(colValues);
    reductionAdded(ReductionType::kFreeColSubstitution);
  }

  template <typename RowStorageFormat>
  void slackColSubstitution(HighsInt row, HighsInt col, double rhs,
                            const HighsMatrixSlice<RowStorageFormat>& rowVec) {
    rowValues.clear();
    for (const HighsSliceNonzero& rowVal : rowVec)
      rowValues.emplace_back(origColIndex[rowVal.index()], rowVal.value());

    reductionValues.push(
        SlackColSubstitution{rhs, origRowIndex[row], origColIndex[col]});
    reductionValues.push(rowValues);
    reductionAdded(ReductionType::kSlackColSubstitution);
  }

  template <typename ColStorageFormat>
  void doubletonEquation(HighsInt row, HighsInt colSubst, HighsInt col,
                         double coefSubst, double coef, double rhs,
                         double substLower, double substUpper, double substCost,
                         bool lowerTightened, bool upperTightened,
                         RowType rowType,
                         const HighsMatrixSlice<ColStorageFormat>& colVec) {
    colValues.clear();
    for (const HighsSliceNonzero& colVal : colVec)
      colValues.emplace_back(origRowIndex[colVal.index()], colVal.value());

    reductionValues.push(DoubletonEquation{
        coef, coefSubst, rhs, substLower, substUpper, substCost,
        row == -1 ? -1 : origRowIndex[row], origColIndex[colSubst],
        origColIndex[col], lowerTightened, upperTightened, rowType});
    reductionValues.push(colValues);
    reductionAdded(ReductionType::kDoubletonEquation);
  }

  template <typename RowStorageFormat>
  void equalityRowAddition(HighsInt row, HighsInt addedEqRow, double eqRowScale,
                           const HighsMatrixSlice<RowStorageFormat>& eqRowVec) {
    rowValues.clear();
    for (const HighsSliceNonzero& rowVal : eqRowVec)
      rowValues.emplace_back(origColIndex[rowVal.index()], rowVal.value());

    reductionValues.push(EqualityRowAddition{
        origRowIndex[row], origRowIndex[addedEqRow], eqRowScale});
    reductionValues.push(rowValues);
    reductionAdded(ReductionType::kEqualityRowAddition);
  }

  template <typename RowStorageFormat>
  void equalityRowAdditions(HighsInt addedEqRow,
                            const HighsMatrixSlice<RowStorageFormat>& eqRowVec,
                            const std::vector<Nonzero>& targetRows) {
    rowValues.clear();
    for (const HighsSliceNonzero& rowVal : eqRowVec)
      rowValues.emplace_back(origColIndex[rowVal.index()], rowVal.value());

    reductionValues.push(EqualityRowAdditions{origRowIndex[addedEqRow]});
    reductionValues.push(rowValues);
    reductionValues.push(targetRows);
    reductionAdded(ReductionType::kEqualityRowAdditions);
  }

  void singletonRow(HighsInt row, HighsInt col, double coef,
                    bool tightenedColLower, bool tightenedColUpper) {
    reductionValues.push(SingletonRow{coef, origRowIndex[row],
                                      origColIndex[col], tightenedColLower,
                                      tightenedColUpper});
    reductionAdded(ReductionType::kSingletonRow);
  }

  template <typename ColStorageFormat>
  void fixedColAtLower(HighsInt col, double fixValue, double colCost,
                       const HighsMatrixSlice<ColStorageFormat>& colVec) {
    assert(std::isfinite(fixValue));
    colValues.clear();
    for (const HighsSliceNonzero& colVal : colVec)
      colValues.emplace_back(origRowIndex[colVal.index()], colVal.value());

    reductionValues.push(FixedCol{fixValue, colCost, origColIndex[col],
                                  HighsBasisStatus::kLower});
    reductionValues.push(colValues);
    reductionAdded(ReductionType::kFixedCol);
  }

  template <typename ColStorageFormat>
  void fixedColAtUpper(HighsInt col, double fixValue, double colCost,
                       const HighsMatrixSlice<ColStorageFormat>& colVec) {
    assert(std::isfinite(fixValue));
    colValues.clear();
    for (const HighsSliceNonzero& colVal : colVec)
      colValues.emplace_back(origRowIndex[colVal.index()], colVal.value());

    reductionValues.push(FixedCol{fixValue, colCost, origColIndex[col],
                                  HighsBasisStatus::kUpper});
    reductionValues.push(colValues);
    reductionAdded(ReductionType::kFixedCol);
  }

  template <typename ColStorageFormat>
  void fixedColAtZero(HighsInt col, double colCost,
                      const HighsMatrixSlice<ColStorageFormat>& colVec) {
    colValues.clear();
    for (const HighsSliceNonzero& colVal : colVec)
      colValues.emplace_back(origRowIndex[colVal.index()], colVal.value());

    reductionValues.push(
        FixedCol{0.0, colCost, origColIndex[col], HighsBasisStatus::kZero});
    reductionValues.push(colValues);
    reductionAdded(ReductionType::kFixedCol);
  }

  template <typename ColStorageFormat>
  void removedFixedCol(HighsInt col, double fixValue, double colCost,
                       const HighsMatrixSlice<ColStorageFormat>& colVec) {
    assert(std::isfinite(fixValue));
    colValues.clear();
    for (const HighsSliceNonzero& colVal : colVec)
      colValues.emplace_back(origRowIndex[colVal.index()], colVal.value());

    reductionValues.push(FixedCol{fixValue, colCost, origColIndex[col],
                                  HighsBasisStatus::kNonbasic});
    reductionValues.push(colValues);
    reductionAdded(ReductionType::kFixedCol);
  }

  void redundantRow(HighsInt row) {
    reductionValues.push(RedundantRow{origRowIndex[row]});
    reductionAdded(ReductionType::kRedundantRow);
  }

  template <typename RowStorageFormat>
  void forcingRow(HighsInt row,
                  const HighsMatrixSlice<RowStorageFormat>& rowVec, double side,
                  RowType rowType) {
    rowValues.clear();
    for (const HighsSliceNonzero& rowVal : rowVec)
      rowValues.emplace_back(origColIndex[rowVal.index()], rowVal.value());

    reductionValues.push(ForcingRow{side, origRowIndex[row], rowType});
    reductionValues.push(rowValues);
    reductionAdded(ReductionType::kForcingRow);
  }

  template <typename ColStorageFormat>
  void forcingColumn(HighsInt col,
                     const HighsMatrixSlice<ColStorageFormat>& colVec,
                     double cost, double boundVal, bool atInfiniteUpper,
                     bool colIntegral) {
    colValues.clear();
    for (const HighsSliceNonzero& colVal : colVec)
      colValues.emplace_back(origRowIndex[colVal.index()], colVal.value());

    reductionValues.push(ForcingColumn{cost, boundVal, origColIndex[col],
                                       atInfiniteUpper, colIntegral});
    reductionValues.push(colValues);
    reductionAdded(ReductionType::kForcingColumn);
  }

  template <typename RowStorageFormat>
  void forcingColumnRemovedRow(
      HighsInt forcingCol, HighsInt row, double rhs,
      const HighsMatrixSlice<RowStorageFormat>& rowVec) {
    rowValues.clear();
    for (const HighsSliceNonzero& rowVal : rowVec)
      if (rowVal.index() != forcingCol)
        rowValues.emplace_back(origColIndex[rowVal.index()], rowVal.value());

    reductionValues.push(ForcingColumnRemovedRow{rhs, origRowIndex[row]});
    reductionValues.push(rowValues);
    reductionAdded(ReductionType::kForcingColumnRemovedRow);
  }

  void duplicateRow(HighsInt row, bool rowUpperTightened,
                    bool rowLowerTightened, HighsInt duplicateRow,
                    double duplicateRowScale) {
    reductionValues.push(
        DuplicateRow{duplicateRowScale, origRowIndex[duplicateRow],
                     origRowIndex[row], rowLowerTightened, rowUpperTightened});
    reductionAdded(ReductionType::kDuplicateRow);
  }

  void parallelColAbsorb(HighsInt col, HighsInt fixedCol, double scale,
                         double fixValue, bool integral) {
    reductionValues.push(ParallelColAbsorb{scale, fixValue, origColIndex[col],
                                           origColIndex[fixedCol], integral});
    reductionAdded(ReductionType::kParallelColAbsorb);
  }

  bool duplicateColumn(double colScale, double colLower, double colUpper,
                       double duplicateColLower, double duplicateColUpper,
                       HighsInt col, HighsInt duplicateCol, bool colIntegral,
                       bool duplicateColIntegral,
                       const double ok_merge_tolerance) {
    const HighsInt origCol = origColIndex[col];
    const HighsInt origDuplicateCol = origColIndex[duplicateCol];
    DuplicateColumn debug_values = {
        colScale,          colLower,          colUpper,
        duplicateColLower, duplicateColUpper, origCol,
        origDuplicateCol,  colIntegral,       duplicateColIntegral};
    const bool ok_merge = debug_values.okMerge(ok_merge_tolerance);
    const bool prevent_illegal_merge = true;
    if (!ok_merge && prevent_illegal_merge) return false;
    reductionValues.push(debug_values);
    //    reductionValues.push(DuplicateColumn{
    //        colScale, colLower, colUpper, duplicateColLower,
    //        duplicateColUpper, origCol, origDuplicateCol, colIntegral,
    //        duplicateColIntegral});

    reductionAdded(ReductionType::kDuplicateColumn);

    // The kept column absorbs the duplicate: its meaning changes, so it is
    // no longer an identity image of its original (see origColTransformed).
    // Its zero set changes too -- the merged value mixes in the duplicate's
    // -- so both columns also lose any zero-set-dependent annotation.
    if (origCol >= 0 && origCol < (HighsInt)origColTransformed_.size()) {
      origColTransformed_[origCol] = true;
      origColZeroSetChanged_[origCol] = true;
    }
    if (origDuplicateCol >= 0 &&
        origDuplicateCol < (HighsInt)origColTransformed_.size()) {
      origColTransformed_[origDuplicateCol] = true;
      origColZeroSetChanged_[origDuplicateCol] = true;
    }

    // mark columns as not linearly transformable
    linearlyTransformable[origCol] = false;
    linearlyTransformable[origDuplicateCol] = false;
    return true;
  }

  std::vector<double> getReducedPrimalSolution(
      const std::vector<double>& origPrimalSolution) {
    std::vector<double> reducedSolution = origPrimalSolution;

    for (const std::pair<ReductionType, size_t>& primalColTransformation :
         reductions) {
      switch (primalColTransformation.first) {
        case ReductionType::kDuplicateColumn: {
          DuplicateColumn duplicateColReduction;
          reductionValues.setPosition(primalColTransformation.second);
          reductionValues.pop(duplicateColReduction);
          duplicateColReduction.transformToPresolvedSpace(reducedSolution);
          break;
        }
        case ReductionType::kLinearTransform: {
          reductionValues.setPosition(primalColTransformation.second);
          LinearTransform linearTransform;
          reductionValues.pop(linearTransform);
          linearTransform.transformToPresolvedSpace(reducedSolution);
          break;
        }
        case ReductionType::kParallelColAbsorb: {
          reductionValues.setPosition(primalColTransformation.second);
          ParallelColAbsorb absorb;
          reductionValues.pop(absorb);
          absorb.transformToPresolvedSpace(reducedSolution);
          break;
        }
        default:
          continue;
      }
    }

    size_t reducedNumCol = origColIndex.size();
    for (size_t i = 0; i < reducedNumCol; ++i)
      reducedSolution[i] = reducedSolution[origColIndex[i]];

    reducedSolution.resize(reducedNumCol);
    return reducedSolution;
  }

  bool isColLinearlyTransformable(HighsInt col) const {
    assert(col >= 0);
    assert(static_cast<size_t>(col) < origColIndex.size());
    return (linearlyTransformable[origColIndex[col]] != 0);
  }

  template <typename T>
  void undoIterateBackwards(std::vector<T>& values,
                            const std::vector<HighsInt>& index,
                            HighsInt origSize) {
    values.resize(origSize);
#ifdef DEBUG_EXTRA
    // Fill vector with NaN for debugging purposes
    std::vector<T> valuesNew;
    valuesNew.resize(origSize, std::numeric_limits<T>::signaling_NaN());
    for (size_t i = index.size(); i > 0; --i) {
      assert(static_cast<size_t>(index[i - 1]) >= i - 1);
      valuesNew[index[i - 1]] = values[i - 1];
    }
    std::copy(valuesNew.cbegin(), valuesNew.cend(), values.begin());
#else
    for (size_t i = index.size(); i > 0; --i) {
      assert(static_cast<size_t>(index[i - 1]) >= i - 1);
      values[index[i - 1]] = values[i - 1];
    }
#endif
  }

  /// check if vector contains NaN or Inf
  bool containsNanOrInf(const std::vector<double>& v) const {
    return std::find_if(v.cbegin(), v.cend(), [](const double& d) {
             return (std::isnan(d) || std::isinf(d));
           }) != v.cend();
  }

  /// undo presolve steps for primal dual solution and basis
  void undo(const HighsOptions& options, HighsSolution& solution,
            HighsBasis& basis, const HighsInt report_col = -1,
            const bool thread_safe = false) {
    HighsDataStack reductionValuesCopy;
    std::vector<Nonzero> colValuesCopy;
    std::vector<Nonzero> rowValuesCopy;
    if (!thread_safe) {
      reductionValues.resetPosition();
    } else {
      reductionValuesCopy = reductionValues;
      reductionValuesCopy.resetPosition();
      colValuesCopy = colValues;
      rowValuesCopy = rowValues;
    }
    HighsDataStack& reductionValues_ =
        thread_safe ? reductionValuesCopy : reductionValues;
    std::vector<Nonzero>& colValues_ = thread_safe ? colValuesCopy : colValues;
    std::vector<Nonzero>& rowValues_ = thread_safe ? rowValuesCopy : rowValues;

    // Verify that undo can be performed
    assert(solution.value_valid);
    bool perform_dual_postsolve = solution.dual_valid;
    bool perform_basis_postsolve = basis.valid;

    // expand solution to original index space
    assert(origNumCol > 0);
    undoIterateBackwards(solution.col_value, origColIndex, origNumCol);

    assert(origNumRow >= 0);
    undoIterateBackwards(solution.row_value, origRowIndex, origNumRow);

    if (perform_dual_postsolve) {
      // if dual solution is given, expand dual solution and basis to original
      // index space
      undoIterateBackwards(solution.col_dual, origColIndex, origNumCol);

      undoIterateBackwards(solution.row_dual, origRowIndex, origNumRow);
    }

    if (perform_basis_postsolve) {
      // if basis is given, expand basis status values to original index space
      undoIterateBackwards(basis.col_status, origColIndex, origNumCol);

      undoIterateBackwards(basis.row_status, origRowIndex, origNumRow);
    }

    // now undo the changes
    for (size_t i = reductions.size(); i > 0; --i) {
      if (report_col >= 0)
        printf("Before  reduction %2d (type %2d): col_value[%2d] = %g\n",
               int(i - 1), int(reductions[i - 1].first), int(report_col),
               solution.col_value[report_col]);
      switch (reductions[i - 1].first) {
        case ReductionType::kLinearTransform: {
          LinearTransform reduction;
          reductionValues_.pop(reduction);
          reduction.undo(options, solution);
          break;
        }
        case ReductionType::kFreeColSubstitution: {
          FreeColSubstitution reduction;
          reductionValues_.pop(colValues_);
          reductionValues_.pop(rowValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, rowValues_, colValues_, solution, basis);
          break;
        }
        case ReductionType::kDoubletonEquation: {
          DoubletonEquation reduction;
          reductionValues_.pop(colValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, colValues_, solution, basis);
          break;
        }
        case ReductionType::kEqualityRowAddition: {
          EqualityRowAddition reduction;
          reductionValues_.pop(rowValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, rowValues_, solution, basis);
          break;
        }
        case ReductionType::kEqualityRowAdditions: {
          EqualityRowAdditions reduction;
          reductionValues_.pop(colValues_);
          reductionValues_.pop(rowValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, rowValues_, colValues_, solution, basis);
          break;
        }
        case ReductionType::kSingletonRow: {
          SingletonRow reduction;
          reductionValues_.pop(reduction);
          reduction.undo(options, solution, basis);
          break;
        }
        case ReductionType::kFixedCol: {
          FixedCol reduction;
          reductionValues_.pop(colValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, colValues_, solution, basis);
          break;
        }
        case ReductionType::kRedundantRow: {
          RedundantRow reduction;
          reductionValues_.pop(reduction);
          reduction.undo(options, solution, basis);
          break;
        }
        case ReductionType::kForcingRow: {
          ForcingRow reduction;
          reductionValues_.pop(rowValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, rowValues_, solution, basis);
          break;
        }
        case ReductionType::kForcingColumn: {
          ForcingColumn reduction;
          reductionValues_.pop(colValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, colValues_, solution, basis);
          break;
        }
        case ReductionType::kForcingColumnRemovedRow: {
          ForcingColumnRemovedRow reduction;
          reductionValues_.pop(rowValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, rowValues_, solution, basis);
          break;
        }
        case ReductionType::kDuplicateRow: {
          DuplicateRow reduction;
          reductionValues_.pop(reduction);
          reduction.undo(options, solution, basis);
          break;
        }
        case ReductionType::kDuplicateColumn: {
          DuplicateColumn reduction;
          reductionValues_.pop(reduction);
          reduction.undo(options, solution, basis);
          break;
        }
        case ReductionType::kSlackColSubstitution: {
          SlackColSubstitution reduction;
          reductionValues_.pop(rowValues_);
          reductionValues_.pop(reduction);
          reduction.undo(options, rowValues_, solution, basis);
          break;
        }
        case ReductionType::kParallelColAbsorb: {
          ParallelColAbsorb reduction;
          reductionValues_.pop(reduction);
          break;
        }
        default:
          printf("Reduction case %d not handled\n",
                 int(reductions[i - 1].first));
          if (kAllowDeveloperAssert) assert(1 == 0);
      }
    }
    if (report_col >= 0)
      printf("After last reduction: col_value[%2d] = %g\n", int(report_col),
             solution.col_value[report_col]);

#ifdef DEBUG_EXTRA
    // solution should not contain NaN or Inf
    assert(!containsNanOrInf(solution.col_value));
    // row values are not determined by postsolve
    // assert(!containsNanOrInf(solution.row_value));
    assert(!containsNanOrInf(solution.col_dual));
    assert(!containsNanOrInf(solution.row_dual));
#endif
  }

  // Affine primal-recovery map, restricted to a requested set of ORIGINAL
  // columns:  x_orig[j] = constant[j] + sum_k coef[j][k] * z[presolved k].
  // Built by composing the reduction records in postsolve order.  Recovery
  // is affine for LinearTransform, FreeColSubstitution, DoubletonEquation,
  // FixedCol and SlackColSubstitution; ForcingColumn and DuplicateColumn
  // recoveries are piecewise (undo picks a feasible completion), so columns
  // whose recovery passes through them are flagged poisoned and callers
  // must drop anything supported on them.  Used to transform original-space
  // linear forms (SD templates, seeded cuts) into valid presolved-space
  // forms:  a'x_orig = (composed coef)'z + composed constant  at every
  // feasible point.
  struct AffinePrimalMap {
    // Why an expression is poisoned (diagnostic only -- soundness decisions
    // key on the `poisoned` flag).  kDependency never appears: composition
    // propagates the ORIGIN cause and column through dependency chains.
    enum class PoisonCause : uint8_t {
      kNone = 0,
      kForcingColumn,    // ForcingColumn undo picks a feasible completion
      kDuplicateColumn,  // DuplicateColumn undo splits the merged value
      kNoRecord,         // no defining record and not a surviving column
      kZeroPivot,        // substitution record with a zero pivot coefficient
    };
    static const char* poisonCauseName(PoisonCause c) {
      switch (c) {
        case PoisonCause::kNone:
          return "none";
        case PoisonCause::kForcingColumn:
          return "forcing-column";
        case PoisonCause::kDuplicateColumn:
          return "duplicate-column";
        case PoisonCause::kNoRecord:
          return "no-record";
        case PoisonCause::kZeroPivot:
          return "zero-pivot";
      }
      return "unknown";
    }
    // per requested original column (keyed by the map below)
    struct Expr {
      std::vector<std::pair<HighsInt, double>> lin;  // (presolved col, coef)
      double constant = 0.0;
      bool poisoned = false;
      // FORCED vs CHOSEN recovery.  The expression is an exact identity at
      // every feasible point of the PRESOLVED model either way, but a
      // CHOSEN one encodes a value presolve PICKED rather than one the
      // constraints forced: a FixedCol record other than removedFixedCol
      // (fixedColAtLower / AtUpper / AtZero -- empty columns, dominated
      // columns, dual fixing, forcing-row fixings, the complementarity
      // member empty-column rule), or any expression composed from one.
      // Consumers that map presolved BOUNDS back to the ORIGINAL space
      // (HighsMipSolverData::computeEffectiveOrigBounds) must not treat a
      // chosen value as a bound of the original feasible set; consumers
      // that only need an identity in presolved space (remapSdTemplate) may
      // ignore the flag.
      bool chosen = false;
      // Diagnostic: for a FixedCol-defined column, its fixType (as int,
      // HighsBasisStatus); -1 otherwise.
      int fix_type = -1;
      // First poisoning mechanism on the recovery chain and the ORIGINAL
      // column it fired on (the offending column, not necessarily this one).
      PoisonCause cause = PoisonCause::kNone;
      HighsInt cause_col = -1;
    };
    std::map<HighsInt, Expr> expr;  // original col -> expression
    // DuplicateColumn pair data for the PAIRWISE PROPORTIONAL REWRITE: the
    // members' individual recoveries are piecewise (poisoned above), but
    // the MERGED variable  z = x_col + scale * x_dup  recovers affinely,
    // so a linear form containing BOTH members with proportional
    // coefficients (c_dup == scale * c_col) rewrites exactly:
    //   c_col*x_col + c_dup*x_dup = c_col*z = c_col*(zlin'w + zconst).
    // No preimage selection is involved -- the identity holds at every
    // feasible point -- so this is sound for any consumer that checks the
    // proportionality per form (see remapSdTemplate).  Keyed by BOTH
    // members; z_ok is false when the merged variable's own recovery is
    // not affine (chained duplicate merges).
    struct DupInfo {
      HighsInt partner = -1;
      double scale = 0.0;   // z = x_col + scale * x_dup
      bool is_col = false;  // true: this key is `col`, partner is the dup
      bool z_ok = false;
      std::vector<std::pair<HighsInt, double>> zlin;
      double zconst = 0.0;
      // Why the merged variable's own recovery is poisoned when !z_ok
      // (diagnostic): chained DuplicateColumn merges vs ForcingColumn etc.
      PoisonCause z_cause = PoisonCause::kNone;
      HighsInt z_cause_col = -1;
    };
    std::map<HighsInt, DupInfo> dup;
  };
  // Non-const: replays the reduction stream (resetPosition + pops), like
  // undoPrimal.  Returns false only on an internal inconsistency.
  bool buildAffinePrimalMap(const std::vector<HighsInt>& requested_cols,
                            AffinePrimalMap& out);

  /// undo presolve steps for primal solution
  void undoPrimal(const HighsOptions& options, HighsSolution& solution,
                  const HighsInt report_col = -1,
                  const bool thread_safe = false) {
    // Call to reductionValues.resetPosition(); seems unnecessary as
    // it's the first thing done in undo
    if (!thread_safe) reductionValues.resetPosition();
    HighsBasis basis;
    basis.valid = false;
    solution.dual_valid = false;
    undo(options, solution, basis, report_col, thread_safe);
  }

  /*
    // Not used
  /// undo presolve steps for primal and dual solution
  void undoPrimalDual(const HighsOptions& options, HighsSolution& solution) {
    reductionValues.resetPosition();
    HighsBasis basis;
    basis.valid = false;
    assert(solution.value_valid);
    assert(solution.dual_valid);
    undo(options, solution, basis);
  }
  */

  // Only used for debugging
  void undoUntil(const HighsOptions& options, HighsSolution& solution,
                 HighsBasis& basis, size_t numReductions) {
    reductionValues.resetPosition();

    // Do these returns ever happen? How is it known that undo has not
    // been performed?
    assert(solution.col_value.size() == origColIndex.size());
    assert(solution.row_value.size() == origRowIndex.size());
    // This should be a better measure of whether undo can be
    // performed
    assert(solution.value_valid);
    if (solution.col_value.size() != origColIndex.size()) return;
    if (solution.row_value.size() != origRowIndex.size()) return;

    bool perform_dual_postsolve = solution.dual_valid;
    assert((solution.col_dual.size() == solution.col_value.size()) ==
           perform_dual_postsolve);
    bool perform_basis_postsolve = basis.valid;

    // expand solution to original index space
    undoIterateBackwards(solution.col_value, origColIndex, origNumCol);

    undoIterateBackwards(solution.row_value, origRowIndex, origNumRow);

    if (perform_dual_postsolve) {
      // if dual solution is given, expand dual solution and basis to original
      // index space
      undoIterateBackwards(solution.col_dual, origColIndex, origNumCol);

      undoIterateBackwards(solution.row_dual, origRowIndex, origNumRow);
    }

    if (perform_basis_postsolve) {
      // if basis is given, expand basis status values to original index space
      undoIterateBackwards(basis.col_status, origColIndex, origNumCol);

      undoIterateBackwards(basis.row_status, origRowIndex, origNumRow);
    }

    // now undo the changes
    for (size_t i = reductions.size(); i > numReductions; --i) {
      switch (reductions[i - 1].first) {
        case ReductionType::kLinearTransform: {
          LinearTransform reduction;
          reductionValues.pop(reduction);
          reduction.undo(options, solution);
          break;
        }
        case ReductionType::kFreeColSubstitution: {
          FreeColSubstitution reduction;
          reductionValues.pop(colValues);
          reductionValues.pop(rowValues);
          reductionValues.pop(reduction);
          reduction.undo(options, rowValues, colValues, solution, basis);
          break;
        }
        case ReductionType::kDoubletonEquation: {
          DoubletonEquation reduction;
          reductionValues.pop(colValues);
          reductionValues.pop(reduction);
          reduction.undo(options, colValues, solution, basis);
          break;
        }
        case ReductionType::kEqualityRowAddition: {
          EqualityRowAddition reduction;
          reductionValues.pop(rowValues);
          reductionValues.pop(reduction);
          reduction.undo(options, rowValues, solution, basis);
          break;
        }
        case ReductionType::kEqualityRowAdditions: {
          EqualityRowAdditions reduction;
          reductionValues.pop(colValues);
          reductionValues.pop(rowValues);
          reductionValues.pop(reduction);
          reduction.undo(options, rowValues, colValues, solution, basis);
          break;
        }
        case ReductionType::kSingletonRow: {
          SingletonRow reduction;
          reductionValues.pop(reduction);
          reduction.undo(options, solution, basis);
          break;
        }
        case ReductionType::kFixedCol: {
          FixedCol reduction;
          reductionValues.pop(colValues);
          reductionValues.pop(reduction);
          reduction.undo(options, colValues, solution, basis);
          break;
        }
        case ReductionType::kRedundantRow: {
          RedundantRow reduction;
          reductionValues.pop(reduction);
          reduction.undo(options, solution, basis);
          break;
        }
        case ReductionType::kForcingRow: {
          ForcingRow reduction;
          reductionValues.pop(rowValues);
          reductionValues.pop(reduction);
          reduction.undo(options, rowValues, solution, basis);
          break;
        }
        case ReductionType::kForcingColumn: {
          ForcingColumn reduction;
          reductionValues.pop(colValues);
          reductionValues.pop(reduction);
          reduction.undo(options, colValues, solution, basis);
          break;
        }
        case ReductionType::kForcingColumnRemovedRow: {
          ForcingColumnRemovedRow reduction;
          reductionValues.pop(rowValues);
          reductionValues.pop(reduction);
          reduction.undo(options, rowValues, solution, basis);
          break;
        }
        case ReductionType::kDuplicateRow: {
          DuplicateRow reduction;
          reductionValues.pop(reduction);
          reduction.undo(options, solution, basis);
          break;
        }
        case ReductionType::kDuplicateColumn: {
          DuplicateColumn reduction;
          reductionValues.pop(reduction);
          reduction.undo(options, solution, basis);
          break;
        }
        case ReductionType::kSlackColSubstitution: {
          SlackColSubstitution reduction;
          reductionValues.pop(rowValues);
          reductionValues.pop(reduction);
          reduction.undo(options, rowValues, solution, basis);
          break;
        }
        case ReductionType::kParallelColAbsorb: {
          ParallelColAbsorb reduction;
          reductionValues.pop(reduction);
          break;
        }
      }
    }
#ifdef DEBUG_EXTRA
    // solution should not contain NaN or Inf
    assert(!containsNanOrInf(solution.col_value));
    // row values are not determined by postsolve
    // assert(!containsNanOrInf(solution.row_value));
    assert(!containsNanOrInf(solution.col_dual));
    assert(!containsNanOrInf(solution.row_dual));
#endif
  }

  size_t numReductions() const { return reductions.size(); }
  // Bytes of reduction data undo() reads back.
  size_t storedDataBytes() const {
    return reductionValues.getCurrentDataSize();
  }
};

}  // namespace presolve

#endif
