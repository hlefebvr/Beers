// The built-in simplex (HEkk) behind BeersSimplexSolver
// Available under the MIT License; see LICENSE.
#include "lp_data/HighsSimplex.h"

#include "beers/lp_iface/LpRouteTally.h"
#include "simplex/HApp.h"
#include "util/HighsUtils.h"

namespace {

// The nonbasic move of a nonbasic variable with the given bounds and
// basis status. A row's move is the opposite of a column's: the
// simplex works with the row's logical, whose sign is reversed.
int8_t nonbasicMove(const double lower, const double upper,
                    const HighsBasisStatus status, const bool column) {
  const int8_t up = column ? kNonbasicMoveUp : kNonbasicMoveDn;
  const int8_t down = column ? kNonbasicMoveDn : kNonbasicMoveUp;
  if (lower == upper) return kNonbasicMoveZe;
  if (!highs_isInfinity(-lower)) {
    // Boxed: the status says at which bound; else at the lower bound
    if (!highs_isInfinity(upper))
      return status == HighsBasisStatus::kLower ? up : down;
    return up;
  }
  // At the upper bound, or free
  if (!highs_isInfinity(upper)) return down;
  return kNonbasicMoveZe;
}

}  // namespace

HighsStatus HighsSimplex::solve(HighsLpSolverObject& solver_object,
                                BeersSimplexSolveKind /*kind*/) {
  assert(&solver_object.ekk_instance_ == &ekk_instance_);
  // Every built-in simplex solve is counted in the route tally (the
  // solving report's built-in simplex row).
  const HighsInt iterations_before =
      solver_object.highs_info_.simplex_iteration_count;
  const HighsStatus call_status = solveLpSimplex(solver_object);
  lpRouteTallyBuiltinSimplex(
      solver_object.highs_info_.simplex_iteration_count - iterations_before);
  return call_status;
}

void HighsSimplex::clear() { ekk_instance_.clear(); }

void HighsSimplex::invalidate() { ekk_instance_.invalidate(); }

void HighsSimplex::setLpName(const std::string& name) {
  ekk_instance_.lp_name_ = name;
}

bool HighsSimplex::pivotThresholdAfterSolve(double& threshold) const {
  if (!ekk_instance_.status_.initialised_for_solve) return false;
  threshold = ekk_instance_.info_.factor_pivot_threshold;
  return true;
}

void HighsSimplex::onAddCols(const HighsLp& lp, const HighsBasis& basis,
                             const HighsSparseMatrix& new_cols) {
  const HighsInt num_new_col = new_cols.num_col_;
  if (basis.useful && num_new_col > 0 && ekk_instance_.status_.has_basis) {
    // Extend the simplex basis by the new columns, nonbasic as in the
    // object's basis, and shift the logicals behind them
    SimplexBasis& simplex_basis = ekk_instance_.basis_;
    const HighsInt num_col = lp.num_col_ - num_new_col;
    const HighsInt num_row = lp.num_row_;
    const HighsInt new_num_tot = lp.num_col_ + num_row;
    simplex_basis.nonbasicFlag_.resize(new_num_tot);
    simplex_basis.nonbasicMove_.resize(new_num_tot);
    for (HighsInt iRow = num_row - 1; iRow >= 0; iRow--) {
      if (simplex_basis.basicIndex_[iRow] >= num_col)
        simplex_basis.basicIndex_[iRow] += num_new_col;
      simplex_basis.nonbasicFlag_[lp.num_col_ + iRow] =
          simplex_basis.nonbasicFlag_[num_col + iRow];
      simplex_basis.nonbasicMove_[lp.num_col_ + iRow] =
          simplex_basis.nonbasicMove_[num_col + iRow];
    }
    for (HighsInt iCol = num_col; iCol < lp.num_col_; iCol++) {
      simplex_basis.nonbasicFlag_[iCol] = kNonbasicFlagTrue;
      simplex_basis.nonbasicMove_[iCol] =
          nonbasicMove(lp.col_lower_[iCol], lp.col_upper_[iCol],
                       basis.col_status[iCol], true);
    }
  }
  ekk_instance_.addCols(lp, new_cols);
}

void HighsSimplex::onAddRows(const HighsLp& lp, const HighsBasis& basis,
                             const HighsSparseMatrix& new_rows) {
  const HighsInt num_new_row = new_rows.num_row_;
  if (basis.useful && num_new_row > 0 && ekk_instance_.status_.has_basis) {
    // Extend the simplex basis by the new rows' logicals, basic
    SimplexBasis& simplex_basis = ekk_instance_.basis_;
    const HighsInt num_row = lp.num_row_ - num_new_row;
    const HighsInt new_num_tot = lp.num_col_ + lp.num_row_;
    simplex_basis.nonbasicFlag_.resize(new_num_tot);
    simplex_basis.nonbasicMove_.resize(new_num_tot);
    simplex_basis.basicIndex_.resize(lp.num_row_);
    for (HighsInt iRow = num_row; iRow < lp.num_row_; iRow++) {
      simplex_basis.nonbasicFlag_[lp.num_col_ + iRow] = kNonbasicFlagFalse;
      simplex_basis.nonbasicMove_[lp.num_col_ + iRow] = 0;
      simplex_basis.basicIndex_[iRow] = lp.num_col_ + iRow;
    }
  }
  ekk_instance_.addRows(lp, new_rows);
}

void HighsSimplex::onDeleteCols(const HighsLp& /*lp*/,
                                const HighsIndexCollection& deleted) {
  ekk_instance_.deleteCols(deleted);
}

void HighsSimplex::onDeleteRows(const HighsLp& /*lp*/,
                                const HighsIndexCollection& deleted) {
  ekk_instance_.deleteRows(deleted);
}

void HighsSimplex::onChangeCosts(
    const HighsLp& /*lp*/, const HighsIndexCollection& /*changed*/) {
  ekk_instance_.updateStatus(LpAction::kNewCosts);
}

void HighsSimplex::onChangeColBounds(
    const HighsLp& lp, const HighsBasis& basis,
    const HighsIndexCollection& changed) {
  setNonbasicMoves(lp, basis, changed, true);
  ekk_instance_.updateStatus(LpAction::kNewBounds);
}

void HighsSimplex::onChangeRowBounds(
    const HighsLp& lp, const HighsBasis& basis,
    const HighsIndexCollection& changed) {
  setNonbasicMoves(lp, basis, changed, false);
  ekk_instance_.updateStatus(LpAction::kNewBounds);
}

void HighsSimplex::onChangeCoefficient(const HighsLp& /*lp*/,
                                       HighsInt /*row*/,
                                       HighsInt /*col*/,
                                       double /*value*/) {
  // Treated as if it were a new row
  ekk_instance_.updateStatus(LpAction::kNewRows);
}

void HighsSimplex::onScaleCol(const HighsLp& /*lp*/, HighsInt col,
                              double scale_value) {
  const HighsSimplexStatus& simplex_status = ekk_instance_.status_;
  if (simplex_status.initialised_for_solve && scale_value < 0 &&
      simplex_status.has_basis) {
    // Negative, so flip any nonbasic move
    std::vector<int8_t>& move = ekk_instance_.basis_.nonbasicMove_;
    if (move[col] == kNonbasicMoveUp) {
      move[col] = kNonbasicMoveDn;
    } else if (move[col] == kNonbasicMoveDn) {
      move[col] = kNonbasicMoveUp;
    }
  }
  ekk_instance_.updateStatus(LpAction::kScaledCol);
}

void HighsSimplex::onScaleRow(const HighsLp& lp, HighsInt row,
                              double scale_value) {
  const HighsSimplexStatus& simplex_status = ekk_instance_.status_;
  if (simplex_status.initialised_for_solve && scale_value < 0 &&
      simplex_status.has_basis) {
    // Negative, so flip any nonbasic move
    std::vector<int8_t>& move = ekk_instance_.basis_.nonbasicMove_;
    const HighsInt var = lp.num_col_ + row;
    if (move[var] == kNonbasicMoveUp) {
      move[var] = kNonbasicMoveDn;
    } else if (move[var] == kNonbasicMoveDn) {
      move[var] = kNonbasicMoveUp;
    }
  }
  ekk_instance_.updateStatus(LpAction::kScaledRow);
}

void HighsSimplex::onNewBasis() {
  // Clear any simplex basis
  ekk_instance_.updateStatus(LpAction::kNewBasis);
}

void HighsSimplex::setNonbasicMoves(const HighsLp& lp,
                                    const HighsBasis& basis,
                                    const HighsIndexCollection& changed,
                                    const bool columns) {
  if (!basis.valid || !ekk_instance_.status_.has_basis) return;
  SimplexBasis& simplex_basis = ekk_instance_.basis_;
  const HighsInt ix_dim = columns ? lp.num_col_ : lp.num_row_;
  const HighsInt var_offset = columns ? 0 : lp.num_col_;
  const std::vector<double>& lower = columns ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& upper = columns ? lp.col_upper_ : lp.row_upper_;
  const std::vector<HighsBasisStatus>& status =
      columns ? basis.col_status : basis.row_status;
  HighsInt from_k;
  HighsInt to_k;
  limits(changed, from_k, to_k);
  HighsInt set_from_ix;
  HighsInt set_to_ix;
  HighsInt ignore_from_ix;
  HighsInt ignore_to_ix = -1;
  HighsInt current_set_entry = 0;
  for (HighsInt k = from_k; k <= to_k; k++) {
    updateOutInIndex(changed, set_from_ix, set_to_ix, ignore_from_ix,
                     ignore_to_ix, current_set_entry);
    for (HighsInt ix = set_from_ix; ix <= set_to_ix; ix++) {
      if (status[ix] == HighsBasisStatus::kBasic) continue;
      simplex_basis.nonbasicFlag_[var_offset + ix] = kNonbasicFlagTrue;
      simplex_basis.nonbasicMove_[var_offset + ix] =
          nonbasicMove(lower[ix], upper[ix], status[ix], columns);
    }
    if (ignore_to_ix >= ix_dim - 1) break;
  }
}
