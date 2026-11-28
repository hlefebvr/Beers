// The built-in simplex (HEkk) behind BeersSimplexSolver
// Available under the MIT License; see LICENSE.
#include "lp_data/HighsSimplex.h"

#include "Highs.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "lp_data/HighsRanging.h"
#include "lp_data/HighsSolution.h"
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

HighsStatus HighsSimplex::resolve(BeersSimplexResolveState& state,
                                  const BeersSimplexRequest& request) {
  // The built-in's wrapper is the object's own skeleton: its limits are
  // in the options, and every part of its answer is written.
  resolve_count_++;
  last_request_ = request;
  last_direct_path_admissible_ = state.direct_path_admissible;
  return request.entry == BeersSimplexEntry::kRun ? state.highs.run()
                                                  : state.highs.optimizeLp();
}

void HighsSimplex::exportParts(uint8_t /*parts*/, HighsSolution& /*solution*/,
                               HighsBasis& /*basis*/) {
  export_count_++;
  assert(false);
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

void HighsSimplex::onChangeCosts(const HighsLp& /*lp*/,
                                 const HighsIndexCollection& /*changed*/,
                                 const HighsInt* /*order*/) {
  ekk_instance_.updateStatus(LpAction::kNewCosts);
}

void HighsSimplex::onChangeColBounds(const HighsLp& lp,
                                     const HighsBasis& basis,
                                     const HighsIndexCollection& changed,
                                     const HighsInt* /*order*/) {
  setNonbasicMoves(lp, basis, changed, true);
  ekk_instance_.updateStatus(LpAction::kNewBounds);
}

void HighsSimplex::onChangeRowBounds(const HighsLp& lp,
                                     const HighsBasis& basis,
                                     const HighsIndexCollection& changed,
                                     const HighsInt* /*order*/) {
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

// The built-in's basis install and factor (declared in HighsSolution.h,
// where solveLpSimplex finds it)
HighsStatus formSimplexLpBasisAndFactorReturn(
    const HighsStatus return_status, HighsLpSolverObject& solver_object) {
  HighsLp& lp = solver_object.lp_;
  HighsLp& ekk_lp = solver_object.ekk_instance_.lp_;
  if (lp.is_moved_) lp.moveBackLpAndUnapplyScaling(ekk_lp);
  return return_status;
}

HighsStatus formSimplexLpBasisAndFactor(HighsLpSolverObject& solver_object,
                                        const bool only_from_known_basis) {
  // Ideally, forms a SimplexBasis from the HighsBasis in the
  // HighsLpSolverObject
  //
  // If only_from_known_basis is true and
  // initialiseSimplexLpBasisAndFactor finds that there is no simplex
  // basis, then its error return is passed down
  //
  // If only_from_known_basis is false, then the basis is completed
  // with logicals if it is rank deficient (from singularity or being
  // incomplete)
  //
  HighsStatus return_status = HighsStatus::kOk;
  HighsStatus call_status;
  HighsLp& lp = solver_object.lp_;
  HighsBasis& basis = solver_object.basis_;
  HighsOptions& options = solver_object.options_;
  HEkk& ekk_instance = solver_object.ekk_instance_;
  HighsSimplexStatus& ekk_status = ekk_instance.status_;
  lp.ensureColwise();
  const bool passed_scaled = lp.is_scaled_;
  // Consider scaling the LP
  if (!passed_scaled) considerScaling(options, lp);
  const bool check_basis = basis.alien || (!basis.valid && basis.useful);
  if (check_basis) {
    // The basis needs to be checked for rank deficiency, and possibly
    // completed if it is rectangular
    //
    // If it's not valid but useful, but not alien,
    // accommodateAlienBasis will assert, so make the basis alien
    basis.alien = true;
    assert(!only_from_known_basis);
    accommodateAlienBasis(solver_object);
    basis.alien = false;
    // Unapply any scaling used only for factorization to check and
    // complete the basis
    if (!passed_scaled) lp.unapplyScale();
    // Check that any scaling the LP arrived with has not been removed
    assert(lp.is_scaled_ == passed_scaled);
    return HighsStatus::kOk;
  }
  // Move the HighsLpSolverObject's LP to EKK
  ekk_instance.moveLp(solver_object);
  if (!ekk_status.has_basis) {
    // The Ekk instance has no simplex basis, so pass the HiGHS basis
    HighsStatus call_status = ekk_instance.setBasis(basis);
    return_status = interpretCallStatus(options.log_options, call_status,
                                        return_status, "setBasis");
    if (return_status == HighsStatus::kError)
      return formSimplexLpBasisAndFactorReturn(return_status, solver_object);
  }
  // Now form the invert
  assert(ekk_status.has_basis);
  call_status =
      ekk_instance.initialiseSimplexLpBasisAndFactor(only_from_known_basis);
  // If the current basis cannot be inverted, return an error
  if (call_status != HighsStatus::kOk)
    return formSimplexLpBasisAndFactorReturn(HighsStatus::kError,
                                             solver_object);
  // Once the invert is formed, move back the LP and remove any scaling.
  return formSimplexLpBasisAndFactorReturn(HighsStatus::kOk, solver_object);
}

HighsStatus HighsSimplex::formBasisAndFactor(HighsLpSolverObject& solver_object,
                                             bool only_from_known_basis) {
  assert(&solver_object.ekk_instance_ == &ekk_instance_);
  return formSimplexLpBasisAndFactor(solver_object, only_from_known_basis);
}

bool HighsSimplex::hasInvert() const {
  return ekk_instance_.status_.has_invert;
}

const HighsInt* HighsSimplex::basicIndex() const {
  assert(ekk_instance_.status_.has_invert);
  return ekk_instance_.basis_.basicIndex_.data();
}

bool HighsSimplex::isNonbasic(HighsInt var) const {
  return ekk_instance_.basis_.nonbasicFlag_[var] == kNonbasicFlagTrue;
}

void HighsSimplex::basisSolve(const HighsLp& lp, HVector& vector,
                              bool transpose) {
  // The simplex NLA may need the pointer to its LP to be refreshed so
  // that it can use its scale factors
  ekk_instance_.setNlaPointersForLpAndScale(lp);
  const double expected_density = 1;
  if (transpose) {
    ekk_instance_.btran(vector, expected_density);
  } else {
    ekk_instance_.ftran(vector, expected_density);
  }
}

void HighsSimplex::basisInverseRow(const HighsLp& lp, HighsInt row,
                                   double value, HVector& row_ep) {
  ekk_instance_.setNlaPointersForLpAndScale(lp);
  row_ep.clear();
  row_ep.count = 1;
  row_ep.index[0] = row;
  row_ep.array[row] = value;
  row_ep.packFlag = true;
  ekk_instance_.btran(row_ep, ekk_instance_.info_.row_ep_density);
}

double HighsSimplex::basisCondition(const HighsLp& lp, bool exact,
                                    bool report) const {
  return ekk_instance_.computeBasisCondition(lp, exact, report);
}

HighsRayRecord& HighsSimplex::dualRayRecord() {
  return ekk_instance_.dual_ray_record_;
}

HighsRayRecord& HighsSimplex::primalRayRecord() {
  return ekk_instance_.primal_ray_record_;
}

void HighsSimplex::clearRayRecords() { ekk_instance_.clearRayRecords(); }

bool HighsSimplex::hasIterateToGet() const {
  return ekk_instance_.status_.initialised_for_new_lp;
}

void HighsSimplex::putIterate() { ekk_instance_.putIterate(); }

HighsStatus HighsSimplex::getIterate(HighsLp& lp, HighsBasis& basis) {
  HighsStatus call_status = ekk_instance_.getIterate();
  if (call_status != HighsStatus::kOk) return call_status;
  basis = ekk_instance_.getHighsBasis(lp);
  return HighsStatus::kOk;
}

const double* HighsSimplex::dualEdgeWeights() const {
  return ekk_instance_.status_.has_dual_steepest_edge_weights
             ? ekk_instance_.dual_edge_weight_.data()
             : nullptr;
}

const std::vector<double>& HighsSimplex::primalPhase1Dual() const {
  return ekk_instance_.primal_phase1_dual_;
}

const HotStart& HighsSimplex::hotStart() const {
  return ekk_instance_.hot_start_;
}

HighsStatus HighsSimplex::ranging(HighsLpSolverObject& solver_object,
                                  HighsRanging& ranging) {
  return getRangingData(ranging, solver_object, ekk_instance_);
}

double HighsSimplex::cumulativeSyntheticTick() const {
  return ekk_instance_.cumulativeSyntheticTick();
}

double HighsSimplex::cumulativeBuildSyntheticTick() const {
  return ekk_instance_.cumulativeBuildSyntheticTick();
}

double HighsSimplex::cumulativeScanWork() const {
  return ekk_instance_.cumulativeScanWork();
}

const HighsSimplexStats& HighsSimplex::stats() const {
  return ekk_instance_.getSimplexStats();
}

void HighsSimplex::reportStats(FILE* file) const {
  ekk_instance_.reportSimplexStats(file);
}

bool HighsSimplex::retainedDataOk(const HighsLp& lp) const {
  return ekk_instance_.debugRetainedDataOk(lp) !=
         HighsDebugStatus::kLogicalError;
}

bool HighsSimplex::factorRowCompatible(HighsInt num_row) const {
  return !ekk_instance_.status_.has_nla ||
         ekk_instance_.lpFactorRowCompatible(num_row);
}

void HighsSimplex::dualRaySparse(const HighsLp& lp, HVector& row_ep) {
  const HighsRayRecord& dual_ray = ekk_instance_.dual_ray_record_;
  basisInverseRow(lp, dual_ray.index, dual_ray.sign, row_ep);
}

namespace {
HighsStatus engineUnregistered(const HighsOptions& options) {
  highsLogUser(options.log_options, HighsLogType::kError,
               "bilevel_simplex_solver = beers-lp, but no Beers LP engine is "
               "registered with this library: no simplex solve\n");
  return HighsStatus::kError;
}
}  // namespace

HighsStatus BeersSimplexUnregistered::solve(HighsLpSolverObject& solver_object,
                                            BeersSimplexSolveKind /*kind*/) {
  solver_object.model_status_ = HighsModelStatus::kSolveError;
  return engineUnregistered(solver_object.options_);
}

HighsStatus BeersSimplexUnregistered::resolve(
    BeersSimplexResolveState& state, const BeersSimplexRequest& request) {
  // The skeleton reaches solve(), which fails; a direct answer is never
  // offered (mayAnswerDirectly is the built-in's: false)
  return HighsSimplex::resolve(state, request);
}

HighsStatus BeersSimplexUnregistered::formBasisAndFactor(
    HighsLpSolverObject& solver_object, bool /*only_from_known_basis*/) {
  return engineUnregistered(solver_object.options_);
}
