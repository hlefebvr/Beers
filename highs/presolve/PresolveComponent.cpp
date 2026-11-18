/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file PresolveComponent.cpp
 * @brief The HiGHS class
 */

#include "presolve/PresolveComponent.h"

#include "presolve/HPresolve.h"

HighsStatus PresolveComponent::init(const HighsLp& lp, HighsTimer& timer,
                                    bool mip) {
  data_.postSolveStack.initializeIndexMaps(lp.num_row_, lp.num_col_);
  data_.reduced_lp_ = lp;
  // The copied LP is about to have its matrix values rewritten in place by
  // presolve; a scale-space value cache copied from the incumbent would then
  // describe the PRE-reduction matrix, and an nnz-preserving reduction would
  // let applyScale swap the stale array back in.  Invalidate it here.
  data_.reduced_lp_.scale_space_value_cache_valid_ = false;
  data_.reduced_lp_.scale_space_value_cache_.clear();
  this->timer = &timer;
  return HighsStatus::kOk;
}

void PresolveComponent::negateReducedLpColDuals() {
  for (HighsInt col = 0; col < data_.reduced_lp_.num_col_; col++)
    data_.recovered_solution_.col_dual[col] =
        -data_.recovered_solution_.col_dual[col];
  return;
}

HighsPresolveStatus PresolveComponent::run() {
  presolve::HPresolve presolve;
  // an out-of-memory return books no edits of a previous run
  matrix_edits = 0;
  if (!presolve.okSetInput(data_.reduced_lp_, *options_,
                           options_->presolve_reduction_limit, timer)) {
    presolve_status_ = HighsPresolveStatus::kOutOfMemory;
    return presolve_status_;
  }

  presolve.setMatrixEditLimit(matrix_edit_limit);
  presolve.run(data_.postSolveStack);
  matrix_edits = presolve.matrixEdits();
  data_.presolve_log_ = presolve.getPresolveLog();
  presolve_status_ = presolve.getPresolveStatus();
  return presolve_status_;
}

void PresolveComponent::clear() { data_.clear(); }
