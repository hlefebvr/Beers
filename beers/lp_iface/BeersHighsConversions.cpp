// Available under the MIT License; see LICENSE.
// The conversions between the solver object's LP types and the engine's
// neutral ones (see BeersHighsConversions.h).
#include "beers/lp_iface/BeersHighsConversions.h"

#include <algorithm>
#include <cstddef>

namespace lp_iface_conversions {

const HighsSparseMatrix& colwiseMatrix(const HighsLp& lp,
                                       HighsSparseMatrix& scratch) {
  if (lp.a_matrix_.isColwise()) return lp.a_matrix_;
  scratch = lp.a_matrix_;
  // The LP's dimensions, as Highs::passModel takes them (the follower
  // recession check's row-wise LP leaves the matrix's own unset).
  scratch.num_col_ = lp.num_col_;
  scratch.num_row_ = lp.num_row_;
  scratch.ensureColwise();
  return scratch;
}

void lpModelOf(const HighsLp& from, LpModel& to) {
  HighsSparseMatrix colwise;
  const HighsSparseMatrix* matrix = &colwiseMatrix(from, colwise);
  to.num_col = LpIndex(from.num_col_);
  to.num_row = LpIndex(from.num_row_);
  to.sense = lpSense(from.sense_);
  to.offset = from.offset_;
  to.col_cost = from.col_cost_;
  to.col_lower = from.col_lower_;
  to.col_upper = from.col_upper_;
  to.row_lower = from.row_lower_;
  to.row_upper = from.row_upper_;
  to.a_start.assign(matrix->start_.begin(), matrix->start_.end());
  if (to.a_start.empty()) to.a_start.assign(1, 0);
  const size_t nnz = size_t(to.a_start.back());
  to.a_index.assign(matrix->index_.begin(),
                    matrix->index_.begin() +
                        std::min(nnz, matrix->index_.size()));
  to.a_value.assign(matrix->value_.begin(),
                    matrix->value_.begin() +
                        std::min(nnz, matrix->value_.size()));
}

void highsLpOf(const LpModel& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = objSense(from.sense);
  to.offset_ = from.offset;
  to.col_cost_ = from.col_cost;
  to.col_lower_ = from.col_lower;
  to.col_upper_ = from.col_upper;
  to.row_lower_ = from.row_lower;
  to.row_upper_ = from.row_upper;
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  to.a_matrix_.start_.assign(from.a_start.begin(), from.a_start.end());
  to.a_matrix_.index_.assign(from.a_index.begin(), from.a_index.end());
  to.a_matrix_.value_ = from.a_value;
}

void highsLpOf(LpModel&& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = objSense(from.sense);
  to.offset_ = from.offset;
  to.col_cost_.swap(from.col_cost);
  to.col_lower_.swap(from.col_lower);
  to.col_upper_.swap(from.col_upper);
  to.row_lower_.swap(from.row_lower);
  to.row_upper_.swap(from.row_upper);
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  to.a_matrix_.start_.swap(from.a_start);
  to.a_matrix_.index_.swap(from.a_index);
  to.a_matrix_.value_.swap(from.a_value);
  from.clear();
}

void basisFromObject(const HighsBasis& from, LpBasis& to) {
  to.valid = from.valid;
  to.exact = !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = lpBasisStatus(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = lpBasisStatus(from.row_status[i]);
  to.payload_source = BeersLpSource::kNone;
  to.payload_values.clear();
  to.payload_tags[0] = to.payload_tags[1] = -1;
}

void basisFromCaller(const HighsBasis& from, LpBasis& to) {
  to.clear();
  to.valid = from.valid || from.useful;
  to.exact = from.valid && !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); ++j)
    to.col_status[j] = lpBasisStatus(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); ++i)
    to.row_status[i] = lpBasisStatus(from.row_status[i]);
}

void basisToObject(const LpBasis& from, HighsBasis& to) {
  to.valid = from.valid;
  to.alien = !from.exact;
  // was_alien only feeds a developer log line in Highs::setBasis; an exact
  // basis from getBasis() after a solve has was_alien = false.
  to.was_alien = !from.exact;
  basisStatusesToObject(from, to);
}

void basisStatusesToObject(const LpBasis& from, HighsBasis& to) {
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = highsBasisStatus(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = highsBasisStatus(from.row_status[i]);
}

}  // namespace lp_iface_conversions
