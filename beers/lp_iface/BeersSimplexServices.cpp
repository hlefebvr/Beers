// The services of BeersSimplex beyond its solves (see BeersSimplex.h):
// what the object reads of an optimal basis after a solve.
// Available under the MIT License; see LICENSE.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "Highs.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "lp_data/HighsLpSolverObject.h"
#include "lp_data/HighsRanging.h"

// Ranging of the object's optimal basis. The computation is the object's
// own (computeRangingData); what it needs of the simplex is the basis in
// the built-in's variable convention and solves with its basis matrix,
// which the engine's factor of that basis gives. The values and duals
// are the object's solution: nonbasic variables are placed exactly at the
// bound their status names, as the built-in holds them, basic ones take
// the solution's values.
HighsStatus BeersSimplex::ranging(HighsLpSolverObject& solver_object,
                                  HighsRanging& ranging) {
  ranging.clear();
  const HighsLogOptions& log_options = solver_object.options_.log_options;
  if (solver_object.model_status_ != HighsModelStatus::kOptimal) {
    highsLogUser(log_options, HighsLogType::kError,
                 "Cannot get ranging without an optimal solution\n");
    return HighsStatus::kError;
  }
  // The ranging of the LP's basis says nothing about a QP's optimum (the
  // built-in holds no simplex instance after a QP solve and refuses too)
  if (highs_ && highs_->getModel().isQp()) {
    highsLogUser(log_options, HighsLogType::kError,
                 "Cannot determine ranging information for QP\n");
    return HighsStatus::kError;
  }
  const HighsLp& lp = solver_object.lp_;
  const HighsBasis& basis = solver_object.basis_;
  const HighsSolution& solution = solver_object.solution_;
  const HighsInt num_col = lp.num_col_, num_row = lp.num_row_;
  const size_t n = size_t(num_col), m = size_t(num_row);
  if (!basis.valid || basis.col_status.size() != n ||
      basis.row_status.size() != m || !solution.value_valid ||
      !solution.dual_valid || solution.col_value.size() != n ||
      solution.row_value.size() != m || solution.col_dual.size() != n ||
      solution.row_dual.size() != m) {
    highsLogUser(log_options, HighsLogType::kError,
                 "Cannot get ranging without a valid basis and solution\n");
    return HighsStatus::kError;
  }
  // The engine's factor of this basis of this LP. Ranging reads of the
  // factor only its basic set (the nonbasic sides come from the object's
  // statuses below), so the engine's own state serves when it has the
  // same basic variables; otherwise the basis is installed. The install
  // takes it as a start the factor may complete (a basis handed over from
  // another solver, for one, may put a fixed nonbasic column on the other
  // bound than the engine's convention), and a basic set the factor had
  // to change is refused.
  auto sameBasicSet = [&]() {
    if (!ownInvert() || loaded_lp_ != &lp) return false;
    const std::vector<int32_t>& head = ds_->basicHeader();
    if (head.size() != m) return false;
    HighsInt basic = 0;
    for (size_t j = 0; j < n; ++j)
      basic += basis.col_status[j] == HighsBasisStatus::kBasic;
    for (size_t i = 0; i < m; ++i)
      basic += basis.row_status[i] == HighsBasisStatus::kBasic;
    if (basic != num_row) return false;
    for (const int32_t v : head) {
      const HighsBasisStatus status = size_t(v) < n
                                          ? basis.col_status[size_t(v)]
                                          : basis.row_status[size_t(v) - n];
      if (status != HighsBasisStatus::kBasic) return false;
    }
    return true;
  };
  if (!sameBasicSet()) {
    HighsBasis install = basis;
    install.alien = true;
    if (installBasis(lp, solver_object.options_, install) !=
            HighsStatus::kOk ||
        !sameBasicSet()) {
      highsLogUser(log_options, HighsLogType::kError,
                   "Cannot get ranging: the basis could not be factored\n");
      return HighsStatus::kError;
    }
    // The next solve starts from the object's basis, not from the
    // installed statuses, unless they are the same
    if (!basisIsEngineState(basis)) basis_replaced_ = true;
  }
  const std::vector<int32_t>& head = ds_->basicHeader();

  const double sense = lp.sense_ == ObjSense::kMaximize ? -1.0 : 1.0;
  const size_t total = n + m;
  std::vector<double> value(total), dual(total), cost(total, 0.0),
      lower(total), upper(total);
  std::vector<int8_t> nonbasic_flag(total), nonbasic_move(total, 0);
  // A nonbasic variable at the bound its status names (the built-in's
  // nonbasic moves: +1 at the lower bound, -1 at the upper, 0 fixed or
  // free); the logical of a row at its lower activity sits at its own
  // upper bound
  auto place = [&](size_t v, HighsBasisStatus status, bool logical) {
    const double lo = lower[v], up = upper[v];
    if (lo == up) {
      value[v] = lo;
      return;
    }
    const bool at_lower =
        logical ? status == HighsBasisStatus::kUpper
                : status == HighsBasisStatus::kLower;
    const bool at_upper =
        logical ? status == HighsBasisStatus::kLower
                : status == HighsBasisStatus::kUpper;
    if (at_lower && lo > -kHighsInf) {
      value[v] = lo;
      nonbasic_move[v] = 1;
    } else if (at_upper && up < kHighsInf) {
      value[v] = up;
      nonbasic_move[v] = -1;
    } else if (lo > -kHighsInf) {
      value[v] = lo;
      nonbasic_move[v] = 1;
    } else if (up < kHighsInf) {
      value[v] = up;
      nonbasic_move[v] = -1;
    } else {
      value[v] = 0;
    }
  };
  for (size_t j = 0; j < n; ++j) {
    lower[j] = lp.col_lower_[j];
    upper[j] = lp.col_upper_[j];
    cost[j] = sense * lp.col_cost_[j];
    const HighsBasisStatus status = basis.col_status[j];
    if (status == HighsBasisStatus::kBasic) {
      nonbasic_flag[j] = 0;
      value[j] = solution.col_value[j];
      dual[j] = 0;
    } else {
      nonbasic_flag[j] = 1;
      place(j, status, false);
      dual[j] = sense * solution.col_dual[j];
    }
  }
  for (size_t i = 0; i < m; ++i) {
    const size_t v = n + i;
    lower[v] = -lp.row_upper_[i];
    upper[v] = -lp.row_lower_[i];
    const HighsBasisStatus status = basis.row_status[i];
    if (status == HighsBasisStatus::kBasic) {
      nonbasic_flag[v] = 0;
      value[v] = -solution.row_value[i];
      dual[v] = 0;
    } else {
      nonbasic_flag[v] = 1;
      place(v, status, true);
      dual[v] = -sense * solution.row_dual[i];
    }
  }
  std::vector<HighsInt> basic_index(m);
  std::vector<double> base_value(m), base_lower(m), base_upper(m);
  for (size_t r = 0; r < m; ++r) {
    const size_t v = size_t(head[r]);
    basic_index[r] = HighsInt(v);
    base_value[r] = value[v];
    base_lower[r] = lower[v];
    base_upper[r] = upper[v];
  }

  BeersRangingBasis ranging_basis;
  ranging_basis.value = &value;
  ranging_basis.dual = &dual;
  ranging_basis.cost = &cost;
  ranging_basis.lower = &lower;
  ranging_basis.upper = &upper;
  ranging_basis.nonbasic_flag = &nonbasic_flag;
  ranging_basis.nonbasic_move = &nonbasic_move;
  ranging_basis.base_value = &base_value;
  ranging_basis.base_lower = &base_lower;
  ranging_basis.base_upper = &base_upper;
  ranging_basis.basic_index = &basic_index;
  // B^-1 of the object's basis matrix (logical columns +e_i), in the
  // LP's units
  ranging_basis.ftran = [this, &lp](HVector& column) {
    basisSolve(lp, column, false);
  };
  computeRangingData(ranging, lp,
                     solver_object.highs_info_.objective_function_value,
                     ranging_basis);
  if (solver_object.options_.log_dev_level)
    writeRangingFile(stdout, lp,
                     solver_object.highs_info_.objective_function_value,
                     basis, solution, ranging, kSolutionStylePretty);
  return HighsStatus::kOk;
}

double BeersSimplex::routesBasisCondition(const HighsLp& lp) const {
  const HighsInt num_col = lp.num_col_, num_row = lp.num_row_;
  if (num_row == 0) return 1;
  const LpIndex* head = routes_->basicHeader();
  if (!head) return kHighsInf;
  // ||B||_1 of the object's basis matrix (logical columns +e_i)
  double norm_b = 0;
  for (HighsInt r = 0; r < num_row; ++r) {
    const HighsInt v = HighsInt(head[r]);
    double c_norm = 1;
    if (v < num_col) {
      c_norm = 0;
      for (HighsInt e = lp.a_matrix_.start_[v]; e < lp.a_matrix_.start_[v + 1];
           ++e)
        c_norm += std::fabs(lp.a_matrix_.value_[size_t(e)]);
    }
    norm_b = std::max(norm_b, c_norm);
  }
  // ||B^-1||_1: the largest column sum, accumulated over the rows
  const size_t m = size_t(num_row);
  std::vector<double> row(m), column_sum(m, 0.0);
  for (HighsInt r = 0; r < num_row; ++r) {
    LpReturn status = LpReturn::kOk;
    if (!routes_->basisInverseRowDense(LpIndex(r), row.data(), status) ||
        status != LpReturn::kOk)
      return kHighsInf;
    for (size_t i = 0; i < m; ++i) column_sum[i] += std::fabs(row[i]);
  }
  return norm_b * *std::max_element(column_sum.begin(), column_sum.end());
}

// The statistics record of the last solve, as the built-in keeps it of
// each simplex solve: valid, its iterations, its factor builds, the fill
// of the last build (entries of L and U and the pivots) and the entries of
// the basis matrix at the last build. The engine measures no densities of
// its solves; those stay 0 (as initialised). Called at every work charge,
// which is at the end of every engine solve of this implementation (and
// at its polls): the
// first charge of a solve takes as its base the totals of the solve
// before, which no engine work separates from it but basis installs,
// whose builds count to the next solve. The routes' answers are solves of
// the routes' own engines and are not in the record.
void BeersSimplex::noteSolveStats() {
  StatsTotals now;
  // Dual and primal iterations (primal phase 1 counts with the primal)
  now.iterations = int64_t(ds_->counters().iterations) +
                   int64_t(ds_->counters().primalIterations);
  now.builds = int64_t(ds_->factor().refactorBuilds());
  if (stats_engine_ != ds_->serial()) {
    // A new engine (the old one was dropped): its totals start at 0
    stats_engine_ = ds_->serial();
    stats_seen_ = StatsTotals();
    stats_key_ = -1;
  }
  const int64_t key = counts_.solves + counts_.direct;
  if (key != stats_key_) {
    stats_key_ = key;
    stats_base_ = stats_seen_;
  }
  // The basis matrix entries are those of the last build: counted again
  // only when there was one (a poll charges once per iteration)
  const bool built = now.builds != stats_seen_.builds || !stats_.valid;
  stats_seen_ = now;
  stats_.valid = true;
  stats_.iteration_count = HighsInt(now.iterations - stats_base_.iterations);
  stats_.num_invert = HighsInt(now.builds - stats_base_.builds);
  stats_.last_invert_num_el = HighsInt(ds_->factor().lastRefactorFill());
  if (!built) return;
  double entries = 0;
  if (loaded_lp_ && loaded_lp_->a_matrix_.isColwise()) {
    const HighsLp& lp = *loaded_lp_;
    for (const int32_t v : ds_->basicHeader())
      entries += v < int32_t(lp.num_col_)
                     ? double(lp.a_matrix_.start_[size_t(v) + 1] -
                              lp.a_matrix_.start_[size_t(v)])
                     : 1.0;
  }
  stats_.last_factored_basis_num_el = HighsInt(entries);
}

// The dual steepest-edge weights of the factor the other services serve
// (as hasInvert and basicIndex: the routes' live state while they hold
// one, else the engine's own state), by basis position. They are the
// engine's weights as its last solve left them: in the engine's scaled
// units (power-of-two equilibration of its own), exact or updated as its
// weight rule keeps them, as the built-in's weights are its own scaled
// ones.
const double* BeersSimplex::dualEdgeWeights() const {
  const double* weights = nullptr;
  if (routes_ && routes_->dualEdgeWeights(weights)) return weights;
  if (!ownInvert()) return nullptr;
  const beers::lp::DualState& state = ds_->state();
  return state.valid && state.w.size() == ds_->basicHeader().size()
             ? state.w.data()
             : nullptr;
}
