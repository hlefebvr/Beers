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
