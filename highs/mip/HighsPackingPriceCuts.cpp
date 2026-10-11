#include "mip/HighsPackingPriceCuts.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>

#include "io/HighsIO.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"

double packingPriceIncumbentUpperBound(double snapshot, double offset,
                                      double total_profit, double feastol) {
  if (!std::isfinite(snapshot) || snapshot >= kHighsInf ||
      !std::isfinite(offset) || !std::isfinite(total_profit) || total_profit < 0 ||
      !std::isfinite(feastol) || feastol < 0) return kHighsInf;
  const double infinity = std::numeric_limits<double>::infinity();
  const double upper = std::nextafter(snapshot + offset, infinity);
  if (!std::isfinite(upper) || upper >= kHighsInf || upper < 0) return kHighsInf;
  // Objective errors from bounded primal coordinates scale with the sum of
  // original profits. Keep that sum even when presolve drops all items.
  const double padding = 10 * feastol * (1 + std::abs(upper) + total_profit) +
      64 * std::numeric_limits<double>::epsilon() *
      (std::abs(snapshot) + std::abs(offset) + total_profit + 1);
  const double guarded = std::nextafter(upper + padding, infinity);
  return std::isfinite(guarded) && guarded < kHighsInf ? guarded : kHighsInf;
}

void HighsPackingPriceCuts::separateLpSolution(
    HighsLpRelaxation& relaxation, HighsLpAggregator& aggregator,
    HighsTransformedLp& transformed, HighsCutPool& cutpool) {
  (void)aggregator;
  (void)transformed;
  const HighsMipSolver& solver = relaxation.getMipSolver();
  if (solver.submip || !solver.mipdata_ ||
      !solver.options_mip_->mip_packing_price_bounds) return;
  const auto& data = solver.model_->bilevel_.packing_price;
  if (data.resources.empty() ||
      data.published_num_col != solver.model_->num_col_ ||
      data.mapped_generation != solver.mipdata_->numRestarts + 1 ||
      solver.model_->sense_ != ObjSense::kMinimize) return;

  // The passed pool is the per-worker pool of globally valid rows used by
  // HighsSeparation, not the LP relaxation's node-local cut pool. Refuse a
  // foreign delivery path rather than publishing a cutoff certificate there.
  if (&cutpool != &worker_->getCutPool()) return;
  if (cached_generation_ != data.mapped_generation ||
      emitted_cap_.size() != data.resources.size()) {
    emitted_cap_.assign(data.resources.size(), kHighsInf);
    cached_generation_ = data.mapped_generation;
    last_upper_ = kHighsInf;
  }

  // upper_bound starts at infinity; objective_bound initializes upper_limit
  // separately. A finite worker upper_bound is published from a certified
  // feasible incumbent, including the worker's independently checked candidate.
  // Never read the shared upper_bound, incumbent vector or lower_bound here:
  // other workers can update them while this separator runs.
  const double snapshot = worker_->upper_bound;
  if (!std::isfinite(snapshot) || snapshot >= kHighsInf) return;
  const double infinity = std::numeric_limits<double>::infinity();
  const double upper = std::nextafter(snapshot + solver.model_->offset_, infinity);
  if (!std::isfinite(upper) || upper >= kHighsInf || upper < 0 ||
      !(upper < last_upper_ - 1e-9 * std::max(1.0, std::abs(upper)))) return;
  double profit_sum = std::max(0.0, data.total_profit);
  for (const auto& resource : data.resources)
    profit_sum = std::max(profit_sum, resource.initial_cap * resource.capacity);
  if (!std::isfinite(profit_sum)) return;
  const double guarded_upper = packingPriceIncumbentUpperBound(
      snapshot, solver.model_->offset_, profit_sum, solver.mipdata_->feastol);
  if (guarded_upper >= kHighsInf) return;
  HighsInt added = 0;
  for (size_t i = 0; i < data.resources.size(); ++i) {
    const auto& resource = data.resources[i];
    const HighsInt column = resource.dual_col;
    if (column < 0 || column >= solver.model_->num_col_ ||
        solver.model_->col_lower_[column] < 0 ||
        !(std::isfinite(resource.capacity) && resource.capacity > 0) ||
        !(std::isfinite(resource.initial_cap) && resource.initial_cap > 0)) continue;
    const double cap = std::nextafter(guarded_upper / resource.capacity, infinity);
    const double installed = std::min(resource.initial_cap,
                                     solver.model_->col_upper_[column]);
    if (!std::isfinite(cap) || cap >= kHighsInf ||
        !(cap < installed - 1e-9 * std::max(1.0, std::abs(installed))) ||
        !(cap < emitted_cap_[i] - 1e-9 * std::max(1.0, std::abs(cap)))) continue;
    HighsInt index = column;
    double coefficient = 1;
    const HighsInt row = cutpool.addCut(solver, &index, &coefficient, 1, cap,
                                      HighsCutSense::kLe, false,
                                      /*propagate=*/false,
                                      /*extractCliques=*/false);
    emitted_cap_[i] = cap;
    if (row >= 0) ++added;
  }
  last_upper_ = upper;
  const char* verbose = std::getenv("HBS_VERBOSE");
  if (added && verbose && std::atoi(verbose) != 0)
    highsLogUser(solver.options_mip_->log_options, HighsLogType::kInfo,
                 "[packing-price-bounds] incumbent %.12g: %d global "
                 "resource cap cuts emitted\n", upper, (int)added);
}
