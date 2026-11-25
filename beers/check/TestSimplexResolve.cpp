// The object's warm re-solve entry (Highs::resolve) under the built-in
// simplex: an edit / re-solve sequence gives exactly what run() or
// optimizeLp() give on a twin object, field by field, including the
// work clocks, and the request's own limits do not reach the built-in.
// Available under the MIT License; see LICENSE.
#include <cmath>
#include <string>
#include <vector>

#include "HCheckConfig.h"
#include "Highs.h"
#include "catch.hpp"
#include "parallel/HighsParallel.h"

namespace {

void requireSameState(const Highs& reference, const Highs& candidate,
                      HighsStatus reference_call, HighsStatus candidate_call,
                      const std::string& step) {
  INFO("step " << step);
  REQUIRE(reference_call == candidate_call);
  REQUIRE(reference.getModelStatus() == candidate.getModelStatus());
  const HighsInfo& a = reference.getInfo();
  const HighsInfo& b = candidate.getInfo();
  REQUIRE(a.valid == b.valid);
  REQUIRE(a.simplex_iteration_count == b.simplex_iteration_count);
  REQUIRE(a.ipm_iteration_count == b.ipm_iteration_count);
  REQUIRE(a.crossover_iteration_count == b.crossover_iteration_count);
  REQUIRE(a.pdlp_iteration_count == b.pdlp_iteration_count);
  REQUIRE(a.qp_iteration_count == b.qp_iteration_count);
  REQUIRE(a.primal_solution_status == b.primal_solution_status);
  REQUIRE(a.dual_solution_status == b.dual_solution_status);
  REQUIRE(a.basis_validity == b.basis_validity);
  // Bitwise: the same arithmetic in the same order
  REQUIRE(a.objective_function_value == b.objective_function_value);
  REQUIRE(a.num_primal_infeasibilities == b.num_primal_infeasibilities);
  REQUIRE(a.max_primal_infeasibility == b.max_primal_infeasibility);
  REQUIRE(a.sum_primal_infeasibilities == b.sum_primal_infeasibilities);
  REQUIRE(a.num_dual_infeasibilities == b.num_dual_infeasibilities);
  REQUIRE(a.max_dual_infeasibility == b.max_dual_infeasibility);
  REQUIRE(a.sum_dual_infeasibilities == b.sum_dual_infeasibilities);
  const HighsSolution& x = reference.getSolution();
  const HighsSolution& y = candidate.getSolution();
  REQUIRE(x.value_valid == y.value_valid);
  REQUIRE(x.dual_valid == y.dual_valid);
  REQUIRE(x.col_value == y.col_value);
  REQUIRE(x.row_value == y.row_value);
  REQUIRE(x.col_dual == y.col_dual);
  REQUIRE(x.row_dual == y.row_dual);
  const HighsBasis& p = reference.getBasis();
  const HighsBasis& q = candidate.getBasis();
  REQUIRE(p.valid == q.valid);
  REQUIRE(p.alien == q.alien);
  REQUIRE(p.useful == q.useful);
  REQUIRE(p.was_alien == q.was_alien);
  REQUIRE(p.col_status == q.col_status);
  REQUIRE(p.row_status == q.row_status);
  REQUIRE(reference.cumulativeSyntheticTick() ==
          candidate.cumulativeSyntheticTick());
  REQUIRE(reference.cumulativeBuildSyntheticTick() ==
          candidate.cumulativeBuildSyntheticTick());
  REQUIRE(reference.cumulativeScanWork() == candidate.cumulativeScanWork());
}

// Both objects get every edit; reference solves through the entry the
// request names, candidate through resolve(request).
struct Twin {
  Highs reference;
  Highs candidate;
  BeersSimplexRequest request;
  HighsProfiling reference_profiling;
  HighsProfiling candidate_profiling;

  template <typename Edit>
  void both(Edit edit) {
    edit(reference);
    edit(candidate);
  }

  void solve(const std::string& step) {
    const HighsStatus reference_call =
        request.entry == BeersSimplexEntry::kRun ? reference.run()
                                                 : reference.optimizeLp();
    const HighsStatus candidate_call = candidate.resolve(request);
    requireSameState(reference, candidate, reference_call, candidate_call,
                     step);
  }
};

// Halve column j's range towards its current value, or fix it at a bound
void tighten(Highs& h, const HighsInt j) {
  const double lo = h.getLp().col_lower_[j];
  const double up = h.getLp().col_upper_[j];
  const double x =
      h.getSolution().value_valid ? h.getSolution().col_value[j] : 0.0;
  double new_lo = lo;
  double new_up = up;
  if (std::isfinite(lo) && x > lo + 1e-6) {
    new_up = lo + 0.5 * (x - lo);
  } else if (std::isfinite(up) && x < up - 1e-6) {
    new_lo = up - 0.5 * (up - x);
  } else {
    new_up = std::isfinite(lo) ? lo : (std::isfinite(up) ? up : 0.0);
    new_lo = new_up;
  }
  h.changeColBounds(j, new_lo, new_up);
}

void runSequence(const std::string& model, const BeersSimplexEntry entry,
                 const bool request_limits) {
  INFO("model " << model << ", entry " << int(entry) << ", request limits "
                << request_limits);
  Twin twin;
  twin.request.entry = entry;
  if (request_limits) {
    // Limits a lean implementation would take from the request; the
    // built-in takes its limits from the options only
    twin.request.iteration_limit = 1;
    twin.request.time_limit = 0;
    twin.request.work_limit = 0;
    twin.request.objective_cutoff = -kHighsInf;
    twin.request.hints = ~0u;
  }
  const std::string file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  twin.both([&](Highs& h) {
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    h.setOptionValue("threads", 1);
    h.setOptionValue("solver", "simplex");
    REQUIRE(h.readModel(file) != HighsStatus::kError);
  });
  if (entry == BeersSimplexEntry::kOptimizeLp) {
    // optimizeLp() needs the caller's task scheduler and profiling
    highs::parallel::initialize_scheduler();
    twin.reference.initializeSingleThreadedProfiling(
        &twin.reference_profiling);
    twin.candidate.initializeSingleThreadedProfiling(
        &twin.candidate_profiling);
  }
  twin.solve("cold");
  const HighsInt n = twin.reference.getLp().num_col_;
  for (int k = 1; k <= 4; ++k) {
    const HighsInt j = HighsInt((37 * k) % n);
    twin.both([&](Highs& h) { tighten(h, j); });
    twin.solve("bound " + std::to_string(k));
  }
  twin.both([&](Highs& h) {
    h.setOptionValue("objective_bound",
                     h.getInfo().objective_function_value + 1e-7);
    tighten(h, HighsInt((29 * n) / 31 % n));
  });
  twin.solve("cutoff");
  twin.both([&](Highs& h) { h.setOptionValue("objective_bound", kHighsInf); });
  twin.solve("uncut");
  twin.both(
      [&](Highs& h) { h.changeColCost(0, h.getLp().col_cost_[0] + 1.0); });
  twin.solve("cost");
  twin.both([&](Highs& h) {
    const HighsInt len = n < 5 ? n : 5;
    std::vector<HighsInt> index(len);
    std::vector<double> value(len, 1.0);
    double activity = 0;
    for (HighsInt c = 0; c < len; ++c) {
      index[c] = c;
      activity += h.getSolution().col_value[c];
    }
    h.addRow(-kHighsInf, activity - 1e-3 * std::fabs(activity) - 1e-3, len,
             index.data(), value.data());
  });
  twin.solve("add row");
  twin.both([&](Highs& h) {
    const HighsBasis basis = h.getBasis();
    const HighsInt j = HighsInt((11 * n) / 13 % n);
    h.changeColBounds(j, h.getLp().col_lower_[j] - 1.0,
                      h.getLp().col_upper_[j]);
    h.setBasis(basis);
  });
  twin.solve("set basis");
  twin.both([&](Highs& h) {
    h.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
    h.changeColCost(0, h.getLp().col_cost_[0] - 1.0);
  });
  twin.solve("primal");
  twin.both([&](Highs& h) {
    h.setOptionValue("simplex_strategy", kSimplexStrategyDual);
    h.setOptionValue("simplex_iteration_limit", 3);
    h.deleteRows(h.getLp().num_row_ - 1, h.getLp().num_row_ - 1);
  });
  twin.solve("delete row, iteration limit");
  twin.both([&](Highs& h) {
    h.setOptionValue("simplex_iteration_limit", kHighsIInf);
    h.clearSolver();
  });
  twin.solve("cold again");
}

}  // namespace

TEST_CASE("simplex-resolve-matches-run", "[highs_simplex_resolve]") {
  for (const char* model : {"adlittle", "etamacro", "shell"})
    for (const bool limits : {false, true})
      runSequence(model, BeersSimplexEntry::kRun, limits);
}

TEST_CASE("simplex-resolve-matches-optimizelp", "[highs_simplex_resolve]") {
  for (const char* model : {"adlittle", "etamacro", "shell"})
    for (const bool limits : {false, true})
      runSequence(model, BeersSimplexEntry::kOptimizeLp, limits);
}
