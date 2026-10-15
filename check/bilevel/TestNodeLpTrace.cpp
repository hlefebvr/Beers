#define CATCH_CONFIG_MAIN
#include "catch.hpp"
#include "util/HighsNodeLpTrace.h"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace {
std::string path(const char* suffix) {
#ifdef _WIN32
  const int pid = _getpid();
#else
  const int pid = getpid();
#endif
  return std::string("node-lp-trace-") + std::to_string(pid) + suffix;
}
HighsLp model() {
  HighsLp lp;
  lp.num_col_ = 2; lp.num_row_ = 1;
  lp.col_cost_ = {1, 2};
  lp.col_lower_ = {0, 0}; lp.col_upper_ = {10, 10};
  lp.row_lower_ = {1}; lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0}; lp.a_matrix_.value_ = {1, 1};
  lp.a_matrix_.num_col_ = 2; lp.a_matrix_.num_row_ = 1;
  return lp;
}
void configure(Highs& h, HighsProfiling& profiling) {
  REQUIRE(h.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("solver", "simplex") == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("threads", 1) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("parallel", "off") == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("simplex_carry_densities", true) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("simplex_freeze_random_vectors", true) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("simplex_carry_dse_weights", true) == HighsStatus::kOk);
  REQUIRE(h.initializeMultiThreading() == HighsStatus::kOk);
  h.initializeSingleThreadedProfiling(&profiling);
}
HighsStatus solve(HighsNodeLpTrace& trace, Highs& h, bool tree, bool fast) {
  REQUIRE(trace.begin(h, tree, fast));
  HighsStatus status;
  {
    HighsNodeLpTimingScope scope(&trace.timing());
    status = fast ? h.optimizeLpNodeResolve() : h.optimizeLp();
  }
  trace.end(h, status);
  return status;
}
}  // namespace

TEST_CASE("node LP replay preserves a warm update stream", "[node_lp_trace]") {
  const std::string file = path(".trace");
  std::remove(file.c_str());
  HighsLp lp = model();
  // Diagnostic metadata must not cause standalone replay to solve a MIP.
  HighsLp metadata = lp;
  metadata.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  metadata.bilevel_.row_pairs.emplace_back(0, 1, false, 1);
  HighsProfiling profiling;
  Highs h;
  configure(h, profiling);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  {
    HighsNodeLpTrace trace(file, metadata);
    REQUIRE(solve(trace, h, false, false) == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(h.getInfo().objective_function_value == Approx(1));
    REQUIRE(h.hasInvert());
    REQUIRE(h.changeColBounds(1, 0, 0) == HighsStatus::kOk);
    REQUIRE(h.hasInvert());
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
    REQUIRE(h.getInfo().simplex_iteration_count == 0);
    REQUIRE(h.getSimplexStats().num_invert == 0);
    REQUIRE(h.changeRowBounds(0, 1, 1) == HighsStatus::kOk);
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
    REQUIRE(h.changeRowBounds(0, 1, kHighsInf) == HighsStatus::kOk);
    REQUIRE(h.changeColBounds(0, 0, 0) == HighsStatus::kOk);
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kInfeasible);
    // Releasing fixed lambda can restore feasibility and require pivots.
    REQUIRE(h.changeColBounds(1, 0, 10) == HighsStatus::kOk);
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(h.getInfo().objective_function_value == Approx(2));
    REQUIRE(h.changeColBounds(0, 0, 10) == HighsStatus::kOk);
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
    REQUIRE(h.getInfo().objective_function_value == Approx(1));
    const auto basis = h.getBasis();
    REQUIRE(h.setBasis(basis) == HighsStatus::kOk);
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
    // Identical-basis reinstall must be represented explicitly.
    h.clearSolver();
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
    HighsInt index = 0; double value = 1;
    REQUIRE(h.addRow(-kHighsInf, 2, 1, &index, &value) == HighsStatus::kOk);
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
  }
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  REQUIRE(replayNodeLpTrace(file, result, report));
  INFO(report.str());
  REQUIRE(result.mismatches == 0);
  REQUIRE(result.epochs == 3);
  REQUIRE(result.basis_reinstalls == 1);
  REQUIRE(result.tree_warm.solves == 5);
  REQUIRE(result.tree_warm.zero_pivot >= 2);
  REQUIRE(result.tree_restore.solves == 1);
  REQUIRE(result.captured_tree_warm.solves == result.tree_warm.solves);
  REQUIRE(result.row_pins == 1);
  REQUIRE(result.bound_releases >= 3);
  REQUIRE(result.tree_warm.timing.initialise > 0);
  REQUIRE(result.captured_tree_warm.timing.initialise > 0);
  REQUIRE(result.tree_warm.timing.choose_column > 0);
  REQUIRE(result.auxiliary.solves == 1);
  REQUIRE(result.auxiliary.timing.compute_dual_calls > 0);
  REQUIRE(result.captured_auxiliary.timing.compute_dual_calls > 0);
  REQUIRE(result.captured_auxiliary.timing.compute_dual > 0);
  REQUIRE(result.captured_auxiliary.timing.compute_primal_calls > 0);
  REQUIRE(result.captured_auxiliary.timing.factor_rebuild_calls > 0);
  REQUIRE(result.captured_auxiliary.timing.row_partition_calls > 0);
  std::remove(file.c_str());
}

TEST_CASE("node LP replay detects incorrect expected objective and status", "[node_lp_trace]") {
  const std::string file = path("-bad.trace");
  std::remove(file.c_str());
  HighsLp lp = model();
  HighsProfiling profiling;
  Highs h;
  configure(h, profiling);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  {
    HighsNodeLpTrace trace(file, lp);
    REQUIRE(trace.begin(h, true, false));
    REQUIRE(h.optimizeLp() == HighsStatus::kOk);
    // Capture the wrong expected objective while retaining the solved matrix.
    REQUIRE(h.changeObjectiveOffset(9) == HighsStatus::kOk);
    REQUIRE(h.optimizeLp() == HighsStatus::kOk);
    trace.end(h, HighsStatus::kOk);
  }
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  REQUIRE_FALSE(replayNodeLpTrace(file, result, report));
  REQUIRE(result.mismatches == 1);
  REQUIRE(report.str().find("mismatch record=0") != std::string::npos);
  std::remove(file.c_str());
  {
    HighsNodeLpTrace trace(file, lp);
    REQUIRE(trace.begin(h, true, false));
    REQUIRE(h.optimizeLp() == HighsStatus::kOk);
    trace.end(h, HighsStatus::kError); // injected expected call-status defect
  }
  REQUIRE_FALSE(replayNodeLpTrace(file, result, report));
  REQUIRE(result.mismatches == 1);
  std::remove(file.c_str());
}

TEST_CASE("node LP replay refuses a partial capture", "[node_lp_trace]") {
  const std::string file = path("-partial.trace");
  std::remove(file.c_str());
  HighsLp lp = model();
  HighsProfiling profiling;
  Highs h; configure(h, profiling); h.passModel(lp);
  { HighsNodeLpTrace trace(file, lp); REQUIRE(trace.begin(h, true, false)); }
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  REQUIRE_FALSE(replayNodeLpTrace(file, result, report));
  REQUIRE(report.str().find("truncated") != std::string::npos);
  std::remove(file.c_str());
}

TEST_CASE("node LP replay retains objective cutoff exits", "[node_lp_trace]") {
  const std::string file = path("-cutoff.trace");
  std::remove(file.c_str());
  HighsLp lp = model();
  HighsProfiling profiling;
  Highs h; configure(h, profiling); h.passModel(lp);
  {
    HighsNodeLpTrace trace(file, lp);
    REQUIRE(solve(trace, h, false, false) == HighsStatus::kOk);
    h.setObjectiveBoundFast(1.5);
    REQUIRE(h.changeColBounds(0, 2, 10) == HighsStatus::kOk);
    REQUIRE(solve(trace, h, true, true) != HighsStatus::kError);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kObjectiveBound);
    h.setObjectiveBoundFast(kHighsInf);
    REQUIRE(solve(trace, h, true, true) == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(h.getInfo().objective_function_value == Approx(2));
  }
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  REQUIRE(replayNodeLpTrace(file, result, report));
  REQUIRE(result.mismatches == 0);
  REQUIRE(result.tree_warm.timing.exact_objective_checks > 0);
  REQUIRE(result.captured_tree_warm.timing.exact_objective_checks > 0);
  REQUIRE(result.tree_warm.timing.exact_objective > 0);
  std::remove(file.c_str());
}

TEST_CASE("node LP trace preserves large work counters and worst errors", "[node_lp_trace]") {
  const std::string file = path("-work.trace");
  std::remove(file.c_str());
  HighsLp lp = model();
  HighsProfiling profiling;
  Highs h; configure(h, profiling); h.passModel(lp);
  {
    HighsNodeLpTrace trace(file, lp);
    REQUIRE(solve(trace, h, true, false) == HighsStatus::kOk);
    for (int i = 0; i < 2; ++i) {
      REQUIRE(trace.begin(h, true, true));
      HighsStatus status;
      {
        HighsNodeLpTimingScope scope(&trace.timing());
        status = h.optimizeLpNodeResolve();
      }
      // Synthetic metric fixtures: work counters may exceed the array-size
      // limit; errors aggregate by maximum, not by sum or average.
      auto& t = trace.timing();
      t.exact_price_eligible_nnz = i == 0 ? UINT64_C(500000000) : UINT64_C(600000000);
      t.exact_shadow_max_product_error = i == 0 ? 0.25 : 0.1;
      t.exact_shadow_max_bound_error = i == 0 ? 0.5 : 0.2;
      t.exact_row_visited_nnz = i == 0 ? UINT64_C(700000000) : UINT64_C(800000000);
      t.exact_row_product_bit_mismatches = i == 0 ? 3 : 4;
      t.exact_row_max_product_error = i == 0 ? 0.4 : 0.2;
      t.exact_row_max_bound_error = i == 0 ? 0.6 : 0.3;
      t.compute_dual = i == 0 ? 0.3 : 0.2;
      t.compute_dual_price = i == 0 ? 0.2 : 0.1;
      t.solve_return_dual = i == 0 ? 0.1 : 0.05;
      t.compute_dual_calls = i == 0 ? UINT64_C(500000000) : UINT64_C(600000000);
      t.factor_rebuild_calls = i == 0 ? 2 : 3;
      t.cutoff_price_reuse_attempts = i == 0 ? UINT64_C(500000000) : UINT64_C(600000000);
      t.cutoff_price_reuse_hits = i == 0 ? 2 : 3;
      t.cutoff_price_reuse_state_refusals = i == 0 ? 3 : 4;
      t.cutoff_price_reuse_pi_refusals = i == 0 ? 4 : 5;
      t.infeasibility_proof = i == 0 ? 0.1 : 0.2;
      t.proof_rowmax = i == 0 ? 0.01 : 0.02;
      t.proof_rowmax_column_builds = i == 0 ? UINT64_C(500000000) : UINT64_C(600000000);
      t.proof_rowmax_matrix_builds = i == 0 ? 5 : 6;
      trace.end(h, status);
    }
  }
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  REQUIRE(replayNodeLpTrace(file, result, report));
  REQUIRE(result.captured_tree_warm.solves == 2);
  const auto& t = result.captured_tree_warm.timing;
  REQUIRE(t.exact_price_eligible_nnz == UINT64_C(1100000000));
  REQUIRE(t.exact_shadow_max_product_error == Approx(0.25));
  REQUIRE(t.exact_shadow_max_bound_error == Approx(0.5));
  REQUIRE(t.exact_row_visited_nnz == UINT64_C(1500000000));
  REQUIRE(t.exact_row_product_bit_mismatches == 7);
  REQUIRE(t.exact_row_max_product_error == Approx(0.4));
  REQUIRE(t.exact_row_max_bound_error == Approx(0.6));
  REQUIRE(t.compute_dual == Approx(0.5));
  REQUIRE(t.compute_dual_price == Approx(0.3));
  REQUIRE(t.solve_return_dual == Approx(0.15));
  REQUIRE(t.compute_dual_calls == UINT64_C(1100000000));
  REQUIRE(t.factor_rebuild_calls == 5);
  REQUIRE(t.cutoff_price_reuse_attempts == UINT64_C(1100000000));
  REQUIRE(t.cutoff_price_reuse_hits == 5);
  REQUIRE(t.cutoff_price_reuse_state_refusals == 7);
  REQUIRE(t.cutoff_price_reuse_pi_refusals == 9);
  REQUIRE(t.infeasibility_proof == Approx(0.3));
  REQUIRE(t.proof_rowmax == Approx(0.03));
  REQUIRE(t.proof_rowmax_column_builds == UINT64_C(1100000000));
  REQUIRE(t.proof_rowmax_matrix_builds == 11);
  std::remove(file.c_str());
}

TEST_CASE("node LP replay requires independent behavior gate overrides", "[node_lp_trace]") {
  const int gate_number = GENERATE(0, 1, 2);
  const bool reuse_gate = gate_number == 1;
  const bool rowmax_gate = gate_number == 2;
  const std::string file = path(rowmax_gate ? "-rowmax-gate.trace" :
                               reuse_gate ? "-reuse-gate.trace" : "-row-gate.trace");
  std::remove(file.c_str());
  HighsLp lp = model();
  HighsProfiling profiling;
  Highs h; configure(h, profiling); h.passModel(lp);
  {
    HighsNodeLpTrace trace(file, lp);
    REQUIRE(solve(trace, h, true, false) == HighsStatus::kOk);
  }
  // Change only the serialized environment. No process-global solver gate is
  // changed by this test. Header fields before the row gate: 3 scalar words,
  // version/git, four legacy environments and one diagnostic environment.
  {
    std::fstream stream(file, std::ios::in | std::ios::out | std::ios::binary);
    REQUIRE(bool(stream));
    stream.seekg(3 * sizeof(int64_t));
    for (int i = 0; i < (7 + gate_number); ++i) {
      int64_t size;
      stream.read(reinterpret_cast<char*>(&size), sizeof(size));
      REQUIRE(size >= 0);
      stream.seekg(size, std::ios::cur);
    }
    const auto offset = stream.tellg();
    int64_t size;
    stream.read(reinterpret_cast<char*>(&size), sizeof(size));
    REQUIRE(size > 0);
    std::string gate(size, ' ');
    stream.read(&gate[0], size);
    REQUIRE(bool(stream));
    // Invalid raw value of the same length makes the header a different gate
    // without shifting subsequent records or changing the workload itself.
    gate[0] = gate[0] == 'X' ? 'Y' : 'X';
    stream.seekp(offset + std::streamoff(sizeof(int64_t)));
    stream.write(gate.data(), size);
  }
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  REQUIRE_FALSE(replayNodeLpTrace(file, result, report));
  REQUIRE(report.str().find(rowmax_gate ? "infeasibility row-max environment differs" :
                           reuse_gate ? "cutoff price-reuse environment differs" :
                                        "cutoff row-pricing environment differs") != std::string::npos);
  report.str(""); report.clear();
  REQUIRE_FALSE(replayNodeLpTrace(file, result, report, gate_number != 0,
                                  !reuse_gate, !rowmax_gate));
  report.str(""); report.clear();
  REQUIRE(replayNodeLpTrace(file, result, report, gate_number == 0, reuse_gate, rowmax_gate));
  REQUIRE(report.str().find(rowmax_gate ? "infeas_rowmax_change_allowed=1" :
                           reuse_gate ? "cutoff_price_reuse_change_allowed=1" :
                                        "cutoff_row_change_allowed=1") != std::string::npos);
  std::remove(file.c_str());
}
