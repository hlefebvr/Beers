#define CATCH_CONFIG_MAIN
#include "catch.hpp"
#include "util/HighsNodeLpTrace.h"

#include <cstdio>
#include <cstring>
#include <iterator>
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
      t.ekk.solve_error_cache_hits = i == 0 ? UINT64_C(500000000) : UINT64_C(600000000);
      t.ekk.ar_matrix_build = i == 0 ? 0.1 : 0.2;
      t.ekk.persist_check_max_error = i == 0 ? 0.2 : 0.1;
      t.compute_dual_row_price = i == 0 ? 0.04 : 0.03;
      t.compute_dual_shadow_price = i == 0 ? 0.02 : 0.01;
      t.compute_dual_price_calls = i == 0 ? 6 : 7;
      t.compute_dual_row_calls = i == 0 ? 3 : 4;
      t.compute_dual_visited_nnz = i == 0 ? UINT64_C(500000000) : UINT64_C(600000000);
      t.compute_dual_column_nnz = i == 0 ? UINT64_C(700000000) : UINT64_C(800000000);
      t.compute_dual_row_guard_refusals = i == 0 ? 1 : 2;
      t.compute_dual_row_dense_refusals = i == 0 ? 2 : 3;
      t.compute_dual_shadow_checks = i == 0 ? 5 : 6;
      t.compute_dual_shadow_bit_mismatches = i == 0 ? 0 : 1;
      t.ar_update = i == 0 ? 0.05 : 0.06;
      t.ar_position_build = i == 0 ? 0.03 : 0.04;
      t.ar_update_calls = i == 0 ? UINT64_C(500000000) : UINT64_C(600000000);
      t.ar_position_updates = i == 0 ? UINT64_C(400000000) : UINT64_C(500000000);
      t.ar_position_fallbacks = i == 0 ? 1 : 2;
      t.ar_position_builds = i == 0 ? 2 : 3;
      t.ar_position_build_refusals = i == 0 ? 3 : 4;
      t.ar_scan_steps = i == 0 ? UINT64_C(700000000) : UINT64_C(800000000);
      t.ar_scan_entries = i == 0 ? 9 : 10;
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
  REQUIRE(t.ekk.solve_error_cache_hits == UINT64_C(1100000000));
  REQUIRE(t.ekk.ar_matrix_build == Approx(0.3));
  REQUIRE(t.ekk.persist_check_max_error == Approx(0.2));
  REQUIRE(t.compute_dual_row_price == Approx(0.07));
  REQUIRE(t.compute_dual_shadow_price == Approx(0.03));
  REQUIRE(t.compute_dual_price_calls == 13);
  REQUIRE(t.compute_dual_row_calls == 7);
  REQUIRE(t.compute_dual_visited_nnz == UINT64_C(1100000000));
  REQUIRE(t.compute_dual_column_nnz == UINT64_C(1500000000));
  REQUIRE(t.compute_dual_row_guard_refusals == 3);
  REQUIRE(t.compute_dual_row_dense_refusals == 5);
  REQUIRE(t.compute_dual_shadow_checks == 11);
  REQUIRE(t.compute_dual_shadow_bit_mismatches == 1);
  REQUIRE(report.str().find("compute_dual_row_calls=7") != std::string::npos);
  REQUIRE(t.ar_update == Approx(0.11));
  REQUIRE(t.ar_position_build == Approx(0.07));
  REQUIRE(t.ar_update_calls == UINT64_C(1100000000));
  REQUIRE(t.ar_position_updates == UINT64_C(900000000));
  REQUIRE(t.ar_position_fallbacks == 3);
  REQUIRE(t.ar_position_builds == 5);
  REQUIRE(t.ar_position_build_refusals == 7);
  REQUIRE(t.ar_scan_steps == UINT64_C(1500000000));
  REQUIRE(t.ar_scan_entries == 19);
  REQUIRE(report.str().find("ar_position_updates=900000000") != std::string::npos);
  std::remove(file.c_str());
}

TEST_CASE("node LP replay requires independent behavior gate overrides", "[node_lp_trace]") {
  // Header gate positions: 3-8 are the persistence gates, of which 6, 7 and
  // 8 are the retired slots (never refused, see the retired-slot case below),
  // 9 is the dual row-price gate, 10 its shadow (diagnostic, never refused)
  // and 11 the row-wise position-update gate.
  const int gate_number = GENERATE(0, 1, 2, 3, 4, 5, 9, 11);
  const bool reuse_gate = gate_number == 1;
  const bool rowmax_gate = gate_number == 2;
  const bool persistence_gate = gate_number >= 3 && gate_number <= 8;
  const bool dual_row_gate = gate_number == 9;
  const bool ar_position_gate = gate_number == 11;
  const std::string file = path(ar_position_gate ? "-ar-position-gate.trace" :
                               dual_row_gate ? "-dual-row-gate.trace" :
                               rowmax_gate ? "-rowmax-gate.trace" :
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
  REQUIRE(report.str().find(ar_position_gate ? "row-wise position-update environment differs" :
                           dual_row_gate ? "dual row-pricing environment differs" :
                           persistence_gate ? "persistence environment differs" :
                           rowmax_gate ? "infeasibility row-max environment differs" :
                           reuse_gate ? "cutoff price-reuse environment differs" :
                                        "cutoff row-pricing environment differs") != std::string::npos);
  report.str(""); report.clear();
  REQUIRE_FALSE(replayNodeLpTrace(file, result, report, gate_number != 0,
                                  !reuse_gate, !rowmax_gate, false, !persistence_gate,
                                  !dual_row_gate, !ar_position_gate));
  report.str(""); report.clear();
  REQUIRE(replayNodeLpTrace(file, result, report, gate_number == 0, reuse_gate, rowmax_gate,
                            false, persistence_gate, dual_row_gate, ar_position_gate));
  REQUIRE(report.str().find(ar_position_gate ? "ar_position_change_allowed=1" :
                           dual_row_gate ? "dual_row_price_change_allowed=1" :
                           persistence_gate ? "change_allowed=1" :
                           rowmax_gate ? "infeas_rowmax_change_allowed=1" :
                           reuse_gate ? "cutoff_price_reuse_change_allowed=1" :
                                        "cutoff_row_change_allowed=1") != std::string::npos);
  std::remove(file.c_str());
}

// A one-record current fixture lets us remove the append-only header and timing
// additions independently, exercising every historical reader layout.
TEST_CASE("node LP replay reads historical trace versions", "[node_lp_trace]") {
  const int version = GENERATE(1, 2, 3, 4, 5, 6, 7, 8, 9);
  const std::string current = path("-current.trace");
  const std::string old = path("-historical.trace");
  std::remove(current.c_str()); std::remove(old.c_str());
  HighsLp lp = model();
  HighsProfiling profiling;
  Highs h; configure(h, profiling); h.passModel(lp);
  {
    HighsNodeLpTrace trace(current, lp);
    REQUIRE(solve(trace, h, true, false) == HighsStatus::kOk);
  }
  std::ifstream input(current, std::ios::binary);
  std::vector<char> bytes((std::istreambuf_iterator<char>(input)),
                          std::istreambuf_iterator<char>());
  // Three fixed header words, then version/hash, four legacy gates,
  // shadow, row-price, cutoff-reuse, rowmax, six persistence gates, the
  // dual row-price gate and its shadow, and the row-wise position-update gate
  // and its reserved legacy diagnostic string.
  size_t offset = 3 * sizeof(int64_t);
  std::vector<size_t> end;
  for (int i = 0; i < 20; ++i) {
    REQUIRE(offset + sizeof(int64_t) <= bytes.size());
    int64_t size;
    std::memcpy(&size, bytes.data() + offset, sizeof(size));
    REQUIRE(size >= 0);
    offset += sizeof(int64_t) + size;
    REQUIRE(offset <= bytes.size());
    end.push_back(offset);
  }
  const size_t header_end = offset;
  const int fields = 6 + (version >= 3) + (version >= 4) +
                         (version >= 6) + (version >= 7) + 6 * (version >= 8) +
                         2 * (version >= 9);
  // Timing fields are scalar 64-bit words, followed by record footer and
  // stream terminator. Adding a future version must update this fixture.
  const size_t timing_words[] = {0, 11, 14, 29, 40, 61, 65, 69, 97, 107, 119};
  const size_t timing_begin = bytes.size() - (timing_words[10] + 2) * 8;
  REQUIRE(timing_begin > header_end);
  const int64_t magic = INT64_C(0x4842534e4c505430) + version;
  std::memcpy(bytes.data(), &magic, sizeof(magic));
  {
    std::ofstream output(old, std::ios::binary);
    output.write(bytes.data(), end[fields - 1]);
    output.write(bytes.data() + header_end,
                 timing_begin - header_end + timing_words[version] * 8);
    output.write(bytes.data() + bytes.size() - 16, 16);
  }
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  REQUIRE(replayNodeLpTrace(old, result, report));
  INFO(report.str());
  REQUIRE(result.mismatches == 0);
  REQUIRE(result.tree_anchor.solves == 1);
  REQUIRE(result.captured_tree_anchor.solves == 1);
  REQUIRE((result.captured_tree_anchor.timing.ekk.compute_dual_calls > 0) == (version >= 8));
  REQUIRE((result.captured_tree_anchor.timing.compute_dual_price_calls > 0) == (version >= 9));
  REQUIRE((result.captured_tree_anchor.timing.compute_dual_calls > 0) == (version >= 5));
  REQUIRE((report.str().find("captured=unrecorded") != std::string::npos) == (version < 8));
  REQUIRE((report.str().find("captured_dual_row_price_environment=unrecorded") !=
           std::string::npos) == (version < 9));
  REQUIRE(report.str().find("captured_ar_position_environment=unrecorded") !=
          std::string::npos);
  REQUIRE(result.captured_tree_anchor.timing.ar_update_calls == 0);
  std::remove(current.c_str()); std::remove(old.c_str());
}

// Old V10 traces can contain nonzero diagnostics and set gates removed from
// the runtime.
TEST_CASE("node LP replay discards retired V10 diagnostics", "[node_lp_trace]") {
  const std::string file = path("-retired-v10.trace");
  std::remove(file.c_str());
  HighsLp lp = model();
  HighsProfiling profiling;
  Highs h; configure(h, profiling); h.passModel(lp);
  {
    HighsNodeLpTrace trace(file, lp);
    REQUIRE(solve(trace, h, true, false) == HighsStatus::kOk);
  }
  std::ifstream input(file, std::ios::binary);
  std::vector<char> bytes((std::istreambuf_iterator<char>(input)),
                          std::istreambuf_iterator<char>());
  input.close();
  size_t offset = 3 * sizeof(int64_t);
  for (int i = 0; i < 20; ++i) {
    REQUIRE(offset + sizeof(int64_t) <= bytes.size());
    int64_t size;
    std::memcpy(&size, bytes.data() + offset, sizeof(size));
    REQUIRE(size >= 0);
    offset += sizeof(int64_t);
    REQUIRE(offset + size <= bytes.size());
    if (i == 19) {
      REQUIRE(size == 5);
      REQUIRE(std::string(bytes.data() + offset, size) == "unset");
      std::memcpy(bytes.data() + offset, "set:1", 5);
    }
    offset += size;
  }
  const size_t timing_begin = bytes.size() - (119 + 2) * 8;
  REQUIRE(timing_begin > offset);
  // Retired persistence gates (HBS_EKK_PRIMAL_DELTA, HBS_EKK_DUAL_PERTURBED_
  // REUSE, HBS_FREEZE_GUARD_TREE) recorded as set by an older capture, and
  // the retired counters (words 82-85 and 89-91 of the V8 block) holding
  // values.
  {
    size_t at = 3 * sizeof(int64_t);
    for (int i = 0; i < 16; ++i) {
      int64_t size;
      std::memcpy(&size, bytes.data() + at, sizeof(size));
      at += sizeof(int64_t);
      if (i == 13 || i == 14 || i == 15) {
        REQUIRE(size == 5);
        REQUIRE(std::string(bytes.data() + at, size) == "unset");
        std::memcpy(bytes.data() + at, "set:1", 5);
      }
      at += size;
    }
  }
  for (int word : {82, 83, 84, 85, 89, 90, 91}) {
    const int64_t old_count = 987654321;
    std::memcpy(bytes.data() + timing_begin + word * 8, &old_count, 8);
  }
  const double old_time = 1.25;
  std::memcpy(bytes.data() + timing_begin + 108 * 8, &old_time, 8);
  for (int word : {115, 116}) {
    const int64_t old_count = 123456789;
    std::memcpy(bytes.data() + timing_begin + word * 8, &old_count, 8);
  }
  {
    std::ofstream output(file, std::ios::binary);
    output.write(bytes.data(), bytes.size());
  }
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  REQUIRE(replayNodeLpTrace(file, result, report));
  INFO(report.str());
  REQUIRE(result.mismatches == 0);
  REQUIRE(result.tree_anchor.solves == 1);
  REQUIRE(result.captured_tree_anchor.solves == 1);
  REQUIRE(report.str().find("retired_persistence_environment=HBS_EKK_PRIMAL_DELTA "
                            "captured=set:1 ignored=1") != std::string::npos);
  REQUIRE(report.str().find("retired_persistence_environment="
                            "HBS_EKK_DUAL_PERTURBED_REUSE captured=set:1 ignored=1") !=
          std::string::npos);
  REQUIRE(report.str().find("retired_persistence_environment="
                            "HBS_FREEZE_GUARD_TREE captured=set:1 ignored=1") !=
          std::string::npos);
  REQUIRE(report.str().find("perturbed_dual_reuse_hits") == std::string::npos);
  REQUIRE(report.str().find("987654321") == std::string::npos);
  std::remove(file.c_str());
}
