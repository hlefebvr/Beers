#ifndef UTIL_HIGHSNODELPTIMING_H_
#define UTIL_HIGHSNODELPTIMING_H_

#include <chrono>
#include <cstdint>

// Per-solve fixed-cost work counters in HEkk, serialized since trace V8.
struct HighsEkkWorkCounters {
  uint64_t compute_dual_calls = 0;
  double compute_dual = 0;
  uint64_t fresh_dual_reuses = 0;
  uint64_t compute_primal_calls = 0;
  double compute_primal = 0;
  uint64_t ar_matrix_builds = 0;
  double ar_matrix_build = 0;
  uint64_t factor_solve_error_calls = 0;
  uint64_t factor_solve_error_refactors = 0;
  double factor_solve_error = 0;
  uint64_t perturbed_dual_solves = 0;
  uint64_t solve_error_cache_hits = 0;
  uint64_t primal_reuse_hits = 0;
  uint64_t perturbed_dual_reuse_hits = 0;
  uint64_t perturbed_dual_delta_hits = 0;
  uint64_t perturbed_dual_delta_basic = 0;
  uint64_t perturbed_dual_misses = 0;
  uint64_t ar_repartitions = 0;
  uint64_t ar_repartition_rows = 0;
  uint64_t ar_row_max_builds = 0;
  uint64_t primal_delta_hits = 0;
  uint64_t primal_delta_columns = 0;
  uint64_t primal_delta_fallbacks = 0;
  // HBS_EKK_PERSIST_CHECK: reused values recomputed and compared.
  uint64_t persist_checks = 0;
  uint64_t persist_check_failures = 0;
  double persist_check_max_error = 0;
  uint64_t invert_calls = 0;
  uint64_t randvec_regenerations = 0;
  void add(const HighsEkkWorkCounters& b) {
    compute_dual_calls += b.compute_dual_calls; compute_dual += b.compute_dual;
    fresh_dual_reuses += b.fresh_dual_reuses;
    compute_primal_calls += b.compute_primal_calls;
    compute_primal += b.compute_primal;
    ar_matrix_builds += b.ar_matrix_builds; ar_matrix_build += b.ar_matrix_build;
    factor_solve_error_calls += b.factor_solve_error_calls;
    factor_solve_error += b.factor_solve_error;
    factor_solve_error_refactors += b.factor_solve_error_refactors;
    perturbed_dual_solves += b.perturbed_dual_solves;
    solve_error_cache_hits += b.solve_error_cache_hits;
    primal_reuse_hits += b.primal_reuse_hits;
    perturbed_dual_reuse_hits += b.perturbed_dual_reuse_hits;
    perturbed_dual_delta_hits += b.perturbed_dual_delta_hits;
    perturbed_dual_delta_basic += b.perturbed_dual_delta_basic;
    perturbed_dual_misses += b.perturbed_dual_misses;
    ar_repartitions += b.ar_repartitions;
    ar_repartition_rows += b.ar_repartition_rows;
    ar_row_max_builds += b.ar_row_max_builds;
    primal_delta_hits += b.primal_delta_hits;
    primal_delta_columns += b.primal_delta_columns;
    primal_delta_fallbacks += b.primal_delta_fallbacks;
    persist_checks += b.persist_checks;
    persist_check_failures += b.persist_check_failures;
    if (b.persist_check_max_error > persist_check_max_error)
      persist_check_max_error = b.persist_check_max_error;
    invert_calls += b.invert_calls;
    randvec_regenerations += b.randvec_regenerations;
  }
};

// Thread-local, call-scoped timing sink. No global LP or auxiliary solve is
// attributed to a tree record merely because a diagnostic environment is set.
struct HighsNodeLpTiming {
  double solve_wall = 0;  // only optimizeLp[NodeResolve], excludes trace I/O
  double ekk_solve = 0;
  double initialise = 0;
  double rebuild = 0;
  double choose_row = 0;
  double choose_column = 0;
  double ftran = 0;
  double dual_update = 0;
  double primal_update = 0;
  double factor_update = 0;
  uint64_t dual_iterations = 0;
  double exact_objective = 0;
  uint64_t exact_objective_checks = 0;
  uint64_t exact_objective_misses = 0;
  double exact_btran = 0;
  double exact_price = 0;
  double exact_pi_density_sum = 0;
  uint64_t exact_pi_samples = 0;
  uint64_t exact_price_eligible_nnz = 0;
  uint64_t exact_price_deferred_nnz = 0;
  uint64_t exact_price_completion_nnz = 0;
  double exact_shadow_price = 0;
  double exact_shadow_max_product_error = 0;
  double exact_shadow_max_bound_error = 0;
  uint64_t exact_shadow_checks = 0;
  uint64_t exact_shadow_unavailable = 0;
  uint64_t exact_shadow_visited_nnz = 0;
  uint64_t exact_shadow_decision_mismatches = 0;
  uint64_t exact_shadow_nonfinite = 0;
  double exact_row_price = 0;
  double exact_row_confirmation_price = 0;
  double exact_row_max_product_error = 0;
  double exact_row_max_bound_error = 0;
  uint64_t exact_row_checks = 0;
  uint64_t exact_row_unavailable = 0;
  uint64_t exact_row_visited_nnz = 0;
  uint64_t exact_row_confirmations = 0;
  uint64_t exact_row_nonfinite = 0;
  uint64_t exact_row_product_bit_mismatches = 0;
  uint64_t exact_row_decision_mismatches = 0;
  double compute_dual = 0;
  double compute_dual_btran = 0;
  double compute_dual_price = 0;
  double compute_primal = 0;
  double dual_entry_unperturbed = 0;
  double dual_entry_perturbed = 0;
  double dual_cleanup = 0;
  double dual_cleanup_dual = 0;
  double dual_rebuild_dual = 0;
  double solve_return = 0;
  double solve_return_dual = 0;
  double factor_rebuild = 0;
  double row_partition = 0;
  double dual_setup = 0;
  double primal_recovery = 0;
  uint64_t compute_dual_calls = 0;
  uint64_t compute_primal_calls = 0;
  uint64_t dual_cleanup_calls = 0;
  uint64_t solve_return_calls = 0;
  uint64_t factor_rebuild_calls = 0;
  uint64_t row_partition_calls = 0;
  uint64_t cutoff_price_reuse_attempts = 0;
  uint64_t cutoff_price_reuse_hits = 0;
  uint64_t cutoff_price_reuse_state_refusals = 0;
  uint64_t cutoff_price_reuse_pi_refusals = 0;
  double infeasibility_proof = 0;
  double proof_rowmax = 0;
  uint64_t proof_rowmax_column_builds = 0;
  uint64_t proof_rowmax_matrix_builds = 0;
  // V9: computeDual PRICE kernel selection (HBS_EKK_DUAL_ROW_PRICE).
  // compute_dual_price above still times whichever kernel ran; row time is
  // its subset. Shadow time is extra diagnostic work outside both.
  double compute_dual_row_price = 0;
  double compute_dual_shadow_price = 0;
  uint64_t compute_dual_price_calls = 0;
  uint64_t compute_dual_row_calls = 0;
  // Coefficients visited by the selected kernels, and the nonbasic column
  // entries a column scan visits for the same calls.
  uint64_t compute_dual_visited_nnz = 0;
  uint64_t compute_dual_column_nnz = 0;
  uint64_t compute_dual_row_guard_refusals = 0;
  uint64_t compute_dual_row_dense_refusals = 0;
  uint64_t compute_dual_shadow_checks = 0;
  uint64_t compute_dual_shadow_bit_mismatches = 0;
  // V10: per-pivot partition update of the row-wise matrix
  // (HBS_EKK_AR_POSITION_UPDATE). ar_update times every HEkk::updateMatrix
  // call, whichever kernel ran, and is nested in factor_update for dual
  // pivots; shadow time is diagnostic work inside it. Map construction is
  // nested in the row-matrix build scopes.
  double ar_update = 0;
  double ar_update_shadow = 0;
  double ar_position_build = 0;
  uint64_t ar_update_calls = 0;
  uint64_t ar_position_updates = 0;
  uint64_t ar_position_fallbacks = 0;
  uint64_t ar_position_builds = 0;
  uint64_t ar_position_build_refusals = 0;
  uint64_t ar_update_shadow_checks = 0;
  uint64_t ar_update_shadow_mismatches = 0;
  // Slots visited and entries moved by the counting scan before the maps
  // are built (gate on).
  uint64_t ar_scan_steps = 0;
  uint64_t ar_scan_entries = 0;
  HighsEkkWorkCounters ekk;
};

// A single out-of-line accessor keeps the thread-local state in libhighs.
// Inline function-local TLS can be duplicated by the shared-library boundary,
// disconnecting scopes created by external C++ callers from simplex timers.
HighsNodeLpTiming*& nodeLpTimingSink();

// Count one occurrence in the active sink, if any.
inline void nodeLpCount(uint64_t HighsEkkWorkCounters::*field) {
  if (HighsNodeLpTiming* sink = nodeLpTimingSink()) ++(sink->ekk.*field);
}

class HighsNodeLpTimingScope {
 public:
  explicit HighsNodeLpTimingScope(HighsNodeLpTiming* sink)
      : previous_(nodeLpTimingSink()) { nodeLpTimingSink() = sink; }
  ~HighsNodeLpTimingScope() { nodeLpTimingSink() = previous_; }
 private:
  HighsNodeLpTiming* previous_;
};

class HighsNodeLpTimer {
 public:
  explicit HighsNodeLpTimer(double HighsNodeLpTiming::*field)
      : sink_(nodeLpTimingSink()), field_(field) {
    if (sink_) start_ = std::chrono::steady_clock::now();
  }
  ~HighsNodeLpTimer() {
    if (sink_)
      sink_->*field_ += std::chrono::duration<double>(
          std::chrono::steady_clock::now() - start_).count();
  }
 private:
  HighsNodeLpTiming* sink_;
  double HighsNodeLpTiming::*field_;
  std::chrono::steady_clock::time_point start_;
};

class HighsEkkWorkTimer {
 public:
  explicit HighsEkkWorkTimer(double HighsEkkWorkCounters::*field)
      : sink_(nodeLpTimingSink()), field_(field) {
    if (sink_) start_ = std::chrono::steady_clock::now();
  }
  ~HighsEkkWorkTimer() {
    if (sink_)
      sink_->ekk.*field_ += std::chrono::duration<double>(
          std::chrono::steady_clock::now() - start_).count();
  }
 private:
  HighsNodeLpTiming* sink_;
  double HighsEkkWorkCounters::*field_;
  std::chrono::steady_clock::time_point start_;
};

#endif
