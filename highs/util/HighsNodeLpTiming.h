#ifndef UTIL_HIGHSNODELPTIMING_H_
#define UTIL_HIGHSNODELPTIMING_H_

#include <chrono>
#include <cstdint>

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
};

// A single out-of-line accessor keeps the thread-local state in libhighs.
// Inline function-local TLS can be duplicated by the shared-library boundary,
// disconnecting scopes created by external C++ callers from simplex timers.
HighsNodeLpTiming*& nodeLpTimingSink();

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

#endif
