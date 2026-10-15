#include "util/HighsNodeLpTrace.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <time.h>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

#include "bilevel/data/env_flag.hpp"

HighsNodeLpTiming*& nodeLpTimingSink() {
  static thread_local HighsNodeLpTiming* sink = nullptr;
  return sink;
}

namespace {
// Native-endian IEEE doubles, with a format/endianness/HighsInt-width guard.
// The format is for short-lived research traces, not an archival model format.
const uint64_t kMagicV1 = UINT64_C(0x4842534e4c505431);
const uint64_t kMagicV2 = UINT64_C(0x4842534e4c505432);
const uint64_t kMagicV3 = UINT64_C(0x4842534e4c505433);
const uint64_t kMagicV4 = UINT64_C(0x4842534e4c505434);
const uint64_t kMagicV5 = UINT64_C(0x4842534e4c505435);
const uint64_t kMagicV6 = UINT64_C(0x4842534e4c505436);
const uint64_t kMagicV7 = UINT64_C(0x4842534e4c505437);
const uint64_t kMagicV8 = UINT64_C(0x4842534e4c505438);
const uint64_t kMagicV9 = UINT64_C(0x4842534e4c505439);
const uint64_t kMagic = UINT64_C(0x4842534e4c50543a);
const uint64_t kLimit = UINT64_C(100000000);
const char* const kEnvironment[] = {
    "HBS_EKK_DUAL_REUSE", "HBS_EKK_OBJBOUND_FIRSTCHECK", "HBS_DSE_CARRY",
    "HBS_NO_FROZEN_RANDVEC"};

const char* const kPersistenceEnvironment[] = {
    "HBS_EKK_SOLVE_ERROR_CACHE", "HBS_EKK_PRIMAL_REUSE",
    "HBS_EKK_AR_REPARTITION", "HBS_EKK_PRIMAL_DELTA",
    "HBS_EKK_DUAL_PERTURBED_REUSE", "HBS_FREEZE_GUARD_TREE"};

// V9: computeDual PRICE kernel gate, then its observational shadow.
const char* const kDualRowPriceEnvironment = "HBS_EKK_DUAL_ROW_PRICE";
const char* const kDualRowPriceShadowEnvironment =
    "HBS_EKK_DUAL_ROW_PRICE_SHADOW";
// V10: row-wise partition update gate, then its observational shadow.
const char* const kArPositionEnvironment = "HBS_EKK_AR_POSITION_UPDATE";
const char* const kArPositionShadowEnvironment =
    "HBS_EKK_AR_POSITION_UPDATE_SHADOW";
std::string environmentValue(const char* name) {
  const char* value = std::getenv(name);
  return value ? std::string("set:") + value : "unset";
}

void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}
void putInt(std::ostream& out, int64_t value) {
  out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}
int64_t getInt(std::istream& in) {
  int64_t value = 0;
  in.read(reinterpret_cast<char*>(&value), sizeof(value));
  require(bool(in), "truncated trace integer");
  return value;
}
uint64_t getCount(std::istream& in) {
  const int64_t n = getInt(in);
  require(n >= 0 && uint64_t(n) <= kLimit, "invalid trace length");
  return uint64_t(n);
}
uint64_t getCounter(std::istream& in) {
  const int64_t n = getInt(in);
  require(n >= 0, "invalid trace work counter");
  return uint64_t(n);
}
void putDouble(std::ostream& out, double value) {
  out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}
double getDouble(std::istream& in) {
  double value = 0;
  in.read(reinterpret_cast<char*>(&value), sizeof(value));
  require(bool(in), "truncated trace double");
  require(!std::isnan(value), "NaN in trace");
  return value;
}
void putString(std::ostream& out, const std::string& value) {
  putInt(out, value.size());
  out.write(value.data(), value.size());
}
std::string getString(std::istream& in) {
  const uint64_t n = getCount(in);
  std::string value(n, '\0');
  if (n) in.read(&value[0], n);
  require(bool(in), "truncated trace string");
  return value;
}
void putDoubles(std::ostream& out, const std::vector<double>& values) {
  putInt(out, values.size());
  for (double v : values) putDouble(out, v);
}
void getDoubles(std::istream& in, std::vector<double>& values) {
  values.resize(getCount(in));
  for (double& v : values) v = getDouble(in);
}
void putInts(std::ostream& out, const std::vector<HighsInt>& values) {
  putInt(out, values.size());
  for (HighsInt v : values) putInt(out, v);
}
void getInts(std::istream& in, std::vector<HighsInt>& values) {
  values.resize(getCount(in));
  for (HighsInt& v : values) {
    const int64_t x = getInt(in);
    require(x >= std::numeric_limits<HighsInt>::min() &&
                x <= std::numeric_limits<HighsInt>::max(), "index overflow");
    v = HighsInt(x);
  }
}
void putBasis(std::ostream& out, const HighsBasis& basis) {
  putInt(out, basis.valid);
  if (!basis.valid) return;
  putInt(out, basis.col_status.size());
  for (HighsBasisStatus v : basis.col_status) putInt(out, int(v));
  putInt(out, basis.row_status.size());
  for (HighsBasisStatus v : basis.row_status) putInt(out, int(v));
  putDoubles(out, basis.scattered_dual_edge_weight);
  putInt(out, basis.dse_generation);
  putInt(out, basis.dse_num_col);
}
HighsBasis getBasis(std::istream& in) {
  HighsBasis basis;
  basis.valid = getInt(in) != 0;
  if (!basis.valid) return basis;
  basis.alien = false;
  basis.useful = true;
  basis.col_status.resize(getCount(in));
  for (HighsBasisStatus& v : basis.col_status) v = HighsBasisStatus(getInt(in));
  basis.row_status.resize(getCount(in));
  for (HighsBasisStatus& v : basis.row_status) v = HighsBasisStatus(getInt(in));
  getDoubles(in, basis.scattered_dual_edge_weight);
  basis.dse_generation = HighsInt(getInt(in));
  basis.dse_num_col = HighsInt(getInt(in));
  return basis;
}
void putModel(std::ostream& out, const HighsLp& lp) {
  require(!lp.is_scaled_, "trace requires an unscaled resident LP");
  putInt(out, lp.num_col_);
  putInt(out, lp.num_row_);
  putInt(out, int(lp.sense_));
  putDouble(out, lp.offset_);
  putDoubles(out, lp.col_cost_);
  putDoubles(out, lp.col_lower_);
  putDoubles(out, lp.col_upper_);
  putDoubles(out, lp.row_lower_);
  putDoubles(out, lp.row_upper_);
  putInt(out, int(lp.a_matrix_.format_));
  putInts(out, lp.a_matrix_.start_);
  putInts(out, lp.a_matrix_.p_end_);
  putInts(out, lp.a_matrix_.index_);
  putDoubles(out, lp.a_matrix_.value_);
}
HighsLp getModel(std::istream& in) {
  HighsLp lp;
  lp.num_col_ = HighsInt(getCount(in));
  lp.num_row_ = HighsInt(getCount(in));
  lp.sense_ = ObjSense(getInt(in));
  lp.offset_ = getDouble(in);
  getDoubles(in, lp.col_cost_);
  getDoubles(in, lp.col_lower_);
  getDoubles(in, lp.col_upper_);
  getDoubles(in, lp.row_lower_);
  getDoubles(in, lp.row_upper_);
  lp.a_matrix_.format_ = MatrixFormat(getInt(in));
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  getInts(in, lp.a_matrix_.start_);
  getInts(in, lp.a_matrix_.p_end_);
  getInts(in, lp.a_matrix_.index_);
  getDoubles(in, lp.a_matrix_.value_);
  require(lp.col_cost_.size() == size_t(lp.num_col_) &&
              lp.col_lower_.size() == size_t(lp.num_col_) &&
              lp.col_upper_.size() == size_t(lp.num_col_) &&
              lp.row_lower_.size() == size_t(lp.num_row_) &&
              lp.row_upper_.size() == size_t(lp.num_row_), "model size mismatch");
  require(lp.sense_ == ObjSense::kMinimize || lp.sense_ == ObjSense::kMaximize,
          "invalid objective sense");
  require(lp.a_matrix_.format_ == MatrixFormat::kColwise ||
              lp.a_matrix_.format_ == MatrixFormat::kRowwise, "invalid matrix format");
  // No MIP routing is allowed in the standalone replay.
  lp.integrality_.clear();
  lp.bilevel_.clear();
  return lp;
}
bool sameStructure(const HighsLp& a, const HighsLp& b) {
  return a.num_col_ == b.num_col_ && a.num_row_ == b.num_row_ &&
      a.sense_ == b.sense_ && a.offset_ == b.offset_ &&
      a.col_cost_ == b.col_cost_ && a.a_matrix_.format_ == b.a_matrix_.format_ &&
      a.a_matrix_.start_ == b.a_matrix_.start_ &&
      a.a_matrix_.p_end_ == b.a_matrix_.p_end_ &&
      a.a_matrix_.index_ == b.a_matrix_.index_ &&
      a.a_matrix_.value_ == b.a_matrix_.value_;
}
void putMetadata(std::ostream& out, const HighsLp& model) {
  putInt(out, model.integrality_.size());
  for (HighsVarType v : model.integrality_) putInt(out, int(v));
  putInt(out, model.bilevel_.pairs.size());
  for (const auto& p : model.bilevel_.pairs) {
    putInt(out, p.first); putInt(out, p.second);
    putInt(out, p.at_upper); putDouble(out, p.bound_val);
  }
  putInt(out, model.bilevel_.row_pairs.size());
  for (const auto& p : model.bilevel_.row_pairs) {
    putInt(out, p.first); putInt(out, p.second);
    putInt(out, p.at_upper); putDouble(out, p.bound_val);
  }
}
void skipMetadata(std::istream& in) {
  const uint64_t n = getCount(in);
  for (uint64_t i = 0; i < n; ++i) getInt(in);
  for (int group = 0; group < 2; ++group) {
    const uint64_t m = getCount(in);
    for (uint64_t i = 0; i < m; ++i) {
      getInt(in); getInt(in); getInt(in); getDouble(in);
    }
  }
}
void putBounds(std::ostream& out, const std::vector<double>& lower,
               const std::vector<double>& upper,
               const std::vector<double>& old_lower,
               const std::vector<double>& old_upper) {
  uint64_t count = 0;
  for (size_t i = 0; i < lower.size(); ++i)
    count += lower[i] != old_lower[i] || upper[i] != old_upper[i];
  putInt(out, count);
  for (size_t i = 0; i < lower.size(); ++i) {
    if (lower[i] == old_lower[i] && upper[i] == old_upper[i]) continue;
    putInt(out, i); putDouble(out, lower[i]); putDouble(out, upper[i]);
  }
}
void getBounds(std::istream& in, Highs& solver, bool row,
               HighsNodeLpReplayResult& result) {
  const uint64_t n = getCount(in);
  std::vector<HighsInt> indices(n);
  std::vector<double> lower(n), upper(n);
  const HighsLp& lp = solver.getLp();
  const auto& old_lower = row ? lp.row_lower_ : lp.col_lower_;
  const auto& old_upper = row ? lp.row_upper_ : lp.col_upper_;
  for (uint64_t i = 0; i < n; ++i) {
    const int64_t index = getInt(in);
    require(index >= 0 && uint64_t(index) < old_lower.size(), "invalid bound index");
    indices[i] = HighsInt(index);
    lower[i] = getDouble(in); upper[i] = getDouble(in);
    ++result.bound_changes;
    if (row && lower[i] == upper[i] && old_lower[index] != old_upper[index])
      ++result.row_pins;
    if (lower[i] < old_lower[index] || upper[i] > old_upper[index])
      ++result.bound_releases;
  }
  if (n)
    require((row ? solver.changeRowsBounds(HighsInt(n), indices.data(), lower.data(), upper.data())
                 : solver.changeColsBounds(HighsInt(n), indices.data(), lower.data(), upper.data()))
                != HighsStatus::kError, "bound update failed");
}
void putOptions(std::ostream& out, const HighsOptions& options) {
  putInt(out, options.records.size());
  for (const auto* record : options.records) {
    putString(out, record->name); putInt(out, int(record->type));
    switch (record->type) {
      case HighsOptionType::kBool:
        putInt(out, *static_cast<const OptionRecordBool*>(record)->value); break;
      case HighsOptionType::kInt:
        putInt(out, *static_cast<const OptionRecordInt*>(record)->value); break;
      case HighsOptionType::kDouble:
        putDouble(out, *static_cast<const OptionRecordDouble*>(record)->value); break;
      case HighsOptionType::kString:
        putString(out, *static_cast<const OptionRecordString*>(record)->value); break;
    }
  }
}
HighsOptions getOptions(std::istream& in) {
  HighsOptions options;
  const uint64_t n = getCount(in);
  require(n == options.records.size(), "option schema changed; use the capture build");
  for (uint64_t i = 0; i < n; ++i) {
    auto* record = options.records[i];
    require(getString(in) == record->name, "option schema changed");
    require(getInt(in) == int(record->type), "invalid option type");
    switch (record->type) {
      case HighsOptionType::kBool:
        *static_cast<OptionRecordBool*>(record)->value = getInt(in) != 0; break;
      case HighsOptionType::kInt:
        *static_cast<OptionRecordInt*>(record)->value = HighsInt(getInt(in)); break;
      case HighsOptionType::kDouble:
        *static_cast<OptionRecordDouble*>(record)->value = getDouble(in); break;
      case HighsOptionType::kString:
        *static_cast<OptionRecordString*>(record)->value = getString(in); break;
    }
  }
  require(options.threads <= 1 && options.parallel != kHighsOnString,
          "parallel replay unsupported");
  // Diagnostics must not write a captured solve's output files.
  options.output_flag = false;
  options.log_file.clear();
  options.solution_file.clear();
  options.write_model_file.clear();
  options.write_basis_file.clear();
  options.write_solution_to_file = false;
  options.setLogOptions();
  return options;
}
double threadCpuSeconds() {
#ifdef _WIN32
  FILETIME created, exited, kernel, user;
  if (!GetThreadTimes(GetCurrentThread(), &created, &exited, &kernel, &user))
    return 0;
  ULARGE_INTEGER k, u;
  k.LowPart = kernel.dwLowDateTime; k.HighPart = kernel.dwHighDateTime;
  u.LowPart = user.dwLowDateTime; u.HighPart = user.dwHighDateTime;
  return 1e-7 * (double(k.QuadPart) + double(u.QuadPart));
#elif defined(CLOCK_THREAD_CPUTIME_ID)
  timespec ts;
  if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) != 0) return 0;
  return double(ts.tv_sec) + 1e-9 * double(ts.tv_nsec);
#else
  return 0;  // unavailable; wall time remains available on every platform
#endif
}
void putTiming(std::ostream& out, const HighsNodeLpTiming& t) {
  putDouble(out, t.solve_wall); putDouble(out, t.ekk_solve); putDouble(out, t.initialise);
  putDouble(out, t.rebuild); putDouble(out, t.choose_row);
  putDouble(out, t.choose_column); putDouble(out, t.ftran);
  putDouble(out, t.dual_update); putDouble(out, t.primal_update);
  putDouble(out, t.factor_update); putInt(out, t.dual_iterations);
  putDouble(out, t.exact_objective); putInt(out, t.exact_objective_checks);
  putInt(out, t.exact_objective_misses);
  putDouble(out, t.exact_btran); putDouble(out, t.exact_price);
  putDouble(out, t.exact_pi_density_sum); putInt(out, t.exact_pi_samples);
  putInt(out, t.exact_price_eligible_nnz); putInt(out, t.exact_price_deferred_nnz);
  putInt(out, t.exact_price_completion_nnz);
  putDouble(out, t.exact_shadow_price);
  putDouble(out, t.exact_shadow_max_product_error);
  putDouble(out, t.exact_shadow_max_bound_error);
  putInt(out, t.exact_shadow_checks); putInt(out, t.exact_shadow_unavailable);
  putInt(out, t.exact_shadow_visited_nnz);
  putInt(out, t.exact_shadow_decision_mismatches); putInt(out, t.exact_shadow_nonfinite);
  putDouble(out, t.exact_row_price);
  putDouble(out, t.exact_row_confirmation_price);
  putDouble(out, t.exact_row_max_product_error);
  putDouble(out, t.exact_row_max_bound_error);
  putInt(out, t.exact_row_checks);
  putInt(out, t.exact_row_unavailable);
  putInt(out, t.exact_row_visited_nnz);
  putInt(out, t.exact_row_confirmations);
  putInt(out, t.exact_row_nonfinite);
  putInt(out, t.exact_row_product_bit_mismatches);
  putInt(out, t.exact_row_decision_mismatches);
  putDouble(out, t.compute_dual);
  putDouble(out, t.compute_dual_btran);
  putDouble(out, t.compute_dual_price);
  putDouble(out, t.compute_primal);
  putDouble(out, t.dual_entry_unperturbed);
  putDouble(out, t.dual_entry_perturbed);
  putDouble(out, t.dual_cleanup);
  putDouble(out, t.dual_cleanup_dual);
  putDouble(out, t.dual_rebuild_dual);
  putDouble(out, t.solve_return);
  putDouble(out, t.solve_return_dual);
  putDouble(out, t.factor_rebuild);
  putDouble(out, t.row_partition);
  putDouble(out, t.dual_setup);
  putDouble(out, t.primal_recovery);
  putInt(out, t.compute_dual_calls);
  putInt(out, t.compute_primal_calls);
  putInt(out, t.dual_cleanup_calls);
  putInt(out, t.solve_return_calls);
  putInt(out, t.factor_rebuild_calls);
  putInt(out, t.row_partition_calls);
  putInt(out, t.cutoff_price_reuse_attempts);
  putInt(out, t.cutoff_price_reuse_hits);
  putInt(out, t.cutoff_price_reuse_state_refusals);
  putInt(out, t.cutoff_price_reuse_pi_refusals);
  putDouble(out, t.infeasibility_proof);
  putDouble(out, t.proof_rowmax);
  putInt(out, t.proof_rowmax_column_builds);
  putInt(out, t.proof_rowmax_matrix_builds);
  putInt(out, t.ekk.compute_dual_calls);
  putDouble(out, t.ekk.compute_dual);
  putInt(out, t.ekk.fresh_dual_reuses);
  putInt(out, t.ekk.compute_primal_calls);
  putDouble(out, t.ekk.compute_primal);
  putInt(out, t.ekk.ar_matrix_builds);
  putDouble(out, t.ekk.ar_matrix_build);
  putInt(out, t.ekk.factor_solve_error_calls);
  putInt(out, t.ekk.factor_solve_error_refactors);
  putDouble(out, t.ekk.factor_solve_error);
  putInt(out, t.ekk.perturbed_dual_solves);
  putInt(out, t.ekk.solve_error_cache_hits);
  putInt(out, t.ekk.primal_reuse_hits);
  putInt(out, t.ekk.perturbed_dual_reuse_hits);
  putInt(out, t.ekk.perturbed_dual_delta_hits);
  putInt(out, t.ekk.perturbed_dual_delta_basic);
  putInt(out, t.ekk.perturbed_dual_misses);
  putInt(out, t.ekk.ar_repartitions);
  putInt(out, t.ekk.ar_repartition_rows);
  putInt(out, t.ekk.ar_row_max_builds);
  putInt(out, t.ekk.primal_delta_hits);
  putInt(out, t.ekk.primal_delta_columns);
  putInt(out, t.ekk.primal_delta_fallbacks);
  putInt(out, t.ekk.persist_checks);
  putInt(out, t.ekk.persist_check_failures);
  putDouble(out, t.ekk.persist_check_max_error);
  putInt(out, t.ekk.invert_calls);
  putInt(out, t.ekk.randvec_regenerations);
  putDouble(out, t.compute_dual_row_price);
  putDouble(out, t.compute_dual_shadow_price);
  putInt(out, t.compute_dual_price_calls);
  putInt(out, t.compute_dual_row_calls);
  putInt(out, t.compute_dual_visited_nnz);
  putInt(out, t.compute_dual_column_nnz);
  putInt(out, t.compute_dual_row_guard_refusals);
  putInt(out, t.compute_dual_row_dense_refusals);
  putInt(out, t.compute_dual_shadow_checks);
  putInt(out, t.compute_dual_shadow_bit_mismatches);
  putDouble(out, t.ar_update);
  putDouble(out, t.ar_update_shadow);
  putDouble(out, t.ar_position_build);
  putInt(out, t.ar_update_calls);
  putInt(out, t.ar_position_updates);
  putInt(out, t.ar_position_fallbacks);
  putInt(out, t.ar_position_builds);
  putInt(out, t.ar_position_build_refusals);
  putInt(out, t.ar_update_shadow_checks);
  putInt(out, t.ar_update_shadow_mismatches);
  putInt(out, t.ar_scan_steps);
  putInt(out, t.ar_scan_entries);
}
HighsNodeLpTiming getTiming(std::istream& in, const int version) {
  HighsNodeLpTiming t;
  t.solve_wall = getDouble(in); t.ekk_solve = getDouble(in); t.initialise = getDouble(in);
  t.rebuild = getDouble(in); t.choose_row = getDouble(in);
  t.choose_column = getDouble(in); t.ftran = getDouble(in);
  t.dual_update = getDouble(in); t.primal_update = getDouble(in);
  t.factor_update = getDouble(in); t.dual_iterations = getCount(in);
  if (version >= 2) {
    t.exact_objective = getDouble(in); t.exact_objective_checks = getCount(in);
    t.exact_objective_misses = getCount(in);
  }
  if (version >= 3) {
    t.exact_btran = getDouble(in); t.exact_price = getDouble(in);
    t.exact_pi_density_sum = getDouble(in); t.exact_pi_samples = getCounter(in);
    t.exact_price_eligible_nnz = getCounter(in); t.exact_price_deferred_nnz = getCounter(in);
    t.exact_price_completion_nnz = getCounter(in);
    t.exact_shadow_price = getDouble(in);
    t.exact_shadow_max_product_error = getDouble(in);
    t.exact_shadow_max_bound_error = getDouble(in);
    t.exact_shadow_checks = getCounter(in); t.exact_shadow_unavailable = getCounter(in);
    t.exact_shadow_visited_nnz = getCounter(in);
    t.exact_shadow_decision_mismatches = getCounter(in); t.exact_shadow_nonfinite = getCounter(in);
  }
  if (version >= 4) {
    t.exact_row_price = getDouble(in);
    t.exact_row_confirmation_price = getDouble(in);
    t.exact_row_max_product_error = getDouble(in);
    t.exact_row_max_bound_error = getDouble(in);
    t.exact_row_checks = getCounter(in);
    t.exact_row_unavailable = getCounter(in);
    t.exact_row_visited_nnz = getCounter(in);
    t.exact_row_confirmations = getCounter(in);
    t.exact_row_nonfinite = getCounter(in);
    t.exact_row_product_bit_mismatches = getCounter(in);
    t.exact_row_decision_mismatches = getCounter(in);
  }
  if (version >= 5) {
    t.compute_dual = getDouble(in);
    t.compute_dual_btran = getDouble(in);
    t.compute_dual_price = getDouble(in);
    t.compute_primal = getDouble(in);
    t.dual_entry_unperturbed = getDouble(in);
    t.dual_entry_perturbed = getDouble(in);
    t.dual_cleanup = getDouble(in);
    t.dual_cleanup_dual = getDouble(in);
    t.dual_rebuild_dual = getDouble(in);
    t.solve_return = getDouble(in);
    t.solve_return_dual = getDouble(in);
    t.factor_rebuild = getDouble(in);
    t.row_partition = getDouble(in);
    t.dual_setup = getDouble(in);
    t.primal_recovery = getDouble(in);
    t.compute_dual_calls = getCounter(in);
    t.compute_primal_calls = getCounter(in);
    t.dual_cleanup_calls = getCounter(in);
    t.solve_return_calls = getCounter(in);
    t.factor_rebuild_calls = getCounter(in);
    t.row_partition_calls = getCounter(in);
  }
  if (version >= 6) {
    t.cutoff_price_reuse_attempts = getCounter(in);
    t.cutoff_price_reuse_hits = getCounter(in);
    t.cutoff_price_reuse_state_refusals = getCounter(in);
    t.cutoff_price_reuse_pi_refusals = getCounter(in);
  }
  if (version >= 7) {
    t.infeasibility_proof = getDouble(in);
    t.proof_rowmax = getDouble(in);
    t.proof_rowmax_column_builds = getCounter(in);
    t.proof_rowmax_matrix_builds = getCounter(in);
  }
  if (version >= 8) {
    t.ekk.compute_dual_calls = getCounter(in);
    t.ekk.compute_dual = getDouble(in);
    t.ekk.fresh_dual_reuses = getCounter(in);
    t.ekk.compute_primal_calls = getCounter(in);
    t.ekk.compute_primal = getDouble(in);
    t.ekk.ar_matrix_builds = getCounter(in);
    t.ekk.ar_matrix_build = getDouble(in);
    t.ekk.factor_solve_error_calls = getCounter(in);
    t.ekk.factor_solve_error_refactors = getCounter(in);
    t.ekk.factor_solve_error = getDouble(in);
    t.ekk.perturbed_dual_solves = getCounter(in);
    t.ekk.solve_error_cache_hits = getCounter(in);
    t.ekk.primal_reuse_hits = getCounter(in);
    t.ekk.perturbed_dual_reuse_hits = getCounter(in);
    t.ekk.perturbed_dual_delta_hits = getCounter(in);
    t.ekk.perturbed_dual_delta_basic = getCounter(in);
    t.ekk.perturbed_dual_misses = getCounter(in);
    t.ekk.ar_repartitions = getCounter(in);
    t.ekk.ar_repartition_rows = getCounter(in);
    t.ekk.ar_row_max_builds = getCounter(in);
    t.ekk.primal_delta_hits = getCounter(in);
    t.ekk.primal_delta_columns = getCounter(in);
    t.ekk.primal_delta_fallbacks = getCounter(in);
    t.ekk.persist_checks = getCounter(in);
    t.ekk.persist_check_failures = getCounter(in);
    t.ekk.persist_check_max_error = getDouble(in);
    t.ekk.invert_calls = getCounter(in);
    t.ekk.randvec_regenerations = getCounter(in);
  }
  if (version >= 9) {
    t.compute_dual_row_price = getDouble(in);
    t.compute_dual_shadow_price = getDouble(in);
    t.compute_dual_price_calls = getCounter(in);
    t.compute_dual_row_calls = getCounter(in);
    t.compute_dual_visited_nnz = getCounter(in);
    t.compute_dual_column_nnz = getCounter(in);
    t.compute_dual_row_guard_refusals = getCounter(in);
    t.compute_dual_row_dense_refusals = getCounter(in);
    t.compute_dual_shadow_checks = getCounter(in);
    t.compute_dual_shadow_bit_mismatches = getCounter(in);
  }
  if (version >= 10) {
    t.ar_update = getDouble(in);
    t.ar_update_shadow = getDouble(in);
    t.ar_position_build = getDouble(in);
    t.ar_update_calls = getCounter(in);
    t.ar_position_updates = getCounter(in);
    t.ar_position_fallbacks = getCounter(in);
    t.ar_position_builds = getCounter(in);
    t.ar_position_build_refusals = getCounter(in);
    t.ar_update_shadow_checks = getCounter(in);
    t.ar_update_shadow_mismatches = getCounter(in);
    t.ar_scan_steps = getCounter(in);
    t.ar_scan_entries = getCounter(in);
  }
  return t;
}
void addTiming(HighsNodeLpTiming& a, const HighsNodeLpTiming& b) {
  a.solve_wall += b.solve_wall; a.ekk_solve += b.ekk_solve; a.initialise += b.initialise;
  a.rebuild += b.rebuild; a.choose_row += b.choose_row;
  a.choose_column += b.choose_column; a.ftran += b.ftran;
  a.dual_update += b.dual_update; a.primal_update += b.primal_update;
  a.factor_update += b.factor_update; a.dual_iterations += b.dual_iterations;
  a.exact_objective += b.exact_objective;
  a.exact_objective_checks += b.exact_objective_checks;
  a.exact_objective_misses += b.exact_objective_misses;
  a.exact_btran += b.exact_btran; a.exact_price += b.exact_price;
  a.exact_pi_density_sum += b.exact_pi_density_sum; a.exact_pi_samples += b.exact_pi_samples;
  a.exact_price_eligible_nnz += b.exact_price_eligible_nnz;
  a.exact_price_deferred_nnz += b.exact_price_deferred_nnz;
  a.exact_price_completion_nnz += b.exact_price_completion_nnz;
  a.exact_shadow_price += b.exact_shadow_price;
  a.exact_shadow_max_product_error = std::max(a.exact_shadow_max_product_error, b.exact_shadow_max_product_error);
  a.exact_shadow_max_bound_error = std::max(a.exact_shadow_max_bound_error, b.exact_shadow_max_bound_error);
  a.exact_shadow_checks += b.exact_shadow_checks; a.exact_shadow_unavailable += b.exact_shadow_unavailable;
  a.exact_shadow_visited_nnz += b.exact_shadow_visited_nnz;
  a.exact_shadow_decision_mismatches += b.exact_shadow_decision_mismatches;
  a.exact_shadow_nonfinite += b.exact_shadow_nonfinite;
  a.exact_row_price += b.exact_row_price;
  a.exact_row_confirmation_price += b.exact_row_confirmation_price;
  a.exact_row_max_product_error = std::max(a.exact_row_max_product_error, b.exact_row_max_product_error);
  a.exact_row_max_bound_error = std::max(a.exact_row_max_bound_error, b.exact_row_max_bound_error);
  a.exact_row_checks += b.exact_row_checks;
  a.exact_row_unavailable += b.exact_row_unavailable;
  a.exact_row_visited_nnz += b.exact_row_visited_nnz;
  a.exact_row_confirmations += b.exact_row_confirmations;
  a.exact_row_nonfinite += b.exact_row_nonfinite;
  a.exact_row_product_bit_mismatches += b.exact_row_product_bit_mismatches;
  a.exact_row_decision_mismatches += b.exact_row_decision_mismatches;
  a.compute_dual += b.compute_dual;
  a.compute_dual_btran += b.compute_dual_btran;
  a.compute_dual_price += b.compute_dual_price;
  a.compute_primal += b.compute_primal;
  a.dual_entry_unperturbed += b.dual_entry_unperturbed;
  a.dual_entry_perturbed += b.dual_entry_perturbed;
  a.dual_cleanup += b.dual_cleanup;
  a.dual_cleanup_dual += b.dual_cleanup_dual;
  a.dual_rebuild_dual += b.dual_rebuild_dual;
  a.solve_return += b.solve_return;
  a.solve_return_dual += b.solve_return_dual;
  a.factor_rebuild += b.factor_rebuild;
  a.row_partition += b.row_partition;
  a.dual_setup += b.dual_setup;
  a.primal_recovery += b.primal_recovery;
  a.compute_dual_calls += b.compute_dual_calls;
  a.compute_primal_calls += b.compute_primal_calls;
  a.dual_cleanup_calls += b.dual_cleanup_calls;
  a.solve_return_calls += b.solve_return_calls;
  a.factor_rebuild_calls += b.factor_rebuild_calls;
  a.row_partition_calls += b.row_partition_calls;
  a.cutoff_price_reuse_attempts += b.cutoff_price_reuse_attempts;
  a.cutoff_price_reuse_hits += b.cutoff_price_reuse_hits;
  a.cutoff_price_reuse_state_refusals += b.cutoff_price_reuse_state_refusals;
  a.cutoff_price_reuse_pi_refusals += b.cutoff_price_reuse_pi_refusals;
  a.infeasibility_proof += b.infeasibility_proof;
  a.proof_rowmax += b.proof_rowmax;
  a.proof_rowmax_column_builds += b.proof_rowmax_column_builds;
  a.proof_rowmax_matrix_builds += b.proof_rowmax_matrix_builds;
  a.compute_dual_row_price += b.compute_dual_row_price;
  a.compute_dual_shadow_price += b.compute_dual_shadow_price;
  a.compute_dual_price_calls += b.compute_dual_price_calls;
  a.compute_dual_row_calls += b.compute_dual_row_calls;
  a.compute_dual_visited_nnz += b.compute_dual_visited_nnz;
  a.compute_dual_column_nnz += b.compute_dual_column_nnz;
  a.compute_dual_row_guard_refusals += b.compute_dual_row_guard_refusals;
  a.compute_dual_row_dense_refusals += b.compute_dual_row_dense_refusals;
  a.compute_dual_shadow_checks += b.compute_dual_shadow_checks;
  a.compute_dual_shadow_bit_mismatches += b.compute_dual_shadow_bit_mismatches;
  a.ar_update += b.ar_update;
  a.ar_update_shadow += b.ar_update_shadow;
  a.ar_position_build += b.ar_position_build;
  a.ar_update_calls += b.ar_update_calls;
  a.ar_position_updates += b.ar_position_updates;
  a.ar_position_fallbacks += b.ar_position_fallbacks;
  a.ar_position_builds += b.ar_position_builds;
  a.ar_position_build_refusals += b.ar_position_build_refusals;
  a.ar_update_shadow_checks += b.ar_update_shadow_checks;
  a.ar_update_shadow_mismatches += b.ar_update_shadow_mismatches;
  a.ar_scan_steps += b.ar_scan_steps;
  a.ar_scan_entries += b.ar_scan_entries;
  a.ekk.add(b.ekk);
}
void reportGroup(std::ostream& out, const char* name,
                 const HighsNodeLpReplayGroup& g) {
  const auto& t = g.timing;
  out << name << ": solves=" << g.solves << " zero_pivot=" << g.zero_pivot
      << " few_pivot=" << g.few_pivot << " iterations=" << g.iterations
      << " solve_s=" << g.solve_seconds << " solve_cpu_s=" << g.solve_cpu_seconds
      << " ekk_s=" << t.ekk_solve
      << " init_s=" << t.initialise << " rebuild_s=" << t.rebuild
      << " choose_row_s=" << t.choose_row << " choose_column_s=" << t.choose_column
      << " ftran_s=" << t.ftran << " dual_update_s=" << t.dual_update
      << " primal_update_s=" << t.primal_update << " factor_update_s=" << t.factor_update
      << " exact_objective_s=" << t.exact_objective
      << " exact_objective_checks=" << t.exact_objective_checks
      << " exact_objective_misses=" << t.exact_objective_misses
      << " exact_btran_s=" << t.exact_btran << " exact_price_s=" << t.exact_price
      << " exact_pi_density=" << (t.exact_pi_samples ? t.exact_pi_density_sum / t.exact_pi_samples : 0)
      << " exact_pi_samples=" << t.exact_pi_samples
      << " exact_eligible_nnz=" << t.exact_price_eligible_nnz
      << " exact_deferred_nnz=" << t.exact_price_deferred_nnz
      << " exact_completion_nnz=" << t.exact_price_completion_nnz
      << " shadow_price_s=" << t.exact_shadow_price
      << " shadow_max_product_error=" << t.exact_shadow_max_product_error
      << " shadow_max_bound_error=" << t.exact_shadow_max_bound_error
      << " shadow_checks=" << t.exact_shadow_checks
      << " shadow_unavailable=" << t.exact_shadow_unavailable
      << " shadow_visited_nnz=" << t.exact_shadow_visited_nnz
      << " shadow_decision_mismatches=" << t.exact_shadow_decision_mismatches
      << " shadow_nonfinite=" << t.exact_shadow_nonfinite
      << " row_price_s=" << t.exact_row_price
      << " row_confirmation_price_s=" << t.exact_row_confirmation_price
      << " row_max_product_error=" << t.exact_row_max_product_error
      << " row_max_bound_error=" << t.exact_row_max_bound_error
      << " row_checks=" << t.exact_row_checks
      << " row_unavailable=" << t.exact_row_unavailable
      << " row_visited_nnz=" << t.exact_row_visited_nnz
      << " row_confirmations=" << t.exact_row_confirmations
      << " row_nonfinite=" << t.exact_row_nonfinite
      << " row_product_bit_mismatches=" << t.exact_row_product_bit_mismatches
      << " row_decision_mismatches=" << t.exact_row_decision_mismatches
      << " compute_dual_s=" << t.compute_dual
      << " compute_dual_btran_s=" << t.compute_dual_btran
      << " compute_dual_price_s=" << t.compute_dual_price
      << " compute_primal_s=" << t.compute_primal
      << " dual_entry_unperturbed_s=" << t.dual_entry_unperturbed
      << " dual_entry_perturbed_s=" << t.dual_entry_perturbed
      << " dual_cleanup_s=" << t.dual_cleanup
      << " dual_cleanup_dual_s=" << t.dual_cleanup_dual
      << " dual_rebuild_dual_s=" << t.dual_rebuild_dual
      << " solve_return_s=" << t.solve_return
      << " solve_return_dual_s=" << t.solve_return_dual
      << " factor_rebuild_s=" << t.factor_rebuild
      << " row_partition_s=" << t.row_partition
      << " dual_setup_s=" << t.dual_setup
      << " primal_recovery_s=" << t.primal_recovery
      << " compute_dual_calls=" << t.compute_dual_calls
      << " compute_primal_calls=" << t.compute_primal_calls
      << " dual_cleanup_calls=" << t.dual_cleanup_calls
      << " solve_return_calls=" << t.solve_return_calls
      << " factor_rebuild_calls=" << t.factor_rebuild_calls
      << " row_partition_calls=" << t.row_partition_calls
      << " cutoff_price_reuse_attempts=" << t.cutoff_price_reuse_attempts
      << " cutoff_price_reuse_hits=" << t.cutoff_price_reuse_hits
      << " cutoff_price_reuse_state_refusals=" << t.cutoff_price_reuse_state_refusals
      << " cutoff_price_reuse_pi_refusals=" << t.cutoff_price_reuse_pi_refusals
      << " infeasibility_proof_s=" << t.infeasibility_proof
      << " proof_rowmax_s=" << t.proof_rowmax
      << " proof_rowmax_column_builds=" << t.proof_rowmax_column_builds
      << " proof_rowmax_matrix_builds=" << t.proof_rowmax_matrix_builds
      << " compute_dual_row_price_s=" << t.compute_dual_row_price
      << " compute_dual_shadow_price_s=" << t.compute_dual_shadow_price
      << " compute_dual_price_calls=" << t.compute_dual_price_calls
      << " compute_dual_row_calls=" << t.compute_dual_row_calls
      << " compute_dual_visited_nnz=" << t.compute_dual_visited_nnz
      << " compute_dual_column_nnz=" << t.compute_dual_column_nnz
      << " compute_dual_row_guard_refusals=" << t.compute_dual_row_guard_refusals
      << " compute_dual_row_dense_refusals=" << t.compute_dual_row_dense_refusals
      << " compute_dual_shadow_checks=" << t.compute_dual_shadow_checks
      << " compute_dual_shadow_bit_mismatches=" << t.compute_dual_shadow_bit_mismatches
      << " ar_update_s=" << t.ar_update
      << " ar_update_shadow_s=" << t.ar_update_shadow
      << " ar_position_build_s=" << t.ar_position_build
      << " ar_update_calls=" << t.ar_update_calls
      << " ar_position_updates=" << t.ar_position_updates
      << " ar_position_fallbacks=" << t.ar_position_fallbacks
      << " ar_position_builds=" << t.ar_position_builds
      << " ar_position_build_refusals=" << t.ar_position_build_refusals
      << " ar_update_shadow_checks=" << t.ar_update_shadow_checks
      << " ar_update_shadow_mismatches=" << t.ar_update_shadow_mismatches
      << " ar_scan_steps=" << t.ar_scan_steps
      << " ar_scan_entries=" << t.ar_scan_entries
      << '\n';
}
// Fixed-cost work counters, serialized for native captures since V8.
void reportEkkWork(std::ostream& out, const char* name,
                   const HighsNodeLpReplayGroup& g) {
  const HighsEkkWorkCounters& e = g.timing.ekk;
  out << name << "_ekk: compute_dual_calls=" << e.compute_dual_calls
      << " compute_dual_s=" << e.compute_dual
      << " fresh_dual_reuses=" << e.fresh_dual_reuses
      << " compute_primal_calls=" << e.compute_primal_calls
      << " compute_primal_s=" << e.compute_primal
      << " ar_matrix_builds=" << e.ar_matrix_builds
      << " ar_matrix_build_s=" << e.ar_matrix_build
      << " factor_solve_error_calls=" << e.factor_solve_error_calls
      << " factor_solve_error_s=" << e.factor_solve_error
      << " factor_solve_error_refactors=" << e.factor_solve_error_refactors
      << " perturbed_dual_solves=" << e.perturbed_dual_solves
      << " solve_error_cache_hits=" << e.solve_error_cache_hits
      << " primal_reuse_hits=" << e.primal_reuse_hits
      << " perturbed_dual_reuse_hits=" << e.perturbed_dual_reuse_hits
      << " perturbed_dual_delta_hits=" << e.perturbed_dual_delta_hits
      << " perturbed_dual_delta_basic=" << e.perturbed_dual_delta_basic
      << " perturbed_dual_misses=" << e.perturbed_dual_misses
      << " ar_repartitions=" << e.ar_repartitions
      << " ar_repartition_rows=" << e.ar_repartition_rows
      << " ar_row_max_builds=" << e.ar_row_max_builds
      << " primal_delta_hits=" << e.primal_delta_hits
      << " primal_delta_columns=" << e.primal_delta_columns
      << " primal_delta_fallbacks=" << e.primal_delta_fallbacks
      << " persist_checks=" << e.persist_checks
      << " persist_check_failures=" << e.persist_check_failures
      << " persist_check_max_error=" << e.persist_check_max_error
      << " invert_calls=" << e.invert_calls
      << " randvec_regenerations=" << e.randvec_regenerations << '\n';
}
}  // namespace

HighsNodeLpTrace::HighsNodeLpTrace(const std::string& filename,
                                 const HighsLp& tree_model)
    : tree_model_(&tree_model) {
  std::ifstream existing(filename, std::ios::binary);
  if (existing.good()) { disable("trace file already exists: " + filename); return; }
  out_.open(filename, std::ios::binary);
  if (!out_) { disable("cannot open trace: " + filename); return; }
  putInt(out_, int64_t(kMagic)); putInt(out_, sizeof(HighsInt));
  putDouble(out_, 1.2345678901234567);
  Highs h;
  putString(out_, h.version()); putString(out_, h.githash());
  for (const char* name : kEnvironment) {
    const char* value = std::getenv(name);
    putString(out_, value ? std::string("set:") + value : "unset");
  }
  const char* shadow = std::getenv("HBS_EKK_CUTOFF_PRICE_SHADOW");
  putString(out_, shadow ? std::string("set:") + shadow : "unset");
  const char* row = std::getenv("HBS_EKK_CUTOFF_ROW_PRICE");
  putString(out_, row ? std::string("set:") + row : "unset");
  const char* reuse = std::getenv("HBS_EKK_CUTOFF_PRICE_REUSE");
  putString(out_, reuse ? std::string("set:") + reuse : "unset");
  const char* rowmax = std::getenv("HBS_EKK_INFEAS_ROWMAX");
  putString(out_, rowmax ? std::string("set:") + rowmax : "unset");
  for (const char* name : kPersistenceEnvironment) {
    const char* value = std::getenv(name);
    putString(out_, value ? std::string("set:") + value : "unset");
  }
  putString(out_, environmentValue(kDualRowPriceEnvironment));
  putString(out_, environmentValue(kDualRowPriceShadowEnvironment));
  putString(out_, environmentValue(kArPositionEnvironment));
  putString(out_, environmentValue(kArPositionShadowEnvironment));
}
HighsNodeLpTrace::~HighsNodeLpTrace() {
  if (out_.is_open()) {
    if (!pending_) putInt(out_, -1);  // complete stream terminator
    out_.close();
  }
}
void HighsNodeLpTrace::disable(const std::string& error) {
  std::cerr << "[node-lp-trace] disabled: " << error << '\n';
  out_.close();
  pending_ = false;
}
bool HighsNodeLpTrace::begin(Highs& solver, bool tree, bool fast) {
  if (!good()) return false;
  try {
    require(!pending_, "overlapping trace solve");
    solver.enableNodeLpTraceTracking();
    const auto& lp = solver.getLp();
    const int epoch_reason = count_ == 0 ? 1 :
        (!sameStructure(previous_, lp) ? 2 : 0) |
        (reset_revision_ != solver.nodeLpTraceResetRevision() ? 4 : 0);
    const bool epoch = epoch_reason != 0;
    const bool basis = epoch || basis_revision_ != solver.nodeLpTraceBasisRevision();
    putInt(out_, count_); putInt(out_, tree); putInt(out_, fast);
    putInt(out_, epoch_reason);
    if (epoch) { putModel(out_, lp); putMetadata(out_, *tree_model_); }
    else {
      putBounds(out_, lp.col_lower_, lp.col_upper_, previous_.col_lower_, previous_.col_upper_);
      putBounds(out_, lp.row_lower_, lp.row_upper_, previous_.row_lower_, previous_.row_upper_);
    }
    putInt(out_, basis);
    if (basis) putBasis(out_, solver.getBasis());
    putOptions(out_, solver.getOptions());
    putDouble(out_, solver.getOptions().time_limit - solver.getRunTime());
    putInt(out_, solver.frozenRandvecLatchedOff());
    require(bool(out_), "trace write failed");
    timing_ = HighsNodeLpTiming();
    pending_ = true;
    return true;
  } catch (const std::exception& e) { disable(e.what()); return false; }
}
void HighsNodeLpTrace::end(Highs& solver, HighsStatus call_status) {
  if (!pending_) return;
  try {
    putInt(out_, int(call_status)); putInt(out_, int(solver.getModelStatus()));
    putDouble(out_, solver.getInfo().objective_function_value);
    putInt(out_, solver.getInfo().simplex_iteration_count);
    putInt(out_, solver.getInfo().num_primal_infeasibilities);
    putInt(out_, solver.getInfo().num_dual_infeasibilities);
    putDouble(out_, solver.getInfo().max_primal_infeasibility);
    putDouble(out_, solver.getInfo().max_dual_infeasibility);
    putDouble(out_, solver.getInfo().sum_primal_infeasibilities);
    putDouble(out_, solver.getInfo().sum_dual_infeasibilities);
    putTiming(out_, timing_);
    putInt(out_, count_);  // footer catches truncated or shifted records
    out_.flush();
    require(bool(out_), "trace write failed");
    previous_ = solver.getLp();
    basis_revision_ = solver.nodeLpTraceBasisRevision();
    reset_revision_ = solver.nodeLpTraceResetRevision();
    ++count_;
    pending_ = false;
  } catch (const std::exception& e) { disable(e.what()); }
}

bool replayNodeLpTrace(const std::string& filename,
                       HighsNodeLpReplayResult& result, std::ostream& report,
                       const bool allow_cutoff_row_price_change,
                       const bool allow_cutoff_price_reuse_change,
                       const bool allow_infeas_rowmax_change,
                       const bool ignore_time_limit,
                       const bool allow_persistence_change,
                       const bool allow_dual_row_price_change,
                       const bool allow_ar_position_change) {
  result = HighsNodeLpReplayResult();
  try {
    std::ifstream in(filename, std::ios::binary);
    require(bool(in), "cannot open trace");
    const int64_t magic = getInt(in);
    require(magic == int64_t(kMagic) || magic == int64_t(kMagicV9) ||
                magic == int64_t(kMagicV8) ||
                magic == int64_t(kMagicV7) || magic == int64_t(kMagicV6) ||
                magic == int64_t(kMagicV5) ||
                magic == int64_t(kMagicV4) ||
                magic == int64_t(kMagicV3) ||
                magic == int64_t(kMagicV2) || magic == int64_t(kMagicV1),
            "invalid trace magic or endianness");
    const int timing_version = magic == int64_t(kMagic) ? 10 :
        magic == int64_t(kMagicV9) ? 9 : magic == int64_t(kMagicV8) ? 8 : magic == int64_t(kMagicV7) ? 7 : magic == int64_t(kMagicV6) ? 6 :
        magic == int64_t(kMagicV5) ? 5 : magic == int64_t(kMagicV4) ? 4 :
        magic == int64_t(kMagicV3) ? 3 : magic == int64_t(kMagicV2) ? 2 : 1;
    require(getInt(in) == sizeof(HighsInt), "HighsInt width differs from capture");
    require(getDouble(in) == 1.2345678901234567, "incompatible double encoding");
    HighsProfiling profiling;
    Highs solver;
    solver.setOptionValue("output_flag", false);
    solver.setOptionValue("threads", 1);
    solver.setOptionValue("parallel", "off");
    // HBS_FREEZE_GUARD_TREE moves the frozen-randvec guard to tree node
    // solves of the MIP relaxation, which replay cannot reproduce: replay
    // then keeps freezing on for every record (no guard at all) and ignores
    // the recorded latch.
    const bool keep_frozen_randvec =
        ::highs::bilevel::util::hbs_env_on("HBS_FREEZE_GUARD_TREE", false);
    if (keep_frozen_randvec) solver.setFrozenRandvecGuardExternal(true);
    require(solver.initializeMultiThreading() == HighsStatus::kOk,
            "serial scheduler initialization failed");
    solver.initializeSingleThreadedProfiling(&profiling);
    const std::string version = getString(in), git = getString(in);
    report << "capture_version=" << version << " capture_git=" << git << '\n';
    for (const char* name : kEnvironment) {
      const std::string expected = getString(in);
      const char* value = std::getenv(name);
      require(expected == (value ? std::string("set:") + value : "unset"),
              "LP environment differs from capture; reproduce recorded LP gates");
    }
    const std::string captured_shadow = timing_version >= 3 ? getString(in) : "unrecorded";
    const char* replay_shadow = std::getenv("HBS_EKK_CUTOFF_PRICE_SHADOW");
    report << "captured_shadow_environment=" << captured_shadow
           << " replay_shadow_environment=" << (replay_shadow ? std::string("set:") + replay_shadow : "unset") << '\n';
    const std::string captured_row = timing_version >= 4 ? getString(in) : "unrecorded";
    const char* row = std::getenv("HBS_EKK_CUTOFF_ROW_PRICE");
    const std::string replay_row = row ? std::string("set:") + row : "unset";
    report << "captured_cutoff_row_environment=" << captured_row
           << " replay_cutoff_row_environment=" << replay_row
           << " cutoff_row_change_allowed=" << allow_cutoff_row_price_change
           << " time_limit_ignored=" << ignore_time_limit
           << " randvec_latch_ignored=" << keep_frozen_randvec << '\n';
    require(timing_version < 4 || captured_row == replay_row || allow_cutoff_row_price_change,
            "cutoff row-pricing environment differs; use --allow-cutoff-row-price-change for an explicit A/B replay");
    const std::string captured_reuse = timing_version >= 6 ? getString(in) : "unrecorded";
    const char* reuse = std::getenv("HBS_EKK_CUTOFF_PRICE_REUSE");
    const std::string replay_reuse = reuse ? std::string("set:") + reuse : "unset";
    report << "captured_cutoff_price_reuse_environment=" << captured_reuse
           << " replay_cutoff_price_reuse_environment=" << replay_reuse
           << " cutoff_price_reuse_change_allowed=" << allow_cutoff_price_reuse_change << '\n';
    require(timing_version < 6 || captured_reuse == replay_reuse || allow_cutoff_price_reuse_change,
            "cutoff price-reuse environment differs; use --allow-cutoff-price-reuse-change for an explicit A/B replay");
    const std::string captured_rowmax = timing_version >= 7 ? getString(in) : "unrecorded";
    const char* rowmax = std::getenv("HBS_EKK_INFEAS_ROWMAX");
    const std::string replay_rowmax = rowmax ? std::string("set:") + rowmax : "unset";
    report << "captured_infeas_rowmax_environment=" << captured_rowmax
           << " replay_infeas_rowmax_environment=" << replay_rowmax
           << " infeas_rowmax_change_allowed=" << allow_infeas_rowmax_change << '\n';
    require(timing_version < 7 || captured_rowmax == replay_rowmax || allow_infeas_rowmax_change,
            "infeasibility row-max environment differs; use --allow-infeas-rowmax-change for an explicit A/B replay");
    for (const char* name : kPersistenceEnvironment) {
      const std::string captured = timing_version >= 8 ? getString(in) : "unrecorded";
      const char* value = std::getenv(name);
      const std::string current = value ? std::string("set:") + value : "unset";
      report << "persistence_environment=" << name << " captured=" << captured
             << " replay=" << current << " change_allowed=" << allow_persistence_change << '\n';
      require(timing_version < 8 || captured == current || allow_persistence_change,
              "persistence environment differs; use --allow-persistence-change for an explicit A/B replay");
    }
    const std::string captured_dual_row =
        timing_version >= 9 ? getString(in) : "unrecorded";
    const std::string captured_dual_row_shadow =
        timing_version >= 9 ? getString(in) : "unrecorded";
    const std::string replay_dual_row = environmentValue(kDualRowPriceEnvironment);
    report << "captured_dual_row_price_environment=" << captured_dual_row
           << " replay_dual_row_price_environment=" << replay_dual_row
           << " dual_row_price_change_allowed=" << allow_dual_row_price_change
           << " captured_dual_row_price_shadow_environment=" << captured_dual_row_shadow
           << " replay_dual_row_price_shadow_environment="
           << environmentValue(kDualRowPriceShadowEnvironment) << '\n';
    require(timing_version < 9 || captured_dual_row == replay_dual_row ||
                allow_dual_row_price_change,
            "dual row-pricing environment differs; use --allow-dual-row-price-change for an explicit A/B replay");
    const std::string captured_ar_position =
        timing_version >= 10 ? getString(in) : "unrecorded";
    const std::string captured_ar_position_shadow =
        timing_version >= 10 ? getString(in) : "unrecorded";
    const std::string replay_ar_position = environmentValue(kArPositionEnvironment);
    report << "captured_ar_position_environment=" << captured_ar_position
           << " replay_ar_position_environment=" << replay_ar_position
           << " ar_position_change_allowed=" << allow_ar_position_change
           << " captured_ar_position_shadow_environment=" << captured_ar_position_shadow
           << " replay_ar_position_shadow_environment="
           << environmentValue(kArPositionShadowEnvironment) << '\n';
    require(timing_version < 10 || captured_ar_position == replay_ar_position ||
                allow_ar_position_change,
            "row-wise position-update environment differs; use --allow-ar-position-change for an explicit A/B replay");
    uint64_t sequence = 0;
    bool complete = false;
    for (;;) {
      const int64_t serial = getInt(in);
      if (serial == -1) { complete = true; break; }
      require(serial == int64_t(sequence), "invalid record sequence");
      const bool tree = getInt(in) != 0, fast = getInt(in) != 0;
      const int64_t epoch_reason = getInt(in);
      require(epoch_reason >= 0 && epoch_reason <= 7, "invalid epoch reason");
      const bool epoch = epoch_reason != 0;
      if (epoch) {
        HighsLp model = getModel(in);
        skipMetadata(in);
        require(solver.clearModel() != HighsStatus::kError, "epoch reset failed");
        require(solver.passModel(model) != HighsStatus::kError, "epoch model rejected");
        ++result.epochs;
        result.structure_epochs += (epoch_reason & 2) != 0;
        result.reset_epochs += (epoch_reason & 4) != 0;
        report << "epoch record=" << serial << " reason=" << epoch_reason
               << " tree=" << tree << " rows=" << model.num_row_
               << " cols=" << model.num_col_ << " nnz=" << model.a_matrix_.value_.size()
               << " matrix_density=" << (model.num_row_ && model.num_col_ ?
                   double(model.a_matrix_.value_.size()) / double(model.num_row_) /
                       double(model.num_col_) : 0.0) << '\n';
      } else {
        require(sequence > 0, "first record must anchor an epoch");
        getBounds(in, solver, false, result);
        getBounds(in, solver, true, result);
      }
      const bool reinstall = getInt(in) != 0;
      if (reinstall) {
        const HighsBasis basis = getBasis(in);
        if (!epoch && basis.valid) {
          const HighsBasis& resident = solver.getBasis();
          if (resident.valid && resident.col_status == basis.col_status &&
              resident.row_status == basis.row_status)
            ++result.identical_reinstalls;
        }
        require((basis.valid ? solver.setBasis(basis, "node LP replay") : solver.setBasis())
                    != HighsStatus::kError, "captured basis rejected");
        if (!epoch) ++result.basis_reinstalls;
      }
      HighsOptions options = getOptions(in);
      // The original per-call time limit was cumulative on a resident Highs.
      // Convert its remaining allowance to this resident replay's clock.
      options.time_limit = std::isfinite(options.time_limit) ?
          solver.getRunTime() + std::max(0.0, getDouble(in)) : getDouble(in);
      // A/B replays of a time-limited capture: wall-clock limits make the
      // tail records nondeterministic under load.
      if (ignore_time_limit) options.time_limit = kHighsInf;
      require(solver.passOptions(options) != HighsStatus::kError, "captured options rejected");
      if (getInt(in)) {
        if (!keep_frozen_randvec) solver.disableFrozenRandvec();
        ++result.randvec_latched_records;
        if (result.randvec_latch_first_record < 0) {
          result.randvec_latch_first_record = serial;
          report << "randvec_latch record=" << serial << " tree=" << tree << '\n';
        }
      }
      const HighsStatus expected_call = HighsStatus(getInt(in));
      const HighsModelStatus expected_status = HighsModelStatus(getInt(in));
      const double expected_objective = getDouble(in);
      const int64_t expected_iterations = getInt(in);
      const int64_t expected_primal_count = getInt(in);
      const int64_t expected_dual_count = getInt(in);
      const double expected_primal_max = getDouble(in);
      const double expected_dual_max = getDouble(in);
      const double expected_primal_sum = getDouble(in);
      const double expected_dual_sum = getDouble(in);
      const HighsNodeLpTiming captured_timing = getTiming(in, timing_version);
      require(getInt(in) == serial, "record footer mismatch");
      HighsNodeLpTiming timing;
      HighsStatus call;
      const auto t0 = std::chrono::steady_clock::now();
      const double cpu0 = threadCpuSeconds();
      {
        HighsNodeLpTimingScope scope(&timing);
        call = fast ? solver.optimizeLpNodeResolve() : solver.optimizeLp();
      }
      const double cpu = threadCpuSeconds() - cpu0;
      const double elapsed = std::chrono::duration<double>(
          std::chrono::steady_clock::now() - t0).count();
      auto& group = tree ? (epoch ? result.tree_anchor :
                           reinstall ? result.tree_restore : result.tree_warm)
                         : result.auxiliary;
      auto& captured = tree ? (epoch ? result.captured_tree_anchor :
                              reinstall ? result.captured_tree_restore : result.captured_tree_warm)
                            : result.captured_auxiliary;
      ++captured.solves;
      captured.zero_pivot += expected_iterations == 0;
      captured.few_pivot += expected_iterations >= 1 && expected_iterations <= 3;
      captured.iterations += uint64_t(std::max<int64_t>(0, expected_iterations));
      captured.solve_seconds += captured_timing.solve_wall;
      addTiming(captured.timing, captured_timing);
      ++group.solves;
      const int64_t iterations = solver.getInfo().simplex_iteration_count;
      group.zero_pivot += iterations == 0;
      group.few_pivot += iterations >= 1 && iterations <= 3;
      group.iterations += uint64_t(std::max<int64_t>(0, iterations));
      if (iterations != expected_iterations) {
        ++result.iteration_deviations;
        report << "iteration_deviation record=" << serial << " tree=" << tree
               << " captured=" << expected_iterations << " replay=" << iterations << '\n';
      }
      group.solve_seconds += elapsed;
      group.solve_cpu_seconds += cpu;
      addTiming(group.timing, timing);
      const bool status_ok = solver.getModelStatus() == expected_status && call == expected_call;
      const double objective = solver.getInfo().objective_function_value;
      {
        uint64_t objective_bits = 0;
        std::memcpy(&objective_bits, &objective, sizeof(objective_bits));
        const uint64_t fields[4] = {uint64_t(call), uint64_t(solver.getModelStatus()),
                                    uint64_t(iterations), objective_bits};
        for (const uint64_t field : fields)
          for (int byte = 0; byte < 8; ++byte) {
            result.outcome_digest ^= (field >> (8 * byte)) & 0xff;
            result.outcome_digest *= 1099511628211ull;
          }
      }
      // A cutoff value, infeasible objective or numerical exit is not an optimum.
      const bool objective_ok = expected_status != HighsModelStatus::kOptimal ||
          (std::isfinite(expected_objective) && std::isfinite(objective) &&
           std::fabs(objective - expected_objective) <=
               1e-7 * std::max(1.0, std::fabs(expected_objective)));
      if (!status_ok || !objective_ok) {
        ++result.mismatches;
        report << "mismatch record=" << serial << " tree=" << tree
               << " expected_status=" << int(expected_status)
               << " status=" << int(solver.getModelStatus())
               << " expected_objective=" << expected_objective
               << " objective=" << objective
               << " source_primal_count=" << expected_primal_count
               << " source_dual_count=" << expected_dual_count
               << " source_primal_max=" << expected_primal_max
               << " source_dual_max=" << expected_dual_max
               << " source_primal_sum=" << expected_primal_sum
               << " source_dual_sum=" << expected_dual_sum
               << " replay_primal_count=" << solver.getInfo().num_primal_infeasibilities
               << " replay_dual_count=" << solver.getInfo().num_dual_infeasibilities
               << " replay_primal_max=" << solver.getInfo().max_primal_infeasibility
               << " replay_dual_max=" << solver.getInfo().max_dual_infeasibility
               << " replay_primal_sum=" << solver.getInfo().sum_primal_infeasibilities
               << " replay_dual_sum=" << solver.getInfo().sum_dual_infeasibilities << '\n';
      }
      ++sequence;
    }
    require(complete && in.peek() == std::char_traits<char>::eof(), "incomplete or trailing trace data");
    report << std::setprecision(9) << "epochs=" << result.epochs
           << " structure_epochs=" << result.structure_epochs << " reset_epochs=" << result.reset_epochs
           << " basis_reinstalls=" << result.basis_reinstalls
           << " bound_changes=" << result.bound_changes << " row_pins=" << result.row_pins
           << " bound_releases=" << result.bound_releases
           << " iteration_deviations=" << result.iteration_deviations << " mismatches=" << result.mismatches
           << " identical_reinstalls=" << result.identical_reinstalls
           << " outcome_digest=" << std::hex << result.outcome_digest << std::dec
           << " randvec_latched_records=" << result.randvec_latched_records
           << " randvec_latch_first_record=" << result.randvec_latch_first_record << '\n';
    reportGroup(report, "captured_tree_warm", result.captured_tree_warm);
    reportGroup(report, "captured_tree_anchor", result.captured_tree_anchor);
    reportGroup(report, "captured_tree_restore", result.captured_tree_restore);
    reportGroup(report, "captured_resident_auxiliary", result.captured_auxiliary);
    reportGroup(report, "tree_warm", result.tree_warm);
    reportGroup(report, "tree_anchor", result.tree_anchor);
    reportGroup(report, "tree_restore", result.tree_restore);
    reportGroup(report, "resident_auxiliary", result.auxiliary);
    reportEkkWork(report, "captured_tree_warm", result.captured_tree_warm);
    reportEkkWork(report, "captured_tree_anchor", result.captured_tree_anchor);
    reportEkkWork(report, "captured_tree_restore", result.captured_tree_restore);
    reportEkkWork(report, "captured_resident_auxiliary", result.captured_auxiliary);
    reportEkkWork(report, "tree_warm", result.tree_warm);
    reportEkkWork(report, "tree_anchor", result.tree_anchor);
    reportEkkWork(report, "tree_restore", result.tree_restore);
    reportEkkWork(report, "resident_auxiliary", result.auxiliary);
    return result.mismatches == 0;
  } catch (const std::exception& e) {
    report << "replay error: " << e.what() << '\n';
    return false;
  }
}
