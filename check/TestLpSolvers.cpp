#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>

#include "HCheckConfig.h"
#include "Highs.h"
#include "bilevel/data/env_flag.hpp"
#include "catch.hpp"
#include "simplex/HEkk.h"
#include "simplex/HEkkDual.h"
#include "util/HighsNodeLpTiming.h"
#include "util/HighsSparseMatrix.h"
#include "util/HVector.h"

const bool dev_run = false;

namespace {
bool cutoffRowTestEnabled() {
  const char* value = std::getenv("HBS_EKK_CUTOFF_ROW_PRICE");
  return !value || std::atoi(value) != 0;
}

bool cutoffPriceReuseTestEnabled() {
#if defined(__FAST_MATH__) || defined(_M_FP_FAST) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  const char* value = std::getenv("HBS_EKK_CUTOFF_PRICE_REUSE");
  return !value || std::atoi(value) != 0;
#endif
}

bool infeasibilityRowMaxTestEnabled() {
#if defined(__FAST_MATH__) || defined(_M_FP_FAST) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  const char* value = std::getenv("HBS_EKK_INFEAS_ROWMAX");
  return !value || std::atoi(value) != 0;
#endif
}

bool dualRowPriceTestEnabled() {
#if defined(__FAST_MATH__) || defined(_M_FP_FAST) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return ::highs::bilevel::util::hbs_env_on("HBS_EKK_DUAL_ROW_PRICE", true);
#endif
}

bool dualRowPriceShadowTestEnabled() {
  return ::highs::bilevel::util::hbs_env_on("HBS_EKK_DUAL_ROW_PRICE_SHADOW",
                                           false);
}

bool repartitionTestEnabled() {
  return ::highs::bilevel::util::hbs_env_on("HBS_EKK_AR_REPARTITION", true);
}

bool arPositionTestEnabled() {
  return ::highs::bilevel::util::hbs_env_on("HBS_EKK_AR_POSITION_UPDATE", true);
}

// Bitwise equality of two partitioned row-wise layouts.
bool sameRowwiseLayout(const HighsSparseMatrix& a, const HighsSparseMatrix& b) {
  return a.start_ == b.start_ && a.p_end_ == b.p_end_ && a.index_ == b.index_ &&
         a.value_.size() == b.value_.size() &&
         std::memcmp(a.value_.data(), b.value_.data(),
                     sizeof(double) * a.value_.size()) == 0;
}

// Check both inverse maps and the selected static translation, including the
// original coefficient bits. A later random pivot need not touch every slot.
void requireArPositionBijection(const HEkk& ekk) {
  REQUIRE(ekk.arPositionsUsable());
  const HighsSparseMatrix& a = ekk.lp_.a_matrix_;
  const HighsSparseMatrix& rows = ekk.ar_matrix_;
  const size_t nnz = a.value_.size();
  REQUIRE(ekk.ar_position_static_map_.size() == nnz);
  REQUIRE(ekk.ar_slot_of_id_.size() == nnz);
  REQUIRE(ekk.ar_id_of_slot_.size() == nnz);
  // Derive canonical positions independently by visiting CSC columns in
  // ascending order; do not use the production static map as the oracle.
  std::vector<HighsInt> canonical_cursor(rows.start_.begin(),
                                         rows.start_.end() - 1);
  std::vector<int8_t> seen(nnz, 0), canonical_seen(nnz, 0);
  for (HighsInt col = 0; col < a.num_col_; ++col) {
    for (HighsInt entry = a.start_[col]; entry < a.start_[col + 1]; ++entry) {
      const HighsInt row = a.index_[entry];
      REQUIRE(row >= 0);
      REQUIRE(row < a.num_row_);
      const HighsInt canonical = canonical_cursor[row]++;
      REQUIRE(canonical >= rows.start_[row]);
      REQUIRE(canonical < rows.start_[row + 1]);
      REQUIRE(ekk.ar_full_index_[canonical] == col);
      REQUIRE(canonical_seen[canonical]++ == 0);
      REQUIRE(std::memcmp(&ekk.ar_full_value_[canonical], &a.value_[entry],
                          sizeof(double)) == 0);

      const HighsInt id = ekk.ar_position_row_ids_ ? canonical : entry;
      if (ekk.ar_position_row_ids_)
        REQUIRE(ekk.ar_position_static_map_[entry] == canonical);
      else
        REQUIRE(ekk.ar_position_static_map_[canonical] == entry);
      const HighsInt slot = ekk.ar_slot_of_id_[id];
      REQUIRE(slot >= rows.start_[row]);
      REQUIRE(slot < rows.start_[row + 1]);
      REQUIRE(rows.index_[slot] == col);
      REQUIRE(ekk.ar_id_of_slot_[slot] == id);
      REQUIRE(seen[slot]++ == 0);
      REQUIRE(std::memcmp(&rows.value_[slot], &a.value_[entry],
                          sizeof(double)) == 0);
    }
  }
  for (HighsInt row = 0; row < a.num_row_; ++row)
    REQUIRE(canonical_cursor[row] == rows.start_[row + 1]);
  REQUIRE(std::all_of(seen.begin(), seen.end(), [](int8_t n) { return n == 1; }));
  REQUIRE(std::all_of(canonical_seen.begin(), canonical_seen.end(),
                      [](int8_t n) { return n == 1; }));
}

// A deterministic pivot on the EKK basis: the variable in row_out leaves,
// variable_in enters. Returns the leaving variable.
HighsInt pivotTestBasis(HEkk& ekk, const HighsInt row_out,
                        const HighsInt variable_in) {
  const HighsInt variable_out = ekk.basis_.basicIndex_[row_out];
  ekk.basis_.basicIndex_[row_out] = variable_in;
  ekk.basis_.nonbasicFlag_[variable_in] = kNonbasicFlagFalse;
  ekk.basis_.nonbasicFlag_[variable_out] = kNonbasicFlagTrue;
  return variable_out;
}

// Pivot `count` times, updating ekk.ar_matrix_ through HEkk::updateMatrix and
// a reference through the scanning HighsSparseMatrix::update, requiring the
// layouts to stay bitwise equal. Returns the number of structural pivots.
HighsInt pivotAndCompare(HEkk& ekk, HighsSparseMatrix& reference,
                         const HighsInt count, uint32_t seed) {
  const HighsInt n = ekk.lp_.num_col_, m = ekk.lp_.num_row_;
  HighsInt structural = 0;
  for (HighsInt k = 0; k < count; ++k) {
    seed = (seed * 1103515245u + 12345u) & 0x7fffffffu;
    const HighsInt row_out = HighsInt(seed % uint32_t(m));
    // Prefer structural entering columns, with occasional logicals.
    HighsInt variable_in = -1;
    for (HighsInt probe = 0; probe < n + m; ++probe) {
      const HighsInt candidate =
          HighsInt((seed / 7 + uint32_t(probe) * 13) % uint32_t(n + m));
      if (ekk.basis_.nonbasicFlag_[candidate] == kNonbasicFlagTrue &&
          (candidate < n || seed % 5 == 0)) {
        variable_in = candidate;
        break;
      }
    }
    REQUIRE(variable_in >= 0);
    const HighsInt variable_out = pivotTestBasis(ekk, row_out, variable_in);
    if (variable_in < n || variable_out < n) ++structural;
    ekk.updateMatrix(variable_in, variable_out);
    reference.update(variable_in, variable_out, ekk.lp_.a_matrix_);
    REQUIRE(sameRowwiseLayout(ekk.ar_matrix_, reference));
  }
  return structural;
}

// A column-wise matrix with the given column lengths: column j holds rows
// 0..len-1 (ascending) with varied, sign-mixed values.
HighsLp dualRowPriceTestLp(const HighsInt num_row,
                           const std::vector<HighsInt>& lengths) {
  HighsLp lp;
  lp.num_row_ = num_row;
  lp.num_col_ = HighsInt(lengths.size());
  lp.col_cost_.assign(lp.num_col_, 1);
  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, 10);
  lp.row_lower_.assign(lp.num_row_, -kHighsInf);
  lp.row_upper_.assign(lp.num_row_, 1);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_row_ = num_row;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.start_ = {0};
  for (HighsInt col = 0; col < lp.num_col_; ++col) {
    for (HighsInt row = 0; row < lengths[col]; ++row) {
      lp.a_matrix_.index_.push_back(row);
      const double magnitude = 1 + 0.1 * double((col * 7 + row * 3) % 11);
      lp.a_matrix_.value_.push_back(((col + row) % 3 == 0 ? -1 : 1) * magnitude);
    }
    lp.a_matrix_.start_.push_back(HighsInt(lp.a_matrix_.index_.size()));
  }
  return lp;
}

// Set up the EKK state used by computeDual's PRICE: basic logicals except
// for the listed basic structural columns, and a resident row matrix.
void setupDualRowPriceEkk(HEkk& ekk, const HighsLp& lp,
                          const std::vector<HighsInt>& basic_cols = {}) {
  ekk.lp_ = lp;
  const HighsInt n = lp.num_col_, m = lp.num_row_;
  ekk.simplex_in_scaled_space_ = false;
  ekk.basis_.setup(n, m);
  ekk.basis_.nonbasicFlag_.assign(n + m, kNonbasicFlagTrue);
  for (HighsInt row = 0; row < m; ++row) {
    ekk.basis_.basicIndex_[row] = n + row;
    ekk.basis_.nonbasicFlag_[n + row] = kNonbasicFlagFalse;
  }
  for (size_t k = 0; k < basic_cols.size(); ++k) {
    const HighsInt col = basic_cols[k];
    ekk.basis_.nonbasicFlag_[n + HighsInt(k)] = kNonbasicFlagTrue;
    ekk.basis_.basicIndex_[k] = col;
    ekk.basis_.nonbasicFlag_[col] = kNonbasicFlagFalse;
  }
  ekk.info_.simplex_strategy = kSimplexStrategyDualPlain;
  ekk.status_.has_ar_matrix = false;
  ekk.initialisePartitionedRowwiseMatrix();
}

// Column-oracle products and the dual-PRICE products must agree bit for bit,
// including the index list. Returns the choice for the caller to check.
HEkk::DualRowPriceChoice requireDualPriceMatchesColumns(HEkk& ekk,
                                                        const HVector& pi) {
  HVector oracle, candidate;
  oracle.setup(ekk.lp_.num_col_);
  candidate.setup(ekk.lp_.num_col_);
  ekk.lp_.a_matrix_.priceByColumnSelect(ekk.basis_.nonbasicFlag_.data(), oracle,
                                        pi);
  ekk.computeDualPrice(pi, candidate);
  REQUIRE(std::memcmp(oracle.array.data(), candidate.array.data(),
                      sizeof(double) * ekk.lp_.num_col_) == 0);
  REQUIRE(candidate.count == oracle.count);
  REQUIRE(std::equal(candidate.index.begin(),
                     candidate.index.begin() + candidate.count,
                     oracle.index.begin()));
  uint64_t row_nnz = 0, column_nnz = 0;
  return ekk.dualRowPriceChoice(pi, row_nnz, column_nnz);
}

HighsLp denseCutoffTestLp(const bool ordered = true) {
  // The active first row is the fixed-column example below. Free rows leave
  // pi sparse; the extra expensive columns make scans/packing economical.
  HighsLp lp;
  lp.num_col_ = 20;
  lp.num_row_ = 16;
  lp.col_cost_.assign(lp.num_col_, 100);
  lp.col_cost_[0] = 1;
  lp.col_cost_[1] = 2;
  lp.col_cost_[2] = 0;
  lp.col_cost_[3] = 4;
  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, 10);
  lp.col_upper_[2] = 0;
  lp.col_lower_[3] = lp.col_upper_[3] = -1;
  lp.row_lower_.assign(lp.num_row_, -kHighsInf);
  lp.row_upper_.assign(lp.num_row_, kHighsInf);
  lp.row_lower_[0] = 1;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_.clear();
  for (HighsInt col = 0; col <= lp.num_col_; ++col)
    lp.a_matrix_.start_.push_back(col * lp.num_row_);
  for (HighsInt col = 0; col < lp.num_col_; ++col)
    for (HighsInt row = 0; row < lp.num_row_; ++row) {
      lp.a_matrix_.index_.push_back(ordered ? row : lp.num_row_ - 1 - row);
      lp.a_matrix_.value_.push_back(1);
    }
  return lp;
}
}  // namespace

TEST_CASE("dual cutoff retains fixed column contributions and releases",
          "[highs_lp_solver]") {
  // min x + 2 y + 4 w, x + y + z + w >= 1,
  // x,y >= 0, z=0, w=-1. Optimum -2; fixing x=0 raises it to 0.
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 2, 0, 4};
  lp.col_lower_ = {0, 0, 0, -1};
  lp.col_upper_ = {10, 10, 0, -1};
  lp.row_lower_ = {1};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 4;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1, 2, 3, 4};
  lp.a_matrix_.index_ = {0, 0, 0, 0};
  lp.a_matrix_.value_ = {1, 1, 1, 1};
  Highs highs;
  REQUIRE(highs.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("solver", "simplex") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
          HighsStatus::kOk);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(highs.getInfo().objective_function_value == Approx(-2));
  REQUIRE(highs.setOptionValue("objective_bound", -1) == HighsStatus::kOk);
  REQUIRE(highs.changeColBounds(0, 0, 0) == HighsStatus::kOk);
  REQUIRE(highs.changeRowBounds(0, 1, 1) == HighsStatus::kOk);
  HighsNodeLpTiming timing;
  {
    HighsNodeLpTimingScope scope(&timing);
    REQUIRE(highs.run() == HighsStatus::kOk);
  }
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kObjectiveBound);
  REQUIRE(timing.exact_objective_checks > 0);
  if (cutoffPriceReuseTestEnabled()) {
    REQUIRE(timing.cutoff_price_reuse_attempts == 1);
    REQUIRE(timing.cutoff_price_reuse_hits == 1);
    REQUIRE(timing.cutoff_price_reuse_state_refusals == 0);
    REQUIRE(timing.cutoff_price_reuse_pi_refusals == 0);
  } else {
    REQUIRE(timing.cutoff_price_reuse_attempts == 0);
    REQUIRE(timing.cutoff_price_reuse_hits == 0);
  }
  REQUIRE(highs.getSolution().col_dual[2] == Approx(-2));
  REQUIRE(highs.getSolution().col_dual[3] == Approx(2));
  // Release a skipped zero column with negative reduced cost and the row pin.
  REQUIRE(highs.setOptionValue("objective_bound", kHighsInf) == HighsStatus::kOk);
  REQUIRE(highs.changeColBounds(2, 0, 10) == HighsStatus::kOk);
  REQUIRE(highs.changeRowBounds(0, 1, kHighsInf) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(highs.getInfo().objective_function_value == Approx(-4));
  REQUIRE(highs.getSolution().col_value[2] == Approx(2));
  highs.resetGlobalScheduler(true);
}

TEST_CASE("scaled infeasibility proof avoids row matrix reconstruction",
          "[highs_lp_solver]") {
  // 1024*x >= 2048 with 0 <= x <= 1 is infeasible. The scaled proof must
  // still certify the original unscaled LP. Releasing the upper bound to 3
  // then checks that normal solver setup recovers after proof-local work.
  HighsLp lp;
  lp.num_col_ = lp.num_row_ = 1;
  lp.col_cost_ = {0};
  lp.col_lower_ = {0};
  lp.col_upper_ = {1};
  lp.row_lower_ = {2048};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1024};
  Highs highs;
  REQUIRE(highs.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("threads", 1) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("solver", "simplex") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
          HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_scale_strategy",
                               kSimplexScaleStrategyForcedEquilibration) ==
          HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_unscaled_solution_strategy",
                               kSimplexUnscaledSolutionStrategyRefine) ==
          HighsStatus::kOk);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  HighsNodeLpTiming timing;
  {
    HighsNodeLpTimingScope scope(&timing);
    REQUIRE(highs.run() == HighsStatus::kOk);
  }
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kInfeasible);
  REQUIRE(highs.getLp().scale_.has_scaling);
  if (infeasibilityRowMaxTestEnabled()) {
    REQUIRE(timing.proof_rowmax_column_builds == 1);
    REQUIRE(timing.proof_rowmax_matrix_builds == 0);
  } else {
    REQUIRE(timing.proof_rowmax_column_builds == 0);
    REQUIRE(timing.proof_rowmax_matrix_builds == 1);
  }
  // Counters prove the timed work ran even on a clock whose resolution rounds
  // this small solve's elapsed time down to zero.
  REQUIRE(timing.proof_rowmax_column_builds + timing.proof_rowmax_matrix_builds >
          0);
  REQUIRE(timing.infeasibility_proof >= 0);
  REQUIRE(timing.proof_rowmax >= 0);
  bool has_ray = false;
  std::vector<double> ray(1);
  REQUIRE(highs.getDualRay(has_ray, ray.data()) == HighsStatus::kOk);
  REQUIRE(has_ray);
  REQUIRE(std::isfinite(ray[0]));
  REQUIRE(ray[0] > 0);
  // The row combination's lower bound exceeds the maximum over the box.
  REQUIRE(ray[0] * lp.row_lower_[0] >
          ray[0] * lp.a_matrix_.value_[0] * lp.col_upper_[0]);
  REQUIRE(highs.changeColBounds(0, 0, 3) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(highs.getSolution().col_value[0] >= 2 - 1e-7);
  REQUIRE(highs.getSolution().col_value[0] <= 3 + 1e-7);
  highs.resetGlobalScheduler(true);
}

TEST_CASE("infeasibility row maxima preserve filtering and failed proof recovery",
          "[highs_lp_solver]") {
  Highs settings;
  REQUIRE(settings.setOptionValue("output_flag", false) == HighsStatus::kOk);
  HighsOptions options = settings.getOptions();
  HighsTimer timer;
  HEkk ekk;
  ekk.options_ = &options;
  ekk.timer_ = &timer;
  HighsLp& lp = ekk.lp_;
  lp.num_col_ = lp.num_row_ = 1;
  lp.col_cost_ = {0};
  lp.col_lower_ = {0};
  lp.col_upper_ = {1};
  lp.row_lower_ = {3};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {2};
  HVector pi;
  pi.setup(1);
  pi.count = 1;
  pi.index[0] = 0;
  pi.array[0] = 1;
  bool expected_proof = true, resident = false, no_rows = false;
  bool expect_filtered_multiplier = false;
  SECTION("finite maxima") {}
  SECTION("empty rows retain the minus one sentinel") {
    lp.a_matrix_.start_ = {0, 0};
    lp.a_matrix_.index_.clear();
    lp.a_matrix_.value_.clear();
  }
  SECTION("inclusive tiny threshold filters the multiplier") {
    lp.a_matrix_.value_[0] = options.small_matrix_value;
    expected_proof = false;
    expect_filtered_multiplier = true;
  }
  SECTION("value above tiny threshold retains the multiplier") {
    lp.a_matrix_.value_[0] =
        std::nextafter(options.small_matrix_value, kHighsInf);
  }
  SECTION("maximum considers negative entries in all columns") {
    lp.num_col_ = lp.a_matrix_.num_col_ = 2;
    lp.col_cost_.push_back(0);
    lp.col_lower_ = lp.col_upper_ = {0, 0};
    lp.a_matrix_.start_ = {0, 1, 2};
    lp.a_matrix_.index_.push_back(0);
    lp.a_matrix_.value_.push_back(-4);
    pi.array[0] = options.small_matrix_value / 3;
    lp.row_lower_[0] = 1e9;
  }
  SECTION("resident row matrix keeps the original path") { resident = true; }
  SECTION("empty proof does not prepare any maxima") {
    pi.count = 0;
    pi.array[0] = 0;
    expected_proof = false;
    no_rows = true;
  }
  SECTION("zero gap refuses the proof and allows ordinary row setup") {
    lp.row_lower_[0] = 2;
    expected_proof = false;
  }
  ekk.basis_.setup(lp.num_col_, lp.num_row_);
  ekk.basis_.nonbasicFlag_.assign(lp.num_col_ + lp.num_row_, 1);
  ekk.basis_.nonbasicFlag_[lp.num_col_] = 0;
  if (resident) ekk.initialisePartitionedRowwiseMatrix();
  HighsNodeLpTiming timing;
  {
    HighsNodeLpTimingScope scope(&timing);
    REQUIRE(ekk.proofOfPrimalInfeasibility(pi, 1, 0) == expected_proof);
  }
  if (expect_filtered_multiplier) REQUIRE(pi.array[0] == 0);
  if (resident || no_rows) {
    REQUIRE(timing.proof_rowmax_column_builds == 0);
    REQUIRE(timing.proof_rowmax_matrix_builds == 0);
    REQUIRE(ekk.status_.has_ar_matrix == resident);
  } else if (infeasibilityRowMaxTestEnabled()) {
    REQUIRE(timing.proof_rowmax_column_builds == 1);
    REQUIRE(timing.proof_rowmax_matrix_builds == 0);
    REQUIRE_FALSE(ekk.status_.has_ar_matrix);
  } else {
    REQUIRE(timing.proof_rowmax_column_builds == 0);
    REQUIRE(timing.proof_rowmax_matrix_builds == 1);
    REQUIRE(ekk.status_.has_ar_matrix);
  }
  if (!expected_proof) {
    // A failed proof cannot mark row storage valid or obstruct the normal
    // setup needed for the ensuing unscaled solve.
    ekk.initialisePartitionedRowwiseMatrix();
    REQUIRE(ekk.status_.has_ar_matrix);
    REQUIRE(ekk.ar_matrix_.debugPartitionOk(ekk.basis_.nonbasicFlag_.data()));
  }
}

TEST_CASE("dual cutoff retains a usable warm basis", "[highs_lp_solver]") {
  Highs highs;
  REQUIRE(highs.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("solver", "simplex") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
          HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("objective_bound", -45.876) == HighsStatus::kOk);
  REQUIRE(highs.readModel(std::string(HIGHS_DIR) + "/check/instances/e226.mps") ==
          HighsStatus::kOk);
  HighsNodeLpTiming timing;
  {
    HighsNodeLpTimingScope scope(&timing);
    REQUIRE(highs.run() == HighsStatus::kOk);
  }
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kObjectiveBound);
  REQUIRE(timing.exact_objective_checks > 0);
  const auto& basis = highs.getBasis();
  const auto& solution = highs.getSolution();
  REQUIRE(basis.valid);
  REQUIRE(solution.dual_valid);
  HighsInt num_basic_columns = 0;
  for (HighsInt i = 0; i < highs.getNumCol(); ++i) {
    if (basis.col_status[i] != HighsBasisStatus::kBasic) continue;
    ++num_basic_columns;
    REQUIRE(solution.col_dual[i] == 0);
  }
  REQUIRE(num_basic_columns > 0);
  // Resume directly from the cutoff's native state, without a basis reinstall.
  REQUIRE(highs.setOptionValue("objective_bound", kHighsInf) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(highs.getInfo().objective_function_value ==
          Approx(-11.6389290663705).epsilon(1e-10));
  highs.resetGlobalScheduler(true);
}

TEST_CASE("dual cutoff shadow is observational", "[.cutoff_price_shadow]") {
  // Explicitly selected with HBS_EKK_CUTOFF_PRICE_SHADOW=1. The no-sink arm
  // controls for the enabled environment; the diagnostic cannot fire there.
  const char* enabled = std::getenv("HBS_EKK_CUTOFF_PRICE_SHADOW");
  REQUIRE(enabled != nullptr);
  REQUIRE(std::atoi(enabled) != 0);
  struct Result {
    HighsModelStatus cutoff_status;
    HighsInfo cutoff_info;
    HighsBasis cutoff_basis;
    HighsSolution cutoff_solution;
    HighsSimplexStats cutoff_stats;
    HighsInfo released_info;
    HighsBasis released_basis;
    HighsSolution released_solution;
    HighsNodeLpTiming timing;
  };
  auto run = [](bool timed) {
    // Same model as the fixed-column regression: both zero and nonzero
    // fixings, a row pin, a successful cutoff and a subsequent bound release.
    HighsLp lp;
    lp.num_col_ = 4;
    lp.num_row_ = 1;
    lp.col_cost_ = {1, 2, 0, 4};
    lp.col_lower_ = {0, 0, 0, -1};
    lp.col_upper_ = {10, 10, 0, -1};
    lp.row_lower_ = {1};
    lp.row_upper_ = {kHighsInf};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.num_col_ = 4;
    lp.a_matrix_.num_row_ = 1;
    lp.a_matrix_.start_ = {0, 1, 2, 3, 4};
    lp.a_matrix_.index_ = {0, 0, 0, 0};
    lp.a_matrix_.value_ = {1, 1, 1, 1};
    Highs highs;
    REQUIRE(highs.setOptionValue("output_flag", false) == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("threads", 1) == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("solver", "simplex") == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
            HighsStatus::kOk);
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getInfo().objective_function_value == Approx(-2));
    REQUIRE(highs.setOptionValue("objective_bound", -1) == HighsStatus::kOk);
    REQUIRE(highs.changeColBounds(0, 0, 0) == HighsStatus::kOk);
    REQUIRE(highs.changeRowBounds(0, 1, 1) == HighsStatus::kOk);
    Result result;
    {
      HighsNodeLpTimingScope scope(timed ? &result.timing : nullptr);
      REQUIRE(highs.run() == HighsStatus::kOk);
    }
    result.cutoff_status = highs.getModelStatus();
    result.cutoff_info = highs.getInfo();
    result.cutoff_basis = highs.getBasis();
    result.cutoff_solution = highs.getSolution();
    result.cutoff_stats = highs.getSimplexStats();
    REQUIRE(result.cutoff_status == HighsModelStatus::kObjectiveBound);
    REQUIRE(highs.setOptionValue("objective_bound", kHighsInf) == HighsStatus::kOk);
    REQUIRE(highs.changeColBounds(2, 0, 10) == HighsStatus::kOk);
    REQUIRE(highs.changeRowBounds(0, 1, kHighsInf) == HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(highs.getInfo().objective_function_value == Approx(-4));
    result.released_info = highs.getInfo();
    result.released_basis = highs.getBasis();
    result.released_solution = highs.getSolution();
    highs.resetGlobalScheduler(true);
    return result;
  };
  const Result control = run(false);
  const Result observed = run(true);
  REQUIRE(control.timing.exact_shadow_checks == 0);
  REQUIRE(observed.timing.exact_objective_checks > 0);
  REQUIRE(observed.timing.exact_shadow_checks ==
          observed.timing.exact_objective_checks);
  REQUIRE(observed.timing.exact_shadow_unavailable == 0);
  REQUIRE(observed.timing.exact_shadow_decision_mismatches == 0);
  REQUIRE(observed.timing.exact_shadow_nonfinite == 0);
  REQUIRE(observed.timing.exact_shadow_max_product_error == 0);
  REQUIRE(observed.timing.exact_shadow_max_bound_error == 0);
  REQUIRE(observed.timing.exact_pi_samples ==
          observed.timing.exact_objective_checks);
  REQUIRE(observed.timing.exact_pi_density_sum > 0);
  REQUIRE(observed.timing.exact_price_eligible_nnz > 0);
  REQUIRE(observed.timing.exact_price_deferred_nnz > 0);
  REQUIRE(observed.timing.exact_price_completion_nnz > 0);
  REQUIRE(observed.timing.exact_shadow_visited_nnz > 0);
  REQUIRE(observed.cutoff_status == control.cutoff_status);
  REQUIRE(observed.cutoff_info.objective_function_value ==
          control.cutoff_info.objective_function_value);
  REQUIRE(observed.cutoff_info.simplex_iteration_count ==
          control.cutoff_info.simplex_iteration_count);
  REQUIRE(observed.cutoff_basis.col_status == control.cutoff_basis.col_status);
  REQUIRE(observed.cutoff_basis.row_status == control.cutoff_basis.row_status);
  REQUIRE(observed.cutoff_solution.col_value == control.cutoff_solution.col_value);
  REQUIRE(observed.cutoff_solution.row_value == control.cutoff_solution.row_value);
  REQUIRE(observed.cutoff_solution.col_dual == control.cutoff_solution.col_dual);
  REQUIRE(observed.cutoff_solution.row_dual == control.cutoff_solution.row_dual);
  REQUIRE(observed.cutoff_stats.col_aq_density == control.cutoff_stats.col_aq_density);
  REQUIRE(observed.cutoff_stats.row_ep_density == control.cutoff_stats.row_ep_density);
  REQUIRE(observed.cutoff_stats.row_ap_density == control.cutoff_stats.row_ap_density);
  REQUIRE(observed.cutoff_stats.row_DSE_density == control.cutoff_stats.row_DSE_density);
  REQUIRE(observed.released_info.objective_function_value ==
          control.released_info.objective_function_value);
  REQUIRE(observed.released_info.simplex_iteration_count ==
          control.released_info.simplex_iteration_count);
  REQUIRE(observed.released_basis.col_status == control.released_basis.col_status);
  REQUIRE(observed.released_basis.row_status == control.released_basis.row_status);
  REQUIRE(observed.released_solution.col_value == control.released_solution.col_value);
  REQUIRE(observed.released_solution.row_value == control.released_solution.row_value);
  REQUIRE(observed.released_solution.col_dual == control.released_solution.col_dual);
  REQUIRE(observed.released_solution.row_dual == control.released_solution.row_dual);
}

TEST_CASE("dual cutoff shadow records zero pi", "[.cutoff_price_shadow]") {
  const char* enabled = std::getenv("HBS_EKK_CUTOFF_PRICE_SHADOW");
  REQUIRE(enabled != nullptr);
  REQUIRE(std::atoi(enabled) != 0);
  // Every feasible solution has objective zero, so a cutoff at -1 can be
  // established from the logical basis before a pivot, with pi exactly zero.
  HighsLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 1;
  lp.col_cost_ = {0};
  lp.col_lower_ = {0};
  lp.col_upper_ = {1};
  lp.row_lower_ = {1};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 1;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  Highs highs;
  REQUIRE(highs.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("threads", 1) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("solver", "simplex") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
          HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("objective_bound", -1) == HighsStatus::kOk);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  HighsNodeLpTiming timing;
  {
    HighsNodeLpTimingScope scope(&timing);
    REQUIRE(highs.run() == HighsStatus::kOk);
  }
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kObjectiveBound);
  REQUIRE(timing.exact_objective_checks > 0);
  REQUIRE(timing.exact_pi_samples == timing.exact_objective_checks);
  REQUIRE(timing.exact_pi_density_sum == 0);
  REQUIRE(timing.exact_price_eligible_nnz == 0);
  REQUIRE(timing.exact_price_deferred_nnz == 0);
  REQUIRE(timing.exact_price_completion_nnz == 0);
  REQUIRE(timing.exact_shadow_checks == timing.exact_objective_checks);
  REQUIRE(timing.exact_shadow_visited_nnz == 0);
  REQUIRE(timing.exact_shadow_decision_mismatches == 0);
  REQUIRE(timing.exact_shadow_nonfinite == 0);
  highs.resetGlobalScheduler(true);
}

TEST_CASE("cutoff row pricing exposes existing cancellation and tiny rules",
          "[highs_lp_solver]") {
  HighsSparseMatrix columns;
  columns.format_ = MatrixFormat::kColwise;
  columns.num_row_ = 3;
  columns.num_col_ = 4;
  // Empty trailing columns keep this example in the hyper-sparse prefix.
  columns.start_ = {0, 3, 4, 4, 4};
  columns.index_ = {0, 1, 2, 0};
  columns.value_ = {1, -1 + 1e-15, 2e-14, kHighsTiny};
  HVector pi;
  pi.setup(3);
  pi.count = 3;
  pi.index = {0, 1, 2};
  pi.array = {1, 1, 1};
  const int8_t nonbasic[] = {1, 1, 1, 1};
  HighsSparseMatrix rows;
  rows.createRowwisePartitioned(columns, nonbasic);
  HVector column_result, row_result;
  column_result.setup(4);
  row_result.setup(4);
  columns.priceByColumnSelect(nonbasic, column_result, pi);
  rows.priceByRow(false, row_result, pi);
  // The column kernel preserves the small residual of 1 + (-1 + 1e-15).
  // Row pricing drops it at the intermediate update, before adding 2e-14.
  REQUIRE(column_result.array[0] > row_result.array[0]);
  REQUIRE(row_result.array[0] == 2e-14);
  REQUIRE(column_result.array[0] - row_result.array[0] > 5e-16);
  // The column kernel keeps strictly >kHighsTiny; row tight() keeps >=.
  REQUIRE(column_result.array[1] == 0);
  REQUIRE(row_result.array[1] == kHighsTiny);
}

TEST_CASE("ordered cutoff row pricing preserves cancellation tiny and row order",
          "[highs_lp_solver]") {
  HighsSparseMatrix columns;
  columns.format_ = MatrixFormat::kColwise;
  columns.num_row_ = 3;
  columns.num_col_ = 4;
  columns.start_ = {0, 3, 4, 5, 6};
  columns.index_ = {0, 1, 2, 0, 0, 0};
  columns.value_ = {1, -1 + 1e-15, 2e-14, kHighsTiny, 3, 5};
  REQUIRE(columns.hasOrderedFiniteColumns());
  HVector pi;
  pi.setup(3);
  pi.array = {1, 1, 1};
  // Unordered indices and a real dense-count sentinel must both be ignored.
  pi.count = 3;
  pi.index = {2, 0, 1};
  int8_t nonbasic[] = {1, 1, 1, 1};
  HighsSparseMatrix rows;
  rows.createRowwisePartitioned(columns, nonbasic);
  HVector oracle, candidate;
  oracle.setup(4);
  candidate.setup(4);
  for (const HighsInt count : {HighsInt(3), HighsInt(-3)}) {
    pi.count = count;
    oracle.clear();
    candidate.clear();
    columns.priceByColumnSelect(nonbasic, oracle, pi);
    rows.priceByRowSelectOrdered(nonbasic, candidate, pi);
    REQUIRE(candidate.array == oracle.array);
    REQUIRE(candidate.count == oracle.count);
    REQUIRE(std::equal(candidate.index.begin(),
                       candidate.index.begin() + candidate.count,
                       oracle.index.begin()));
    REQUIRE(candidate.array[0] > 2e-14);
    REQUIRE(candidate.array[1] == 0);
  }
  // Make column 2 basic, then return it to the nonbasic prefix. The swaps
  // change per-row column order, which must not change any column's row order.
  rows.update(2, columns.num_col_ + 1, columns);
  nonbasic[2] = 0;
  REQUIRE(rows.debugPartitionOk(nonbasic));
  REQUIRE(rows.index_[rows.start_[0] + 2] == 3);
  candidate.clear();
  rows.priceByRowSelectOrdered(nonbasic, candidate, pi);
  REQUIRE(candidate.array[2] == 0);
  rows.update(columns.num_col_ + 1, 2, columns);
  nonbasic[2] = 1;
  REQUIRE(rows.debugPartitionOk(nonbasic));
  candidate.clear();
  rows.priceByRowSelectOrdered(nonbasic, candidate, pi);
  REQUIRE(candidate.array == oracle.array);
  pi.array[1] = 0;
  candidate.clear();
  oracle.clear();
  rows.priceByRowSelectOrdered(nonbasic, candidate, pi);
  columns.priceByColumnSelect(nonbasic, oracle, pi);
  REQUIRE(candidate.array == oracle.array);
}

TEST_CASE("ordered cutoff row pricing checks FMA column equality on this build",
          "[highs_lp_solver]") {
  HighsSparseMatrix columns;
  columns.format_ = MatrixFormat::kColwise;
  columns.num_row_ = 2;
  columns.num_col_ = 1;
  columns.start_ = {0, 2};
  columns.index_ = {0, 1};
  const double delta = std::ldexp(1.0, -27);
  columns.value_ = {-1024, 1 - delta};
  HVector pi, oracle, candidate;
  pi.setup(2);
  pi.array = {1, 1024 * (1 + delta)};
  pi.count = -2;
  oracle.setup(1);
  candidate.setup(1);
  const int8_t select[] = {1};
  HighsSparseMatrix rows;
  rows.createRowwisePartitioned(columns, select);
  columns.priceByColumnSelect(select, oracle, pi);
  rows.priceByRowSelectOrdered(select, candidate, pi);
  const double fused = -std::ldexp(1.0, -44);
  // The source expressions permit contraction. Record this lane's equality,
  // rather than assuming that every supported compiler chooses the same FMA.
  const bool identical = std::memcmp(oracle.array.data(), candidate.array.data(),
                                    sizeof(double)) == 0;
  INFO("ordered row and column products bitwise equal on this build: "
       << identical);
  REQUIRE((oracle.array[0] == 0 || oracle.array[0] == fused));
  REQUIRE((candidate.array[0] == 0 || candidate.array[0] == fused));
  REQUIRE(std::fabs(fused) > kHighsTiny);
}

TEST_CASE("ordered cutoff row pricing validates cached matrix lifecycle",
          "[highs_lp_solver]") {
  HEkk ekk;
  ekk.lp_ = denseCutoffTestLp();
  const HighsInt n = ekk.lp_.num_col_, m = ekk.lp_.num_row_;
  const uint64_t nnz = uint64_t(ekk.lp_.a_matrix_.numNz());
  ekk.basis_.setup(n, m);
  ekk.basis_.nonbasicFlag_.assign(n + m, 1);
  ekk.info_.simplex_strategy = kSimplexStrategyDualPlain;
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE(ekk.ar_matrix_cutoff_eligible_);
  HEkkDual dual(ekk);
  HVector pi;
  pi.setup(m);
  pi.array[0] = 1;
  pi.count = -m;
  uint64_t visited = 0;
  REQUIRE(dual.useCutoffRowPricing(pi, nnz, visited));
  REQUIRE(visited == uint64_t(n));
  ekk.updateStatus(LpAction::kNewBounds);
  REQUIRE(ekk.status_.has_ar_matrix);
  REQUIRE(dual.useCutoffRowPricing(pi, nnz, visited));
  // Current scale space must match the resident matrix before use.
  ekk.lp_.is_scaled_ = true;
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, nnz, visited));
  ekk.status_.has_ar_matrix = false;
  ekk.simplex_in_scaled_space_ = true;
  ekk.lp_.a_matrix_.value_[0] *= 2;
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE(dual.useCutoffRowPricing(pi, nnz, visited));
  REQUIRE(ekk.ar_matrix_.value_[0] == 2);
  pi.array[0] = kHighsInf;
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, nnz, visited));
  pi.array[0] = std::numeric_limits<double>::quiet_NaN();
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, nnz, visited));
  pi.array[0] = 1;
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, 4, visited));
  ekk.invalidateBasisArtifacts();
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, nnz, visited));
  ekk.lp_.a_matrix_.index_[1] = 2;  // duplicate original row ID
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE_FALSE(ekk.ar_matrix_cutoff_eligible_);
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, nnz, visited));
  HighsSparseMatrix unordered = denseCutoffTestLp(false).a_matrix_;
  REQUIRE_FALSE(unordered.hasOrderedFiniteColumns());
  HighsSparseMatrix nonfinite = denseCutoffTestLp().a_matrix_;
  nonfinite.value_[0] = kHighsInf;
  REQUIRE_FALSE(nonfinite.hasOrderedFiniteColumns());
  nonfinite.value_[0] = std::numeric_limits<double>::quiet_NaN();
  REQUIRE_FALSE(nonfinite.hasOrderedFiniteColumns());
  // Structural invalidation must make the old property inaccessible. A new
  // ar build recomputes it, including after an appended row (no DSE bump).
  ekk.updateStatus(LpAction::kNewRows);
  REQUIRE_FALSE(ekk.status_.has_ar_matrix);
  REQUIRE_FALSE(ekk.ar_matrix_cutoff_eligible_);
  HighsLp appended = denseCutoffTestLp();
  appended.num_row_ = m + 1;
  appended.a_matrix_.num_row_ = m + 1;
  appended.row_lower_.push_back(-kHighsInf);
  appended.row_upper_.push_back(kHighsInf);
  appended.a_matrix_.start_.clear();
  for (HighsInt col = 0; col <= n; ++col)
    appended.a_matrix_.start_.push_back(col * (m + 1));
  appended.a_matrix_.index_.clear();
  appended.a_matrix_.value_.clear();
  for (HighsInt col = 0; col < n; ++col)
    for (HighsInt row = 0; row <= m; ++row) {
      appended.a_matrix_.index_.push_back(row);
      appended.a_matrix_.value_.push_back(1);
    }
  ekk.lp_ = appended;
  ekk.basis_.nonbasicFlag_.assign(n + m + 1, 1);
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE(ekk.status_.has_ar_matrix);
  REQUIRE(ekk.ar_matrix_cutoff_eligible_);
  REQUIRE(ekk.ar_matrix_.num_row_ == m + 1);
}

TEST_CASE("ordered cutoff row pricing confirms native pins and releases",
          "[highs_lp_solver]") {
  struct Result {
    HighsSolution cutoff;
    HighsSolution released;
    HighsNodeLpTiming timing;
  };
  auto run = [](const bool ordered) {
    Highs highs;
    REQUIRE(highs.setOptionValue("output_flag", false) == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("threads", 1) == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("solver", "simplex") == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
            HighsStatus::kOk);
    REQUIRE(highs.passModel(denseCutoffTestLp(ordered)) == HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getInfo().objective_function_value == Approx(-2));
    REQUIRE(highs.setOptionValue("objective_bound", -1) == HighsStatus::kOk);
    REQUIRE(highs.changeColBounds(0, 0, 0) == HighsStatus::kOk);
    REQUIRE(highs.changeRowBounds(0, 1, 1) == HighsStatus::kOk);
    Result result;
    {
      HighsNodeLpTimingScope scope(&result.timing);
      REQUIRE(highs.run() == HighsStatus::kOk);
    }
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kObjectiveBound);
    result.cutoff = highs.getSolution();
    REQUIRE(result.cutoff.col_dual[2] == Approx(-2));
    REQUIRE(result.cutoff.col_dual[3] == Approx(2));
    REQUIRE(highs.setOptionValue("objective_bound", kHighsInf) == HighsStatus::kOk);
    REQUIRE(highs.changeColBounds(2, 0, 10) == HighsStatus::kOk);
    REQUIRE(highs.changeRowBounds(0, 1, kHighsInf) == HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(highs.getInfo().objective_function_value == Approx(-4));
    result.released = highs.getSolution();
    highs.resetGlobalScheduler(true);
    return result;
  };
  const Result candidate = run(true);
  const Result control = run(false);
  if (cutoffRowTestEnabled()) {
    REQUIRE(candidate.timing.exact_row_checks > 0);
    REQUIRE(candidate.timing.exact_row_confirmations > 0);
    REQUIRE(candidate.timing.exact_row_visited_nnz > 0);
    REQUIRE(control.timing.exact_row_unavailable > 0);
  } else {
    REQUIRE(candidate.timing.exact_row_checks == 0);
  }
  REQUIRE(control.timing.exact_row_checks == 0);
  REQUIRE(candidate.cutoff.col_dual == control.cutoff.col_dual);
  REQUIRE(candidate.cutoff.row_dual == control.cutoff.row_dual);
  REQUIRE(candidate.released.col_value == control.released.col_value);
  REQUIRE(candidate.released.row_value == control.released.row_value);
}

TEST_CASE("ordered cutoff column confirmation corrects differing row estimates",
          "[highs_lp_solver]") {
  Highs settings;
  REQUIRE(settings.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(settings.setOptionValue("threads", 1) == HighsStatus::kOk);
  REQUIRE(settings.initializeMultiThreading() == HighsStatus::kOk);
  HighsOptions options = settings.getOptions();
  HighsTimer timer;
  HEkk ekk;
  ekk.options_ = &options;
  ekk.timer_ = &timer;
  ekk.lp_ = denseCutoffTestLp();
  const HighsInt n = ekk.lp_.num_col_, m = ekk.lp_.num_row_;
  ekk.basis_.setup(n, m);
  ekk.basis_.nonbasicFlag_.assign(n + m, 1);
  ekk.basis_.nonbasicMove_.assign(n + m, 1);
  ekk.basis_.basicIndex_[0] = 0;
  ekk.basis_.nonbasicFlag_[0] = 0;
  for (HighsInt row = 1; row < m; ++row) {
    ekk.basis_.basicIndex_[row] = n + row;
    ekk.basis_.nonbasicFlag_[n + row] = 0;
  }
  ekk.basis_.nonbasicMove_[2] = ekk.basis_.nonbasicMove_[3] = 0;
  ekk.info_.simplex_strategy = kSimplexStrategyDualPlain;
  ekk.info_.workDual_.assign(n + m, 0);
  ekk.info_.workValue_.assign(n + m, 0);
  ekk.info_.workLower_.assign(n + m, 0);
  ekk.info_.workUpper_.assign(n + m, 10);
  ekk.info_.workRange_.assign(n + m, 10);
  ekk.info_.workValue_[3] = -1;
  ekk.info_.workValue_[n] = -1;
  ekk.info_.workLower_[3] = ekk.info_.workUpper_[3] = -1;
  ekk.info_.workUpper_[2] = 0;
  ekk.status_.has_basis = true;
  ekk.info_.factor_pivot_threshold = options.factor_pivot_threshold;
  ekk.initialiseSimplexStats();
  REQUIRE(ekk.initialiseSimplexLpBasisAndFactor(true) == HighsStatus::kOk);
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE(ekk.ar_matrix_cutoff_eligible_);
  HighsInt w_entry = -1;
  for (HighsInt el = ekk.ar_matrix_.start_[0];
       el < ekk.ar_matrix_.p_end_[0]; ++el)
    if (ekk.ar_matrix_.index_[el] == 3) w_entry = el;
  REQUIRE(w_entry >= 0);
  // Deliberately inject a differing resident product after the eligibility
  // check. This is an oracle regression: it must correct an inaccurate row
  // estimate regardless of whether this compiler naturally exposes an FMA
  // difference. The original matrix and its column oracle stay untouched.
  ekk.ar_matrix_.value_[w_entry] = 10;
  double expected = -2;
  SECTION("successful cutoff publishes original products including zero fixes") {
    options.objective_bound = -3;
  }
  SECTION("column oracle rejects a row-only proposed cutoff") {
    options.objective_bound = 0;
  }
  SECTION("nonfinite row estimate also requires original confirmation") {
    options.objective_bound = 1;
    ekk.lp_.col_cost_[0] = 2;
    ekk.ar_matrix_.value_[w_entry] = (std::numeric_limits<double>::max)();
    expected = 0;
  }
  HEkkDual dual(ekk);
  HVector pi, products;
  HighsNodeLpTiming timing;
  double value;
  {
    HighsNodeLpTimingScope scope(&timing);
    value = dual.computeExactDualObjectiveValue(pi, products);
  }
  REQUIRE(value == Approx(expected));
  REQUIRE(products.array[0] == 0);  // basic dual remains exactly zero
  REQUIRE(products.array[3] == pi.array[0]);  // original coefficient 1
  if (value > options.objective_bound)
    REQUIRE(products.array[2] == pi.array[0]);  // zero-fixed completion
  else
    REQUIRE(products.array[2] == 0);
  if (cutoffRowTestEnabled()) {
    REQUIRE(timing.exact_row_checks == 1);
    REQUIRE(timing.exact_row_confirmations == 1);
    if (expected == 0) REQUIRE(timing.exact_row_nonfinite == 1);
    const char* shadow = std::getenv("HBS_EKK_CUTOFF_PRICE_SHADOW");
    if (shadow && std::atoi(shadow) != 0) {
      REQUIRE(timing.exact_row_product_bit_mismatches > 0);
      if (options.objective_bound == 0)
        REQUIRE(timing.exact_row_decision_mismatches == 1);
    }
  }
  settings.resetGlobalScheduler(true);
}

TEST_CASE("cutoff pricing reuse refuses stale and nonfinite inputs",
          "[highs_lp_solver]") {
  HEkk ekk;
  ekk.lp_ = denseCutoffTestLp();
  const HighsInt n = ekk.lp_.num_col_, m = ekk.lp_.num_row_;
  ekk.basis_.setup(n, m);
  ekk.basis_.nonbasicFlag_.assign(n + m, 1);
  ekk.basis_.basicIndex_[0] = 0;
  ekk.basis_.nonbasicFlag_[0] = 0;
  for (HighsInt row = 1; row < m; ++row) {
    ekk.basis_.basicIndex_[row] = n + row;
    ekk.basis_.nonbasicFlag_[n + row] = 0;
  }
  ekk.info_.simplex_strategy = kSimplexStrategyDualPlain;
  ekk.info_.workDual_.assign(n + m, 0);
  ekk.info_.workCost_.assign(n + m, 0);
  ekk.info_.workShift_.assign(n + m, 0);
  for (HighsInt col = 0; col < n; ++col)
    ekk.info_.workCost_[col] = ekk.lp_.col_cost_[col];
  HVector pi;
  pi.setup(m);
  pi.array[0] = 1;
  const auto expected_pi = pi.array;
  HVector products;
  products.setup(n);
  ekk.lp_.a_matrix_.priceByColumnSelect(ekk.basis_.nonbasicFlag_.data(),
                                       products, pi);
  HighsSimplexCutoffPrice cache;
  REQUIRE(cache.capture(ekk, pi, products));
  REQUIRE(cache.matchesState(ekk));
  REQUIRE(cache.matchesPi(expected_pi));
  bool expect_hit = false, state_refusal = false;
  SECTION("same multipliers reuse complete products") { expect_hit = true; }
  SECTION("different multiplier falls back to original products") {
    cache.pi[0] = std::nextafter(cache.pi[0], kHighsInf);
    cache.products[2] = 12345;
  }
  SECTION("signed zero multiplier difference also falls back") {
    REQUIRE(cache.pi[1] == 0);
    cache.pi[1] = std::copysign(0.0, std::signbit(cache.pi[1]) ? 1.0 : -1.0);
    cache.products[2] = 12345;
  }
  SECTION("effective cost mismatch falls back") {
    cache.effective_cost[0] += 1;
    cache.products[2] = 12345;
    state_refusal = true;
  }
  SECTION("basis mismatch falls back") {
    cache.basic_index[0] = 1;
    cache.products[2] = 12345;
    state_refusal = true;
  }
  SECTION("matrix identity mismatch falls back") {
    cache.matrix_values = nullptr;
    cache.products[2] = 12345;
    state_refusal = true;
  }
  SECTION("scaling space mismatch falls back") {
    cache.simplex_in_scaled_space = !cache.simplex_in_scaled_space;
    cache.products[2] = 12345;
    state_refusal = true;
  }
  SECTION("nonfinite products cannot be captured") {
    pi.setup(m);
    pi.array[0] = 1;
    products.setup(n);
    products.array[2] = kHighsInf;
    REQUIRE_FALSE(cache.capture(ekk, pi, products));
    REQUIRE_FALSE(cache.valid());
    state_refusal = true;
  }
  SECTION("nonfinite multipliers cannot be captured") {
    pi.setup(m);
    pi.array[0] = 1;
    pi.array[0] = std::numeric_limits<double>::quiet_NaN();
    products.setup(n);
    REQUIRE_FALSE(cache.capture(ekk, pi, products));
    REQUIRE_FALSE(cache.valid());
    state_refusal = true;
  }
  SECTION("cost shifts cannot be captured") {
    pi.setup(m);
    pi.array[0] = 1;
    products.setup(n);
    ekk.info_.costs_shifted = true;
    REQUIRE_FALSE(cache.capture(ekk, pi, products));
    ekk.info_.costs_shifted = false;
    state_refusal = true;
  }
  REQUIRE(cache.matchesState(ekk) == !state_refusal);
  REQUIRE((cache.matchesState(ekk) && cache.matchesPi(expected_pi)) == expect_hit);
}

TEST_CASE("DSE unordered FTRAN preserves a scaled solve and bound release",
          "[highs_lp_solver][highs_dse_ftran]") {
  const bool scale = GENERATE(false, true);
  const HighsInt strategy = GENERATE(kSimplexStrategyDualPlain,
      kSimplexStrategyDualTasks, kSimplexStrategyDualMulti);
  CAPTURE(scale, strategy);
  const HighsInt m = 32;
  // In z_j = x_j / C_j coordinates this is
  //   min (m+1) sum z_j,  z_i + sum z_j >= m+1, 0 <= z <= 10.
  // The unique optimum is z=1, with value m(m+1). Pinning z_0=0
  // raises the minimum sum to m+1, giving value (m+1)^2.
  HighsLp lp;
  lp.num_col_ = lp.num_row_ = m;
  lp.col_cost_.resize(m);
  lp.col_lower_.assign(m, 0);
  lp.col_upper_.resize(m);
  lp.row_lower_.resize(m);
  lp.row_upper_.assign(m, kHighsInf);
  std::vector<double> row_scale(m), col_scale(m);
  for (HighsInt j = 0; j < m; ++j) {
    row_scale[j] = std::ldexp(1.0, int(j % 7) - 3);
    col_scale[j] = std::ldexp(1.0, int(j % 5) - 2);
    lp.col_cost_[j] = (m + 1) / col_scale[j];
    lp.col_upper_[j] = 10 * col_scale[j];
    lp.row_lower_[j] = (m + 1) / row_scale[j];
  }
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.a_matrix_.num_row_ = m;
  lp.a_matrix_.start_ = {0};
  for (HighsInt col = 0; col < m; ++col) {
    for (HighsInt row = 0; row < m; ++row) {
      lp.a_matrix_.index_.push_back(row);
      lp.a_matrix_.value_.push_back((row == col ? 2.0 : 1.0) /
                                    (row_scale[row] * col_scale[col]));
    }
    lp.a_matrix_.start_.push_back(HighsInt(lp.a_matrix_.index_.size()));
  }
  Highs highs;
  REQUIRE(highs.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("threads", 1) == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("parallel", "off") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("solver", "simplex") == HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_strategy", strategy) ==
          HighsStatus::kOk);
  // Explicit task/multi strategies retain their concurrency even with a
  // single scheduler thread; chooseSimplexStrategyThreads supports serial
  // execution of their task graphs. Avoid relying on automatic selection.
  const HighsInt concurrency = strategy == kSimplexStrategyDualTasks ? 3 :
      strategy == kSimplexStrategyDualMulti ? 2 : 1;
  REQUIRE(highs.setOptionValue("simplex_min_concurrency", concurrency) ==
          HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_max_concurrency", concurrency) ==
          HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_dual_edge_weight_strategy",
                               kSimplexEdgeWeightStrategySteepestEdge) ==
          HighsStatus::kOk);
  REQUIRE(highs.setOptionValue("simplex_scale_strategy", scale ?
      kSimplexScaleStrategyForcedEquilibration : kSimplexScaleStrategyOff) ==
          HighsStatus::kOk);
  REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
  REQUIRE(highs.initializeMultiThreading() == HighsStatus::kOk);
  HEkk configuration;
  HighsSimplexInfo resolved{};
  resolved.num_primal_infeasibilities = 1;
  configuration.chooseSimplexStrategyThreads(highs.getOptions(), resolved);
  REQUIRE(resolved.simplex_strategy == strategy);
  REQUIRE(resolved.num_concurrency == concurrency);
  HighsInt reuses = 0;
  const auto check = [&](const double expected, const bool unique) {
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(highs.getInfo().objective_function_value ==
            Approx(expected).epsilon(1e-9));
    REQUIRE(highs.getInfo().num_primal_infeasibilities == 0);
    REQUIRE(highs.getInfo().num_dual_infeasibilities == 0);
    reuses += highs.getSimplexStats().num_dse_ftran_index_reuses;
    const HighsSolution& solution = highs.getSolution();
    double sum = 0;
    for (HighsInt j = 0; j < m; ++j) {
      sum += solution.col_value[j] / col_scale[j];
      if (unique) {
        REQUIRE(solution.col_value[j] == Approx(col_scale[j]).epsilon(1e-8));
        REQUIRE(solution.row_dual[j] == Approx(row_scale[j]).epsilon(1e-7));
      }
    }
    REQUIRE(sum == Approx(expected / (m + 1)).epsilon(1e-9));
  };
  check(double(m * (m + 1)), true);
  REQUIRE(highs.getInfo().simplex_iteration_count > 0);
  if (scale) REQUIRE(highs.getLp().scale_.has_scaling);
  REQUIRE(highs.changeColBounds(0, 0, 0) == HighsStatus::kOk);
  check(double((m + 1) * (m + 1)), false);
  REQUIRE(highs.getSolution().col_value[0] == 0);
  REQUIRE(highs.changeColBounds(0, 0, lp.col_upper_[0]) == HighsStatus::kOk);
  check(double(m * (m + 1)), true);
#if defined(__FAST_MATH__) || defined(_M_FP_FAST) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  const bool enabled = false;
#else
  const bool enabled = ::highs::bilevel::util::hbs_env_on(
      "HBS_DSE_FTRAN_UNORDERED", true);
#endif
  if (enabled && strategy == kSimplexStrategyDualPlain)
    REQUIRE(reuses > 0);
  else
    REQUIRE(reuses == 0);
  highs.resetGlobalScheduler(true);
}

void testDualObjective(const std::string model) {
  HighsStatus return_status;

  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  highs.readModel(model_file);
  return_status = highs.run();
  REQUIRE(return_status == HighsStatus::kOk);
  double dual_objective;
  return_status = highs.getDualObjectiveValue(dual_objective);
  REQUIRE(return_status == HighsStatus::kOk);
  double primal_objective = highs.getInfo().objective_function_value;
  double relative_primal_dual_gap =
      std::fabs(primal_objective - dual_objective) /
      std::max(1.0, std::fabs(primal_objective));
  REQUIRE(relative_primal_dual_gap < 1e-12);

  highs.resetGlobalScheduler(true);
}

TEST_CASE("dual row price matches the column scan bitwise",
          "[highs_lp_solver]") {
  REQUIRE(HEkk::orderedRowPriceArithmeticAgrees());
  // Long columns (dense), columns 5 and 9 basic.
  const HighsInt m = 40;
  HEkk ekk;
  setupDualRowPriceEkk(ekk, dualRowPriceTestLp(m, std::vector<HighsInt>(30, m)),
                       {5, 9});
  if (!repartitionTestEnabled()) {
    HVector pi;
    pi.setup(m);
    pi.array[0] = 1;
    REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
            HEkk::DualRowPriceChoice::kGuard);
    return;
  }
  HighsNodeLpTiming timing;
  HighsNodeLpTimingScope scope(&timing);
  HVector pi;
  pi.setup(m);
  // Sparse pi with negative zeros in unpriced rows, a cancellation that
  // leaves a tiny residual and a product exactly on the tiny boundary.
  pi.array[0] = 1;
  pi.array[1] = -0.0;
  pi.array[3] = 1e-300;
  pi.array[7] = -0.0;
  pi.count = 4;
  pi.index = std::vector<HighsInt>(m, 0);
  pi.index[0] = 7; pi.index[1] = 0; pi.index[2] = 3; pi.index[3] = 1;
  uint64_t row_nnz = 0, column_nnz = 0;
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) ==
          HEkk::DualRowPriceChoice::kRow);
  REQUIRE(column_nnz == uint64_t(28 * m));
  REQUIRE(row_nnz == uint64_t(2 * 28));
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kRow);
  // Products that cancel to +0/-0 and a tiny residual in the column order.
  ekk.lp_.a_matrix_.value_[0] = 1;
  ekk.lp_.a_matrix_.value_[1] = -1 + 1e-15;
  ekk.lp_.a_matrix_.value_[2] = 2e-14;
  // A matrix value change must replace the retained row values.
  ekk.invalidateBasisMatrix();
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE(ekk.ar_matrix_.value_[ekk.ar_matrix_.start_[1]] == -1 + 1e-15);
  for (HighsInt row = 0; row < m; ++row) pi.array[row] = row < 3 ? 1 : 0;
  pi.count = -m;  // dense sentinel
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kRow);
  // Fully dense pi on long columns still selects the row kernel.
  for (HighsInt row = 0; row < m; ++row)
    pi.array[row] = (row % 2 ? -1.0 : 1.0) / double(row + 1);
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kRow);
  if (dualRowPriceTestEnabled()) {
    REQUIRE(timing.compute_dual_row_calls == 3);
    REQUIRE(timing.compute_dual_visited_nnz < timing.compute_dual_column_nnz);
  } else {
    REQUIRE(timing.compute_dual_row_calls == 0);
    REQUIRE(timing.compute_dual_visited_nnz == timing.compute_dual_column_nnz);
  }
  REQUIRE(timing.compute_dual_price_calls == 3);
  if (dualRowPriceShadowTestEnabled()) {
    REQUIRE(timing.compute_dual_shadow_checks == 3);
    REQUIRE(timing.compute_dual_shadow_bit_mismatches == 0);
  }
}

TEST_CASE("dual row price density switch selects both kernels",
          "[highs_lp_solver]") {
  if (!repartitionTestEnabled()) return;
  // Short columns: a sparse pi selects rows, a dense pi the column scan.
  const HighsInt m = 60;
  std::vector<HighsInt> lengths(200);
  for (HighsInt col = 0; col < 200; ++col) lengths[col] = 1 + col % 4;
  HEkk ekk;
  setupDualRowPriceEkk(ekk, dualRowPriceTestLp(m, lengths), {2});
  HVector pi;
  pi.setup(m);
  pi.array[0] = 2;
  pi.count = -m;
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kRow);
  for (HighsInt row = 0; row < m; ++row) pi.array[row] = 1 + row;
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kDense);
  // A valid index count above the short-column limit refuses before the scan.
  pi.count = m;
  for (HighsInt row = 0; row < m; ++row) pi.index[row] = row;
  uint64_t row_nnz = 1, column_nnz = 1;
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) ==
          HEkk::DualRowPriceChoice::kDense);
  REQUIRE(row_nnz == 0);
  REQUIRE(column_nnz == 0);
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kDense);
  pi.count = -m;
  // The decision depends only on pi and the partition, not on history.
  pi.array.assign(m, 0);
  pi.array[0] = 2;
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kRow);
}

TEST_CASE("dual row price refuses unordered nonfinite and stale inputs",
          "[highs_lp_solver]") {
  {
    // Failing control for the bitwise contract: with rows stored in
    // descending order the row kernel's ascending accumulation rounds
    // differently ((1 + 1e16) - 1e16 = 0 versus (-1e16 + 1e16) + 1 = 1).
    HighsSparseMatrix columns;
    columns.format_ = MatrixFormat::kColwise;
    columns.num_row_ = 3;
    columns.num_col_ = 1;
    columns.start_ = {0, 3};
    columns.index_ = {2, 1, 0};
    columns.value_ = {1, 1e16, -1e16};
    REQUIRE_FALSE(columns.hasOrderedFiniteColumns());
    const int8_t select[] = {1};
    HighsSparseMatrix rows;
    rows.createRowwisePartitioned(columns, select);
    HVector ones, by_column, by_row;
    ones.setup(3);
    ones.array = {1, 1, 1};
    ones.count = -3;
    by_column.setup(1);
    by_row.setup(1);
    columns.priceByColumnSelect(select, by_column, ones);
    rows.priceByRowSelectOrdered(select, by_row, ones);
    REQUIRE(by_column.array[0] == 0);
    REQUIRE(by_row.array[0] == 1);
  }
  const HighsInt m = 16;
  HVector pi;
  pi.setup(m);
  pi.array[0] = 1;
  pi.count = -m;
  {
    // Unordered column rows: row order differs from column order.
    HEkk ekk;
    setupDualRowPriceEkk(ekk, denseCutoffTestLp(false));
    REQUIRE_FALSE(ekk.ar_matrix_cutoff_eligible_);
    REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
            HEkk::DualRowPriceChoice::kGuard);
  }
  {
    // A nonfinite coefficient makes the matrix ineligible.
    HighsLp lp = denseCutoffTestLp();
    lp.a_matrix_.value_[5] = kHighsInf;
    HEkk ekk;
    setupDualRowPriceEkk(ekk, lp);
    REQUIRE_FALSE(ekk.ar_matrix_cutoff_eligible_);
    uint64_t row_nnz = 0, column_nnz = 0;
    REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) ==
            HEkk::DualRowPriceChoice::kGuard);
  }
  HEkk ekk;
  setupDualRowPriceEkk(ekk, denseCutoffTestLp());
  uint64_t row_nnz = 0, column_nnz = 0;
  const HEkk::DualRowPriceChoice usable =
      repartitionTestEnabled() ? HEkk::DualRowPriceChoice::kRow
                               : HEkk::DualRowPriceChoice::kGuard;
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) == usable);
  // Nonfinite multipliers.
  pi.array[3] = kHighsInf;
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kGuard);
  pi.array[3] = std::numeric_limits<double>::quiet_NaN();
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) ==
          HEkk::DualRowPriceChoice::kGuard);
  REQUIRE(row_nnz == 0);
  REQUIRE(column_nnz == 0);
  pi.array[3] = 0;
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) == usable);
  // A nonbasic flag changed without a row-matrix update: stale partition.
  ekk.basis_.nonbasicFlag_[4] = kNonbasicFlagFalse;
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) ==
          HEkk::DualRowPriceChoice::kGuard);
  ekk.basis_.nonbasicFlag_[4] = kNonbasicFlagTrue;
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) == usable);
  // Scale-space mismatch and a matrix-changing action.
  ekk.lp_.is_scaled_ = true;
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) ==
          HEkk::DualRowPriceChoice::kGuard);
  ekk.lp_.is_scaled_ = false;
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) == usable);
  ekk.invalidateBasisMatrix();
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) ==
          HEkk::DualRowPriceChoice::kGuard);
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) == usable);
  // A basis change followed by the retained-matrix repartition restores the
  // partition proof.
  const HighsInt n = ekk.lp_.num_col_;
  ekk.basis_.nonbasicFlag_[4] = kNonbasicFlagFalse;
  ekk.basis_.nonbasicFlag_[n + 2] = kNonbasicFlagTrue;
  ekk.basis_.basicIndex_[2] = 4;
  ekk.status_.has_ar_matrix = false;
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) == usable);
  REQUIRE(requireDualPriceMatchesColumns(ekk, pi) == usable);
  ekk.invalidateBasisArtifacts();
  REQUIRE(ekk.dualRowPriceChoice(pi, row_nnz, column_nnz) ==
          HEkk::DualRowPriceChoice::kGuard);
}

TEST_CASE("dual row price keeps fixed column pins and releases identical",
          "[highs_lp_solver]") {
  struct Result {
    HighsSolution fixed;
    HighsSolution released;
    HighsInt fixed_iterations;
    HighsInt released_iterations;
    HighsNodeLpTiming timing;
  };
  auto run = [](const bool ordered) {
    Highs highs;
    REQUIRE(highs.setOptionValue("output_flag", false) == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("threads", 1) == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("solver", "simplex") == HighsStatus::kOk);
    REQUIRE(highs.setOptionValue("simplex_strategy", kSimplexStrategyDual) ==
            HighsStatus::kOk);
    REQUIRE(highs.passModel(denseCutoffTestLp(ordered)) == HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getInfo().objective_function_value == Approx(-2));
    Result result;
    {
      HighsNodeLpTimingScope scope(&result.timing);
      // Pin x at zero (a fixed nonbasic column that is still priced) and the
      // first row, then release both and the fixed-at-zero column.
      REQUIRE(highs.changeColBounds(0, 0, 0) == HighsStatus::kOk);
      REQUIRE(highs.changeRowBounds(0, 1, 1) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
      result.fixed = highs.getSolution();
      result.fixed_iterations = highs.getInfo().simplex_iteration_count;
      REQUIRE(highs.changeColBounds(0, 0, 10) == HighsStatus::kOk);
      REQUIRE(highs.changeColBounds(2, 0, 10) == HighsStatus::kOk);
      REQUIRE(highs.changeRowBounds(0, 1, kHighsInf) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
    }
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(highs.getInfo().objective_function_value == Approx(-4));
    result.released = highs.getSolution();
    result.released_iterations = highs.getInfo().simplex_iteration_count;
    highs.resetGlobalScheduler(true);
    return result;
  };
  const Result candidate = run(true);
  const Result control = run(false);
  REQUIRE(control.timing.compute_dual_row_calls == 0);
  REQUIRE(control.timing.compute_dual_price_calls > 0);
  if (dualRowPriceTestEnabled() && repartitionTestEnabled())
    REQUIRE(candidate.timing.compute_dual_row_calls > 0);
  else
    REQUIRE(candidate.timing.compute_dual_row_calls == 0);
  if (dualRowPriceShadowTestEnabled() && repartitionTestEnabled()) {
    REQUIRE(candidate.timing.compute_dual_shadow_checks > 0);
    REQUIRE(candidate.timing.compute_dual_shadow_bit_mismatches == 0);
  }
  REQUIRE(candidate.fixed.col_dual == control.fixed.col_dual);
  REQUIRE(candidate.fixed.row_dual == control.fixed.row_dual);
  REQUIRE(candidate.fixed_iterations == control.fixed_iterations);
  REQUIRE(candidate.released.col_value == control.released.col_value);
  REQUIRE(candidate.released.col_dual == control.released.col_dual);
  REQUIRE(candidate.released_iterations == control.released_iterations);
}

TEST_CASE("row-wise position update reproduces the scanned partition update",
          "[highs_lp_solver]") {
  // Column lengths 1..m with sign-mixed values: rows hold entries of many
  // columns, and pivots move entries to both ends of each partition.
  const HighsInt m = 24;
  std::vector<HighsInt> lengths;
  for (HighsInt col = 0; col < 240; ++col) lengths.push_back(1 + (col * 7) % m);
  HEkk ekk;
  HighsNodeLpTiming timing;
  HighsNodeLpTimingScope scope(&timing);
  setupDualRowPriceEkk(ekk, dualRowPriceTestLp(m, lengths), {3, 7, 11});
  const bool gate = arPositionTestEnabled();
  const bool retained = repartitionTestEnabled();
  // Maps are built only after the scans have paid for them.
  REQUIRE_FALSE(ekk.ar_position_valid_);
  HighsSparseMatrix reference;
  reference.createRowwisePartitioned(ekk.lp_.a_matrix_,
                                     ekk.basis_.nonbasicFlag_.data());
  REQUIRE(sameRowwiseLayout(ekk.ar_matrix_, reference));
  HighsInt structural = pivotAndCompare(ekk, reference, 150, 17);
  // Long rows: the scans pay for the maps within the first pivots.
  const bool maps = retained && gate;
  REQUIRE(ekk.ar_position_valid_ == maps);
  REQUIRE(timing.ar_position_builds == (maps ? 1 : 0));
  if (gate && retained) {
    REQUIRE(timing.ar_scan_steps >=
            HEkk::kArPositionBuildScanFactor * ekk.lp_.a_matrix_.numNz());
    REQUIRE(timing.ar_scan_steps >=
            HEkk::kArPositionMinScanPerEntry * timing.ar_scan_entries);
    REQUIRE(timing.ar_position_updates > 0);
  } else {
    REQUIRE(timing.ar_scan_steps == 0);
  }
  // A basis reinstall: the retained matrix is repartitioned and the maps
  // follow the rewritten rows, then pivots continue on them.
  const HighsInt n = ekk.lp_.num_col_;
  for (HighsInt row = 0; row < 5; ++row) {
    HighsInt col = (row * 11 + 2) % n;
    while (ekk.basis_.nonbasicFlag_[col] != kNonbasicFlagTrue) col = (col + 1) % n;
    pivotTestBasis(ekk, row, col);
  }
  ekk.status_.has_ar_matrix = false;
  ekk.initialisePartitionedRowwiseMatrix();
  reference.createRowwisePartitioned(ekk.lp_.a_matrix_,
                                     ekk.basis_.nonbasicFlag_.data());
  REQUIRE(sameRowwiseLayout(ekk.ar_matrix_, reference));
  REQUIRE(ekk.ar_position_valid_ == maps);
  if (maps) requireArPositionBijection(ekk);
  const uint64_t positioned_before = timing.ar_position_updates;
  structural += pivotAndCompare(ekk, reference, 150, 29);
  REQUIRE(timing.ar_position_builds == (maps ? 1 : 0));
  REQUIRE(timing.ar_update_calls == 300);
  // After the build every structural pivot is positioned.
  if (gate && retained)
    REQUIRE(timing.ar_position_updates > positioned_before);
  else
    REQUIRE(timing.ar_position_updates == 0);
  REQUIRE(timing.ar_position_fallbacks ==
          uint64_t(gate && !retained ? structural : 0));
  // A matrix change drops the maps with the retained matrix; the gate
  // rebuilds them only after new scans.
  ekk.invalidateBasisMatrix();
  REQUIRE_FALSE(ekk.arPositionsUsable());
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE_FALSE(ekk.arPositionsUsable());
  REQUIRE(ekk.ar_scan_steps_ == 0);
}

TEST_CASE("row-wise position update keeps the scan on short rows",
          "[highs_lp_solver]") {
  // Banded columns of length 2: rows of at most two entries, where a scan
  // step per entry is cheaper than a map lookup, so the maps never pay.
  const HighsInt m = 30;
  HighsLp lp = dualRowPriceTestLp(m, std::vector<HighsInt>(m, 1));
  lp.a_matrix_.index_.clear();
  lp.a_matrix_.value_.clear();
  lp.a_matrix_.start_ = {0};
  for (HighsInt col = 0; col < m; ++col) {
    lp.a_matrix_.index_.push_back(col);
    lp.a_matrix_.value_.push_back(1);
    if (col + 1 < m) {
      lp.a_matrix_.index_.push_back(col + 1);
      lp.a_matrix_.value_.push_back(-1);
    }
    lp.a_matrix_.start_.push_back(HighsInt(lp.a_matrix_.index_.size()));
  }
  HEkk ekk;
  HighsNodeLpTiming timing;
  HighsNodeLpTimingScope scope(&timing);
  setupDualRowPriceEkk(ekk, lp);
  HighsSparseMatrix reference;
  reference.createRowwisePartitioned(ekk.lp_.a_matrix_,
                                     ekk.basis_.nonbasicFlag_.data());
  pivotAndCompare(ekk, reference, 400, 11);
  if (arPositionTestEnabled() && repartitionTestEnabled()) {
    REQUIRE(timing.ar_scan_steps >
            HEkk::kArPositionBuildScanFactor * ekk.lp_.a_matrix_.numNz());
    REQUIRE(timing.ar_scan_steps <
            HEkk::kArPositionMinScanPerEntry * timing.ar_scan_entries);
    REQUIRE(timing.ar_position_builds == 0);
    REQUIRE(timing.ar_position_updates == 0);
    REQUIRE_FALSE(ekk.ar_position_valid_);
  }
}

TEST_CASE("row-wise position maps invalidate after coefficient and scale changes",
          "[highs_lp_solver]") {
  if (!repartitionTestEnabled() || !arPositionTestEnabled())
    return;
  HEkk ekk;
  HighsNodeLpTiming timing;
  HighsNodeLpTimingScope scope(&timing);
  setupDualRowPriceEkk(ekk, dualRowPriceTestLp(12, std::vector<HighsInt>(80, 12)),
                       {3, 7});
  ekk.buildArPositions();
  REQUIRE(ekk.arPositionsUsable());
  HighsSparseMatrix reference;
  reference.createRowwisePartitioned(ekk.lp_.a_matrix_,
                                     ekk.basis_.nonbasicFlag_.data());
  pivotAndCompare(ekk, reference, 20, 13);

  // An actual coefficient edit with unchanged dimensions and nnz must discard
  // the old maps, not merely compare their array sizes with the new matrix.
  const HighsInt nnz = ekk.lp_.a_matrix_.numNz();
  const std::vector<double> before_edit = ekk.lp_.a_matrix_.value_;
  HighsLp edited_lp = ekk.lp_;
  const auto edited_basis = ekk.basis_;
  edited_lp.a_matrix_.value_[5] *= -2;
  ekk.updateStatus(LpAction::kChangedCoefficient);
  REQUIRE_FALSE(ekk.arPositionsUsable());
  // A coefficient update clears EKK entirely. Like its real caller, retain
  // the edited model and basis outside EKK and reinstall them afterwards.
  ekk.lp_ = edited_lp;
  ekk.basis_ = edited_basis;
  ekk.info_.simplex_strategy = kSimplexStrategyDualPlain;
  REQUIRE(ekk.lp_.a_matrix_.numNz() == nnz);
  REQUIRE(ekk.lp_.a_matrix_.value_ != before_edit);
  REQUIRE_FALSE(ekk.arPositionsUsable());
  ekk.initialisePartitionedRowwiseMatrix();
  ekk.buildArPositions();
  REQUIRE(ekk.arPositionsUsable());
  reference.createRowwisePartitioned(ekk.lp_.a_matrix_,
                                     ekk.basis_.nonbasicFlag_.data());
  REQUIRE(sameRowwiseLayout(ekk.ar_matrix_, reference));
  pivotAndCompare(ekk, reference, 20, 19);

  // Apply real, nontrivial scaling only after the maps are valid. Both scale
  // spaces keep the same sparsity, but hold different coefficient values.
  ekk.lp_.scale_.has_scaling = true;
  ekk.lp_.scale_.num_col = ekk.lp_.num_col_;
  ekk.lp_.scale_.num_row = ekk.lp_.num_row_;
  ekk.lp_.scale_.cost = 1;
  ekk.lp_.scale_.col.assign(ekk.lp_.num_col_, 2);
  ekk.lp_.scale_.row.assign(ekk.lp_.num_row_, 4);
  const std::vector<double> unscaled_values = ekk.lp_.a_matrix_.value_;
  ekk.lp_.applyScale();
  ekk.simplex_in_scaled_space_ = true;
  REQUIRE(ekk.lp_.is_scaled_);
  REQUIRE(ekk.lp_.a_matrix_.value_[5] == unscaled_values[5] * 8);
  REQUIRE_FALSE(ekk.arPositionsUsable());
  ekk.updateStatus(LpAction::kScale);
  REQUIRE(ekk.lp_.a_matrix_.numNz() == nnz);
  REQUIRE(ekk.lp_.a_matrix_.value_[5] == unscaled_values[5] * 8);
  REQUIRE_FALSE(ekk.arPositionsUsable());
  ekk.initialisePartitionedRowwiseMatrix();
  ekk.buildArPositions();
  REQUIRE(ekk.arPositionsUsable());
  reference.createRowwisePartitioned(ekk.lp_.a_matrix_,
                                     ekk.basis_.nonbasicFlag_.data());
  REQUIRE(sameRowwiseLayout(ekk.ar_matrix_, reference));
  pivotAndCompare(ekk, reference, 20, 23);

  ekk.lp_.unapplyScale();
  ekk.simplex_in_scaled_space_ = false;
  REQUIRE_FALSE(ekk.lp_.is_scaled_);
  REQUIRE(ekk.lp_.a_matrix_.value_ == unscaled_values);
  REQUIRE_FALSE(ekk.arPositionsUsable());
  ekk.updateStatus(LpAction::kScale);
  REQUIRE(ekk.lp_.a_matrix_.numNz() == nnz);
  REQUIRE(ekk.lp_.a_matrix_.value_ == unscaled_values);
  ekk.initialisePartitionedRowwiseMatrix();
  ekk.buildArPositions();
  REQUIRE(ekk.arPositionsUsable());
  reference.createRowwisePartitioned(ekk.lp_.a_matrix_,
                                     ekk.basis_.nonbasicFlag_.data());
  REQUIRE(sameRowwiseLayout(ekk.ar_matrix_, reference));
  pivotAndCompare(ekk, reference, 20, 31);
}

TEST_CASE("row-wise position build refuses a malformed partition scatter",
          "[highs_lp_solver]") {
  if (!repartitionTestEnabled() || !arPositionTestEnabled())
    return;
  HEkk ekk;
  HighsNodeLpTiming timing;
  HighsNodeLpTimingScope scope(&timing);
  // The empty last column has no slot in row 0: the per-row scatter must
  // reject its missing-entry sentinel rather than indexing it as a canonical id.
  setupDualRowPriceEkk(ekk, dualRowPriceTestLp(2, {2, 1, 0}));
  ekk.buildArPositions();
  REQUIRE(ekk.arPositionsUsable());
  const uint64_t refusals = timing.ar_position_build_refusals;
  ekk.ar_matrix_.index_[ekk.ar_matrix_.start_[0]] = 2;
  ekk.buildArPositions();
  REQUIRE_FALSE(ekk.ar_position_valid_);
  REQUIRE(timing.ar_position_build_refusals == refusals + 1);
}

TEST_CASE("row-wise position maps accept unordered unique columns without pricing",
          "[highs_lp_solver]") {
  const HighsInt m = 24;
  const HighsInt n = GENERATE(240, 480);
  CAPTURE(n);
  std::vector<HighsInt> lengths(n);
  for (HighsInt col = 0; col < n; ++col)
    lengths[col] = col % 17 ? 1 + (col * 7) % m : 0;
  lengths.back() = 0;
  HighsLp lp = dualRowPriceTestLp(m, lengths);
  for (HighsInt col = 0; col < n; ++col) {
    const HighsInt begin = lp.a_matrix_.start_[col];
    const HighsInt end = lp.a_matrix_.start_[col + 1];
    if (col % 2) {
      std::reverse(lp.a_matrix_.index_.begin() + begin,
                   lp.a_matrix_.index_.begin() + end);
      std::reverse(lp.a_matrix_.value_.begin() + begin,
                   lp.a_matrix_.value_.begin() + end);
    } else {
      const HighsInt middle = begin + (end - begin) / 2;
      std::rotate(lp.a_matrix_.index_.begin() + begin,
                  lp.a_matrix_.index_.begin() + middle,
                  lp.a_matrix_.index_.begin() + end);
      std::rotate(lp.a_matrix_.value_.begin() + begin,
                  lp.a_matrix_.value_.begin() + middle,
                  lp.a_matrix_.value_.begin() + end);
    }
  }
  // Preserve a signed-zero coefficient's bits through all slot swaps too.
  lp.a_matrix_.value_[5] = -0.0;
  const HighsSparseMatrix original = lp.a_matrix_;
  REQUIRE_FALSE(original.hasOrderedFiniteColumns());
  const bool row_ids = double(original.numNz()) / m >= 128;
  REQUIRE(row_ids == (n == 480));
  HEkk ekk;
  HighsNodeLpTiming timing;
  HighsNodeLpTimingScope scope(&timing);
  setupDualRowPriceEkk(ekk, lp, {3, 7, 11});
  REQUIRE_FALSE(ekk.ar_matrix_cutoff_eligible_);
  ekk.buildArPositions();
  const bool maps = repartitionTestEnabled() && arPositionTestEnabled();
  REQUIRE(ekk.ar_position_valid_ == maps);
  if (maps) {
    REQUIRE(ekk.ar_position_row_ids_ == row_ids);
    requireArPositionBijection(ekk);
    REQUIRE(timing.ar_position_builds == 1);
  }
  HighsSparseMatrix reference;
  reference.createRowwisePartitioned(original, ekk.basis_.nonbasicFlag_.data());
  REQUIRE(sameRowwiseLayout(ekk.ar_matrix_, reference));
  HighsInt structural = pivotAndCompare(ekk, reference, 150, 41);
  if (maps) requireArPositionBijection(ekk);

  HVector pi;
  pi.setup(m);
  pi.array[0] = 1;
  pi.count = -m;
  uint64_t visited = 0, column_nnz = 0;
  HEkkDual dual(ekk);
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, uint64_t(original.numNz()), visited));
  REQUIRE(ekk.dualRowPriceChoice(pi, visited, column_nnz) ==
          HEkk::DualRowPriceChoice::kGuard);

  // Reinstall a different valid basis; canonical reconstruction must maintain
  // the maps even though CSC row order differs from ascending row order.
  for (HighsInt row = 0; row < 5; ++row) {
    HighsInt col = (row * 11 + 2) % n;
    while (ekk.basis_.nonbasicFlag_[col] != kNonbasicFlagTrue) col = (col + 1) % n;
    pivotTestBasis(ekk, row, col);
  }
  ekk.status_.has_ar_matrix = false;
  ekk.initialisePartitionedRowwiseMatrix();
  REQUIRE_FALSE(ekk.ar_matrix_cutoff_eligible_);
  REQUIRE(ekk.ar_position_valid_ == maps);
  if (maps) {
    REQUIRE(ekk.ar_position_row_ids_ == row_ids);
    requireArPositionBijection(ekk);
    REQUIRE(timing.ar_position_builds == 1);
  }
  reference.createRowwisePartitioned(original, ekk.basis_.nonbasicFlag_.data());
  REQUIRE(sameRowwiseLayout(ekk.ar_matrix_, reference));
  structural += pivotAndCompare(ekk, reference, 150, 53);
  if (maps) requireArPositionBijection(ekk);
  REQUIRE(timing.ar_position_updates ==
          uint64_t(maps && arPositionTestEnabled() ? structural : 0));
  REQUIRE_FALSE(ekk.ar_matrix_cutoff_eligible_);
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, uint64_t(original.numNz()), visited));
  REQUIRE(ekk.dualRowPriceChoice(pi, visited, column_nnz) ==
          HEkk::DualRowPriceChoice::kGuard);
  REQUIRE(sameRowwiseLayout(ekk.lp_.a_matrix_, original));
}

TEST_CASE("row-wise position maps refuse duplicate and nonfinite columns",
          "[highs_lp_solver]") {
  HighsLp lp = dualRowPriceTestLp(12, std::vector<HighsInt>(80, 12));
  SECTION("repeated row in one column") {
    // This is a duplicate (row, col), rather than an ordering violation.
    lp.a_matrix_.index_[1] = lp.a_matrix_.index_[0];
  }
  SECTION("nonfinite value") { lp.a_matrix_.value_[5] = kHighsInf; }
  HEkk ekk;
  HighsNodeLpTiming timing;
  HighsNodeLpTimingScope scope(&timing);
  setupDualRowPriceEkk(ekk, lp);
  REQUIRE_FALSE(ekk.ar_matrix_cutoff_eligible_);
  ekk.buildArPositions();
  REQUIRE_FALSE(ekk.ar_position_valid_);
  REQUIRE_FALSE(ekk.arPositionsUsable());
  REQUIRE(timing.ar_position_builds == 0);
  HVector pi;
  pi.setup(lp.num_row_);
  pi.array[0] = 1;
  pi.count = -lp.num_row_;
  uint64_t visited = 0;
  HEkkDual dual(ekk);
  REQUIRE_FALSE(dual.useCutoffRowPricing(pi, uint64_t(lp.a_matrix_.numNz()),
                                       visited));
}

TEST_CASE("row-wise position update exposes corrupted maps",
          "[highs_lp_solver]") {
  if (!repartitionTestEnabled() || !arPositionTestEnabled())
    return;
#ifdef NDEBUG
  // A deliberately corrupted map (the release build has no slot assertion)
  // produces a different layout. The test-local scanning comparison must
  // detect it, proving the oracle used by the positive cases is live.
  HEkk ekk;
  HighsNodeLpTiming timing;
  HighsNodeLpTimingScope scope(&timing);
  const HighsInt n = GENERATE(80, 160);
  CAPTURE(n);
  setupDualRowPriceEkk(ekk, dualRowPriceTestLp(12, std::vector<HighsInt>(n, 12)));
  ekk.buildArPositions();
  REQUIRE(ekk.ar_position_valid_);
  REQUIRE(ekk.ar_position_row_ids_ == (n >= 128));
  HighsSparseMatrix reference;
  reference.createRowwisePartitioned(ekk.lp_.a_matrix_,
                                     ekk.basis_.nonbasicFlag_.data());
  // Enter a nonbasic structural column, pointing its first entry at another
  // column's slot in the same row.
  const HighsSparseMatrix& a = ekk.lp_.a_matrix_;
  HighsInt variable_in = -1, wrong_slot = -1;
  for (HighsInt col = 0; col < ekk.lp_.num_col_ && variable_in < 0; ++col) {
    if (ekk.basis_.nonbasicFlag_[col] != kNonbasicFlagTrue) continue;
    const HighsInt row = a.index_[a.start_[col]];
    for (HighsInt k = ekk.ar_matrix_.start_[row];
         k < ekk.ar_matrix_.p_end_[row]; ++k)
      if (ekk.ar_matrix_.index_[k] != col) {
        variable_in = col;
        wrong_slot = k;
        break;
      }
  }
  REQUIRE(variable_in >= 0);
  const HighsInt entry = a.start_[variable_in];
  const HighsInt id = ekk.ar_position_row_ids_
                          ? ekk.ar_position_static_map_[entry]
                          : entry;
  ekk.ar_slot_of_id_[id] = wrong_slot;
  const HighsInt variable_out = pivotTestBasis(ekk, 0, variable_in);
  ekk.updateMatrix(variable_in, variable_out);
  reference.update(variable_in, variable_out, a);
  REQUIRE(timing.ar_position_updates == 1);
  REQUIRE_FALSE(sameRowwiseLayout(ekk.ar_matrix_, reference));
#endif
}

TEST_CASE("mip-with-lp-solver", "[highs_lp_solver]") {
  // When solving the relaxation of a MIP. Exposed #1406
  HighsStatus status;
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  std::string filename =
      std::string(HIGHS_DIR) + "/check/instances/small_mip.mps";
  status = highs.readModel(filename);
  REQUIRE(status == HighsStatus::kOk);
  highs.setOptionValue("solver", kIpmString);
  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  highs.resetGlobalScheduler(true);
}

TEST_CASE("dual-objective-upper-bound", "[highs_lp_solver]") {
  std::string filename;
  HighsStatus status;
  HighsModelStatus model_status;
  bool bool_status;
  const double min_objective_function_value = -11.6389290663705;
  const double max_objective_function_value = 111.650960689315;
  const double smaller_min_objective_bound = -110.0;
  const double larger_min_objective_bound = -45.876;
  const double use_max_objective_bound = 150.0;
  double save_objective_bound;
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  const HighsInfo& info = highs.getInfo();

  //  status = highs.setOptionValue("log_dev_level",
  //  kHighsLogDevLevelVerbose);

  double error;
  filename = std::string(HIGHS_DIR) + "/check/instances/e226.mps";
  status = highs.readModel(filename);
  REQUIRE(status == HighsStatus::kOk);

  // Solve vanilla
  if (dev_run) printf("\nSolving vanilla LP\n");
  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  model_status = highs.getModelStatus();
  REQUIRE(model_status == HighsModelStatus::kOptimal);

  error = fabs((info.objective_function_value - min_objective_function_value) /
               min_objective_function_value);
  if (dev_run) printf("\nOptimal objective value error = %g\n", error);
  REQUIRE(error < 1e-14);

  // Set dual objective value upper bound after saving the default value
  status = highs.getOptionValue("objective_bound", save_objective_bound);
  REQUIRE(status == HighsStatus::kOk);

  status = highs.setOptionValue("objective_bound", larger_min_objective_bound);
  REQUIRE(status == HighsStatus::kOk);

  // Solve again
  if (dev_run)
    printf(
        "\nSolving LP with presolve and dual objective value upper bound of "
        "%g\n",
        larger_min_objective_bound);
  status = highs.setBasis();
  REQUIRE(status == HighsStatus::kOk);

  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  // Switch off presolve
  status = highs.setOptionValue("presolve", "off");
  REQUIRE(status == HighsStatus::kOk);

  // Solve again
  // This larger dual objective value upper bound is satisfied during phase 2
  if (dev_run)
    printf(
        "\nSolving LP without presolve and larger dual objective value upper "
        "bound of %g\n",
        larger_min_objective_bound);
  status = highs.clearSolver();
  REQUIRE(status == HighsStatus::kOk);

  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  model_status = highs.getModelStatus();
  REQUIRE(model_status == HighsModelStatus::kObjectiveBound);

  // Solve again
  // This smaller dual objective value upper bound is satisfied at the start of
  // phase 2
  if (dev_run)
    printf(
        "\nSolving LP without presolve and smaller dual objective value upper "
        "bound of %g\n",
        smaller_min_objective_bound);
  status = highs.setOptionValue("objective_bound", smaller_min_objective_bound);
  REQUIRE(status == HighsStatus::kOk);

  status = highs.setBasis();
  REQUIRE(status == HighsStatus::kOk);

  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  model_status = highs.getModelStatus();
  REQUIRE(model_status == HighsModelStatus::kObjectiveBound);

  // Solve as maximization and ensure that the dual objective value upper bound
  // isn't used
  bool_status =
      highs.changeObjectiveSense(ObjSense::kMaximize) == HighsStatus::kOk;
  REQUIRE(bool_status);

  status = highs.setOptionValue("objective_bound", use_max_objective_bound);
  REQUIRE(status == HighsStatus::kOk);

  // Solve again
  if (dev_run)
    printf(
        "\nSolving LP as maximization without presolve and dual objective "
        "value "
        "upper bound of %g\n",
        use_max_objective_bound);
  status = highs.setBasis();
  REQUIRE(status == HighsStatus::kOk);

  status = highs.run();
  REQUIRE(status == HighsStatus::kOk);

  model_status = highs.getModelStatus();
  REQUIRE(model_status == HighsModelStatus::kOptimal);

  error = fabs((info.objective_function_value - max_objective_function_value) /
               max_objective_function_value);
  if (dev_run) printf("\nOptimal objective value error = %g\n", error);
  REQUIRE(error < 1e-10);

  highs.resetGlobalScheduler(true);
}

TEST_CASE("blending-lp-ipm", "[highs_lp_solver]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {-8, -10};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {80, 120};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 2, 4};
  highs.passModel(lp);
  highs.setOptionValue("solver", kIpmString);
  highs.setOptionValue("presolve", kHighsOffString);
  highs.run();
  HighsInfo info = highs.getInfo();
  if (dev_run) {
    printf("Num primal infeasibilities = %d\n",
           int(info.num_primal_infeasibilities));
    printf("Max primal infeasibility   = %g\n", info.max_primal_infeasibility);
    printf("Sum primal infeasibilities = %g\n",
           info.sum_primal_infeasibilities);
    printf("Num   dual infeasibilities = %d\n",
           int(info.num_dual_infeasibilities));
    printf("Max   dual infeasibility   = %g\n", info.max_dual_infeasibility);
    printf("Sum   dual infeasibilities = %g\n", info.sum_dual_infeasibilities);
  }
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);

  highs.resetGlobalScheduler(true);
}

TEST_CASE("dual-objective-max", "[highs_lp_solver]") {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.sense_ = ObjSense::kMaximize;
  lp.offset_ = 10;
  lp.col_cost_ = {8, 10};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {80, 120};
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1, 1, 2, 4};
  highs.passModel(lp);
  highs.run();
  double dual_objective;
  HighsStatus return_status = highs.getDualObjectiveValue(dual_objective);
  REQUIRE(return_status == HighsStatus::kOk);
  double primal_objective = highs.getInfo().objective_function_value;
  double relative_primal_dual_gap =
      std::fabs(primal_objective - dual_objective) /
      std::max(1.0, std::fabs(primal_objective));
  REQUIRE(relative_primal_dual_gap < 1e-12);

  highs.resetGlobalScheduler(true);
}

TEST_CASE("primal reuse snapshots only computations that used FTRAN",
          "[highs_lp_solver]") {
  HEkk ekk;
  ekk.lp_.num_col_ = 2;
  ekk.lp_.num_row_ = 1;
  ekk.basis_.basicIndex_ = {2};
  ekk.basis_.nonbasicFlag_ = {1, 1, 0};
  ekk.info_.workValue_ = {0.0, -0.0, 0.0};
  ekk.info_.baseValue_ = {-0.0};
  // A no-FTRAN computation must not pay to create any snapshot storage.
  ekk.storeComputedPrimal(0.1, -1);
  REQUIRE_FALSE(ekk.has_primal_cache_);
  REQUIRE(ekk.primal_cache_basic_index_.empty());
  REQUIRE(ekk.primal_cache_work_value_.empty());
  REQUIRE(ekk.primal_cache_base_value_.empty());
  // A real FTRAN still gets the exact snapshot, including signed zeros.
  ekk.storeComputedPrimal(0.1, 0.5);
  REQUIRE(ekk.has_primal_cache_);
  REQUIRE(std::memcmp(ekk.info_.baseValue_.data(),
                      ekk.primal_cache_base_value_.data(), sizeof(double)) == 0);
  REQUIRE(std::memcmp(ekk.info_.workValue_.data(),
                      ekk.primal_cache_work_value_.data(), 3*sizeof(double)) == 0);
  // Declining a later zero-RHS snapshot must invalidate the old nonzero one.
  ekk.info_.baseValue_[0] = 12;
  ekk.storeComputedPrimal(0.1, -1);
  REQUIRE_FALSE(ekk.has_primal_cache_);
  REQUIRE(ekk.primal_cache_base_value_[0] == 0);
}

TEST_CASE("immutable primal snapshots reject nonfinite and changed inputs",
          "[highs_lp_solver]") {
  HEkk ekk;
  ekk.lp_.num_col_ = 2;
  ekk.lp_.num_row_ = 1;
  ekk.basis_.basicIndex_ = {2};
  ekk.basis_.nonbasicFlag_ = {1, 1, 0};
  ekk.info_.workValue_ = {0.0, -0.0, 0.0};
  ekk.info_.workLower_.assign(3, 0);
  ekk.info_.workUpper_.assign(3, 1);
  ekk.info_.baseValue_ = {-0.0};
  ekk.info_.baseLower_.resize(1);
  ekk.info_.baseUpper_.resize(1);
  ekk.info_.primal_col_density = .1;
  const double infinity = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (const double invalid : {infinity, -infinity, nan}) {
    ekk.info_.baseValue_[0] = invalid;
    ekk.storeComputedPrimal(.1, .5);
    REQUIRE_FALSE(ekk.has_primal_cache_);
    ekk.info_.baseValue_[0] = -0.0;
    ekk.info_.workValue_[0] = invalid;
    ekk.storeComputedPrimal(.1, .5);
    REQUIRE_FALSE(ekk.has_primal_cache_);
    ekk.info_.workValue_[0] = 0;
  }
  ekk.storeComputedPrimal(.1, .5);
  REQUIRE(ekk.has_primal_cache_);
  REQUIRE(ekk.reuseComputedPrimal());
  REQUIRE(std::signbit(ekk.info_.baseValue_[0]));
  for (const double changed : {infinity, -infinity, nan, -0.0, 1.0}) {
    ekk.info_.primal_col_density = .1;
    ekk.info_.workValue_[0] = changed;
    REQUIRE_FALSE(ekk.reuseComputedPrimal());
    REQUIRE(ekk.has_primal_cache_);  // a refusal does not modify the snapshot
  }
  ekk.info_.workValue_[0] = 0.0;
  // Values of basic variables do not enter the RHS. They may change without
  // invalidating an identical nonbasic RHS; only cached nonbasics must be finite.
  ekk.info_.workValue_[2] = nan;
  REQUIRE(ekk.reuseComputedPrimal());
  REQUIRE(std::signbit(ekk.info_.baseValue_[0]));
}

TEST_CASE("dual-objective", "[highs_lp_solver]") {
  testDualObjective("avgas");
  testDualObjective("adlittle");
  testDualObjective("etamacro");
  testDualObjective("stair");
}

void testStandardForm(const HighsLp& lp) {
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  HighsInt sense = HighsInt(lp.sense_);
  highs.passModel(lp);
  highs.run();
  //  highs.writeSolution("", kSolutionStylePretty);
  double required_objective_function_value =
      highs.getInfo().objective_function_value;

  HighsInt num_col;
  HighsInt num_row;
  HighsInt num_nz;
  double offset;
  REQUIRE(highs.getStandardFormLp(num_col, num_row, num_nz, offset) ==
          HighsStatus::kOk);

  std::vector<double> cost(num_col);
  std::vector<double> rhs(num_row);
  std::vector<HighsInt> start(num_col + 1);
  std::vector<HighsInt> index(num_nz);
  std::vector<double> value(num_nz);
  REQUIRE(highs.getStandardFormLp(num_col, num_row, num_nz, offset, cost.data(),
                                  rhs.data(), start.data(), index.data(),
                                  value.data()) == HighsStatus::kOk);

  HighsLp standard_form_lp;
  standard_form_lp.num_col_ = num_col;
  standard_form_lp.num_row_ = num_row;
  standard_form_lp.offset_ = offset;
  standard_form_lp.col_cost_ = cost;
  standard_form_lp.col_lower_.assign(num_col, 0);
  standard_form_lp.col_upper_.assign(num_col, kHighsInf);
  standard_form_lp.row_lower_ = rhs;
  standard_form_lp.row_upper_ = rhs;
  standard_form_lp.a_matrix_.start_ = start;
  standard_form_lp.a_matrix_.index_ = index;
  standard_form_lp.a_matrix_.value_ = value;
  REQUIRE(highs.passModel(standard_form_lp) == HighsStatus::kOk);
  // highs.writeModel("");
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  highs.writeSolution("", kSolutionStylePretty);
  double objective_function_value =
      sense * highs.getInfo().objective_function_value;
  double objective_difference =
      std::fabs(objective_function_value - required_objective_function_value) /
      std::max(1.0, std::fabs(required_objective_function_value));
  REQUIRE(objective_difference < 1e-10);
  const bool look_at_presolved_lp = false;
  if (look_at_presolved_lp) {
    // Strange that presolve doesn't convert the constraints
    //
    // Ax-s = b; s >= 0 into Ax >= b
    REQUIRE(highs.passModel(standard_form_lp) == HighsStatus::kOk);
    REQUIRE(highs.presolve() == HighsStatus::kOk);
    HighsLp presolved_lp = highs.getPresolvedLp();
    REQUIRE(highs.passModel(presolved_lp) == HighsStatus::kOk);
    highs.writeModel("");
  }

  highs.resetGlobalScheduler(true);
}

void testStandardFormModel(const std::string model) {
  const std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  ;
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  highs.readModel(model_file);
  HighsLp lp = highs.getLp();
  testStandardForm(lp);

  highs.resetGlobalScheduler(true);
}

TEST_CASE("standard-form-mps", "[highs_lp_solver]") {
  testStandardFormModel("avgas");
  testStandardFormModel("afiro");
}

TEST_CASE("standard-form-lp", "[highs_lp_solver]") {
  HighsLp lp;
  lp.offset_ = -0.5;
  lp.num_col_ = 4;
  lp.num_row_ = 3;
  lp.col_cost_ = {1, 1, 1, -1};
  lp.col_lower_ = {1, -kHighsInf, -kHighsInf, -1};
  lp.col_upper_ = {kHighsInf, kHighsInf, 2, 3};
  lp.row_lower_ = {0, 1, -kHighsInf};
  lp.row_upper_ = {4, kHighsInf, 4};
  lp.a_matrix_.start_ = {0, 2, 4, 6, 8};
  lp.a_matrix_.index_ = {0, 2, 0, 1, 1, 2, 0, 2};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1, 1, 1};

  testStandardForm(lp);
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);

  std::vector<HighsInt> index;
  std::vector<double> value;
  // Add a fixed column and a fixed row, and maximize
  highs.passModel(lp);
  index = {0, 1, 2};
  value = {-1, 1, -1};
  REQUIRE(highs.addCol(-2.0, 1.0, 1.0, 3, index.data(), value.data()) ==
          HighsStatus::kOk);
  index = {0, 1, 2, 3};
  value = {-2, -1, 1, 3};
  REQUIRE(highs.addRow(1.0, 1.0, 4, index.data(), value.data()) ==
          HighsStatus::kOk);
  REQUIRE(highs.changeObjectiveSense(ObjSense::kMaximize) == HighsStatus::kOk);
  if (dev_run)
    printf(
        "\nNow test by adding a fixed column and a fixed row, and "
        "maximizing\n");
  testStandardForm(highs.getLp());

  highs.resetGlobalScheduler(true);
}

TEST_CASE("simplex-stats", "[highs_lp_solver]") {
  Highs h;
  const HighsSimplexStats& simplex_stats = h.getSimplexStats();
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(simplex_stats.valid);
  REQUIRE(simplex_stats.iteration_count == 0);
  REQUIRE(simplex_stats.num_invert == 1);
  REQUIRE(simplex_stats.last_invert_num_el > 0);
  REQUIRE(simplex_stats.last_factored_basis_num_el > 0);
  REQUIRE(simplex_stats.col_aq_density == 0);
  REQUIRE(simplex_stats.row_ep_density == 0);
  REQUIRE(simplex_stats.row_ap_density == 0);
  REQUIRE(simplex_stats.row_DSE_density == 0);
  if (dev_run) h.reportSimplexStats(stdout);

  h.clearSolver();
  h.setOptionValue("presolve", kHighsOffString);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(simplex_stats.valid);
  REQUIRE(simplex_stats.iteration_count > 0);
  REQUIRE(simplex_stats.num_invert > 0);
  REQUIRE(simplex_stats.last_invert_num_el > 0);
  REQUIRE(simplex_stats.last_factored_basis_num_el > 0);
  REQUIRE(simplex_stats.col_aq_density > 0);
  REQUIRE(simplex_stats.row_ep_density > 0);
  REQUIRE(simplex_stats.row_ap_density > 0);
  REQUIRE(simplex_stats.row_DSE_density > 0);
  if (dev_run) h.reportSimplexStats(stdout);

  h.resetGlobalScheduler(true);
}

TEST_CASE("use_warm_start", "[highs_lp_solver]") {
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/avgas.mps";
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  h.run();
  HighsInt required_iteration_count = h.getInfo().simplex_iteration_count;
  h.setOptionValue("use_warm_start", false);
  h.run();
  HighsInt iteration_count = h.getInfo().simplex_iteration_count;
  REQUIRE(iteration_count == required_iteration_count);

  h.resetGlobalScheduler(true);
}

bool fileExists(const std::string& file_name) {
  std::ifstream infile(file_name);
  return static_cast<bool>(infile.good());
}

TEST_CASE("highs-files-lp", "[highs_lp_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string write_solution_file = test_name + ".sol";
  const std::string write_basis_file = test_name + ".bas";
  const std::string write_model_file = test_name + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/avgas.mps";
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  h.setOptionValue("solution_file", write_solution_file);
  h.setOptionValue("write_basis_file", write_basis_file);
  h.setOptionValue("write_model_file", write_model_file);

  h.run();

  REQUIRE(fileExists(write_model_file));
  REQUIRE(fileExists(write_solution_file));
  REQUIRE(fileExists(write_basis_file));

  h.setOptionValue("solution_file", "");
  h.setOptionValue("write_basis_file", "");
  h.setOptionValue("write_model_file", "");

  h.setOptionValue("read_basis_file", write_basis_file);

  REQUIRE(h.readModel(write_model_file) == HighsStatus::kOk);

  h.run();

  REQUIRE(h.getInfo().simplex_iteration_count == 0);

  std::remove(write_model_file.c_str());
  std::remove(write_solution_file.c_str());
  std::remove(write_basis_file.c_str());

  h.resetGlobalScheduler(true);
}

TEST_CASE("highs-files-mip", "[highs_lp_solver]") {
  const std::string test_name = Catch::getResultCapture().getCurrentTestName();
  const std::string write_solution_file = test_name + ".sol";
  const std::string write_basis_file = test_name + ".bas";
  const std::string write_model_file = test_name + ".mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/flugpl.mps";
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  h.setOptionValue("solution_file", write_solution_file);
  h.setOptionValue("write_model_file", write_model_file);

  h.run();

  REQUIRE(fileExists(write_model_file));
  REQUIRE(fileExists(write_solution_file));

  h.setOptionValue("solution_file", "");
  h.setOptionValue("write_model_file", "");

  REQUIRE(h.readModel(write_model_file) == HighsStatus::kOk);
  h.setOptionValue("read_solution_file", write_solution_file);
  HighsStatus run_status = h.run();

  REQUIRE(run_status == HighsStatus::kOk);

  std::remove(write_model_file.c_str());
  std::remove(write_solution_file.c_str());

  h.resetGlobalScheduler(true);
}

/*
TEST_CASE("highs-debug-level", "[highs_lp_solver]") {
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/avgas.mps";

  h.readModel(model_file);
  h.setOptionValue("solver", kIpmString);
  h.setOptionValue("highs_debug_level",  1);
  h.run();
  h.setOptionValue("highs_debug_level",  2);
  h.run();
  h.setOptionValue("highs_debug_level",  3);
  h.run();
  h.resetGlobalScheduler(true);
}
*/
TEST_CASE("solver-string", "[highs_lp_solver]") {
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.setOptionValue(kSolverString, "fred") == HighsStatus::kError);
  REQUIRE(h.setOptionValue(kSolverString, kHighsChooseString) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kSolverString, kSimplexString) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kSolverString, kIpmString) == HighsStatus::kOk);

#ifdef HIPO
  REQUIRE(h.setOptionValue(kSolverString, kHipoString) == HighsStatus::kOk);
#else
  REQUIRE(h.setOptionValue(kSolverString, kHipoString) == HighsStatus::kError);
#endif
  REQUIRE(h.setOptionValue(kSolverString, kIpxString) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue(kSolverString, kPdlpString) == HighsStatus::kOk);
}

TEST_CASE("choose-lp-solver", "[highs_lp_solver]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/avgas.mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);

  REQUIRE(h.setOptionValue(kSolverString, kPdlpString) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.getInfo().pdlp_iteration_count > 0);

  REQUIRE(h.setOptionValue(kSolverString, kIpmString) == HighsStatus::kOk);
  // h.setOptionValue("output_flag", true);
  h.run();
  REQUIRE(h.getInfo().ipm_iteration_count > 0);

  h.resetGlobalScheduler(true);
}

TEST_CASE("releaseMemory", "[highs_lp_solver]") {
  std::string model_file =
      std::string(HIGHS_DIR) + "/check/instances/avgas.mps";
  Highs h;
  h.setOptionValue("output_flag", dev_run);

  // First solve
  REQUIRE(h.readModel(model_file) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  double first_objective = h.getInfo().objective_function_value;

  // Release memory and verify we can solve again
  REQUIRE(h.releaseMemory() == HighsStatus::kOk);

  // Second solve on a different model
  std::string model_file2 =
      std::string(HIGHS_DIR) + "/check/instances/adlittle.mps";
  REQUIRE(h.readModel(model_file2) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  double second_objective = h.getInfo().objective_function_value;

  // Verify objectives are different (different problems)
  REQUIRE(first_objective != second_objective);

  h.resetGlobalScheduler(true);
}
