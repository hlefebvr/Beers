#include <cstring>
#include <limits>

#include "HCheckConfig.h"
#include "Highs.h"
#include "catch.hpp"
#include "util/HFactor.h"

const bool dev_run = false;

namespace {
// The ordinary oracle asserts on every declared non-FT mode (PF, MPF, APF).
// Do not hide those unsupported paths with a Release-only fallback fixture.
bool dseFactorReuseSupported() {
#if defined(__FAST_MATH__) || defined(_M_FP_FAST) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return true;
#endif
}

// Independent 2x2 blocks with nontrivial, binary-exact elimination, permuted
// in both rows and columns. Extra columns permit real FT basis updates.
HighsSparseMatrix dseFactorTestMatrix(const bool coupled = true) {
  const HighsInt m = 100, n = 2 * m;
  std::vector<std::vector<double>> a(m, std::vector<double>(n, 0));
  for (HighsInt j = 0; j < m; ++j) {
    const HighsInt row = (37 * j + 11) % m;
    const HighsInt col = (13 * j + 7) % m;
    a[row][col] = 4;
    if (coupled) {
      const HighsInt other_row = (37 * (j ^ 1) + 11) % m;
      a[other_row][col] = j % 2 ? 1 : 2;
    }
  }
  for (HighsInt j = 0; j < m; ++j)
    for (HighsInt row = 0; row < m; ++row)
      a[row][m + j] = 1.25 * a[row][j] + 0.25 * a[row][(j + 3) % m];
  HighsSparseMatrix matrix;
  matrix.format_ = MatrixFormat::kColwise;
  matrix.num_row_ = m;
  matrix.num_col_ = n;
  matrix.start_ = {0};
  for (HighsInt col = 0; col < n; ++col) {
    for (HighsInt row = 0; row < m; ++row) {
      if (a[row][col] == 0) continue;
      matrix.index_.push_back(row);
      matrix.value_.push_back(a[row][col]);
    }
    matrix.start_.push_back(HighsInt(matrix.index_.size()));
  }
  return matrix;
}

void fillDseFactorRhs(HVector& vector, const HighsSparseMatrix& matrix,
                       const std::vector<HighsInt>& basis,
                       const std::vector<double>& x, const bool pack) {
  vector.clear();
  REQUIRE(std::all_of(vector.array.begin(), vector.array.end(),
                      [](double v) { return v == 0; }));
  for (HighsInt j = 0; j < matrix.num_row_; ++j)
    for (HighsInt e = matrix.start_[basis[j]];
         e < matrix.start_[basis[j] + 1]; ++e)
      vector.array[matrix.index_[e]] += matrix.value_[e] * x[j];
  // Index order is deliberately unrelated to pivot or numerical row order.
  for (HighsInt row = matrix.num_row_ - 1; row >= 0; --row)
    if (vector.array[row]) vector.index[vector.count++] = row;
  vector.synthetic_tick = 123.5;
  // With packFlag=false this can be a BTRAN snapshot still needed by UPDATE.
  vector.packCount = 3;
  vector.packIndex[0] = 91;
  vector.packIndex[1] = 53;
  vector.packIndex[2] = 17;
  vector.packValue[0] = 7;
  vector.packValue[1] = -0.0;
  vector.packValue[2] = -3;
  vector.packFlag = pack;
}

bool requireDseFactorMatches(const HFactor& test_factor, HVector& oracle,
                              HVector& candidate, const double density) {
  test_factor.ftranCall(oracle, density);
  const bool reused = test_factor.ftranDseCall(candidate, density);
  REQUIRE(candidate.count == oracle.count);
  REQUIRE(candidate.count >= 0);
  REQUIRE(std::memcmp(candidate.array.data(), oracle.array.data(),
                      sizeof(double) * oracle.array.size()) == 0);
  std::vector<HighsInt> expected(oracle.index.begin(),
                                oracle.index.begin() + oracle.count);
  std::vector<HighsInt> actual(candidate.index.begin(),
                              candidate.index.begin() + candidate.count);
  if (!reused) REQUIRE(actual == expected);
  std::sort(expected.begin(), expected.end());
  std::sort(actual.begin(), actual.end());
  REQUIRE(actual == expected);
  REQUIRE(std::adjacent_find(actual.begin(), actual.end()) == actual.end());
  for (HighsInt row : actual) {
    REQUIRE(row >= 0);
    REQUIRE(row < candidate.size);
  }
  REQUIRE(candidate.packFlag == oracle.packFlag);
  REQUIRE(candidate.packCount == oracle.packCount);
  REQUIRE(std::equal(candidate.packIndex.begin(),
                     candidate.packIndex.begin() + candidate.packCount,
                     oracle.packIndex.begin()));
  REQUIRE(std::memcmp(candidate.packValue.data(), oracle.packValue.data(),
                      sizeof(double) * oracle.packCount) == 0);
  REQUIRE(std::memcmp(&candidate.synthetic_tick, &oracle.synthetic_tick,
                      sizeof(double)) == 0);
  return reused;
}
}  // namespace

TEST_CASE("DSE FTRAN unordered indices preserve values and reusable vectors",
          "[highs_test_factor][highs_dse_ftran]") {
  const bool pack = GENERATE(false, true);
  const double density = GENERATE(0.0, kHyperFtranU,
      std::nextafter(kHyperFtranU, 1.0), kHyperFtranL,
      std::nextafter(kHyperFtranL, 1.0), 1.0);
  const HighsSparseMatrix matrix = dseFactorTestMatrix();
  const HighsInt m = matrix.num_row_;
  std::vector<HighsInt> basis(m);
  for (HighsInt row = 0; row < m; ++row) basis[row] = row;
  HFactor test_factor;
  test_factor.setup(matrix, basis);
  REQUIRE(test_factor.build() == 0);
  const auto invert = test_factor.getInvert();
  REQUIRE_FALSE(invert.u_value.empty());
  bool permuted = false;
  for (HighsInt row = 0; row < m; ++row)
    permuted |= invert.u_pivot_index[row] != row;
  REQUIRE(permuted);
  HVector oracle, candidate;
  oracle.setup(m);
  candidate.setup(m);
  // Cross reIndex's 10% and clear's 30% thresholds in both directions using
  // the same vector storage, with sparse/empty solves between dense ones.
  for (HighsInt k : {11, 10, 31, 30, 9, 0, 100, 1, 4, 5, 6}) {
    CAPTURE(pack, density, k);
    std::vector<double> x(m, 0);
    for (HighsInt j = 0; j < k; ++j) x[j] = j % 2 ? -1 : 1;
    fillDseFactorRhs(oracle, matrix, basis, x, pack);
    fillDseFactorRhs(candidate, matrix, basis, x, pack);
    const bool reused = requireDseFactorMatches(test_factor, oracle, candidate,
                                                density);
    REQUIRE(oracle.array == x);
    REQUIRE(oracle.count == k);
    REQUIRE(reused == (dseFactorReuseSupported() && k > m * 0.1));
    // Generic callers retain their original ascending reIndex output.
    if (k > m * 0.1)
      REQUIRE(std::is_sorted(oracle.index.begin(), oracle.index.begin() + k));
  }
  oracle.clear();
  candidate.clear();
  REQUIRE(oracle.array == candidate.array);
  REQUIRE(std::all_of(candidate.array.begin(), candidate.array.end(),
                      [](double v) { return v == 0; }));
}

TEST_CASE("DSE FTRAN retains tiny divided results and nonfinite fallback",
          "[highs_test_factor][highs_dse_ftran]") {
  const HighsSparseMatrix matrix = dseFactorTestMatrix(false);
  const HighsInt m = matrix.num_row_;
  std::vector<HighsInt> basis(m);
  for (HighsInt row = 0; row < m; ++row) basis[row] = row;
  HFactor test_factor;
  test_factor.setup(matrix, basis);
  REQUIRE(test_factor.build() == 0);
  HVector oracle;
  oracle.setup(m);
  std::vector<double> x(m, 0);
  for (HighsInt j = 0; j < 11; ++j) x[j] = 1;
  fillDseFactorRhs(oracle, matrix, basis, x, false);
  // buildFinish permutes basis into factor-row order. RHS rows must be
  // obtained through that current basis, not the original column numbers.
  const HighsInt tiny_row = matrix.index_[matrix.start_[basis[0]]];
  oracle.array[tiny_row] = 2 * kHighsTiny;
  const HighsInt zero_row = matrix.index_[matrix.start_[basis[20]]];
  oracle.array[zero_row] = -0.0;
  oracle.index[oracle.count++] = zero_row;
  HVector candidate = oracle;
  REQUIRE(requireDseFactorMatches(test_factor, oracle, candidate, 1.0) ==
          dseFactorReuseSupported());
  // The strict tiny test happens before division, not after it.
  REQUIRE(oracle.array[0] == kHighsTiny / 2);
  REQUIRE(oracle.count == 11);

  SECTION("dense input has no index-order contract to relax") {
    fillDseFactorRhs(oracle, matrix, basis, x, false);
    oracle.count = -m;
    candidate = oracle;
    REQUIRE_FALSE(requireDseFactorMatches(test_factor, oracle, candidate, 1.0));
  }
  SECTION("unsupported infinite U pivot gives a zero after division") {
    // With finite IEEE pivots an input exceeding 1e-14 cannot underflow to
    // zero on division. Explicitly test an unsupported representation instead
    // of claiming this is a normally reachable finite LP factorization.
    const auto valid_invert = test_factor.getInvert();
    auto unsupported = valid_invert;
    unsupported.u_pivot_value[0] = kHighsInf;
    test_factor.setInvert(unsupported);
    x.assign(m, 1);
    fillDseFactorRhs(oracle, matrix, basis, x, false);
    candidate = oracle;
    REQUIRE_FALSE(requireDseFactorMatches(test_factor, oracle, candidate, 1.0));
    REQUIRE(oracle.count == m - 1);
    test_factor.setInvert(valid_invert);
    fillDseFactorRhs(oracle, matrix, basis, x, false);
    candidate = oracle;
    REQUIRE(requireDseFactorMatches(test_factor, oracle, candidate, 1.0) ==
            dseFactorReuseSupported());
  }
}

TEST_CASE("DSE FTRAN matches ordinary solves across FT updates and reinversion",
          "[highs_test_factor][highs_dse_ftran]") {
  const HighsSparseMatrix matrix = dseFactorTestMatrix();
  const HighsInt m = matrix.num_row_;
  std::vector<HighsInt> basis(m);
  for (HighsInt row = 0; row < m; ++row) basis[row] = row;
  HFactor test_factor;
  test_factor.setup(matrix, basis);
  REQUIRE(test_factor.build() == 0);
  const auto compare = [&]() {
    HVector oracle, candidate;
    oracle.setup(m);
    candidate.setup(m);
    for (HighsInt k : {1, 11, 100}) {
      std::vector<double> x(m, 0);
      for (HighsInt j = 0; j < k; ++j) x[j] = 1;
      fillDseFactorRhs(oracle, matrix, basis, x, true);
      fillDseFactorRhs(candidate, matrix, basis, x, true);
      const bool reused = requireDseFactorMatches(test_factor, oracle, candidate,
                                                  1.0);
      if (k == m) REQUIRE(reused == dseFactorReuseSupported());
      for (HighsInt row = 0; row < m; ++row)
        REQUIRE(std::fabs(oracle.array[row] - x[row]) < 1e-12);
    }
  };
  compare();
  // Distinct columns over a long FT chain, in an order unrelated to either
  // the original columns or buildFinish's permutation of the basis. Replacing
  // B_j by 1.25*B_j + 0.25*B_(j+3) keeps every intermediate basis nonsingular.
  const HighsInt update_count = 64;
  for (HighsInt step = 0; step < update_count; ++step) {
    const HighsInt original = (37 * step + 7) % m;
    const auto leaving = std::find(basis.begin(), basis.end(), original);
    REQUIRE(leaving != basis.end());
    const HighsInt row_out = HighsInt(leaving - basis.begin());
    CAPTURE(step, original, row_out);
    HVector aq, ep;
    aq.setup(m);
    ep.setup(m);
    aq.packFlag = ep.packFlag = true;
    const HighsInt entering = m + original;
    matrix.collectAj(aq, entering, 1);
    ep.count = 1;
    ep.index[0] = row_out;
    ep.array[row_out] = 1;
    test_factor.ftranCall(aq, 1.0);
    test_factor.btranCall(ep, 1.0);
    REQUIRE(aq.array[row_out] == Approx(1.25).epsilon(1e-10));
    basis[row_out] = entering;
    HighsInt hint = 0, pivot_row = row_out;
    test_factor.update(&aq, &ep, &pivot_row, &hint);
    REQUIRE(hint == 0);
    const auto updated = test_factor.getInvert();
    REQUIRE(updated.u_pivot_index.size() == size_t(m + step + 1));
    REQUIRE(updated.pf_pivot_index.size() == size_t(step + 1));
    REQUIRE(std::count(updated.u_pivot_index.begin(), updated.u_pivot_index.end(),
                       -1) == step + 1);
    compare();
  }
  REQUIRE(test_factor.build() == 0);
  REQUIRE(test_factor.getInvert().u_pivot_index.size() == size_t(m));
  compare();
}

HVector rhs;
HVector col_aq;
HVector row_ep;
std::vector<HighsInt> basic_set;
std::vector<double> solution;
HighsLp lp;
HighsInt num_col;
HighsInt num_row;
HighsInt basis_change;
HFactor factor;
HighsInt rowOut(const HighsInt variable_out);
bool iterate(const HighsInt variable_out, const HighsInt variable_in);
bool testSolve();
bool testSolveDense();

TEST_CASE("Factor-dense-tran", "[highs_test_factor]") {
  std::string filename;
  const bool avgas = false;  // true;//
  std::string model = avgas ? "avgas" : "adlittle";
  filename = std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  highs.readModel(filename);
  lp = highs.getLp();
  num_row = lp.num_row_;
  highs.run();
  basic_set.resize(num_row);
  // Get the optimal set of basic variables
  highs.getBasicVariables(basic_set.data());
  for (HighsInt iRow = 0; iRow < num_row; iRow++)
    basic_set[iRow] =
        basic_set[iRow] < 0 ? num_col - basic_set[iRow] + 1 : basic_set[iRow];
  factor.setup(lp.a_matrix_, basic_set);
  factor.build();
  solution.resize(num_row);
  HighsRandom random;
  for (HighsInt iRow = 0; iRow < num_row; iRow++)
    solution[iRow] = random.fraction();
  rhs.setup(num_row);
  REQUIRE(testSolveDense());

  highs.resetGlobalScheduler(true);
}

TEST_CASE("Factor-put-get-iterate", "[highs_test_factor]") {
  std::string filename;
  const bool avgas = false;  // true;//
  std::string model = avgas ? "avgas" : "adlittle";
  filename = std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  highs.readModel(filename);
  // Switch off presolve so that recovery of DSE weights can be
  // assessed
  highs.setOptionValue("presolve", kHighsOffString);
  highs.run();
  HighsSolution solution = highs.getSolution();
  HighsBasis basis = highs.getBasis();
  const HighsLp& lp = highs.getLp();
  double value;
  double integer_value;
  double lower;
  double upper;
  double save_lower;
  double save_upper;
  HighsInt num_test = 0;
  const HighsInt max_num_test = 10;
  bool put_iterate = false;
  if (dev_run) {
    highs.setOptionValue("highs_debug_level", 2);
    highs.setOptionValue("log_dev_level", 2);
  }
  for (HighsInt iCol = 0; iCol < lp.num_col_; iCol++) {
    value = solution.col_value[iCol];
    integer_value = round(value);
    if (std::fabs(value - integer_value) < 1e-1) continue;
    assert(basis.col_status[iCol] == HighsBasisStatus::kBasic);
    save_lower = lp.col_lower_[iCol];
    save_upper = lp.col_upper_[iCol];
    if (value < integer_value) {
      lower = integer_value;
      upper = lp.col_upper_[iCol];
    } else {
      lower = integer_value + 1;
      upper = lp.col_upper_[iCol];
    }
    if (lower > upper) continue;
    if (dev_run)
      printf(
          "\nChanging bounds on column %d (value %g) from [%g, %g] to [%g, "
          "%g]\n",
          (int)iCol, value, save_lower, save_upper, lower, upper);
    highs.changeColBounds(iCol, lower, upper);
    if (!put_iterate) {
      REQUIRE(highs.putIterate() == HighsStatus::kOk);
    } else {
      REQUIRE(highs.getIterate() == HighsStatus::kOk);
    }
    num_test++;
    highs.run();
    if (num_test == max_num_test) break;
    highs.changeColBounds(iCol, save_lower, save_upper);
  }

  highs.resetGlobalScheduler(true);
}

TEST_CASE("Factor-get-set-invert", "[highs_test_factor]") {
  std::string filename;
  const bool avgas = false;  // true;//
  std::string model = avgas ? "avgas" : "adlittle";
  filename = std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";

  Highs highs;
  if (!dev_run) highs.setOptionValue("output_flag", false);
  highs.readModel(filename);
  lp = highs.getLp();
  num_col = lp.num_col_;
  num_row = lp.num_row_;
  std::vector<HighsInt> variable_out;
  std::vector<HighsInt> variable_in;
  if (avgas) {
    variable_out = {16, 9, 15, 12, 8, 14};
    variable_in = {5, 2, 0, 4, 3, 6};
  } else {
    variable_out = {97,  151, 124, 101, 138, 130, 102, 143, 146, 140, 142,
                    116, 48,  1,   126, 134, 144, 117, 69,  3,   110, 101,
                    31,  30,  56,  100, 139, 129, 128, 127, 53,  150, 114,
                    131, 113, 111, 108, 136, 63,  120, 106, 112, 123, 59,
                    45,  71,  141, 132, 135, 121, 4,   144, 26,  145, 137,
                    98,  52,  6,   125, 134, 105, 27,  55,  147, 90,  103,
                    64,  3,   99,  50,  58,  80,  117, 119};
    variable_in = {1,  69, 76, 95,  75, 71, 48,  56, 3,   77, 80, 6,  50,
                   55, 30, 31, 64,  53, 72, 101, 3,  134, 90, 51, 0,  2,
                   61, 60, 59, 117, 52, 47, 63,  35, 38,  26, 41, 4,  144,
                   25, 44, 29, 45,  32, 24, 5,   68, 66,  56, 94, 67, 91,
                   27, 7,  58, 18,  69, 92, 31,  63, 12,  14, 6,  74, 30,
                   11, 49, 79, 53,  81, 42, 82,  58, 1};
  }
  HighsRandom random;
  solution.resize(num_row);
  basic_set.clear();
  for (HighsInt iRow = 0; iRow < num_row; iRow++) {
    solution[iRow] = random.fraction();
    basic_set.push_back(num_col + iRow);
  }
  rhs.setup(num_row);
  col_aq.setup(num_row);
  row_ep.setup(num_row);
  factor.setup(lp.a_matrix_, basic_set);
  factor.build();
  HighsInt from_basis_change = 0;
  HighsInt to_basis_change = avgas ? 3 : 65;
  for (basis_change = from_basis_change; basis_change < to_basis_change;
       basis_change++) {
    if (basis_change == 50) factor.build();
    REQUIRE(iterate(variable_out[basis_change], variable_in[basis_change]));
  }

  std::vector<HighsInt> get_basic_set = basic_set;
  InvertibleRepresentation invert = factor.getInvert();
  std::vector<InvertibleRepresentation> invert_set;
  from_basis_change = to_basis_change;
  to_basis_change = variable_out.size();
  for (basis_change = from_basis_change; basis_change < to_basis_change;
       basis_change++) {
    REQUIRE(iterate(variable_out[basis_change], variable_in[basis_change]));
    invert_set.push_back(factor.getInvert());
  }
  basis_change = -1;
  basic_set = get_basic_set;
  factor.setInvert(invert);
  REQUIRE(testSolve());

  for (basis_change = from_basis_change; basis_change < to_basis_change;
       basis_change++)
    REQUIRE(iterate(variable_out[basis_change], variable_in[basis_change]));
}

HighsInt rowOut(const HighsInt variable_out) {
  for (HighsInt iRow = 0; iRow < num_row; iRow++)
    if (basic_set[iRow] == variable_out) return iRow;
  return -1;
}

bool iterate(const HighsInt variable_out, const HighsInt variable_in) {
  const HighsInt row_out = rowOut(variable_out);
  if (row_out < 0) return false;
  row_ep.clear();
  row_ep.count = 1;
  row_ep.index[0] = row_out;
  row_ep.array[row_out] = 1;
  row_ep.packFlag = true;
  factor.btranCall(row_ep, 1);

  col_aq.clear();
  col_aq.packFlag = true;
  lp.a_matrix_.collectAj(col_aq, variable_in, 1);
  factor.ftranCall(col_aq, 1);

  basic_set[row_out] = variable_in;
  HighsInt rebuild_reason = 0;
  HighsInt lc_row_out = row_out;
  factor.update(&col_aq, &row_ep, &lc_row_out, &rebuild_reason);
  if (rebuild_reason) return false;

  return testSolve();
}

bool testSolve() {
  const bool test_all = true;
  bool test_sparse_ftran = test_all;
  bool test_sparse_btran = test_all;
  bool test_dense_ftran = test_all;
  bool test_dense_btran = test_all;
  const HighsInt check_basis_change = -66;
  const bool debug_report = basis_change == check_basis_change;
  if (debug_report) {
    printf("basis_change = %d\n", (int)basis_change);
  }
  factor.setDebugReport(debug_report);
  double error_norm;
  HighsInt iCol;
  HighsRandom random(basis_change);
  iCol = random.integer(num_row);
  if (test_sparse_ftran) {
    // Sparse FTRAN
    rhs.clear();
    lp.a_matrix_.collectAj(rhs, basic_set[iCol], 1);
    factor.ftranCall(rhs, 1);
    error_norm = 0;
    for (HighsInt iRow = 0; iRow < num_row; iRow++) {
      if (iRow == iCol) {
        error_norm = std::max(std::fabs(1 - rhs.array[iRow]), error_norm);
      } else {
        error_norm = std::max(std::fabs(rhs.array[iRow]), error_norm);
      }
    }
    if (debug_report)
      printf("Sparse FTRAN %2d: %g\n", (int)basis_change, error_norm);
    if (error_norm > 1e-4) return false;
  }

  iCol = random.integer(num_row);
  if (test_sparse_btran) {
    // Sparse BTRAN
    std::vector<double> unit;
    unit.assign(num_row, 0);
    unit[iCol] = 1.0;
    rhs.clear();
    for (HighsInt iCol = 0; iCol < num_row; iCol++) {
      rhs.array[iCol] = lp.a_matrix_.computeDot(unit, basic_set[iCol]);
      if (rhs.array[iCol]) rhs.index[rhs.count++] = iCol;
    }
    factor.btranCall(rhs, 1);
    error_norm = 0;
    for (HighsInt iRow = 0; iRow < num_row; iRow++) {
      if (iRow == iCol) {
        error_norm = std::max(std::fabs(1 - rhs.array[iRow]), error_norm);
      } else {
        error_norm = std::max(std::fabs(rhs.array[iRow]), error_norm);
      }
    }
    if (debug_report)
      printf("Sparse BTRAN %2d: %g\n", (int)basis_change, error_norm);
    if (error_norm > 1e-4) return false;
  }

  if (test_dense_ftran) {
    // FTRAN
    rhs.clear();
    for (HighsInt iCol = 0; iCol < num_row; iCol++)
      lp.a_matrix_.collectAj(rhs, basic_set[iCol], solution[iCol]);
    factor.ftranCall(rhs, 1);
    error_norm = 0;
    for (HighsInt iRow = 0; iRow < num_row; iRow++)
      error_norm =
          std::max(std::fabs(solution[iRow] - rhs.array[iRow]), error_norm);
    if (debug_report)
      printf("Dense  FTRAN %2d: %g\n", (int)basis_change, error_norm);
    if (error_norm > 1e-4) return false;
  }

  if (test_dense_btran) {
    // BTRAN
    rhs.clear();
    for (HighsInt iCol = 0; iCol < num_row; iCol++) {
      rhs.array[iCol] = lp.a_matrix_.computeDot(solution, basic_set[iCol]);
      if (rhs.array[iCol]) rhs.index[rhs.count++] = iCol;
    }
    factor.btranCall(rhs, 1);
    error_norm = 0;
    for (HighsInt iRow = 0; iRow < num_row; iRow++)
      error_norm =
          std::max(std::fabs(solution[iRow] - rhs.array[iRow]), error_norm);
    if (debug_report)
      printf("Dense  BTRAN %2d: %g\n", (int)basis_change, error_norm);
    if (error_norm > 1e-4) return false;
  }
  factor.setDebugReport(false);
  return true;
}

bool testSolveDense() {
  const bool test_all = true;
  bool test_sparse_ftran = test_all;
  bool test_sparse_btran = test_all;
  bool test_dense_ftran = test_all;
  bool test_dense_btran = test_all;
  std::vector<double> rhs_dense;
  double error_norm = 0;
  HighsInt iCol;
  if (test_sparse_ftran) {
    HighsRandom random;
    iCol = random.integer(num_row);
    rhs.clear();
    lp.a_matrix_.collectAj(rhs, basic_set[iCol], 1);
    rhs_dense = rhs.array;
    factor.ftranCall(rhs_dense);
    error_norm = 0;
    for (HighsInt iRow = 0; iRow < num_row; iRow++) {
      if (iRow == iCol) {
        error_norm = std::max(std::fabs(1 - rhs_dense[iRow]), error_norm);
      } else {
        error_norm = std::max(std::fabs(rhs_dense[iRow]), error_norm);
      }
    }
    if (dev_run) printf("Sparse  FTRAN: %g\n", error_norm);
    if (error_norm > 1e-4) return false;
  }

  if (test_dense_ftran) {
    rhs.clear();
    for (HighsInt iCol = 0; iCol < num_row; iCol++)
      lp.a_matrix_.collectAj(rhs, basic_set[iCol], solution[iCol]);
    rhs_dense = rhs.array;
    factor.ftranCall(rhs_dense);
    error_norm = 0;
    for (HighsInt iRow = 0; iRow < num_row; iRow++)
      error_norm =
          std::max(std::fabs(solution[iRow] - rhs_dense[iRow]), error_norm);
    if (dev_run) printf("Dense   FTRAN: %g\n", error_norm);
    if (error_norm > 1e-4) return false;
  }

  if (test_sparse_btran) {
    // Sparse BTRAN
    std::vector<double> unit;
    unit.assign(num_row, 0);
    unit[iCol] = 1.0;
    rhs_dense.clear();
    for (HighsInt iCol = 0; iCol < num_row; iCol++)
      rhs_dense.push_back(lp.a_matrix_.computeDot(unit, basic_set[iCol]));
    factor.btranCall(rhs_dense);
    error_norm = 0;
    for (HighsInt iRow = 0; iRow < num_row; iRow++) {
      if (iRow == iCol) {
        error_norm = std::max(std::fabs(1 - rhs_dense[iRow]), error_norm);
      } else {
        error_norm = std::max(std::fabs(rhs_dense[iRow]), error_norm);
      }
    }
    if (dev_run) printf("Sparse  BTRAN: %g\n", error_norm);
    if (error_norm > 1e-4) return false;
  }

  if (test_dense_btran) {
    // Dense BTRAN
    rhs_dense.clear();
    for (HighsInt iCol = 0; iCol < num_row; iCol++)
      rhs_dense.push_back(lp.a_matrix_.computeDot(solution, basic_set[iCol]));
    factor.btranCall(rhs_dense);
    error_norm = 0;
    for (HighsInt iRow = 0; iRow < num_row; iRow++)
      error_norm =
          std::max(std::fabs(solution[iRow] - rhs_dense[iRow]), error_norm);
    if (dev_run) printf("Sparse  BTRAN: %g\n", error_norm);
    if (error_norm > 1e-4) return false;
  }

  return true;
}
