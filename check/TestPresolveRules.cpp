#include <numeric>

#include "HCheckConfig.h"
#include "Highs.h"
#include "catch.hpp"
#include "lp_iface/LpSolverInterface.h"

const bool dev_run = false;

void presolveOffOn(const std::string& message, const HighsLp& lp, Highs& h,
                   const HighsInt require_presolved_model_num_col = 0,
                   const HighsInt require_presolved_model_num_row = 0,
                   const HighsInt require_presolved_model_num_nz = 0);

TEST_CASE("test-col-stuffing", "[highs_test_presolve_rules]") {
  HighsLp lp;

  Highs h;
  h.setOptionValue("output_flag", dev_run);
  h.setOptionValue("presolve_rule_test", kPresolveRuleColStuffing);
  const bool lp0 = true;
  const bool lp1 = true;
  const bool lp1a = true;
  const bool lp1b = true;

  if (lp0) {
    lp.num_col_ = 3;
    lp.num_row_ = 1;
    lp.sense_ = ObjSense::kMaximize;
    lp.col_cost_ = {1.8, 0.9, 1};
    lp.col_lower_.assign(lp.num_col_, 0);
    lp.col_upper_.assign(lp.num_col_, 1);
    lp.row_lower_ = {-kHighsInf};
    lp.row_upper_ = {4};
    lp.a_matrix_.format_ = MatrixFormat::kRowwise;
    lp.a_matrix_.start_ = {0, lp.num_col_};
    lp.a_matrix_.index_.resize(lp.num_col_);
    std::iota(lp.a_matrix_.index_.begin(), lp.a_matrix_.index_.end(), 0);
    lp.a_matrix_.value_ = {3, 2, 2};

    for (int k = 0; k < 2; k++) {
      if (dev_run) printf("\n3-variable knapsack: %s\n", k == 0 ? "LP" : "IP");
      REQUIRE(h.passModel(lp) == HighsStatus::kOk);
      h.setOptionValue("presolve_rule_test", kPresolveRuleColStuffing);
      h.run();
      if (dev_run) h.writeSolution("", 1);
      lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
    }
    lp.clear();
  }

  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_lower_.assign(lp.num_col_, 0);
  lp.col_upper_.assign(lp.num_col_, 1);
  lp.row_lower_ = {2.0};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, lp.num_col_};
  lp.a_matrix_.index_.resize(lp.num_col_);
  std::iota(lp.a_matrix_.index_.begin(), lp.a_matrix_.index_.end(), 0);
  if (lp1) {
    lp.col_cost_.assign(lp.num_col_, 1);
    lp.a_matrix_.value_.assign(lp.num_col_, 1);
    presolveOffOn("Capturing neos-787933 issue", lp, h);
  }
  if (lp1a) {
    lp.col_cost_ = {2, 1};
    lp.a_matrix_.value_.assign(lp.num_col_, 1);
    presolveOffOn("Variant A neos-787933 issue", lp, h);
  }
  if (lp1b) {
    lp.col_cost_ = {-2, -1};
    lp.a_matrix_.value_.assign(lp.num_col_, 1);
    presolveOffOn("Variant B neos-787933 issue", lp, h);
  }
  lp.clear();

  h.resetGlobalScheduler(true);
}

void presolveOffOn(const std::string& message, const HighsLp& lp, Highs& h,
                   const HighsInt require_presolved_model_num_col,
                   const HighsInt require_presolved_model_num_row,
                   const HighsInt require_presolved_model_num_nz) {
  const HighsRunData& run_data = h.getRunData();
  bool presolve_on = false;
  // If the model reduces to empty, then the output from different
  // solvers cannot be tested
  const bool reduce_to_empty = require_presolved_model_num_col == 0 &&
                               require_presolved_model_num_row == 0;
  const HighsInt to_k = reduce_to_empty ? 2 : 5;
  for (int k = 0; k < to_k; k++) {
    std::string solver = kSimplexString;
    std::string run_crossover = kHighsOnString;
    bool basis_postsolve = true;
    if (k == 0) {
      // Presolve off - to get the optimal solution to debug
      // presolve
      presolve_on = false;
    } else {
      presolve_on = true;
      if (k == 1) {
        solver = kSimplexString;
      } else if (k == 2) {
        solver = kIpmString;
      } else if (k == 3) {
        solver = kIpmString;
        run_crossover = kHighsOffString;
        basis_postsolve = false;
      } else {
        solver = kHiPdlpString;
        basis_postsolve = false;
      }
    }
    std::string presolve = presolve_on ? kHighsOnString : kHighsOffString;
    h.setOptionValue(kPresolveString, presolve);
    h.setOptionValue(kRunCrossoverString, run_crossover);
    h.setOptionValue(kSolverString, solver);
    if (dev_run)
      printf(
          "\n============\n%s: presolve = %s; solver = %s%s\n============\n\n",
          message.c_str(), presolve.c_str(), solver.c_str(),
          solver == kIpmString ? ("; run_crossover = " + run_crossover).c_str()
                               : "");
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    h.run();
    if (dev_run) h.writeSolution("", 1);
    if (presolve_on) {
      // Ensure that the model is reduced to empty
      REQUIRE(run_data.presolved_model_num_col ==
              require_presolved_model_num_col);
      REQUIRE(run_data.presolved_model_num_row ==
              require_presolved_model_num_row);
      REQUIRE(run_data.presolved_model_num_nz ==
              require_presolved_model_num_nz);
      // Ensure that dual postsolve is correct
      REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
      REQUIRE(h.getInfo().num_primal_infeasibilities == 0);
      REQUIRE(h.getInfo().num_dual_infeasibilities == 0);
      REQUIRE(h.getInfo().simplex_iteration_count == 0);
      // Ensure that any basis postsolve is correct
      if (basis_postsolve)
        REQUIRE(run_data.num_simplex_iterations_after_postsolve == 0);
    }
  }
}

namespace {
// Three binary leader choices, with continuous complements y = 1 - x.
// The best feasible choice is x = {1, 0, 1}: weight 6, objective 2.9.
// Protecting y from substitution must not instead eliminate its integer x.
// Previously presolve lost all three integer restrictions, solved the LP
// at 2.625, then repaired to 3.5 and incorrectly declared it optimal.
void checkComplementarityDoubletonRetainsInteger(const std::string& backend) {
  HighsLp lp;
  lp.num_col_ = 9;
  lp.num_row_ = 4;
  lp.col_cost_ = {0, 0, 0, 2, 2.9, 3.5, 0, 0, 0};
  lp.col_lower_.assign(9, 0);
  lp.col_upper_.assign(9, 1);
  lp.integrality_.assign(9, HighsVarType::kContinuous);
  for (HighsInt j = 0; j < 3; ++j) lp.integrality_[j] = HighsVarType::kInteger;
  lp.row_lower_ = {1, 1, 1, -kHighsInf};
  lp.row_upper_ = {1, 1, 1, 6};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4, 6, 9};
  lp.a_matrix_.index_ = {0, 3, 1, 4, 2, 5, 0, 1, 2};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1, 2, 3, 4};

  for (const std::string& presolve : {"off", "on"}) {
    INFO("backend=" << backend << ", presolve=" << presolve);
    Highs h;
    REQUIRE(h.setOptionValue("output_flag", false) == HighsStatus::kOk);
    REQUIRE(h.setOptionValue("lp_backend", backend) == HighsStatus::kOk);
    REQUIRE(h.setOptionValue("presolve", presolve) == HighsStatus::kOk);
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    for (HighsInt j = 0; j < 3; ++j)
      REQUIRE(h.addComplementarityPair(j + 3, j + 6) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(h.getObjectiveValue() == Approx(2.9));
    REQUIRE(h.getInfo().mip_dual_bound == Approx(2.9));
    const auto& value = h.getSolution().col_value;
    REQUIRE(2 * value[0] + 3 * value[1] + 4 * value[2] <= 6 + 1e-7);
    for (HighsInt j = 0; j < 3; ++j) {
      REQUIRE(std::abs(value[j] - std::round(value[j])) <= 1e-7);
      REQUIRE(value[j] + value[j + 3] == Approx(1));
      REQUIRE(std::abs(value[j + 3] * value[j + 6]) <= 1e-7);
      REQUIRE(h.getLp().integrality_[j] == HighsVarType::kInteger);
    }
    h.resetGlobalScheduler(true);
  }
}
}  // namespace

TEST_CASE("complementarity-doubleton-retains-integer",
          "[highs_test_presolve_rules]") {
  checkComplementarityDoubletonRetainsInteger("highs");
}

// Hidden ([.]): run in its own process by ctest unit_tests_upstream_mip. The
// upstream plugin keeps its own global scheduler, which a MIP run starts at
// the default thread count and resetGlobalScheduler cannot reach; sharing a
// process with the conformance tests would make their threads=1 requests fail.
TEST_CASE("complementarity-doubleton-retains-integer-upstream",
          "[highs_test_presolve_rules][.][upstream_mip_process]") {
  if (!lpBackendAvailable(LpBackendKind::kHiGHSUpstream)) return;
  checkComplementarityDoubletonRetainsInteger("highs-upstream");
}
