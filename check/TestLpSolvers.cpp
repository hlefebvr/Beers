#include <cmath>
#include <cstdlib>
#include <fstream>

#include "HCheckConfig.h"
#include "Highs.h"
#include "catch.hpp"
#include "util/HighsNodeLpTiming.h"
#include "util/HighsSparseMatrix.h"
#include "util/HVector.h"

const bool dev_run = false;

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
