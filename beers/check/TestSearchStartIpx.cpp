// Search, MIP start and option fixes (upstream HiGHS #3135, #3523, #3492,
// #3456, #3375, #3428), on upstream's regression cases.
//
// Part 1 (#3135): issue-3118.  Presolve calls min x + y, x + 1e10 y = 1,
// 1e10 x + y = 1, x, y binary infeasible, but the start x = y = 1e-10 is
// feasible within the tolerances.  The solve ended Optimal with the
// objective 2e-10 but a dual bound of -inf and an infinite gap; the start
// now becomes the incumbent and the gap closes at it.
//
// Part 2 (#3523): issue-3510.  The objective of a MIP start is taken from
// the incumbent in the presolved model; with the start (1, 1, 0) on the
// integers the optimum 0 must be reported, for a large and a unit cost of
// the continuous column c5.
//
// Part 3 (#3492): issue-3340.  A knapsack with a fixed column of cost 1e6
// (an objective offset after presolve) starts from a poor solution, and
// the optimum is handed in at the first user-solution query; it must be
// the incumbent at every later query.
//
// Part 4 (#3456): issue-3451.mps (minimum -135.865250363).  Upstream, IPX
// stopped before centring when it computed the analytic centre, and fixing
// columns at bounds of that point made the model infeasible.  The fork
// reaches the optimum without the fix as well, so this part guards the
// behaviour.
//
// Part 5 (#3375): a moved HighsOptions object's records refer to its own
// members.
//
// Part 6 (#3428): highsSparseTranspose with spare capacity in the index
// and value arrays counts only the matrix's non-zeros.
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"
#include "util/HighsUtils.h"

namespace {

bool relNear(double a, double b, double tol) {
  return std::fabs(a - b) <= tol * (1 + std::fabs(b));
}

void checkIssue3118() {
  const double M = 1e10;
  for (const char* simplex : {"highs", "beers-lp"}) {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 2;
    lp.col_lower_ = {0., 0.};
    lp.col_upper_ = {1., 1.};
    lp.col_cost_ = {1., 1.};
    lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
    lp.row_lower_ = {1., 1.};
    lp.row_upper_ = {1., 1.};
    lp.a_matrix_.format_ = MatrixFormat::kRowwise;
    lp.a_matrix_.start_ = {0, 2, 4};
    lp.a_matrix_.index_ = {0, 1, 0, 1};
    lp.a_matrix_.value_ = {1., M, M, 1.};
    highs.passModel(lp);
    highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
    HighsSolution start;
    start.col_value = {1 / M, 1 / M};
    highs.setSolution(start);
    highs.run();
    const HighsInfo& info = highs.getInfo();
    std::printf("issue-3118 %s: %s, objective %g, dual bound %g, gap %g\n",
                simplex,
                highs.modelStatusToString(highs.getModelStatus()).c_str(),
                info.objective_function_value, info.mip_dual_bound,
                info.mip_gap);
    beers_test::check(
        highs.getModelStatus() == HighsModelStatus::kOptimal &&
            std::fabs(info.objective_function_value - 2 / M) < 1e-9 &&
            std::fabs(info.mip_dual_bound - 2 / M) < 1e-9 &&
            info.mip_gap < 1e-9,
        std::string("issue-3118 keeps the feasible start with ") + simplex);
    highs.resetGlobalScheduler(true);
  }
}

void checkIssue3510() {
  const double inf = kHighsInf;
  HighsLp lp;
  lp.num_col_ = 6;
  lp.num_row_ = 5;
  lp.col_cost_ = {0, 0, 0, 0, 0, 1e6};
  lp.col_lower_ = {0, 0, 0, -0.003, -0.003, 0};
  lp.col_upper_ = {1, 1, 1, 0, 0, inf};
  lp.integrality_ = {HighsVarType::kInteger,    HighsVarType::kInteger,
                     HighsVarType::kInteger,    HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kContinuous};
  lp.row_lower_ = {0, -inf, -inf, 0, 0.04};
  lp.row_upper_ = {inf, 0.003, 0.0003, inf, inf};
  lp.a_matrix_.start_ = {0, 4, 8, 9, 11, 15, 16};
  lp.a_matrix_.index_ = {0, 1, 2, 4, 1, 2, 3, 4, 4, 1, 4, 0, 2, 3, 4, 4};
  lp.a_matrix_.value_ = {0.000303, 0.00265844244777602, 0.0003, 0.035,
                         0.00265844244777602, 0.0003, 0.0003, 0.007, 0.08,
                         1.0, 2.0, 1.0, 1.0, 1.0, -0.04, 1.0};
  const std::vector<HighsInt> start_index = {0, 1, 2};
  const std::vector<double> start_value = {1, 1, 0};
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (double cost : {1e6, 1.0}) {
      lp.col_cost_[5] = cost;
      Highs highs;
      highs.setOptionValue("output_flag", false);
      highs.passModel(lp);
      highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      highs.setSolution(3, start_index.data(), start_value.data());
      highs.run();
      const double obj = highs.getInfo().objective_function_value;
      std::printf("issue-3510 %s cost %g: %s, objective %g\n", simplex, cost,
                  highs.modelStatusToString(highs.getModelStatus()).c_str(),
                  obj);
      beers_test::check(
          highs.getModelStatus() == HighsModelStatus::kOptimal && obj == 0,
          std::string("issue-3510 reaches 0 with ") + simplex + " and cost " +
              std::to_string(cost));
      highs.resetGlobalScheduler(true);
    }
  }
}

struct Offer {
  std::vector<double> solution;
  std::vector<double> primal_bound_at_query;
};

void checkIssue3340() {
  const HighsInt n = 40;
  std::vector<double> cost(n + 1), lower(n + 1, 0), upper(n + 1, 1);
  std::vector<HighsInt> index(n);
  std::vector<double> weight(n);
  for (int i = 0; i < n; i++) {
    cost[i] = -(10 + (i * 37) % 23);
    index[i] = i;
    weight[i] = 5 + (i * 53) % 19;
  }
  // column n is fixed at 1: presolve moves its cost into the offset
  cost[n] = 1e6;
  lower[n] = 1;
  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("mip_heuristic_effort", 0.0);
  highs.setOptionValue("mip_heuristic_run_feasibility_jump", false);
  highs.addCols(n + 1, cost.data(), lower.data(), upper.data(), 0, nullptr,
                nullptr, nullptr);
  std::vector<HighsVarType> integrality(n, HighsVarType::kInteger);
  highs.changeColsIntegrality(0, n - 1, integrality.data());
  highs.addRow(-kHighsInf, 97, n, index.data(), weight.data());
  highs.run();
  Offer offer;
  offer.solution = highs.getSolution().col_value;
  const double optimum = highs.getInfo().objective_function_value;
  highs.clearSolver();
  HighsSolution start;
  start.col_value.assign(n + 1, 0);
  start.col_value[0] = 1;
  start.col_value[n] = 1;
  highs.setSolution(start);
  highs.setCallback(
      [](int, const std::string&, const HighsCallbackOutput* data_out,
         HighsCallbackInput* data_in, void* user_data) {
        auto& offer = *static_cast<Offer*>(user_data);
        if (offer.primal_bound_at_query.empty()) {
          data_in->user_has_solution = true;
          data_in->user_solution = offer.solution;
        }
        offer.primal_bound_at_query.push_back(data_out->mip_primal_bound);
      },
      &offer);
  highs.startCallback(kCallbackMipUserSolution);
  highs.run();
  bool ok = offer.primal_bound_at_query.size() > 1;
  for (size_t q = 1; q < offer.primal_bound_at_query.size(); q++)
    ok = ok && offer.primal_bound_at_query[q] == optimum;
  std::printf("issue-3340: optimum %.1f, %d queries, primal bound at the "
              "second query %.1f\n",
              optimum, int(offer.primal_bound_at_query.size()),
              offer.primal_bound_at_query.size() > 1
                  ? offer.primal_bound_at_query[1]
                  : kHighsInf);
  beers_test::check(ok, "issue-3340 accepts the offered optimum");
  highs.resetGlobalScheduler(true);
}

void checkIssue3451() {
  const double optimum = -135.865250363;
  for (const char* simplex : {"highs", "beers-lp"}) {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    if (highs.readModel(BEERS_ISSUE3451_MPS) != HighsStatus::kOk) {
      beers_test::check(false, "read issue-3451.mps");
      return;
    }
    highs.setOptionValue("mip_rel_gap", 0.0);
    highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
    highs.run();
    const double obj = highs.getInfo().objective_function_value;
    std::printf("issue-3451 %s: %s, objective %.9f\n", simplex,
                highs.modelStatusToString(highs.getModelStatus()).c_str(),
                obj);
    beers_test::check(highs.getModelStatus() == HighsModelStatus::kOptimal &&
                          relNear(obj, optimum, 1e-6),
                      std::string("issue-3451 reaches the optimum with ") +
                          simplex);
    highs.resetGlobalScheduler(true);
  }
}

void checkOptionsMove() {
  auto check = [](HighsOptions& options, HighsOptions& source,
                  const std::string& what) {
    const HighsInt source_strategy = source.simplex_strategy;
    const bool set =
        setLocalOptionValue(options.log_options, "simplex_strategy",
                            options.records,
                            HighsInt{kSimplexStrategyPrimal}) ==
        OptionStatus::kOk;
    beers_test::check(set &&
                          options.simplex_strategy == kSimplexStrategyPrimal &&
                          source.simplex_strategy == source_strategy,
                      what + ": the records refer to the object's own members");
  };
  {
    HighsOptions source;
    source.output_flag = false;
    source.simplex_strategy = kSimplexStrategyDual;
    HighsOptions options(std::move(source));
    check(options, source, "move construction");
  }
  {
    HighsOptions source;
    source.output_flag = false;
    source.simplex_strategy = kSimplexStrategyDual;
    HighsOptions options;
    options = std::move(source);
    check(options, source, "move assignment");
  }
}

void checkTransposeCapacity() {
  // 2 x 3 matrix [1 0 2; 0 3 0] column-wise, with two spare entries
  const std::vector<HighsInt> start = {0, 1, 2, 3};
  const std::vector<HighsInt> index = {0, 1, 0, 1, 1};
  const std::vector<double> value = {1, 3, 2, 9, 9};
  std::vector<HighsInt> ar_start, ar_index;
  std::vector<double> ar_value;
  highsSparseTranspose(2, 3, start, index, value, ar_start, ar_index,
                       ar_value);
  const bool ok = ar_start == std::vector<HighsInt>{0, 2, 3} &&
                  ar_index.size() == 3 &&
                  std::vector<HighsInt>(ar_index.begin(), ar_index.end()) ==
                      std::vector<HighsInt>{0, 2, 1} &&
                  std::vector<double>(ar_value.begin(), ar_value.end()) ==
                      std::vector<double>{1, 2, 3};
  std::printf("transpose: row starts %d %d %d, %d entries\n",
              ar_start.size() > 0 ? int(ar_start[0]) : -1,
              ar_start.size() > 1 ? int(ar_start[1]) : -1,
              ar_start.size() > 2 ? int(ar_start[2]) : -1,
              int(ar_index.size()));
  beers_test::check(ok, "the transpose ignores spare index capacity");
}

}  // namespace

int main() {
  checkIssue3118();
  checkIssue3510();
  checkIssue3340();
  checkIssue3451();
  checkOptionsMove();
  checkTransposeCapacity();
  return beers_test::failures ? 1 : 0;
}
