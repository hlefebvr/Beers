// Built-in simplex and HFactor fixes (upstream HiGHS #3353, #3352 + #3354),
// run under bilevel_simplex_solver=highs, the simplex the literature preset
// uses.
//
// Part 1 (#3353): after presolve the only dual infeasibility of
// issue-2300.mps is a free nonbasic column.  Dual phase 2 hands over to
// dual phase 1 at once, and phase 1 used the free-variable list phase 2 had
// built although free columns are boxed in phase 1: a solve error.  The
// optimum is 4.0735475989e-04.
//
// Part 2 (#3352 + #3354): a column whose largest entry is below about 1e-9
// got a minimum pivot below the absolute pivot tolerance, so an entry below
// the tolerance was chosen, deferred as singular, and zeroCol discarded a
// larger acceptable entry.  On the upstream four-column model (presolve
// off) the built-in simplex ended in a solve error; it is feasible.
#include <cmath>
#include <string>

#include "Highs.h"
#include "TestUtil.hpp"

int main() {
  {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("bilevel_simplex_solver", std::string("highs"));
    highs.setOptionValue("solver", std::string("simplex"));
    if (highs.readModel(BEERS_ISSUE2300_MPS) != HighsStatus::kOk) {
      beers_test::check(false, "read issue-2300.mps");
      return 1;
    }
    highs.run();
    const double obj = highs.getInfo().objective_function_value;
    std::printf("issue-2300: %s, objective %.10e\n",
                highs.modelStatusToString(highs.getModelStatus()).c_str(),
                obj);
    beers_test::check(highs.getModelStatus() == HighsModelStatus::kOptimal &&
                          std::fabs(obj - 4.0735475989e-04) < 1e-12,
                      "issue-2300 is solved to its optimum by the built-in "
                      "dual simplex");
    highs.resetGlobalScheduler(true);
  }
  {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("bilevel_simplex_solver", std::string("highs"));
    highs.setOptionValue("solver", std::string("simplex"));
    highs.setOptionValue("presolve", std::string("off"));
    HighsLp model;
    model.num_col_ = 4;
    model.num_row_ = 5;
    model.col_cost_ = {0, 0, 0, 0};
    model.col_lower_ = {0, 0, 0, -kHighsInf};
    model.col_upper_ = {kHighsInf, kHighsInf, kHighsInf, kHighsInf};
    model.row_lower_ = {-kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf,
                        -kHighsInf};
    model.row_upper_ = {0, 0, 0, 0, -1};
    model.a_matrix_.format_ = MatrixFormat::kColwise;
    model.a_matrix_.start_ = {0, 4, 8, 11, 14};
    model.a_matrix_.index_ = {0, 2, 3, 4, 0, 2, 3, 4, 0, 1, 4, 1, 2, 4};
    model.a_matrix_.value_ = {2, -1, 3e6, -1, -1e13, 1, -3000001,
                              1, 1, 1, -2, 1e7, -1e7, 1};
    if (highs.passModel(model) != HighsStatus::kOk) {
      beers_test::check(false, "pass the near-dependent model");
      return 1;
    }
    highs.run();
    std::printf("near-dependent columns: %s\n",
                highs.modelStatusToString(highs.getModelStatus()).c_str());
    beers_test::check(highs.getModelStatus() == HighsModelStatus::kOptimal,
                      "the near-dependent model is solved by the built-in "
                      "simplex without a false rank deficiency");
    highs.resetGlobalScheduler(true);
  }
  return beers_test::failures ? 1 : 0;
}
