// Presolve robustness fixes (upstream HiGHS #3232, #3261, #3270, #3367,
// #3385, #3392, #3472, #3566, #3580).
//
// Each case is a model from upstream's regression tests on which presolve
// missed a reduction, reached a wrong status, read stale data or (in builds
// with assertions) aborted. Only pr-3261 and dual-bound-relaxation-unbounded
// fail on the unfixed sources in a release build; the comments say why the
// others do not. Models without integers run as LPs; the others
// run with presolve on (and off where upstream checks both) under both
// simplex solvers.
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;

void passLp(Highs& highs, const HighsLp& lp) {
  if (highs.passModel(lp) != HighsStatus::kOk)
    beers_test::check(false, "pass model " + lp.model_name_);
}

using Setup = std::function<void(Highs&)>;
using Verdict = std::function<bool(Highs&)>;

void runCase(const std::string& name, const Setup& setup,
             const std::vector<std::string>& presolve, const Verdict& verdict) {
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (const std::string& p : presolve) {
      Highs highs;
      highs.setOptionValue("output_flag", false);
      highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      setup(highs);
      highs.setOptionValue("presolve", p);
      const HighsStatus run_status = highs.run();
      std::printf("%s %s presolve %s: run %d, %s, objective %.9g\n",
                  name.c_str(), simplex, p.c_str(), int(run_status),
                  highs.modelStatusToString(highs.getModelStatus()).c_str(),
                  highs.getInfo().objective_function_value);
      beers_test::check(run_status != HighsStatus::kError && verdict(highs),
                        name + " with " + simplex + ", presolve " + p);
      highs.resetGlobalScheduler(true);
    }
  }
}

Verdict optimal(double optimum) {
  return [optimum](Highs& h) {
    const double obj = h.getInfo().objective_function_value;
    return h.getModelStatus() == HighsModelStatus::kOptimal &&
           std::fabs(obj - optimum) <= 1e-6 * std::max(1.0, std::fabs(optimum));
  };
}

}  // namespace

int main() {
  // #3232: single-equation dual fixing was not retried after a column of the
  // row changed, so presolve stopped short of an empty model. The model
  // already presolves to empty without the fix here.
  {
    HighsLp lp;
    lp.model_name_ = "issue-3140";
    lp.num_col_ = 9;
    lp.num_row_ = 5;
    lp.col_cost_ = {4, 0, 0, -3, -1, 4, -4, 1, -4};
    lp.col_lower_ = {0, 1, 0, 0, 0, 0, 0, 0, 0};
    lp.col_upper_ = {10, 9, 0, 8, 9, 6, 5, 7, 7};
    lp.row_lower_ = {8, -kInf, -1, 1, -kInf};
    lp.row_upper_ = {8, -3, -1, kInf, 3};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 2, 3, 3, 5, 7, 9, 11, 13, 15};
    lp.a_matrix_.index_ = {1, 2, 0, 0, 3, 3, 4, 0, 3, 2, 3, 2, 4, 0, 1};
    lp.a_matrix_.value_ = {-3, -2, 1, 2, 1, -3, 2, 1, -3, -1, 1, 1, 3, -3, -2};
    Highs h;
    h.setOptionValue("output_flag", false);
    passLp(h, lp);
    h.presolve();
    std::printf("issue-3140 presolve status: %s\n",
                h.presolveStatusToString(h.getModelPresolveStatus()).c_str());
    beers_test::check(
        h.getModelPresolveStatus() == HighsPresolveStatus::kReducedToEmpty,
        "issue-3140 presolves to empty");
    h.resetGlobalScheduler(true);
  }

  // #3261: a parallel-column merge that postsolve refused went ahead
  // without a postsolve record.
  runCase(
      "pr-3261",
      [](Highs& h) {
        HighsLp lp;
        lp.model_name_ = "pr-3261";
        lp.num_col_ = 2;
        lp.num_row_ = 1;
        lp.sense_ = ObjSense::kMaximize;
        lp.col_cost_ = {2, 2};
        lp.col_lower_ = {0, 2};
        lp.col_upper_ = {1, 3};
        lp.row_lower_ = {0};
        lp.row_upper_ = {7};
        lp.a_matrix_.start_ = {0, 1, 2};
        lp.a_matrix_.index_ = {0, 0};
        lp.a_matrix_.value_ = {2, 2};
        lp.integrality_ = {HighsVarType::kInteger,
                           HighsVarType::kSemiContinuous};
        passLp(h, lp);
      },
      {"on"}, optimal(7.0));

  // #3270: implied row-dual bounds derived before an inequality became an
  // equation hid the unboundedness of this LP (ray x0 = x1 = t, x2 = 0).
  runCase(
      "dual-bound-relaxation-unbounded",
      [](Highs& h) {
        HighsLp lp;
        lp.model_name_ = "dual-bound-relaxation-unbounded";
        lp.num_col_ = 3;
        lp.num_row_ = 2;
        lp.col_cost_ = {0, -5, 0};
        lp.col_lower_ = {0, 0, 0};
        lp.col_upper_ = {kInf, kInf, 1};
        lp.row_lower_ = {-kInf, -kInf};
        lp.row_upper_ = {0, 1};
        lp.a_matrix_.format_ = MatrixFormat::kColwise;
        lp.a_matrix_.start_ = {0, 2, 4, 6};
        lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
        lp.a_matrix_.value_ = {1, -1, -1, 1, -1, 1};
        passLp(h, lp);
      },
      {"on"},
      [](Highs& h) {
        return h.getModelStatus() == HighsModelStatus::kUnbounded;
      });

  // #3385: rows with an infinite side were taken for implied equations.
  // Only an assertion caught this; release builds reach the same status
  // without the fix.
  runCase(
      "implied-equation-unbounded",
      [](Highs& h) {
        HighsLp lp;
        lp.model_name_ = "implied-equation-unbounded";
        lp.num_col_ = 8;
        lp.num_row_ = 2;
        lp.col_cost_ = {-4, -1, 0, 0, 0, 0, -3, -4};
        lp.col_lower_ = {-kInf, 0, -kInf, 0, 4, 0, 0, -10};
        lp.col_upper_ = {5, kInf, 3, 1, 9, 4, 1, 10};
        lp.row_lower_ = {-19, -1};
        lp.row_upper_ = {kInf, kInf};
        lp.integrality_ = {
            HighsVarType::kInteger,        HighsVarType::kInteger,
            HighsVarType::kInteger,        HighsVarType::kInteger,
            HighsVarType::kSemiContinuous, HighsVarType::kInteger,
            HighsVarType::kInteger,        HighsVarType::kContinuous};
        lp.a_matrix_.format_ = MatrixFormat::kColwise;
        lp.a_matrix_.start_ = {0, 1, 2, 3, 4, 6, 8, 9, 11};
        lp.a_matrix_.index_ = {0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1};
        lp.a_matrix_.value_ = {7, -9, -1, -3, -1, -3, -3, 1, 1, 2, -8};
        passLp(h, lp);
      },
      {"off", "on"},
      [](Highs& h) {
        return h.getModelStatus() == HighsModelStatus::kUnbounded ||
               h.getModelStatus() == HighsModelStatus::kUnboundedOrInfeasible;
      });

  // #3392: row presolve did not see that a free singleton column forces a
  // positive dual on a row without a lower side (upstream issue 3391).
  // The fork's presolve reaches the same status without the fix.
  {
    HighsLp lp;
    lp.model_name_ = "issue-3391";
    lp.num_col_ = 3;
    lp.num_row_ = 2;
    lp.col_cost_ = {0, 1, 0};
    lp.col_lower_.assign(lp.num_col_, -kInf);
    lp.col_upper_.assign(lp.num_col_, kInf);
    lp.row_lower_.assign(lp.num_row_, -kInf);
    lp.row_upper_.assign(lp.num_row_, 0);
    lp.a_matrix_.start_ = {0, 2, 3, 5};
    lp.a_matrix_.index_ = {0, 1, 1, 0, 1};
    lp.a_matrix_.value_ = {-1, -1, 1, -1, -2};
    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("solver", "ipm");
    h.setOptionValue("run_crossover", "off");
    passLp(h, lp);
    h.run();
    std::printf("issue-3391: %s\n",
                h.modelStatusToString(h.getModelStatus()).c_str());
    beers_test::check(h.getModelStatus() == HighsModelStatus::kUnbounded,
                      "issue-3391 is unbounded");
    h.resetGlobalScheduler(true);
  }

  // #3472: fixing a column while checking a row for dominated columns
  // shrank the shared stored row under the loop (a container overflow
  // under the address sanitizer). A release build solves it without the
  // fix too.
  runCase(
      "dominated-cols-container-overflow",
      [](Highs& h) {
        if (h.readModel(BEERS_DOMINATED_COLS_MPS) != HighsStatus::kOk)
          beers_test::check(false, "read dominated-cols-container-overflow");
      },
      {"on"}, optimal(2.0));

  // #3566: the doubleton-equation pass incremented the iterator of an
  // equation that row presolve had re-keyed (upstream issue 3557). The
  // undefined behaviour has no visible effect in a release build.
  runCase(
      "doubleton-equations-reinserted-row",
      [](Highs& h) {
        HighsLp lp;
        lp.model_name_ = "doubleton-equations-reinserted-row";
        lp.num_col_ = 3;
        lp.num_row_ = 1;
        lp.col_cost_ = {0, -8, 10};
        lp.col_lower_ = {-1, 0, -1};
        lp.col_upper_ = {2, 3, 0};
        lp.row_lower_ = {-16};
        lp.row_upper_ = {-16};
        lp.a_matrix_.format_ = MatrixFormat::kColwise;
        lp.a_matrix_.start_ = {0, 1, 2, 3};
        lp.a_matrix_.index_ = {0, 0, 0};
        lp.a_matrix_.value_ = {2, -5, 5};
        lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                           HighsVarType::kInteger};
        h.setOptionValue("presolve_rule_off",
                         HighsInt{(1 << kPresolveRuleForcingRow) |
                                  (1 << kPresolveRuleDoubletonEquation)});
        passLp(h, lp);
      },
      {"on"}, optimal(-34.0));

  // #3580: basis postsolve of a merged duplicate column hit an always-false
  // assertion when the column ends nonbasic at zero with a finite upper
  // bound (upstream issue 3565). Only builds with assertions abort.
  runCase(
      "issue-3565",
      [](Highs& h) {
        HighsLp lp;
        lp.model_name_ = "issue-3565";
        lp.num_col_ = 3;
        lp.num_row_ = 1;
        lp.col_cost_ = {-28, -1, -2.8};
        lp.col_lower_ = {-kInf, -1, 1};
        lp.col_upper_ = {1, kInf, kInf};
        lp.row_lower_ = {1};
        lp.row_upper_ = {1};
        lp.a_matrix_.format_ = MatrixFormat::kColwise;
        lp.a_matrix_.start_ = {0, 1, 2, 3};
        lp.a_matrix_.index_ = {0, 0, 0};
        lp.a_matrix_.value_ = {1, 1, 0.1};
        passLp(h, lp);
      },
      {"on"},
      [](Highs& h) {
        return h.getModelStatus() == HighsModelStatus::kOptimal;
      });

  // #3367: upstream issue 3359 (parallel rows on a larger model) must run;
  // it also runs without the fix here.
  runCase(
      "issue-3359",
      [](Highs& h) {
        if (h.readModel(BEERS_ISSUE3359_MPS) != HighsStatus::kOk)
          beers_test::check(false, "read 3359.mps");
      },
      {"on"},
      [](Highs& h) {
        return h.getModelStatus() != HighsModelStatus::kSolveError;
      });

  return beers_test::failures ? 1 : 0;
}
