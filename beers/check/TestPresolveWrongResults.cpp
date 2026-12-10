// Presolve and postsolve fixes for wrong results (upstream HiGHS #3234,
// #3260, #3268, #3276, #3285, #3290, #3332, #3411, #3468, #3248, #3313).
//
// Each case is a model from upstream's regression tests, or one of the same
// defect found on Beers' own instances (simple-probing-implied-bounds), on
// which presolve or postsolve produced a wrong status, a wrong objective or
// wrong duals.
// The MIP cases run with presolve on (and off where upstream checks both)
// under both simplex solvers.
#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"

namespace {

const double kInf = kHighsInf;

bool objectiveOk(double obj, double optimum) {
  return std::fabs(obj - optimum) <= 1e-6 * std::max(1.0, std::fabs(optimum));
}

struct MipCase {
  std::string name;
  std::function<void(Highs&)> load;
  HighsModelStatus status;
  double optimum;
  std::vector<std::string> presolve;
  std::function<void(Highs&)> options;
};

void runMip(const MipCase& c) {
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (const std::string& presolve : c.presolve) {
      Highs highs;
      highs.setOptionValue("output_flag", false);
      highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      if (c.options) c.options(highs);
      c.load(highs);
      highs.setOptionValue("presolve", presolve);
      highs.run();
      const HighsModelStatus status = highs.getModelStatus();
      const double obj = highs.getInfo().objective_function_value;
      std::printf("%s %s presolve %s: %s, objective %.9g\n", c.name.c_str(),
                  simplex, presolve.c_str(),
                  highs.modelStatusToString(status).c_str(), obj);
      bool ok = status == c.status;
      if (ok && c.status == HighsModelStatus::kOptimal)
        ok = objectiveOk(obj, c.optimum);
      beers_test::check(ok, c.name + " with " + simplex + ", presolve " +
                                presolve);
      highs.resetGlobalScheduler(true);
    }
  }
}

void passLp(Highs& highs, const HighsLp& lp) {
  if (highs.passModel(lp) != HighsStatus::kOk)
    beers_test::check(false, "pass model " + lp.model_name_);
}

void readFile(Highs& highs, const char* file) {
  if (highs.readModel(file) != HighsStatus::kOk)
    beers_test::check(false, std::string("read ") + file);
}

}  // namespace

int main() {
  std::vector<MipCase> cases;

  // #3234: inequality strengthening in double precision gave a wrong optimum.
  cases.push_back({"issue-2900",
                   [](Highs& h) { readFile(h, BEERS_ISSUE2900_MPS); },
                   HighsModelStatus::kOptimal,
                   294856559.369,
                   {"off", "on"},
                   nullptr});

  // #3260: simple probing substituted with implied bounds that an earlier
  // substitution of the same row had changed.
  cases.push_back({"pr-3260",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "pr-3260";
                     lp.num_col_ = 3;
                     lp.num_row_ = 2;
                     lp.col_cost_ = {0, 0, 0};
                     lp.col_lower_ = {0, 0, -3};
                     lp.col_upper_ = {0, 1, 0};
                     lp.row_lower_ = {-1, -1};
                     lp.row_upper_ = {-1, -1};
                     lp.a_matrix_.start_ = {0, 2, 4, 6};
                     lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
                     lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1};
                     lp.integrality_ = {HighsVarType::kInteger,
                                        HighsVarType::kInteger,
                                        HighsVarType::kContinuous};
                     passLp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   0.0,
                   {"on"},
                   nullptr});

  // The same defect when a fixed column comes first in the row: simple
  // probing on -3 b + 4 z + y = 0 (b binary, z fixed at 0, y in [0, 4])
  // meets the right-hand side only with y's implied upper bound 3, derived
  // from y + z <= 3.  Removing z first resets the implied bounds derived
  // from the rows z appears in; substituting y with its box [0, 4] gives
  // y = 4 b, so b = 1 looks infeasible and the optimum b = 1, y = 3
  // (objective -1) is cut off.
  cases.push_back({"simple-probing-implied-bounds",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "simple-probing-implied-bounds";
                     lp.num_col_ = 3;  // b, z, y
                     lp.num_row_ = 2;
                     lp.col_cost_ = {-1, 0, 0};
                     lp.col_lower_ = {0, 0, 0};
                     lp.col_upper_ = {1, 0, 4};
                     lp.row_lower_ = {-kInf, 0};
                     lp.row_upper_ = {3, 0};
                     lp.a_matrix_.format_ = MatrixFormat::kColwise;
                     lp.a_matrix_.start_ = {0, 1, 3, 5};
                     lp.a_matrix_.index_ = {1, 0, 1, 0, 1};
                     lp.a_matrix_.value_ = {-3, 1, 4, 1, 1};
                     lp.integrality_ = {HighsVarType::kInteger,
                                        HighsVarType::kInteger,
                                        HighsVarType::kContinuous};
                     passLp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   -1.0,
                   {"off", "on"},
                   nullptr});

  // #3268: substituting an integer column by an implied-integer one lost
  // the integrality.
  cases.push_back({"pr-3268",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "pr-3268";
                     lp.num_col_ = 5;
                     lp.num_row_ = 3;
                     lp.sense_ = ObjSense::kMaximize;
                     lp.col_cost_ = {0, 0, 0, 0, 0};
                     lp.col_lower_ = {-1, -1, -2, 0, 1};
                     lp.col_upper_ = {kInf, 0, 0, 1, 2};
                     lp.row_lower_ = {-kInf, -4, 2};
                     lp.row_upper_ = {-5, -4, 2};
                     lp.a_matrix_.start_ = {0, 2, 4, 6, 8, 10};
                     lp.a_matrix_.index_ = {1, 2, 0, 1, 0, 1, 0, 2, 1, 2};
                     lp.a_matrix_.value_ = {2, -2, 1, -6, 3, 2, -1, 1, -2, 1};
                     lp.integrality_ = {
                         HighsVarType::kContinuous, HighsVarType::kInteger,
                         HighsVarType::kInteger, HighsVarType::kInteger,
                         HighsVarType::kSemiInteger};
                     passLp(h, lp);
                   },
                   HighsModelStatus::kInfeasible,
                   0.0,
                   {"on"},
                   nullptr});

  // #3276: a new implied-integer column kept a weaker bound than its
  // fractional implied bound (upstream issue 3274).
  cases.push_back({"issue-3274-1",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "issue-3274-1";
                     lp.num_col_ = 4;
                     lp.num_row_ = 3;
                     lp.col_cost_ = {0, 1, 0, 0};
                     lp.col_lower_ = {-kInf, -kInf, 0, 0};
                     lp.col_upper_ = {kInf, kInf, kInf, kInf};
                     lp.row_lower_ = {0, 0, -12};
                     lp.row_upper_ = {kInf, 0, kInf};
                     lp.a_matrix_.start_ = {0, 1, 2, 5, 7};
                     lp.a_matrix_.index_ = {1, 0, 0, 1, 2, 1, 2};
                     lp.a_matrix_.value_ = {1, 1, -1, 1, -68, -1, -1};
                     lp.integrality_ = {
                         HighsVarType::kInteger, HighsVarType::kInteger,
                         HighsVarType::kContinuous, HighsVarType::kInteger};
                     passLp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   0.0,
                   {"on", "off"},
                   nullptr});
  cases.push_back({"issue-3274-2",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "issue-3274-2";
                     lp.num_col_ = 3;
                     lp.num_row_ = 2;
                     lp.col_cost_ = {1, 0, 0};
                     lp.col_lower_ = {1, -kInf, -kInf};
                     lp.col_upper_ = {3, 1, kInf};
                     lp.row_lower_ = {13, 0};
                     lp.row_upper_ = {kInf, 0};
                     lp.a_matrix_.start_ = {0, 2, 4, 5};
                     lp.a_matrix_.index_ = {0, 1, 0, 1, 1};
                     lp.a_matrix_.value_ = {9, 1, 7, -1, -1};
                     lp.integrality_ = {HighsVarType::kSemiContinuous,
                                        HighsVarType::kInteger,
                                        HighsVarType::kInteger};
                     passLp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   1.0,
                   {"on", "off"},
                   nullptr});

  // #3285: dominated-column analysis applied an infinite bound prediction.
  cases.push_back({"presolve-free-integer-column",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "presolve-free-integer-column";
                     lp.num_col_ = 6;
                     lp.num_row_ = 2;
                     lp.col_cost_ = {-50, 0, 0, -3, 5, 0};
                     lp.col_lower_ = {-kInf, -kInf, -kInf, 0, 0, -3};
                     lp.col_upper_ = {9, kInf, kInf, 6, 1, 6};
                     lp.row_lower_ = {-kInf, -2};
                     lp.row_upper_ = {-6, -2};
                     lp.a_matrix_.format_ = MatrixFormat::kColwise;
                     lp.a_matrix_.start_ = {0, 1, 3, 4, 5, 6, 7};
                     lp.a_matrix_.index_ = {1, 0, 1, 1, 1, 1, 0};
                     lp.a_matrix_.value_ = {-1, -1, -1, -3, 1, 4, -1};
                     lp.integrality_ = {
                         HighsVarType::kContinuous, HighsVarType::kContinuous,
                         HighsVarType::kInteger,    HighsVarType::kInteger,
                         HighsVarType::kInteger,    HighsVarType::kInteger};
                     passLp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   -468.0,
                   {"on"},
                   nullptr});

  // #3290: dominated-column analysis tested the second bound of a column it
  // had already fixed. Upstream's model; it is solved correctly without the
  // fix too, so it only guards against a regression here.
  cases.push_back(
      {"dominated-column-double-fixing",
       [](Highs& h) {
         HighsLp lp;
         lp.model_name_ = "dominated-column-double-fixing";
         lp.num_col_ = 12;
         lp.num_row_ = 10;
         lp.col_cost_ = {-6, -4, 4, 8, 1, 5, -3, -3, -10, 4, 0, 0};
         lp.col_lower_.assign(lp.num_col_, 0);
         lp.col_upper_.assign(lp.num_col_, 1);
         lp.integrality_.assign(lp.num_col_, HighsVarType::kInteger);
         lp.row_lower_ = {-kInf, -kInf, -kInf, -kInf, -kInf,
                          -2,    -kInf, -kInf, -1,    -kInf};
         lp.row_upper_ = {3, -2, 3, 1, 4, -2, -1, 4, -1, 1};
         lp.a_matrix_.format_ = MatrixFormat::kColwise;
         lp.a_matrix_.start_ = {0, 2, 8, 11, 13, 14, 17, 20, 23, 27, 30, 33, 38};
         lp.a_matrix_.index_ = {5, 9, 1, 3, 4, 5, 6, 8, 1, 4, 5, 5, 8,
                                2, 1, 6, 7, 2, 7, 8, 1, 4, 8, 1, 3, 4,
                                9, 4, 5, 6, 1, 8, 9, 4, 6, 7, 8, 9};
         lp.a_matrix_.value_ = {-4, 1,  -1, -4, -3, 1,  -1, 3,  4,  1,
                                -4, -1, 1,  -1, -2, 1,  -1, -2, -1, -4,
                                -1, -4, -2, -3, 1,  -1, -1, 4,  4,  -1,
                                1,  4,  -1, -2, -1, 1,  3,  1};
         passLp(h, lp);
       },
       HighsModelStatus::kInfeasible,
       0.0,
       {"off", "on"},
       nullptr});

  // #3332: implied row-dual bounds survived the loss of the dual side they
  // were derived from.
  cases.push_back({"implied-row-dual-bound-invalidation",
                   [](Highs& h) {
                     HighsLp lp;
                     lp.model_name_ = "implied-row-dual-bound-invalidation";
                     lp.num_col_ = 6;
                     lp.num_row_ = 2;
                     lp.col_cost_ = {0, 0, 0, 0, 4, -2};
                     lp.col_lower_ = {-kInf, -5, 0, -5, 0, 0};
                     lp.col_upper_ = {-10, kInf, kInf, 5, 7, 2};
                     lp.row_lower_ = {-13, 11};
                     lp.row_upper_ = {kInf, 11};
                     lp.integrality_ = {
                         HighsVarType::kInteger,    HighsVarType::kInteger,
                         HighsVarType::kInteger,    HighsVarType::kContinuous,
                         HighsVarType::kInteger,    HighsVarType::kInteger};
                     lp.a_matrix_.format_ = MatrixFormat::kColwise;
                     lp.a_matrix_.start_ = {0, 2, 4, 5, 6, 8, 10};
                     lp.a_matrix_.index_ = {0, 1, 0, 1, 1, 1, 0, 1, 0, 1};
                     lp.a_matrix_.value_ = {-3, 1, -1, -1, -2, -1, -8, 1, -1, 10};
                     passLp(h, lp);
                   },
                   HighsModelStatus::kOptimal,
                   -4.0,
                   {"on", "off"},
                   nullptr});

  // #3468: inequality strengthening dropped small terms and derived an
  // invalid coefficient (optimum 21166, wrong answer 23138).
  cases.push_back({"issue-3461",
                   [](Highs& h) { readFile(h, BEERS_ISSUE3461_MPS); },
                   HighsModelStatus::kOptimal,
                   21166.0,
                   {"on"},
                   [](Highs& h) {
                     h.setOptionValue("mip_rel_gap", 0.0);
                     h.setOptionValue("mip_abs_gap", 0.0);
                   }});

  for (const MipCase& c : cases) runMip(c);

  // #3411: worst-case integer bounds rounded with the unscaled tolerance
  // fixed a column where the row is violated (upstream issue 3389). Either
  // optimum is valid within the MIP feasibility tolerance.
  {
    const double tol = 1.0 / (1 << 20);
    const double coeff = 2 / tol;
    for (int variant = 0; variant < 2; ++variant) {
      HighsLp lp;
      lp.num_col_ = 2;
      lp.num_row_ = 4;
      lp.sense_ = ObjSense::kMaximize;
      lp.col_cost_ = {1, 0};
      lp.col_lower_ = {0, 0};
      lp.col_upper_ = {3, 3};
      lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
      lp.a_matrix_.format_ = MatrixFormat::kColwise;
      lp.a_matrix_.start_ = {0, 2, 6};
      lp.a_matrix_.index_ = {0, 1, 0, 1, 2, 3};
      if (variant == 0) {
        lp.row_lower_ = {-0.5 * coeff, -kInf, 1, -kInf};
        lp.row_upper_ = {kInf, 0.5 * coeff - 1, kInf, 1};
        lp.a_matrix_.value_ = {-coeff, -coeff, 1.5 * coeff - 1,
                               1.5 * coeff - 1, 1, 1};
      } else {
        lp.row_lower_ = {-(1 - 0.5 * tol), -coeff * (1 - 0.125 * tol), 1,
                         -kInf};
        lp.row_upper_ = {kInf, kInf, kInf, 1};
        lp.a_matrix_.value_ = {-1, -coeff, 1, coeff, 1, 1};
      }
      const std::string name =
          variant == 0 ? "issue-3389" : "issue-3389-binding-row";
      for (const char* simplex : {"highs", "beers-lp"}) {
        for (const char* presolve : {"off", "on"}) {
          Highs highs;
          highs.setOptionValue("output_flag", false);
          highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
          highs.setOptionValue("mip_feasibility_tolerance", tol);
          highs.setOptionValue("presolve", std::string(presolve));
          passLp(highs, lp);
          highs.run();
          const double obj = highs.getInfo().objective_function_value;
          std::printf("%s %s presolve %s: %s, objective %.12g\n", name.c_str(),
                      simplex, presolve,
                      highs.modelStatusToString(highs.getModelStatus()).c_str(),
                      obj);
          beers_test::check(
              highs.getModelStatus() == HighsModelStatus::kOptimal &&
                  (std::fabs(obj - 1) < 1e-8 ||
                   std::fabs(obj - (2 - 0.5 * tol)) < 1e-8),
              name + " with " + simplex + ", presolve " + presolve);
          highs.resetGlobalScheduler(true);
        }
      }
    }
  }

  // #3248: after postsolve of a maximisation LP the row duals kept the
  // minimisation sign. A redundant row forces postsolve; the duals of the
  // original rows must not change.
  {
    HighsLp lp;
    lp.model_name_ = "blending";
    lp.num_col_ = 2;
    lp.num_row_ = 2;
    lp.col_cost_ = {8, 10};
    lp.col_lower_ = {0, 0};
    lp.col_upper_ = {kInf, kInf};
    lp.row_lower_ = {-kInf, -kInf};
    lp.row_upper_ = {120, 210};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 2, 4};
    lp.a_matrix_.index_ = {0, 1, 0, 1};
    lp.a_matrix_.value_ = {0.3, 0.7, 0.5, 0.5};
    lp.sense_ = ObjSense::kMaximize;
    Highs h;
    h.setOptionValue("output_flag", false);
    passLp(h, lp);
    h.setOptionValue("solver", "ipm");
    h.setOptionValue("run_crossover", "off");
    h.run();
    const double objective = h.getObjectiveValue();
    const HighsSolution solution = h.getSolution();
    std::vector<HighsInt> index = {0, 1};
    std::vector<double> value = {1, 1};
    h.addRow(-kInf, 1000, 2, index.data(), value.data());
    h.clearSolver();
    h.run();
    bool ok = h.getModelStatus() == HighsModelStatus::kOptimal &&
              beers_test::near(objective, h.getObjectiveValue(), 1e-6);
    for (HighsInt i = 0; i < lp.num_col_; i++) {
      std::printf("max-lp-dual-postsolve col %d dual %g -> %g\n", int(i),
                  solution.col_dual[i], h.getSolution().col_dual[i]);
      ok = ok && beers_test::near(solution.col_dual[i],
                                  h.getSolution().col_dual[i], 1e-6);
    }
    for (HighsInt i = 0; i < lp.num_row_; i++) {
      std::printf("max-lp-dual-postsolve row %d dual %g -> %g\n", int(i),
                  solution.row_dual[i], h.getSolution().row_dual[i]);
      ok = ok && beers_test::near(solution.row_dual[i],
                                  h.getSolution().row_dual[i], 1e-6);
    }
    beers_test::check(ok, "max-lp-dual-postsolve keeps the duals");
    h.resetGlobalScheduler(true);
  }

  // #3313: postsolve of a removed duplicate row divided the dual by the row
  // scale and could put the row at the wrong bound; with IPM and crossover
  // and then without, all four bound and sign variants must solve.
  {
    HighsLp lp;
    lp.num_col_ = 3;
    lp.num_row_ = 2;
    lp.col_cost_ = {2, -1, 1};
    lp.col_lower_ = {0, 0, 0};
    lp.col_upper_ = {kInf, 2, kInf};
    lp.a_matrix_.start_ = {0, 2, 4, 6};
    lp.a_matrix_.index_ = {0, 1, 0, 1, 0, 1};
    lp.row_lower_ = {-kInf, -4};
    lp.row_upper_ = {0, 0};
    for (int bound_flip = 0; bound_flip < 2; bound_flip++) {
      lp.a_matrix_.value_ = {1, -4, -1, 4, 3, -12};
      for (int lhs_flip = 0; lhs_flip < 2; lhs_flip++) {
        for (const char* crossover : {"on", "off"}) {
          Highs h;
          h.setOptionValue("output_flag", false);
          h.setOptionValue("solver", "ipm");
          h.setOptionValue("run_crossover", std::string(crossover));
          passLp(h, lp);
          const HighsStatus run_status = h.run();
          std::printf("test-duplicate-row flip %d %d crossover %s: %s\n",
                      bound_flip, lhs_flip, crossover,
                      h.modelStatusToString(h.getModelStatus()).c_str());
          beers_test::check(
              run_status == HighsStatus::kOk &&
                  h.getModelStatus() == HighsModelStatus::kOptimal,
              "test-duplicate-row variant " + std::to_string(bound_flip) +
                  std::to_string(lhs_flip) + " crossover " + crossover);
          h.resetGlobalScheduler(true);
        }
        lp.a_matrix_.value_ = {-1, 4, 1, -4, -3, 12};
      }
      lp.row_lower_ = {0, 0};
      lp.row_upper_ = {kInf, 4};
    }
  }

  return beers_test::failures ? 1 : 0;
}
