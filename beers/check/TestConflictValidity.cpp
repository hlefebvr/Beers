// Validity of learned conflicts (upstream HiGHS #3443, #3275, #3439).
//
// Part 1 (#3443): conflict analysis keeps one frontier entry per stack
// position.  When two resolved reasons relax the same bound change to
// different bounds, the initial frontier insert kept whichever came first,
// possibly the weaker one; the stored conflict is then not implied and
// prunes optimal solutions.  On issue-3433.mps (optimum 19) this returned
// "Optimal" with a worse objective for the seeds below, for both simplex
// solvers; every seed must now reach 19.
//
// Part 2 (#3275): an objective explanation was built from the finite part
// of the minimum activity when two or more contributions were infinite
// (the assert that rules it out compiles away in release builds).  The
// issue-3273 model (maximum 12) returned 11 without presolve.
//
// Part 3 (#3439): synchronising a conflict pool whose last conflict is
// empty indexed the entry vector one past its end.  Release builds do not
// fault on it, so this part guards the behaviour, not the fault.
#include <string>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsConflictPool.h"

namespace {
const double kTol = 1e-6;

void checkIssue3433() {
  const struct {
    const char* simplex;
    HighsInt seed;
  } cells[] = {{"highs", 15}, {"highs", 19},    {"highs", 21},
               {"beers-lp", 23}, {"beers-lp", 24}, {"beers-lp", 35}};
  Highs highs;
  highs.setOptionValue("output_flag", false);
  if (highs.readModel(BEERS_ISSUE3433_MPS) != HighsStatus::kOk) {
    beers_test::check(false, "read issue-3433.mps");
    return;
  }
  for (const auto& cell : cells) {
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("random_seed", cell.seed);
    highs.setOptionValue("parallel", kHighsOffString);
    highs.setOptionValue("mip_rel_gap", 0.0);
    highs.setOptionValue("bilevel_simplex_solver", std::string(cell.simplex));
    highs.clearSolver();
    highs.run();
    const double obj = highs.getInfo().objective_function_value;
    std::printf("issue-3433 %s seed %d: %s, objective %g\n", cell.simplex,
                int(cell.seed),
                highs.modelStatusToString(highs.getModelStatus()).c_str(),
                obj);
    beers_test::check(highs.getModelStatus() == HighsModelStatus::kOptimal &&
                          beers_test::near(obj, 19.0, kTol),
                      std::string("issue-3433 reaches 19 with ") +
                          cell.simplex + " seed " + std::to_string(cell.seed));
  }
  highs.resetGlobalScheduler(true);
}

// max x0 + x1  s.t.  -x0 + x2 >= 0,  -x1 + 1000 x3 >= 0,  x1 + x3 <= 12,
// x0, x1 >= 0,  x2 <= 1 (free below),  x3 in {0, 1}.  Maximum 12.
void checkIssue3273() {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 3;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {1, 1, 0, 0};
  lp.col_lower_ = {0, 0, -kHighsInf, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, 1, 1};
  lp.row_lower_ = {0, 0, -kHighsInf};
  lp.row_upper_ = {kHighsInf, kHighsInf, 12};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 3, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 2};
  lp.a_matrix_.value_ = {-1, -1, 1, 1, 1000, 1};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kInteger};
  for (const char* presolve : {"off", "on"}) {
    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("presolve", std::string(presolve));
    if (highs.passModel(lp) != HighsStatus::kOk) {
      beers_test::check(false, "pass the issue-3273 model");
      return;
    }
    highs.run();
    const double obj = highs.getInfo().objective_function_value;
    std::printf("issue-3273 presolve %s: %s, objective %g\n", presolve,
                highs.modelStatusToString(highs.getModelStatus()).c_str(),
                obj);
    beers_test::check(highs.getModelStatus() == HighsModelStatus::kOptimal &&
                          beers_test::near(obj, 12.0, kTol),
                      std::string("issue-3273 reaches 12 with presolve ") +
                          presolve);
    highs.resetGlobalScheduler(true);
  }
}

void checkEmptyConflictSync() {
  HighsConflictPool workerPool(10, 100);
  HighsConflictPool globalPool(10, 100);
  HighsDomainChange domchg{1.0, 0, HighsBoundType::kLower};
  workerPool.addConflictFromOtherPool(&domchg, 1);
  workerPool.addConflictFromOtherPool(nullptr, 0);
  beers_test::check(workerPool.getNumConflicts() == 2,
                    "the worker pool holds a conflict and an empty conflict");
  workerPool.syncConflictPool(globalPool);
  const auto& ranges = globalPool.getConflictRanges();
  beers_test::check(workerPool.getNumConflicts() == 0 &&
                        globalPool.getNumConflicts() == 2 &&
                        ranges.size() >= 2 &&
                        ranges[0].second - ranges[0].first == 1 &&
                        ranges[1].second - ranges[1].first == 0,
                    "both conflicts, the empty one last, reach the global pool");
}
}  // namespace

int main() {
  checkIssue3433();
  checkIssue3273();
  checkEmptyConflictSync();
  return beers_test::failures ? 1 : 0;
}
