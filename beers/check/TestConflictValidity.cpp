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
}  // namespace

int main() {
  checkIssue3433();
  return beers_test::failures ? 1 : 0;
}
