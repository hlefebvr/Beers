// Tiny coefficients on big domains in the LP aggregator (upstream HiGHS
// #3507, with the termIsZero rule of #3223).
//
// HighsLpAggregator dropped aggregated column coefficients at or below
// small_matrix_value without accounting for their contribution
// |coefficient| * bound to the aggregated row, so cuts built from the
// aggregation could be invalid.  On issue-3478.lp (tolls.lp of upstream
// issue 3478, optimum -6254.734457) the solver returned "Optimal" with
// -6016.354106 under both simplex solvers.  A term is now dropped only when
// it is negligible over the column's global domain.
#include <cmath>
#include <string>

#include "Highs.h"
#include "TestUtil.hpp"

int main() {
  const double optimum = -6254.734457;
  for (const char* simplex : {"highs", "beers-lp"}) {
    for (HighsInt seed : {0, 1, 2}) {
      Highs highs;
      highs.setOptionValue("output_flag", false);
      if (highs.readModel(BEERS_ISSUE3478_LP) != HighsStatus::kOk) {
        beers_test::check(false, "read issue-3478.lp");
        return 1;
      }
      highs.setOptionValue("random_seed", seed);
      highs.setOptionValue("mip_rel_gap", 0.0);
      highs.setOptionValue("bilevel_simplex_solver", std::string(simplex));
      highs.run();
      const double obj = highs.getInfo().objective_function_value;
      std::printf("issue-3478 %s seed %d: %s, objective %.6f\n", simplex,
                  int(seed),
                  highs.modelStatusToString(highs.getModelStatus()).c_str(),
                  obj);
      beers_test::check(
          highs.getModelStatus() == HighsModelStatus::kOptimal &&
              std::fabs(obj - optimum) <= 1e-6 * std::fabs(optimum),
          std::string("issue-3478 reaches the optimum with ") + simplex +
              " seed " + std::to_string(seed));
      highs.resetGlobalScheduler(true);
    }
  }
  return beers_test::failures ? 1 : 0;
}
