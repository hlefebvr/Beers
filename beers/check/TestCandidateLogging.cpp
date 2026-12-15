// A rejected built-in heuristic candidate is routine; an external user's
// rejected point still needs a warning. The certification verdict is equal.
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

#include "TestUtil.hpp"
#include "Highs.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

static void capture(HighsLogType, const char* message, void* data) {
  *static_cast<std::string*>(data) += message;
}

int main() {
  HighsLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 0;
  lp.col_cost_ = {1.0};
  lp.col_lower_ = {0.0};
  lp.col_upper_ = {1.0};
  lp.integrality_ = {HighsVarType::kContinuous};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 0};
  HighsOptions options;
  options.bilevel_user_solution_dual_repair = false;
  options.log_to_console = false;
  std::string log;
  options.log_options.user_log_callback = &capture;
  options.log_options.user_log_callback_data = &log;
  HighsCallback callback(nullptr);
  HighsSolution initial;
  HighsMipSolver solver(callback, options, lp, initial);
  solver.mipdata_.reset(new HighsMipSolverData(solver));
  solver.mipdata_->postSolveStack.initializeIndexMaps(0, 1);
  const std::vector<double> invalid{-1.0};
  auto attempt = [&](int source, bool verbose) {
    if (verbose) setenv("BEERS_VERBOSE", "1", 1);
    else unsetenv("BEERS_VERBOSE");
    callback.data_in.user_solution_source = source;
    solver.mipdata_->user_solutions_.user_solution_cert_.valid = false;
    log.clear();
    beers_test::check(!solver.mipdata_->certifyUserSolution(invalid),
                      "infeasible candidate is always rejected");
  };
  for (int source : {kSolutionSourceBilevelCompletion,
                     kSolutionSourceBilevelPolish,
                     kSolutionSourceBilevelPadm,
                     kSolutionSourceBilevelVertex}) {
    attempt(source, false);
    beers_test::check(log.empty(), "internal heuristic rejection is quiet by default");
  }
  attempt(kSolutionSourceBilevelPadm, true);
  beers_test::check(log.find("Heuristic candidate with objective") != std::string::npos,
                    "verbose internal rejection is attributed to a heuristic");
  attempt(kSolutionSourceBilevelUser, false);
  beers_test::check(log.find("User-supplied solution with objective") != std::string::npos,
                    "external user rejection remains visible");
  attempt(kSolutionSourceNone, false);
  beers_test::check(log.find("User-supplied solution with objective") != std::string::npos,
                    "unattributed external callback remains visible");
  return beers_test::failures ? 1 : 0;
}
