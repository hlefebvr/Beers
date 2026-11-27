// -----------------------------------------------------------------------------
/// @file
/// @brief  A HiGHS search limit (mip_max_nodes, mip_max_improving_sols) ends
///         a solve as a limit with its bounds, through the Solver API and the
///         command line (issue #136: both used to report "Numerical
///         trouble", exit 4, incumbent inf and bound -inf).
///
///         beers-test-search-limits <beers binary> <instance> <optimum>
///
///         Under -r lp-lp the instance must stay unsolved after kNodeCap
///         nodes and after its first improving solution; its optimum is a
///         minimum.
// -----------------------------------------------------------------------------

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/file_handling.hpp>

#include "TestUtil.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace {
using beers_test::check;
using beers::core::StatusCode;

// Far below the tree of the instance the test is registered with
// (general20-20-10-20-20-4 under -r lp-lp).
constexpr int kNodeCap = 20;

std::string g_beers, g_instance;
double g_optimum = 0;

// A limit run: incumbent and bound finite, on the right sides of the
// optimum (a minimum).
void expectBracket(const std::string& what, double incumbent, double bound) {
  const double tol = 1e-6 * (1.0 + std::fabs(g_optimum));
  check(std::isfinite(incumbent) && std::isfinite(bound) &&
            bound <= g_optimum + tol && g_optimum - tol <= incumbent,
        what + ": dual bound " + std::to_string(bound) + " <= optimum " +
            std::to_string(g_optimum) + " <= incumbent " +
            std::to_string(incumbent));
}

void apiCase(const std::string& option, const std::string& value) {
  const std::string what = "API, " + option + "=" + value;
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(g_instance),
      beers::util::FileHandling::get_aux_filename(g_instance),
      beers::core::RelaxationMode::LP_LP);
  beers::core::Solver solver(problem);
  beers::core::Options options;
  options.time_limit(120);
  options.threads(1);
  options.add_highs_option(option, value);
  solver.solve(options);
  check(solver.status() == StatusCode::SOLUTION_LIMIT,
        what + ": status " + beers::core::Solver::exit_msg(solver.status()));
  check(beers::core::Solver::exit_msg(solver.status()) ==
            "Solution limit reached",
        what + ": message matches the solving report");
  expectBracket(what, solver.incumbent(), solver.best_bound());
  if (option == "mip_max_nodes")
    check(solver.nodes_explored() >= kNodeCap,
          what + ": " + std::to_string(solver.nodes_explored()) +
              " nodes, at least the cap");
}

// The number in a row of the last solving report (NaN without it).
double reportValue(const std::string& out, const std::string& label) {
  const size_t at = out.rfind("Solving report");
  if (at == std::string::npos) return NAN;
  const size_t row = out.find("\n  " + label + " ", at);
  if (row == std::string::npos) return NAN;
  return std::strtod(out.c_str() + row + 3 + label.size(), nullptr);
}

void cliCase(const std::string& option, const std::string& value) {
  const std::string what = "CLI, " + option + "=" + value;
  const std::string out = beers_test::run_capture(
      "\"" + g_beers + "\" -i \"" + g_instance + "\" -r lp-lp -j 1 -t 120 -o " +
      option + "=" + value + " 2>&1; echo \"EXIT=$?\"");
  const size_t at = out.rfind("EXIT=");
  const int code = at == std::string::npos ? -1 : std::atoi(out.c_str() + at + 5);
  check(code == 8, what + ": exit code " + std::to_string(code));
  check(beers_test::report_says(out, "Status", "Solution limit reached"),
        what + ": the report's status");
  expectBracket(what, reportValue(out, "Primal bound"),
                reportValue(out, "Dual bound"));
  if (beers_test::failures) std::fprintf(stderr, "%s\n", out.c_str());
}
}  // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::fprintf(stderr, "usage: %s <beers> <instance> <optimum>\n", argv[0]);
    return 2;
  }
  g_beers = argv[1];
  g_instance = argv[2];
  g_optimum = std::strtod(argv[3], nullptr);
  apiCase("mip_max_nodes", std::to_string(kNodeCap));
  apiCase("mip_max_improving_sols", "1");
  cliCase("mip_max_nodes", std::to_string(kNodeCap));
  cliCase("mip_max_improving_sols", "1");
  return beers_test::failures == 0 ? 0 : 1;
}
