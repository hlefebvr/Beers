// -----------------------------------------------------------------------------
/// @file
/// @brief  A HiGHS search limit (mip_max_nodes, mip_max_improving_sols) ends
///         a solve as a limit with its bounds, through the Solver API and the
///         command line (issue #136: both used to report "Numerical
///         trouble", exit 4, incumbent inf and bound -inf).  A stop on
///         objective_target is reported as "Objective target reached", exit
///         9, with its bounds (issue #156: the same numerical trouble).
///
///         beers-test-search-limits <beers binary> <instance> <optimum>
///                                  <target> [mip-lp]
///
///         Under -r lp-lp the instance must stay unsolved after kNodeCap
///         nodes and after its first improving solution; its optimum is a
///         minimum, and the solve must stop on an incumbent no worse than
///         <target> before it proves the optimum.  With mip-lp only the
///         objective-target cases run, under -r mip-lp.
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
std::string g_target;
bool g_mip_lp = false;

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

// The status a stop on `option` must report, and its exit code.
bool isTarget(const std::string& option) { return option == "objective_target"; }
StatusCode expectedStatus(const std::string& option) {
  return isTarget(option) ? StatusCode::OBJECTIVE_TARGET
                          : StatusCode::SOLUTION_LIMIT;
}
std::string expectedMessage(const std::string& option) {
  return isTarget(option) ? "Objective target reached"
                          : "Solution limit reached";
}
int expectedExit(const std::string& option) { return isTarget(option) ? 9 : 8; }

// A target stop: the incumbent is no worse than the target (a minimum).
void expectTarget(const std::string& what, const std::string& option,
                  double incumbent) {
  if (!isTarget(option)) return;
  const double target = std::strtod(g_target.c_str(), nullptr);
  check(incumbent <= target + 1e-6 * (1.0 + std::fabs(target)),
        what + ": incumbent " + std::to_string(incumbent) +
            " no worse than the target " + g_target);
}

void apiCase(const std::string& option, const std::string& value) {
  const std::string what = std::string("API, ") +
                           (g_mip_lp ? "mip-lp, " : "") + option + "=" + value;
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(g_instance),
      beers::util::FileHandling::get_aux_filename(g_instance),
      g_mip_lp ? beers::core::RelaxationMode::MIP_LP
               : beers::core::RelaxationMode::LP_LP);
  beers::core::Solver solver(problem);
  beers::core::Options options;
  options.time_limit(120);
  options.threads(1);
  options.add_highs_option(option, value);
  // the target must be reached before the root proves the optimum
  if (g_mip_lp)
    for (const auto& kv : beers_test::kMipLpTreeHeuristicsOff)
      options.add_highs_option(kv[0], kv[1]);
  solver.solve(options);
  check(solver.status() == expectedStatus(option),
        what + ": status " + beers::core::Solver::exit_msg(solver.status()));
  check(beers::core::Solver::exit_msg(solver.status()) ==
            expectedMessage(option),
        what + ": message matches the solving report");
  expectBracket(what, solver.incumbent(), solver.best_bound());
  expectTarget(what, option, solver.incumbent());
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

// -o pairs of kMipLpTreeHeuristicsOff under mip-lp, empty otherwise.
std::string heuristics_off_args() {
  std::string args;
  if (g_mip_lp)
    for (const auto& kv : beers_test::kMipLpTreeHeuristicsOff)
      args += std::string(" -o ") + kv[0] + "=" + kv[1];
  return args;
}

void cliCase(const std::string& option, const std::string& value) {
  const std::string what = std::string("CLI, ") +
                           (g_mip_lp ? "mip-lp, " : "") + option + "=" + value;
  const std::string out = beers_test::run_capture(
      std::string(g_mip_lp ? "BEERS_ALLOW_MIP_LP=1 " : "") + "\"" + g_beers +
      "\" -i \"" + g_instance + "\" -r " + (g_mip_lp ? "mip-lp" : "lp-lp") +
      " -j 1 -t 120 -o " + option + "=" + value + heuristics_off_args() +
      " 2>&1; echo \"EXIT=$?\"");
  const size_t at = out.rfind("EXIT=");
  const int code = at == std::string::npos ? -1 : std::atoi(out.c_str() + at + 5);
  check(code == expectedExit(option),
        what + ": exit code " + std::to_string(code));
  check(beers_test::report_says(out, "Status", expectedMessage(option)),
        what + ": the report's status");
  expectBracket(what, reportValue(out, "Primal bound"),
                reportValue(out, "Dual bound"));
  expectTarget(what, option, reportValue(out, "Primal bound"));
  if (beers_test::failures) std::fprintf(stderr, "%s\n", out.c_str());
}
}  // namespace

int main(int argc, char** argv) {
  if (argc != 5 && !(argc == 6 && std::string(argv[5]) == "mip-lp")) {
    std::fprintf(stderr,
                 "usage: %s <beers> <instance> <optimum> <target> [mip-lp]\n",
                 argv[0]);
    return 2;
  }
  g_beers = argv[1];
  g_instance = argv[2];
  g_optimum = std::strtod(argv[3], nullptr);
  g_target = argv[4];
  g_mip_lp = argc == 6;
  if (g_mip_lp) setenv("BEERS_ALLOW_MIP_LP", "1", 1);
  if (!g_mip_lp) {
    apiCase("mip_max_nodes", std::to_string(kNodeCap));
    apiCase("mip_max_improving_sols", "1");
    cliCase("mip_max_nodes", std::to_string(kNodeCap));
    cliCase("mip_max_improving_sols", "1");
  }
  apiCase("objective_target", g_target);
  cliCase("objective_target", g_target);
  return beers_test::failures == 0 ? 0 : 1;
}
