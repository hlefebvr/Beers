// -----------------------------------------------------------------------------
/// @file
/// @brief  The restart rules of a pair model with integer columns
///         (restart_policy.md, issues #87 and #271) and the candidate
///         one-opt on incumbents the test hands the tree at set moments, so
///         they do not wait for a seed's tree to find one.
///
///         beers-test-injected-incumbent <instance> <solution file>[,<solution file>]
///             <when> <seed> <node limit> <optimum> [--require-optimal]
///             [--preset <name>] [-o <option>=<value>]... <pattern>...
///
///         The solve is the solver's own (-r mip-lp, one thread, the -V
///         lines), with the settings of --preset (beers/app/presets.cpp) in
///         front of the -o ones, as the binary applies them.  Each solution
///         file is one the solver wrote (solution_file: every column of the
///         KKT model).  The test offers their points through the MIP
///         user-solution callback, which certifies each like any user point:
///          - when = unchanged: the point at the top of the first tree round
///            after a rebuild came back unchanged (the stall flag; the log
///            line ends "(unchanged)");
///          - when = tree: the point at the top of the first tree round;
///          - when = setup: the first point at the query after setup,
///            before the root, and the second at the top of the first tree
///            round.
///         A seed then changes only what the tree holds at those moments,
///         not whether a better incumbent arrives.  Each offer logs
///         "[test] point <k> offered".
///
///         Each <pattern> must match a line of the log (std::regex_search),
///         in the given order; a pattern written !<pattern> must match no
///         line.  The run must not claim Infeasible, no incumbent may beat
///         <optimum>, and an Optimal claim must match it; with
///         --require-optimal the run must end Optimal.
///
///         The callback is installed on the solver's KKT model (see the
///         comment at the cast in main).  Under -r mip-lp with integer
///         leader columns the driver installs no heuristic hook, so the MIP
///         core consults the callback at every query.
// -----------------------------------------------------------------------------

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/file_handling.hpp>

#include "Highs.h"
#include "TestUtil.hpp"
#include "presets.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <regex>
#include <sstream>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

namespace {
using beers::core::StatusCode;
using beers_test::check;

// Far above the solve's seconds: the node limit ends the run.
constexpr double kTimeLimit = 600.0;

// The column values of a solution file in the solver's output format: the
// lines after "# Columns N" are "<name> <value>".
std::vector<double> readColumns(const std::string& path) {
  std::ifstream in(path);
  std::string line;
  std::vector<double> x;
  while (std::getline(in, line))
    if (line.rfind("# Columns ", 0) == 0) break;
  const long n = line.empty() ? 0 : std::atol(line.c_str() + 10);
  for (long j = 0; j < n && std::getline(in, line); ++j) {
    std::istringstream ls(line);
    std::string name;
    double v;
    if (!(ls >> name >> v)) break;
    x.push_back(v);
  }
  return x;
}

struct Offer {
  // The points, offered in this order.
  std::vector<std::vector<double>> points;
  // The log line the tree round waits for (empty: none).
  std::string wait_for;
  bool seen = false;
  // The first point at the query after setup, before the root.
  bool at_setup = false;
  size_t offers = 0;
};

void callback(int type, const std::string& message,
              const HighsCallbackOutput* out, HighsCallbackInput* in,
              void* data) {
  Offer& offer = *static_cast<Offer*>(data);
  if (type == kCallbackLogging) {
    if (!offer.wait_for.empty() &&
        message.find(offer.wait_for) != std::string::npos)
      offer.seen = true;
    return;
  }
  if (type != kCallbackMipUserSolution ||
      offer.offers == offer.points.size())
    return;
  const bool setup = offer.at_setup && offer.offers == 0;
  if (setup ? out->external_solution_query_origin !=
                  kExternalMipSolutionQueryOriginAfterSetup
            : (out->external_solution_query_origin !=
                   kExternalMipSolutionQueryOriginBeforeDive ||
               (!offer.wait_for.empty() && !offer.seen)))
    return;
  in->user_has_solution = true;
  in->user_solution = offer.points[offer.offers++];
  std::printf("[test] point %zu offered %s, incumbent %.10g\n", offer.offers,
              setup ? "after setup" : "at the top of a tree round",
              out->mip_primal_bound);
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 8) {
    std::fprintf(stderr,
                 "usage: %s <instance> <solution file>[,<solution file>] "
                 "<unchanged|tree|setup> "
                 "<seed> <node limit> <optimum> [--require-optimal] "
                 "[--preset <name>] [-o <option>=<value>]... <pattern>...\n",
                 argv[0]);
    return 2;
  }
  const std::string instance = argv[1];
  Offer offer;
  {
    std::istringstream files(argv[2]);
    std::string file;
    while (std::getline(files, file, ','))
      offer.points.push_back(readColumns(file));
  }
  const std::string when = argv[3];
  if (when == "unchanged")
    offer.wait_for = "(unchanged)";
  offer.at_setup = when == "setup";
  check(when == "unchanged" || when == "tree" || when == "setup",
        "<when> is unchanged, tree or setup");
  check(offer.points.size() == (offer.at_setup ? 2u : 1u),
        "two solution files with when = setup, one otherwise");
  const int seed = std::atoi(argv[4]);
  const std::string node_limit = argv[5];
  const double optimum = std::strtod(argv[6], nullptr);
  std::vector<std::pair<std::string, std::string>> options_kv;
  std::vector<std::string> patterns;
  std::vector<std::string> forbidden;
  std::vector<std::pair<std::string, std::string>> preset_kv;
  bool require_optimal = false;
  for (int a = 7; a < argc; ++a) {
    if (std::strcmp(argv[a], "--preset") == 0 && a + 1 < argc) {
      const beers::app::Preset* preset = beers::app::find_preset(argv[++a]);
      check(preset != nullptr, std::string("a preset named ") + argv[a]);
      if (preset)
        for (const auto& setting : preset->options)
          preset_kv.emplace_back(setting.name, setting.value);
      continue;
    }
    if (std::strcmp(argv[a], "--require-optimal") == 0) {
      require_optimal = true;
      continue;
    }
    if (std::strcmp(argv[a], "-o") == 0 && a + 1 < argc) {
      const std::string kv = argv[++a];
      const size_t eq = kv.find('=');
      options_kv.emplace_back(kv.substr(0, eq),
                              eq == std::string::npos ? "" : kv.substr(eq + 1));
      continue;
    }
    if (argv[a][0] == '!')
      forbidden.emplace_back(argv[a] + 1);
    else
      patterns.emplace_back(argv[a]);
  }
  if (beers_test::failures) return 1;

  setenv("BEERS_ALLOW_MIP_LP", "1", 1);
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::MIP_LP);
  beers::core::Solver solver(problem);
  // The reformulation hands its KKT model out read-only, and neither it
  // nor the solver offers a way to install a user callback, so the test
  // takes the object as writable for two calls, before solve(): setCallback
  // stores the function and its data pointer (in the callback record and
  // in the log options, whose console output it leaves as it is), and
  // startCallback sets two activity flags.  Nothing else of the object is
  // written.  The driver installs no user callback of its own on this
  // model (under -r mip-lp with integer leader columns it builds no
  // heuristic hook either), so nothing it does reads or overwrites these
  // fields, and no model data, option or solver state that the build or
  // the solve depends on changes.  The callback only reads the log lines
  // and offers the points, which the MIP core certifies like any user
  // point.
  Highs& model = const_cast<Highs&>(problem.kkt_model());
  check(model.setCallback(callback, &offer) == HighsStatus::kOk,
        "the callback is installed");
  check(model.startCallback(kCallbackLogging) == HighsStatus::kOk &&
            model.startCallback(kCallbackMipUserSolution) == HighsStatus::kOk,
        "the callback is started");

  // The solve, its stdout (the -V lines) captured in a file.
  char path[] = "/tmp/beers-injected-incumbent-XXXXXX";
  const int fd = mkstemp(path);
  check(fd >= 0, "a temporary file for the solve's output");
  if (fd < 0) return 1;
  std::fflush(stdout);
  const int saved = dup(1);
  dup2(fd, 1);
  setenv("BEERS_VERBOSE", "1", 1);
  beers::core::Options options;
  options.time_limit(kTimeLimit);
  options.threads(1);
  options.random_seed(seed);
  options.add_highs_option("mip_max_nodes", node_limit);
  for (const auto& kv : preset_kv)
    options.add_highs_option(kv.first, kv.second);
  for (const auto& kv : options_kv)
    options.add_highs_option(kv.first, kv.second);
  solver.solve(options);
  unsetenv("BEERS_VERBOSE");
  std::fflush(stdout);
  dup2(saved, 1);
  close(saved);
  close(fd);

  std::ifstream in(path);
  std::stringstream buf;
  buf << in.rdbuf();
  std::remove(path);
  const std::string out = buf.str();

  for (const auto& point : offer.points)
    check((HighsInt)point.size() == model.getNumCol(),
          "the solution file holds every column of the KKT model (" +
              std::to_string(point.size()) + " of " +
              std::to_string(model.getNumCol()) + ")");
  check(offer.offers == offer.points.size(),
        "every point was offered (" + std::to_string(offer.offers) + " of " +
            std::to_string(offer.points.size()) + ")");

  // The patterns, in order, each on a line after the previous one's.
  std::istringstream lines(out);
  std::string line;
  size_t next = 0;
  while (next < patterns.size() && std::getline(lines, line)) {
    if (!std::regex_search(line, std::regex(patterns[next]))) continue;
    std::printf("      %s\n", line.c_str());
    ++next;
  }
  for (size_t k = next; k < patterns.size(); ++k)
    check(false, "a line after the previous pattern's matches " + patterns[k]);
  for (const std::string& f : forbidden) {
    std::istringstream all(out);
    bool found = false;
    while (!found && std::getline(all, line))
      found = std::regex_search(line, std::regex(f));
    check(!found, "no line matches " + f);
  }

  check(solver.status() != StatusCode::INFEASIBLE, "no Infeasible claim");
  if (require_optimal)
    check(solver.status() == StatusCode::OPTIMAL, "the run ends Optimal");
  const double tol = 1e-6 * std::max(1.0, std::fabs(optimum));
  check(solver.incumbent() >= optimum - tol,
        "incumbent " + std::to_string(solver.incumbent()) +
            " does not beat the optimum " + std::to_string(optimum));
  if (solver.status() == StatusCode::OPTIMAL)
    check(std::fabs(solver.incumbent() - optimum) <= tol,
          "the Optimal incumbent " + std::to_string(solver.incumbent()) +
              " is the optimum " + std::to_string(optimum));
  if (beers_test::failures) std::fprintf(stderr, "%s\n", out.c_str());
  return beers_test::failures == 0 ? 0 : 1;
}
