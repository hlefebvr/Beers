// -----------------------------------------------------------------------------
/// @file
/// @brief  The restart rules of a pair model (restart_policy.md, issues
///         #87 and #271), the guessed-cutoff sub-MIP and the candidate
///         one-opt on incumbents the test hands the tree at set moments, so
///         they do not wait for a seed's tree to find one.
///
///         beers-test-injected-incumbent <instance>
///             <solution file>[,...]|none <moment>[,...]|none <seed>
///             <node limit> <optimum> [--require-optimal]
///             [--require-incumbent] [--lp-lp] [--stop-after <n> <pattern>]
///             [--stop-at-lp-iterations <n>] [--echo]
///             [--preset <name>] [-o <option>=<value>]... <pattern>...
///
///         The solve is the solver's own (-r mip-lp, or -r lp-lp with
///         --lp-lp; one thread; the -V lines), with the settings of --preset
///         (beers/app/presets.cpp) in front of the -o ones, as the binary
///         applies them.  Each solution file is one the solver wrote
///         (solution_file or mip_improving_solution_file: every column of
///         the KKT model).  The test offers their points through the MIP
///         user-solution callback, which certifies each like any user point,
///         in the given order, each at its moment:
///          - setup: at the query after setup, before the root;
///          - tree: at the top of a tree round;
///          - restart: at the top of a tree round after a restart (a
///            "[pair-restart] #<k>" line);
///          - unchanged: at the top of a tree round after a rebuild came
///            back unchanged (the stall flag; the log line ends
///            "(unchanged)");
///          - check: at the top of a tree round after an incumbent check
///            that keeps the tree ("[pair-restart] incumbent check at
///            node"), logged after the previous offer.
///         A seed then changes only what the tree holds at those moments,
///         not whether a better incumbent arrives.  Each offer logs
///         "[test] point <k> offered ..., incumbent <the tree's>".
///
///         --stop-after interrupts the solve (the MIP interrupt callback)
///         once <n> lines of its output match <pattern>, so a run ends right
///         after the event it is for, whatever node it comes at.
///         --stop-at-lp-iterations interrupts it once the MIP's LP
///         iterations reach <n>, and the run must get there.  --echo prints
///         the solve's output (a caller's script reads it); otherwise it is
///         printed when a check fails.
///
///         Each <pattern> must match a line of the output (stdout and
///         stderr, std::regex_search), in the given order; a pattern written
///         !<pattern> must match no line.  The run must not claim
///         Infeasible, no incumbent may beat <optimum>, and an Optimal claim
///         must match it; with --require-optimal the run must end Optimal,
///         with --require-incumbent its incumbent must be <optimum>.
///
///         The callback is installed on the solver's KKT model (see the
///         comment at the cast in main).  The user-solution queries at
///         setup and at the top of a tree round go to the callback also
///         under -r lp-lp, where the driver's heuristic hook takes the
///         root and node queries.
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

// When a point is offered.
enum class When {
  kSetup,      // at the query after setup, before the root
  kTree,       // at the top of a tree round
  kRestart,    // at the top of a tree round after a restart
  kUnchanged,  // at the top of a tree round after an unchanged rebuild
  kCheck,      // at the top of a tree round after an incumbent check that
               // follows the previous offer
};

struct Offer {
  // The points, offered in this order, each at its moment.
  std::vector<std::vector<double>> points;
  std::vector<When> when;
  bool seen_restart = false;
  bool seen_unchanged = false;
  bool seen_check = false;
  size_t offers = 0;
  // --stop-after: the solve is interrupted once this many lines of its
  // captured output match the pattern.
  int stop_count = 0;
  std::regex stop_pattern;
  int capture_fd = -1;
  off_t read_to = 0;
  std::string partial;
  int stop_matches = 0;
  // --stop-at-lp-iterations: the solve is interrupted once its LP
  // iterations reach this count.
  int64_t stop_lp_iterations = 0;
  bool stopped_at_lp_iterations = false;
};

// The lines the solve has written to the capture file since the last call,
// counted against the --stop-after pattern.
bool stopDue(Offer& offer) {
  std::fflush(stdout);
  char buf[1 << 14];
  ssize_t n;
  while ((n = pread(offer.capture_fd, buf, sizeof buf, offer.read_to)) > 0) {
    offer.read_to += n;
    offer.partial.append(buf, size_t(n));
    size_t eol;
    while ((eol = offer.partial.find('\n')) != std::string::npos) {
      if (std::regex_search(offer.partial.substr(0, eol), offer.stop_pattern))
        ++offer.stop_matches;
      offer.partial.erase(0, eol + 1);
    }
  }
  return offer.stop_matches >= offer.stop_count;
}

void callback(int type, const std::string& message,
              const HighsCallbackOutput* out, HighsCallbackInput* in,
              void* data) {
  Offer& offer = *static_cast<Offer*>(data);
  if (type == kCallbackLogging) {
    if (message.find("[pair-restart] #") != std::string::npos)
      offer.seen_restart = true;
    if (message.find("(unchanged)") != std::string::npos)
      offer.seen_unchanged = true;
    if (message.find("[pair-restart] incumbent check at node") !=
        std::string::npos)
      offer.seen_check = true;
    return;
  }
  if (type == kCallbackMipInterrupt) {
    if (offer.stop_count > 0 && stopDue(offer)) in->user_interrupt = true;
    if (offer.stop_lp_iterations > 0 &&
        out->mip_total_lp_iterations >= offer.stop_lp_iterations) {
      offer.stopped_at_lp_iterations = true;
      in->user_interrupt = true;
    }
    return;
  }
  if (type != kCallbackMipUserSolution ||
      offer.offers == offer.points.size())
    return;
  const When when = offer.when[offer.offers];
  const bool due =
      when == When::kSetup
          ? out->external_solution_query_origin ==
                kExternalMipSolutionQueryOriginAfterSetup
          : out->external_solution_query_origin ==
                    kExternalMipSolutionQueryOriginBeforeDive &&
                (when == When::kTree ||
                 (when == When::kRestart && offer.seen_restart) ||
                 (when == When::kUnchanged && offer.seen_unchanged) ||
                 (when == When::kCheck && offer.seen_check));
  if (!due) return;
  in->user_has_solution = true;
  in->user_solution = offer.points[offer.offers++];
  offer.seen_check = false;
  std::printf("[test] point %zu offered %s, incumbent %.10g\n", offer.offers,
              when == When::kSetup ? "after setup" : "at the top of a tree round",
              out->mip_primal_bound);
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 8) {
    std::fprintf(stderr,
                 "usage: %s <instance> <solution file>[,...]|none "
                 "<moment>[,...]|none <seed> <node limit> <optimum> "
                 "[--require-optimal] [--require-incumbent] [--lp-lp] "
                 "[--other-width] "
                 "[--stop-after <n> <pattern>] "
                 "[--stop-at-lp-iterations <n>] [--echo] "
                 "[--preset <name>] [-o <option>=<value>]... <pattern>...\n",
                 argv[0]);
    return 2;
  }
  const std::string instance = argv[1];
  Offer offer;
  if (std::strcmp(argv[2], "none") != 0) {
    std::istringstream files(argv[2]);
    std::string file;
    while (std::getline(files, file, ','))
      offer.points.push_back(readColumns(file));
  }
  if (std::strcmp(argv[3], "none") != 0) {
    std::istringstream moments(argv[3]);
    std::string w;
    while (std::getline(moments, w, ',')) {
      check(w == "setup" || w == "tree" || w == "restart" ||
                w == "unchanged" || w == "check",
            "a moment is setup, tree, restart, unchanged or check (" + w +
                ")");
      offer.when.push_back(w == "setup"       ? When::kSetup
                           : w == "tree"      ? When::kTree
                           : w == "restart"   ? When::kRestart
                           : w == "unchanged" ? When::kUnchanged
                                              : When::kCheck);
    }
  }
  check(offer.when.size() == offer.points.size(),
        "one moment per solution file");
  const int seed = std::atoi(argv[4]);
  const std::string node_limit = argv[5];
  const double optimum = std::strtod(argv[6], nullptr);
  std::vector<std::pair<std::string, std::string>> options_kv;
  std::vector<std::string> patterns;
  std::vector<std::string> forbidden;
  std::vector<std::pair<std::string, std::string>> preset_kv;
  bool require_optimal = false;
  bool lp_lp = false;
  bool require_incumbent = false;
  bool echo = false;
  // The points need not have the width of the KKT model (the solver must
  // decline such a point).
  bool other_width = false;
  for (int a = 7; a < argc; ++a) {
    if (std::strcmp(argv[a], "--preset") == 0 && a + 1 < argc) {
      const beers::app::Preset* preset = beers::app::find_preset(argv[++a]);
      check(preset != nullptr, std::string("a preset named ") + argv[a]);
      if (preset)
        for (const auto& setting : preset->options)
          preset_kv.emplace_back(setting.name, setting.value);
      continue;
    }
    if (std::strcmp(argv[a], "--stop-after") == 0 && a + 2 < argc) {
      offer.stop_count = std::atoi(argv[++a]);
      offer.stop_pattern = std::regex(argv[++a]);
      check(offer.stop_count > 0, "--stop-after takes a positive count");
      continue;
    }
    if (std::strcmp(argv[a], "--stop-at-lp-iterations") == 0 && a + 1 < argc) {
      offer.stop_lp_iterations = std::atoll(argv[++a]);
      check(offer.stop_lp_iterations > 0,
            "--stop-at-lp-iterations takes a positive count");
      continue;
    }
    if (std::strcmp(argv[a], "--require-incumbent") == 0) {
      require_incumbent = true;
      continue;
    }
    if (std::strcmp(argv[a], "--echo") == 0) {
      echo = true;
      continue;
    }
    if (std::strcmp(argv[a], "--other-width") == 0) {
      other_width = true;
      continue;
    }
    if (std::strcmp(argv[a], "--lp-lp") == 0) {
      lp_lp = true;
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
      lp_lp ? beers::core::RelaxationMode::LP_LP
            : beers::core::RelaxationMode::MIP_LP);
  beers::core::Solver solver(problem);
  // The reformulation hands its KKT model out read-only, and neither it
  // nor the solver offers a way to install a user callback, so the test
  // takes the object as writable for two calls, before solve(): setCallback
  // stores the function and its data pointer (in the callback record and
  // in the log options, whose console output it leaves as it is), and
  // startCallback sets activity flags.  Nothing else of the object is
  // written.  The driver installs no user callback of its own on this
  // model, so nothing it does reads or overwrites these fields (its
  // heuristic hook, under -r lp-lp, is a field of its own that
  // setCallback leaves alone), and no model data, option or solver state
  // that the build or the solve depends on changes.  The callback only reads the log lines
  // and offers the points, which the MIP core certifies like any user
  // point.
  Highs& model = const_cast<Highs&>(problem.kkt_model());
  check(model.setCallback(callback, &offer) == HighsStatus::kOk,
        "the callback is installed");
  check(model.startCallback(kCallbackLogging) == HighsStatus::kOk &&
            model.startCallback(kCallbackMipUserSolution) == HighsStatus::kOk &&
            ((offer.stop_count == 0 && offer.stop_lp_iterations == 0) ||
             model.startCallback(kCallbackMipInterrupt) == HighsStatus::kOk),
        "the callback is started");

  // The solve, its stdout (the -V lines) and stderr (the LP route report
  // lines) captured in a file.
  char path[] = "/tmp/beers-injected-incumbent-XXXXXX";
  const int fd = mkstemp(path);
  check(fd >= 0, "a temporary file for the solve's output");
  if (fd < 0) return 1;
  offer.capture_fd = fd;
  std::fflush(stdout);
  std::fflush(stderr);
  const int saved = dup(1);
  const int saved_err = dup(2);
  dup2(fd, 1);
  dup2(fd, 2);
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
  std::fflush(stderr);
  dup2(saved, 1);
  dup2(saved_err, 2);
  close(saved);
  close(saved_err);
  close(fd);

  std::ifstream in(path);
  std::stringstream buf;
  buf << in.rdbuf();
  std::remove(path);
  const std::string out = buf.str();

  for (const auto& point : offer.points)
    check(other_width || (HighsInt)point.size() == model.getNumCol(),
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

  if (offer.stop_lp_iterations > 0)
    check(offer.stopped_at_lp_iterations,
          "the solve reached " + std::to_string(offer.stop_lp_iterations) +
              " LP iterations");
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
  if (require_incumbent)
    check(std::fabs(solver.incumbent() - optimum) <= tol,
          "the incumbent " + std::to_string(solver.incumbent()) +
              " is the optimum " + std::to_string(optimum));
  if (echo)
    std::printf("%s\n", out.c_str());
  else if (beers_test::failures)
    std::fprintf(stderr, "%s\n", out.c_str());
  return beers_test::failures == 0 ? 0 : 1;
}
