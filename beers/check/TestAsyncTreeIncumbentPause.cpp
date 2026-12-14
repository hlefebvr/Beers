// -----------------------------------------------------------------------------
/// @file
/// @brief  The incumbent check and the incumbent trigger of a pair model
///         with integer columns at a pause of the asynchronous tree (issues
///         #192, #271, #299).
///
///         beers-test-async-tree-incumbent-pause <check|trigger> <instance>
///                                               <seed> <node limit>
///                                               <optimum>
///
///         An incumbent that closes a quarter of the tree-start gap restarts
///         the tree (the incumbent trigger, bilevel_mixed_pair_restarts).
///         After a rebuild has come back unchanged (the stall flag) it is
///         checked first: when its cutoff resolves under a tenth of the open
///         pairs, the tree is kept, and the check logs `[pair-restart]
///         incumbent check at node N at a pause: ...; no restart`.  In the
///         asynchronous tree both are decided at the pause that syncs the
///         incumbent, and a trigger there ends the tree in a restart (`-V`:
///         `[async-tree] workers=... restart`); a trigger in the tree's
///         single-worker pre-phase restarts before the tree fans out.
///
///         The solve runs at four threads, the asynchronous tree with four
///         workers, while the three other scheduler threads are held by
///         tasks of this test for the whole solve.  Worker tasks 1-3 then
///         stay queued, and worker 0 (the main thread) processes every
///         node: the restarts, the rebuild that comes back unchanged and
///         the incumbents follow the node order, not the threads' timing,
///         and each incumbent worker 0 finds asks for the pause that
///         decides on it.  The same solve with the workers running fans the
///         tree out, and whether an incumbent reaches a pause or the
///         pre-phase first then depends on which worker finds which
///         incumbent when.
///
///         Both modes require the asynchronous tree with four workers and
///         no node taken by workers 1-3.  `check` requires a rebuild that
///         came back unchanged and after it a check at a pause that keeps
///         the tree; `trigger` requires an incumbent trigger whose tree
///         ends in a restart, that is, a trigger at a pause.  An Optimal
///         claim must match the optimum, and no incumbent may beat it.
// -----------------------------------------------------------------------------

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/file_handling.hpp>

#include "Highs.h"
#include "TestUtil.hpp"
#include "parallel/HighsParallel.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <regex>
#include <sstream>
#include <string>
#include <thread>
#include <unistd.h>

namespace {
using beers::core::StatusCode;
using beers_test::check;

constexpr int kThreads = 4;
constexpr int kHeld = kThreads - 1;
// Far above the solve's seconds: the node limit ends the run.
constexpr double kTimeLimit = 600.0;

// min x + y  s.t.  x + y >= 1: attaches the scheduler with kThreads threads.
void attachScheduler() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1.0, 1.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {10.0, 10.0};
  lp.row_lower_ = {1.0};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1.0, 1.0};
  Highs h;
  h.resetGlobalScheduler(true);
  h.setOptionValue("output_flag", false);
  h.setOptionValue("threads", kThreads);
  h.passModel(lp);
  h.run();
}
}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc == 6 ? argv[1] : "";
  if (mode != "check" && mode != "trigger") {
    std::fprintf(stderr,
                 "usage: %s <check|trigger> <instance> <seed> <node limit> "
                 "<optimum>\n",
                 argv[0]);
    return 2;
  }
  const std::string instance = argv[2];
  const int seed = std::atoi(argv[3]);
  const std::string node_limit = argv[4];
  const double optimum = std::strtod(argv[5], nullptr);

  attachScheduler();
  check(highs::parallel::attached_num_threads() == kThreads,
        "scheduler attached with " + std::to_string(kThreads) + " threads");

  // Hold the other scheduler threads with one task each until the solve has
  // returned.  A spawn can miss the wake-up of a thread that is not on the
  // sleeper stack yet; a further push publishes the queued tasks again, and
  // the stealers take the oldest ones, the holders.  The extra no-op tasks
  // run at the final taskWait.
  std::atomic<int> held{0};
  std::atomic<bool> release{false};
  highs::parallel::TaskGroup tg;
  for (int i = 0; i < kHeld; ++i)
    tg.spawn([&]() {
      held.fetch_add(1, std::memory_order_acq_rel);
      while (!release.load(std::memory_order_acquire))
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    });
  const auto deadline =
      std::chrono::steady_clock::now() + std::chrono::seconds(30);
  while (held.load(std::memory_order_acquire) < kHeld &&
         std::chrono::steady_clock::now() < deadline) {
    std::this_thread::sleep_for(std::chrono::milliseconds(50));
    if (held.load(std::memory_order_acquire) < kHeld) tg.spawn([]() {});
  }
  // Whatever happens below, let the holders go before the task group is
  // destroyed: its destructor waits for them.
  struct Release {
    std::atomic<bool>& flag;
    ~Release() { flag.store(true, std::memory_order_release); }
  } releaseAtExit{release};
  check(held.load() == kHeld, "the other scheduler threads run the holding "
                              "tasks");
  if (held.load() != kHeld) {
    release.store(true);
    tg.taskWait();
    return 1;
  }

  // The solve, its stdout (the -V lines) captured in a file.
  char path[] = "/tmp/beers-async-incumbent-pause-XXXXXX";
  const int fd = mkstemp(path);
  check(fd >= 0, "a temporary file for the solve's output");
  if (fd < 0) {
    release.store(true);
    tg.taskWait();
    return 1;
  }
  std::fflush(stdout);
  const int saved = dup(1);
  dup2(fd, 1);
  setenv("BEERS_VERBOSE", "1", 1);
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::MIP_LP);
  beers::core::Solver solver(problem);
  beers::core::Options options;
  options.time_limit(kTimeLimit);
  options.threads(kThreads);
  options.random_seed(seed);
  options.add_highs_option("mip_max_nodes", node_limit);
  // The pair tree is under test: without this the instance gets the exact
  // strong-duality formulation (declared-binary leader, bounded duals).
  options.add_highs_option("bilevel_sd_exact_row", "off");
  // ... and without the mip-lp heuristics, whose early incumbents change
  // the tree the seed was chosen for
  for (const auto& kv : beers_test::kMipLpTreeHeuristicsOff)
    options.add_highs_option(kv[0], kv[1]);
  solver.solve(options);
  unsetenv("BEERS_VERBOSE");
  std::fflush(stdout);
  dup2(saved, 1);
  close(saved);
  close(fd);

  release.store(true, std::memory_order_release);
  tg.taskWait();

  std::ifstream in(path);
  std::stringstream buf;
  buf << in.rdbuf();
  std::remove(path);
  const std::string out = buf.str();

  // Every asynchronous tree of the run (one per restart) ran four workers,
  // and workers 1-3 never took a node.
  const std::regex tree_re("^\\[async-tree\\] workers=([0-9]+) steals=([0-9]+) ");
  int trees = 0, other_trees = 0;
  std::istringstream lines(out);
  std::string line;
  while (std::getline(lines, line)) {
    std::smatch m;
    if (!std::regex_search(line, m, tree_re)) continue;
    ++trees;
    if (m[1] != std::to_string(kThreads) || m[2] != "0") ++other_trees;
  }
  check(trees > 0, "the solve ran the asynchronous tree");
  check(other_trees == 0,
        "every asynchronous tree ran " + std::to_string(kThreads) +
            " workers, and no node was stolen (" +
            std::to_string(other_trees) + " of " + std::to_string(trees) +
            " trees otherwise)");

  if (mode == "check") {
    // A rebuild that came back unchanged, then a check at a pause that keeps
    // the tree.
    const std::size_t stalled = out.find(" (unchanged)\n");
    check(stalled != std::string::npos, "a rebuild came back unchanged");
    const std::regex check_re(
        "\\[pair-restart\\] incumbent check at node [0-9]+ at a pause: "
        "[^\\n]*; no restart\\n");
    std::smatch m;
    const std::string after =
        stalled == std::string::npos ? std::string() : out.substr(stalled);
    const bool checked = std::regex_search(after, m, check_re);
    check(checked, "an incumbent check at a pause kept the tree after it");
    if (checked) std::printf("      %s", m.str().c_str());
  } else {
    // An incumbent trigger whose tree ends in a restart: the next tree
    // event after the trigger line is the [async-tree] report of a
    // restart.  A trigger in the pre-phase is followed by the restart
    // itself, before the tree has fanned out and without such a report.
    const std::string trigger = "[pair-restart] incumbent trigger at node ";
    const std::string report = "[async-tree] workers=";
    bool at_pause = false;
    for (std::size_t at = out.find(trigger);
         at != std::string::npos && !at_pause;
         at = out.find(trigger, at + 1)) {
      const std::size_t eol = out.find('\n', at);
      const std::size_t rep = out.find(report, at);
      const std::size_t restart = out.find("Restarting search", at);
      if (rep == std::string::npos || rep > restart) continue;
      const std::size_t rep_eol = out.find('\n', rep);
      const std::string rep_line = out.substr(rep, rep_eol - rep);
      if (rep_line.size() < 8 ||
          rep_line.compare(rep_line.size() - 8, 8, " restart") != 0)
        continue;
      at_pause = true;
      std::printf("      %s\n      %s\n", out.substr(at, eol - at).c_str(),
                  rep_line.c_str());
    }
    check(at_pause, "an incumbent trigger at a pause restarted the tree");
  }

  check(solver.status() != StatusCode::INFEASIBLE, "no Infeasible claim");
  check(solver.incumbent() >= optimum - 1e-6 * std::max(1.0, std::fabs(optimum)),
        "incumbent " + std::to_string(solver.incumbent()) +
            " does not beat the optimum " + std::to_string(optimum));
  if (solver.status() == StatusCode::OPTIMAL)
    check(std::fabs(solver.incumbent() - optimum) <=
              1e-6 * std::max(1.0, std::fabs(optimum)),
          "the Optimal incumbent " + std::to_string(solver.incumbent()) +
              " is the optimum " + std::to_string(optimum));
  if (beers_test::failures) std::fprintf(stderr, "%s\n", out.c_str());
  return beers_test::failures == 0 ? 0 : 1;
}
