// -----------------------------------------------------------------------------
/// @file
/// @brief  The asynchronous tree ends when a spawned worker task never
///         starts (issue #151).
///
///         beers-test-async-tree-unstarted-worker <instance> <lp-lp|mip-lp>
///                                                <optimum>
///
///         The main thread runs worker 0 itself and joins the other worker
///         tasks only after the loop.  HiGHS's scheduler hands a spawned
///         task to an idle thread only if the push finds that thread on the
///         sleeper stack, so under load a worker task can stay queued for
///         the whole tree.  The loop used to end only once all k workers had
///         reported idle, and such a run polled until its time limit with
///         the tree long finished.
///
///         The test forces that state deterministically: the only other
///         scheduler thread is kept busy by a task of its own for the whole
///         solve, so worker 1's task cannot start before the final join.
///         The solve must still end Optimal at the reference optimum, with
///         the asynchronous tree having run (its -V line, workers=2).
///
///         The instance must reach the asynchronous tree at -j 2 under the
///         given relaxation (mip-lp needs BEERS_ALLOW_MIP_LP=1).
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
#include <sstream>
#include <string>
#include <thread>
#include <unistd.h>

namespace {
using beers_test::check;
using beers::core::StatusCode;

constexpr int kThreads = 2;
// Far above the solve's seconds (also under ThreadSanitizer): a run that
// waits on the unstarted worker ends here, as a time limit.
constexpr double kTimeLimit = 300.0;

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
  if (argc != 4 || (std::string(argv[2]) != "lp-lp" &&
                    std::string(argv[2]) != "mip-lp")) {
    std::fprintf(stderr, "usage: %s <instance> <lp-lp|mip-lp> <optimum>\n",
                 argv[0]);
    return 2;
  }
  const std::string instance = argv[1];
  const auto relaxation = std::string(argv[2]) == "mip-lp"
                              ? beers::core::RelaxationMode::MIP_LP
                              : beers::core::RelaxationMode::LP_LP;
  const double optimum = std::strtod(argv[3], nullptr);

  attachScheduler();
  check(highs::parallel::attached_num_threads() == kThreads,
        "scheduler attached with " + std::to_string(kThreads) + " threads");

  // Occupy the other scheduler thread with a task that holds it until the
  // solve has returned.  The spawn itself can miss the wake-up the test is
  // about (the thread may not be on the sleeper stack yet, e.g. right after
  // the scheduler started); a further push publishes the queued task again,
  // and the stealer takes the oldest one, the blocker.  The extra no-op
  // tasks run at the final taskWait.
  std::atomic<bool> started{false}, release{false};
  highs::parallel::TaskGroup tg;
  tg.spawn([&]() {
    started.store(true, std::memory_order_release);
    while (!release.load(std::memory_order_acquire))
      std::this_thread::sleep_for(std::chrono::milliseconds(1));
  });
  const auto deadline =
      std::chrono::steady_clock::now() + std::chrono::seconds(30);
  while (!started.load(std::memory_order_acquire) &&
         std::chrono::steady_clock::now() < deadline) {
    std::this_thread::sleep_for(std::chrono::milliseconds(50));
    if (!started.load(std::memory_order_acquire)) tg.spawn([]() {});
  }
  // Whatever happens below, let the blocker go before the task group is
  // destroyed: its destructor waits for the task.
  struct Release {
    std::atomic<bool>& flag;
    ~Release() { flag.store(true, std::memory_order_release); }
  } releaseAtExit{release};
  check(started.load(), "the other scheduler thread runs the blocking task");
  if (!started.load()) {
    release.store(true);
    tg.taskWait();
    return 1;
  }

  // The solve, its stdout (the -V lines) captured in a file.
  char path[] = "/tmp/beers-async-unstarted-XXXXXX";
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
      relaxation);
  beers::core::Solver solver(problem);
  beers::core::Options options;
  options.time_limit(kTimeLimit);
  options.threads(kThreads);
  // The pair tree is under test: without this a mip-lp instance with a
  // declared-binary leader and bounded duals gets the exact
  // strong-duality formulation.  (Under lp-lp the structural exact mode
  // stays as the solver sets it.)
  if (relaxation == beers::core::RelaxationMode::MIP_LP)
    {
      options.add_highs_option("bilevel_sd_exact_row", "off");
      // ... nor its heuristics: their early incumbents end the tree before
      // the second worker starts
      for (const auto& kv : beers_test::kMipLpTreeHeuristicsOff)
        options.add_highs_option(kv[0], kv[1]);
    }
  const auto t0 = std::chrono::steady_clock::now();
  solver.solve(options);
  const double secs = std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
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

  check(out.find("[async-tree] workers=2 ") != std::string::npos,
        "the solve ran the asynchronous tree with two workers");
  // Worker 1 never entered the loop, so nothing was ever stolen.  Without
  // this the test would still pass if the task were delivered after all.
  const std::size_t line = out.find("[async-tree] workers=2 ");
  check(line != std::string::npos &&
            out.compare(line, 32, "[async-tree] workers=2 steals=0 ") == 0,
        "worker 1 never took a node (steals=0)");
  check(solver.status() == StatusCode::OPTIMAL,
        "status " + beers::core::Solver::exit_msg(solver.status()) +
            " after " + std::to_string(secs) + " s (limit " +
            std::to_string(kTimeLimit) + " s)");
  check(std::fabs(solver.incumbent() - optimum) <=
            1e-6 * std::max(1.0, std::fabs(optimum)),
        "incumbent " + std::to_string(solver.incumbent()) + " = optimum " +
            std::to_string(optimum));
  if (beers_test::failures) std::fprintf(stderr, "%s\n", out.c_str());
  return beers_test::failures == 0 ? 0 : 1;
}
