// Symmetry detection's initial partition refinement stops at the time limit
// (issue #127).  HighsMipSolverData::startSymmetryDetection runs
// HighsSymmetryDetection::initializeDetection on the calling thread at the
// root, before the first LP.  The refinement splits the cells of the model's
// graph until the partition is equitable.  This chain of overlapping
// set-packing triples (x_j + x_{j+1} + x_{j+2} <= 1) has identical rows and a
// cost that repeats every 10 columns, so the refinement can tell rows and
// columns apart only by their distance from the chain's two ends: it creates
// a few cells per pass over large cells, which costs time quadratic in the
// chain's length.  At the end every vertex is in a cell of its own, so the
// detection finds no symmetry at all.
//
// What each assertion guards:
// - the log has "Symmetry detection stopped at the time limit": the stop
//   came from the refinement's check.  Without the check the line never
//   appears.
// - the wall time stays within limit + 5 s: the refinement checks the clock.
//   Without the check the solve runs the whole refinement and ends far past
//   the bound (or at the ctest timeout).
// - the status is kTimeLimit.
// - the log has no "Presolve: Time limit reached": the limit did not run out
//   in presolve, before the root (a slow or Debug build).
// - the simplex iteration count is 0: the stop came before the first LP.
//
// The search that follows the refinement (HighsSymmetryDetection::run, a
// task) asks the same stop.  It is tested directly, on a 60 x 60 grid of
// binaries with a row per grid row and per grid column: the search finds 60
// generators, and its refinement and leaves do more than the 2^20 units of
// work between two questions (a stop that never fires is asked 5 times), so
// a stop that turns true after the initial refinement is asked and ends the
// search with no symmetries.  The work count is deterministic, so this part
// does not depend on the machine.  Controls: no stop, and a stop that never
// turns true, which must give the same generators.
//
// Sizes, measured on the reference machine, an i7-11700K (2026-11-27, with
// other jobs on it, so coarse): with 160000 binaries the unchecked refinement
// takes 337 s (222 s in a lighter-loaded run of a build of this test whose
// chain lacked one triple), and everything before it 1.0 to 1.5 s (presolve
// 0.5 to 0.7 s); the solve peaks at 0.43 GB.  With a 5 s limit the bound is
// 10 s: the unchecked refinement is more than 20x the bound, so the test
// fails on a machine four times as fast too, and the phases before it take
// under a third of the limit, so a machine three times as slow still
// reaches the refinement.  A cost period of 1000 instead of 10 makes the
// refinement more than 100x cheaper (1.4 s at 120000 binaries), which is why
// the period is short.  Two options pin the time before the root down as in
// the clique partition tests: enumeration presolve is off and the clique
// queries stay serial.
//
// An argument "search" or "solve" runs only that part.  "solve" uses the
// public Highs API only, so it can run against another build's library (a
// control without the check); "search" builds HighsSymmetryDetection from
// this build's header and cannot.
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"
#include "parallel/HighsParallel.h"
#include "presolve/HighsSymmetry.h"

namespace {
HighsLp chainModel(HighsInt n, HighsInt costPeriod) {
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = n - 2;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_.resize(n);
  for (HighsInt j = 0; j < n; ++j)
    lp.col_cost_[j] = double((int64_t{j} * 7919) % costPeriod + 1);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 1.0);
  lp.row_lower_.assign(n - 2, -kHighsInf);
  lp.row_upper_.assign(n - 2, 1.0);
  lp.integrality_.assign(n, HighsVarType::kInteger);
  auto& a = lp.a_matrix_;  // its start_ is {0} already
  a.format_ = MatrixFormat::kRowwise;
  a.num_col_ = n;
  a.num_row_ = n - 2;
  for (HighsInt i = 0; i < n - 2; ++i) {
    for (HighsInt k = 0; k < 3; ++k) {
      a.index_.push_back(i + k);
      a.value_.push_back(1.0);
    }
    a.start_.push_back((HighsInt)a.index_.size());
  }
  return lp;
}
// m x k binaries, at most one per grid row and one per grid column, column
// wise as loadModelAsGraph reads a presolved model.
HighsLp gridModel(HighsInt m, HighsInt k) {
  HighsLp lp;
  lp.num_col_ = m * k;
  lp.num_row_ = m + k;
  lp.col_cost_.assign(m * k, -1.0);
  lp.col_lower_.assign(m * k, 0.0);
  lp.col_upper_.assign(m * k, 1.0);
  lp.row_lower_.assign(m + k, -kHighsInf);
  lp.row_upper_.assign(m + k, 1.0);
  lp.integrality_.assign(m * k, HighsVarType::kInteger);
  auto& a = lp.a_matrix_;  // its start_ is {0} already
  a.format_ = MatrixFormat::kColwise;
  a.num_col_ = m * k;
  a.num_row_ = m + k;
  for (HighsInt i = 0; i < m; ++i)
    for (HighsInt j = 0; j < k; ++j) {
      a.index_.push_back(i);
      a.value_.push_back(1.0);
      a.index_.push_back(m + j);
      a.value_.push_back(1.0);
      a.start_.push_back((HighsInt)a.index_.size());
    }
  return lp;
}

struct SearchResult {
  bool initialized = false;
  bool stopped = false;
  HighsInt asked = 0;
  HighsSymmetries symmetries;
};

// stop: 0 none, 1 never true, 2 true once the initial refinement is done
SearchResult searchGrid(const HighsLp& lp, int stop) {
  SearchResult r;
  HighsSymmetryDetection detection;
  detection.loadModelAsGraph(lp, 1e-9);
  bool armed = false;
  if (stop != 0)
    detection.setStopCheck([&]() {
      ++r.asked;
      return armed;
    });
  r.initialized = detection.initializeDetection();
  armed = stop == 2;
  if (r.initialized) detection.run(r.symmetries);
  r.stopped = detection.wasStopped();
  return r;
}

void checkSearchStop() {
  using beers_test::check;
  const HighsLp lp = gridModel(60, 60);
  const SearchResult none = searchGrid(lp, 0);
  const SearchResult never = searchGrid(lp, 1);
  const SearchResult armed = searchGrid(lp, 2);
  std::printf("grid search: %d generators without a stop, %d with a stop "
              "that never fires (asked %d times), %d with a stop that fires "
              "(asked %d times)\n",
              int(none.symmetries.numGenerators),
              int(never.symmetries.numGenerators), int(never.asked),
              int(armed.symmetries.numGenerators), int(armed.asked));
  check(none.initialized && none.symmetries.numGenerators > 0 &&
            !none.stopped,
        "control: without a stop the search finds generators");
  check(never.initialized && never.asked > 0 && !never.stopped &&
            never.symmetries.numGenerators ==
                none.symmetries.numGenerators &&
            never.symmetries.permutations == none.symmetries.permutations,
        "control: a stop that never fires is asked and changes nothing");
  check(armed.initialized && armed.asked > 0 && armed.stopped,
        "the search asks the stop and stops");
  check(armed.symmetries.numGenerators == 0 &&
            armed.symmetries.numPerms == 0 &&
            armed.symmetries.permutations.empty() &&
            armed.symmetries.orbitopes.empty(),
        "a stopped search returns no symmetries");
}
}  // namespace

int main(int argc, char** argv) {
  using beers_test::check;
  // Unbuffered, so a run killed at the ctest timeout still shows its lines.
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  const std::string part = argc > 1 ? argv[1] : "";
  if (part != "solve") {
    // run() expects to be on a worker of the task scheduler, as in the
    // solver.
    highs::parallel::initialize_scheduler(1);
    checkSearchStop();
    if (part == "search") return beers_test::failures ? 1 : 0;
  }
  const HighsInt n = 160000;
  const double time_limit = 5.0;
  // Generous for a loaded machine, yet far below the unchecked refinement.
  const double max_overrun = 5.0;
  Highs highs;
  // The log goes to the callback only, to look for the stop lines.
  highs.setOptionValue("output_flag", true);
  highs.setOptionValue("log_to_console", false);
  std::string log;
  highs.setCallback(
      [](int callback_type, const std::string& message,
         const HighsCallbackOutput*, HighsCallbackInput*, void* data) {
        if (callback_type == kCallbackLogging)
          *static_cast<std::string*>(data) += message;
      },
      &log);
  check(highs.startCallback(kCallbackLogging) == HighsStatus::kOk,
        "the log callback starts");
  highs.setOptionValue("time_limit", time_limit);
  check(highs.setOptionValue("threads", HighsInt{1}) == HighsStatus::kOk,
        "one thread");
  check(highs.setOptionValue("mip_detect_symmetry", true) == HighsStatus::kOk,
        "symmetry detection is on");
  check(highs.setOptionValue("presolve_rule_off",
                             HighsInt{1} << kPresolveRuleEnumeration) ==
            HighsStatus::kOk,
        "enumeration presolve is off");
  check(highs.setOptionValue("mip_min_cliquetable_entries_for_parallelism",
                             kHighsIInf) == HighsStatus::kOk,
        "the clique queries are serial");
  check(highs.passModel(chainModel(n, 10)) == HighsStatus::kOk,
        "the chain model loads");
  std::printf("solving the %d-binary chain with a %.0f s limit\n", int(n),
              time_limit);
  const auto t0 = std::chrono::steady_clock::now();
  highs.run();
  const double wall =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
          .count();
  const HighsInt iterations = highs.getInfo().simplex_iteration_count;
  std::printf("wall %.2f s for a %.0f s limit, status %s, %d simplex "
              "iterations\n",
              wall, time_limit,
              highs.modelStatusToString(highs.getModelStatus()).c_str(),
              int(iterations));
  check(log.find("Symmetry detection stopped at the time limit") !=
            std::string::npos,
        "the symmetry detection stops at the time limit");
  check(wall <= time_limit + max_overrun,
        "the solve ends within the overrun bound");
  check(highs.getModelStatus() == HighsModelStatus::kTimeLimit,
        "the solve stops at the time limit");
  check(log.find("Presolve: Time limit reached") == std::string::npos,
        "the limit is not used up in presolve");
  check(iterations == 0, "the limit is reached before the first LP");
  if (beers_test::failures) std::printf("solver log:\n%s", log.c_str());
  return beers_test::failures ? 1 : 0;
}
