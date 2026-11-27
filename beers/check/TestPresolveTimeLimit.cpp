// Two presolve loops stop at the time limit (issue #131).  HPresolve reads
// the clock in checkLimits only once per 1024 reductions, so a loop whose
// iterations are long but reduce nothing ran on past the limit.  Each loop
// now asks HPresolve::checkLoopTimeLimit, which at the limit writes the
// dev-level line "Presolve stopped at the time limit in <loop>".
//
// Part "columns": the column loops that call colPresolve (singletonCol).
// 100000 binaries in pair cliques x_{2k} + x_{2k+1} <= 1 plus one knapsack
// row over all of them with a capacity of 5 % of its weight.  Presolve turns
// the pair rows into fixings and bounds until the columns are singletons of
// the knapsack row, and every singleton column then costs a scan of that row
// (dualFixing, detectDominatedCol), which is quadratic in the number of
// binaries.
//
// Part "enumeration": enumerateSolutions.  240000 binaries in groups of 8
// with at most 4 of each group at 1, plus one knapsack row over all of them
// with weights 1000 to 1096 and a capacity of 5000.  The enumeration of a
// group visits 163 leaves; at the 70 leaves with four binaries at 1 the
// knapsack is tight, and the propagation fixes every other binary to 0 and
// the backtrack frees them again, which costs a walk over all of them.
//
// What each assertion guards:
// - the log has the stop line of the loop under test: the stop came from
//   that loop's check.  Without the check the line never appears (another
//   stop may fire later instead).
// - the log has no stop line of the other loop and no "Time limit reached in
//   probing": the limit did not run out in another presolve step first.
// - the wall time stays within limit + max_overrun: the loop checks the
//   clock.  Without the check the solve ends far past the bound.
// - the status is kTimeLimit and the log has "Presolve: Time limit reached":
//   the solve ended in presolve, with the presolve time-limit status.
// - the simplex iteration count is 0.
//
// Sizes, measured on an i7-11700K (motherbase, 2026-11-27, with other jobs
// on the machine, so coarse), against a build whose check of the loop under
// test is disabled:
// - columns: unchecked, presolve takes 75 s (it then stops in the
//   enumeration); with the check 3.1 s for a 3 s limit.  Presolve reaches
//   the column loops within 0.2 s.  The bound is 8 s, so the unchecked run
//   is over 9x the bound (and past the 60 s ctest timeout); peak memory
//   0.13 GB.
// - enumeration: unchecked, presolve takes 10.8 s, 9.8 s of it in the
//   enumeration; with the check 2.05 s for a 2 s limit.  The enumeration
//   starts after 0.6 s, so a machine three times as slow still reaches it.
//   The bound is 5 s; without the check the stop line is missing on any
//   machine.  Peak memory 0.22 GB.
//
// An argument "columns" or "enumeration" runs only that part (one ctest
// each).  The test uses the public Highs API only, so it can run against
// another build's library.
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"

namespace {
const char* const kStopLine = "Presolve stopped at the time limit in ";
const char* const kEnumerationLoop = "enumeration presolve";
const std::vector<std::string> kColumnLoops = {
    "the initial column sweep", "the singleton column loop",
    "the changed column loop"};

// Groups of g binaries with at most groupRhs at 1 each, plus one knapsack
// row over all binaries (weights wlo + (j * 104729) % 97, the given
// capacity).  Row wise: the group rows first, then the knapsack.
HighsLp groupKnapsackModel(HighsInt n, HighsInt g, double groupRhs,
                           double wlo, double capacity) {
  const HighsInt numGroups = n / g;
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = numGroups + 1;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_.resize(n);
  for (HighsInt j = 0; j < n; ++j)
    lp.col_cost_[j] = double((int64_t{j} * 7919) % 1000 + 1);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 1.0);
  lp.row_lower_.assign(numGroups + 1, -kHighsInf);
  lp.row_upper_.assign(numGroups, groupRhs);
  lp.row_upper_.push_back(capacity);
  lp.integrality_.assign(n, HighsVarType::kInteger);
  auto& a = lp.a_matrix_;  // its start_ is {0} already
  a.format_ = MatrixFormat::kRowwise;
  a.num_col_ = n;
  a.num_row_ = numGroups + 1;
  for (HighsInt k = 0; k < numGroups; ++k) {
    for (HighsInt j = k * g; j < (k + 1) * g; ++j) {
      a.index_.push_back(j);
      a.value_.push_back(1.0);
    }
    a.start_.push_back((HighsInt)a.index_.size());
  }
  for (HighsInt j = 0; j < n; ++j) {
    a.index_.push_back(j);
    a.value_.push_back(wlo + double((int64_t{j} * 104729) % 97));
  }
  a.start_.push_back((HighsInt)a.index_.size());
  return lp;
}

// The pair-clique model of part "columns": weights 1 to 97, capacity 5 % of
// their sum.
HighsLp pairKnapsackModel(HighsInt n) {
  double weight = 0.0;
  for (HighsInt j = 0; j < n; ++j)
    weight += 1.0 + double((int64_t{j} * 104729) % 97);
  return groupKnapsackModel(n, 2, 1.0, 1.0, 0.05 * weight);
}

bool hasStopLine(const std::string& log, const std::string& loop) {
  return log.find(kStopLine + loop) != std::string::npos;
}

void solvePart(const char* part, const HighsLp& lp, double time_limit,
               double max_overrun, bool columns) {
  using beers_test::check;
  Highs highs;
  // The log goes to the callback only, to look for the stop lines; the stop
  // lines are dev-level.
  highs.setOptionValue("output_flag", true);
  highs.setOptionValue("log_to_console", false);
  highs.setOptionValue("log_dev_level", HighsInt{1});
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
  check(highs.passModel(lp) == HighsStatus::kOk, "the model loads");
  std::printf("%s: solving %d binaries with a %.0f s limit\n", part,
              int(lp.num_col_), time_limit);
  const auto t0 = std::chrono::steady_clock::now();
  highs.run();
  const double wall =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
          .count();
  const HighsInt iterations = highs.getInfo().simplex_iteration_count;
  std::printf("%s: wall %.2f s for a %.0f s limit, status %s, %d simplex "
              "iterations\n",
              part, wall, time_limit,
              highs.modelStatusToString(highs.getModelStatus()).c_str(),
              int(iterations));
  bool columnStop = false;
  for (const std::string& loop : kColumnLoops)
    columnStop = columnStop || hasStopLine(log, loop);
  const bool enumerationStop = hasStopLine(log, kEnumerationLoop);
  if (columns) {
    check(columnStop, "a column loop stops at the time limit");
    check(!enumerationStop, "the enumeration does not stop first");
  } else {
    check(enumerationStop, "the enumeration stops at the time limit");
    check(!columnStop, "no column loop stops first");
  }
  check(log.find("Time limit reached in probing") == std::string::npos,
        "probing does not stop first");
  check(wall <= time_limit + max_overrun,
        "the solve ends within the overrun bound");
  check(highs.getModelStatus() == HighsModelStatus::kTimeLimit,
        "the solve stops at the time limit");
  check(log.find("Presolve: Time limit reached") != std::string::npos,
        "the time limit is reached in presolve");
  check(iterations == 0, "no simplex iteration");
  if (beers_test::failures) {
    // The stop lines and the presolve summary, not the whole dev log.
    std::printf("log lines of interest:\n");
    size_t pos = 0;
    while (pos < log.size()) {
      size_t end = log.find('\n', pos);
      if (end == std::string::npos) end = log.size();
      const std::string line = log.substr(pos, end - pos);
      if (line.find("Presolve") != std::string::npos ||
          line.find("Time limit") != std::string::npos)
        std::printf("  %s\n", line.c_str());
      pos = end + 1;
    }
  }
}
}  // namespace

int main(int argc, char** argv) {
  // Unbuffered, so a run killed at the ctest timeout still shows its lines.
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  const std::string part = argc > 1 ? argv[1] : "";
  if (part != "enumeration")
    solvePart("columns", pairKnapsackModel(100000), 3.0, 5.0, true);
  if (part != "columns")
    solvePart("enumeration", groupKnapsackModel(240000, 8, 4.0, 1000.0, 5000.0),
              2.0, 3.0, false);
  return beers_test::failures ? 1 : 0;
}
