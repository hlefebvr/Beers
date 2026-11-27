// Two presolve loops stop at the time limit (issue #131).  HPresolve reads
// the clock in checkLimits only once per 1024 reductions, so a loop whose
// iterations are long but reduce nothing ran on past the limit.  Each loop
// now asks HPresolve::checkLoopTimeLimit, which at the limit writes the
// dev-level line "Presolve stopped at the time limit in <loop>".
//
// Part "columns": the column loops that call colPresolve (singletonCol).
// Binaries in pair cliques x_{2k} + x_{2k+1} <= 1 plus one knapsack row
// over all of them with a capacity of 5 % of its weight.  Presolve turns the
// pair rows into fixings and bounds until the columns are singletons of the
// knapsack row, and every singleton column then costs a scan of that row
// (dualFixing, detectDominatedCol), which is quadratic in the number of
// binaries.
//
// Part "enumeration": enumerateSolutions.  Binaries x in groups of 8 with
// 1 <= sum <= 4, one binary w_k per group with 5 w_k + sum_group x <= 5, and
// one knapsack row over all x with weights 1000 to 1096 and a capacity of
// 5000.  The enumeration of a group visits up to 163 leaves; at the 70
// leaves with four x at 1 the knapsack is tight, so the propagation fixes
// every other x to 0 and the backtrack frees them again, a walk over all of
// them.  Every leaf has an x at 1, so w_k is 0 in all of them and the row
// tightens it: each row succeeds, so the enumeration does not give up after
// a few rows and works through its 400 candidate rows.  The parallel rows
// and columns rule is off, so the enumeration starts at once.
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
// Sizes.  A Debug build recomputes a row's activity from scratch on every
// bound change (HighsDomain), so a step of either loop costs the row's
// length more there: a single enumeration leaf over the knapsack of a
// Release-sized model takes more than a minute.  The models are therefore
// smaller in a Debug build (NDEBUG not defined), with the same limits and
// bounds.  Measured on an i7-11700K (motherbase, 2026-11-27, with other jobs
// on the machine, so coarse); "unchecked" is this test's wall time against
// a library whose check of the loop is disabled, or main's library (without
// the check the next step after the loop stops the solve: for the
// enumeration that is after one call, which works through its 400 rows):
//
// | part, build | binaries | loop reached | with the check | unchecked |
// |---|---|---|---|---|
// | columns, Release | 100000 | 0.15 s | 3.1 s for 3 s | over 60 s |
// | columns, Debug | 25000 | 0.45 s | 3.1-3.3 s for 3 s | 46 s |
// | enumeration, Release | 32000 | 0.1 s | 2.0 s for 2 s | 19 s |
// | enumeration, Debug | 2000 | 0.05 s | 2.0 s for 2 s | 24 s |
//
// So the loop is reached within a fifth of the limit, and the unchecked
// run is more than five times the bound (columns 8 s, enumeration 3 s) in
// both builds.  The models take a few MB.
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
const char* const kEnumerationLoop = "the enumeration loop";
const std::vector<std::string> kColumnLoops = {
    "the initial column sweep", "the singleton column loop",
    "the changed column loop"};

// Groups of g binaries x with groupLower <= sum <= groupUpper, plus one
// knapsack row over all x (weights wlo + (j * 104729) % 97, the given
// capacity).  With witnesses, also one binary w_k per group (after the x)
// in a row (groupUpper + 1) w_k + sum_group x <= groupUpper + 1.  Row wise:
// the group rows, the witness rows, then the knapsack.
HighsLp groupKnapsackModel(HighsInt n, HighsInt g, double groupLower,
                           double groupUpper, double wlo, double capacity,
                           bool witnesses) {
  const HighsInt numGroups = n / g;
  const HighsInt numW = witnesses ? numGroups : 0;
  HighsLp lp;
  lp.num_col_ = n + numW;
  lp.num_row_ = numGroups + numW + 1;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_.resize(n + numW);
  for (HighsInt j = 0; j < n; ++j)
    lp.col_cost_[j] = double((int64_t{j} * 7919) % 1000 + 1);
  for (HighsInt k = 0; k < numW; ++k)
    lp.col_cost_[n + k] = double((int64_t{k} * 31) % 100 + 1);
  lp.col_lower_.assign(n + numW, 0.0);
  lp.col_upper_.assign(n + numW, 1.0);
  lp.row_lower_.assign(numGroups, groupLower);
  lp.row_upper_.assign(numGroups, groupUpper);
  lp.row_lower_.resize(lp.num_row_, -kHighsInf);
  lp.row_upper_.resize(numGroups + numW, groupUpper + 1.0);
  lp.row_upper_.push_back(capacity);
  lp.integrality_.assign(n + numW, HighsVarType::kInteger);
  auto& a = lp.a_matrix_;  // its start_ is {0} already
  a.format_ = MatrixFormat::kRowwise;
  a.num_col_ = lp.num_col_;
  a.num_row_ = lp.num_row_;
  for (HighsInt pass = 0; pass < (witnesses ? 2 : 1); ++pass)
    for (HighsInt k = 0; k < numGroups; ++k) {
      for (HighsInt j = k * g; j < (k + 1) * g; ++j) {
        a.index_.push_back(j);
        a.value_.push_back(1.0);
      }
      if (pass == 1) {
        a.index_.push_back(n + k);
        a.value_.push_back(groupUpper + 1.0);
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

// The model of part "columns": pair cliques, weights 1 to 97, capacity 5 %
// of their sum.
HighsLp pairKnapsackModel(HighsInt n) {
  double weight = 0.0;
  for (HighsInt j = 0; j < n; ++j)
    weight += 1.0 + double((int64_t{j} * 104729) % 97);
  return groupKnapsackModel(n, 2, -kHighsInf, 1.0, 1.0, 0.05 * weight,
                            false);
}

// The model of part "enumeration".
HighsLp enumerationModel(HighsInt n) {
  return groupKnapsackModel(n, 8, 1.0, 4.0, 1000.0, 5000.0, true);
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
  if (!columns) {
    const HighsInt ruleOff = HighsInt{1} << kPresolveRuleParallelRowsAndCols;
    check(highs.setOptionValue("presolve_rule_off", ruleOff) ==
              HighsStatus::kOk,
          "the parallel rows and columns rule is off");
  }
  check(highs.passModel(lp) == HighsStatus::kOk, "the model loads");
  std::printf("%s: solving %d columns with a %.0f s limit\n", part,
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
#ifdef NDEBUG
  const HighsInt columnsSize = 100000;
  const HighsInt enumerationSize = 32000;
#else
  // A Debug build pays a row's length per bound change (see the header)
  const HighsInt columnsSize = 25000;
  const HighsInt enumerationSize = 2000;
#endif
  if (part != "enumeration")
    solvePart("columns", pairKnapsackModel(columnsSize), 3.0, 5.0, true);
  if (part != "columns")
    solvePart("enumeration", enumerationModel(enumerationSize), 2.0, 1.0,
              false);
  return beers_test::failures ? 1 : 0;
}
