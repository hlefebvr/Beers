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
// one knapsack row over every x but the first of each group, with weights
// 1000 to 1096 and a capacity of 5000.  The model is feasible: the first x
// of each group at 1, every other column at 0 (the test checks that point).
// The enumeration of a group visits 162 leaves; at the 35 leaves with four
// knapsack x at 1 the knapsack is tight, so the propagation fixes every
// other knapsack x to 0 and the backtrack frees them again, a walk over 7/8
// of the x.  Every leaf has an x at 1, so w_k is 0 in all of them and the
// row tightens it: each row succeeds, so the enumeration does not give up
// after a few rows and works through its 400 candidate rows.  The parallel
// rows and columns rule is off, so the enumeration starts at once.
//
// The interrupted row's results are dropped.  A finished row fixes only its
// w_k: every x of the group is 0 in some leaf and 1 in another, and every x
// outside the group is free in the leaves with one x at 1.  The depth-first
// search visits the leaves with the group's first x at 0 first, and those
// hold all 35 tight leaves, so the stop almost always falls among them; a
// row stopped there has that x at 0 in every leaf it has seen, so its
// partial results would fix it to 0.  A second solve runs presolve() alone
// with the same limit and asserts the stop line, that some w_k are gone and
// that the presolved model keeps every x column with bounds 0 and 1.  "Some
// w_k are gone" shows that the finished rows' fixings reach the presolved
// model.  That needs the model's one empty column: after a stop,
// finaliseProbing still calls checkLimits after each column, which reads
// the clock whenever the reduction count is a multiple of 1024, so with no
// reduction before the enumeration it ends at the first column and applies
// nothing.  Presolve removes the empty column before the enumeration, so
// the count is 1 and stays below 1024 while the fixings are applied.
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
// bounds; the Debug enumeration model is small enough that a few rows
// finish within the limit, which the dropped-row check needs.  Measured on
// an i7-11700K (motherbase, 2026-11-27, with other jobs on the machine, so
// coarse); "unchecked" is the wall time of the run() solve against a
// library whose check of the loop is disabled, or main's library (without
// the check the next step after the loop stops the solve: for the
// enumeration that is after one call, which works through all its rows);
// "(n rows)" is the number of enumeration rows finished at the stop:
//
// | part, build | binaries | loop reached | with the check | unchecked |
// |---|---|---|---|---|
// | columns, Release | 100000 | 0.15 s | 3.1 s for 3 s | over 60 s |
// | columns, Debug | 25000 | 0.45 s | 3.1-3.3 s for 3 s | 46 s |
// | enumeration, Release | 32000 | 0.05 s | 2.0 s for 2 s (8-11 rows) | 66 s |
// | enumeration, Debug | 640 | 0.03 s | 2.0 s for 2 s (4 rows) | 27 s |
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

// The model of part "enumeration": the first x of each group is not in the
// knapsack (its last row), and one empty column follows the w_k (see the
// header).
const HighsInt kEnumerationGroup = 8;
HighsLp enumerationModel(HighsInt n) {
  HighsLp lp =
      groupKnapsackModel(n, kEnumerationGroup, 1.0, 4.0, 1000.0, 5000.0, true);
  auto& a = lp.a_matrix_;
  const HighsInt knapsack = a.start_[lp.num_row_ - 1];
  HighsInt end = knapsack;
  for (HighsInt p = knapsack; p < a.start_[lp.num_row_]; ++p) {
    if (a.index_[p] % kEnumerationGroup == 0) continue;
    a.index_[end] = a.index_[p];
    a.value_[end++] = a.value_[p];
  }
  a.index_.resize(end);
  a.value_.resize(end);
  a.start_[lp.num_row_] = end;
  lp.num_col_++;
  a.num_col_++;
  lp.col_cost_.push_back(0.0);
  lp.col_lower_.push_back(0.0);
  lp.col_upper_.push_back(1.0);
  lp.integrality_.push_back(HighsVarType::kInteger);
  return lp;
}

// Is the point within the column bounds and the row bounds of the row-wise
// lp?
bool isFeasiblePoint(const HighsLp& lp, const std::vector<double>& point) {
  for (HighsInt j = 0; j < lp.num_col_; ++j)
    if (point[j] < lp.col_lower_[j] || point[j] > lp.col_upper_[j])
      return false;
  const auto& a = lp.a_matrix_;
  for (HighsInt i = 0; i < lp.num_row_; ++i) {
    double activity = 0.0;
    for (HighsInt p = a.start_[i]; p < a.start_[i + 1]; ++p)
      activity += a.value_[p] * point[a.index_[p]];
    if (activity < lp.row_lower_[i] || activity > lp.row_upper_[i])
      return false;
  }
  return true;
}

bool hasStopLine(const std::string& log, const std::string& loop) {
  return log.find(kStopLine + loop) != std::string::npos;
}

// Log to `log` only (the stop lines are dev-level), one thread, the time
// limit, and for the enumeration the parallel rows and columns rule off.
void configure(Highs& highs, std::string& log, double time_limit,
               bool columns) {
  using beers_test::check;
  highs.setOptionValue("output_flag", true);
  highs.setOptionValue("log_to_console", false);
  highs.setOptionValue("log_dev_level", HighsInt{1});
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
}

// The stop lines and the presolve summary, not the whole dev log.
void printLinesOfInterest(const std::string& log) {
  std::printf("log lines of interest:\n");
  size_t pos = 0;
  while (pos < log.size()) {
    size_t end = log.find('\n', pos);
    if (end == std::string::npos) end = log.size();
    const std::string line = log.substr(pos, end - pos);
    if (line.find("Presolve") != std::string::npos ||
        line.find("Time limit") != std::string::npos ||
        line.find("Enumeration") != std::string::npos)
      std::printf("  %s\n", line.c_str());
    pos = end + 1;
  }
}

void solvePart(const char* part, const HighsLp& lp, double time_limit,
               double max_overrun, bool columns) {
  using beers_test::check;
  Highs highs;
  std::string log;
  configure(highs, log, time_limit, columns);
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
  if (beers_test::failures) printLinesOfInterest(log);
}

// The interrupted row's results are dropped (see the header): presolve()
// alone with the same limit, then the presolved model keeps every x column
// with its bounds, and some w_k are fixed and gone.
void presolvePart(const HighsLp& lp, HighsInt n, double time_limit) {
  using beers_test::check;
  const int failuresBefore = beers_test::failures;
  std::vector<double> point(lp.num_col_, 0.0);
  for (HighsInt j = 0; j < n; j += kEnumerationGroup) point[j] = 1.0;
  check(isFeasiblePoint(lp, point),
        "the first x of each group at 1, all else at 0, is feasible");
  Highs highs;
  std::string log;
  configure(highs, log, time_limit, false);
  check(highs.passModel(lp) == HighsStatus::kOk, "the model loads");
  std::printf("dropped row: presolving %d columns with a %.0f s limit\n",
              int(lp.num_col_), time_limit);
  highs.presolve();
  check(hasStopLine(log, kEnumerationLoop),
        "presolve() stops at the time limit in the enumeration");
  const HighsPresolveStatus status = highs.getModelPresolveStatus();
  check(status == HighsPresolveStatus::kReduced ||
            status == HighsPresolveStatus::kTimeout,
        "presolve() hands out a presolved model");
  const HighsLp& reduced = highs.getPresolvedLp();
  const HighsInt* origCol = highs.getPresolveOrigColsIndex();
  const HighsInt numGroups = n / kEnumerationGroup;
  HighsInt numX = 0;
  HighsInt numXBounds = 0;
  HighsInt numW = 0;
  for (HighsInt j = 0; j < reduced.num_col_; ++j) {
    if (origCol[j] >= n) {
      if (origCol[j] < n + numGroups) ++numW;
      continue;
    }
    ++numX;
    if (reduced.col_lower_[j] == 0.0 && reduced.col_upper_[j] == 1.0)
      ++numXBounds;
  }
  std::printf("dropped row: %d of %d x columns kept, %d of them with bounds "
              "[0, 1]; %d of %d w columns kept\n",
              int(numX), int(n), int(numXBounds), int(numW), int(numGroups));
  check(numW < numGroups, "finished rows fixed some w columns");
  check(numX == n && numXBounds == n,
        "the presolved model keeps every x column with bounds [0, 1]");
  if (beers_test::failures > failuresBefore) printLinesOfInterest(log);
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
  const HighsInt enumerationSize = 640;
#endif
  if (part != "enumeration")
    solvePart("columns", pairKnapsackModel(columnsSize), 3.0, 5.0, true);
  if (part != "columns") {
    const HighsLp lp = enumerationModel(enumerationSize);
    solvePart("enumeration", lp, 2.0, 1.0, false);
    presolvePart(lp, enumerationSize, 2.0);
  }
  return beers_test::failures ? 1 : 0;
}
