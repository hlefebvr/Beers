// Presolve's dependent-equations search: its outcome does not depend on
// the time limit or the machine's load, and its two stops (issue #229).
//
// The search factorizes the equations to find the dependent ones.  The
// factorization runs under a limit on its work, counted in matrix entries
// visited, so its outcome is a property of the model; it also stops at the
// solver's time limit.  Three parts, one ctest each:
//
// "agree": n = 1800 equations over 1800 columns in [0, 10].  The first
// n - d rows have 10 entries each in random columns with integer
// coefficients 1 to 9; row n - d + t is the sum of rows 2t and 2t + 1, so
// the rank is n - d (d = 20).  The right-hand sides come from the point
// x_j = 1 + j mod 5, so the model is feasible.  Random rows fill in, so the
// factorization's kernel turns dense; it needs about 1.0e9 entries, under a
// third of the work limit.  presolve() at time limits of 60 s and 1e6 s must
// both remove exactly the d dependent rows, keep every column and give the
// same presolved model.
//
// "work-limit": a cycle of k = 1e6 equations x_i - x_{i+1 mod k} = b_i with
// b_i != 0, rank k - 1.  The right-hand sides make the search's artificial
// right-hand-side row dense, and its scans make the factorization need about
// ten times the work limit.  presolve() without a time limit must stop the
// search at its work limit (its log line says so), return ok and keep all k
// rows: the search removes nothing when it stops.
//
// "deadline": the same cycle, solved by run() under a time limit of 1.8 s,
// which on an i7-11700K falls inside the search.  Where the stop falls
// depends on the machine, so the part asserts what holds wherever it falls:
// the solve ends at the time limit and the incumbent model is unchanged.
// If the log shows the search stopped at the time limit, presolve must have
// stopped without removing a row (the solver then works on the original LP
// until the time limit, as after any presolve stop at the time limit).
//
// Every switchable presolve rule but the search is off, so that only the
// search can remove a row.  The log goes to a file in the working directory.
// The test uses the public Highs API only, so it can run against another
// build's library.
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"

namespace {
using beers_test::check;

const char* const kWorkStop =
    "Dependent equations search terminated after";
const char* const kAtWorkLimit = "at its work limit";
const char* const kAtTimeLimit = "at the time limit";

// xorshift64: the same model on every platform
uint64_t nextRandom(uint64_t& state) {
  state ^= state << 13;
  state ^= state >> 7;
  state ^= state << 17;
  return state;
}

HighsLp rowwiseLp(const std::vector<std::vector<std::pair<HighsInt, double>>>&
                      rows,
                  HighsInt n, const std::vector<double>& point) {
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = (HighsInt)rows.size();
  lp.col_cost_.assign(n, 1.0);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 10.0);
  auto& a = lp.a_matrix_;  // its start_ is {0} already
  a.format_ = MatrixFormat::kRowwise;
  a.num_col_ = n;
  a.num_row_ = lp.num_row_;
  for (const auto& row : rows) {
    double rhs = 0.0;
    for (const auto& entry : row) {
      a.index_.push_back(entry.first);
      a.value_.push_back(entry.second);
      rhs += entry.second * point[entry.first];
    }
    a.start_.push_back((HighsInt)a.index_.size());
    lp.row_lower_.push_back(rhs);
    lp.row_upper_.push_back(rhs);
  }
  return lp;
}

HighsLp randomDependentModel(HighsInt n, HighsInt s, HighsInt d) {
  uint64_t state = 88172645463325252ull;
  std::vector<std::vector<std::pair<HighsInt, double>>> rows(n);
  std::vector<char> used(n, 0);
  for (HighsInt i = 0; i < n - d; ++i) {
    while ((HighsInt)rows[i].size() < s) {
      const HighsInt j = HighsInt(nextRandom(state) % uint64_t(n));
      if (used[j]) continue;
      used[j] = 1;
      rows[i].push_back({j, double(1 + nextRandom(state) % 9)});
    }
    for (const auto& entry : rows[i]) used[entry.first] = 0;
  }
  std::vector<double> sum(n, 0.0);
  for (HighsInt t = 0; t < d; ++t) {
    for (HighsInt i : {2 * t, 2 * t + 1})
      for (const auto& entry : rows[i]) sum[entry.first] += entry.second;
    for (HighsInt j = 0; j < n; ++j)
      if (sum[j] != 0.0) rows[n - d + t].push_back({j, sum[j]});
    sum.assign(n, 0.0);
  }
  std::vector<double> point(n);
  for (HighsInt j = 0; j < n; ++j) point[j] = double(1 + j % 5);
  HighsLp lp = rowwiseLp(rows, n, point);
  for (HighsInt j = 0; j < n; ++j)
    lp.col_cost_[j] = double(nextRandom(state) % 7) - 3.0;
  return lp;
}

// x_i - x_{i+1 mod k} = b_i, with the point x_j = 1 + 4 (j mod 2), so that
// b_i = -4 or 4 (k even)
HighsLp cycleModel(HighsInt k) {
  std::vector<std::vector<std::pair<HighsInt, double>>> rows(k);
  for (HighsInt i = 0; i < k; ++i)
    rows[i] = {{i, 1.0}, {(i + 1) % k, -1.0}};
  std::vector<double> point(k);
  for (HighsInt j = 0; j < k; ++j) point[j] = double(1 + 4 * (j % 2));
  return rowwiseLp(rows, k, point);
}

std::string readFile(const std::string& path) {
  std::ifstream in(path);
  std::stringstream buffer;
  buffer << in.rdbuf();
  return buffer.str();
}

// A Highs with the model, every switchable rule but the search off, and its
// log in the file
void setUp(Highs& highs, const HighsLp& lp, double time_limit,
           const std::string& log_file) {
  HighsInt rules_off = 0;
  for (int rule = kPresolveRuleFirstAllowOff; rule <= kPresolveRuleLastAllowOff;
       ++rule)
    if (rule != kPresolveRuleDependentEquations)
      rules_off |= HighsInt{1} << rule;
  std::remove(log_file.c_str());
  highs.setOptionValue("log_to_console", false);
  highs.setOptionValue("log_file", log_file);
  highs.setOptionValue("time_limit", time_limit);
  highs.setOptionValue("presolve_rule_off", rules_off);
  highs.passModel(lp);
}

HighsLp presolved(const HighsLp& lp, double time_limit) {
  Highs highs;
  setUp(highs, lp, time_limit, "beers-test-dependent-equations-agree.log");
  const HighsStatus status = highs.presolve();
  check(status == HighsStatus::kOk,
        "presolve at a time limit of " + std::to_string(time_limit) +
            " s returns ok");
  return highs.getPresolvedLp();
}

void agreePart() {
  const HighsInt n = 1800;
  const HighsInt d = 20;
  const HighsLp lp = randomDependentModel(n, 10, d);
  const HighsLp tight = presolved(lp, 60.0);
  const HighsLp loose = presolved(lp, 1e6);
  std::printf("presolved rows: %d at 60 s, %d at 1e6 s, of %d\n",
              int(tight.num_row_), int(loose.num_row_), int(n));
  check(tight.num_row_ == n - d && tight.num_col_ == n,
        "at a time limit of 60 s the search removes every dependent row");
  check(loose.num_row_ == n - d && loose.num_col_ == n,
        "at a time limit of 1e6 s the search removes every dependent row");
  check(tight.a_matrix_ == loose.a_matrix_ &&
            tight.row_lower_ == loose.row_lower_ &&
            tight.row_upper_ == loose.row_upper_,
        "the presolved models agree");
}

const HighsInt kCycleSize = 1000000;

void workLimitPart() {
  const HighsLp lp = cycleModel(kCycleSize);
  const std::string log_file = "beers-test-dependent-equations-work.log";
  Highs highs;
  setUp(highs, lp, kHighsInf, log_file);
  const HighsStatus status = highs.presolve();
  const std::string log = readFile(log_file);
  check(log.find(std::string(kWorkStop)) != std::string::npos &&
            log.find(kAtWorkLimit) != std::string::npos,
        "the search stops at its work limit");
  check(status == HighsStatus::kOk, "presolve returns ok");
  check(highs.getModelPresolveStatus() == HighsPresolveStatus::kNotReduced,
        "presolve reports the model not reduced");
  check(highs.getPresolvedLp().num_row_ == kCycleSize,
        "the search removes no row when it stops");
}

void deadlinePart() {
  const HighsLp lp = cycleModel(kCycleSize);
  const std::string log_file = "beers-test-dependent-equations-deadline.log";
  Highs highs;
  setUp(highs, lp, 1.8, log_file);
  highs.run();
  const std::string log = readFile(log_file);
  const bool search_stopped =
      log.find(std::string(kWorkStop)) != std::string::npos &&
      log.find(kAtTimeLimit) != std::string::npos;
  std::printf("the time limit stopped %s\n",
              search_stopped ? "the search" : "the solve outside the search");
  check(highs.getModelStatus() == HighsModelStatus::kTimeLimit,
        "the solve ends at the time limit");
  const HighsLp& incumbent = highs.getLp();
  check(incumbent.num_row_ == lp.num_row_ &&
            incumbent.num_col_ == lp.num_col_ &&
            incumbent.a_matrix_.numNz() == lp.a_matrix_.numNz() &&
            incumbent.row_lower_ == lp.row_lower_ &&
            incumbent.row_upper_ == lp.row_upper_ &&
            incumbent.col_lower_ == lp.col_lower_ &&
            incumbent.col_upper_ == lp.col_upper_,
        "the incumbent model is unchanged");
  if (search_stopped)
    check(log.find("Presolve reductions: rows " + std::to_string(kCycleSize) +
                   "(-0)") != std::string::npos,
          "presolve stopped without removing a row");
}
}  // namespace

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  const std::string part = argc > 1 ? argv[1] : "";
  if (part.empty() || part == "agree") agreePart();
  if (part.empty() || part == "work-limit") workLimitPart();
  if (part.empty() || part == "deadline") deadlinePart();
  return beers_test::failures ? 1 : 0;
}
