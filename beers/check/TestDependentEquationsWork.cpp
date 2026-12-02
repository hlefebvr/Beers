// Presolve's dependent-equations search gives the same result at any time
// limit and under any machine load (issue #229).
//
// The search factorizes the equations to find the dependent ones.  Its
// factorization used to run under a wall-clock limit of
// max(1, min(0.01 x time limit, 1000)) seconds and stopped as soon as the
// time it extrapolated from the pivots so far passed that limit, so which
// rows presolve removed depended on the time limit and on how busy the
// machine was.  It now runs under a fixed limit on its work, counted in
// matrix entries visited, so the outcome is a property of the model.
//
// The model: n equations over n columns in [0, 10].  The first n - d rows
// have s entries each in random columns with integer coefficients 1 to 9;
// row n - d + t is the sum of rows 2t and 2t + 1, so the rank is n - d.
// The right-hand sides come from the point x_j = 1 + j mod 5, so the model
// is feasible.  Random rows fill in, so the factorization's kernel turns
// dense: on an i7-11700K (motherbase, 2026-12-02, Release) it takes about
// 0.9 s and 5e8 entries, a quarter of the work limit.  At a time limit of
// 60 s (a 1 s limit before) the old extrapolation stopped it after about
// 0.05 s and presolve kept all n rows; at 1e6 s (a 1000 s limit) it
// finished and removed d rows.  The other presolve rules leave this model
// alone; they are switched off anyway, so that only the search can remove
// a row.
//
// Assertions: presolve() at both time limits reduces the model to n - d
// rows and keeps every column, and the two presolved models agree.
//
// The test uses the public Highs API only, so it can run against another
// build's library.
#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"

namespace {
using beers_test::check;

// xorshift64: the same model on every platform
uint64_t nextRandom(uint64_t& state) {
  state ^= state << 13;
  state ^= state >> 7;
  state ^= state << 17;
  return state;
}

HighsLp dependentEquationsModel(HighsInt n, HighsInt s, HighsInt d) {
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

  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = n;
  lp.col_cost_.resize(n);
  for (HighsInt j = 0; j < n; ++j)
    lp.col_cost_[j] = double(nextRandom(state) % 7) - 3.0;
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 10.0);
  auto& a = lp.a_matrix_;  // its start_ is {0} already
  a.format_ = MatrixFormat::kRowwise;
  a.num_col_ = n;
  a.num_row_ = n;
  for (HighsInt i = 0; i < n; ++i) {
    double rhs = 0.0;
    for (const auto& entry : rows[i]) {
      a.index_.push_back(entry.first);
      a.value_.push_back(entry.second);
      rhs += entry.second * double(1 + entry.first % 5);
    }
    a.start_.push_back((HighsInt)a.index_.size());
    lp.row_lower_.push_back(rhs);
    lp.row_upper_.push_back(rhs);
  }
  return lp;
}

// Presolve the model alone, with every switchable rule but the dependent-
// equations search off
HighsLp presolved(const HighsLp& lp, double time_limit) {
  HighsInt rules_off = 0;
  for (int rule = kPresolveRuleFirstAllowOff; rule <= kPresolveRuleLastAllowOff;
       ++rule)
    if (rule != kPresolveRuleDependentEquations)
      rules_off |= HighsInt{1} << rule;
  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("time_limit", time_limit);
  highs.setOptionValue("presolve_rule_off", rules_off);
  highs.passModel(lp);
  const HighsStatus status = highs.presolve();
  check(status == HighsStatus::kOk,
        "presolve at a time limit of " + std::to_string(time_limit) +
            " s returns ok");
  return highs.getPresolvedLp();
}
}  // namespace

int main() {
  const HighsInt n = 1800;
  const HighsInt s = 10;
  const HighsInt d = 20;
  const HighsLp lp = dependentEquationsModel(n, s, d);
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
  return beers_test::failures ? 1 : 0;
}
