// The objective clique partition in HighsMipSolverData::runSetup stops at the
// time limit.  The greedy partition queries every remaining binary once per
// partition it opens, so a model whose binaries all sit in small cliques costs
// time quadratic in their number.  This chain of overlapping set-packing
// triples (x_j + x_{j+1} + x_{j+2} <= 1, all with a nonzero cost) keeps its
// cliques through presolve.
//
// Sizes, measured on an i7-11700K (2026-11): with 130000 binaries the
// unchecked partition takes 63-116 s (16x the 4 s limit or more; the scan
// grows faster than quadratic: 4 s at 40000, 31-46 s at 100000), while
// everything before it (presolve, clique table, setup) takes 0.41 s, 10x
// inside the limit, so a machine half as fast still reaches the partition
// with a 5x margin instead of running out of time in an earlier phase.  Two
// options pin these sizes down: enumeration presolve is off (it is half of
// the time before the partition and finds nothing here), and the clique
// queries stay serial, so the partition's cost does not depend on the
// machine's thread count.  With the check the solve ends at the limit; without
// it the solve ends far past the overrun bound (the assertion, or the ctest
// timeout, fails).  The status assertion guards the test itself: a solve that
// ends before its limit did not exercise the check.
#include <chrono>
#include <cstdio>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"

namespace {
HighsLp chainModel(HighsInt n) {
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = n - 2;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_.resize(n);
  for (HighsInt j = 0; j < n; ++j)
    lp.col_cost_[j] = double((j * 7919) % 1000 + 1);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 1.0);
  lp.row_lower_.assign(n - 2, -kHighsInf);
  lp.row_upper_.assign(n - 2, 1.0);
  lp.integrality_.assign(n, HighsVarType::kInteger);
  auto& a = lp.a_matrix_;
  a.format_ = MatrixFormat::kRowwise;
  a.num_col_ = n;
  a.num_row_ = n - 2;
  a.start_.push_back(0);
  for (HighsInt i = 0; i < n - 2; ++i) {
    for (HighsInt k = 0; k < 3; ++k) {
      a.index_.push_back(i + k);
      a.value_.push_back(1.0);
    }
    a.start_.push_back((HighsInt)a.index_.size());
  }
  return lp;
}
}  // namespace

int main() {
  using beers_test::check;
  const double time_limit = 4.0;
  // Generous for a loaded machine, yet far below the unchecked partition.
  const double max_overrun = 5.0;
  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("time_limit", time_limit);
  check(highs.setOptionValue("presolve_rule_off",
                             HighsInt{1} << kPresolveRuleEnumeration) ==
            HighsStatus::kOk,
        "enumeration presolve is off");
  check(highs.setOptionValue("mip_min_cliquetable_entries_for_parallelism",
                             kHighsIInf) == HighsStatus::kOk,
        "the clique queries are serial");
  check(highs.passModel(chainModel(130000)) == HighsStatus::kOk,
        "the chain model loads");
  const auto t0 = std::chrono::steady_clock::now();
  highs.run();
  const double wall =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
          .count();
  std::printf("wall %.2f s for a %.0f s limit\n", wall, time_limit);
  check(highs.getModelStatus() == HighsModelStatus::kTimeLimit,
        "the solve stops at the time limit");
  check(wall <= time_limit + max_overrun,
        "the solve ends within the overrun bound");
  return beers_test::failures ? 1 : 0;
}
