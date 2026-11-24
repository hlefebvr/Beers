// The objective clique partition in HighsMipSolverData::runSetup stops at the
// time limit.  The greedy partition queries every remaining binary once per
// partition it opens, so a model whose binaries all sit in small cliques costs
// time quadratic in their number.  On this chain of overlapping set-packing
// triples (40000 binaries, x_j + x_{j+1} + x_{j+2} <= 1, all with a nonzero
// cost) the scan runs for minutes after a 5 s limit unless it checks the
// clock; with the check the solve ends near the limit.  The limit leaves
// presolve (well under 1 s on this model) room to finish: a solve that is out
// of time before runSetup returns without reaching the partition.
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
  const double time_limit = 5.0;
  // Generous: the unchecked partition overran this limit by minutes.
  const double max_overrun = 10.0;
  Highs highs;
  highs.setOptionValue("output_flag", false);
  highs.setOptionValue("time_limit", time_limit);
  check(highs.passModel(chainModel(40000)) == HighsStatus::kOk,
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
