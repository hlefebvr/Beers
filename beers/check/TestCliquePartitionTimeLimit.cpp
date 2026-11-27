// The objective clique partition in HighsMipSolverData::runSetup stops at the
// time limit.  The greedy partition re-sorts the remaining binaries after
// every partition in which a pivot found a neighbour, so a model with many
// small partitions whose members lie far apart in the sorted order costs
// time quadratic in the number of binaries.  (Up to issue #86 every pivot
// also queried every remaining binary; that part is now linear.)  This chain
// of overlapping set-packing triples (x_j + x_{j+1} + x_{j+2} <= 1, all with
// a nonzero cost) keeps its cliques through presolve and ends in about one
// such partition per three binaries.
//
// What each assertion guards:
// - the wall time stays within limit + 5 s: the partition checks the clock.
//   Without the check the solve runs the whole partition and ends far past
//   the bound (or at the ctest timeout).
// - the status is kTimeLimit: the solve did reach its limit, rather than
//   finishing before it.
// - the log has no "Presolve: Time limit reached": the limit did not run out
//   in presolve, before runSetup and the partition (a slow or Debug build).
// - the simplex iteration count is 0: the limit ran out before the first
//   LP, i.e. inside runSetup, whose only long phase on this model is the
//   partition.  A partition that became fast (a re-sort that is no longer
//   quadratic) would let the solve reach the root LP and stop there, testing
//   nothing.  TestCliquePartition.cpp tests the check directly as well, with
//   a limit that has run out before the partition starts.
// The last two make the first meaningful: together they place the stop in
// the partition.
//
// Sizes.  Before #86, with 130000 binaries, the unchecked partition took
// 62-116 s on an i7-11700K and the phases before it 0.41 s.  The re-sort
// alone grows about quadratically (measured on a loaded 48-core Xeon box,
// metalgearray, 2026-11-27, without a limit: 6 s at 65000 binaries, 35 s at
// 130000, 77 s at 200000, 137 s at 260000, 139 s at 300000, 204 s at
// 360000; the load makes single runs vary), so 130000 binaries with a 4 s
// limit (a 9 s bound) no longer left a wide margin on a fast machine.  With
// 360000 binaries and an 8 s limit (a 13 s bound) the unchecked partition
// takes 204 s there, 15x the bound, so it fails on a machine four times as
// fast too, while presolve, the only long phase before it, takes 1.4 s
// there, under a fifth of the limit; the solve peaks at 0.6 GB.  The cost
// uses 64-bit arithmetic: j * 7919 overflows a 32-bit HighsInt above 271000
// (undefined behaviour, which made a build loop and eat memory).  Two
// options pin these sizes down: enumeration presolve is off (it is half of
// the time before the partition and finds nothing here), and the clique
// queries stay serial, so the partition's cost does not depend on the
// machine's thread count.
#include <chrono>
#include <cstdio>
#include <string>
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
    lp.col_cost_[j] = double((int64_t{j} * 7919) % 1000 + 1);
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
  // Unbuffered, so a run killed at the ctest timeout still shows its lines.
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  const HighsInt n = 360000;
  const double time_limit = 8.0;
  // Generous for a loaded machine, yet far below the unchecked partition.
  const double max_overrun = 5.0;
  Highs highs;
  // The log goes to the callback only, to look for the presolve stop.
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
  check(highs.setOptionValue("presolve_rule_off",
                             HighsInt{1} << kPresolveRuleEnumeration) ==
            HighsStatus::kOk,
        "enumeration presolve is off");
  check(highs.setOptionValue("mip_min_cliquetable_entries_for_parallelism",
                             kHighsIInf) == HighsStatus::kOk,
        "the clique queries are serial");
  check(highs.passModel(chainModel(n)) == HighsStatus::kOk,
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
  check(wall <= time_limit + max_overrun,
        "the solve ends within the overrun bound");
  check(highs.getModelStatus() == HighsModelStatus::kTimeLimit,
        "the solve stops at the time limit");
  check(log.find("Presolve: Time limit reached") == std::string::npos,
        "the limit is not used up in presolve");
  check(iterations == 0,
        "the limit is reached before the first LP, in runSetup");
  if (beers_test::failures) std::printf("solver log:\n%s", log.c_str());
  return beers_test::failures ? 1 : 0;
}
