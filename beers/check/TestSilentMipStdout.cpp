// A MIP solve with output_flag=false writes nothing to std::cout, also
// under BEERS_VERBOSE (issue #445).
//
// The root heuristic pass silences std::cout (CoutSilencer points it at an
// ostringstream) while its PADM lanes solve MIP blocks on their own
// threads, each a top-level Highs with output_flag=false.  The [root-timing]
// block of such a solve went to raw std::cout under BEERS_VERBOSE, so two
// blocks finishing their roots at once grew the same string buffer from two
// threads: glibc's "corrupted size vs. prev_size while consolidating" at
// -j 4.  The race itself needs a sanitizer or luck; the contract that rules
// it out does not: a silenced solve does not touch std::cout.
//
// Control: the same MIP with output_flag=true prints the [root-timing]
// block to std::cout, so the capture and the BEERS_VERBOSE switch are live.
// Then the silenced solve once on this thread and twice at once on two
// threads (the lane shape): the capture stays empty.
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>

#include "Highs.h"
#include "TestUtil.hpp"

namespace {

using beers_test::check;

// max sum c_j x_j over a knapsack row and a cover row, x integer in [0, 3].
// Small, but with a root LP that is fractional, so the solve evaluates a
// root node.
HighsLp knapsack() {
  const HighsInt n = 12;
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = 2;
  lp.sense_ = ObjSense::kMaximize;
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.num_col_ = n;
  lp.a_matrix_.num_row_ = 2;
  lp.a_matrix_.start_ = {0};
  for (HighsInt j = 0; j < n; ++j) {
    lp.col_cost_.push_back(double(7 + (5 * j) % 11));
    lp.col_lower_.push_back(0.0);
    lp.col_upper_.push_back(3.0);
    lp.integrality_.push_back(HighsVarType::kInteger);
    lp.a_matrix_.index_.push_back(j);
    lp.a_matrix_.value_.push_back(double(5 + (3 * j) % 13));
  }
  lp.a_matrix_.start_.push_back(n);
  for (HighsInt j = 0; j < n; j += 2) {
    lp.a_matrix_.index_.push_back(j);
    lp.a_matrix_.value_.push_back(1.0);
  }
  lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {101.5, 7.5};
  lp.a_matrix_.ensureColwise();
  return lp;
}

bool solve(bool output) {
  Highs h;
  h.setOptionValue("output_flag", output);
  h.setOptionValue("threads", 1);
  h.setOptionValue("presolve", "off");
  if (h.passModel(knapsack()) != HighsStatus::kOk) return false;
  return h.run() == HighsStatus::kOk &&
         h.getModelStatus() == HighsModelStatus::kOptimal;
}

}  // namespace

int main() {
  setenv("BEERS_VERBOSE", "1", 1);
  std::ostringstream sink;
  std::streambuf* const old = std::cout.rdbuf(sink.rdbuf());

  const bool loud_ok = solve(true);
  const std::string loud = sink.str();
  sink.str("");

  const bool quiet_ok = solve(false);
  const std::string quiet = sink.str();
  sink.str("");

  bool lane_ok[2] = {false, false};
  {
    std::thread a([&] { lane_ok[0] = solve(false); });
    std::thread b([&] { lane_ok[1] = solve(false); });
    a.join();
    b.join();
  }
  const std::string lanes = sink.str();

  std::cout.rdbuf(old);

  check(loud_ok && quiet_ok && lane_ok[0] && lane_ok[1],
        "every solve ends Optimal");
  check(loud.find("[root-timing]") != std::string::npos,
        "control: output_flag=true prints the [root-timing] block to "
        "std::cout under BEERS_VERBOSE");
  check(quiet.empty(),
        "output_flag=false writes nothing to std::cout; got:\n" + quiet);
  check(lanes.empty(),
        "two silenced solves on two threads write nothing to std::cout; "
        "got:\n" + lanes);
  if (beers_test::failures == 0) std::printf("PASS\n");
  return beers_test::failures == 0 ? 0 : 1;
}
