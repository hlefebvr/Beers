// A MIP solve with output_flag=false writes nothing to std::cout, also
// under BEERS_VERBOSE and BEERS_NODE_PROFILE (issue #445).
//
// The root PADM lanes solve MIP blocks on their own threads, each a
// top-level Highs with output_flag=false, and nothing redirects std::cout
// around them: every solver inside the root heuristics is silent by its own
// setting.  The [root-timing] block of such a solve used to go to raw
// std::cout under BEERS_VERBOSE; while the root pass still pointed std::cout
// at an ostringstream, two blocks finishing their roots at once grew that
// buffer from two threads: glibc's "corrupted size vs. prev_size while
// consolidating" at -j 4.  The contract that rules out any such race needs
// no sanitizer: a silenced solve does not touch std::cout.
//
// Control: the same MIP with output_flag=true prints the [root-timing]
// block and the [node-profile] summary to std::cout, so the capture and
// both switches are live.
// Then the silenced solve once on this thread and twice at once on two
// threads (the lane shape): the capture stays empty.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>

#include "Highs.h"
#include "TestUtil.hpp"

namespace {

using beers_test::check;

// A small market-split model (Cornuejols-Dawande): two rows
// sum_j a_ij x_j + u_i - v_i = b_i over 14 binaries, minimise sum (u_i + v_i).
// Cuts do not close it at the root, so the solve branches and the node
// profile has nodes to report.
HighsLp marketSplit() {
  const HighsInt n = 14, m = 2;
  HighsLp lp;
  lp.num_col_ = n + 2 * m;
  lp.num_row_ = m;
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = m;
  lp.a_matrix_.start_ = {0};
  for (HighsInt j = 0; j < n; ++j) {
    lp.col_cost_.push_back(0.0);
    lp.col_lower_.push_back(0.0);
    lp.col_upper_.push_back(1.0);
    lp.integrality_.push_back(HighsVarType::kInteger);
  }
  for (HighsInt k = 0; k < 2 * m; ++k) {
    lp.col_cost_.push_back(1.0);
    lp.col_lower_.push_back(0.0);
    lp.col_upper_.push_back(kHighsInf);
    lp.integrality_.push_back(HighsVarType::kContinuous);
  }
  uint64_t state = 445;
  for (HighsInt i = 0; i < m; ++i) {
    double sum = 0.0;
    for (HighsInt j = 0; j < n; ++j) {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      const double a = double((state >> 33) % 100);
      if (a == 0.0) continue;
      lp.a_matrix_.index_.push_back(j);
      lp.a_matrix_.value_.push_back(a);
      sum += a;
    }
    lp.a_matrix_.index_.push_back(n + 2 * i);
    lp.a_matrix_.value_.push_back(1.0);
    lp.a_matrix_.index_.push_back(n + 2 * i + 1);
    lp.a_matrix_.value_.push_back(-1.0);
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
    const double b = std::floor(sum / 2.0);
    lp.row_lower_.push_back(b);
    lp.row_upper_.push_back(b);
  }
  lp.a_matrix_.ensureColwise();
  return lp;
}

bool solve(bool output) {
  Highs h;
  h.setOptionValue("output_flag", output);
  h.setOptionValue("threads", 1);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("mip_heuristic_effort", 0.0);
  if (h.passModel(marketSplit()) != HighsStatus::kOk) return false;
  return h.run() == HighsStatus::kOk &&
         h.getModelStatus() == HighsModelStatus::kOptimal;
}

}  // namespace

int main() {
  setenv("BEERS_VERBOSE", "1", 1);
  setenv("BEERS_NODE_PROFILE", "1", 1);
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
  check(loud.find("[node-profile]") != std::string::npos,
        "control: output_flag=true prints the [node-profile] summary to "
        "std::cout under BEERS_NODE_PROFILE");
  check(quiet.empty(),
        "output_flag=false writes nothing to std::cout; got:\n" + quiet);
  check(lanes.empty(),
        "two silenced solves on two threads write nothing to std::cout; "
        "got:\n" + lanes);
  if (beers_test::failures == 0) std::printf("PASS\n");
  return beers_test::failures == 0 ? 0 : 1;
}
