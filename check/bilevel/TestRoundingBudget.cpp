// Regression controls for the persistent polish LP's per-call budgets.
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Highs.h"
#include "bilevel/core/bilevel_rounding.h"
#include "bilevel/data/highs_model_ops.h"

using Rounding = highs::bilevel::core::rounding::BilevelRounding;

static void check(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

static HighsLp model(int cols, int rows) {
  HighsLp lp;
  lp.num_col_ = cols;
  lp.num_row_ = rows;
  lp.col_cost_.assign(cols, -1);
  lp.col_lower_.assign(cols, 0);
  lp.col_upper_.assign(cols, 1);
  lp.row_lower_.assign(rows, -kHighsInf);
  lp.row_upper_.assign(rows, double(cols) / 10);
  auto& a = lp.a_matrix_;
  a.format_ = MatrixFormat::kColwise;
  a.num_col_ = cols;
  a.num_row_ = rows;
  a.start_.clear();
  for (int j = 0; j < cols; ++j) {
    a.start_.push_back(a.value_.size());
    for (int i = 0; i < rows; ++i) {
      a.index_.push_back(i);
      a.value_.push_back(.1 +
                         double((i * 37 + j * 17 + i * j * 13) % 100) / 100);
    }
  }
  a.start_.push_back(a.value_.size());
  return lp;
}

int main(int argc, char** argv) {
  try {
    check(argc == 3, "expected test mode and backend");
    const std::string mode = argv[1];
    const std::vector<Rounding::Pair> empty_pairs;
    const std::vector<char> at_upper;
    const std::vector<double> bound;
    Highs source;
    source.setOptionValue("output_flag", false);
    check(source.setOptionValue("lp_backend", std::string(argv[2])) ==
              HighsStatus::kOk,
          "backend selection rejected");
    const bool wall = mode == "persistent-wall";
    HighsLp lp = model(wall ? 200 : 50, wall ? 100 : 30);
    if (mode == "integer") {
      lp.integrality_.assign(50, HighsVarType::kContinuous);
      lp.integrality_[0] = HighsVarType::kInteger;
    }
    check(source.passModel(lp) == HighsStatus::kOk, "model rejected");
    if (wall) {
      std::vector<Rounding::Pair> pairs;
      for (int j = 0; j < 100; ++j) pairs.push_back({2 * j, 2 * j + 1});
      Rounding rounding(source, pairs, empty_pairs, at_upper, bound);
      // Alternating faces require genuine warm reoptimization. The old
      // absolute time_limit eventually refuses a solve at iteration zero.
      // Each individual face is tiny relative to its own 0.1s allowance.
      for (int attempt = 0; attempt < 1000; ++attempt) {
        std::vector<double> point(200, 0);
        for (int j = 0; j < 100; ++j)
          point[2 * j + ((attempt + j * 17) % 2)] = 1;
        check(rounding.run(point, .1, true),
              "persistent polish lost the new call's wall allowance");
      }
      std::cout << "1000 alternating persistent faces solved\n";
      return 0;
    }
    Rounding rounding(source, empty_pairs, empty_pairs, at_upper, bound);
    std::vector<double> point(50, 0);
    if (mode == "effort") {
      // HBS_TICKS_PER_SEC=1: even one effort second is just one tick.
      // Neither a single attempt nor the multi-attempt path may solve this
      // cold nontrivial LP under that allowance. Each new run gets its own
      // baseline and cleans up the old callback's interrupt flag.
      check(!rounding.run(point, 1, true), "single polish ignored tick budget");
      check(!rounding.run(point, 1, false),
            "retries renewed spent tick budget");
      check(rounding.run(point, 1e9, true),
            "callback/bounds leaked to next run");
      Highs oracle;
      oracle.setOptionValue("output_flag", false);
      oracle.setOptionValue("threads", 1);
      oracle.setOptionValue("time_limit", 10.0);
      check(oracle.passModel(lp) == HighsStatus::kOk, "oracle model rejected");
      oracle.run();
      check(oracle.getModelStatus() == HighsModelStatus::kOptimal,
            "generous independent control did not solve");
      check(std::fabs(rounding.best_obj() -
                      oracle.getInfo().objective_function_value) < 1e-8,
            "recovered polish disagrees with independent solve");
    } else if (mode == "retry-budget") {
      // Default tick rate (2.1e8/s), so a floor or a per-attempt renewal of
      // the fire's budget would hand the retries enough work to finish.
      // W = the backend's own work for one cold solve of this LP, measured
      // on an independent instance; the fire gets half of it.  The
      // first attempt must stop on work, and none of the up to four
      // attempts may receive more: the fire then reports no point.  A
      // renewed 0.05 s floor in remaining() (#28), or a budget re-based per
      // attempt, solves it on the later attempts.
      const double rate = 2.1e8;
      Rounding probe(source, empty_pairs, empty_pairs, at_upper, bound);
      check(probe.run(point, 1e9, true), "cold control solve failed");
      const double cold = probe.effort_used();
      check(cold > 3, "cold solve counted no work");
      // one renewed 0.05 s allowance must cover a whole cold solve, or the
      // floor control below proves nothing
      check(cold < 0.05 * rate,
            "model too large to detect a renewed 0.05 s floor");
      const double cap = cold / 2 / rate;
      check(!rounding.run(point, cap, false),
            "retries received more than the fire's tick budget");
      check(rounding.effort_used() < cold,
            "fire spent a whole cold solve on half of its work");
      // (no single-polish check here: the retries' partial work leaves a
      // warm basis, from which half a cold solve may legitimately finish)
      check(rounding.run(point, 1e9, true),
            "generous later fire was stopped by an earlier fire");
    } else if (mode == "zero") {
      check(!rounding.run(point, 0, true), "zero budget was renewed");
      check(!rounding.run(point, -1, false), "negative budget was renewed");
      check(rounding.run(point, 1e9, true), "valid later call refused");
      check(!rounding.run(point, 0, true),
            "zero budget after paid call renewed");
      check(rounding.effort_used() == 0, "zero budget exposed previous effort");
    } else if (mode == "deadline") {
      check(!rounding.run(point, 1e9, true, 0),
            "expired wall deadline ignored");
      check(!rounding.run(point, 1e9, true, 1e-12),
            "setup time escaped wall deadline");
      check(rounding.run(point, 1e9, true, 10), "later wall allowance refused");
    } else if (mode == "invalid-rate") {
      // HBS_TICKS_PER_SEC=nan or inf.  inf is the discriminating one: an
      // unchecked infinite rate gives an infinite work stop, so the generous
      // cap would solve.
      check(!rounding.run(point, 1, true), "invalid tick calibration accepted");
      check(!rounding.run(point, 1e9, true),
            "invalid tick calibration accepted (generous cap)");
    } else if (mode == "integer") {
      point[0] = .7;
      check(rounding.run(point, 1e9, true), "integer face did not solve");
      check(rounding.best_full()[0] == 1, "polish did not fix rounded integer");
      check(source.getLp().integrality_[0] == HighsVarType::kInteger,
            "source integrality was mutated");
      check(source.getLp().col_lower_[0] == 0 &&
                source.getLp().col_upper_[0] == 1,
            "source bounds were mutated");
    } else {
      check(false, "unknown mode");
    }
    std::cout << mode << " budget controls passed\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
