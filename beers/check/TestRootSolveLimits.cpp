// Two solves of the root keep to the solve's limits.
//
// "centre": the analytic centre (HighsMipSolverData::
// startAnalyticCenterComputation) is an interior point solve in a task that
// the root waits for (finishAnalyticCenterComputation, or the task group's
// destructor on an early return).  It gets the solve's remaining time.  On
// a random sparse LP whose centre takes far longer than the limit (52 s
// without one, against a 2 s limit, on the reference machine), the
// wait ends within the limit plus a margin, the status is kTimeLimit and no
// centre is stored (a stopped iterate is not a centre).  Control: a small
// LP without a limit gets a centre with status kOptimal.
//
// "restart": the plain LP optimum behind the second root-heuristic seed
// (sd_plain_lp_sol) is a point of the presolved space before a restart.  A
// restart whose presolve keeps every column still drops it: that presolve
// can shift or scale a column it keeps.
//
// "seed": the plain LP is solved only while the solve is within its limits
// (checkLimits: time, user interrupt, memory).  A model whose first LP
// satisfies both corner rows of two links but not the block gets an
// aggregated row and, without a stop, the plain LP optimum.  A user
// interrupt raised at the first limit check skips that solve: no point is
// stored and the status is kInterrupt.
//
// An argument "centre", "restart" or "seed" runs only that part.
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "parallel/HighsParallel.h"

namespace {

using beers_test::check;

// m random rows of k entries in [-1, 1] over n columns in [0, 10] (half of
// them integer), each row's sides around its activity at the box centre.
HighsLp randomModel(HighsInt n, HighsInt m, HighsInt k) {
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = m;
  lp.col_cost_.assign(n, 0.0);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 10.0);
  lp.integrality_.assign(n, HighsVarType::kContinuous);
  for (HighsInt j = 0; j < n; j += 2)
    lp.integrality_[j] = HighsVarType::kInteger;
  uint64_t state = 12345;
  auto next = [&]() {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return state >> 33;
  };
  auto& a = lp.a_matrix_;
  a.format_ = MatrixFormat::kRowwise;
  a.num_col_ = n;
  a.num_row_ = m;
  for (HighsInt i = 0; i < m; ++i) {
    double centre = 0.0;
    // k distinct columns: a random start and steps of n / k.
    const HighsInt first = HighsInt(next() % uint64_t(n));
    for (HighsInt e = 0; e < k; ++e) {
      const HighsInt j = (first + e * (n / k)) % n;
      const double v = double(int64_t(next() % 2001) - 1000) / 1000.0;
      if (v == 0.0) continue;
      a.index_.push_back(j);
      a.value_.push_back(v);
      centre += 5.0 * v;
    }
    a.start_.push_back((HighsInt)a.index_.size());
    lp.row_lower_.push_back(centre - 1.0);
    lp.row_upper_.push_back(centre + 1.0);
  }
  lp.a_matrix_.ensureColwise();
  return lp;
}

struct CentreRun {
  double seconds = 0.0;
  HighsModelStatus status = HighsModelStatus::kNotset;
  size_t centre_size = 0;
  HighsInt num_col = 0;
};

CentreRun runCentre(HighsProfiling& profiling, const HighsLp& lp,
                    double time_limit) {
  HighsOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  HighsCallback callback(nullptr);
  const HighsSolution start;
  HighsMipSolver solver(callback, options, lp, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  HighsMipSolverData& data = *solver.mipdata_;
  // The limit counts from here: building the model is not the centre's.
  options.time_limit = solver.timer_.read() + time_limit;
  const auto t0 = std::chrono::steady_clock::now();
  {
    highs::parallel::TaskGroup tg;
    data.startAnalyticCenterComputation(tg);
    data.finishAnalyticCenterComputation(tg);
  }
  CentreRun r;
  r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            t0)
                  .count();
  r.status = data.analyticCenterStatus;
  r.centre_size = data.analyticCenter.size();
  r.num_col = solver.numCol();
  return r;
}

void checkCentre(HighsProfiling& profiling, double big_limit) {
  const CentreRun small = runCentre(profiling, randomModel(200, 100, 6),
                                    kHighsInf);
  std::printf("small LP, no limit: %.2f s, status %d, centre of %zu\n",
              small.seconds, int(small.status), small.centre_size);
  check(small.status == HighsModelStatus::kOptimal &&
            small.centre_size == size_t(small.num_col),
        "control: without a limit the centre is computed");

  const double time_limit = 2.0;
  const double max_overrun = 5.0;
  const CentreRun big =
      runCentre(profiling, randomModel(600000, 300000, 10), big_limit);
  std::printf("large LP, limit %g: %.2f s, status %d, centre of %zu\n",
              big_limit, big.seconds, int(big.status), big.centre_size);
  if (big_limit != time_limit) return;
  check(big.seconds <= time_limit + max_overrun,
        "the centre's solve ends near the time limit");
  check(big.status == HighsModelStatus::kTimeLimit,
        "the centre's solve reports the time limit");
  check(big.centre_size == 0, "a stopped solve stores no centre");
}

// Columns u1, u2 in [0, 2] (the multipliers) and x1, x2 in {0, 1}; one row
// u1 + u2 + x1 + x2 <= 10; minimise u2 + x1.  The strong-duality row
// z1 + z2 >= 2 with z_i <= u_i x_i has the corners u1 + u2 >= 2 and
// 2 x1 + 2 x2 >= 2; the first LP (u1 = 2, x2 = 1, objective 0) satisfies
// both but not the block (z_i <= min(u_i, 2 x_i) = 0), whose optimum is 1.
HighsLp twoLinkModel() {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 1;
  lp.col_cost_ = {0, 1, 1, 0};
  lp.col_lower_ = {0, 0, 0, 0};
  lp.col_upper_ = {2, 2, 1, 1};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {10};
  lp.integrality_ = {HighsVarType::kContinuous, HighsVarType::kContinuous,
                     HighsVarType::kInteger, HighsVarType::kInteger};
  lp.a_matrix_.start_ = {0, 1, 2, 3, 4};
  lp.a_matrix_.index_ = {0, 0, 0, 0};
  lp.a_matrix_.value_ = {1, 1, 1, 1};
  lp.setMatrixDimensions();
  auto& sd = lp.bilevel_.sd_template;
  sd.aggregate_root = true;
  sd.base_const = -2;
  for (HighsInt i = 0; i < 2; ++i) {
    HighsLp::SdLink lk;
    lk.u_col = i;
    lk.expr_index = {2 + i};
    lk.expr_value = {1.0};
    lk.expr_lb = 0.0;
    lk.expr_ub = 1.0;
    lk.u_lb = 0.0;
    lk.u_ub = 2.0;
    sd.links.push_back(lk);
  }
  return lp;
}

struct SeedRun {
  size_t plain_size = 0;
  HighsInt rows_before = 0;
  HighsInt rows_after = 0;
  HighsModelStatus status = HighsModelStatus::kNotset;
  int interrupt_calls = 0;
};

SeedRun runSeed(HighsProfiling& profiling, bool interrupt) {
  const HighsLp lp = twoLinkModel();
  HighsOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  HighsCallback callback(nullptr);
  SeedRun r;
  if (interrupt) {
    callback.user_callback = [](int type, const std::string&,
                                const HighsCallbackOutput*,
                                HighsCallbackInput* in, void* data) {
      if (type != kCallbackMipInterrupt) return;
      ++*static_cast<int*>(data);
      in->user_interrupt = true;
    };
    callback.user_callback_data = &r.interrupt_calls;
    callback.active[kCallbackMipInterrupt] = true;
  }
  const HighsSolution start;
  HighsMipSolver solver(callback, options, lp, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  HighsMipSolverData& data = *solver.mipdata_;
  r.plain_size = data.sd_root_.sd_plain_lp_sol.size();
  r.rows_before = lp.num_row_;
  r.rows_after = solver.numRow();
  r.status = solver.modelstatus_;
  return r;
}

void checkSeed(HighsProfiling& profiling) {
  const SeedRun plain = runSeed(profiling, false);
  std::printf("seed without a stop: %zu values, rows %d -> %d\n",
              plain.plain_size, int(plain.rows_before),
              int(plain.rows_after));
  // Two corners and the aggregated row.
  check(plain.rows_after == plain.rows_before + 3 && plain.plain_size == 4,
        "control: the aggregated row is appended and the plain LP solved");
  const SeedRun stopped = runSeed(profiling, true);
  std::printf("seed with an interrupt: %zu values, rows %d -> %d, %d "
              "interrupt calls, status %d\n",
              stopped.plain_size, int(stopped.rows_before),
              int(stopped.rows_after), stopped.interrupt_calls,
              int(stopped.status));
  check(stopped.rows_after == plain.rows_after,
        "the interrupt leaves the appended rows as they are");
  check(stopped.interrupt_calls > 0 && stopped.plain_size == 0,
        "an interrupt before the plain LP skips it");
  check(stopped.status == HighsModelStatus::kInterrupt,
        "the interrupt sets the status");
}

void checkRestart(HighsProfiling& profiling) {
  // x y = 0 (a complementarity pair) with x - y <= 6, x in [0, 10],
  // y in [0, 6]: the restart presolve keeps both pair members.
  HighsLp original;
  original.num_col_ = 2;
  original.num_row_ = 1;
  original.col_cost_ = {-1, 1};
  original.col_lower_ = {0, 0};
  original.col_upper_ = {10, 6};
  original.row_lower_ = {-kHighsInf};
  original.row_upper_ = {6};
  original.integrality_.assign(2, HighsVarType::kContinuous);
  original.a_matrix_.start_ = {0, 1, 2};
  original.a_matrix_.index_ = {0, 0};
  original.a_matrix_.value_ = {1, -1};
  original.setMatrixDimensions();
  original.bilevel_.pairs.emplace_back(0, 1);

  HighsOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  options.bilevel_presolve_compl_probing = false;
  options.presolve_rule_off = HighsInt{1} << kPresolveRuleProbing;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  HighsMipSolver solver(callback, options, original, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  HighsMipSolverData& data = *solver.mipdata_;
  data.getLp().setProfiling(&profiling);
  data.sd_root_.sd_plain_lp_sol = {1.0, 1.0};
  options.presolve = "on";
  data.getLp().loadModel();
  data.performRestart();
  check(solver.modelstatus_ == HighsModelStatus::kNotset &&
            solver.numCol() == 2,
        "the restart keeps both columns");
  check(data.sd_root_.sd_plain_lp_sol.empty(),
        "the restart drops the plain LP optimum");
}

}  // namespace

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IONBF, 0);
  const std::string part = argc > 1 ? argv[1] : "";
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  if (owner.initializeMultiThreading() != HighsStatus::kOk) return 1;
  HighsProfiling profiling;
  owner.initializeSingleThreadedProfiling(&profiling);
  if (part.empty() || part == "restart") checkRestart(profiling);
  if (part.empty() || part == "seed") checkSeed(profiling);
  if (part.empty() || part == "centre") checkCentre(profiling, 2.0);
  // A diagnostic, not a test: the large LP's centre without the limit.
  if (part == "centre-unlimited") checkCentre(profiling, kHighsInf);
  return beers_test::failures ? 1 : 0;
}
