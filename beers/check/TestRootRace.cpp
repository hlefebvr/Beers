/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/// @file TestRootRace.cpp
/// @brief The root LP race on an LP object of its own, as the
///        strong-duality block's first root LP uses it
///        (HighsLpRelaxation::raceLp, sdFirstLpRaceAnswer), with a grace of
///        zero so that the lanes start whatever the machine's speed.
///
///  lane     the dual waits for the race to be decided and then reports an
///           interrupted solve with some work done (as a dual stopped by the
///           flag does): the lane's basis is installed on the caller's LP
///           object and re-solved warm, the result is optimal with the
///           reference objective, the basis is valid, and the credited work
///           and iterations are not below the dual's.
///  late     the dual waits for the race to be decided and then solves to
///           its optimum without the flag: a lane won, but the dual's answer
///           stands and no basis is installed.
///
/// @author  Thomas Kleinert

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "Highs.h"
#include "beers/mip/HighsSdRootAggregate.h"
#include "mip/HighsLpRelaxation.h"

namespace {

int g_failures = 0;

void check(bool ok, const std::string& what) {
  std::printf("%s: %s\n", ok ? "ok" : "FAIL", what.c_str());
  if (!ok) ++g_failures;
}

// A feasible, bounded LP with enough rows that the dual simplex takes a few
// dozen pivots: min c'x, A x <= b, 0 <= x <= 10, c < 0.
HighsLp makeLp() {
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const HighsInt n = 80, m = 60;
  HighsLp lp;
  lp.num_col_ = n;
  lp.num_row_ = m;
  lp.col_cost_.resize(n);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 10.0);
  for (HighsInt j = 0; j < n; ++j) lp.col_cost_[j] = -1.0 - u(rng);
  lp.row_lower_.assign(m, -kHighsInf);
  lp.row_upper_.resize(m);
  for (HighsInt i = 0; i < m; ++i) lp.row_upper_[i] = 20.0 + 10.0 * u(rng);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = n;
  lp.a_matrix_.num_row_ = m;
  lp.a_matrix_.start_.assign(1, 0);
  lp.a_matrix_.index_.clear();
  lp.a_matrix_.value_.clear();
  for (HighsInt j = 0; j < n; ++j) {
    for (HighsInt i = 0; i < m; ++i)
      if (u(rng) < 0.3) {
        lp.a_matrix_.index_.push_back(i);
        lp.a_matrix_.value_.push_back(0.1 + u(rng));
      }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  return lp;
}

double referenceObjective(const HighsLp& lp) {
  Highs h;
  h.setOptionValue("output_flag", false);
  h.passModel(lp);
  h.run();
  return h.getInfo().objective_function_value;
}

// Waits until the race is decided (the stop flag is raised when a lane
// wins), at most 60 s.
bool waitForDecision(const std::atomic<bool>* stop) {
  const auto end = std::chrono::steady_clock::now() + std::chrono::seconds(60);
  while (stop && !stop->load()) {
    if (std::chrono::steady_clock::now() > end) return false;
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
  }
  return stop != nullptr;
}

void runCase(bool late) {
  const std::string tag = late ? "late" : "lane";
  HighsOptions options;
  options.output_flag = std::getenv("BEERS_VERBOSE") != nullptr;
  options.log_to_console = options.output_flag;
  options.threads = 2;
  HighsTimer timer;
  timer.start();
  const HighsLp lp = makeLp();
  const double ref = referenceObjective(lp);

  BeersObjectLp first;
  first.setUpRouted(options);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  check(first.configure(settings) != LpReturn::kError &&
            first.loadLp(lp) == LpReturn::kOk,
        tag + ": the caller's LP is loaded");
  LpSolveRequest request;
  request.hints = kLpHintColdStart;

  bool decided = false;
  const HighsLpRelaxation::RaceOutcome race = HighsLpRelaxation::raceLp(
      options, timer, kLpHintBilevelRoot | kLpHintMipTree,
      first.highs().getLp(), settings, kHighsInf,
      [&](const std::atomic<bool>* stop) {
        decided = waitForDecision(stop);
        LpSolveResult result;
        if (!late) {
          // A dual stopped by the lane's win, with some work behind it.
          result.status = LpStatus::kInterrupted;
          result.simplex_iterations = 7;
          result.work = 12345.0;
          return result;
        }
        if (first.solve(request, result) == LpReturn::kError)
          result.call_status = LpReturn::kError;
        return result;
      },
      "test", "dual simplex", /*grace=*/0.0);
  check(decided, tag + ": the lanes started and the race was decided");
  check(race.raced && race.lanes_started, tag + ": the race armed and ran");
  check(race.winner > 0, tag + ": a lane won (winner " +
                             std::to_string(race.winner) + ", " +
                             race.lane_name + ")");

  bool errored = false;
  HighsLogOptions log_options;
  const LpSolveResult answer = sdFirstLpRaceAnswer(
      first, race, kHighsInf, log_options, /*verbose=*/false, errored);
  check(!errored && answer.status == LpStatus::kOptimal,
        tag + ": the first LP is optimal after the race");
  check(std::fabs(answer.objective - ref) <= 1e-7 * std::max(1.0, std::fabs(ref)),
        tag + ": the reference objective (" + std::to_string(answer.objective) +
            " vs " + std::to_string(ref) + ")");
  check(first.highs().basisValid(), tag + ": the caller's basis is valid");
  check(answer.work >= race.dual_result.work,
        tag + ": the credited work is not below the dual's work (" +
            std::to_string(answer.work) + " >= " +
            std::to_string(race.dual_result.work) + ")");
  if (late) {
    check(race.dual_result.status == LpStatus::kOptimal &&
              answer.simplex_iterations == race.dual_result.simplex_iterations,
          tag + ": the dual's answer stands (no lane basis installed)");
  } else {
    check(answer.work >= 12345.0,
          tag + ": the dual's work is credited after a lane win");
    check(answer.simplex_iterations >= 7,
          tag + ": the dual's iterations are credited after a lane win");
  }
}

}  // namespace

int main() {
  runCase(/*late=*/false);
  runCase(/*late=*/true);
  std::printf("%s\n", g_failures ? "FAILED" : "PASS");
  return g_failures ? 1 : 0;
}
