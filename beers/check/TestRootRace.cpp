/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/// @file TestRootRace.cpp
/// @brief The root LP race on an LP object of its own, as the
///        strong-duality block's first root LP uses it
///        (HighsLpRelaxation::raceLp, sdBlockLpRaceAnswer), with a grace of
///        zero so that the lanes start whatever the machine's speed.
///
///  lane     the dual waits for the race to be decided and then reports an
///           interrupted solve with some work done (as a dual stopped by the
///           flag does): the lane's basis is installed on the caller's LP
///           object and re-solved warm, the result is optimal with the
///           reference objective, the basis is valid, and the credited work
///           and iterations are not below the dual's.
///  EF       an extended-formulation-shaped LP (presolve on, as the block
///           solves it) raced with a dual stopped by the lane's win: the
///           lane's basis is installed on the EF's own object, the re-solve
///           is optimal at the cold objective, the row aggregated from its
///           duals (the block's aggregation and cap) is valid and gives the
///           same bound as the row from a cold solve, and the dual's work
///           and iterations are credited.
///  EF late  the same LP with a dual that reaches its optimum after the
///           lane's win: its answer and duals stand, no basis installed.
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
#include "beers/mip/SdRootAggregate.h"
#include "mip/HighsLpRelaxation.h"

using namespace beers::mip;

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
  bool installed = false;
  const LpSolveResult answer = sdBlockLpRaceAnswer(
      first, race, "test", kHighsInf, log_options, /*verbose=*/false,
      /*clean_resolve_only=*/false, errored, installed);
  check(installed == !late,
        tag + (late ? ": no lane basis installed" : ": the lane basis is installed"));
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


// An extended-formulation-shaped LP as the strong-duality block builds it:
// base columns w (a box) and one base row, then the free zero-cost z
// columns, then the block: lin_sd  base'w + z_1 + z_2 >= 3  and two facets
// per link  z_p + G'w <= up.
struct EfData {
  HighsInt n = 4, nl = 2, nrow_base = 1;
  std::vector<double> lower = {0.0, -1.0, 0.0, 0.0};
  std::vector<double> upper = {4.0, 2.0, 3.0, 5.0};
  std::vector<std::vector<HighsInt>> idx = {
      {0, 1, 3, 4, 5}, {4, 1, 2}, {4, 1, 2}, {5, 0, 3}, {5, 0, 3}};
  std::vector<std::vector<double>> val = {{2.0, -1.0, 1.0, 1.0, 1.0},
                                          {1.0, -1.5, 2.0},
                                          {1.0, 1.0, -1.0},
                                          {1.0, 1.0, -0.5},
                                          {1.0, -1.0, 1.0}};
  std::vector<double> lo = {3.0, -kHighsInf, -kHighsInf, -kHighsInf,
                            -kHighsInf};
  std::vector<double> up = {kHighsInf, 4.0, 2.0, -1.0, 1.0};
  std::vector<double> cost = {1.0, -1.0, -1.0, 1.0};
};

HighsLp makeEf(const EfData& e) {
  HighsLp lp;
  const HighsInt nc = e.n + e.nl;
  lp.num_col_ = nc;
  lp.col_cost_.assign(nc, 0.0);
  lp.col_lower_.assign(nc, -kHighsInf);
  lp.col_upper_.assign(nc, kHighsInf);
  for (HighsInt j = 0; j < e.n; ++j) {
    lp.col_cost_[j] = e.cost[j];
    lp.col_lower_[j] = e.lower[j];
    lp.col_upper_[j] = e.upper[j];
  }
  // rows: the base row  w0 + w1 + w2 + w3 <= 8, then the block
  std::vector<std::vector<HighsInt>> ri = {{0, 1, 2, 3}};
  std::vector<std::vector<double>> rv = {{1.0, 1.0, 1.0, 1.0}};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {8.0};
  for (size_t r = 0; r < e.idx.size(); ++r) {
    ri.push_back(e.idx[r]);
    rv.push_back(e.val[r]);
    lp.row_lower_.push_back(e.lo[r]);
    lp.row_upper_.push_back(e.up[r]);
  }
  lp.num_row_ = (HighsInt)ri.size();
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.num_col_ = nc;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_.assign(1, 0);
  lp.a_matrix_.index_.clear();
  lp.a_matrix_.value_.clear();
  for (size_t r = 0; r < ri.size(); ++r) {
    lp.a_matrix_.index_.insert(lp.a_matrix_.index_.end(), ri[r].begin(),
                               ri[r].end());
    lp.a_matrix_.value_.insert(lp.a_matrix_.value_.end(), rv[r].begin(),
                               rv[r].end());
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  lp.a_matrix_.ensureColwise();
  return lp;
}

// min cost'w over the box, the base row and one aggregated row.
double boundWithRow(const EfData& e, const std::vector<HighsInt>& inds,
                    const std::vector<double>& vals, double rhs, bool& ok) {
  Highs h;
  h.setOptionValue("output_flag", false);
  for (HighsInt j = 0; j < e.n; ++j)
    h.addCol(e.cost[j], e.lower[j], e.upper[j], 0, nullptr, nullptr);
  const std::vector<HighsInt> bi = {0, 1, 2, 3};
  const std::vector<double> bv = {1.0, 1.0, 1.0, 1.0};
  h.addRow(-kHighsInf, 8.0, 4, bi.data(), bv.data());
  h.addRow(rhs, kHighsInf, (HighsInt)inds.size(), inds.data(), vals.data());
  h.run();
  ok = h.getModelStatus() == HighsModelStatus::kOptimal;
  return h.getInfo().objective_function_value;
}

bool rowFrom(const EfData& e, const std::vector<double>& duals,
             std::vector<HighsInt>& inds, std::vector<double>& vals,
             double& rhs) {
  HighsLogOptions log_options;
  // The block's cap: the MIP feasibility tolerance (its default here).
  return sdAggregateExtendedFormulationRow(
      log_options, e.idx, e.val, e.lo, e.up, e.n, e.nl, e.nrow_base, duals,
      e.lower, e.upper, HighsOptions().mip_feasibility_tolerance, inds, vals,
      rhs);
}

// The extended formulation raced as the block races it, with a grace of 0.
// With a dual stopped by the lane's win, the lane's basis is installed on
// the EF's own object and re-solved warm (a clean re-solve, as the block
// requires); the row aggregated from those duals is valid and bounds as the
// row from a cold solve does (the same LP optimum), and the credited work
// and iterations are not below the dual's.  With a dual that reaches its
// optimum after the lane's win (late), its answer and duals stand and no
// basis is installed.
void runEfCase(bool late) {
  const std::string tag = late ? "EF late" : "EF";
  HighsOptions options;
  options.output_flag = std::getenv("BEERS_VERBOSE") != nullptr;
  options.log_to_console = options.output_flag;
  options.threads = 2;
  HighsTimer timer;
  timer.start();
  const EfData e;
  const HighsLp lp = makeEf(e);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOn;
  settings.threads = LpThreads::kSerial;

  BeersObjectLp cold;
  cold.setUpRouted(options);
  LpSolveResult cold_result;
  check(cold.configure(settings) != LpReturn::kError &&
            cold.loadLp(lp) == LpReturn::kOk &&
            cold.solve(LpSolveRequest(), cold_result) == LpReturn::kOk &&
            cold_result.status == LpStatus::kOptimal,
        tag + ": the cold solve is optimal");
  std::vector<HighsInt> cold_inds;
  std::vector<double> cold_vals;
  double cold_rhs = 0.0;
  const bool cold_row =
      rowFrom(e, cold.rowDuals(), cold_inds, cold_vals, cold_rhs);
  check(cold_row, tag + ": the cold solve gives an aggregated row");

  BeersObjectLp ef;
  ef.setUpRouted(options);
  check(ef.configure(settings) != LpReturn::kError &&
            ef.loadLp(lp) == LpReturn::kOk,
        tag + ": the EF is loaded");
  bool decided = false;
  const HighsLpRelaxation::RaceOutcome race = HighsLpRelaxation::raceLp(
      options, timer, kLpHintBilevelRoot | kLpHintMipTree, ef.highs().getLp(),
      settings, kHighsInf,
      [&](const std::atomic<bool>* stop) {
        decided = waitForDecision(stop);
        LpSolveResult result;
        if (late) {
          if (ef.solve(LpSolveRequest(), result) != LpReturn::kOk)
            result.call_status = LpReturn::kError;
          return result;
        }
        result.status = LpStatus::kInterrupted;
        result.simplex_iterations = 3;
        result.work = 4321.0;
        return result;
      },
      "EF", "dual simplex", /*grace=*/0.0);
  check(decided && race.winner > 0,
        tag + ": a lane won (" + race.lane_name + ")");
  bool errored = false;
  HighsLogOptions log_options;
  bool installed = false;
  const LpSolveResult answer = sdBlockLpRaceAnswer(
      ef, race, "EF", kHighsInf, log_options, /*verbose=*/false,
      /*clean_resolve_only=*/true, errored, installed);
  check(installed == !late, tag + (late ? ": the dual's answer stands"
                                        : ": the lane basis is installed"));
  if (late)
    check(answer.simplex_iterations == race.dual_result.simplex_iterations &&
              answer.work == race.dual_result.work,
          tag + ": the dual's iterations and work are the answer's");
  else
    check(answer.simplex_iterations >= 3,
          tag + ": the dual's iterations are credited");
  check(!errored && answer.status == LpStatus::kOptimal &&
            std::fabs(answer.objective - cold_result.objective) <= 1e-9,
        tag + ": the EF is optimal at the cold objective after the race");
  check(ef.highs().basisValid(), tag + ": the EF's basis is valid");
  check(answer.work >= race.dual_result.work &&
            (late || answer.work >= 4321.0),
        tag + ": the credited work is not below the dual's work");
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs = 0.0;
  const bool lane_row = rowFrom(e, ef.rowDuals(), inds, vals, rhs);
  check(lane_row, tag + ": the lane's basis gives an aggregated row");
  if (cold_row && lane_row) {
    bool ok_cold = false, ok_lane = false;
    const double v_cold =
        boundWithRow(e, cold_inds, cold_vals, cold_rhs, ok_cold);
    const double v_lane = boundWithRow(e, inds, vals, rhs, ok_lane);
    check(ok_cold && ok_lane &&
              std::fabs(v_cold - cold_result.objective) <= 1e-7 &&
              std::fabs(v_lane - cold_result.objective) <= 1e-7,
          tag + ": both rows bound as the EF (" + std::to_string(v_lane) +
              ", " + std::to_string(v_cold) + ", EF " +
              std::to_string(cold_result.objective) + ")");
  }
}

}  // namespace

int main() {
  runCase(/*late=*/false);
  runCase(/*late=*/true);
  runEfCase(/*late=*/false);
  runEfCase(/*late=*/true);
  std::printf("%s\n", g_failures ? "FAILED" : "PASS");
  return g_failures ? 1 : 0;
}
