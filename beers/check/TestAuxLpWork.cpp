// The auxiliary-LP clock (HighsLpWork::kAuxiliary, make_aux_lp):
// an LP that presolve reduces to empty books its presolve and postsolve
// work, an unmarked backend keeps the synthetic ticks only, a work limit
// stops the presolve itself (also when that leaves rows but no columns),
// without presolve the scans are booked, and every model load, addRows and
// addCols books its entries and its call.
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

#include "beers/core/feature_controls.h"
#include "Highs.h"
#include "beers/data/aux_lp.h"
#include "beers/lp_iface/HighsLpBackend.h"

namespace util = beers::util;

static void check(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}

// n / 2 rows x_i + 2 y_i <= 1 + i % 3, every column in one row only, costs
// -(1 + i % 7) and -(2 + i % 5), 0 <= x, y <= 1: presolve removes it all
// (column singletons), the simplex needs about one pivot per row.
static HighsLp model(int n) {
  const int rows = n / 2;
  HighsLp lp;
  lp.num_col_ = 2 * rows;
  lp.num_row_ = rows;
  lp.col_cost_.resize(2 * rows);
  for (int i = 0; i < rows; ++i) {
    lp.col_cost_[2 * i] = -(1.0 + i % 7);
    lp.col_cost_[2 * i + 1] = -(2.0 + i % 5);
  }
  lp.col_lower_.assign(2 * rows, 0);
  lp.col_upper_.assign(2 * rows, 1);
  lp.row_lower_.assign(rows, -kHighsInf);
  lp.row_upper_.resize(rows);
  for (int i = 0; i < rows; ++i) lp.row_upper_[i] = 1.0 + i % 3;
  auto& a = lp.a_matrix_;
  a.format_ = MatrixFormat::kColwise;
  a.num_col_ = 2 * rows;
  a.num_row_ = rows;
  a.start_.assign(1, 0);
  for (int i = 0; i < rows; ++i)
    for (int k = 0; k < 2; ++k) {
      a.index_.push_back(i);
      a.value_.push_back(k == 0 ? 1.0 : 2.0);
      a.start_.push_back(a.index_.size());
    }
  return lp;
}

static std::unique_ptr<LpSolverInterface> make(bool aux, bool presolve_off,
                                               int n) {
  std::unique_ptr<LpSolverInterface> lp =
      util::make_aux_lp(util::aux_lp_settings(1, presolve_off));
  check(lp != nullptr, "make_aux_lp failed");
  HighsLpBackend* backend = HighsLpBackend::from(lp.get());
  check(backend != nullptr, "not the HiGHS backend");
  check(backend->workAccounting() == HighsLpWork::kAuxiliary,
        "make_aux_lp did not mark the LP auxiliary");
  if (!aux) backend->setWorkAccounting(HighsLpWork::kTicks);
  check(util::aux_lp_load(*lp, model(n)) != LpReturn::kError, "load failed");
  return lp;
}

int main() {
  // The built-in simplex is this test's reference (its solver objects'
  // own answers, clocks and clean-ups): every option set of the process
  // selects it, the routes above it are those of beers-lp as configured.
  beers::core::set_simplex_solver_process_default("highs");
  try {
    const int n = 20000;
    LpSolveRequest request;
    request.start = LpStart::kCold;
    request.presolve = LpToggle::kOn;

    // Presolve on: the auxiliary LP books presolve work; the unmarked
    // control books exactly its synthetic ticks.
    auto aux = make(true, false, n);
    auto plain = make(false, false, n);
    LpSolveResult ra, rp;
    check(aux->solve(request, ra) != LpReturn::kError, "aux solve failed");
    check(plain->solve(request, rp) != LpReturn::kError, "plain solve failed");
    check(ra.status == LpStatus::kOptimal && rp.status == LpStatus::kOptimal,
          "presolved solves not optimal");
    check(std::fabs(ra.objective - rp.objective) <= 1e-6 * (1 + std::fabs(rp.objective)),
          "objectives differ");
    const Highs& ha = HighsLpBackend::from(aux.get())->highs();
    const Highs& hp = HighsLpBackend::from(plain.get())->highs();
    check(ha.getModelPresolveStatus() == HighsPresolveStatus::kReducedToEmpty,
          "the test LP is not reduced to empty");
    check(ha.cumulativePresolveWork() >= 3.0 * n, "presolve work not counted");
    check(std::fabs(plain->effort() - hp.cumulativeSyntheticTick()) <= 1e-9,
          "unmarked backend charged more than its ticks");
    const double expect =
        ha.cumulativeSyntheticTick() +
        HighsLpBackend::kAuxTicksPerScanEntry * ha.cumulativeScanWork() +
        HighsLpBackend::kAuxTicksPerPresolveWork * ha.cumulativePresolveWork() +
        HighsLpBackend::kAuxTicksPerPostsolveWork * ha.cumulativePostsolveWork() +
        HighsLpBackend::from(aux.get())->loadWork();
    check(std::fabs(aux->effort() - expect) <= 1e-6 * expect,
          "aux effort is not ticks + scan + presolve + postsolve + load");
    // the load: n / 2 rows, n columns, n nonzeros, one call
    const double load_expect =
        HighsLpBackend::kAuxTicksPerLoadEntry * (n / 2 + n + n) +
        HighsLpBackend::kAuxTicksPerLoadCall;
    check(std::fabs(HighsLpBackend::from(aux.get())->loadWork() - load_expect) <=
              1e-9 * load_expect,
          "the model load is not booked as entries + one call");
    check(HighsLpBackend::from(plain.get())->loadWork() == 0,
          "unmarked backend booked its load");
    check(aux->effort() >= plain->effort() +
              HighsLpBackend::kAuxTicksPerPresolveWork * 2.0 * n,
          "aux effort does not include the presolve");
    std::cout << "presolve on: aux effort " << aux->effort() << " (presolve "
              << ha.cumulativePresolveWork() << ", postsolve "
              << ha.cumulativePostsolveWork() << "), plain " << plain->effort()
              << ", iterations " << ra.simplex_iterations << "\n";

    // A work limit below the presolve's work stops the presolve itself.
    auto lim = make(true, false, n);
    LpSolveRequest limited = request;
    // the fixed part (n nonzeros + 4 per row and column), the load's n
    // links and a quarter of the n unlinks the full presolve makes
    const double load_work =
        HighsLpBackend::kAuxTicksPerPresolveWork * (n + 4.0 * 1.5 * n + 1.25 * n);
    limited.work_limit = load_work;
    LpSolveResult rl;
    lim->solve(limited, rl);
    const Highs& hl = HighsLpBackend::from(lim.get())->highs();
    check(rl.status == LpStatus::kWorkLimit,
          "work-limited presolve did not stop on work (status " +
              std::to_string(int(rl.status)) + ")");
    const double fixed = n + 4.0 * 1.5 * n;  // what every run books up front
    check(hl.cumulativePresolveWork() - fixed <
              0.75 * (ha.cumulativePresolveWork() - fixed),
          "the presolve was not cut short");
    check(hl.getModelPresolveStatus() != HighsPresolveStatus::kReducedToEmpty,
          "the work-limited presolve still reduced to empty");
    std::cout << "work limit " << limited.work_limit << ": status work limit, "
              << "presolve " << hl.cumulativePresolveWork() << " of "
              << ha.cumulativePresolveWork() << ", effort " << lim->effort()
              << "\n";

    // A presolve stopped by its work limit right after its first reduction
    // (the row singleton 2x = 0 fixes and removes the only column, four
    // rows remain) is not a reduction to empty: the original LP is solved,
    // with the unlimited solve's status and objective.
    {
      HighsLp one;
      one.num_col_ = 1;
      one.num_row_ = 5;
      one.col_cost_ = {0};
      one.col_lower_ = {0};
      one.col_upper_ = {kHighsInf};
      one.row_lower_ = {0, -kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf};
      one.row_upper_ = {0, 3, 5, 3, 4};
      one.a_matrix_.format_ = MatrixFormat::kColwise;
      one.a_matrix_.num_col_ = 1;
      one.a_matrix_.num_row_ = 5;
      one.a_matrix_.start_ = {0, 5};
      one.a_matrix_.index_ = {0, 1, 2, 3, 4};
      one.a_matrix_.value_ = {2, 3, 1, 3, 1};
      Highs stopped, unlimited;
      stopped.setOptionValue("output_flag", false);
      unlimited.setOptionValue("output_flag", false);
      stopped.passModel(one);
      unlimited.passModel(one);
      stopped.setPresolveWorkLimit(0);
      stopped.run();
      unlimited.run();
      check(stopped.getModelPresolveStatus() ==
                HighsPresolveStatus::kNotPresolved,
            "the stop after the first reduction did not fall back to the "
            "original LP");
      check(unlimited.getModelPresolveStatus() !=
                HighsPresolveStatus::kNotPresolved,
            "the unlimited solve did not presolve");
      check(stopped.getModelStatus() == unlimited.getModelStatus() &&
                stopped.getModelStatus() == HighsModelStatus::kOptimal,
            "the edit-limit stop changed the model status");
      check(std::fabs(stopped.getInfo().objective_function_value -
                      unlimited.getInfo().objective_function_value) <= 1e-9,
            "the edit-limit stop changed the objective");
      std::cout << "work limit 0, one column: status "
                << stopped.modelStatusToString(stopped.getModelStatus())
                << ", objective " << stopped.getInfo().objective_function_value
                << " (unlimited "
                << unlimited.getInfo().objective_function_value << ")\n";
    }

    // Presolve off: the scans are booked on top of the ticks.
    LpSolveRequest off = request;
    off.presolve = LpToggle::kOff;
    auto aux0 = make(true, true, n);
    LpSolveResult r0;
    check(aux0->solve(off, r0) != LpReturn::kError &&
              r0.status == LpStatus::kOptimal,
          "unpresolved solve failed");
    const Highs& h0 = HighsLpBackend::from(aux0.get())->highs();
    check(h0.cumulativePresolveWork() == 0, "presolve counted without presolve");
    check(h0.cumulativeScanWork() > 0 &&
              aux0->effort() > h0.cumulativeSyntheticTick(),
          "scan work not booked");
    std::cout << "presolve off: effort " << aux0->effort() << " ticks "
              << h0.cumulativeSyntheticTick() << " scan "
              << h0.cumulativeScanWork() << "\n";

    // Row and column adds book their entries and one call each, and only
    // between solves: a solve's own work is unchanged by them.
    auto built = util::make_aux_lp(util::aux_lp_settings(1, true));
    check(built != nullptr, "make_aux_lp failed");
    const double e0 = built->effort();
    check(e0 == 0, "a fresh auxiliary LP has effort");
    util::aux_lp_add_vars(*built, 3, {0, 0, 0}, {1, 1, 1});
    const int idx[3] = {0, 1, 2};
    const double val[3] = {1, 1, 1};
    util::aux_lp_add_constr(*built, 3, idx, val, '<', 2);
    const double adds_expect =
        HighsLpBackend::kAuxTicksPerLoadEntry * (3 + 1 + 3) +
        2 * HighsLpBackend::kAuxTicksPerLoadCall;
    check(std::fabs(built->effort() - adds_expect) <= 1e-9 * adds_expect,
          "addCols + addRows are not booked as entries + calls");
    std::cout << "adds: effort " << built->effort() << "\n";
  } catch (const std::exception& e) {
    std::cerr << "FAIL: " << e.what() << "\n";
    return 1;
  }
  std::cout << "PASS\n";
  return 0;
}
