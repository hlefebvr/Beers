// Deterministic allowances must not depend on measured preparation time.
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "beers/util/feature_controls.h"
#include "Highs.h"
#include "beers/core/heuristic_manager.h"
using beers::core::HeuristicManager;
int main() {
  // The built-in simplex is this test's reference (its solver objects'
  // own answers, clocks and clean-ups): every option set of the process
  // selects it, the routes above it are those of beers-lp as configured.
  beers::core::set_simplex_solver_process_default("highs");
  try {
    HeuristicManager a, b;
    a.padm_opts_.bnb_time_limit = b.padm_opts_.bnb_time_limit = 30;
    a.set_budget_after_preparation(1);
    b.set_budget_after_preparation(20);
    HighsCallbackOutput d;
    d.running_time = .25;
    d.synthetic_ticks = 0;
    if (a.heur_budget(15, 0, &d) != b.heur_budget(15, 0, &d))
      throw std::runtime_error("preparation wall time changed work allowance");
    if (a.heur_budget(15, 0, &d) != 15)
      throw std::runtime_error("nominal allowance changed");
    if (std::abs(a.wall_left(&d) - .75) > 1e-12 ||
        std::abs(b.wall_left(&d) - 19.75) > 1e-12)
      throw std::runtime_error("hard wall allowance did not shrink");
    a.heur_pool_ = 2;
    a.charge_heur_spent(1.25);
    if (a.heur_pool_left() != .75) throw std::runtime_error("pool not charged");
    a.charge_heur_spent(1);
    if (a.heur_pool_left() != 0)
      throw std::runtime_error("pool did not exhaust");
    std::cout << "nominal work allowance and hard deadline are independent\n";

    // INVERT work is counted apart from the update ticks (PADM adds it to
    // its work measure; docs/determinism.md, node-PADM work budget).
    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 2;
    lp.col_cost_ = {-1, -1};
    lp.col_lower_ = {0, 0};
    lp.col_upper_ = {kHighsInf, kHighsInf};
    lp.row_lower_ = {-kHighsInf, -kHighsInf};
    lp.row_upper_ = {4, 6};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 2, 4};
    lp.a_matrix_.index_ = {0, 1, 0, 1};
    lp.a_matrix_.value_ = {1, 3, 2, 1};
    if (h.passModel(lp) != HighsStatus::kOk || h.run() != HighsStatus::kOk ||
        h.getModelStatus() != HighsModelStatus::kOptimal)
      throw std::runtime_error("invert-work LP did not solve");
    const double build = h.cumulativeBuildSyntheticTick();
    if (!(build > 0))
      throw std::runtime_error("factorization work not counted");
    h.changeColBounds(0, 0, 1);
    if (h.run() != HighsStatus::kOk ||
        h.cumulativeBuildSyntheticTick() < build)
      throw std::runtime_error("factorization work not cumulative");
    std::cout << "factorization work counted: " << build << " build ticks\n";
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
