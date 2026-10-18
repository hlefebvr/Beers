// Deterministic allowances must not depend on measured preparation time.
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "bilevel/core/heuristic_manager.h"
using highs::bilevel::core::HeuristicManager;
int main() {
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
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
