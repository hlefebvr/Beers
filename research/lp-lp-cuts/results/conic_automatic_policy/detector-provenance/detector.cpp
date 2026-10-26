// Read-only research census driver. PREPARED ONLY: do not build/run during timing.
// Link to the exact reviewed worktree libhighs. No KKT/LP model or solve call.
#include <algorithm>
#include <iostream>
#include <sstream>
#include <string>
#include <bilevel/core/critical_price_bound.h>
#include <bilevel/core/vector_price_bound.h>
#include <bilevel/data/instance_loader.h>

namespace vector_bound = highs::bilevel::core::vector_price_bound;
namespace scalar_bound = highs::bilevel::core::critical_price_bound;
namespace {
std::string clean(std::string value) {
  for (char& c : value) if (c == '\t' || c == '\r' || c == '\n') c = ' ';
  return value;
}
}
int main() {
  std::string line;
  while (std::getline(std::cin, line)) {
    std::istringstream input(line);
    std::string key, mps, aux;
    if (!std::getline(input, key, '\t') || !std::getline(input, mps, '\t') ||
        !std::getline(input, aux)) return 2;
    try {
      highs::bilevel::util::InstanceLoader loader(mps, aux);
      const auto raw = loader.get_instance_data();
      vector_bound::Settings vector_settings;
      // Census structural admission independently of producer size limits.
      vector_settings.max_items = std::max(1, raw.ll_num_primal_vars);
      vector_settings.max_resources = std::max(1, raw.ll_num_primal_constraints);
      vector_settings.max_leader_budgets = std::max(0, raw.ul_num_primal_constraints);
      vector_bound::Data data;
      std::string why;
      const bool vector_match = vector_bound::detect(raw, data, why, vector_settings);
      scalar_bound::Settings scalar_settings;
      scalar_settings.max_items = std::max(1, raw.ll_num_primal_vars);
      scalar_settings.max_leader_budgets = std::max(0, raw.ul_num_primal_constraints);
      const auto scalar_match = scalar_bound::detect(raw, scalar_settings);
      const int n = raw.ll_num_primal_vars;
      const int resources = vector_match ? int(data.follower_rows.size()) :
          (scalar_match.valid ? 1 : -1);
      const int budgets = vector_match ? int(data.leader_rows.size()) :
          (scalar_match.valid ? 1+int(scalar_match.extra_leader_weight.size()) :
           raw.ul_num_primal_constraints);
      const bool proposed_lp_lp = vector_match && n > 0 && n <= 128 &&
          resources > 5 && resources <= 32 && budgets > 1 && budgets <= 64;
      std::cout << "CONICRAW\t" << key << "\t1\t" << vector_match << '\t'
                << scalar_match.valid << '\t' << n << '\t' << resources << '\t'
                << budgets << '\t' << proposed_lp_lp << "\t0\t"
                << clean(vector_match ? "strict native multi-resource packing match" :
                    (why+"; scalar: "+scalar_match.reason)) << '\n';
    } catch (const std::exception& error) {
      std::cout << "CONICRAW\t" << key << "\t0\t0\t0\t-1\t-1\t-1\t0\t0\t"
                << clean(error.what()) << '\n';
    }
  }
}
