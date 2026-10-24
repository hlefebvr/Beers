#include <cmath>
#include <bilevel/core/optimized_radial_bound.h>
#include "TestUtil.hpp"
namespace policy = highs::bilevel::core::optimized_radial_bound;
using hbs_test::check;
int main() {
  highs::bilevel::core::vector_price_bound::Data data;
  data.item_count = 2;
  data.p = {1., 1.};
  data.leader_rows = {{{0, 10.}, {1, 10.}}};
  data.d = {1.};
  data.follower_rows = {{{0, 20.}, {1, 40.}}, {{0, 40.}, {1, 20.}}};
  data.b = {20., 39.};
  // x=(.1,0), y=(.9,.05) attains19/20. The weighted policy
  // theta=(1,1/20) guarantees19/20 at every feasible leader.
  policy::Settings settings;
  settings.search_upper_bound = 1.;
  const auto full = policy::compute_bound(data, 5., settings);
  check(full.valid && full.uniform_valid && full.certified_trials > 0 &&
        full.lower_bound > .949 && full.lower_bound <= .95+1e-9 &&
        full.branches == 3 && full.expected_branches == 3 &&
        std::abs(full.uniform_lower_bound-19./29.) < 1e-6,
        "weighted policy strictly improves uniform19/29 to the independent19/20 optimum");
  auto cold_settings = settings;
  cold_settings.warm_start = false;
  const auto cold = policy::compute_bound(data, 5., cold_settings);
  check(cold.valid && cold.certified_trials > 0 &&
        cold.lower_bound > .949 && cold.lower_bound <= .95+1e-9,
        "cold and reused-basis selectors independently certify the known optimum");
  policy::Settings fallback = settings;
  fallback.max_trials = 0;
  const auto uniform = policy::compute_bound(data, 3., fallback);
  check(uniform.valid && uniform.trials == 0 && uniform.uniform_valid &&
        std::abs(uniform.lower_bound-19./29.) < 1e-6,
        "zero trial allowance retains the independently certified uniform fallback");
  settings.search_upper_bound = .1;
  const auto bad_guide = policy::compute_bound(data, 3., settings);
  check(bad_guide.valid && bad_guide.lower_bound <= .95+1e-9 &&
        bad_guide.lower_bound >= uniform.lower_bound-1e-8,
        "even an invalid heuristic ceiling cannot invalidate the global lower bound");
  const auto stopped = policy::compute_bound(data, 0.);
  check(!stopped.valid && stopped.lp_solves == 0 && stopped.lower_bound == 0.,
        "zero total wall allowance performs no selector or fallback LP work");
  return hbs_test::failures ? 1 : 0;
}
