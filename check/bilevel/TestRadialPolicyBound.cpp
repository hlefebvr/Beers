#include <cmath>
#include <bilevel/core/radial_policy_bound.h>
#include "TestUtil.hpp"
namespace radial = highs::bilevel::core::radial_policy_bound;
using hbs_test::check;
int main() {
  highs::bilevel::core::vector_price_bound::Data data;
  data.item_count = 2;
  data.p = {1.,1.};
  data.leader_rows = {{{0,1.},{1,1.}}};
  data.d = {1.};
  data.follower_rows = {{{0,2.},{1,2.}},{{0,4.},{1,2.}}};
  data.b = {2.,3.};
  radial::Settings settings;
  const auto full = radial::compute_bound(data, 3., settings);
  check(full.valid && full.branches == 3 && full.expected_branches == 3 &&
        full.lower_bound <= .75+1e-9 && full.lower_bound >= .75-1e-6,
        "radial branches certify the independent analytic optimum3/4");
  check(full.linear_lower_bound >= 1.-1e-6,
        "linear availability branch alone is stronger and cannot be used as the full minimum");
  settings.max_lp_solves = 1;
  const auto partial = radial::compute_bound(data, 3., settings);
  check(!partial.valid && partial.lower_bound == 0. && partial.branches == 1,
        "incomplete branch coverage cannot deliver the partial minimum");
  const auto stopped = radial::compute_bound(data, 0.);
  check(!stopped.valid && stopped.lp_solves == 0 && stopped.lower_bound == 0.,
        "zero wall allowance does no LP work");
  data.follower_rows[0].erase(data.follower_rows[0].begin());
  const auto sparse = radial::compute_bound(data, 3.);
  check(!sparse.valid && sparse.lp_solves == 0,
        "dense positivity is required by the finite scaling-box proof");
  return hbs_test::failures ? 1 : 0;
}
