#include <cmath>
#include <limits>
#include <bilevel/core/radial_cglp_cuts.h>
#include "TestUtil.hpp"
namespace cuts = highs::bilevel::core::radial_cglp_cuts;
using hbs_test::check;
int main() {
  highs::bilevel::core::vector_price_bound::Data data;
  data.item_count = 2;
  data.p = {1., 1.};
  data.leader_rows = {{{0, 1.}, {1, 1.}}};
  data.d = {1.};
  data.follower_rows = {{{0, 2.}, {1, 2.}}, {{0, 4.}, {1, 2.}}};
  data.b = {2., 3.};
  // With valid U=3/4, the competitive leader region is the singleton
  // x=(0,1), i.e. availability a=(1,0). The feasible but worse x=0 has
  // follower value1 and must be separable. This is an optimality cut.
  const auto cut = cuts::separate(data, .75, {1., 1.}, 3.);
  check(cut.valid && cut.terms == 3 && cut.expected_terms == 3 &&
        cut.gamma.size() == 2 && cut.violation > 1e-6,
        "all-term disjunctive certificate separates the worse feasible leader");
  if (cut.valid && cut.gamma.size() == 2) {
    check(cut.gamma[0] >= cut.delta-1e-8,
          "the unique competitive optimum satisfies the certified row");
    check(cut.gamma[0]+cut.gamma[1] < cut.delta-1e-6,
          "the origin leader violates the row after residual repair");
  }
  const auto optimal = cuts::separate(data, .75, {1., 0.}, 3.);
  check(!optimal.valid || optimal.violation <= 1e-7,
        "a competitive optimum cannot be separated");
  const auto stopped = cuts::separate(data, .75, {1., 1.}, 0.);
  check(!stopped.valid && stopped.lp_solves == 0,
        "zero wall allowance performs no separation LP");
  const auto invalid = cuts::separate(data, std::numeric_limits<double>::infinity(),
                                     {1., 1.}, 3.);
  check(!invalid.valid && invalid.lp_solves == 0,
        "a finite valid upper bound is required");
  cuts::Settings too_small;
  too_small.max_resources = 1;
  const auto refused = cuts::separate(data, .75, {1., 1.}, 3., too_small);
  check(!refused.valid && refused.lp_solves == 0,
        "size refusal cannot deliver a partial disjunction certificate");
  data.leader_rows = {{{0, 10.}, {1, 10.}}};
  data.d = {1.};
  data.follower_rows = {{{0, 20.}, {1, 40.}}, {{0, 40.}, {1, 20.}}};
  data.b = {20., 39.};
  const double upper = std::nextafter(.95, std::numeric_limits<double>::infinity());
  const auto uniform_policy = cuts::separate(data, upper, {1., 1.}, 3.);
  check(!uniform_policy.valid || uniform_policy.violation <= 1e-7,
        "uniform radial disjunction cannot separate this stronger-policy control");
  cuts::Settings weighted;
  weighted.policy_weights = {1., .05};
  const auto weighted_cut = cuts::separate(data, upper, {1., 1.}, 3., weighted);
  check(weighted_cut.valid && weighted_cut.terms == 3 && weighted_cut.violation > 1e-6,
        "weighted radial disjunction strictly separates where the uniform policy cannot");
  if (weighted_cut.valid && weighted_cut.gamma.size() == 2)
    check(.9*weighted_cut.gamma[0]+weighted_cut.gamma[1] >= weighted_cut.delta-1e-8,
          "weighted cut preserves the independent nineteen-twentieths optimum");
  weighted.policy_weights = {1., 2.};
  const auto bad_policy = cuts::separate(data, upper, {1., 1.}, 3., weighted);
  check(!bad_policy.valid && bad_policy.lp_solves == 0,
        "out-of-box policy weights are refused before CGLP selection");
  return hbs_test::failures ? 1 : 0;
}
