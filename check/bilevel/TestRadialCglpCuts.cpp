#include <cmath>
#include <cstdlib>
#include <limits>
#include <bilevel/core/radial_cglp_cuts.h>
#include "TestUtil.hpp"
namespace cuts = highs::bilevel::core::radial_cglp_cuts;
using hbs_test::check;
int main() {
  cuts::Settings defaults;
  check(!defaults.local_policy, "local policy selection is explicitly default off");
  unsetenv("HBS_RADIAL_CGLP_CUTS");
  unsetenv("HBS_RADIAL_VALUE_CGLP");
  unsetenv("HBS_RADIAL_LOCAL_POLICY");
  check(!cuts::local_policy_enabled(), "local policy environment gate defaults off");
  setenv("HBS_RADIAL_LOCAL_POLICY", "1", 1);
  check(!cuts::local_policy_enabled(), "local policy child flag requires the CGLP parent gate");
  setenv("HBS_RADIAL_CGLP_CUTS", "1", 1);
  check(cuts::local_policy_enabled(), "both explicit environment gates enable local selection");
  unsetenv("HBS_RADIAL_CGLP_CUTS");
  setenv("HBS_RADIAL_VALUE_CGLP", "1", 1);
  check(cuts::local_policy_enabled(), "objective-lifted CGLP is also a valid local-policy parent");
  unsetenv("HBS_RADIAL_VALUE_CGLP");
  unsetenv("HBS_RADIAL_LOCAL_POLICY");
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
  const auto no_local_time = cuts::select_local_policy(data, {1., 1.}, 0.);
  check(!no_local_time.valid && no_local_time.lp_solves == 0 && no_local_time.theta.empty(),
        "zero local selector allowance performs no follower LP and returns no policy");
  cuts::Settings no_local_iterations;
  no_local_iterations.local_policy_max_simplex_iterations = 0;
  const auto no_local_work = cuts::select_local_policy(data, {1., 1.}, 1., no_local_iterations);
  check(!no_local_work.valid && no_local_work.lp_solves == 0,
        "zero local selector iteration allowance performs no follower LP");
  const auto local = cuts::select_local_policy(data, {1., 1.}, 1.);
  check(local.valid && local.lp_solves == 1 && local.theta.size() == 2,
        "one bounded follower packing LP supplies a local boxed policy");
  if (local.valid && local.theta.size() == 2) {
    check(local.theta[0] >= 0 && local.theta[0] <= 1 &&
          local.theta[1] >= 0 && local.theta[1] <= 1,
          "local selection returns finite genuine box weights");
    // The independent root follower optimum solves y1+2y2=1 and
    // 2y1+y2=1.95: y=(29/30,1/60), value59/60 > U=.95.
    check(std::abs(local.theta[0]-29./30.) < 1e-6 &&
          std::abs(local.theta[1]-1./60.) < 1e-6,
          "strict fixture locally selects the independently known follower optimum");
    cuts::Settings selected;
    selected.policy_weights = local.theta;
    const auto local_cut = cuts::separate(data, upper, {1., 1.}, 3., selected);
    check(local_cut.valid && local_cut.terms == 3 && local_cut.violation > 1e-6,
          "locally selected radial policy separates where the uniform policy cannot");
    if (local_cut.valid && local_cut.gamma.size() == 2)
      check(.9*local_cut.gamma[0]+local_cut.gamma[1] >= local_cut.delta-1e-8,
            "local policy cut preserves the independent nineteen-twentieths optimum");
  }
  const auto zero_availability = cuts::select_local_policy(data, {0., 1.}, 1.);
  check(zero_availability.valid && zero_availability.theta.size() == 2 &&
        zero_availability.theta[0] == 0. && std::isfinite(zero_availability.theta[1]) &&
        zero_availability.theta[1] >= 0 && zero_availability.theta[1] <= 1,
        "zero availability produces exact zero weight without division");
  return hbs_test::failures ? 1 : 0;
}
