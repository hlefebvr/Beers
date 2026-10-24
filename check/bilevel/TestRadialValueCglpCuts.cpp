#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

#include <Highs.h>
#include <bilevel/core/radial_value_cglp.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"

namespace cuts = highs::bilevel::core::radial_value_cglp;
namespace util = highs::bilevel::util;
using hbs_test::check;

namespace {
util::InstanceData mapped_raw(bool binary = false) {
  util::InstanceData raw;
  raw.num_primal_vars = 4;
  raw.ul_num_primal_vars = raw.ll_num_primal_vars = 2;
  raw.ul_num_primal_constraints = 1;
  raw.ll_num_primal_constraints = 4;
  raw.num_primal_constraints = 5;
  raw.constraint_sense = {'>', '<', '<', '<', '<'};
  raw.primal_vars.resize(4);
  raw.a.add_entry(0, -.1);
  raw.A.add_entry(0, 0, -1.);
  raw.A.add_entry(1, 0, -1.);
  raw.D.add_entry(2, 1, 1.);
  raw.D.add_entry(3, 1, 1.);
  raw.b.add_entry(1, 3.);
  raw.D.add_entry(2, 2, 2.);
  raw.D.add_entry(3, 2, 2.);
  raw.b.add_entry(2, 6.);
  for (int j = 0; j < 2; ++j) {
    raw.primal_vars.add_entry(j, 0., 1., binary ? 'B' : 'C', "x" + std::to_string(j));
    raw.primal_vars.add_entry(2 + j, 0., kHighsInf, 'C', "y" + std::to_string(j));
    raw.C.add_entry(1 - j, 3 + j, 1.);
    raw.D.add_entry(2 + j, 3 + j, 1.);
    raw.b.add_entry(3 + j, 1.);
    raw.du.add_entry(2 + j, double(j + 1));
    raw.dl.add_entry(2 + j, double(j + 1));
  }
  return raw;
}
}  // namespace

int main() {
  highs::bilevel::core::vector_price_bound::Data data;
  data.item_count = 1;
  data.p = {1.};
  data.leader_rows = {{{0, 1.}}};
  data.d = {.1};
  data.follower_rows = {{{0, 1.}}};
  data.b = {2.};
  cuts::Settings settings;
  settings.global_lower_bound = std::nextafter(.9, -std::numeric_limits<double>::infinity());
  // Follower value is exactly a. The leader-only cutoff a<=U=1 contains
  // a=1, but the lifted point (a,z)=(1,.9) violates a<=z. Both endpoints
  // (.9,.9) and (1,1) remain competitive feasible points.
  const auto cut = cuts::separate(data, 1., {1.}, .9, 3., settings);
  check(cut.valid && cut.terms == 2 && cut.expected_terms == 2 && cut.gamma.size() == 1 &&
        cut.beta > 1e-5 && cut.violation > .03,
        "objective lifting strictly separates a point contained in the leader-only cutoff");
  if (cut.valid && cut.gamma.size() == 1) {
    check(.9 * cut.gamma[0] + cut.beta * .9 / cut.scale >= cut.delta - 1e-8 &&
          cut.gamma[0] + cut.beta / cut.scale >= cut.delta - 1e-8,
          "both independently known competitive endpoints satisfy the all-term row");
    check(cut.availability_lower_bound <= .9 + 1e-9 && cut.availability_lower_bound > .89,
          "denominator box uses a theta-specific repaired availability certificate");
    check(cut.objective_normalization_weight > 0 && cut.objective_normalization_weight < 1,
          "objective width changes candidate normalization without entering validity");
  }
  auto unscaled = settings;
  unscaled.box_width_normalization = false;
  const auto plain_norm = cuts::separate(data, 1., {1.}, .9, 3., unscaled);
  check(plain_norm.valid && plain_norm.beta > 1e-5 && plain_norm.violation > .03 &&
        plain_norm.objective_normalization_weight == 1.,
        "unscaled normalization independently certifies the strict objective control");
  const auto feasible = cuts::separate(data, 1., {.9}, .9, 3., settings);
  check(!feasible.valid || feasible.violation <= 1e-7,
        "a competitive follower-optimal point cannot be separated");
  const auto below_floor = cuts::separate(data, 1., {1.}, 0., 3., settings);
  check(below_floor.valid && below_floor.beta > 0 && below_floor.violation > .5,
        "actual objective guidance below L is retained rather than silently raised to the floor");
  auto zero_policy = settings;
  zero_policy.policy_weights = {0.};
  const auto zero = cuts::separate(data, 1., {1.}, .9, 3., zero_policy);
  check(zero.valid && zero.availability_lower_bound == 0. && zero.violation <= 1e-7,
        "unrelated positive global floor never substitutes for a zero-policy availability bound");
  const auto no_time = cuts::separate(data, 1., {1.}, .9, 0., settings);
  check(!no_time.valid && no_time.lp_solves == 0,
        "zero wall allowance performs no CGLP work");
  auto no_iterations = settings;
  no_iterations.max_simplex_iterations = 0;
  check(!cuts::separate(data, 1., {1.}, .9, 3., no_iterations).valid,
        "zero iteration allowance cannot produce a certificate");
  auto invalid_floor = settings;
  invalid_floor.global_lower_bound = 2.;
  check(!cuts::separate(data, 1., {1.}, .9, 3., invalid_floor).valid,
        "incompatible global objective bounds are refused");
  auto invalid_policy = settings;
  invalid_policy.policy_weights = {2.};
  check(!cuts::separate(data, 1., {1.}, .9, 3., invalid_policy).valid,
        "unboxed policy weights are refused before selection");
  for (double z : {std::numeric_limits<double>::quiet_NaN(),
                   std::numeric_limits<double>::infinity(), -1.})
    check(!cuts::separate(data, 1., {1.}, z, 3., settings).valid,
          "nonfinite or negative objective guidance is refused");
  check(!cuts::separate(data, 1., {1.1}, .9, 3., settings).valid,
        "direct point availability must be finite and genuinely boxed");

  const auto raw = mapped_raw();
  highs::bilevel::core::vector_price_bound::Data detected;
  std::string reason;
  check(highs::bilevel::core::vector_price_bound::detect(raw, detected, reason) &&
        detected.leader_column == std::vector<int>({1, 0}),
        "mapping control has reversed leader partners and unequal original follower profits");
  Highs target;
  util::hgs_init(target);
  util::ModelBuilder::hpr(target, raw);
  const int rows = target.getNumRow();
  unsetenv("HBS_RADIAL_VALUE_CGLP");
  const auto off = cuts::add_root_cuts(target, raw, 3.);
  check(!off.enabled && off.seed_lp_solves == 0 && target.getNumRow() == rows,
        "default-off wrapper performs no seed or model changes");
  setenv("HBS_RADIAL_VALUE_CGLP", "1", 1);
  cuts::Settings root;
  root.global_lower_bound = std::nextafter(2.8, -std::numeric_limits<double>::infinity());
  root.annotated_probe = false;
  root.max_rounds = 1;
  const auto on = cuts::add_root_cuts(target, raw, 5., root);
  check(on.matched && on.added == 1 && on.objective_rows == 1 && on.seed_lp_solves > 0 &&
        target.getNumCol() == 4 && target.getNumRow() == rows + 1 &&
        on.source == "lp-clone-primal-objective",
        "native root wrapper captures original primal objective and appends an objective-valued row");
  if (on.added) {
    HighsLp snapshot = target.getLp();
    snapshot.a_matrix_.ensureRowwise();
    double y0 = 0, y1 = 0;
    for (HighsInt j = snapshot.a_matrix_.start_[rows]; j < snapshot.a_matrix_.start_[rows + 1]; ++j) {
      if (snapshot.a_matrix_.index_[j] == 2) y0 = snapshot.a_matrix_.value_[j];
      if (snapshot.a_matrix_.index_[j] == 3) y1 = snapshot.a_matrix_.value_[j];
    }
    check(y0 > 0 && std::abs(y1 - 2 * y0) <= 1e-8 * std::max(1., std::abs(y1)),
          "delivered original follower coefficients preserve p=(1,2) and the raw leader offset");
  }
  // The independent optimum x=(.1,0) satisfies this extra pair, so the
  // same guarded upper seed remains legitimate in the metadata control.
  check(target.addComplementarityPair(0, 1) == HighsStatus::kOk,
        "metadata control registers an original-column pair preserving the known optimum");
  const auto types = target.getLp().integrality_;
  const auto pairs = target.getLp().bilevel_.pairs;
  const auto preserved = cuts::add_root_cuts(target, raw, 5., root);
  check(preserved.matched && preserved.seed_lp_solves > 0 && preserved.cglp_solves > 0 &&
        target.getNumCol() == 4 && target.getLp().integrality_ == types &&
        target.getLp().bilevel_.pairs.size() == pairs.size() &&
        target.getLp().bilevel_.pairs[0].first == pairs[0].first &&
        target.getLp().bilevel_.pairs[0].second == pairs[0].second,
        "completed root preparation retains target types and original pair indices");
  const int after = target.getNumRow();
  const auto zero_wall = cuts::add_root_cuts(target, raw, 0., root);
  check(zero_wall.added == 0 && zero_wall.seed_lp_solves == 0 && target.getNumRow() == after &&
        target.getLp().integrality_ == types && target.getLp().bilevel_.pairs.size() == pairs.size() &&
        target.getLp().bilevel_.pairs[0].first == pairs[0].first &&
        target.getLp().bilevel_.pairs[0].second == pairs[0].second,
        "zero-work refusal preserves original target annotations and types");
  const auto binary = mapped_raw(true);
  Highs integral;
  util::hgs_init(integral);
  util::ModelBuilder::hpr(integral, binary);
  const auto integer_types = integral.getLp().integrality_;
  const int integer_rows = integral.getNumRow();
  const auto refused = cuts::add_root_cuts(integral, binary, 3., root);
  check(refused.added == 0 && refused.seed_lp_solves == 0 && integral.getNumRow() == integer_rows &&
        integral.getLp().integrality_ == integer_types,
        "integer target leaders cannot use a continuous-leader upper seed");
  unsetenv("HBS_RADIAL_VALUE_CGLP");
  return hbs_test::failures ? 1 : 0;
}
