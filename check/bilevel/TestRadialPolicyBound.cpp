#include <cmath>
#include <cstdlib>
#include <string>

#include <Highs.h>
#include <bilevel/core/radial_policy_bound.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"
namespace radial = highs::bilevel::core::radial_policy_bound;
namespace util = highs::bilevel::util;
using hbs_test::check;

namespace {
util::InstanceData make_raw(bool binary = false, double budget = 1.) {
  util::InstanceData raw;
  raw.num_primal_vars = 4;
  raw.ul_num_primal_vars = raw.ll_num_primal_vars = 2;
  raw.ul_num_primal_constraints = 1;
  raw.ll_num_primal_constraints = 4;
  raw.num_primal_constraints = 5;
  raw.constraint_sense = {'>', '<', '<', '<', '<'};
  raw.primal_vars.resize(4);
  raw.a.add_entry(0, -budget);
  raw.A.add_entry(0, 0, -1.);
  raw.A.add_entry(1, 0, -1.);
  raw.D.add_entry(2, 1, 2.); raw.D.add_entry(3, 1, 2.);
  raw.D.add_entry(2, 2, 4.); raw.D.add_entry(3, 2, 2.);
  raw.b.add_entry(1, 2.); raw.b.add_entry(2, 3.);
  for (int j = 0; j < 2; ++j) {
    raw.primal_vars.add_entry(j, 0., 1., binary ? 'B' : 'C',
                              "x" + std::to_string(j));
    raw.primal_vars.add_entry(2+j, 0., kHighsInf, 'C',
                              "y" + std::to_string(j));
    raw.C.add_entry(j, 3+j, 1.);
    raw.D.add_entry(2+j, 3+j, 1.);
    raw.b.add_entry(3+j, 1.);
    raw.du.add_entry(2+j, 1.);
    raw.dl.add_entry(2+j, 1.);
  }
  return raw;
}
}  // namespace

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

  const auto raw = make_raw();
  Highs target;
  util::hgs_init(target); util::ModelBuilder::hpr(target, raw);
  const int rows = target.getNumRow();
  unsetenv("HBS_RADIAL_POLICY_BOUND");
  const auto off = radial::add_root_bound(target, raw, 3.);
  check(!radial::enabled() && !off.enabled && off.lp_solves == 0 &&
        target.getNumRow() == rows,
        "default-off gate does no work and leaves the target unchanged");
  setenv("HBS_RADIAL_POLICY_BOUND", "1", 1);
  const auto on = radial::add_root_bound(target, raw, 3.);
  check(on.enabled && on.matched && on.valid && on.added == 1 &&
        on.branches == 3 && target.getNumRow() == rows+1,
        "complete radial coverage delivers exactly one original-primal row");
  util::hgs_optimize(target);
  check(target.getModelStatus() == HighsModelStatus::kOptimal &&
        std::abs(target.getObjectiveValue()-.75) < 1e-6,
        "delivered row raises the HPR bound to the independently known three-quarters");

  Highs partial_target;
  util::hgs_init(partial_target); util::ModelBuilder::hpr(partial_target, raw);
  radial::Settings two_branches;
  two_branches.max_lp_solves = 2;
  const auto incomplete = radial::add_root_bound(partial_target, raw, 3., two_branches);
  // The first two branch minima are1, while the uncovered last branch is3/4.
  // Using the partial minimum would therefore exclude the true optimum.
  check(!incomplete.valid && incomplete.branches == 2 && incomplete.added == 0 &&
        incomplete.lower_bound == 0. && partial_target.getNumRow() == rows,
        "an unsafe incomplete minimum cannot reach the target as a cut");
  const auto zero_wall = radial::add_root_bound(partial_target, raw, 0.);
  check(!zero_wall.valid && zero_wall.lp_solves == 0 && zero_wall.added == 0 &&
        partial_target.getNumRow() == rows,
        "zero remaining root wall allowance leaves the target untouched");

  auto mismatch = raw;
  mismatch.du.clear();
  mismatch.du.add_entry(2, 1.5); mismatch.du.add_entry(3, 1.);
  const auto refused = radial::add_root_bound(partial_target, mismatch, 3.);
  check(!refused.matched && !refused.valid && refused.added == 0 &&
        refused.lp_solves == 0 && partial_target.getNumRow() == rows,
        "nonmatching leader/follower objectives are refused before auxiliary work");

  // With binary x and budget3/2, the integer model still has optimum3/4,
  // but its continuous relaxation has value1/2. The global policy row is
  // allowed to give that weaker bound; it must not relax target types.
  const auto binary_raw = make_raw(true, 1.5);
  Highs annotated;
  util::hgs_init(annotated); util::ModelBuilder::hpr(annotated, binary_raw);
  check(annotated.addComplementarityPair(2, 3) == HighsStatus::kOk,
        "metadata control registers a pair in the original follower prefix");
  const auto types = annotated.getLp().integrality_;
  const auto pairs = annotated.getLp().bilevel_.pairs;
  const auto preserved = radial::add_root_bound(annotated, binary_raw, 3.);
  check(preserved.valid && preserved.added == 1 &&
        preserved.lower_bound >= .5-1e-6 && preserved.lower_bound <= .5+1e-9 &&
        annotated.getNumCol() == 4 && annotated.getLp().integrality_ == types &&
        pairs.size() == 1 && annotated.getLp().bilevel_.pairs.size() == 1 &&
        annotated.getLp().bilevel_.pairs[0].first == pairs[0].first &&
        annotated.getLp().bilevel_.pairs[0].second == pairs[0].second,
        "continuous policy certification preserves target integer types and pair indices");
  unsetenv("HBS_RADIAL_POLICY_BOUND");
  return hbs_test::failures ? 1 : 0;
}
