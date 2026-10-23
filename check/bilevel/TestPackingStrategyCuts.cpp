// Analytic native packing-policy/precedence checks, independent of a bilevel
// enumeration oracle. The two-item follower has an explicit greedy optimum.
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include <Highs.h>
#include <bilevel/core/packing_strategy_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"

namespace packing = highs::bilevel::core::packing_strategy_cuts;
namespace util = highs::bilevel::util;
using hbs_test::check;

namespace {
util::InstanceData two_items(bool second_resource = false, double row_scale = 1.) {
  util::InstanceData d;
  d.num_primal_vars = 4; d.ul_num_primal_vars = 2; d.ll_num_primal_vars = 2;
  d.ul_num_primal_constraints = 1;
  d.ll_num_primal_constraints = second_resource ? 4 : 3;
  d.num_primal_constraints = 1 + d.ll_num_primal_constraints;
  d.constraint_sense.assign(d.num_primal_constraints, '<');
  d.constraint_sense[0] = '>';  // normalized leader row -x0-x1 >= -1
  d.primal_vars.resize(4);
  for (int i = 0; i < 4; ++i)
    d.primal_vars.add_entry(i, 0., 1., 'C', "v" + std::to_string(i));
  d.A.add_entry(0, 0, -1.); d.A.add_entry(1, 0, -1.); d.a.add_entry(0, -1.);
  d.dl.add_entry(2, 2.); d.dl.add_entry(3, 1.);
  d.du.add_entry(2, 2.); d.du.add_entry(3, 1.);
  d.D.add_entry(2, 1, row_scale); d.D.add_entry(3, 1, row_scale);
  d.b.add_entry(1, row_scale);
  d.C.add_entry(0, 2, row_scale); d.D.add_entry(2, 2, row_scale);
  d.C.add_entry(1, 3, row_scale); d.D.add_entry(3, 3, row_scale);
  d.b.add_entry(2, row_scale); d.b.add_entry(3, row_scale);
  if (second_resource) {
    d.D.add_entry(2, 4, row_scale); d.D.add_entry(3, 4, 2. * row_scale);
    d.b.add_entry(4, 1.5 * row_scale);
  }
  return d;
}

void verify_optima(const packing::PackingCut& cut, bool second_resource,
                   const std::string& label) {
  check(cut.valid, label + ": valid cut object");
  if (!cut.valid) return;
  bool valid = true;
  for (int a = 0; a <= 20; ++a)
    for (int b = 0; b <= 20; ++b) {
      const double x0 = a / 20., x1 = b / 20.;
      const double y0 = 1. - x0;
      double y1 = std::min(1. - x1, 1. - y0);
      if (second_resource) y1 = std::min(y1, (1.5 - y0) / 2.);
      valid = valid && cut.violation({x0, x1, y0, y1}) <= 1e-8;
    }
  check(valid, label + ": preserves all analytic follower optima on full box");
}
}  // namespace

int main() {
  for (double row_scale : {1e-10, 1., 1e10}) {
    const auto s = packing::detect(two_items(true, row_scale));
    check(s.ok, "strict packing detector accepts scaled genuine rows");
    if (!s.ok) continue;
    std::vector<double> q{1. + 1e-7, 1.};
    check(packing::repair_policy(s, q), "downward repair succeeds");
    check(q[0] >= 0. && q[1] >= 0. && q[0] + q[1] <= 1. &&
          q[0] + 2. * q[1] <= 1.5, "repaired baseline obeys every packing resource");
    verify_optima(packing::policy_cut(s, q), true, "diagonal packing response");
    const auto pairs = packing::precedence_cuts(s, {0., 0., 0., .75});
    check(!pairs.empty(), "strict multi-resource precedence separates wrong order");
    for (const auto& cut : pairs) {
      check(cut.violation({0., 0., 0., .75}) > .7,
            "precedence has strict wrong-order violation");
      verify_optima(cut, true, "multi-resource exchange");
    }
  }

  auto ties = two_items();
  ties.dl = util::SparseVector();
  ties.dl.add_entry(2, 1.); ties.dl.add_entry(3, 1.);
  check(packing::precedence_cuts(packing::detect(ties), {0., 0., 0., 1.}).empty(),
        "equal profit/resource ratios preserve optimistic tied choices");
  auto equality = two_items(); equality.constraint_sense[1] = '=';
  check(!packing::detect(equality).ok, "follower equality is refused");
  auto wrong_gate = two_items(); wrong_gate.C.add_entry(0, 2, 1e-12);
  check(!packing::detect(wrong_gate).ok, "near gate is refused rather than approximated");
  auto positive_lower = two_items();
  positive_lower.primal_vars.add_entry(2, .1, 1., 'C');
  check(!packing::detect(positive_lower).ok, "positive genuine follower lower bound refused");
  auto bad_partner = two_items(); bad_partner.primal_vars.add_entry(0, 0., 1.1, 'C');
  check(!packing::detect(bad_partner).ok, "gate partner outside [0,1] refused");
  auto tighter_bound = two_items(); tighter_bound.primal_vars.add_entry(2, 0., .5, 'C');
  const auto tighter = packing::detect(tighter_bound);
  check(tighter.ok && !tighter.precedence_cap[0],
        "constant upper tighter than gate disables unsafe exchange cap");
  const auto suppressed = packing::precedence_cuts(tighter, {0., 0., 0., 1.});
  bool no_unsafe_pair = true;
  for (const auto& c : suppressed) no_unsafe_pair = no_unsafe_pair && c.first != 0;
  check(no_unsafe_pair, "precedence cannot substitute a tighter constant cap by the gate");

  Highs hpr, target;
  util::hgs_init(hpr); util::hgs_init(target);
  const auto raw = two_items();
  util::ModelBuilder::hpr(hpr, raw); util::ModelBuilder::hpr(target, raw);
  unsetenv("HBS_PACKING_STRATEGY_CUTS"); unsetenv("HBS_PACKING_PRECEDENCE");
  const int rows_before = target.getNumRow();
  check(packing::add_root_cuts(target, hpr, raw, 2., 1) == 0 &&
        target.getNumRow() == rows_before, "default-off root control is inert");
  setenv("HBS_PACKING_STRATEGY_CUTS", "1", 1);
  const int added = packing::add_root_cuts(target, hpr, raw, 2., 1, 2.);
  check(added > 0 && target.getNumRow() > rows_before,
        "enabled policy gate actually delivers native rows");
  util::hgs_optimize(target);
  check(target.getModelStatus() == HighsModelStatus::kOptimal,
        "strengthened root LP remains feasible");
  const double bound = target.getObjectiveValue();
  check(bound > .6 && bound <= 1. + 1e-7,
        "policy cuts improve zero HPR bound without exceeding exact bilevel optimum one");
  unsetenv("HBS_PACKING_STRATEGY_CUTS"); unsetenv("HBS_PACKING_PRECEDENCE");
  // A leader objective rewarding the lower-priority item selects a wrong
  // follower order in the relaxation. Keep the policy gate off to prove
  // precedence alone is live (rather than counting policy rows).
  auto precedence_raw = two_items();
  precedence_raw.du = util::SparseVector();
  precedence_raw.du.add_entry(3, -1.);
  precedence_raw.primal_vars.add_entry(0, 0., 0., 'C');
  Highs precedence_hpr, precedence_target;
  util::hgs_init(precedence_hpr); util::hgs_init(precedence_target);
  util::ModelBuilder::hpr(precedence_hpr, precedence_raw);
  util::ModelBuilder::hpr(precedence_target, precedence_raw);
  precedence_target.changeColIntegrality(0, HighsVarType::kInteger);
  check(precedence_target.addComplementarityPair(1, 2) == HighsStatus::kOk,
        "annotation preservation control registers a continuous-column pair");
  const int precedence_rows = precedence_target.getNumRow();
  setenv("HBS_PACKING_PRECEDENCE", "1", 1);
  const int pair_added = packing::add_root_cuts(precedence_target, precedence_hpr,
                                               precedence_raw, 2., 1, 2.);
  check(pair_added > 0 && precedence_target.getNumRow() > precedence_rows,
        "precedence-only gate delivers rows without the policy gate");
  check(precedence_target.getLp().integrality_[0] == HighsVarType::kInteger &&
        precedence_target.getLp().bilevel_.pairs.size() == 1,
        "packing closure leaves target integrality and annotations unchanged");
  util::hgs_optimize(precedence_target);
  check(precedence_target.getModelStatus() == HighsModelStatus::kOptimal &&
        std::abs(precedence_target.getObjectiveValue() + .5) <= 1e-7,
        "precedence-only relaxation bound improves -1 to -.5");
  unsetenv("HBS_PACKING_PRECEDENCE");
  if (hbs_test::failures) return 1;
  return 0;
}
