// Native aggregate exchange tests. Analytic follower optima include the
// entire tied donor face; no bilevel enumeration oracle is needed.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <set>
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
util::InstanceData three_items(double receiver_weight = 1.,
                              double receiver_profit = 2.,
                              bool gated_receiver = true,
                              double resource_scale = 1.) {
  util::InstanceData d;
  d.num_primal_vars = 6;
  d.ul_num_primal_vars = 3;
  d.ll_num_primal_vars = 3;
  d.ll_num_primal_constraints = gated_receiver ? 4 : 3;
  d.num_primal_constraints = d.ll_num_primal_constraints;
  d.constraint_sense.assign(d.num_primal_constraints, '<');
  d.primal_vars.resize(6);
  for (int j = 0; j < 6; ++j)
    d.primal_vars.add_entry(j, 0., 1., 'C', "v" + std::to_string(j));
  d.dl.add_entry(3, receiver_profit);
  d.dl.add_entry(4, 1.);
  d.dl.add_entry(5, 1.);
  d.D.add_entry(3, 0, receiver_weight * resource_scale);
  d.D.add_entry(4, 0, resource_scale);
  d.D.add_entry(5, 0, resource_scale);
  d.b.add_entry(0, resource_scale);
  int row = 1;
  for (int j = gated_receiver ? 0 : 1; j < 3; ++j, ++row) {
    d.C.add_entry(j, row, 1.);
    d.D.add_entry(3 + j, row, 1.);
    d.b.add_entry(row, 1.);
  }
  return d;
}

const packing::PackingCut* receiver_cut(
    const std::vector<packing::PackingCut>& cuts, int receiver = 0) {
  for (const auto& cut : cuts)
    if (cut.first == receiver && cut.resource == 0) return &cut;
  return nullptr;
}

void verify_tied_donor_face(const packing::PackingCut& cut) {
  bool valid = true;
  // Profit ordering fixes y_i first. Residual resource is shared arbitrarily
  // by the two equal-profit donors. A linear cut valid at both endpoints is
  // valid on the full optimal face; also check the midpoint explicitly.
  for (int a = 0; a <= 10; ++a)
    for (int b = 0; b <= 4; ++b)
      for (int c = 0; c <= 4; ++c) {
        const double xi = a / 10., xj = b / 4., xk = c / 4.;
        const double yi = 1. - xi;
        const double total = std::min(xi, 2. - xj - xk);
        const double lower = std::max(0., total - (1. - xk));
        const double upper = std::min(1. - xj, total);
        for (double yj : {lower, .5 * (lower + upper), upper})
          valid = valid && cut.violation({xi, xj, xk, yi, yj, total - yj}) <= 1e-8;
      }
  check(valid, "aggregate preserves the complete analytic tied donor face");
}
}  // namespace

int main() {
  const auto raw = three_items();
  const auto structure = packing::detect(raw);
  check(structure.ok, "three-item aggregate structure detected");
  const std::vector<double> point{.5, .5, .5, .1, .4, .4};
  check(.1 + .4 + .4 <= 1. && .4 <= .5 + .1,
        "strictness candidate satisfies packing and both individual exchange cuts");
  check(packing::precedence_cuts(structure, point).empty(),
        "all individual strict exchange cuts are satisfied");
  // The base packing polytope is a unit simplex. Its three nonzero vertices
  // give every possible maximizer of the diagonal-policy separation LP.
  // Weighted profits at x=(.5,.5,.5) are (1,.5,.5); selected profit is one.
  const double selected_profit = 2. * point[3] + point[4] + point[5];
  check(hbs_test::near(selected_profit, 1.), "selected follower profit equals diagonal-policy maximum");
  bool every_policy = true;
  for (int j = 0; j < 3; ++j) {
    std::vector<double> q(3, 0.);
    q[j] = 1.;
    const auto cut = packing::policy_cut(structure, q);
    every_policy = every_policy && cut.valid && cut.violation(point) <= 1e-8;
  }
  check(every_policy, "all diagonal packing policies hold at the strictness candidate");
  const auto aggregates = packing::aggregate_cuts(structure, point);
  const auto* cut = receiver_cut(aggregates);
  check(cut && cut->valid && cut->violation(point) > .29,
        "aggregate separates beyond complete diagonal policies plus individual cuts");
  if (cut) verify_tied_donor_face(*cut);
  for (double scale : {1e-10, 1e10}) {
    const auto scaled = packing::aggregate_cuts(
        packing::detect(three_items(1., 2., true, scale)), point);
    const auto* scaled_cut = receiver_cut(scaled);
    check(scaled_cut && scaled_cut->violation(point) > .29,
          "aggregate separation is invariant to resource-row units");
    if (scaled_cut) verify_tied_donor_face(*scaled_cut);
  }
  const std::set<std::pair<int, int>> excluded{{0, 0}};
  check(packing::aggregate_cuts(structure, point, 32, &excluded).empty(),
        "already-added receiver/resource pair is excluded before ranking");

  auto ties = three_items(1., 1.);
  check(packing::aggregate_cuts(packing::detect(ties), point).empty(),
        "equal receiver/donor profit ratios do not discard tied follower choices");
  auto tight_upper = three_items();
  tight_upper.primal_vars.add_entry(3, 0., .5, 'C');
  check(packing::aggregate_cuts(packing::detect(tight_upper), point).empty(),
        "constant receiver upper bound tighter than gate refuses unsafe aggregate");

  // Receiver capacity one exceeds this resource's possible y_i<=.5.
  // The unguarded receiver coefficient would cut off the genuine optimum;
  // clamping gives y_j+y_k<=x_i and preserves y_i=.5, y_j=y_k=0 at x=0.
  const auto clamped_structure = packing::detect(three_items(2., 4.));
  const auto clamped = packing::aggregate_cuts(clamped_structure,
                                              {.1, 0., 0., 0., .4, .4});
  const auto* clamped_cut = receiver_cut(clamped);
  check(clamped_cut && clamped_cut->violation({.1, 0., 0., 0., .4, .4}) > .69,
        "clamped aggregate still separates a genuine wrong-order point");
  if (clamped_cut)
    check(clamped_cut->violation({0., 0., 0., .5, 0., 0.}) <= 1e-8,
          "coefficient clamp preserves optimum excluded by unguarded formula");
  const auto ungated_structure = packing::detect(three_items(2., 4., false));
  check(ungated_structure.ok && ungated_structure.partner_col[0] == -1,
        "constant-cap ungated receiver is recognized");
  const auto ungated = packing::aggregate_cuts(ungated_structure,
                                              {0., 0., 0., 0., .4, .4});
  const auto* ungated_cut = receiver_cut(ungated);
  check(ungated_cut && ungated_cut->violation({0., 0., 0., 0., .4, .4}) > .79,
        "ungated resource aggregate separates dominated donor usage");
  if (ungated_cut)
    check(ungated_cut->violation({0., 0., 0., .5, 0., 0.}) <= 1e-8,
          "ungated aggregate preserves analytic receiver optimum");

  auto blocked = three_items();
  const int extra = blocked.ll_num_primal_constraints++;
  ++blocked.num_primal_constraints;
  blocked.constraint_sense.push_back('<');
  blocked.D.add_entry(3, extra, 1.);  // y_i<=0; donors do not use this resource
  check(packing::aggregate_cuts(packing::detect(blocked),
                                {0., 0., 0., 0., 1., 0.}).empty(),
        "every original resource row participates in donor certification");

  // Aggregate-only delivery control: at x=0 the follower always takes item
  // i first, so true donor usage is zero. The bare HPR maximizes donor usage
  // at one; the common-disjunction resource aggregate proves zero directly.
  auto root_raw = three_items();
  root_raw.du.add_entry(4, -1.);
  root_raw.du.add_entry(5, -1.);
  for (int j = 0; j < 3; ++j) root_raw.primal_vars.add_entry(j, 0., 0., 'C');
  Highs hpr, target;
  util::hgs_init(hpr); util::hgs_init(target);
  util::ModelBuilder::hpr(hpr, root_raw);
  util::ModelBuilder::hpr(target, root_raw);
  target.changeColIntegrality(0, HighsVarType::kInteger);
  check(target.addComplementarityPair(1, 3) == HighsStatus::kOk,
        "continuous fixed-zero member registers a live complementarity pair");
  unsetenv("HBS_PACKING_STRATEGY_CUTS");
  unsetenv("HBS_PACKING_PRECEDENCE");
  unsetenv("HBS_PACKING_AGGREGATE");
  const int rows = target.getNumRow();
  check(packing::add_root_cuts(target, hpr, root_raw, 2., 1, 2.) == 0 &&
        target.getNumRow() == rows, "default-off aggregate control leaves target unchanged");
  setenv("HBS_PACKING_AGGREGATE", "1", 1);
  const int added = packing::add_root_cuts(target, hpr, root_raw, 2., 1, 2.);
  check(added > 0 && target.getNumRow() > rows,
        "aggregate-only gate appends rows without policy or precedence gates");
  check(target.getLp().integrality_[0] == HighsVarType::kInteger &&
        target.getLp().bilevel_.pairs.size() == 1,
        "aggregate closure preserves target integrality and native annotations");
  util::hgs_optimize(target);
  check(target.getModelStatus() == HighsModelStatus::kOptimal &&
        std::abs(target.getObjectiveValue()) <= 1e-7,
        "aggregate-only closure improves donor objective -1 to analytic optimum zero");
  unsetenv("HBS_PACKING_AGGREGATE");
  return hbs_test::failures ? 1 : 0;
}
