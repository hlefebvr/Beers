#include <cmath>
#include <cstdlib>
#include <string>

#include <Highs.h>
#include <bilevel/core/radial_policy_bound.h>
#include <bilevel/core/radial_profit_cut.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"
namespace radial = highs::bilevel::core::radial_policy_bound;
namespace profit_cut = highs::bilevel::core::radial_profit_cut;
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

util::InstanceData companion_raw(bool binary = false) {
  util::InstanceData raw;
  constexpr int n = 2, resources = 6, budgets = 2;
  raw.ul_num_primal_vars = raw.ll_num_primal_vars = n;
  raw.num_primal_vars = 2*n;
  raw.ul_num_primal_constraints = budgets;
  raw.ll_num_primal_constraints = resources+n;
  raw.num_primal_constraints = budgets+resources+n;
  raw.constraint_sense.assign(raw.num_primal_constraints, '<');
  raw.primal_vars.resize(2*n);
  for (int r = 0; r < budgets; ++r) {
    raw.constraint_sense[r] = '>'; raw.a.add_entry(r, -.5);
    for (int j = 0; j < n; ++j) raw.A.add_entry(j, r, -1.);
  }
  for (int r = 0; r < resources; ++r) {
    const int row = budgets+r;
    raw.D.add_entry(n, row, r%2 ? 4. : 2.);
    raw.D.add_entry(n+1, row, 2.);
    raw.b.add_entry(row, r%2 ? 3. : 2.);
  }
  for (int j = 0; j < n; ++j) {
    raw.primal_vars.add_entry(j, 0., 1., binary ? 'B' : 'C', "cx"+std::to_string(j));
    raw.primal_vars.add_entry(n+j, 0., kHighsInf, 'C', "cy"+std::to_string(j));
    raw.du.add_entry(n+j, 1.); raw.dl.add_entry(n+j, 1.);
    const int gate = budgets+resources+j;
    raw.C.add_entry(j, gate, 1.); raw.D.add_entry(n+j, gate, 1.); raw.b.add_entry(gate, 1.);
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

  Highs deferred;
  util::hgs_init(deferred); util::ModelBuilder::hpr(deferred, raw);
  check(deferred.changeObjectiveOffset(2.25) == HighsStatus::kOk,
        "deferred binding control has a genuine nonzero original offset");
  radial::Settings late;
  late.deferred_delivery = true;
  const auto queued = radial::add_root_bound(deferred, raw, 3., late);
  const auto& scalar = deferred.getLp().bilevel_.deferred_objective_floor;
  check(queued.valid && queued.queued == 1 && queued.added == 0 &&
        deferred.getNumRow() == rows && scalar.enabled &&
        scalar.lower <= 3. && scalar.lower > 3.-1e-8 &&
        scalar.original_offset == 2.25 && scalar.original_cost == deferred.getLp().col_cost_,
        "late binding registers the full objective floor without an early row");
  check(deferred.getLp().bilevel_.empty(),
        "a deferred scalar alone does not enable bilevel or MIP routing");
  util::hgs_optimize(deferred);
  check(deferred.getModelStatus() == HighsModelStatus::kOptimal &&
        std::abs(deferred.getObjectiveValue()-2.25) < 1e-8,
        "pure LP ignores the deferred scalar and retains its original relaxation bound");
  check(deferred.clearDeferredObjectiveFloor() == HighsStatus::kOk &&
        !deferred.getLp().bilevel_.deferred_objective_floor.enabled,
        "clearing deferred metadata leaves the ordinary model intact");
  Highs changed_objective;
  util::hgs_init(changed_objective); util::ModelBuilder::hpr(changed_objective, raw);
  changed_objective.changeColCost(raw.ul_num_primal_vars, 2.);
  const auto changed = radial::add_root_bound(changed_objective, raw, 3., late);
  check(changed.valid && !changed.queued && !changed.added &&
        changed_objective.getNumRow() == rows &&
        !changed_objective.getLp().bilevel_.deferred_objective_floor.enabled,
        "a differing target objective cannot inherit the profit certificate as its scalar floor");
  Highs scaled_target;
  util::hgs_init(scaled_target); util::ModelBuilder::hpr(scaled_target, raw);
  scaled_target.setOptionValue("user_objective_scale", 1);
  const auto scaled = radial::add_root_bound(scaled_target, raw, 3., late);
  check(scaled.valid && !scaled.queued && !scaled.added &&
        scaled_target.getNumRow() == rows &&
        !scaled_target.getLp().bilevel_.deferred_objective_floor.enabled,
        "unsupported scaling refuses deferred delivery without an early-row fallback");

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
  Highs late_annotated;
  util::hgs_init(late_annotated); util::ModelBuilder::hpr(late_annotated, binary_raw);
  late_annotated.addComplementarityPair(2, 3);
  const auto late_types = late_annotated.getLp().integrality_;
  const int late_rows = late_annotated.getNumRow();
  const auto integer_queued = radial::add_root_bound(late_annotated, binary_raw, 3., late);
  check(integer_queued.valid && integer_queued.queued == 1 && integer_queued.added == 0 &&
        integer_queued.lower_bound >= .5-1e-6 && integer_queued.lower_bound <= .5+1e-9 &&
        late_annotated.getNumRow() == late_rows && late_annotated.getLp().integrality_ == late_types &&
        late_annotated.getLp().bilevel_.pairs.size() == 1 &&
        late_annotated.getLp().bilevel_.pairs[0].first == 2 &&
        late_annotated.getLp().bilevel_.pairs[0].second == 3,
        "queued continuous-relaxation floor preserves target integer types and pair indices");
  unsetenv("HBS_RADIAL_POLICY_BOUND");
  // Duplicate the two positive resources/budget so only the new companion
  // class admits this target. With sum x<=1/2 the true follower value is at
  // least1 (check the three leader-simplex vertices). The uniform radial
  // policy minimum is9/10 at a=(1,1/2): min(1,3*(3/2)/5)=9/10.
  const auto companion = companion_raw();
  Highs companion_target;
  util::hgs_init(companion_target); util::ModelBuilder::hpr(companion_target, companion);
  check(companion_target.addComplementarityPair(2, 3) == HighsStatus::kOk,
        "automatic companion control carries original-column pair metadata");
  const int companion_rows = companion_target.getNumRow();
  const auto companion_types = companion_target.getLp().integrality_;
  radial::Settings companion_settings;
  companion_settings.automatic_companion = true;
  const auto legacy_off = radial::add_root_bound(companion_target, companion, 3., companion_settings);
  check(!legacy_off.enabled && legacy_off.lp_solves == 0 && companion_target.getNumRow() == companion_rows,
        "companion mode alone does not activate the public helper without an explicit activation override");
  companion_settings.activation_override = companion_settings.activate = true;
  const auto companion_on = radial::add_root_bound(companion_target, companion, 3., companion_settings);
  check(companion_on.enabled && companion_on.automatic_companion && !companion_on.automatic_exact &&
        companion_on.valid && companion_on.added == 1 && companion_on.branches == 7 &&
        companion_on.lp_solves == 7 && companion_on.search_upper_bound == kLpInf &&
        companion_on.lower_bound >= .9-1e-6 && companion_on.lower_bound <= .9+1e-9 &&
        companion_target.getNumRow() == companion_rows+1 &&
        companion_target.getLp().integrality_ == companion_types &&
        companion_target.getLp().bilevel_.pairs.size() == 1 &&
        companion_target.getLp().bilevel_.pairs[0].first == 2 &&
        companion_target.getLp().bilevel_.pairs[0].second == 3,
        "strict companion delivers the analytic nine-tenths floor without a gap-closing seed or metadata changes");
  Highs exact_target;
  util::hgs_init(exact_target); util::ModelBuilder::hpr(exact_target, companion);
  radial::Settings exact_settings;
  exact_settings.automatic_exact = true;
  const auto exact_gap = radial::add_root_bound(exact_target, companion, 3., exact_settings);
  check(exact_gap.enabled && exact_gap.automatic_exact && !exact_gap.automatic_companion &&
        exact_gap.valid && exact_gap.added == 0 && exact_gap.lower_bound <= .9+1e-9 &&
        exact_target.getNumRow() == companion_rows,
        "existing automatic exact-gap mode refuses the loose nine-tenths floor on a problem with optimum one");
  setenv("HBS_RADIAL_POLICY_BOUND", "1", 1);
  radial::Settings explicit_off = companion_settings; explicit_off.activate = false;
  const auto override_off = radial::add_root_bound(exact_target, companion, 3., explicit_off);
  check(!override_off.enabled && override_off.lp_solves == 0 && exact_target.getNumRow() == companion_rows,
        "explicit Settings disable retains no-work behavior even with a manual environment parent");
  unsetenv("HBS_RADIAL_POLICY_BOUND");
  const auto companion_wrong_class = radial::add_root_bound(exact_target, raw, 3., companion_settings);
  check(companion_wrong_class.added == 0 && companion_wrong_class.lp_solves == 0,
        "companion bypass is refused outside the selected high-resource multi-budget class");
  Highs integer_companion;
  const auto companion_binary = companion_raw(true);
  util::hgs_init(integer_companion); util::ModelBuilder::hpr(integer_companion, companion_binary);
  const auto integer_companion_types = integer_companion.getLp().integrality_;
  const auto companion_integer = radial::add_root_bound(integer_companion, companion_binary, 3., companion_settings);
  check(companion_integer.added == 0 && companion_integer.lp_solves == 0 &&
        integer_companion.getLp().integrality_ == integer_companion_types,
        "automatic companion refuses retained integer target columns before auxiliary work");
  check(exact_target.passColName(0, "stale-companion-name") == HighsStatus::kOk,
        "companion original-name mismatch instrument is live");
  const auto stale_companion = radial::add_root_bound(exact_target, companion, 3., companion_settings);
  check(stale_companion.lp_solves == 0 && stale_companion.added == 0,
        "companion cannot interpret a renamed target prefix as the original raw columns");
  check(exact_target.passColName(0, "cx0") == HighsStatus::kOk,
        "restore companion target identity for no-work controls");
  radial::Settings zero_companion = companion_settings; zero_companion.time_limit = 0.;
  const auto companion_zero = radial::add_root_bound(exact_target, companion, 3., zero_companion);
  check(companion_zero.lp_solves == 0 && companion_zero.added == 0,
        "zero companion allowance performs no optimization or row delivery");
  radial::Settings conflicting = companion_settings; conflicting.automatic_exact = true;
  const auto companion_conflict = radial::add_root_bound(exact_target, companion, 3., conflicting);
  check(companion_conflict.lp_solves == 0 && companion_conflict.added == 0,
        "automatic exact and companion modes cannot silently override one another");

  highs::bilevel::core::vector_price_bound::Data cover_data;
  std::string reason;
  check(highs::bilevel::core::vector_price_bound::detect(raw, cover_data, reason),
        "profit-cut control uses the same genuine packing model");
  const auto cover = profit_cut::compute_cut(cover_data, .75);
  check(cover.valid && cover.terms == 3 &&
        cover.profit_lower <= 1.+1e-9 && cover.profit_lower >= 1.-1e-7,
        "valid three-quarter cutoff forces at least one unit of interdicted profit");
  check(cover.profit_lower > 0. && 1. >= cover.profit_lower,
        "cut deliberately excludes worse feasible x=0 but preserves optimal x=(0,1)");
  Highs cover_target;
  util::hgs_init(cover_target); util::ModelBuilder::hpr(cover_target, raw);
  const int cover_rows = cover_target.getNumRow();
  unsetenv("HBS_RADIAL_PROFIT_CUT");
  const auto cover_off = profit_cut::add_root_cut(cover_target, raw, 3.);
  check(!cover_off.enabled && cover_off.seed_lp_solves == 0 &&
        cover_target.getNumRow() == cover_rows, "profit-cut opt-out does no work");
  setenv("HBS_RADIAL_PROFIT_CUT", "1", 1);
  const auto cover_on = profit_cut::add_root_cut(cover_target, raw, 3.);
  check(cover_on.added == 1 && cover_on.seed_lp_solves > 0 &&
        cover_on.upper >= .75-1e-9 && cover_on.upper <= .75+1e-6 &&
        cover_target.getNumRow() == cover_rows+1,
        "native profit cut derives its own guarded upper seed and appends one leader row");
  const int integer_rows = annotated.getNumRow();
  const auto integer_cover = profit_cut::add_root_cut(annotated, binary_raw, 3.);
  check(integer_cover.added == 0 && integer_cover.seed_lp_solves == 0 &&
        annotated.getNumRow() == integer_rows && annotated.getLp().integrality_ == types,
        "continuous upper seed is refused before work on an integer-leader target");
  unsetenv("HBS_RADIAL_PROFIT_CUT");
  return hbs_test::failures ? 1 : 0;
}
