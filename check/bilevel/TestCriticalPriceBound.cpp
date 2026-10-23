// Analytic tests of a known continuous bilevel-knapsack objective bound.
// These verify full critical-price coverage and dual LOWER certificates;
// no generic bilevel enumeration oracle is used.
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

#include <Highs.h>
#include <bilevel/core/critical_price_bound.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"

namespace price = highs::bilevel::core::critical_price_bound;
namespace util = highs::bilevel::util;
using hbs_test::check;

namespace {
util::InstanceData make_multibudget_knapsack(
    const std::vector<std::vector<double>>& leader_weight,
    const std::vector<double>& follower_weight, const std::vector<double>& profit,
    const std::vector<double>& leader_capacity, double follower_capacity,
    double offset = 0.0,
    bool integer_leader = false) {
  util::InstanceData raw;
  const int n = (int)profit.size();
  const int m = (int)leader_capacity.size();
  raw.num_primal_vars = 2*n;
  raw.ul_num_primal_vars = raw.ll_num_primal_vars = n;
  raw.ul_num_primal_constraints = m;
  raw.ll_num_primal_constraints = n+1;
  raw.num_primal_constraints = m+n+1;
  raw.constraint_sense.assign(m+n+1, '<');
  for (int r = 0; r < m; ++r) raw.constraint_sense[r] = '>';
  raw.ul_obj_const = offset;
  raw.primal_vars.resize(2*n);
  for (int r = 0; r < m; ++r) {
    raw.a.add_entry(r, -leader_capacity[r]);
    for (int i = 0; i < n; ++i)
      if (leader_weight[r][i]) raw.A.add_entry(i, r, -leader_weight[r][i]);
  }
  raw.b.add_entry(m, follower_capacity);
  // ModelBuilder consumes matrices in row order, as produced by the loader.
  for (int i = 0; i < n; ++i)
    raw.D.add_entry(n+i, m, follower_weight[i]);
  for (int i = 0; i < n; ++i) {
    raw.primal_vars.add_entry(i, 0.0, 1.0, integer_leader ? 'B' : 'C', "x"+std::to_string(i));
    raw.primal_vars.add_entry(n+i, 0.0, kHighsInf, 'C', "y"+std::to_string(i));
    raw.C.add_entry(i, m+1+i, 1.0);
    raw.D.add_entry(n+i, m+1+i, 1.0);
    raw.b.add_entry(m+1+i, 1.0);
    raw.dl.add_entry(n+i, profit[i]);
    raw.du.add_entry(n+i, profit[i]);
  }
  return raw;
}

util::InstanceData make_knapsack(const std::vector<double>& leader_weight,
    const std::vector<double>& follower_weight, const std::vector<double>& profit,
    double leader_capacity, double follower_capacity, double offset = 0.0,
    bool integer_leader = false) {
  return make_multibudget_knapsack({leader_weight}, follower_weight, profit,
      {leader_capacity}, follower_capacity, offset, integer_leader);
}

void analytic(const util::InstanceData& raw, double optimum, const std::string& label) {
  const auto structure = price::detect(raw);
  check(structure.valid, label+": structural admission");
  if (!structure.valid) return;
  const auto result = price::compute_bound(structure, 2.0);
  check(result.valid && result.prices > 0, label+": full critical-price certificate");
  if (!result.valid) return;
  const double tolerance = 1e-10*std::max(1.0, std::abs(optimum));
  check(result.linear_lower_bound <= optimum+tolerance &&
        optimum-result.linear_lower_bound <= tolerance,
        label+": conservative bound matches analytic continuous optimum");
  check(std::abs(result.total_lower_bound - (optimum+raw.ul_obj_const)) <= tolerance,
        label+": total bound includes leader offset once");
}
}  // namespace

int main() {
  const auto basic = make_knapsack({1.,1.}, {1.,1.}, {2.,1.}, 1., 1.);
  analytic(basic, 1., "two-item zero-sum game");
  analytic(make_knapsack({0.,1.}, {1.,1.}, {2.,1.}, 0., 1.),
           1., "free positive-gain interdiction before positive costs");
  analytic(make_knapsack({0.,1.}, {1.,1.}, {2.,1.}, .5, 1.),
           .5, "free item plus fractional positive-cost item");
  analytic(make_knapsack({0.,0.}, {1.,1.}, {2.,1.}, 0., 1.),
           0., "all leader choices free");
  analytic(make_knapsack({1.,1.}, {1.,1.}, {2.,1.}, 3., 1.),
           0., "leader can interdict all items");
  analytic(make_knapsack({1.,1.}, {1.,1.}, {2.,1.}, .5, 0.),
           0., "zero follower resource");
  analytic(make_knapsack({1.,1.}, {1.,1.}, {2.,1.}, .5, 4.),
           2., "nonbinding follower resource");
  analytic(make_knapsack({1.,1.}, {3.,7.}, {1.,1.}, 1., 1.),
           1./7., "interior non-dyadic critical price needed");
  analytic(make_knapsack({1.,1.}, {1.,1.}, {2.,2.}, 1., 1.),
           2., "equal-density ties remain valid");
  analytic(make_knapsack({1.,1.}, {3.,3.},
                        {1.,std::nextafter(1.,2.)}, 1., 1.),
           1./3., "nearby critical prices cannot disappear by rounded deduplication");
  analytic(make_knapsack({1.,1.}, {1.,1.}, {2.,1.}, 1., 1., -7.25),
           1., "negative leader offset");
  // Binary original leader types are intentionally relaxed in the analytic
  // bound; it remains a valid lower bound for mip-lp rather than claiming the
  // continuous optimum equals the integer-leader optimum.
  analytic(make_knapsack({1.,1.}, {1.,1.}, {2.,1.}, 1., 1., 0., true),
           1., "original binary types do not change continuous lower certificate");

  // Maximize interdiction gain x0+3*x1+x2 under x0+x1<=1 and
  // x1+x2<=1: adding the rows gives gain <=2+x1<=3. At x1=1
  // both rows bind and gain=3, leaving follower profit 5-3=2.
  // Dropping either budget permits gain=4 and lowers the bound to one.
  const auto multi = make_multibudget_knapsack(
      {{1.,1.,0.}, {0.,1.,1.}}, {1.,1.,1.}, {1.,3.,1.}, {1.,1.}, 3.);
  analytic(multi, 2., "overlapping leader budgets are both necessary");
  // Separate half-unit budgets force x<=1/2 componentwise. The follower
  // always prefers profit-two y0; at x=(1/2,1/2), y=(1/2,1/2) is optimal
  // and gives3/2. Reducing either x cannot decrease follower value.
  analytic(make_multibudget_knapsack(
      {{1.,0.}, {0.,1.}}, {1.,1.}, {2.,1.}, {.5,.5}, 1.),
      1.5, "multiple binding budgets and binding follower resource");
  analytic(make_knapsack({1.,1.,0.}, {1.,1.,1.}, {1.,3.,1.}, 1., 3.),
           1., "dropping second budget strictly weakens global bound");
  analytic(make_knapsack({0.,1.,1.}, {1.,1.,1.}, {1.,3.,1.}, 1., 3.),
           1., "dropping first budget strictly weakens global bound");
  // Each group retains total item availability >=1. All resource weights
  // are <=3, so the follower can always obtain profit >=1/3. Interdicting
  // both weight-one items leaves only weight-three items, attaining 1/3.
  analytic(make_multibudget_knapsack(
      {{1.,1.,0.,0.}, {0.,0.,1.,1.}}, {1.,3.,1.,3.}, {1.,1.,1.,1.},
      {1.,1.}, 1.), 1./3., "multiple budgets with nonzero non-dyadic price");
  // x1=0, x0<=1/2, and x2 is free under every budget. Interdict x2 and
  // half of x0, leaving follower profit 3+1/2. Offset is counted once.
  const auto multi_free = make_multibudget_knapsack(
      {{1.,1.,0.}, {0.,1.,0.}}, {1.,1.,1.}, {1.,3.,7.}, {.5,0.}, 3., -7.25);
  analytic(multi_free, 3.5, "zero-cost column, zero budget and offset");

  auto multi_negative = make_multibudget_knapsack(
      {{1.,1.,0.}, {0.,-1.,1.}}, {1.,1.,1.}, {1.,3.,1.}, {1.,1.}, 3.);
  check(!price::detect(multi_negative).valid,
        "negative weight in additional leader budget is refused");
  auto multi_coupled = multi; multi_coupled.B.add_entry(3, 1, -.1);
  check(!price::detect(multi_coupled).valid,
        "follower-dependent additional leader budget is refused");
  auto multi_equality = multi; multi_equality.constraint_sense[1] = '=';
  check(!price::detect(multi_equality).valid,
        "equality additional leader budget is refused");
  auto multi_nonlinear = multi; multi_nonlinear.Hu.add_entry(0, 0, .1);
  check(!price::detect(multi_nonlinear).valid,
        "quadratic multi-budget leader objective is refused");

  auto mismatch = basic;
  mismatch.du.clear(); mismatch.du.add_entry(2, 2.); mismatch.du.add_entry(3, 1.01);
  check(!price::detect(mismatch).valid, "nonzero-sum follower coefficient mismatch refused");
  auto leader_cost = basic; leader_cost.cu.add_entry(0, .1);
  check(!price::detect(leader_cost).valid, "leader x costs outside strict first detector refused");
  auto coupled = basic; coupled.B.add_entry(2, 0, -.1);
  check(!price::detect(coupled).valid, "follower-dependent leader row refused");
  auto equality = basic; equality.constraint_sense[1] = '=';
  check(!price::detect(equality).valid, "follower equality refused");
  auto bad_gate = basic; bad_gate.C.add_entry(0, 2, 1e-12);
  check(!price::detect(bad_gate).valid, "duplicate near-gate coefficient refused");
  auto positive_lower = basic; positive_lower.primal_vars.add_entry(2, .1, 1., 'C');
  check(!price::detect(positive_lower).valid, "genuine positive follower lower bound refused");
  auto tighter_upper = basic; tighter_upper.primal_vars.add_entry(2, 0., .5, 'C');
  check(!price::detect(tighter_upper).valid, "genuine upper tighter than unit gate refused");
  auto wrong_leader_sense = basic; wrong_leader_sense.constraint_sense[0] = '<';
  check(!price::detect(wrong_leader_sense).valid, "incorrect normalized leader sense refused");
  auto extra_resource = basic;
  ++extra_resource.ll_num_primal_constraints; ++extra_resource.num_primal_constraints;
  extra_resource.constraint_sense.push_back('<');
  extra_resource.D.add_entry(2, 4, 1.); extra_resource.b.add_entry(4, .5);
  check(!price::detect(extra_resource).valid, "additional follower resource refused");

  const auto detected = price::detect(basic);
  price::Settings tiny_work;
  tiny_work.max_price_item_scans = 1;
  check(!price::compute_bound(detected, 2., tiny_work).valid,
        "partial critical-price minimum never becomes a lower-bound certificate");
  check(!price::compute_bound(detected, 0.).valid, "zero wall budget refuses whole bound");
  const auto detected_multi = price::detect(multi);
  check(!price::compute_bound(detected_multi, 2., tiny_work).valid,
        "multi-budget incomplete critical-price scan is refused");
  price::Settings no_aux_work; no_aux_work.max_aux_lp_work = 0.;
  check(!price::compute_bound(detected_multi, 2., no_aux_work).valid,
        "zero auxiliary LP work allowance refuses whole multi-budget bound");
  check(price::compute_bound(detected, 2., no_aux_work).valid,
        "single-budget analytic path does not need auxiliary LP work");
  price::Settings no_aux_iterations; no_aux_iterations.max_aux_simplex_iterations = 0;
  check(!price::compute_bound(detected_multi, 2., no_aux_iterations).valid,
        "zero auxiliary iteration allowance refuses whole multi-budget bound");
  price::Settings tiny_size; tiny_size.max_items = 1;
  check(!price::detect(basic, tiny_size).valid, "deterministic item limit refuses admission");
  const int old_rounding = std::fegetround();
  if (std::fesetround(FE_UPWARD) == 0) {
    check(!price::compute_bound(detected, 2.).valid,
          "unverified process rounding mode refuses interval certificate");
    std::fesetround(old_rounding);
  }

  Highs target;
  util::hgs_init(target);
  util::ModelBuilder::hpr(target, basic);
  const int old_rows = target.getNumRow();
  setenv("HBS_CRITICAL_PRICE_BOUND", "0", 1);
  const auto off = price::add_root_bound(target, basic, 2.);
  check(!off.enabled && target.getNumRow() == old_rows,
        "explicit opt-out control is inert");
  unsetenv("HBS_CRITICAL_PRICE_BOUND");
  const auto on = price::add_root_bound(target, basic, 2.);
  check(on.enabled && on.matched && on.added == 1 && target.getNumRow() == old_rows+1,
        "automatic default appends one objective row on matching structure");
  util::hgs_optimize(target);
  check(target.getModelStatus() == HighsModelStatus::kOptimal &&
        std::abs(target.getObjectiveValue()-1.) < 1e-7,
        "whole-problem row raises zero HPR bound to exact continuous optimum one");

  Highs nonmatching;
  util::hgs_init(nonmatching); util::ModelBuilder::hpr(nonmatching, mismatch);
  const int mismatch_rows = nonmatching.getNumRow();
  const auto refused = price::add_root_bound(nonmatching, mismatch, 2.);
  check(refused.enabled && !refused.matched && refused.added == 0 &&
        nonmatching.getNumRow() == mismatch_rows,
        "automatic default refuses mismatched objectives without changing model");

  setenv("HBS_CRITICAL_PRICE_BOUND", "1", 1);

  Highs multi_target;
  util::hgs_init(multi_target); util::ModelBuilder::hpr(multi_target, multi);
  const int multi_rows = multi_target.getNumRow();
  const auto multi_stats = price::add_root_bound(multi_target, multi, 2.);
  util::hgs_optimize(multi_target);
  check(multi_stats.matched && multi_stats.added == 1 &&
        multi_target.getNumRow() == multi_rows+1 &&
        multi_target.getModelStatus() == HighsModelStatus::kOptimal &&
        std::abs(multi_target.getObjectiveValue()-2.) < 1e-7,
        "multi-budget certificate installs one row and raises HPR to analytic optimum");
  Highs multi_refused;
  util::hgs_init(multi_refused); util::ModelBuilder::hpr(multi_refused, multi);
  const auto multi_partial = price::add_root_bound(multi_refused, multi, 2., no_aux_work);
  check(multi_partial.added == 0 && multi_refused.getNumRow() == multi_rows,
        "incomplete auxiliary computation appends no partial-price row");

  auto multi_binary = make_multibudget_knapsack(
      {{1.,1.,0.}, {0.,1.,1.}}, {1.,1.,1.}, {1.,3.,1.}, {1.,1.}, 3., 0., true);
  Highs multi_annotated;
  util::hgs_init(multi_annotated); util::ModelBuilder::hpr(multi_annotated, multi_binary);
  check(multi_annotated.addComplementarityPair(3, 4) == HighsStatus::kOk,
        "multi-budget preservation fixture registers a follower-column pair");
  const auto multi_types = multi_annotated.getLp().integrality_;
  const auto multi_pairs = multi_annotated.getLp().bilevel_.pairs;
  const auto multi_annotated_stats = price::add_root_bound(multi_annotated, multi_binary, 2.);
  check(multi_annotated_stats.added == 1 && multi_annotated.getNumCol() == 6 &&
        multi_annotated.getLp().integrality_ == multi_types &&
        multi_pairs.size() == 1 && multi_annotated.getLp().bilevel_.pairs.size() == 1 &&
        multi_annotated.getLp().bilevel_.pairs[0].first == multi_pairs[0].first &&
        multi_annotated.getLp().bilevel_.pairs[0].second == multi_pairs[0].second,
        "auxiliary leader LP leaves target integer types and pair metadata unchanged");

  auto shifted_raw = basic; shifted_raw.ul_obj_const = -7.25;
  Highs shifted;
  util::hgs_init(shifted); util::ModelBuilder::hpr(shifted, shifted_raw);
  const auto shifted_stats = price::add_root_bound(shifted, shifted_raw, 2.);
  util::hgs_optimize(shifted);
  check(shifted_stats.added == 1 &&
        std::abs(shifted_stats.certified_lower_bound+6.25) < 1e-9 &&
        std::abs(shifted.getObjectiveValue()+6.25) < 1e-7,
        "installed row and reported total offset have consistent signs");

  Highs budget_refused;
  util::hgs_init(budget_refused); util::ModelBuilder::hpr(budget_refused, basic);
  const auto partial = price::add_root_bound(budget_refused, basic, 2., tiny_work);
  check(partial.added == 0 && budget_refused.getNumRow() == old_rows,
        "budget refusal installs no partial-price row");

  auto binary_raw = make_knapsack({1.,1.}, {1.,1.}, {2.,1.}, 1., 1., 0., true);
  Highs annotated;
  util::hgs_init(annotated); util::ModelBuilder::hpr(annotated, binary_raw);
  check(annotated.addComplementarityPair(2, 3) == HighsStatus::kOk,
        "pair-preservation fixture registers a continuous-column pair");
  const auto original_types = annotated.getLp().integrality_;
  const auto original_pairs = annotated.getLp().bilevel_.pairs;
  const auto annotated_stats = price::add_root_bound(annotated, binary_raw, 2.);
  check(annotated_stats.added == 1 && annotated.getNumCol() == 4 &&
        annotated.getLp().integrality_ == original_types &&
        original_pairs.size() == 1 &&
        annotated.getLp().bilevel_.pairs.size() == original_pairs.size() &&
        annotated.getLp().bilevel_.pairs[0].first == original_pairs[0].first &&
        annotated.getLp().bilevel_.pairs[0].second == original_pairs[0].second,
        "ordinary appended objective row preserves original types and pair indices");

  const auto fractional = make_knapsack({1.,1.}, {1.,1.}, {2.,1.}, .5, 1.);
  Highs dropping;
  util::hgs_init(dropping); util::ModelBuilder::hpr(dropping, fractional);
  dropping.setOptionValue("small_matrix_value", 1.5);
  const auto dropped = price::add_root_bound(dropping, fractional, 2.);
  check(dropped.added == 1 && dropping.getLp().row_lower_.back() <= .5+1e-9 &&
        dropping.getLp().row_lower_.back() >= .5-1e-9,
        "native tiny-coefficient omission weakens RHS by genuine max contribution");
  unsetenv("HBS_CRITICAL_PRICE_BOUND");
  return hbs_test::failures ? 1 : 0;
}
