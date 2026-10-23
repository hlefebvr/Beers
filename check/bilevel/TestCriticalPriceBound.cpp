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
util::InstanceData make_knapsack(const std::vector<double>& leader_weight,
    const std::vector<double>& follower_weight, const std::vector<double>& profit,
    double leader_capacity, double follower_capacity, double offset = 0.0,
    bool integer_leader = false) {
  util::InstanceData raw;
  const int n = (int)profit.size();
  raw.num_primal_vars = 2*n;
  raw.ul_num_primal_vars = raw.ll_num_primal_vars = n;
  raw.ul_num_primal_constraints = 1;
  raw.ll_num_primal_constraints = n+1;
  raw.num_primal_constraints = n+2;
  raw.constraint_sense.assign(n+2, '<');
  raw.constraint_sense[0] = '>';  // -weight*x >= -capacity
  raw.ul_obj_const = offset;
  raw.primal_vars.resize(2*n);
  raw.a.add_entry(0, -leader_capacity);
  raw.b.add_entry(1, follower_capacity);
  // ModelBuilder consumes matrices in row order, as produced by the loader.
  for (int i = 0; i < n; ++i)
    raw.D.add_entry(n+i, 1, follower_weight[i]);
  for (int i = 0; i < n; ++i) {
    raw.primal_vars.add_entry(i, 0.0, 1.0, integer_leader ? 'B' : 'C', "x"+std::to_string(i));
    raw.primal_vars.add_entry(n+i, 0.0, kHighsInf, 'C', "y"+std::to_string(i));
    if (leader_weight[i]) raw.A.add_entry(i, 0, -leader_weight[i]);
    raw.C.add_entry(i, 2+i, 1.0);
    raw.D.add_entry(n+i, 2+i, 1.0);
    raw.b.add_entry(2+i, 1.0);
    raw.dl.add_entry(n+i, profit[i]);
    raw.du.add_entry(n+i, profit[i]);
  }
  return raw;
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
