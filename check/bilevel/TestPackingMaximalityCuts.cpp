#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>
#include <Highs.h>
#include <bilevel/core/packing_maximality_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"

namespace cuts = highs::bilevel::core::packing_maximality_cuts;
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
  raw.a.add_entry(0, -1.);
  raw.A.add_entry(0, 0, -1.);
  raw.A.add_entry(1, 0, -1.);
  raw.D.add_entry(2, 1, 1.);
  raw.D.add_entry(3, 1, 1.);
  raw.b.add_entry(1, 1.);
  // The shared raw detector supports at least two resource rows. This
  // redundant scaled copy keeps the independently known optimum unchanged.
  raw.D.add_entry(2, 2, 2.);
  raw.D.add_entry(3, 2, 2.);
  raw.b.add_entry(2, 2.);
  for (int j = 0; j < 2; ++j) {
    raw.primal_vars.add_entry(j, 0., 1., binary ? 'B' : 'C', "x"+std::to_string(j));
    raw.primal_vars.add_entry(2+j, 0., kHighsInf, 'C', "y"+std::to_string(j));
    raw.C.add_entry(1-j, 3+j, 1.);
    raw.D.add_entry(2+j, 3+j, 1.);
    raw.b.add_entry(3+j, 1.);
    raw.du.add_entry(2+j, double(2-j));
    raw.dl.add_entry(2+j, double(2-j));
  }
  return raw;
}
double activity(const cuts::CutResult& cut, const std::vector<double>& a,
                const std::vector<double>& y) {
  double value = 0;
  for (int i = 0; i < int(a.size()); ++i)
    value += cut.gamma[i]*a[i]+cut.gamma[a.size()+i]*y[i];
  return value;
}
bool quiet_lp(Highs& model) {
  return model.setOptionValue("output_flag", false) == HighsStatus::kOk &&
         model.setOptionValue("solver", "simplex") == HighsStatus::kOk &&
         model.setOptionValue("threads", 1) == HighsStatus::kOk &&
         model.run() != HighsStatus::kError && model.getModelStatus() == HighsModelStatus::kOptimal;
}
}
int main() {
  highs::bilevel::core::vector_price_bound::Data data;
  data.item_count = 2; data.p = {2., 1.};
  data.leader_rows = {{{0, 1.}, {1, 1.}}}; data.d = {1.};
  data.follower_rows = {{{0, 1.}, {1, 1.}}}; data.b = {1.};
  const auto cut = cuts::separate(data, {.5,.5}, {.25,.5}, 5.);
  check(cut.valid && cut.terms == 2 && cut.expected_terms == 2 && cut.gamma.size() == 4 &&
        cut.lp_solves > 0 && cut.violation > .02,
        "joint maximality separates point satisfying complete diagonal-policy closure and objective floor1");
  if (cut.valid && cut.gamma.size() == 4) {
    check(activity(cut, {.5,.5}, {.25,.5}) < cut.delta-.02,
          "claimed separation is live on the supplied joint point");
    // For every a in this domain, all follower optima have sum y=1.
    // Enumerating a grid and its exact p=(2,1) optimum is an independent
    // simple analytic validity instrument, including fractional leaders.
    bool all_optima = true;
    for (int i = 0; i <= 10; ++i) for (int j = 0; j <= 10; ++j) {
      const double a0 = .1*i, a1 = .1*j;
      if (a0+a1 < 1-1e-12) continue;
      const double y0 = a0, y1 = 1-a0;
      if (activity(cut, {a0,a1}, {y0,y1}) < cut.delta-1e-8) all_optima = false;
    }
    check(all_optima, "all independently known fractional-grid follower optima satisfy the all-term cut");
    check(activity(cut, {1.,1.}, {.5,.5}) >= cut.delta-1e-8,
          "resource-tight maximal follower of suboptimal composition also remains in the relaxation");
  }
  const auto feasible = cuts::separate(data, {.5,.5}, {.5,.5}, 5.);
  check(!feasible.valid || feasible.violation <= 1e-7,
        "follower-optimal control cannot be separated");
  check(!cuts::separate(data, {.5,.5}, {.25,.5}, 0.).valid,
        "zero wall allowance performs no certified separation");
  auto iterations = cuts::Settings(); iterations.max_simplex_iterations = 0;
  check(!cuts::separate(data, {.5,.5}, {.25,.5}, 5., iterations).valid,
        "zero iteration allowance cannot yield a cut");
  for (double bad : {std::numeric_limits<double>::quiet_NaN(),
                     std::numeric_limits<double>::infinity(), -.1, 1.1})
    check(!cuts::separate(data, {.5,.5}, {bad,.5}, 5.).valid,
          "nonfinite and unboxed direct guidance is refused");
  auto invalid = data; invalid.p[0] = 0;
  check(!cuts::separate(invalid, {.5,.5}, {.25,.5}, 5.).valid,
        "zero profit cannot use all-gates-tight maximality implication");
  invalid = data; invalid.follower_rows[0][1].column = 0;
  check(!cuts::separate(invalid, {.5,.5}, {.25,.5}, 5.).valid,
        "duplicate row coordinates are refused");
  invalid = data; invalid.b[0] = -1;
  check(!cuts::separate(invalid, {.5,.5}, {.25,.5}, 5.).valid,
        "unsupported resource signs are refused");

  const auto raw = mapped_raw();
  highs::bilevel::core::vector_price_bound::Data detected; std::string why;
  check(highs::bilevel::core::vector_price_bound::detect(raw, detected, why) &&
        detected.leader_column == std::vector<int>({1,0}),
        "root control has reversed gate partners and unequal follower profits");
  Highs target; util::hgs_init(target); util::ModelBuilder::hpr(target, raw);
  check(target.changeColBounds(0, .5, .5) == HighsStatus::kOk &&
        target.changeColBounds(1, .5, .5) == HighsStatus::kOk,
        "fixed fractional leader control has independently known follower optimum1.5");
  const int before_rows = target.getNumRow();
  check(quiet_lp(target) && std::abs(target.getObjectiveValue()) < 1e-8,
        "plain primal relaxation permits zero follower value before the new row");
  unsetenv("HBS_PACKING_MAXIMALITY_CUTS");
  const auto off = cuts::add_root_cuts(target, raw, 5.);
  check(!off.enabled && off.probes == 0 && off.cglp_solves == 0 && target.getNumRow() == before_rows,
        "default-off wrapper performs no detection probe or target changes");
  setenv("HBS_PACKING_MAXIMALITY_CUTS", "1", 1);
  cuts::Settings root; root.max_rounds = 1; root.annotated_probe = false;
  const auto on = cuts::add_root_cuts(target, raw, 5., root);
  check(on.matched && on.added == 1 && on.rounds == 1 && on.probes == 1 &&
        on.cglp_solves > 0 && on.certified_terms == 3 && on.expected_terms == 3 &&
        on.source == "lp-clone-joint-primal" && target.getNumRow() == before_rows+1 &&
        target.getNumCol() == 4,
        "native root wrapper captures both primal sides and delivers one original-index joint row");
  check(quiet_lp(target) && target.getObjectiveValue() > .5 && target.getObjectiveValue() <= 1.5+1e-8,
        "delivered row improves the plain relaxation while preserving fixed-leader follower optimum1.5");
  if (on.added) {
    // Known bilevel optimum: native x=(1,0), availability in item order
    // a=(1,0), follower y=(1,0) has value2; the minimizing optimum is
    // native x=(0,1), a=(0,1), y=(0,1), objective1.
    HighsLp copy = target.getLp(); copy.a_matrix_.ensureRowwise();
    const std::vector<double> optimum{0.,1.,0.,1.};
    double lhs = 0;
    for (HighsInt k = copy.a_matrix_.start_[before_rows]; k < copy.a_matrix_.start_[before_rows+1]; ++k)
      lhs += copy.a_matrix_.value_[k]*optimum[copy.a_matrix_.index_[k]];
    check(lhs >= copy.row_lower_[before_rows]-1e-8,
          "reversed raw gate mapping preserves the independently known original-column optimum");
  }
  check(target.changeColBounds(0, 0., 1.) == HighsStatus::kOk &&
        target.changeColBounds(1, 0., 1.) == HighsStatus::kOk,
        "restored leader domain retains the globally valid prepared row");
  // Preserve metadata on a refusal path; the baseline optimum (x0=0,x1=1)
  // also satisfies this unrelated pair.
  check(target.addComplementarityPair(0, 1) == HighsStatus::kOk,
        "type/pair preservation control registers a valid original-column pair");
  const auto types = target.getLp().integrality_; const auto pairs = target.getLp().bilevel_.pairs;
  const int after_rows = target.getNumRow();
  const auto zero = cuts::add_root_cuts(target, raw, 0., root);
  check(zero.added == 0 && zero.probes == 0 && target.getNumRow() == after_rows &&
        target.getLp().integrality_ == types && target.getLp().bilevel_.pairs.size() == pairs.size() &&
        target.getLp().bilevel_.pairs[0].first == pairs[0].first &&
        target.getLp().bilevel_.pairs[0].second == pairs[0].second,
        "zero-work refusal preserves target types and original pair indices");
  const auto binary = mapped_raw(true); Highs integral; util::hgs_init(integral);
  util::ModelBuilder::hpr(integral, binary); const auto integer_types = integral.getLp().integrality_;
  const int integer_rows = integral.getNumRow();
  const auto refused = cuts::add_root_cuts(integral, binary, 5., root);
  check(!refused.matched && refused.added == 0 && refused.probes == 0 &&
        integral.getNumRow() == integer_rows && integral.getLp().integrality_ == integer_types,
        "integer leaders are explicitly refused without changing the target");
  Highs stale; util::hgs_init(stale); util::ModelBuilder::hpr(stale, raw);
  check(stale.passColName(0, "wrong-original-column") == HighsStatus::kOk,
        "stale original-column name instrument is live");
  const auto stale_cut = cuts::add_root_cuts(stale, raw, 5., root);
  check(!stale_cut.matched && stale_cut.probes == 0 && stale_cut.added == 0 &&
        stale_cut.reason.find("name/index") != std::string::npos,
        "name/index mismatch is refused before capture or delivery");
  unsetenv("HBS_PACKING_MAXIMALITY_CUTS");
  return hbs_test::failures ? 1 : 0;
}
