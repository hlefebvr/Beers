#include <Highs.h>
#include <bilevel/core/density_resource_price_bound.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <vector>

#include "TestUtil.hpp"

namespace density = highs::bilevel::core::density_resource_price_bound;
namespace packing = highs::bilevel::core::vector_price_bound;
namespace binding = highs::bilevel::core::packing_price_mixing_cuts;
namespace util = highs::bilevel::util;
using hbs_test::check;
namespace {
packing::Data data(double capacity = 1.5) {
  packing::Data d;
  d.item_count = 2;
  d.p = {3., 1.};
  d.follower_rows = {{{0, 1.}, {1, 1.}}};
  d.b = {capacity};
  return d;
}
util::InstanceData fixture(double capacity = 1.5, bool reversed = false, double first_profit = 3.,
                           bool third_resource = false) {
  util::InstanceData r;
  r.num_primal_vars = 4;
  r.ul_num_primal_vars = r.ll_num_primal_vars = 2;
  r.ul_num_primal_constraints = 1;
  r.ll_num_primal_constraints = third_resource ? 5 : 4;
  r.num_primal_constraints = 1 + r.ll_num_primal_constraints;
  r.constraint_sense.assign(r.num_primal_constraints, '<');
  r.constraint_sense[0] = '>';
  r.primal_vars.resize(4);
  r.A.add_entry(0, 0, -1.);
  r.A.add_entry(1, 0, -2.);
  r.a.add_entry(0, -2.);
  // Gate/resource/gate/resource order and reversed leader partners.
  // Resource local indices 1,3 address actual dual columns 5,7.
  for (int i = 0; i < 2; ++i) {
    r.primal_vars.add_entry(i, 0., 1., 'C', "x" + std::to_string(i));
    r.primal_vars.add_entry(2 + i, 0., kHighsInf, 'C', "y" + std::to_string(i));
    r.C.add_entry(1 - i, 1 + 2 * i, 1.);
    r.du.add_entry(2 + i, i == 0 ? first_profit : 1.);
    r.dl.add_entry(2 + i, i == 0 ? first_profit : 1.);
    r.ll_var_with_lb_idxs.push_back(2 + i);
  }
  for (int local = 0; local < 4; ++local) {
    const int row = local + 1;
    if (local % 2 == 0) {
      r.D.add_entry(2 + local / 2, row, 1.);
      r.b.add_entry(row, 1.);
    } else {
      const int resource = reversed ? 1 - local / 2 : local / 2;
      r.D.add_entry(2, row, resource == 0 ? 1. : 2.);
      r.D.add_entry(3, row, 1.);
      r.b.add_entry(row, resource == 0 ? capacity : 4.);
    }
  }
  if (third_resource) {
    r.D.add_entry(2, 5, 3.);
    r.D.add_entry(3, 5, 3.);
    r.b.add_entry(5, 3. * capacity);
  }
  r.ll_num_var_with_lb = 2;
  return r;
}
void build(Highs& h, const util::InstanceData& raw) {
  util::hgs_init(h);
  util::ModelBuilder::hpr(h, raw);
  util::ModelBuilder::dual_lower_level(h, raw, 4);
  for (int j = 0; j < raw.ll_num_primal_constraints; ++j)
    check(h.addComplementarityRowPair(1 + j, 4 + j) == HighsStatus::kOk,
          "register original interleaved follower row pair");
  for (int j = 0; j < 2; ++j)
    check(h.addComplementarityPair(2 + j, 4 + raw.lb_dual_pos(j), false) == HighsStatus::kOk,
          "register genuine zero lower-bound pair");
}
bool feasible_kkt(const Highs& h, const std::vector<double>& point) {
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  if (point.size() != size_t(lp.num_col_)) return false;
  std::vector<double> activity(lp.num_row_, 0.);
  for (int j = 0; j < lp.num_col_; ++j)
    if (point[j] < lp.col_lower_[j] - 1e-12 || point[j] > lp.col_upper_[j] + 1e-12)
      return false;
  for (int r = 0; r < lp.num_row_; ++r) {
    for (auto k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r + 1]; ++k)
      activity[r] += lp.a_matrix_.value_[k] * point[lp.a_matrix_.index_[k]];
    if (activity[r] < lp.row_lower_[r] - 1e-12 || activity[r] > lp.row_upper_[r] + 1e-12)
      return false;
  }
  for (const auto& p : lp.bilevel_.pairs)
    if (std::abs((point[p.first] - p.bound_val) * point[p.second]) > 1e-12)
      return false;
  for (const auto& p : lp.bilevel_.row_pairs)
    if (std::abs((activity[p.first] - p.bound_val) * point[p.second]) > 1e-12)
      return false;
  return true;
}
bool stored_rows_match(const Highs& h, int first_row, const density::Stats& stats) {
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  if (stats.added != int(stats.caps.size()) || stats.original_columns.size() != stats.caps.size())
    return false;
  for (size_t r = 0; r < stats.caps.size(); ++r) {
    const int row = first_row + r;
    const auto k = lp.a_matrix_.start_[row];
    if (lp.row_lower_[row] != -kHighsInf || lp.row_upper_[row] != stats.caps[r] ||
        lp.a_matrix_.start_[row + 1] != k + 1 ||
        lp.a_matrix_.index_[k] != stats.original_columns[r] || lp.a_matrix_.value_[k] != 1.)
      return false;
  }
  return true;
}
}  // namespace

int main() {
  const auto three_raw = fixture(1.5, false, 3., true);
  unsetenv("HBS_DENSITY_RESOURCE_PRICE_BOUND");
  check(density::enabled() && density::activation() == density::Activation::kAutomatic &&
            density::enabled_for(three_raw) && !density::enabled_for(fixture()) &&
            !density::enabled_for(three_raw, false),
        "unset mode automatically selects strict three-resource packing and skips two resources or mip-lp");
  setenv("HBS_DENSITY_RESOURCE_PRICE_BOUND", "auto", 1);
  check(density::activation() == density::Activation::kAutomatic && density::enabled_for(three_raw),
        "explicit auto selects the same structural policy as the default");
  setenv("HBS_DENSITY_RESOURCE_PRICE_BOUND", "AUTO", 1);
  check(density::activation() == density::Activation::kAutomatic, "auto mode is case insensitive");
  setenv("HBS_DENSITY_RESOURCE_PRICE_BOUND", "", 1);
  check(density::activation() == density::Activation::kAutomatic, "empty mode retains the automatic default");
  const util::InstanceData nonpacking;
  check(!density::enabled_for(nonpacking), "ordinary nonpacking data misses the automatic prefilter quietly");
  setenv("HBS_DENSITY_RESOURCE_PRICE_BOUND", "0", 1);
  check(!density::enabled() && !density::enabled_for(three_raw), "zero disables automatic density publication");
  setenv("HBS_DENSITY_RESOURCE_PRICE_BOUND", "1", 1);
  check(density::activation() == density::Activation::kForce && density::enabled_for(fixture()),
        "one forces the existing supported two-resource class");
  unsetenv("HBS_DENSITY_RESOURCE_PRICE_BOUND");
  const auto critical = density::certify(data());
  // Independently: high-density item 0 has load 1 < 1.5. The full-box
  // response (1,.5) has value 3.5, so the exact full-box aggregate cap
  // implies only lambda<=3.5/1.5=7/3. Maximum item density is 3.
  check(critical.valid && critical.resources.size() == 1 &&
            critical.resources[0].cap >= 1. && critical.resources[0].cap < 1. + 1e-12 &&
            critical.resources[0].high_load_upper >= 1. &&
            critical.resources[0].high_load_upper < 1.5 &&
            critical.resources[0].possibly_high_items == 1 &&
            critical.resources[0].cap < 7. / 3. && critical.resources[0].cap < 3.,
        "critical density one strictly improves independently derived aggregate 7/3 and maximum density three");
  const auto equality = density::certify(data(1.));
  check(equality.valid && equality.resources[0].cap >= 3. &&
            equality.resources[0].cap < 3. + 1e-12,
        "high-set load equal to capacity cannot certify density one; critical density is three");
  const auto all_tight = density::certify(data(2.));
  const auto slack = density::certify(data(3.));
  check(all_tight.valid && all_tight.resources[0].cap >= 1. &&
            all_tight.resources[0].cap < 1. + 1e-12 &&
            slack.valid && slack.resources[0].cap == 0. &&
            slack.resources[0].high_load_upper < 3.,
        "total load equal to capacity keeps the positive critical density; strictly redundant resource certifies zero");
  auto bad = data();
  bad.follower_rows[0] = {{1, 1.}, {0, 1.}};
  check(!density::certify(bad).valid && !density::certify(data(0.)).valid,
        "unsorted coordinates and zero capacities refuse");
  bad = data();
  bad.p[0] = std::numeric_limits<double>::quiet_NaN();
  check(!density::certify(bad).valid, "nonfinite profit refuses");
  bad = data();
  bad.follower_rows[0][0].value = -1.;
  check(!density::certify(bad).valid, "negative resource coefficient refuses");
  std::fenv_t environment;
  const bool saved = std::fegetenv(&environment) == 0;
  const int rounding = std::fegetround();
  const bool changed = std::fesetround(FE_UPWARD) == 0;
  const auto wrong_rounding = density::certify(data());
  const bool restored = saved ? std::fesetenv(&environment) == 0 : std::fesetround(rounding) == 0;
  check(saved && changed && restored && !wrong_rounding.valid,
        "unsupported rounding refuses and test restores full floating environment");

  const auto raw = fixture();
  Highs target;
  build(target, raw);
  const auto bound = binding::bind_original_kkt(target, raw, raw, 4);
  check(bound.valid && bound.data.leader_column == std::vector<int>({1, 0}) &&
            bound.data.follower_row == std::vector<int>({1, 3}) &&
            bound.resource_dual_columns == std::vector<int>({5, 7}),
        "actual KKT binding preserves reversed gates and nonprefix resource indices");
  const auto rows = target.getNumRow(), cols = target.getNumCol();
  density::Settings automatic;
  automatic.enabled = true;
  automatic.minimum_resources = 3;
  const auto skipped_two = density::add_root_cuts(target, raw, raw, 4, automatic);
  check(!skipped_two.matched && !skipped_two.added && target.getNumRow() == rows,
        "automatic minimum is rechecked after actual binding before any two-resource publication");
  Highs three;
  build(three, three_raw);
  const auto three_rows = three.getNumRow();
  const auto auto_three = density::add_root_cuts(three, three_raw, three_raw, 4, automatic);
  check(auto_three.matched && auto_three.added == 3 && auto_three.finite_caps == 3 &&
            auto_three.original_columns == std::vector<int>({5, 7, 8}) &&
            auto_three.follower_rows == std::vector<int>({1, 3, 4}) &&
            stored_rows_match(three, three_rows, auto_three),
        "automatic three-resource fixture publishes all correctly mapped finite caps");
  Highs force_three;
  build(force_three, three_raw);
  density::Settings force;
  force.enabled = true;
  const auto forced_three = density::add_root_cuts(force_three, three_raw, three_raw, 4, force);
  check(forced_three.added == 3 && forced_three.caps == auto_three.caps &&
            forced_three.original_columns == auto_three.original_columns,
        "automatic and force modes publish exactly the same three original-dual rows");
  Highs ordinary;
  check(!density::add_root_cuts(ordinary, three_raw, three_raw, 4, automatic).matched &&
            ordinary.getNumRow() == 0 && ordinary.getNumCol() == 0,
        "an ordinary target without the original KKT prefix is untouched");
  Highs integer_target;
  build(integer_target, three_raw);
  check(integer_target.changeColIntegrality(0, HighsVarType::kInteger) == HighsStatus::kOk,
        "actual integer-leader instrument is enabled");
  check(!density::add_root_cuts(integer_target, three_raw, three_raw, 4, automatic).matched &&
            integer_target.getNumRow() == three_rows,
        "automatic raw match cannot bypass actual integer-target refusal");
  const auto lower = target.getLp().col_lower_, upper = target.getLp().col_upper_;
  const auto types = target.getLp().integrality_;
  const auto pairs = target.getLp().bilevel_.pairs.size();
  const auto row_pairs = target.getLp().bilevel_.row_pairs.size();
  const auto off = density::add_root_cuts(target, raw, raw, 4);
  check(!off.enabled && !off.matched && off.added == 0 && target.getNumRow() == rows,
        "default-off explicit setting performs no binding or mutation");
  density::Settings on;
  on.enabled = true;
  const auto delivered = density::add_root_cuts(target, raw, raw, 4, on);
  check(delivered.matched && delivered.added == 2 && delivered.finite_caps == 2 &&
            delivered.unbounded_before == 2 &&
            delivered.original_columns == std::vector<int>({5, 7}) &&
            delivered.caps[0] >= 1. && delivered.caps[0] < 1. + 1e-12 &&
            delivered.caps[1] == 0. && stored_rows_match(target, rows, delivered),
        "publisher stores one finite unit-coefficient cap at each actual resource dual");
  check(target.getNumRow() == rows + 2 && target.getNumCol() == cols &&
            target.getLp().col_lower_ == lower && target.getLp().col_upper_ == upper &&
            target.getLp().integrality_ == types &&
            target.getLp().bilevel_.pairs.size() == pairs &&
            target.getLp().bilevel_.row_pairs.size() == row_pairs,
        "publication changes rows while preserving all bounds types and complementarity annotations");
  bool all_retained = true;
  for (int i = 0; i <= 20; ++i) {
    const double lambda = i / 20.;
    std::vector<double> point(cols, 0.);
    point[0] = .5;
    point[2] = 1.;
    point[3] = .5;
    point[4] = 3. - lambda;
    point[5] = lambda;
    point[6] = 1. - lambda;
    all_retained &= feasible_kkt(target, point);
    // Calibration: swapping caps onto the wrong resource excludes a genuine
    // optimal KKT selection. Mere same-width mapping cannot pass this oracle.
    if (i == 20)
      check(point[5] > delivered.caps[1], "reversed cap mutation provably removes an optimal KKT selection");
  }
  check(all_retained, "stored rows retain independently constructed optimal KKT selections across gate/resource ties");
  const auto duplicate = density::add_root_cuts(target, raw, raw, 4, on);
  check(duplicate.matched && duplicate.added == 0 && target.getNumRow() == rows + 2,
        "repeated publication refuses duplicate cap rows");
  const auto reversed_raw = fixture(1.5, true);
  Highs reversed;
  build(reversed, reversed_raw);
  const auto reordered = density::add_root_cuts(reversed, reversed_raw, reversed_raw, 4, on);
  check(reordered.added == 2 && reordered.original_columns == std::vector<int>({5, 7}) &&
            reordered.caps[0] == 0. && reordered.caps[1] >= 1. &&
            reordered.caps[1] < 1. + 1e-12 && stored_rows_match(reversed, rows, reordered),
        "resource permutation carries unequal zero/positive caps to their own original KKT duals");

  const auto tight_raw = fixture(1.);
  Highs tight;
  build(tight, tight_raw);
  std::vector<double> equality_point(cols, 0.);
  equality_point[2] = 1.;
  equality_point[5] = 3.;
  equality_point[9] = 2.;
  check(feasible_kkt(tight, equality_point) && equality_point[5] > 1.,
        "capacity equality counterexample has a true optimal KKT price three, disproving the non-strict load guard");
  const auto tight_rows = density::add_root_cuts(tight, tight_raw, tight_raw, 4, on);
  check(tight_rows.added == 2 && feasible_kkt(tight, equality_point),
        "strict certificate preserves the degenerate endpoint KKT selection");
  Highs positive_lb;
  build(positive_lb, tight_raw);
  positive_lb.changeColBounds(2, 1., kHighsInf);
  positive_lb.clearComplementarityData();
  for (int j = 0; j < 4; ++j) positive_lb.addComplementarityRowPair(1 + j, 4 + j);
  for (int j = 0; j < 2; ++j)
    positive_lb.addComplementarityPair(2 + j, 4 + tight_raw.lb_dual_pos(j), false);
  auto unsafe = equality_point;
  unsafe[5] = 17.;
  unsafe[8] = 14.;
  unsafe[9] = 16.;
  check(feasible_kkt(positive_lb, unsafe), "positive lower bound permits genuine arbitrarily high optimal resource prices");
  const auto refused_lb = density::add_root_cuts(positive_lb, tight_raw, tight_raw, 4, on);
  check(!refused_lb.matched && refused_lb.added == 0,
        "positive actual follower lower bound refuses at original KKT binding");
  const auto zero_raw = fixture(0.);
  Highs zero;
  build(zero, zero_raw);
  unsafe[2] = 0.;
  check(feasible_kkt(zero, unsafe), "zero resource RHS permits genuine arbitrarily high optimal resource prices");
  check(density::add_root_cuts(zero, zero_raw, zero_raw, 4, on).added == 0,
        "zero resource RHS refuses publication");
  const auto huge_raw = fixture(1., false, 1e17);
  Highs huge;
  build(huge, huge_raw);
  check(huge.setOptionValue("infinite_bound", 1e15) == HighsStatus::kOk,
        "backend infinity instrument accepts its supported finite threshold");
  const auto huge_rows = huge.getNumRow();
  const auto refused_huge = density::add_root_cuts(huge, huge_raw, huge_raw, 4, on);
  check(refused_huge.matched && refused_huge.added == 0 && huge.getNumRow() == huge_rows &&
            refused_huge.reason == "density cap RHS would become backend infinity",
        "finite mathematical cap that becomes backend infinity refuses before publishing any rows");
  Highs stale;
  build(stale, raw);
  check(!density::add_root_cuts(stale, raw, reversed_raw, 4, on).matched,
        "raw/built resource mismatch refuses before publication");
  return hbs_test::failures ? 1 : 0;
}
