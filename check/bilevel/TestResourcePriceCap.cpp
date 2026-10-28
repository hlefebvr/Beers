#include <Highs.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/core/resource_price_cap.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <vector>

#include "TestUtil.hpp"

namespace cap = highs::bilevel::core::resource_price_cap;
namespace packing = highs::bilevel::core::vector_price_bound;
namespace binding = highs::bilevel::core::packing_price_mixing_cuts;
namespace util = highs::bilevel::util;
using hbs_test::check;
namespace {
packing::Data data() {
  packing::Data d;
  d.item_count = 2;
  d.p = {3., 1.};
  d.follower_rows = {{{0, 1.}, {1, 1.}}, {{0, 2.}, {1, 1.}}};
  d.b = {1., 2.};
  return d;
}
util::InstanceData fixture(bool binary = false, double first_capacity = 1.,
                           bool permuted_resources = false) {
  util::InstanceData r;
  r.num_primal_vars = 4;
  r.ul_num_primal_vars = r.ll_num_primal_vars = 2;
  r.ul_num_primal_constraints = 1;
  r.ll_num_primal_constraints = 4;
  r.num_primal_constraints = 5;
  r.constraint_sense = {'>', '<', '<', '<', '<'};
  r.primal_vars.resize(4);
  r.A.add_entry(0, 0, -1.);
  r.A.add_entry(1, 0, -2.);
  r.a.add_entry(0, -2.);
  // Gate/resource/gate/resource order, reversed gate partners, asymmetric
  // leader budget. Resource local indices are 1,3, never the prefix 0,1.
  for (int i = 0; i < 2; ++i) {
    r.primal_vars.add_entry(i, 0., 1., binary ? 'B' : 'C', "x" + std::to_string(i));
    r.primal_vars.add_entry(2 + i, 0., kHighsInf, 'C', "y" + std::to_string(i));
    r.C.add_entry(1 - i, 1 + 2 * i, 1.);
    r.du.add_entry(2 + i, i == 0 ? 3. : 1.);
    r.dl.add_entry(2 + i, i == 0 ? 3. : 1.);
    r.ll_var_with_lb_idxs.push_back(2 + i);
  }
  // ModelBuilder requires row-ordered COO entries and ascending sparse RHS.
  // Keep the intended gate/resource interleaving while constructing that order.
  for (int local_row = 0; local_row < 4; ++local_row) {
    const int row = local_row + 1;
    if (local_row % 2 == 0) {
      r.D.add_entry(2 + local_row / 2, row, 1.);
      r.b.add_entry(row, 1.);
    } else {
      const int slot = local_row / 2;
      const int resource = permuted_resources ? 1 - slot : slot;
      r.D.add_entry(2, row, resource == 0 ? 1. : 2.);
      r.D.add_entry(3, row, 1.);
      r.b.add_entry(row, resource == 0 ? first_capacity : 2.);
    }
  }
  r.ll_num_var_with_lb = 2;
  return r;
}
void build(Highs& h, const util::InstanceData& raw) {
  util::hgs_init(h);
  util::ModelBuilder::hpr(h, raw);
  util::ModelBuilder::dual_lower_level(h, raw, 4);
  for (int j = 0; j < 4; ++j)
    check(h.addComplementarityRowPair(1 + j, 4 + j) == HighsStatus::kOk,
          "register original interleaved follower row pair");
  for (int j = 0; j < 2; ++j)
    check(h.addComplementarityPair(2 + j, 4 + raw.lb_dual_pos(j), false) ==
              HighsStatus::kOk,
          "register genuine zero lower-bound pair");
}
bool stored_row_matches(const Highs& h, const cap::Stats& stats) {
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  const int row = lp.num_row_ - 1;
  if (lp.row_lower_[row] != -kHighsInf || lp.row_upper_[row] != stats.upper ||
      lp.a_matrix_.start_[row + 1] - lp.a_matrix_.start_[row] !=
          HighsInt(stats.coefficients.size()))
    return false;
  for (size_t k = 0; k < stats.coefficients.size(); ++k) {
    const auto pos = lp.a_matrix_.start_[row] + k;
    if (lp.a_matrix_.index_[pos] != stats.original_columns[k] ||
        lp.a_matrix_.value_[pos] != stats.coefficients[k])
      return false;
  }
  return true;
}
bool feasible_kkt(const Highs& h, const std::vector<double>& point) {
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  if (point.size() != size_t(lp.num_col_)) return false;
  std::vector<double> activity(lp.num_row_, 0.);
  for (int j = 0; j < lp.num_col_; ++j)
    if (point[j] < lp.col_lower_[j] - 1e-12 ||
        point[j] > lp.col_upper_[j] + 1e-12)
      return false;
  for (int r = 0; r < lp.num_row_; ++r) {
    for (auto k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r + 1]; ++k)
      activity[r] += lp.a_matrix_.value_[k] * point[lp.a_matrix_.index_[k]];
    if (activity[r] < lp.row_lower_[r] - 1e-12 ||
        activity[r] > lp.row_upper_[r] + 1e-12)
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
struct BoundProbe {
  HighsModelStatus status = HighsModelStatus::kNotset;
  double price = 0.;
};
BoundProbe resource_bound_probe(const Highs& target, int col) {
  auto lp = target.getLp();
  lp.bilevel_.clear();
  lp.integrality_.clear();
  lp.col_cost_.assign(lp.num_col_, 0.);
  lp.col_cost_[col] = -1.;
  Highs solver;
  solver.setOptionValue("output_flag", false);
  solver.setOptionValue("solver", "simplex");
  solver.setOptionValue("presolve", "off");
  solver.setOptionValue("threads", 1);
  solver.setOptionValue("parallel", "off");
  solver.setOptionValue("time_limit", 1.);
  solver.setOptionValue("simplex_iteration_limit", 200000);
  check(solver.passModel(std::move(lp)) != HighsStatus::kError,
        "resource-bound instrument accepts its private ordinary LP");
  check(solver.run() != HighsStatus::kError,
        "resource-bound instrument completes its private ordinary LP");
  BoundProbe result;
  result.status = solver.getModelStatus();
  if (solver.getSolution().value_valid)
    result.price = solver.getSolution().col_value[col];
  return result;
}
}  // namespace

int main() {
  const auto d = data();
  const auto box = cap::certify_upper(d, {0., 0.});
  const auto price = cap::certify_upper(d, {3., 0.});
  check(box.valid && box.upper >= 4. && box.upper < 4. + 1e-12 &&
            price.valid && price.upper >= 3. && price.upper < 3. + 1e-12,
        "independent weak-dual arithmetic certifies box four and tight full-box three");
  const auto residual = cap::certify_upper(d, {.5, .25});
  check(residual.valid && residual.upper >= 3.25 && residual.upper < 3.25 + 1e-12,
        "positive item residuals compensate arbitrary non-dual-feasible prices");
  // For any availability the full-box maximum is at most three: p'y =
  // 3(y0+y1)-2y1<=3. Point y=(1,0) attains it when a=(1,1).
  bool full_box_retained = true;
  for (int i = 0; i <= 20; ++i)
    for (int j = 0; j <= 20; ++j) {
      const double y0 = i / 20., y1 = j / 20.;
      if (y0 + y1 <= 1. && 2 * y0 + y1 <= 2.)
        full_box_retained &= 3 * y0 + y1 <= residual.upper &&
                             3 * y0 + y1 <= price.upper;
    }
  check(full_box_retained,
        "upper certificates preserve independently enumerated feasible full-box responses");
  auto reordered = d;
  std::reverse(reordered.follower_rows.begin(), reordered.follower_rows.end());
  std::reverse(reordered.b.begin(), reordered.b.end());
  const auto reordered_price = cap::certify_upper(reordered, {0., 3.});
  check(reordered_price.valid && std::abs(reordered_price.upper - price.upper) < 1e-12,
        "permuted resource rows and matching prices preserve the same certified upper");
  auto poisoned = price;
  poisoned.valid = true;
  poisoned.upper = -100.;
  poisoned.residual_upper.assign(2, -100.);
  const auto rebuilt = cap::certify_upper(d, poisoned.prices);
  check(rebuilt.valid && rebuilt.upper == price.upper && rebuilt.upper != poisoned.upper,
        "cached validity upper and residual payload cannot enter the pure proof boundary");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  check(!cap::certify_upper(d, {-1., 0.}).valid &&
            !cap::certify_upper(d, {nan, 0.}).valid &&
            !cap::certify_upper(d, {0.}).valid,
        "negative nonfinite and malformed price guidance refuses");
  auto bad = d;
  bad.follower_rows[0] = {{1, 1.}, {0, 1.}};
  check(!cap::certify_upper(bad, {0., 0.}).valid,
        "noncanonical unsorted resource coordinates refuse");
  bad = d;
  bad.b[0] = 0.;
  check(!cap::certify_upper(bad, {0., 0.}).valid,
        "nonpositive resource capacity refuses");
  std::fenv_t environment;
  const bool saved = std::fegetenv(&environment) == 0;
  const int rounding = std::fegetround();
  const bool changed = std::fesetround(FE_UPWARD) == 0;
  const auto wrong_rounding = cap::certify_upper(d, {3., 0.});
  const bool restored = saved ? std::fesetenv(&environment) == 0 :
                                std::fesetround(rounding) == 0;
  check(saved && changed && restored && !wrong_rounding.valid,
        "unsupported rounding refuses and restores the full floating environment");

  const auto raw = fixture();
  Highs target;
  build(target, raw);
  const auto bound = binding::bind_original_kkt(target, raw, raw, 4);
  check(bound.valid && bound.data.leader_column == std::vector<int>({1, 0}) &&
            bound.data.follower_row == std::vector<int>({1, 3}) &&
            bound.resource_dual_columns == std::vector<int>({5, 7}),
        "strict binding detects asymmetric reversed gates and interleaved resource duals");
  const auto rows = target.getNumRow(), cols = target.getNumCol();
  const auto lower = target.getLp().col_lower_, upper = target.getLp().col_upper_;
  const auto integrality = target.getLp().integrality_;
  const auto pairs = target.getLp().bilevel_.pairs.size();
  const auto row_pairs = target.getLp().bilevel_.row_pairs.size();
  unsetenv("HBS_RESOURCE_PRICE_CAP_CUT");
  const auto off = cap::add_root_cut(target, raw, raw, 4, 2.);
  check(!off.enabled && !off.matched && off.lp_solves == 0 && target.getNumRow() == rows,
        "default-off control does no binding LP or mutation");
  setenv("HBS_RESOURCE_PRICE_CAP_CUT", "1", 1);
  const auto no_wall = cap::add_root_cut(target, raw, raw, 4, 0.);
  cap::Settings no_iterations;
  no_iterations.max_simplex_iterations = 0;
  const auto no_work = cap::add_root_cut(target, raw, raw, 4, 2., no_iterations);
  check(!no_wall.matched && !no_work.matched && no_wall.lp_solves == 0 &&
            no_work.lp_solves == 0 && target.getNumRow() == rows,
        "zero wall or LP iteration allowance refuses before any binding or mutation");
  const auto poisoned_publish = cap::add_price_cut(target, raw, raw, 4, {nan, 0.}, 2.);
  check(poisoned_publish.matched && poisoned_publish.added == 0 && target.getNumRow() == rows,
        "explicit publisher independently refuses poisoned price guidance");
  const auto before = resource_bound_probe(target, 5);
  check(before.status == HighsModelStatus::kUnbounded,
        "uncapped ordinary relaxation exposes a genuinely unbounded resource-dual instrument");
  const auto delivered = cap::add_price_cut(target, raw, raw, 4, {3., 0.}, 2.);
  check(delivered.matched && delivered.added == 1 && delivered.lp_solves == 0 &&
            delivered.original_columns == std::vector<int>({5, 7}) &&
            delivered.coefficients == std::vector<double>({1., 2.}) &&
            delivered.unbounded_before == 2 && delivered.finite_implied == 2 &&
            stored_row_matches(target, delivered),
        "actual publisher adds one constant resource-price cap at the canonical original dual indices");
  check(target.getNumCol() == cols && target.getNumRow() == rows + 1 &&
            target.getLp().col_lower_ == lower && target.getLp().col_upper_ == upper &&
            target.getLp().integrality_ == integrality &&
            target.getLp().bilevel_.pairs.size() == pairs &&
            target.getLp().bilevel_.row_pairs.size() == row_pairs,
        "publication changes only one row and leaves bounds types and complementarity annotations intact");
  const auto after = resource_bound_probe(target, 5);
  check(after.status == HighsModelStatus::kOptimal && after.price > 3. - 1e-7 &&
            after.price <= delivered.upper + 1e-7,
        "the actual stored row converts the formerly unbounded resource-dual LP direction into a finite bound");
  int selections = 0;
  bool retained = true;
  for (int i = 0; i <= 12; ++i)
    for (int j = 0; j <= 6; ++j) {
      const double lambda0 = i / 4., lambda1 = j / 4.;
      if (lambda0 + 2 * lambda1 > 3. || lambda0 + lambda1 < 1.) continue;
      std::vector<double> point(cols, 0.);
      point[2] = 1.;
      point[4] = 3. - lambda0 - 2 * lambda1;
      point[5] = lambda0;
      point[7] = lambda1;
      point[9] = lambda0 + lambda1 - 1.;
      retained &= feasible_kkt(target, point);
      ++selections;
    }
  check(retained && selections >= 20,
        "stored row retains independently constructed full optimal KKT points across resource gate and lower-dual ties");
  const auto duplicate = cap::add_root_cut(target, raw, raw, 4, 2.);
  check(duplicate.matched && duplicate.added == 0 && duplicate.lp_solves == 0 &&
            target.getNumRow() == rows + 1,
        "an already published row refuses before a second guidance LP");

  Highs reordered_target;
  const auto reordered_raw = fixture(false, 1., true);
  build(reordered_target, reordered_raw);
  const auto reordered_row = cap::add_price_cut(reordered_target, reordered_raw,
                                               reordered_raw, 4, {0., 3.}, 2.);
  check(reordered_row.added == 1 && reordered_row.original_columns == std::vector<int>({5, 7}) &&
            reordered_row.coefficients == std::vector<double>({2., 1.}) &&
            stored_row_matches(reordered_target, reordered_row),
        "resource row permutation maps each unequal capacity to its own actual KKT dual");
  Highs tiny_target;
  const auto tiny_raw = fixture(false, 1e-10);
  build(tiny_target, tiny_raw);
  const auto tiny = cap::add_price_cut(tiny_target, tiny_raw, tiny_raw, 4, {0., 0.}, 2.);
  check(tiny.added == 1 && tiny.omitted_tiny == 1 && tiny.finite_implied == 1 &&
            tiny.original_columns == std::vector<int>({7}) &&
            tiny.coefficients == std::vector<double>({2.}) && stored_row_matches(tiny_target, tiny),
        "actual backend row safely omits positive tiny capacity only in the weakening direction");
  Highs positive_lb;
  build(positive_lb, raw);
  positive_lb.changeColBounds(2, 1., kHighsInf);
  positive_lb.clearComplementarityData();
  for (int j = 0; j < 4; ++j)
    positive_lb.addComplementarityRowPair(1 + j, 4 + j);
  for (int j = 0; j < 2; ++j)
    positive_lb.addComplementarityPair(2 + j, 4 + raw.lb_dual_pos(j), false);
  std::vector<double> unsafe_selection(cols, 0.);
  unsafe_selection[2] = 1.;
  unsafe_selection[5] = 17.;
  unsafe_selection[8] = 14.;
  unsafe_selection[9] = 16.;
  check(feasible_kkt(positive_lb, unsafe_selection) &&
            unsafe_selection[5] > price.upper,
        "positive-lower-bound counterexample is a true optimal KKT selection that the proposed cap would cut");
  const auto refused_lb = cap::add_root_cut(positive_lb, raw, raw, 4, 2.);
  check(!refused_lb.matched && refused_lb.added == 0 && refused_lb.lp_solves == 0,
        "positive actual follower lower bound refuses before LP because its negative SD term invalidates an all-dual cap");
  auto stale = raw;
  stale.b.clear();
  for (int i = 0; i < raw.b.num_nonzeros(); ++i)
    stale.b.add_entry(raw.b.index(i), raw.b.value(i) / 2.);
  Highs stale_target;
  build(stale_target, raw);
  check(!cap::add_root_cut(stale_target, raw, stale, 4, 2.).matched,
        "stale raw versus built capacities refuse");
  const auto binary_raw = fixture(true);
  Highs binary;
  build(binary, binary_raw);
  const auto refused_integer = cap::add_root_cut(binary, binary_raw, binary_raw, 4, 2.);
  check(!refused_integer.matched && refused_integer.lp_solves == 0 && refused_integer.added == 0,
        "integer leader target refuses before any packing guidance LP");

  cap::Settings box_mode;
  box_mode.mode = 0;
  Highs box_target;
  build(box_target, raw);
  const auto live_box = cap::add_root_cut(box_target, raw, raw, 4, 2., box_mode);
  check(live_box.added == 1 && live_box.lp_solves == 0 && live_box.source == "box" &&
            live_box.upper >= 4. && live_box.upper < 4. + 1e-12,
        "box mode publishes the independently valid price-zero cap without a guidance LP");
  Highs lp_target;
  build(lp_target, raw);
  const auto live_lp = cap::add_root_cut(lp_target, raw, raw, 4, 2.);
  check(live_lp.added == 1 && live_lp.lp_solves == 1 && live_lp.simplex_iterations <= 200000 &&
            live_lp.source == "packing-lp-prices" && live_lp.upper >= 3. &&
            live_lp.upper < 3. + 1e-7 && live_lp.finite_implied == 2,
        "one bounded serial packing LP supplies prices for an independently recertified tighter global cap");
  setenv("HBS_RESOURCE_PRICE_CAP_MODE", "0", 1);
  check(cap::guidance_mode() == 0, "box guidance mode is explicit");
  setenv("HBS_RESOURCE_PRICE_CAP_MODE", "2", 1);
  check(cap::guidance_mode() == 1, "unsupported guidance mode restores one-LP default");
  unsetenv("HBS_RESOURCE_PRICE_CAP_MODE");
  unsetenv("HBS_RESOURCE_PRICE_CAP_CUT");
  return hbs_test::failures ? 1 : 0;
}
