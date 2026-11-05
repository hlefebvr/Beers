#include <Highs.h>
#include <bilevel/core/packing_resource_response_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>

#include <cmath>
#include <cstdlib>
#include <vector>

#include "TestUtil.hpp"

namespace response = highs::bilevel::core::packing_resource_response_cuts;
namespace packing = highs::bilevel::core::vector_price_bound;
namespace util = highs::bilevel::util;
using hbs_test::check;
namespace {
packing::Data data() {
  packing::Data d;
  d.item_count = 2;
  d.p = {3., 1.};
  d.follower_rows = {{{0, 1.}, {1, 1.}}, {{0, 1.}, {1, 1.}}};
  d.b = {1.5, 1.5};
  return d;
}
util::InstanceData fixture() {
  util::InstanceData r;
  r.num_primal_vars = 4;
  r.ul_num_primal_vars = r.ll_num_primal_vars = 2;
  r.ul_num_primal_constraints = 1;
  r.ll_num_primal_constraints = 4;
  r.num_primal_constraints = 5;
  r.constraint_sense.assign(5, '<');
  r.constraint_sense[0] = '>';
  r.primal_vars.resize(4);
  r.a.add_entry(0, -1.);
  for (int i = 0; i < 2; ++i) {
    r.A.add_entry(i, 0, -1.);
    r.primal_vars.add_entry(i, 0., 1., 'C', "x" + std::to_string(i));
    r.primal_vars.add_entry(2 + i, 0., kHighsInf, 'C', "y" + std::to_string(i));
    r.du.add_entry(2 + i, i == 0 ? 3. : 1.);
    r.dl.add_entry(2 + i, i == 0 ? 3. : 1.);
    r.ll_var_with_lb_idxs.push_back(2 + i);
  }
  for (int row = 1; row <= 4; ++row) {
    if (row % 2) {
      const int i = (row - 1) / 2;
      r.C.add_entry(1 - i, row, 1.);
      r.D.add_entry(2 + i, row, 1.);
      r.b.add_entry(row, 1.);
    } else {
      r.D.add_entry(2, row, 1.);
      r.D.add_entry(3, row, 1.);
      r.b.add_entry(row, 1.5);
    }
  }
  r.ll_num_var_with_lb = 2;
  return r;
}
void build(Highs& h, const util::InstanceData& raw) {
  util::hgs_init(h);
  util::ModelBuilder::hpr(h, raw);
  util::ModelBuilder::dual_lower_level(h, raw, 4);
  for (int r = 0; r < 4; ++r)
    check(h.addComplementarityRowPair(1 + r, 4 + r) == HighsStatus::kOk,
          "register original interleaved row pair");
  for (int i = 0; i < 2; ++i)
    check(h.addComplementarityPair(2 + i, 4 + raw.lb_dual_pos(i), false) == HighsStatus::kOk,
          "register genuine lower complementarity");
}
bool linear_feasible(const Highs& h, const std::vector<double>& point,
                     bool check_pairs = false) {
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  if (point.size() != size_t(lp.num_col_)) return false;
  for (int i = 0; i < lp.num_col_; ++i)
    if (point[i] < lp.col_lower_[i] - 1e-12 || point[i] > lp.col_upper_[i] + 1e-12)
      return false;
  std::vector<double> activity(lp.num_row_, 0.);
  for (int r = 0; r < lp.num_row_; ++r) {
    for (auto k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r + 1]; ++k)
      activity[r] += lp.a_matrix_.value_[k] * point[lp.a_matrix_.index_[k]];
    if (activity[r] < lp.row_lower_[r] - 1e-12 || activity[r] > lp.row_upper_[r] + 1e-12)
      return false;
  }
  if (check_pairs) {
    for (const auto& pair : lp.bilevel_.pairs)
      if (std::abs((point[pair.first] - pair.bound_val) * point[pair.second]) > 1e-12)
        return false;
    for (const auto& pair : lp.bilevel_.row_pairs)
      if (std::abs((activity[pair.first] - pair.bound_val) * point[pair.second]) > 1e-12)
        return false;
  }
  return true;
}
}  // namespace

int main() {
  unsetenv("HBS_PACKING_RESOURCE_RESPONSE_CUTS");
  check(!response::enabled(), "resource-response family remains default off");
  setenv("HBS_PACKING_RESOURCE_RESPONSE_CUTS", "1", 1);
  check(response::enabled(), "explicit activation fires");
  unsetenv("HBS_PACKING_RESOURCE_RESPONSE_CUTS");
  const auto d = data();
  const auto cert = response::certify(d);
  check(cert.valid && cert.items.size() == 2 && !cert.items[0].active && cert.items[1].active &&
            cert.items[1].resource_upper >= 2. && cert.items[1].response_coefficient >= 1.,
        "independent density caps create one active nonredundant item chord");
  const auto& item = cert.items[1];
  check(item.rhs >= item.resource_upper &&
            (long double)item.rhs >= 1.L + item.response_coefficient,
        "represented RHS independently encloses both disjunctive branches");
  auto repeated = d;
  repeated.follower_rows.assign(5, d.follower_rows[0]);
  repeated.b.assign(5, 1.5);
  const auto aggregate = response::certify(repeated);
  check(aggregate.valid && aggregate.profit_box_upper >= 4. &&
            aggregate.profit_upper < 3.50000000001 &&
            2.L * aggregate.profit_upper >= 7.L &&
            aggregate.profit_prices.size() == 5 &&
            aggregate.items[1].resource_box_upper >= 5. &&
            aggregate.items[1].resource_upper < 2.5 &&
            3.L * aggregate.items[1].resource_upper >= 7.L &&
            aggregate.items[1].support_price > 0.,
        "ALL-KKT weak-dual profit upper tightens five independent item price caps from five to seven thirds");
  check(aggregate.items[1].resource_upper <= aggregate.items[1].resource_box_upper &&
            aggregate.items[1].rhs >= aggregate.items[1].resource_upper &&
            (long double)aggregate.items[1].rhs >=
                1.L + aggregate.items[1].response_coefficient,
        "aggregate strengthening retains independently enclosed response branches");
  // With p=1, U=2, this point satisfies y+nu/U<=1 and stationarity
  // S+eta-nu=p, but violates S+(U-p)y<=U.
  const double y = .5, s = 1.75, eta = 0., nu = .75;
  check(s + eta - nu == 1. && y + nu / 2. <= 1. &&
            s + item.response_coefficient * y > item.rhs + .1,
        "new row is strictly stronger than ordinary lower-dual pair hull");
  auto bad = d;
  bad.b[0] = 0.;
  check(!response::certify(bad).valid, "zero resource capacity refuses");
  bad = d;
  bad.follower_rows[1][0].value = -1.;
  check(!response::certify(bad).valid, "negative packing coefficient refuses");

  const auto raw = fixture();
  Highs h;
  build(h, raw);
  const auto old_lp = h.getLp();
  const int rows = h.getNumRow();
  std::vector<double> valid(h.getNumCol(), 0.);
  valid[1] = .5; valid[2] = .5; valid[3] = 1.;
  valid[4] = 2.; valid[5] = 1.;
  check(linear_feasible(h, valid, true), "attained exact witness satisfies actual KKT rows and all complementarity");
  std::vector<double> witness(h.getNumCol(), 0.);
  witness[0] = .5; witness[2] = 1.; witness[3] = .5;
  witness[4] = 1.25; witness[5] = .875; witness[7] = .875;
  witness[4 + raw.lb_dual_pos(1)] = .75;
  check(linear_feasible(h, witness) && !linear_feasible(h, witness, true),
        "strictness point satisfies actual KKT linear rows while violating lower complementarity");
  check(!response::add_root_cuts(h, raw, raw, 4).enabled && h.getNumRow() == rows,
        "default direct-call setting does no work or mutation");
  response::Settings settings;
  settings.enabled = true;
  const auto added = response::add_root_cuts(h, raw, raw, 4, 10., settings);
  check(added.matched && added.added == 1 && h.getNumRow() == rows + 1 &&
            added.resource_columns == std::vector<int>({5, 7}),
        "one actual all-resource row uses nonprefix dual mapping");
  check(linear_feasible(h, valid, true) && !linear_feasible(h, witness),
        "actual published row retains a KKT point and cuts the pair-hull-feasible relaxation point");
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  const auto k = lp.a_matrix_.start_[rows];
  check(lp.a_matrix_.start_[rows + 1] == k + 3 &&
            lp.a_matrix_.index_[k] == 3 && lp.a_matrix_.index_[k + 1] == 5 && lp.a_matrix_.index_[k + 2] == 7 &&
            lp.a_matrix_.value_[k] == added.rows[0].coefficients[0] &&
            lp.a_matrix_.value_[k + 1] == 1. && lp.a_matrix_.value_[k + 2] == 1. &&
            lp.row_upper_[rows] == added.rows[0].rhs,
        "actual stored chord coefficients and RHS equal the represented certificate");
  check(lp.col_lower_ == old_lp.col_lower_ && lp.col_upper_ == old_lp.col_upper_ &&
            lp.integrality_ == old_lp.integrality_ &&
            lp.bilevel_.pairs.size() == old_lp.bilevel_.pairs.size() &&
            lp.bilevel_.row_pairs.size() == old_lp.bilevel_.row_pairs.size(),
        "publication leaves bounds, types and pair registration intact");
  check(response::add_root_cuts(h, raw, raw, 4, 10., settings).added == 0 && h.getNumRow() == rows + 1,
        "duplicate item rows are not published");
  Highs missing;
  build(missing, raw);
  missing.clearComplementarityData();
  check(!response::add_root_cuts(missing, raw, raw, 4, 10., settings).matched,
        "missing actual complementarity refuses");
  Highs changed;
  build(changed, raw);
  changed.changeRowBounds(1, -kHighsInf, .5);
  check(!response::add_root_cuts(changed, raw, raw, 4, 10., settings).matched,
        "changed gate RHS refuses");
  Highs integer;
  build(integer, raw);
  integer.changeColIntegrality(0, HighsVarType::kInteger);
  check(!response::add_root_cuts(integer, raw, raw, 4, 10., settings).matched,
        "integer target refuses LP-LP facade");
  Highs no_time;
  build(no_time, raw);
  settings.time_limit = 0.;
  check(response::add_root_cuts(no_time, raw, raw, 4, 10., settings).added == 0 &&
            no_time.getNumRow() == rows,
        "zero shared allowance leaves model untouched");
  return 0;
}
