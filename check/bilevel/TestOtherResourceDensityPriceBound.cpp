#include <Highs.h>
#include <bilevel/core/density_resource_price_bound.h>
#include <bilevel/core/other_resource_density_price_bound.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <vector>

#include "TestUtil.hpp"

namespace other = highs::bilevel::core::other_resource_density_price_bound;
namespace density = highs::bilevel::core::density_resource_price_bound;
namespace packing = highs::bilevel::core::vector_price_bound;
namespace util = highs::bilevel::util;
using hbs_test::check;
namespace {
packing::Data data() {
  packing::Data d;
  d.item_count = 3;
  d.p = {3., 2., 1.};
  d.follower_rows = {{{0, 1.}, {1, 1.}, {2, 1.}},
                     {{0, 1.}, {1, 1.}, {2, .125}}};
  d.b = {1.5, .875};
  return d;
}
util::InstanceData fixture() {
  util::InstanceData r;
  r.num_primal_vars = 6;
  r.ul_num_primal_vars = r.ll_num_primal_vars = 3;
  r.ul_num_primal_constraints = 1;
  r.ll_num_primal_constraints = 5;
  r.num_primal_constraints = 6;
  r.constraint_sense.assign(6, '<');
  r.constraint_sense[0] = '>';
  r.primal_vars.resize(6);
  r.a.add_entry(0, -2.);
  const double p[] = {3., 2., 1.};
  for (int i = 0; i < 3; ++i) {
    r.primal_vars.add_entry(i, 0., 1., 'C', "x" + std::to_string(i));
    r.primal_vars.add_entry(3 + i, 0., kHighsInf, 'C', "y" + std::to_string(i));
    r.A.add_entry(i, 0, -1.);
    r.du.add_entry(3 + i, p[i]);
    r.dl.add_entry(3 + i, p[i]);
    r.ll_var_with_lb_idxs.push_back(3 + i);
  }
  // Gates interleaved with resources; leader partners reversed. Actual
  // target resource dual is column 7, not first_dual+resource ordinal.
  for (int row = 1; row <= 5; ++row) {
    if (row % 2) {
      const int item = (row - 1) / 2;
      r.C.add_entry(2 - item, row, 1.);
      r.D.add_entry(3 + item, row, 1.);
      r.b.add_entry(row, 1.);
    } else {
      for (int i = 0; i < 3; ++i)
        r.D.add_entry(3 + i, row, row == 4 && i == 2 ? .125 : 1.);
      r.b.add_entry(row, row == 2 ? 1.5 : .875);
    }
  }
  r.ll_num_var_with_lb = 3;
  return r;
}
void build(Highs& h, const util::InstanceData& raw) {
  util::hgs_init(h);
  util::ModelBuilder::hpr(h, raw);
  util::ModelBuilder::dual_lower_level(h, raw, 6);
  for (int row = 0; row < 5; ++row)
    check(h.addComplementarityRowPair(1 + row, 6 + row) == HighsStatus::kOk,
          "register interleaved actual row pair");
  for (int i = 0; i < 3; ++i)
    check(h.addComplementarityPair(3 + i, 6 + raw.lb_dual_pos(i), false) == HighsStatus::kOk,
          "register actual zero-lower-bound complementarity");
}
bool feasible(const Highs& h, const std::vector<double>& point) {
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  if (point.size() != size_t(lp.num_col_)) return false;
  std::vector<double> activity(lp.num_row_, 0.);
  for (int i = 0; i < lp.num_col_; ++i)
    if (point[i] < lp.col_lower_[i] - 1e-12 || point[i] > lp.col_upper_[i] + 1e-12)
      return false;
  for (int row = 0; row < lp.num_row_; ++row) {
    for (auto k = lp.a_matrix_.start_[row]; k < lp.a_matrix_.start_[row + 1]; ++k)
      activity[row] += lp.a_matrix_.value_[k] * point[lp.a_matrix_.index_[k]];
    if (activity[row] < lp.row_lower_[row] - 1e-12 || activity[row] > lp.row_upper_[row] + 1e-12)
      return false;
  }
  for (const auto& pair : lp.bilevel_.pairs)
    if (std::abs((point[pair.first] - pair.bound_val) * point[pair.second]) > 1e-12)
      return false;
  for (const auto& pair : lp.bilevel_.row_pairs)
    if (std::abs((activity[pair.first] - pair.bound_val) * point[pair.second]) > 1e-12)
      return false;
  return true;
}
}  // namespace

int main() {
  unsetenv("HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND");
  check(!other::enabled(), "new family is default off");
  setenv("HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND", "1", 1);
  check(other::enabled(), "explicit feature gate fires");
  setenv("HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND", "off", 1);
  check(!other::enabled(), "shared boolean parser accepts off");
  unsetenv("HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND");
  unsetenv("HBS_OTHER_RESOURCE_DENSITY_SECONDS");
  check(other::root_time_limit() == 2., "default preparation allowance is two seconds");
  setenv("HBS_OTHER_RESOURCE_DENSITY_SECONDS", "100", 1);
  check(other::root_time_limit() == 10., "preparation allowance is capped");
  setenv("HBS_OTHER_RESOURCE_DENSITY_SECONDS", "nan", 1);
  check(other::root_time_limit() == 2., "nonfinite allowance retains default");
  setenv("HBS_OTHER_RESOURCE_DENSITY_SECONDS", "0", 1);
  check(other::root_time_limit() == 0., "zero disables preparation work");
  unsetenv("HBS_OTHER_RESOURCE_DENSITY_SECONDS");

  const auto d = data();
  const auto old = density::certify(d);
  const auto proof = other::certify(d, 0, std::nextafter(1., 2.), {0., 1.});
  check(old.valid && old.resources[0].cap >= 2. && proof.valid && proof.cap < 2. &&
            proof.load_upper < d.b[0] && proof.possibly_high_items == 2,
        "other-resource certificate strictly improves rowwise density on nonredundant target");
  check(!other::certify(d, 0, .5, {0., 1.}).valid,
        "false smaller cap fails its independent weak-dual certificate");
  check(!other::certify(d, 0, 1., {0., 0.}).valid,
        "uncertain critical tie is conservatively included");
  check(!other::certify(d, 0, 1., {1., 1.}).valid,
        "target resource price cannot enter target consumption proof");
  check(!other::certify(d, 0, 1., {0., -1.}).valid &&
            !other::certify(d, 0, 1., {0., std::numeric_limits<double>::infinity()}).valid &&
            !other::certify(d, 0, 1., {0.}).valid,
        "negative, nonfinite and dimension-mismatched guidance refuses");
  check(!other::certify(d, -1, 1., {0., 1.}).valid &&
            !other::certify(d, 2, 1., {0., 1.}).valid &&
            !other::certify(d, 0, -1., {0., 1.}).valid,
        "invalid target and cap refuse");
  auto bad = d;
  bad.b[0] = 0.;
  check(!other::certify(bad, 0, 1., {0., 1.}).valid, "zero target capacity refuses");
  bad = d;
  bad.follower_rows[1][0].value = -1.;
  check(!other::certify(bad, 0, 1., {0., 1.}).valid, "negative other-resource coefficient refuses");
  bad = d;
  bad.follower_rows[1][1].column = 0;
  check(!other::certify(bad, 0, 1., {0., 1.}).valid, "duplicate sparse coefficient refuses");
  bad = d;
  bad.item_count = 2001;
  check(!other::certify(bad, 0, 1., {0., 1.}).valid, "oversized dimensions refuse");
  packing::Data equality;
  equality.item_count = 2;
  equality.p = {3., 1.};
  equality.follower_rows = {{{0, 1.}, {1, 1.}}, {}};
  equality.b = {1., 1.};
  check(!other::certify(equality, 0, std::nextafter(1., 2.), {0., 0.}).valid,
        "capacity equality is not relaxed with a tolerance");
  if (std::fesetround(FE_UPWARD) == 0) {
    check(!other::certify(d, 0, 1., {0., 1.}).valid, "unsupported rounding mode refuses");
    check(std::fesetround(FE_TONEAREST) == 0, "restore nearest rounding");
  }

  const auto raw = fixture();
  Highs h;
  build(h, raw);
  std::vector<double> point(h.getNumCol(), 0.);
  // a=(.5,0,1), x in reversed gate-partner order, y=(.5,0,1).
  point[0] = 0.; point[1] = 1.; point[2] = .5;
  point[3] = .5; point[5] = 1.;
  point[6] = 2.; point[7] = 1.; point[8] = 1.;
  check(feasible(h, point), "exact follower-optimal KKT witness attains target price one");
  const auto old_lp = h.getLp();
  const int rows = h.getNumRow();
  const auto off = other::add_root_cuts(h, raw, raw, 6);
  check(!off.enabled && off.added == 0 && h.getNumRow() == rows,
        "direct API is disabled by default without mutating model");
  other::Settings settings;
  settings.enabled = true;
  const auto added = other::add_root_cuts(h, raw, raw, 6, 10., settings);
  check(added.matched && added.added >= 1 && added.lp_solves >= 1 &&
            h.getNumRow() == rows + added.added,
        "serial guidance independently certifies and publishes actual stronger caps");
  bool target_seen = false;
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  for (int i = 0; i < added.added; ++i) {
    const int row = rows + i;
    const auto k = lp.a_matrix_.start_[row];
    check(lp.a_matrix_.start_[row + 1] == k + 1 &&
              lp.a_matrix_.value_[k] == 1. &&
              lp.a_matrix_.index_[k] == added.original_columns[i] &&
              lp.row_upper_[row] == added.caps[i] && lp.row_lower_[row] == -kHighsInf,
          "published eager row has the independently certified unit coefficient and RHS");
    if (added.follower_rows[i] == 1) {
      target_seen = added.original_columns[i] == 7 && added.caps[i] < 2. && added.caps[i] >= 1.;
    }
    check(other::certify(d, added.certificates[i].resource, added.caps[i],
                          added.certificates[i].prices).valid,
          "every published proof independently replays from canonical data");
  }
  check(target_seen && feasible(h, point),
        "nonprefix resource mapping is exact and attained KKT witness survives");
  check(lp.col_lower_ == old_lp.col_lower_ && lp.col_upper_ == old_lp.col_upper_ &&
            lp.integrality_ == old_lp.integrality_ &&
            lp.bilevel_.pairs.size() == old_lp.bilevel_.pairs.size() &&
            lp.bilevel_.row_pairs.size() == old_lp.bilevel_.row_pairs.size(),
        "publication preserves column bounds, types and registered complementarity");
  const int after = h.getNumRow();
  check(other::add_root_cuts(h, raw, raw, 6, 10., settings).added == 0 && h.getNumRow() == after,
        "duplicate publication is refused");
  Highs missing;
  build(missing, raw);
  missing.clearComplementarityData();
  check(!other::add_root_cuts(missing, raw, raw, 6, 10., settings).matched,
        "missing actual lower/resource complementarity refuses");
  Highs changed;
  build(changed, raw);
  changed.changeRowBounds(2, -kHighsInf, 1.);
  check(!other::add_root_cuts(changed, raw, raw, 6, 10., settings).matched,
        "actual resource RHS mutation refuses");
  Highs integer;
  build(integer, raw);
  integer.changeColIntegrality(0, HighsVarType::kInteger);
  check(!other::add_root_cuts(integer, raw, raw, 6, 10., settings).matched,
        "integer target columns refuse this LP-LP facade");
  Highs budget;
  build(budget, raw);
  settings.time_limit = 0.;
  check(other::add_root_cuts(budget, raw, raw, 6, 10., settings).added == 0 &&
            budget.getNumRow() == rows,
        "zero shared allowance does no LP work or model mutation");
  return 0;
}
