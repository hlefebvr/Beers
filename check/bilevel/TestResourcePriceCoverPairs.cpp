#include <Highs.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/core/resource_price_cover_pairs.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <vector>

#include "TestUtil.hpp"

namespace cover = highs::bilevel::core::resource_price_cover_pairs;
namespace packing = highs::bilevel::core::vector_price_bound;
namespace binding = highs::bilevel::core::packing_price_mixing_cuts;
namespace util = highs::bilevel::util;
using hbs_test::check;
namespace {
packing::Data data(bool enlarged = false) {
  packing::Data d;
  d.item_count = 2;
  d.p = {1., 1.};
  d.follower_rows = enlarged ?
      std::vector<packing::Row>{{{0, 1.}, {1, .5}}, {{0, .5}, {1, 1.}}} :
      std::vector<packing::Row>{{{0, 1.}, {1, .5}}, {{0, 1.}, {1, .25}}};
  d.b = enlarged ? std::vector<double>{1., 1.} : std::vector<double>{1., .75};
  return d;
}
util::InstanceData fixture(bool reversed = false, bool enlarged = false) {
  const auto d = data(enlarged);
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
  for (int i = 0; i < 2; ++i) {
    r.primal_vars.add_entry(i, 0., 1., 'C', "x" + std::to_string(i));
    r.primal_vars.add_entry(2 + i, 0., kHighsInf, 'C', "y" + std::to_string(i));
    r.C.add_entry(1 - i, 1 + 2 * i, 1.);
    r.du.add_entry(2 + i, 1.);
    r.dl.add_entry(2 + i, 1.);
    r.ll_var_with_lb_idxs.push_back(2 + i);
  }
  for (int local = 0; local < 4; ++local) {
    const int row = local + 1;
    if (local % 2 == 0) {
      r.D.add_entry(2 + local / 2, row, 1.);
      r.b.add_entry(row, 1.);
    } else {
      const int resource = reversed ? 1 - local / 2 : local / 2;
      for (const auto& e : d.follower_rows[resource]) r.D.add_entry(2 + e.column, row, e.value);
      r.b.add_entry(row, d.b[resource]);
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
          "register interleaved original follower row pair");
  for (int j = 0; j < 2; ++j)
    check(h.addComplementarityPair(2 + j, 4 + raw.lb_dual_pos(j), false) == HighsStatus::kOk,
          "register original zero lower-bound pair");
}
bool feasible_kkt(const Highs& h, const std::vector<double>& point) {
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  if (point.size() != size_t(lp.num_col_)) return false;
  std::vector<double> activity(lp.num_row_, 0.);
  for (int j = 0; j < lp.num_col_; ++j)
    if (point[j] < lp.col_lower_[j] - 1e-12 || point[j] > lp.col_upper_[j] + 1e-12) return false;
  for (int r = 0; r < lp.num_row_; ++r) {
    for (auto k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r + 1]; ++k)
      activity[r] += lp.a_matrix_.value_[k] * point[lp.a_matrix_.index_[k]];
    if (activity[r] < lp.row_lower_[r] - 1e-12 || activity[r] > lp.row_upper_[r] + 1e-12) return false;
  }
  for (const auto& p : lp.bilevel_.pairs)
    if (std::abs((point[p.first] - p.bound_val) * point[p.second]) > 1e-12) return false;
  for (const auto& p : lp.bilevel_.row_pairs)
    if (std::abs((activity[p.first] - p.bound_val) * point[p.second]) > 1e-12) return false;
  return true;
}
bool stored_rows_match(const Highs& h, int first_row, const cover::Stats& stats) {
  auto lp = h.getLp();
  lp.a_matrix_.ensureRowwise();
  if (stats.added != int(stats.rows.size())) return false;
  for (size_t r = 0; r < stats.rows.size(); ++r) {
    const int row = first_row + r;
    const auto& proof = stats.rows[r];
    if (lp.row_lower_[row] != -kHighsInf || lp.row_upper_[row] != 1. ||
        lp.a_matrix_.start_[row + 1] - lp.a_matrix_.start_[row] != HighsInt(proof.columns.size())) return false;
    for (size_t j = 0; j < proof.columns.size(); ++j) {
      const auto k = lp.a_matrix_.start_[row] + j;
      if (lp.a_matrix_.index_[k] != proof.columns[j] || lp.a_matrix_.value_[k] != proof.coefficients[j]) return false;
    }
  }
  return true;
}
// The exact dyadic witness in resource-price-cover-pairs-analytic.json:
// it passes the raw-box KKT LP, individual pair hulls and full native SD EF,
// but violates the price-cover row. This is no current-root capture claim.
bool native_ef_witness(const cover::PairCertificate& proof) {
  const double x[] = {.375, .5}, y[] = {.625, .5};
  const double lambda[] = {.625, .625}, eta[] = {0., .53125}, nu[] = {.25, 0.}, z[] = {0., .5};
  const double f[2][2] = {{1., .5}, {1., .25}}, b[] = {1., .75};
  bool valid = x[0] + x[1] <= 1.;
  double aggregate = 0., profit = y[0] + y[1], base = 0.;
  for (int r = 0; r < 2; ++r) {
    const double slack = b[r] - f[r][0] * y[0] - f[r][1] * y[1];
    valid &= slack >= 0 && lambda[r] + slack / b[r] <= 1.;
    aggregate += b[r] * lambda[r];
  }
  for (int i = 0; i < 2; ++i) {
    valid &= x[i] >= 0 && x[i] <= 1 && y[i] >= 0 && y[i] <= 1 - x[i];
    valid &= f[0][i] * lambda[0] + f[1][i] * lambda[1] + eta[i] - nu[i] == 1.;
    valid &= eta[i] >= 0 && eta[i] <= 1 && nu[i] >= 0 && nu[i] <= 2;
    valid &= eta[i] + (1 - x[i] - y[i]) <= 1. && nu[i] / 2 + y[i] <= 1.;
    valid &= z[i] >= std::max(0., x[i] + eta[i] - 1.) && z[i] <= std::min(x[i], eta[i]);
    valid &= z[i] >= std::max(0., eta[i] - y[i]) && z[i] <= std::min(eta[i], 1. - y[i]);
  }
  base = profit - aggregate - eta[0] - eta[1];
  valid &= aggregate <= 1.5 && base + z[0] + z[1] == 0.;
  const double upper[4][2] = {{eta[0], eta[1]}, {x[0], x[1]}, {eta[0], eta[1]}, {1-y[0], 1-y[1]}};
  for (const auto& facet : upper)
    valid &= facet[0] >= z[0] && facet[1] >= z[1] && base + facet[0] + facet[1] >= 0.;
  return valid && proof.anchor_coefficient * lambda[0] + proof.other_coefficient * lambda[1] > 1.2;
}
}  // namespace

int main() {
  const auto selected = cover::select(data());
  check(selected.valid && selected.certified_pairs == 2 && selected.pairs.size() == 1 &&
            selected.deduplicated == 1 && selected.pairs[0].anchor == 0 && selected.pairs[0].other == 1 &&
            selected.pairs[0].threshold >= 1. && selected.pairs[0].threshold < 1. + 1e-12 &&
            selected.pairs[0].anchor_coefficient > 1. - 1e-12 &&
            selected.pairs[0].other_coefficient > 1. - 1e-12 && selected.pairs[0].outside_load_upper < 1.,
        "independent density proofs and strict outside cover certify lambda0+lambda1<=1 with downward coefficients");
  const auto proof = selected.pairs.empty() ? cover::PairCertificate() : selected.pairs[0];
  check(native_ef_witness(proof), "dyadic lifted point passes pair hulls and all native SD EF facets yet violates represented pair row");
  // (lambda0,lambda1)=(.75,1) obeys both density boxes and the exact
  // full-box aggregate lambda0+.75lambda1<=1.5, and violates the new row.
  check(.75 + .75 * 1. == 1.5 && proof.anchor_coefficient * .75 + proof.other_coefficient > 1.7,
        "represented pair row is strictly beyond density boxes plus the independently tight full-box aggregate cap");
  const auto enlarged = cover::select(data(true));
  check(enlarged.valid && enlarged.pairs.size() == 2 && enlarged.pairs[0].threshold >= 2. &&
            enlarged.pairs[0].threshold < 2. + 1e-12 && enlarged.pairs[0].other_coefficient <= .5 &&
            enlarged.pairs[0].other_coefficient > .5 - 1e-12,
        "least partner threshold can exceed its density cap; inverse-direction unequal rows remain distinct");
  auto tied = data();
  tied.follower_rows.push_back(tied.follower_rows[1]); tied.b.push_back(.75);
  tied.follower_row = {7, 9, 2};
  const auto ties = cover::select(tied);
  check(ties.valid && ties.pairs.size() == 2 && ties.pairs[0].anchor == 2 && ties.pairs[0].other == 0 &&
            ties.pairs[1].anchor == 1 && ties.pairs[1].other == 2,
        "equal normalized strength breaks ties by original row index independent of data order");
  cover::Settings limited; limited.max_rows = 1;
  check(cover::select(tied, limited).pairs.size() == 1, "one-row selection limit is enforced after deterministic ranking");
  auto equality = data();
  equality.follower_rows = {{{0, 1.}}, {{1, 1.}}}; equality.b = {1., .5};
  // y=(1,.5), availability=(1,.5), lambda=(1,1), eta=nu=0
  // is a true optimal KKT point for independent resources. The proposed
  // density-normalized (1,.5) row would cut it; outside anchor load is b.
  check(!cover::certify_pair(equality, 0, 1, 2.).valid && 1. + .5 * 1. > 1.,
        "outside load equal to capacity refuses; a genuine optimal KKT selection disproves the non-strict guard");
  auto impossible = data();
  impossible.follower_rows[1] = {{1, 1.}}; impossible.b[1] = .5;
  check(!cover::certify_pair(impossible, 0, 1, 100.).valid,
        "outside anchor load at or above capacity refuses even an arbitrarily enlarged other threshold");
  check(!cover::certify_pair(data(), 0, 0, 1.).valid &&
            !cover::certify_pair(data(), -1, 1, 1.).valid &&
            !cover::certify_pair(data(), 0, 1, .5).valid &&
            !cover::certify_pair(data(), 0, 1, std::numeric_limits<double>::infinity()).valid,
        "same row invalid indices thresholds below certified Ms and nonfinite thresholds refuse");
  auto zero = data(); zero.b[0] = 0.;
  auto redundant = data(); redundant.b[0] = 2.;
  check(!cover::select(zero).valid && !cover::certify_pair(redundant, 0, 1, 1.).valid,
        "zero RHS and zero density anchor caps refuse");
  auto malformed = data(); malformed.follower_row = {2, 2};
  check(!cover::select(malformed).valid, "duplicate original resource rows refuse deterministic selection");
  std::fenv_t environment;
  const bool saved = std::fegetenv(&environment) == 0;
  const int rounding = std::fegetround();
  const bool changed = std::fesetround(FE_UPWARD) == 0;
  const auto wrong_rounding = cover::select(data());
  const bool restored = saved ? std::fesetenv(&environment) == 0 : std::fesetround(rounding) == 0;
  check(saved && changed && restored && !wrong_rounding.valid, "unsupported rounding refuses and test restores floating environment");

  const auto raw = fixture();
  Highs target; build(target, raw);
  const auto bound = binding::bind_original_kkt(target, raw, raw, 4);
  check(bound.valid && bound.data.leader_column == std::vector<int>({1, 0}) &&
            bound.data.follower_row == std::vector<int>({1, 3}) && bound.resource_dual_columns == std::vector<int>({5, 7}),
        "actual binding detects reversed gates and nonprefix resource dual columns");
  const auto rows = target.getNumRow(), cols = target.getNumCol();
  const auto lower = target.getLp().col_lower_, upper = target.getLp().col_upper_;
  const auto types = target.getLp().integrality_;
  const auto pairs = target.getLp().bilevel_.pairs.size(), row_pairs = target.getLp().bilevel_.row_pairs.size();
  const auto off = cover::add_root_cuts(target, raw, raw, 4);
  check(!off.enabled && !off.matched && !off.added && target.getNumRow() == rows,
        "unregistered explicit publisher defaults off with no mutation");
  cover::Settings on; on.enabled = true;
  const auto delivered = cover::add_root_cuts(target, raw, raw, 4, on);
  check(delivered.matched && delivered.added == 1 && delivered.rows[0].columns == std::vector<int>({5, 7}) &&
            stored_rows_match(target, rows, delivered), "actual publisher stores the deduplicated row at the genuine original resource duals");
  check(target.getNumCol() == cols && target.getNumRow() == rows + 1 && target.getLp().col_lower_ == lower &&
            target.getLp().col_upper_ == upper && target.getLp().integrality_ == types &&
            target.getLp().bilevel_.pairs.size() == pairs && target.getLp().bilevel_.row_pairs.size() == row_pairs,
        "publication preserves all column bounds types and complementarity annotations");
  bool retained = true;
  for (int i = 0; i <= 20; ++i) {
    const double lambda = i / 20.;
    std::vector<double> point(cols, 0.);
    point[2] = .5; point[3] = 1.; point[5] = lambda; point[7] = 1 - lambda; point[6] = .75 - .25 * lambda;
    retained &= feasible_kkt(target, point);
  }
  check(retained, "stored row retains an independently constructed optimal KKT continuum including zero-anchor endpoints");
  Highs wrong; build(wrong, raw);
  std::vector<double> endpoint(cols, 0.); endpoint[2] = .5; endpoint[3] = 1.; endpoint[7] = 1.; endpoint[6] = .75;
  check(feasible_kkt(wrong, endpoint), "wrong-lift calibration starts at a genuine optimal KKT point");
  const HighsInt wrong_columns[] = {6, 7};
  const double coefficients[] = {proof.anchor_coefficient, proof.other_coefficient};
  check(wrong.addRow(-kHighsInf, 1., 2, wrong_columns, coefficients) == HighsStatus::kOk &&
            !feasible_kkt(wrong, endpoint), "lifting onto a gate dual instead of resource dual provably cuts an optimal KKT point");
  check(cover::add_root_cuts(target, raw, raw, 4, on).added == 0, "duplicate publication refuses");
  const auto reversed_raw = fixture(true, true);
  Highs reversed; build(reversed, reversed_raw);
  const auto reordered = cover::add_root_cuts(reversed, reversed_raw, reversed_raw, 4, on);
  check(reordered.added == 2 && reordered.rows[0].columns == std::vector<int>({5, 7}) &&
            reordered.rows[0].coefficients[0] > .99 && reordered.rows[0].coefficients[1] < .51 &&
            stored_rows_match(reversed, rows, reordered), "permuted asymmetric resources retain actual mapping of unequal normalized coefficients");
  Highs positive_lb; build(positive_lb, raw);
  positive_lb.changeColBounds(2, .5, kHighsInf);
  check(!cover::add_root_cuts(positive_lb, raw, raw, 4, on).matched, "positive actual follower lower bound refuses binding");
  Highs stale; build(stale, raw);
  check(!cover::add_root_cuts(stale, raw, reversed_raw, 4, on).matched, "stale raw/built resource coefficients refuse binding");
  Highs zero_rhs; build(zero_rhs, raw);
  zero_rhs.changeRowBounds(2, -kHighsInf, 0.);
  check(!cover::add_root_cuts(zero_rhs, raw, raw, 4, on).matched,
        "zero actual resource RHS cannot reuse a stale positive-capacity KKT proof");
  Highs tiny; build(tiny, fixture(false, true));
  check(tiny.setOptionValue("small_matrix_value", .75) == HighsStatus::kOk, "safe weakening instrument accepts matrix threshold");
  const auto tiny_raw = fixture(false, true);
  const auto omitted = cover::add_root_cuts(tiny, tiny_raw, tiny_raw, 4, on);
  check(omitted.added == 2 && omitted.omitted_tiny == 2 && omitted.rows[0].columns.size() == 1 &&
            omitted.rows[1].columns.size() == 1 && stored_rows_match(tiny, rows, omitted),
        "positive tiny terms are dropped only as an explicit weakening at nonnegative actual resource duals");
  return hbs_test::failures ? 1 : 0;
}
