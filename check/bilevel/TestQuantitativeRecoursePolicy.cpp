#include <bilevel/core/quantitative_recourse_policy.h>

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "TestUtil.hpp"

namespace recourse = highs::bilevel::core::quantitative_recourse_policy;
namespace packing = highs::bilevel::core::vector_price_bound;
using hbs_test::check;

namespace {
packing::Data strictness_data() {
  packing::Data d;
  d.item_count = 2;
  d.p = {3., 1.};
  d.follower_rows = {{{0, 1.}, {1, 1.}}, {{0, 1.}, {1, 2.}}};
  d.b = {1., 1.8};
  d.leader_rows = {{{0, 5.}, {1, 1.}}, {{0, 1.}, {1, 1.}}};
  d.d = {4., 1.2};
  return d;
}

// Solve a two-variable follower by independent vertex enumeration, without
// invoking HiGHS or relying on any recourse branch/dual certificate.
long double follower_value(const packing::Data& d,
                           const std::array<long double, 2>& a) {
  std::vector<std::array<long double, 3>> rows = {
      {-1., 0., 0.}, {0., -1., 0.}, {1., 0., a[0]}, {0., 1., a[1]}};
  for (size_t r = 0; r < d.follower_rows.size(); ++r) {
    std::array<long double, 3> row = {0., 0., d.b[r]};
    for (const auto& e : d.follower_rows[r]) row[e.column] = e.value;
    rows.push_back(row);
  }
  long double best = 0.;
  for (size_t r = 0; r < rows.size(); ++r) {
    for (size_t s = r + 1; s < rows.size(); ++s) {
      const auto& u = rows[r];
      const auto& v = rows[s];
      const long double det = u[0] * v[1] - u[1] * v[0];
      if (det == 0.) continue;
      const long double y0 = (u[2] * v[1] - u[1] * v[2]) / det;
      const long double y1 = (u[0] * v[2] - u[2] * v[0]) / det;
      bool feasible = true;
      for (const auto& row : rows)
        feasible &= row[0] * y0 + row[1] * y1 <= row[2] + 1e-17L;
      if (feasible) best = std::max(best, d.p[0] * y0 + d.p[1] * y1);
    }
  }
  return best;
}

bool leader_feasible(const packing::Data& d,
                     const std::array<long double, 2>& a) {
  for (size_t r = 0; r < d.leader_rows.size(); ++r) {
    long double load = 0.;
    for (const auto& e : d.leader_rows[r]) load += e.value * (1. - a[e.column]);
    if (load > d.d[r] + 1e-17L) return false;
  }
  return true;
}

bool check_grid(const packing::Data& d, const recourse::Result& proof) {
  if (!proof.valid) return false;
  for (int i = 0; i <= 40; ++i) {
    for (int j = 0; j <= 40; ++j) {
      const std::array<long double, 2> a = {i / 40.L, j / 40.L};
      if (!leader_feasible(d, a)) continue;
      const long double demand =
          proof.beta + proof.v[0] * a[0] + proof.v[1] * a[1];
      if (demand > follower_value(d, a) + 1e-14L) return false;

      // Construct the actual full-resource recourse response as a second
      // check: baseline q*a, followed by the maximal receiver fill.
      std::array<long double, 2> y = {proof.q[0] * a[0], proof.q[1] * a[1]};
      const int receiver = proof.receiver;
      long double step = a[receiver] - y[receiver];
      for (size_t r = 0; r < d.follower_rows.size(); ++r) {
        long double load = 0., coefficient = 0.;
        for (const auto& e : d.follower_rows[r]) {
          load += e.value * y[e.column];
          if (e.column == receiver) coefficient = e.value;
        }
        if (coefficient > 0.)
          step = std::min(step, (d.b[r] - load) / coefficient);
      }
      if (step < -1e-17L) return false;
      y[receiver] += step;
      for (size_t r = 0; r < d.follower_rows.size(); ++r) {
        long double load = 0.;
        for (const auto& e : d.follower_rows[r]) load += e.value * y[e.column];
        if (load > d.b[r] + 1e-17L) return false;
      }
      if (demand > d.p[0] * y[0] + d.p[1] * y[1] + 1e-14L) return false;
    }
  }
  return true;
}
}  // namespace

int main() {
  auto d = strictness_data();
  // Normalization divides leader row 0 by 8 and row 1 by 2, so
  // independently known original duals must be multiplied by those scales.
  const std::vector<std::vector<double>> lambda = {
      {4., 1.}, {3.2, 0.}, {4., 0.}};
  recourse::Settings floor;
  floor.floor_only = true;
  const auto exact = recourse::certify(d, 1, {1., 0.}, {0., 0.}, lambda,
                                       {.2, 1.}, {0., 0.}, floor);
  check(
      exact.valid && exact.lp_solves == 0 && exact.terms == 3 &&
          exact.expected_terms == 3 && exact.beta <= 1.4 &&
          exact.beta > 1.4 - 1e-12,
      "all three branches certify the independent analytic seven-fifths floor");
  check(exact.beta > 15. / 11.,
        "analytic recourse floor strictly exceeds the bound on every weighted "
        "radial policy");
  check(check_grid(d, exact),
        "analytic floor preserves independently enumerated true follower "
        "optima and feasible responses");

  // This asymmetric row is ALREADY in follower-item order. Reversing the
  // metadata must not reverse it again, or either its floor or grid fails.
  d.leader_column = {1, 0};
  const auto reversed = recourse::certify(d, 1, {1., 0.}, {0., 0.}, lambda,
                                          {.2, 1.}, {0., 0.}, floor);
  check(
      reversed.valid && reversed.beta == exact.beta &&
          check_grid(d, reversed) &&
          reversed.certificate.normalized_data.leader_rows[0][0].value == .625,
      "asymmetric reversed partner metadata never permutes follower-ordered "
      "leader rows twice");

  const std::vector<std::vector<double>> zeros(3, std::vector<double>(2, 0.));
  const auto affine =
      recourse::certify(d, 1, {1., 0.}, {3., 1.}, zeros, {.2, 1.}, {.2, .8});
  check(affine.valid && affine.beta < 0. && affine.v == d.p &&
            check_grid(d, affine),
        "nonzero affine slope and negative intercept preserve the true "
        "follower graph");
  const auto floor_mode = recourse::certify(d, 1, {1., 0.}, {3., 1.}, lambda,
                                            {.2, 1.}, {0., 0.}, floor);
  check(floor_mode.valid && floor_mode.v == std::vector<double>({0., 0.}) &&
            floor_mode.beta == exact.beta,
        "floor mode explicitly fixes all represented slopes to zero");

  // This reverse-radial example has single-receiver global floor at most 1/4,
  // but the fixed policy minorant 1/4+a_0/4 reaches 1/2 at e_0.
  packing::Data reverse;
  reverse.item_count = 3;
  reverse.p = {1., 1., 1.};
  reverse.follower_rows = {{{0, 2.}, {1, 2.}, {2, 2.}}};
  reverse.b = {1.};
  reverse.leader_rows = {{{0, 1.}, {1, 1.}, {2, 1.}}};
  reverse.d = {2.};
  const auto local =
      recourse::certify(reverse, 0, {0., .25, .25}, {.25, 0., 0.}, {{.5}, {0.}},
                        {1., 0., 0.}, {0., 0., 0.});
  check(
      local.valid && local.beta <= .25 && local.beta > .25 - 1e-14 &&
          local.violation > .5 - 1e-14,
      "affine minorant exceeds the same class global floor at a leader point");

  const auto repaired =
      recourse::certify(d, 1, {9., 5.}, {9., -5.}, zeros, {1., 1.}, {0., 0.});
  check(repaired.valid && repaired.q[1] == 0. && repaired.q[0] <= 1. &&
            repaired.v == std::vector<double>({3., 0.}) &&
            check_grid(d, repaired),
        "finite out-of-box guidance is repaired and all terms are rebuilt");
  auto tight = d;
  tight.b = {.1, .05};
  const auto scaled = recourse::certify(tight, 1, {1., 0.}, {1., 0.}, zeros,
                                        {1., 1.}, {0., 0.});
  check(scaled.valid && scaled.q[0] > 0. && scaled.q[0] <= .05 &&
            check_grid(tight, scaled),
        "baseline scaling certifies every resource including the tighter last "
        "row");

  auto negative_lambda = zeros;
  negative_lambda[0][0] = -99.;
  const auto clamped = recourse::certify(d, 1, {1., 0.}, {3., 1.},
                                         negative_lambda, {.2, 1.}, {.2, .8});
  check(clamped.valid && clamped.beta == affine.beta &&
            clamped.certificate.terms[0].lambda[0] == 0.,
        "finite negative multiplier guidance is clamped before independent "
        "proof");
  auto poisoned = affine;
  poisoned.beta = 1e20;
  poisoned.certificate.terms[0].bound_lower = 1e20;
  const auto rebuilt = recourse::certify(d, 1, poisoned.q, poisoned.v, zeros,
                                         {.2, 1.}, {.2, .8});
  check(rebuilt.valid && rebuilt.beta == affine.beta &&
            rebuilt.beta != poisoned.beta,
        "cached beta and term payload cannot enter the certificate API");

  auto limited = floor;
  limited.max_terms = 2;
  check(!recourse::certify(d, 1, {1., 0.}, {0., 0.}, lambda, {.2, 1.}, {0., 0.},
                           limited)
             .valid,
        "incomplete branch allowance refuses rather than using a partial "
        "minimum");
  auto missing = lambda;
  limited = floor;
  limited.max_items = 1;
  check(!recourse::certify(d, 1, {1., 0.}, {0., 0.}, lambda, {.2, 1.}, {0., 0.},
                           limited)
             .valid,
        "explicit structural work cap refuses before building a proof");
  missing.pop_back();
  check(
      !recourse::certify(d, 1, {1., 0.}, {0., 0.}, missing, {.2, 1.}, {0., 0.})
           .valid,
      "missing last resource multiplier proof is refused");

  packing::Data blockers;
  blockers.item_count = 2;
  blockers.p = {1., 1.};
  blockers.follower_rows = {{{0, 1.}}, {{0, 1e-12}}, {{1, 1.}}};
  blockers.b = {1., 2.5e-13, 1.};
  const auto blocked = recourse::certify(blockers, 0, {0., 0.}, {1., 0.},
                                         {{}, {}, {}}, {1., 1.}, {0., 0.});
  check(blocked.valid && blocked.terms == 3 && blocked.beta <= -.75 &&
            blocked.beta > -.75 - 1e-12 && check_grid(blockers, blocked),
        "tiny positive receiver resource is retained and zero receiver "
        "resource is safely omitted");
  check(blocked.valid &&
            blocked.certificate.terms[0].bound_lower > blocked.beta + .7 &&
            blocked.certificate.terms[1].bound_lower > blocked.beta + .7,
        "omitting the last increasing resource would produce an unsafe affine "
        "minorant");

  auto reject = [&](const packing::Data& bad, const std::string& what) {
    const auto result = recourse::certify(bad, 1, {1., 0.}, {0., 0.}, lambda,
                                          {.2, 1.}, {0., 0.});
    check(!result.valid && result.lp_solves == 0, what);
  };
  auto bad = d;
  bad.p[0] = 0.;
  reject(bad, "nonpositive genuine profit is refused");
  bad = d;
  bad.b[0] = 0.;
  reject(bad, "nonpositive follower capacity is refused");
  bad = d;
  bad.d[0] = -1.;
  reject(bad, "negative leader budget is refused");
  bad = d;
  bad.follower_rows[0][0].value = -1.;
  reject(bad, "negative resource coefficient is refused");
  bad = d;
  bad.follower_rows[0].push_back({0, 1.});
  reject(bad, "duplicate or unsorted source coordinate is refused");
  bad = d;
  bad.leader_column = {1, 1};
  reject(bad, "nonbijective partner metadata is refused");
  bad = d;
  bad.follower_row = {0, 1};
  bad.cap_row = {1, 3};
  reject(bad, "overlapping original follower row metadata is refused");
  bad = d;
  bad.b[0] = std::numeric_limits<double>::infinity();
  reject(bad, "infinite source capacity is refused");
  bad = d;
  bad.follower_rows[0][0].value = std::numeric_limits<double>::denorm_min();
  bad.b[0] = 2.;
  reject(bad, "inexact power-of-two normalization underflow is refused");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  check(
      !recourse::certify(d, 1, {nan, 0.}, {0., 0.}, lambda, {.2, 1.}, {0., 0.})
              .valid &&
          !recourse::certify(d, 1, {1., 0.}, {nan, 0.}, lambda, {.2, 1.},
                             {0., 0.})
               .valid,
      "nonfinite baseline and slope guidance are refused");
  auto nan_lambda = lambda;
  nan_lambda[2][1] = nan;
  check(!recourse::certify(d, 1, {1., 0.}, {0., 0.}, nan_lambda, {.2, 1.},
                           {0., 0.})
             .valid,
        "nonfinite last-branch multiplier cannot poison the minimum");
  check(
      !recourse::certify(d, 1, {1., 0.}, {0., 0.}, lambda, {1.01, 1.}, {0., 0.})
           .valid,
      "scoring coordinates outside finite unit boxes are refused");
  const int rounding = std::fegetround();
  const bool changed = std::fesetround(FE_UPWARD) == 0;
  const auto wrong_rounding =
      recourse::certify(d, 1, {1., 0.}, {0., 0.}, lambda, {.2, 1.}, {0., 0.});
  std::fesetround(rounding);
  check(changed && !wrong_rounding.valid && wrong_rounding.lp_solves == 0,
        "unsupported floating point rounding mode refuses before arithmetic");

  const auto no_wall = recourse::separate(d, 1, {.2, 1.}, {0., 0.}, 0.);
  recourse::Settings no_iterations;
  no_iterations.max_simplex_iterations = 0;
  const auto no_work =
      recourse::separate(d, 1, {.2, 1.}, {0., 0.}, 1., no_iterations);
  recourse::Settings infinite_time;
  infinite_time.time_limit = std::numeric_limits<double>::infinity();
  const auto bad_time =
      recourse::separate(d, 1, {.2, 1.}, {0., 0.}, 1., infinite_time);
  check(!no_wall.valid && no_wall.lp_solves == 0 && !no_work.valid &&
            no_work.lp_solves == 0 && !bad_time.valid &&
            bad_time.lp_solves == 0,
        "zero work and nonfinite time allowances perform no auxiliary solve");

  // The only live LP in this test: selector output is independently repaired
  // and proved, then checked against true follower optima across the grid.
  const auto live = recourse::separate(d, 1, {.2, 1.}, {0., 0.}, 1.);
  const double live_demand =
      live.valid ? live.beta + .2 * live.v[0] + live.v[1] : 0.;
  check(live.valid && live.lp_solves == 1 && live.terms == 3 &&
            live.simplex_iterations <= 200000 && live_demand <= 1.4 + 1e-14 &&
            live_demand > 1.4 - 1e-7 && check_grid(d, live),
        "one bounded serial native affine selector independently certifies the "
        "analytic point value");
  return hbs_test::failures ? 1 : 0;
}
