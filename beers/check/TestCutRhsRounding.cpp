/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/// @file TestCutRhsRounding.cpp
/// @brief Right-hand sides built from large bound products stay valid.
///
/// The strong-duality aggregation and the single-facet projection sum bound
/// products into a cut's right-hand side.  On sides near 1e10 to 1e16 a plain
/// double sum rounds once per term and can land above the exact sum of a
/// `>=` row, which then cuts off the point where every aggregated row is
/// tight.  Each case checks, against a double-double reference:
///
/// 1. the plain double sum overshoots the reference (the case exercises the
///    rounding at all);
/// 2. the delivered right-hand side is at or below the reference (valid);
/// 3. it is the largest double at or below it (nothing given away).
///
/// A third case aggregates rows on two columns whose aggregated coefficients
/// are not doubles: the row must hold at the point where every row is tight,
/// so the coefficients' rounding is paid for on the side.  The same rows on
/// columns bounded on one side only take the other rounding direction, and
/// on free columns no row is built.
///
/// The single-facet projection's coefficient sums and the closed-form dual
/// bound dl/a are checked against their exact values, and
/// highsRoundCoefficientOverBox on a <= row for both of its branches.
///
/// A last case checks highsRoundCutRhs's direction for both senses, also on
/// a double-double whose low part exceeds half an ulp of its high part.
///
/// @author  Thomas Kleinert

#include <cmath>
#include <cstdio>
#include <vector>

#include "beers/core/lambda_bound_derivation.h"
#include "lp_data/HighsOptions.h"
#include "mip/HighsCutSafety.h"
#include "beers/mip/SdRootAggregate.h"
#include "util/HighsCDouble.h"

using namespace beers::mip;

namespace {

int g_failures = 0;

void check(bool ok, const char* what) {
  std::printf("%s: %s\n", ok ? "ok" : "FAIL", what);
  if (!ok) ++g_failures;
}

// rhs <= ref and nextafter(rhs, +inf) > ref, both decided exactly.
void checkGeSide(double rhs, const HighsCDouble& ref, double plain,
                 const char* name) {
  char what[200];
  std::snprintf(what, sizeof(what),
                "%s: plain double sum %.17g overshoots the reference by %.3g",
                name, plain, double(HighsCDouble(plain) - ref));
  check(double(HighsCDouble(plain) - ref) > 0.0, what);
  std::snprintf(what, sizeof(what),
                "%s: delivered side %.17g is at or below the reference "
                "(margin %.3g)",
                name, rhs, double(ref - rhs));
  check(double(ref - rhs) >= 0.0, what);
  std::snprintf(what, sizeof(what),
                "%s: delivered side is the largest such double", name);
  check(double(ref - std::nextafter(rhs, kHighsInf)) < 0.0, what);
}

// Strong-duality aggregation over one-column rows  x_r >= lo_r  (dual y > 0)
// and  x_r <= up_r  (dual y < 0), no z columns.  The aggregated row is
// sum_r y_r x_r >= sum_r y_r side_r; at x = sides, where every row is
// tight, its activity is the exact sum, so the row is valid there iff its
// side does not exceed that sum.
void aggregationCase() {
  const std::vector<double> sides = {2.7e12 + 3.0, 10602000252.0,
                                     -(1e10 + 1.0)};
  const std::vector<double> duals = {0.3, 0.7, -0.7};
  const HighsInt n = (HighsInt)sides.size();
  std::vector<std::vector<HighsInt>> idx(n);
  std::vector<std::vector<double>> val(n);
  std::vector<double> lo(n), up(n);
  HighsCDouble ref = 0.0;
  double plain = 0.0;
  for (HighsInt r = 0; r < n; ++r) {
    idx[r] = {r};
    val[r] = {1.0};
    lo[r] = duals[r] > 0 ? sides[r] : -kHighsInf;
    up[r] = duals[r] > 0 ? kHighsInf : sides[r];
    ref += HighsCDouble(duals[r]) * sides[r];
    plain += duals[r] * sides[r];
  }
  const std::vector<double> box_lower(n, -1e13), box_upper(n, 1e13);
  HighsLogOptions log_options;
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs = 0.0;
  const bool ok = sdAggregateExtendedFormulationRow(
      log_options, idx, val, lo, up, n, /*nl=*/0, /*nrow_base=*/0, duals,
      box_lower, box_upper, HighsOptions().mip_feasibility_tolerance, inds,
      vals, rhs);
  bool coef_ok = ok && (HighsInt)inds.size() == n;
  for (HighsInt r = 0; coef_ok && r < n; ++r)
    coef_ok = inds[r] == r && vals[r] == duals[r];
  check(coef_ok, "aggregation: row is sum_r y_r x_r");
  checkGeSide(rhs, ref, plain, "aggregation");
  // At this point the plain sum would cut the tight point off by more than
  // the feasibility tolerance.
  check(double(HighsCDouble(plain) - ref) >
            HighsOptions().mip_feasibility_tolerance,
        "aggregation: the plain sum's violation exceeds the feasibility "
        "tolerance");
}

// Aggregation onto two columns: rows  v_r x_c >= v_r * t_c  (exact sides,
// t_0 = 2^33, t_1 = -2^33), all tight at x = t.  Neither aggregated
// coefficient sum_r y_r v_r is a double; rounded to nearest, x_0's lands
// below its exact sum and x_1's above, and the two large side terms
// cancel, so with the side taken from the block sides alone (rounded down)
// the row would cut off the tight point by about 7.6e-6.  The side must
// pay for the coefficients' rounding over the box [-2^34, 2^34].
void aggregationCoefficientCase() {
  const double t = std::ldexp(1.0, 33);
  const std::vector<HighsInt> col = {0, 0, 0, 1, 1, 1};
  const std::vector<double> tight = {t, -t};
  const std::vector<double> coefs = {2.3934, 2.2177, 2.9089,
                                     2.4388, 2.7707, 2.8869};
  const std::vector<double> duals = {0.771, 0.63, 0.376, 0.311, 0.79, 0.48};
  const HighsInt n = (HighsInt)coefs.size();
  std::vector<std::vector<HighsInt>> idx(n);
  std::vector<std::vector<double>> val(n);
  std::vector<double> lo(n), up(n, kHighsInf);
  HighsCDouble exact_coef[2] = {0.0, 0.0};
  HighsCDouble side = 0.0;
  for (HighsInt r = 0; r < n; ++r) {
    idx[r] = {col[r]};
    val[r] = {coefs[r]};
    lo[r] = coefs[r] * tight[col[r]];  // exact: t is a power of two
    exact_coef[col[r]] += HighsCDouble(duals[r]) * coefs[r];
    side += HighsCDouble(duals[r]) * lo[r];
  }
  const double side_down = highsRoundCutRhs(side, HighsCutSense::kGe);
  HighsCDouble nearest_act = 0.0;
  for (int c = 0; c < 2; ++c)
    nearest_act += HighsCDouble(double(exact_coef[c])) * tight[c];
  char what[200];
  std::snprintf(what, sizeof(what),
                "aggregated coefficients: nearest doubles and the block "
                "sides cut the tight point off by %.3g",
                double(side_down - nearest_act));
  check(double(side_down - nearest_act) >
            HighsOptions().mip_feasibility_tolerance,
        what);
  const std::vector<double> box_lower(2, -std::ldexp(1.0, 34)),
      box_upper(2, std::ldexp(1.0, 34));
  HighsLogOptions log_options;
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs = 0.0;
  const bool ok = sdAggregateExtendedFormulationRow(
      log_options, idx, val, lo, up, /*ncol0=*/2, /*nl=*/0, /*nrow_base=*/0,
      duals, box_lower, box_upper, HighsOptions().mip_feasibility_tolerance,
      inds, vals, rhs);
  check(ok && inds.size() == 2, "aggregated coefficients: row over x_0, x_1");
  if (!ok || inds.size() != 2) return;
  HighsCDouble act = 0.0;
  for (size_t k = 0; k < inds.size(); ++k)
    act += HighsCDouble(vals[k]) * tight[inds[k]];
  const double margin = double(act - rhs);
  std::snprintf(what, sizeof(what),
                "aggregated coefficients: the delivered row holds at the "
                "tight point (margin %.3g)",
                margin);
  check(margin >= 0.0, what);
}

// The rows of aggregationCoefficientCase, all tight at x = (2^33, -2^33),
// aggregated over the box [lower, upper].  Returns whether a row was built
// and, if so, its activity minus its side at the tight point, with the
// coefficients and the nearest doubles of the exact ones.
struct TwoColumnRow {
  bool built = false;
  double margin = 0.0;
  std::vector<double> vals;
  double nearest[2] = {0.0, 0.0};
  HighsCDouble exact[2] = {0.0, 0.0};
};
TwoColumnRow aggregateTwoColumns(const std::vector<double>& box_lower,
                                 const std::vector<double>& box_upper) {
  const double t = std::ldexp(1.0, 33);
  const std::vector<HighsInt> col = {0, 0, 0, 1, 1, 1};
  const std::vector<double> tight = {t, -t};
  const std::vector<double> coefs = {2.3934, 2.2177, 2.9089,
                                     2.4388, 2.7707, 2.8869};
  const std::vector<double> duals = {0.771, 0.63, 0.376, 0.311, 0.79, 0.48};
  const HighsInt n = (HighsInt)coefs.size();
  std::vector<std::vector<HighsInt>> idx(n);
  std::vector<std::vector<double>> val(n);
  std::vector<double> lo(n), up(n, kHighsInf);
  TwoColumnRow out;
  for (HighsInt r = 0; r < n; ++r) {
    idx[r] = {col[r]};
    val[r] = {coefs[r]};
    lo[r] = coefs[r] * tight[col[r]];  // exact: t is a power of two
    out.exact[col[r]] += HighsCDouble(duals[r]) * coefs[r];
  }
  for (int c = 0; c < 2; ++c) {
    HighsCDouble e = out.exact[c];
    e.renormalize();
    out.nearest[c] = double(e);
  }
  HighsLogOptions log_options;
  std::vector<HighsInt> inds;
  double rhs = 0.0;
  out.built = sdAggregateExtendedFormulationRow(
      log_options, idx, val, lo, up, /*ncol0=*/2, /*nl=*/0, /*nrow_base=*/0,
      duals, box_lower, box_upper, HighsOptions().mip_feasibility_tolerance,
      inds, out.vals, rhs);
  if (!out.built || inds.size() != 2 || inds[0] != 0 || inds[1] != 1) {
    out.built = false;
    return out;
  }
  HighsCDouble act = 0.0;
  for (size_t k = 0; k < inds.size(); ++k)
    act += HighsCDouble(out.vals[k]) * tight[inds[k]];
  out.margin = double(act - rhs);
  return out;
}

// x_0's exact coefficient lies above its nearest double, x_1's below
// (aggregationCoefficientCase).  With x_0 bounded only below and x_1 only
// above, the bound that pays the nearest double's residual is infinite for
// both: x_0's coefficient is rounded up and paid at its lower bound, x_1's
// rounded down and paid at its upper bound.
void aggregationHalfBoundedCase() {
  const double b = std::ldexp(1.0, 34);
  const TwoColumnRow row =
      aggregateTwoColumns({-b, -kHighsInf}, {kHighsInf, b});
  check(row.built, "half-bounded columns: row built");
  if (!row.built) return;
  check(double(row.exact[0] - row.nearest[0]) > 0.0 &&
            double(row.exact[1] - row.nearest[1]) < 0.0,
        "half-bounded columns: x_0's nearest double is below its exact "
        "coefficient, x_1's above");
  check(row.vals[0] == std::nextafter(row.nearest[0], kHighsInf) &&
            row.vals[1] == std::nextafter(row.nearest[1], -kHighsInf),
        "half-bounded columns: x_0 rounded up, x_1 rounded down");
  char what[200];
  std::snprintf(what, sizeof(what),
                "half-bounded columns: the row holds at the tight point "
                "(margin %.3g)",
                row.margin);
  check(row.margin >= 0.0, what);
}

// The same rows on free columns: no bound pays a residual, and the
// coefficients are not doubles, so no valid row with double coefficients
// exists and none is built.  (A row with the nearest coefficients would
// cut off the tight point by about 7.6e-6.)
void aggregationFreeColumnCase() {
  const TwoColumnRow row = aggregateTwoColumns({-kHighsInf, -kHighsInf},
                                               {kHighsInf, kHighsInf});
  char what[200];
  std::snprintf(what, sizeof(what),
                "free columns: no row, or one that holds at the tight point "
                "(built %d, margin %.3g)",
                (int)row.built, row.margin);
  check(!row.built || row.margin >= 0.0, what);
}

// Single-facet projection whose coefficient on x_0 is the sum 1 + 2^-60,
// not a double: base x_0 >= 2^80 (base_const -2^80), one facet with G =
// -2^-60 x_0 and side 0, so the row is (1 + 2^-60) x_0 >= 2^80, tight at
// x_0 = 2^80 / (1 + 2^-60), about 2^80 - 2^20, inside the box [0, 2^81].
// The nearest coefficient 1 with side 2^80 cuts that point off by about
// 2^20; with the residual paid at the upper bound (2^-60 * 2^81 = 2^21) the
// row holds there.
void projectionCoefficientCase() {
  const double R = std::ldexp(1.0, 80);
  const std::vector<HighsInt> base_index = {0};
  const std::vector<double> base_value = {1.0};
  const std::vector<std::vector<HighsInt>> fi = {{0}};
  const std::vector<std::vector<double>> fv = {{-std::ldexp(1.0, -60)}};
  const std::vector<double> facet_up = {0.0};
  const std::vector<double> lo = {0.0}, up = {std::ldexp(1.0, 81)};
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs = 0.0;
  const bool built = sdSingleFacetProjection(base_index, base_value, -R, fi,
                                             fv, facet_up, lo, up, inds, vals,
                                             rhs);
  check(built && inds.size() == 1 && inds[0] == 0,
        "projection coefficient: row over x_0");
  if (!built || inds.size() != 1) return;
  const HighsCDouble exact_coef =
      HighsCDouble(1.0) + std::ldexp(1.0, -60);
  const HighsCDouble x = HighsCDouble(R) / exact_coef;
  const double margin = double(x * vals[0] - rhs);
  char what[200];
  std::snprintf(what, sizeof(what),
                "projection coefficient: the row holds where the exact row is "
                "tight (margin %.3g)",
                margin);
  check(margin >= 0.0, what);
  const std::vector<double> free_lo = {-kHighsInf}, free_up = {kHighsInf};
  check(!sdSingleFacetProjection(base_index, base_value, -R, fi, fv,
                                 facet_up, free_lo, free_up, inds, vals, rhs),
        "projection coefficient: on a free column no row is built");
}

// The closed-form dual bound of a singleton row  x + 3 y <= 10  (leader x
// in [0, 1], follower y >= 0 with dl_y = 1) is dl_y / 3 = 1/3, whose
// nearest double lies below 1/3.  As a column bound and a McCormick corner
// it must be at or above the exact quotient.
void closedFormBoundCase() {
  beers::util::InstanceData data;
  data.num_primal_vars = 2;
  data.ul_num_primal_vars = 1;
  data.ll_num_primal_vars = 1;
  data.primal_vars.resize(2);
  data.primal_vars.add_entry(0, 0.0, 1.0, 'C');
  data.primal_vars.add_entry(1, 0.0, kHighsInf, 'C');
  data.num_primal_constraints = 1;
  data.ul_num_primal_constraints = 0;
  data.ll_num_primal_constraints = 1;
  data.constraint_sense = {::beers::util::hgs_less_equal()};
  data.C.add_entry(/*col=*/0, /*row=*/0, 1.0);
  data.D.add_entry(/*col=*/1, /*row=*/0, 3.0);
  data.b.add_entry(0, 10.0);
  data.dl.add_entry(1, 1.0);
  data.ll_var_with_lb_idxs = {1};
  const beers::core::lambda_bounds::Result res =
      beers::core::lambda_bounds::derive(data);
  check(res.derived == 1 && res.bound.size() == 1,
        "closed-form bound: derived on the singleton row");
  if (res.derived != 1 || res.bound.size() != 1) return;
  const double margin = double(HighsCDouble(res.bound[0]) * 3.0 - 1.0);
  char what[200];
  std::snprintf(what, sizeof(what),
                "closed-form bound %.17g is at or above 1/3 (3 * bound - 1 = "
                "%.3g)",
                res.bound[0], margin);
  check(margin >= 0.0, what);
}

// highsRoundCoefficientOverBox on a <= row: 1/3 as a coefficient of x in
// [-2, 4].  Its nearest double r lies below 1/3 (residual d > 0), which the
// minimum of d x pays, at x = -2: side += 2d.  With x unbounded below the
// coefficient is rounded up instead and its residual, below 0, is paid at
// x = 4.  With x free it fails.  In each case the row holds wherever the
// exact row does: checked at both box ends against the exact term.
void coefficientOverBoxCase() {
  const HighsCDouble third = HighsCDouble(1.0) / 3.0;
  struct Box {
    double lo, up;
  };
  const Box boxes[2] = {{-2.0, 4.0}, {-kHighsInf, 4.0}};
  for (int b = 0; b < 2; ++b) {
    double coef = 0.0;
    HighsCDouble side = 1.0;
    const bool ok = highsRoundCoefficientOverBox(
        third, boxes[b].lo, boxes[b].up, HighsCutSense::kLe, coef, side);
    bool holds = ok;
    for (double x : {boxes[b].lo, boxes[b].up}) {
      if (std::abs(x) >= kHighsInf) continue;
      // coef * x - exact * x <= side - 1 : the rounding is paid.
      holds = holds && double(HighsCDouble(coef) * x - third * x -
                              (side - 1.0)) <= 0.0;
    }
    const bool direction =
        b == 0 ? double(third - coef) > 0.0 : double(third - coef) < 0.0;
    check(ok && holds && direction,
          b == 0 ? "coefficient over box: nearest double, paid at the lower "
                   "bound"
                 : "coefficient over box: lower bound infinite, rounded up "
                   "and paid at the upper bound");
  }
  double coef = 7.0;
  HighsCDouble side = 1.0;
  check(!highsRoundCoefficientOverBox(third, -kHighsInf, kHighsInf,
                                      HighsCutSense::kLe, coef, side) &&
            coef == 7.0 && double(side) == 1.0,
        "coefficient over box: a free column fails and changes nothing");
}

// Single-facet projection: the side is -base_const - sum_p up_p.
void projectionCase() {
  const std::vector<HighsInt> base_index = {0};
  const std::vector<double> base_value = {1.0};
  const double base_const = -0.1;
  const std::vector<std::vector<HighsInt>> fi = {{1}, {2}};
  const std::vector<std::vector<double>> fv = {{1.0}, {1.0}};
  const std::vector<double> facet_up = {0.7, 1e16 + 2.0};
  HighsCDouble ref = -base_const;
  double plain = -base_const;
  for (double u : facet_up) {
    ref -= u;
    plain -= u;
  }
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs = 0.0;
  const std::vector<double> lo(3, -kHighsInf), up(3, kHighsInf);
  const bool built = sdSingleFacetProjection(base_index, base_value,
                                             base_const, fi, fv, facet_up, lo,
                                             up, inds, vals, rhs);
  check(built, "projection: row built");
  checkGeSide(rhs, ref, plain, "projection");
}

void directionCase() {
  const HighsCDouble third = HighsCDouble(1.0) / 3.0;
  const double ge = highsRoundCutRhs(third, HighsCutSense::kGe);
  const double le = highsRoundCutRhs(third, HighsCutSense::kLe);
  check(double(third - ge) >= 0.0 && double(third - le) <= 0.0 &&
            std::nextafter(ge, kHighsInf) == le,
        "highsRoundCutRhs: kGe rounds down, kLe rounds up, one ulp apart");
  const HighsCDouble exact = 2.5;
  check(highsRoundCutRhs(exact, HighsCutSense::kGe) == 2.5 &&
            highsRoundCutRhs(exact, HighsCutSense::kLe) == 2.5,
        "highsRoundCutRhs: a double side is returned unchanged");
  // A value whose low part is not below half an ulp of its high part:
  // (2^60 + 1) - 2^60 leaves high 0 and low 1, and adding 1e-20 gives high
  // 1e-20 and low 1, i.e. 1 + 1e-20.  Rounded up it must exceed 1.
  const HighsCDouble unnormalized =
      (HighsCDouble(std::ldexp(1.0, 60)) + 1.0) - std::ldexp(1.0, 60) +
      1e-20;
  check(highsRoundCutRhs(unnormalized, HighsCutSense::kLe) ==
                std::nextafter(1.0, kHighsInf) &&
            highsRoundCutRhs(unnormalized, HighsCutSense::kGe) == 1.0,
        "highsRoundCutRhs: an unnormalized 1 + 1e-20 rounds up past 1 and "
        "down to 1");
}

}  // namespace

int main() {
  aggregationCase();
  aggregationCoefficientCase();
  aggregationHalfBoundedCase();
  aggregationFreeColumnCase();
  projectionCase();
  projectionCoefficientCase();
  closedFormBoundCase();
  coefficientOverBoxCase();
  directionCase();
  std::printf("%s\n", g_failures ? "FAILED" : "PASS");
  return g_failures ? 1 : 0;
}
