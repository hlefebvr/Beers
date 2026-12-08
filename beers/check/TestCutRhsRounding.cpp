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
/// so the coefficients' rounding is paid for on the side.
///
/// A last case checks highsRoundCutRhs's direction for both senses, also on
/// a double-double whose low part exceeds half an ulp of its high part.
///
/// @author  Thomas Kleinert

#include <cmath>
#include <cstdio>
#include <vector>

#include "lp_data/HighsOptions.h"
#include "beers/mip/HighsCutSafety.h"
#include "beers/mip/HighsSdRootAggregate.h"
#include "util/HighsCDouble.h"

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
  sdSingleFacetProjection(base_index, base_value, base_const, fi, fv,
                          facet_up, inds, vals, rhs);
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
  projectionCase();
  directionCase();
  std::printf("%s\n", g_failures ? "FAILED" : "PASS");
  return g_failures ? 1 : 0;
}
