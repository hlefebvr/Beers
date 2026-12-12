/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/// @file TestSdSingleFacetProjection.cpp
/// @brief The closed-form row of a strong-duality block with one facet per
///        link (sdSingleFacetProjection) is the extended formulation's
///        projection.
///
/// A hand-made block over four bounded columns w, with two links whose
/// single facets have different shapes (the case no corner row covers):
///
///   lin_sd:  base'w + z_1 + z_2 >= -base_const
///   facet 1: z_1 + G_1'w <= up_1
///   facet 2: z_2 + G_2'w <= up_2
///
/// 1. The row has the expected coefficients and right-hand side.
/// 2. For a set of objectives, min c'w over the box and the row equals
///    min c'w over the box and the extended formulation (z free, zero
///    cost): the row is the exact projection, neither weaker nor stronger.
///
/// @author  Thomas Kleinert

#include <cmath>
#include <cstdio>
#include <vector>

#include "Highs.h"
#include "beers/mip/SdRootAggregate.h"

using namespace beers::mip;

namespace {

int g_failures = 0;

void check(bool ok, const char* what) {
  std::printf("%s: %s\n", ok ? "ok" : "FAIL", what);
  if (!ok) ++g_failures;
}

const std::vector<double> kLower = {0.0, -1.0, 0.0, 0.0};
const std::vector<double> kUpper = {4.0, 2.0, 3.0, 5.0};

double solve(const std::vector<double>& cost, bool extended,
             const std::vector<HighsInt>& inds, const std::vector<double>& vals,
             double rhs, const std::vector<HighsInt>& base_index,
             const std::vector<double>& base_value, double base_const,
             const std::vector<std::vector<HighsInt>>& fi,
             const std::vector<std::vector<double>>& fv,
             const std::vector<double>& up, bool& optimal) {
  Highs h;
  h.setOptionValue("output_flag", false);
  const HighsInt n = (HighsInt)kLower.size();
  for (HighsInt j = 0; j < n; ++j)
    h.addCol(cost[j], kLower[j], kUpper[j], 0, nullptr, nullptr);
  if (!extended) {
    h.addRow(rhs, kHighsInf, (HighsInt)inds.size(), inds.data(), vals.data());
  } else {
    const HighsInt nl = (HighsInt)up.size();
    for (HighsInt p = 0; p < nl; ++p)
      h.addCol(0.0, -kHighsInf, kHighsInf, 0, nullptr, nullptr);
    std::vector<HighsInt> li(base_index);
    std::vector<double> lv(base_value);
    for (HighsInt p = 0; p < nl; ++p) {
      li.push_back(n + p);
      lv.push_back(1.0);
    }
    h.addRow(-base_const, kHighsInf, (HighsInt)li.size(), li.data(), lv.data());
    for (HighsInt p = 0; p < nl; ++p) {
      std::vector<HighsInt> ri(fi[p]);
      std::vector<double> rv(fv[p]);
      ri.push_back(n + p);
      rv.push_back(1.0);
      h.addRow(-kHighsInf, up[p], (HighsInt)ri.size(), ri.data(), rv.data());
    }
  }
  h.run();
  optimal = h.getModelStatus() == HighsModelStatus::kOptimal;
  return h.getInfo().objective_function_value;
}

}  // namespace

int main() {
  // base'w = 2 w0 - w1 + w3, base_const = -3 (lin_sd: base'w + z >= 3)
  const std::vector<HighsInt> base_index = {0, 1, 3};
  const std::vector<double> base_value = {2.0, -1.0, 1.0};
  const double base_const = -3.0;
  // facet 1 (first McCormick shape):  z_1 - 1.5 w1 + 2 w2 <= 4
  // facet 2 (second McCormick shape): z_2 + w0 - 0.5 w3 <= -1
  const std::vector<std::vector<HighsInt>> fi = {{1, 2}, {0, 3}};
  const std::vector<std::vector<double>> fv = {{-1.5, 2.0}, {1.0, -0.5}};
  const std::vector<double> up = {4.0, -1.0};

  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs = 0.0;
  const std::vector<double> free_lo(4, -kHighsInf), free_up(4, kHighsInf);
  const bool built =
      sdSingleFacetProjection(base_index, base_value, base_const, fi, fv, up,
                              free_lo, free_up, inds, vals, rhs);
  check(built, "projection row built");
  // expected: (2-1) w0 + (-1+1.5) w1 - 2 w2 + (1+0.5) w3 >= 3 - 4 + 1 = 0
  const std::vector<HighsInt> want_i = {0, 1, 2, 3};
  const std::vector<double> want_v = {1.0, 0.5, -2.0, 1.5};
  bool coef_ok = inds == want_i && vals.size() == want_v.size();
  for (size_t k = 0; coef_ok && k < vals.size(); ++k)
    coef_ok = std::fabs(vals[k] - want_v[k]) <= 1e-12;
  check(coef_ok, "projection row coefficients");
  check(std::fabs(rhs - 0.0) <= 1e-12, "projection row right-hand side");

  const std::vector<std::vector<double>> costs = {
      {1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, -1, 0}, {0, 0, 0, 1},
      {1, 1, -1, 1}, {-1, 2, -3, 0.5}, {2, -1, -0.5, 1}, {0.3, 0.7, -2, 0.1}};
  for (size_t c = 0; c < costs.size(); ++c) {
    bool ok_row = false, ok_ef = false;
    const double v_row = solve(costs[c], false, inds, vals, rhs, base_index,
                               base_value, base_const, fi, fv, up, ok_row);
    const double v_ef = solve(costs[c], true, inds, vals, rhs, base_index,
                              base_value, base_const, fi, fv, up, ok_ef);
    char what[160];
    std::snprintf(what, sizeof(what),
                  "objective %zu: row %.9g, extended formulation %.9g", c,
                  v_row, v_ef);
    check(ok_row && ok_ef && std::fabs(v_row - v_ef) <= 1e-7, what);
  }
  std::printf("%s\n", g_failures ? "FAILED" : "PASS");
  return g_failures ? 1 : 0;
}
