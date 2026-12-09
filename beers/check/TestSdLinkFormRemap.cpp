/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/// @file TestSdLinkFormRemap.cpp
/// @brief A strong-duality link form that presolve composes into
/// coefficients that are not doubles keeps its template, and the corner rows
/// built from it are valid.
///
/// The model has the equation 7 x1 + 3 x2 = 1, which presolve removes by
/// substituting one of the two columns, and one link  u * (0.1 x1 + 0.3 x2).
/// Through the substitution the link form's coefficients become sums of
/// products of 0.1 and 0.3 with presolve's sevenths or thirds: not doubles.
/// The remap keeps the form in double-double; the case checks
///
/// 1. the presolved template keeps the link, and its form is the
///    double-double composition of the original form with presolve's affine
///    map, not rounded (it is not a double);
/// 2. each corner row delivered at the end of presolve (EF off: corners
///    only) is implied by its exact counterpart over the presolved column
///    box: at every vertex of the box the delivered row's slack is at least
///    the exact row's slack, both evaluated in double-double.
///
/// The template's stored boxes are tighter than the live ones on purpose, so
/// the bounds that enter each facet are the stored doubles and the exact
/// corners can be written down here: OE1 (z <= Eu*u + Ul*e - Ul*Eu) and OE2
/// (z <= Uh*e + El*u - Uh*El) substituted into  base + z >= -base_const.
///
/// @author  Thomas Kleinert

#include <cstdio>
#include <map>
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "util/HighsCDouble.h"

namespace {

using beers_test::check;

constexpr double kUl = 0.25, kUh = 1.75, kEl = 0.25, kEu = 0.75;

HighsLp buildModel() {
  // Columns: 0 = u in [0, 2], 1 = x1, 2 = x2 in [-10, 10], 3 = y1, 4 = y2
  // in [0, 1]; u, y1, y2 integer.
  // Rows: 7 x1 + 3 x2 = 1;  u + x2 + y1 >= 1.5;  u - x2 + y2 >= -0.5;
  //       y1 + y2 <= 1.
  HighsLp lp;
  lp.num_col_ = 5;
  lp.num_row_ = 4;
  lp.col_cost_ = {1, 0, -0.3, 0.7, 0.6};
  lp.col_lower_ = {0, -10, -10, 0, 0};
  lp.col_upper_ = {2, 10, 10, 1, 1};
  lp.row_lower_ = {1, 1.5, -0.5, -kHighsInf};
  lp.row_upper_ = {1, kHighsInf, kHighsInf, 1};
  lp.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous,
                     HighsVarType::kContinuous, HighsVarType::kInteger,
                     HighsVarType::kInteger};
  lp.a_matrix_.start_ = {0, 2, 3, 6, 8, 10};
  lp.a_matrix_.index_ = {1, 2, 0, 0, 1, 2, 1, 3, 2, 3};
  lp.a_matrix_.value_ = {1, 1, 7, 3, 1, -1, 1, 1, 1, 1};
  lp.setMatrixDimensions();
  auto& sd = lp.bilevel_.sd_template;
  sd.aggregate_root = true;
  sd.base_index = {0};
  sd.base_value = {1};
  sd.base_const = 0;
  HighsLp::HighsSdLink lk;
  lk.u_col = 0;
  lk.expr_index = {1, 2};
  lk.expr_value = {0.1, 0.3};
  lk.expr_lb = kEl;
  lk.expr_ub = kEu;
  lk.u_lb = kUl;
  lk.u_ub = kUh;
  sd.links.push_back(lk);
  return lp;
}

HighsCDouble renormalized(HighsCDouble x) {
  x.renormalize();
  return x;
}

bool sameValue(const HighsCDouble& a, const HighsCDouble& b) {
  HighsCDouble d = a - b;
  d.renormalize();
  return double(d) == 0.0;
}

// The presolved model after runMipPresolve, with or without the root block.
struct Presolved {
  HighsLp model;
  HighsLp::HighsSdTemplate tmpl;
  std::map<HighsInt, HighsCDouble> composed;  // the form through the map
  HighsCDouble composed_const = 0.0;
  bool map_ok = false;
};

Presolved presolveModel(HighsProfiling& profiling, const HighsLp& original,
                   bool root_block) {
  HighsOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.bilevel_sd_root_block = root_block;
  options.bilevel_sd_root_ef = false;
  // Presolve keeps to the substitution this case is about.
  for (int r = kPresolveRuleFirstAllowOff; r <= kPresolveRuleLastAllowOff; ++r)
    if (r != kPresolveRuleDoubletonEquation)
      options.presolve_rule_off |= HighsInt{1} << r;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  HighsMipSolver solver(callback, options, original, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  HighsMipSolverData& data = *solver.mipdata_;
  Presolved out;
  out.model = data.presolvedModel;
  out.tmpl = data.presolvedModel.bilevel_.sd_template;
  presolve::HighsPostsolveStack::AffinePrimalMap amap;
  out.map_ok = data.postSolveStack.buildAffinePrimalMap({1, 2}, amap);
  if (out.map_ok) {
    const double coef[2] = {0.1, 0.3};
    for (HighsInt c = 1; c <= 2; ++c) {
      auto it = amap.expr.find(c);
      if (it == amap.expr.end() || it->second.poisoned) {
        out.map_ok = false;
        break;
      }
      out.composed_const += HighsCDouble(coef[c - 1]) * it->second.constant;
      for (const auto& t : it->second.lin)
        out.composed[t.first] += HighsCDouble(coef[c - 1]) * t.second;
    }
  }
  return out;
}

}  // namespace

int main() {
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  if (owner.initializeMultiThreading() != HighsStatus::kOk) return 1;
  HighsProfiling profiling;
  owner.initializeSingleThreadedProfiling(&profiling);

  const HighsLp original = buildModel();
  const Presolved bare = presolveModel(profiling, original, false);
  const Presolved with = presolveModel(profiling, original, true);

  // 1. The link survives, carried in double-double.
  check(bare.map_ok && bare.model.num_col_ < original.num_col_,
        "presolve substitutes a column of the equation");
  bool inexact = false;
  for (const auto& t : bare.composed) {
    HighsCDouble v = renormalized(t.second);
    if (double(v - double(v)) != 0.0) inexact = true;
  }
  check(inexact, "the composed link coefficient is not a double");
  check(bare.tmpl.links.size() == 1,
        "the presolved template keeps the link");
  if (bare.tmpl.links.size() != 1) return 1;
  const HighsLp::HighsSdLink& lk = bare.tmpl.links[0];
  bool form_exact = lk.expr_index.size() == bare.composed.size() &&
                    sameValue(HighsCDouble(lk.expr_shift),
                              bare.composed_const);
  for (size_t k = 0; form_exact && k < lk.expr_index.size(); ++k) {
    auto it = bare.composed.find(lk.expr_index[k]);
    form_exact = it != bare.composed.end() &&
                 sameValue(HighsCDouble(lk.expr_value[k]), it->second);
  }
  check(form_exact,
        "the link form is the double-double composition, not rounded");
  check(lk.u_form_index.empty() && lk.u_col >= 0,
        "the multiplier recovers from one column");

  // 2. The corner rows are implied by the exact corners over the box.
  const HighsInt n0 = bare.model.num_row_;
  const HighsInt ncol = with.model.num_col_;
  check(with.model.num_row_ == n0 + 2,
        "two corner rows are delivered (OE1 and OE2 families)");
  if (with.model.num_row_ != n0 + 2 || ncol > 16) return 1;
  // Exact corner f as a map over presolved columns plus a side, read
  // base + R - G >= -base_const with the stored boxes:
  //   OE1: base + Eu*u + Ul*e - Ul*Eu >= -base_const
  //   OE2: base + El*u + Uh*e - Uh*El >= -base_const
  const HighsLp::HighsSdTemplate& tm = with.tmpl;
  auto exactCorner = [&](double cu, double ce, double cc,
                         std::map<HighsInt, HighsCDouble>& row,
                         HighsCDouble& side) {
    row.clear();
    for (size_t k = 0; k < tm.base_index.size(); ++k)
      row[tm.base_index[k]] += tm.base_value[k];
    const HighsLp::HighsSdLink& l = tm.links[0];
    row[l.u_col] += HighsCDouble(cu) * l.u_scale;
    for (size_t k = 0; k < l.expr_index.size(); ++k)
      row[l.expr_index[k]] += HighsCDouble(ce) * HighsCDouble(l.expr_value[k]);
    side = -HighsCDouble(tm.base_const) - HighsCDouble(cu) * l.u_shift -
           HighsCDouble(ce) * HighsCDouble(l.expr_shift) - cc;
  };
  std::map<HighsInt, HighsCDouble> ex[2];
  HighsCDouble ex_side[2];
  exactCorner(kEu, kUl, -kUl * kEu, ex[0], ex_side[0]);
  exactCorner(kEl, kUh, -kUh * kEl, ex[1], ex_side[1]);
  // The delivered rows, column-wise in the presolved model.
  std::vector<std::map<HighsInt, double>> got(2);
  const HighsSparseMatrix& a = with.model.a_matrix_;
  check(a.isColwise(), "the presolved matrix is column-wise");
  for (HighsInt c = 0; c < ncol; ++c)
    for (HighsInt e = a.start_[c]; e < a.start_[c + 1]; ++e)
      if (a.index_[e] >= n0) got[a.index_[e] - n0][c] = a.value_[e];
  for (int f = 0; f < 2; ++f) {
    const double lo = with.model.row_lower_[n0 + f];
    bool implied = with.model.row_upper_[n0 + f] >= kHighsInf;
    HighsCDouble worst = kHighsInf;
    for (HighsInt mask = 0; mask < (HighsInt{1} << ncol); ++mask) {
      std::vector<double> w(ncol);
      for (HighsInt c = 0; c < ncol; ++c)
        w[c] = (mask >> c) & 1 ? with.model.col_upper_[c]
                               : with.model.col_lower_[c];
      // slack_delivered - slack_exact, in double-double.
      HighsCDouble diff = -HighsCDouble(lo) + ex_side[f];
      for (const auto& t : got[f]) diff += HighsCDouble(t.second) * w[t.first];
      for (const auto& t : ex[f]) diff -= t.second * w[t.first];
      diff.renormalize();
      if (double(diff) < double(worst)) worst = diff;
      if (double(diff) < 0.0) implied = false;
    }
    char what[160];
    std::snprintf(what, sizeof(what),
                  "corner %d is implied by its exact row over the box "
                  "(least slack margin %.3g)",
                  f + 1, double(worst));
    check(implied, what);
  }
  return beers_test::failures ? 1 : 0;
}
