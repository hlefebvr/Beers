// Implementation-neutral forms of HiGHS unit cases that assert what only
// the built-in simplex does (its vertex among optimal ones, its iteration
// counts, a ray known at once or only on demand, a ray that is a row of
// B^-1 of the final basis, its time to an IIS). Each runs under both
// simplex solvers (bilevel_simplex_solver = highs and beers-lp) and keeps
// the part of the upstream case that holds for any correct simplex: the
// answer's status and objective, a ray that proves what it claims, a
// time limit that ends an IIS computation. See
// beers/docs/simplex_interface.md, "The HiGHS check/ suite".
// Available under the MIT License; see LICENSE.
#include <cmath>
#include <cstdio>
#include <string>
#include <algorithm>
#include <vector>

#include "HCheckConfig.h"
#include "Highs.h"
#include "check/SpecialLps.h"
#include "catch.hpp"
#include "lp_data/HighsIis.h"

bool checkPrimalRayValue(Highs& highs, const std::vector<double>& primal_ray_value);

namespace {

const char* const kSelectors[] = {"highs", "beers-lp"};

std::string instance(const std::string& model) {
  return std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
}

void select(Highs& h, const std::string& solver) {
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", solver) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue("output_flag", false) == HighsStatus::kOk);
}

// Whether y (one multiplier per row) proves the LP infeasible, independent
// of any basis: with z = A^T y, every x in the column box gives z^T x in
// [x_min, x_max], every row activity r in the row box gives y^T r in
// [r_min, r_max], and y^T A x = z^T x, so disjoint intervals leave no x.
// Entries of z below the rounding of their products (relative 1e-9) are
// taken as zero, as is a multiplier below 1e-12 relative to the largest.
bool provesInfeasible(const HighsLp& lp, const std::vector<double>& y) {
  const HighsInt m = lp.num_row_, n = lp.num_col_;
  if (y.size() != size_t(m)) return false;
  double y_max = 0;
  for (const double v : y) y_max = std::max(y_max, std::fabs(v));
  if (!(y_max > 0)) return false;
  auto product = [](const double coefficient, const double bound) {
    return coefficient == 0 ? 0.0 : coefficient * bound;
  };
  double r_min = 0, r_max = 0, scale = 0;
  for (HighsInt i = 0; i < m; ++i) {
    double v = y[size_t(i)];
    if (std::fabs(v) <= 1e-12 * y_max) v = 0;
    r_min += product(v, v > 0 ? lp.row_lower_[i] : lp.row_upper_[i]);
    r_max += product(v, v > 0 ? lp.row_upper_[i] : lp.row_lower_[i]);
  }
  double x_min = 0, x_max = 0;
  for (HighsInt j = 0; j < n; ++j) {
    double z = 0, size = 0;
    for (HighsInt e = lp.a_matrix_.start_[j]; e < lp.a_matrix_.start_[j + 1];
         ++e) {
      const double term = y[size_t(lp.a_matrix_.index_[e])] *
                          lp.a_matrix_.value_[e];
      z += term;
      size += std::fabs(term);
    }
    if (std::fabs(z) <= 1e-9 * std::max(size, 1e-12 * y_max)) z = 0;
    x_min += product(z, z > 0 ? lp.col_lower_[j] : lp.col_upper_[j]);
    x_max += product(z, z > 0 ? lp.col_upper_[j] : lp.col_lower_[j]);
    scale = std::max(scale, size);
  }
  const double gap_tolerance = 1e-7 * std::max(1.0, scale);
  return r_max < x_min - gap_tolerance || x_max < r_min - gap_tolerance;
}

}  // namespace

// user-small-cost-scale: with the costs scaled by 2^-30 every vertex of
// this LP is optimal within the dual tolerance; the built-in stops at the
// slack vertex, another simplex may go on to the vertex of the unscaled
// optimum. Neutral: an optimal answer within the tolerances, and the
// unscaled optimum back once the scale is 0.
TEST_CASE("beers-neutral-user-small-cost-scale", "[beers_simplex_neutral]") {
  for (const char* selector : kSelectors) {
    INFO("selector " << selector);
    Highs highs;
    select(highs, selector);
    const HighsSolution& solution = highs.getSolution();
    highs.setOptionValue("presolve", kHighsOffString);
    const double inf = kHighsInf;
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 2;
    lp.col_cost_ = {10, 25};
    lp.sense_ = ObjSense::kMaximize;
    lp.col_lower_ = {0, 0};
    lp.col_upper_ = {inf, inf};
    lp.row_lower_ = {-inf, -inf};
    lp.row_upper_ = {80, 120};
    lp.a_matrix_.start_ = {0, 2, 4};
    lp.a_matrix_.index_ = {0, 1, 0, 1};
    lp.a_matrix_.value_ = {1, 1, 2, 4};
    REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(solution.col_value[0] == 40);
    REQUIRE(solution.col_value[1] == 20);

    REQUIRE(highs.setOptionValue("user_objective_scale", -30) ==
            HighsStatus::kOk);
    highs.clearSolver();
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
    // (The info measures the unscaled duals, by which the slack vertex
    // is not optimal.) A vertex: (0, 0) or (40, 20)
    REQUIRE(highs.getInfo().num_primal_infeasibilities == 0);
    const bool slack = solution.col_value[0] == 0 && solution.col_value[1] == 0;
    const bool optimum =
        solution.col_value[0] == 40 && solution.col_value[1] == 20;
    REQUIRE((slack || optimum));

    REQUIRE(highs.setOptionValue("user_objective_scale", 0) ==
            HighsStatus::kOk);
    REQUIRE(highs.run() == HighsStatus::kOk);
    REQUIRE(solution.col_value[0] == 40);
    REQUIRE(solution.col_value[1] == 20);

    REQUIRE(highs.readModel(instance("flugpl")) != HighsStatus::kError);
    REQUIRE(highs.setOptionValue("user_objective_scale", -30) ==
            HighsStatus::kOk);
    REQUIRE(highs.run() != HighsStatus::kError);
    highs.resetGlobalScheduler(true);
  }
}

// get-fixed-lp: the fixed LP of a MIP solution, solved from the retained
// solution and from the fixed LP the object builds, gives the objective of
// the MIP solve it was fixed from; the upstream case's iteration counts (0)
// are the pivot path of the built-in's completion of a basis built from the
// solution.  The second MIP solve (presolve off) may end on another
// incumbent, one whose integer values lie inside the integrality
// tolerance; its objective must agree with the first solve's within the
// MIP's relative gap.
TEST_CASE("beers-neutral-get-fixed-lp", "[beers_simplex_neutral]") {
  for (const char* selector : kSelectors) {
    INFO("selector " << selector);
    const double tolerance = 1e-8;
    Highs h;
    select(h, selector);
    REQUIRE(h.readModel(instance("flugpl")) == HighsStatus::kOk);
    HighsLp fixed_lp;
    REQUIRE(h.getFixedLp(fixed_lp) == HighsStatus::kError);
    REQUIRE(h.run() == HighsStatus::kOk);
    const double mip_objective = h.getInfo().objective_function_value;
    const HighsSolution solution = h.getSolution();
    const HighsLp mip = h.getLp();
    std::vector<HighsInt> col_set;
    std::vector<double> fixed_value;
    for (HighsInt j = 0; j < mip.num_col_; ++j)
      if (mip.integrality_[j] == HighsVarType::kInteger) {
        col_set.push_back(j);
        fixed_value.push_back(solution.col_value[j]);
      }
    h.clearIntegrality();
    h.changeColsBounds(HighsInt(col_set.size()), col_set.data(),
                       fixed_value.data(), fixed_value.data());
    h.setOptionValue("presolve", kHighsOffString);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(std::fabs(h.getInfo().objective_function_value - mip_objective) <
            tolerance);
    h.clearSolver();
    REQUIRE(h.setSolution(solution) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(std::fabs(h.getInfo().objective_function_value - mip_objective) <
            tolerance);
    REQUIRE(h.passModel(mip) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    const double second_mip_objective = h.getInfo().objective_function_value;
    double mip_rel_gap = 0;
    REQUIRE(h.getOptionValue("mip_rel_gap", mip_rel_gap) == HighsStatus::kOk);
    REQUIRE(std::fabs(second_mip_objective - mip_objective) <=
            mip_rel_gap * std::max(1.0, std::fabs(mip_objective)));
    REQUIRE(h.getFixedLp(fixed_lp) == HighsStatus::kOk);
    REQUIRE(h.passModel(fixed_lp) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    REQUIRE(std::fabs(h.getInfo().objective_function_value -
                      second_mip_objective) < tolerance);
    h.resetGlobalScheduler(true);
  }
}

// check-set-lp-solution: a run from the saved optimal solution (and from
// the sparse solution file) is optimal with the same objective. The
// upstream case's fewer-iterations check measures the start the built-in
// builds from a solution, not the answer.
TEST_CASE("beers-neutral-set-lp-solution", "[beers_simplex_neutral]") {
  for (const char* selector : kSelectors) {
    for (const std::string model : {"adlittle", "shell", "stair"}) {
      INFO("selector " << selector << " model " << model);
      Highs highs;
      select(highs, selector);
      REQUIRE(highs.readModel(instance(model)) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
      const double objective = highs.getInfo().objective_function_value;
      const HighsSolution solution = highs.getSolution();
      const double tolerance = 1e-7 * std::max(1.0, std::fabs(objective));
      highs.clear();
      select(highs, selector);
      REQUIRE(highs.readModel(instance(model)) == HighsStatus::kOk);
      REQUIRE(highs.setSolution(solution) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
      REQUIRE(std::fabs(highs.getInfo().objective_function_value - objective) <
              tolerance);
      const std::string file =
          std::string("beers-neutral-") + selector + "-" + model + ".sol";
      REQUIRE(highs.writeSolution(file, kSolutionStyleSparse) ==
              HighsStatus::kOk);
      highs.clear();
      select(highs, selector);
      REQUIRE(highs.readModel(instance(model)) == HighsStatus::kOk);
      REQUIRE(highs.readSolution(file) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
      REQUIRE(std::fabs(highs.getInfo().objective_function_value - objective) <
              tolerance);
      std::remove(file.c_str());
      highs.resetGlobalScheduler(true);
    }
  }
}

// Rays, Rays-galenet, Rays-464a: the rays a simplex reports prove what
// they claim, whichever basis they came with and whenever they became
// known. A dual ray proves infeasibility as a Farkas certificate checked
// without the basis (the upstream check reads the final basis's statuses
// and so assumes a ray that is a row of B^-1 of it); a primal ray is a
// direction of unboundedness (checkPrimalRayValue).
TEST_CASE("beers-neutral-rays", "[beers_simplex_neutral]") {
  for (const char* selector : kSelectors) {
    INFO("selector " << selector);
    // galenet, and further infeasible LPs of check/instances
    for (const std::string model : {"galenet", "box1", "forest6", "klein1"}) {
      INFO("model " << model);
      Highs highs;
      select(highs, selector);
      REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
      REQUIRE(highs.readModel(instance(model)) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
      REQUIRE(highs.getModelStatus() == HighsModelStatus::kInfeasible);
      bool has_dual_ray = false;
      std::vector<double> ray(size_t(highs.getNumRow()));
      REQUIRE(highs.getDualRay(has_dual_ray, ray.data()) == HighsStatus::kOk);
      REQUIRE(has_dual_ray);
      REQUIRE(provesInfeasible(highs.getLp(), ray));
      highs.resetGlobalScheduler(true);
    }
    // The primal and dual infeasible LP of Rays: infeasible; a ray known
    // at once and the one asked for both prove it
    {
      Highs highs;
      select(highs, selector);
      REQUIRE(highs.setOptionValue("presolve", "off") == HighsStatus::kOk);
      SpecialLps special_lps;
      HighsLp lp;
      HighsModelStatus require_model_status;
      special_lps.primalDualInfeasible1Lp(lp, require_model_status);
      REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
      REQUIRE(highs.getModelStatus() == require_model_status);
      bool has_dual_ray = false;
      std::vector<double> ray(size_t(lp.num_row_));
      REQUIRE(highs.getDualRay(has_dual_ray) == HighsStatus::kOk);
      REQUIRE(highs.getDualRay(has_dual_ray, ray.data()) == HighsStatus::kOk);
      REQUIRE(has_dual_ray);
      REQUIRE(provesInfeasible(highs.getLp(), ray));
      bool has_primal_ray = true;
      REQUIRE(highs.getPrimalRay(has_primal_ray) == HighsStatus::kOk);
      REQUIRE(!has_primal_ray);
      highs.resetGlobalScheduler(true);
    }
    // Rays-464a: min -x - y, x - y = 0, x and y free: the ray (d, d)
    {
      Highs highs;
      select(highs, selector);
      highs.addCol(-1.0, -kHighsInf, kHighsInf, 0, nullptr, nullptr);
      highs.addCol(-1.0, -kHighsInf, kHighsInf, 0, nullptr, nullptr);
      HighsInt index[2] = {0, 1};
      double value[2] = {1.0, -1.0};
      highs.addRow(0.0, 0.0, 2, index, value);
      REQUIRE(highs.setOptionValue("allow_unbounded_or_infeasible", true) ==
              HighsStatus::kOk);
      for (const char* presolve : {"off", "on"}) {
        INFO("presolve " << presolve);
        REQUIRE(highs.setOptionValue("presolve", presolve) ==
                HighsStatus::kOk);
        REQUIRE(highs.setBasis() == HighsStatus::kOk);
        REQUIRE(highs.run() == HighsStatus::kOk);
        const HighsModelStatus status = highs.getModelStatus();
        REQUIRE((status == HighsModelStatus::kUnbounded ||
                 status == HighsModelStatus::kUnboundedOrInfeasible));
        for (int pass = 0; pass < 2; ++pass) {
          bool has_primal_ray = false;
          std::vector<double> ray(2);
          REQUIRE(highs.getPrimalRay(has_primal_ray, ray.data()) ==
                  HighsStatus::kOk);
          REQUIRE(has_primal_ray);
          REQUIRE(ray[0] == ray[1]);
          REQUIRE(ray[0] > 0);
          REQUIRE(checkPrimalRayValue(highs, ray));
        }
        REQUIRE(highs.getModelStatus() == HighsModelStatus::kUnbounded);
        bool has_dual_ray = true;
        REQUIRE(highs.getDualRay(has_dual_ray) == HighsStatus::kOk);
        REQUIRE(!has_dual_ray);
        // The options the ray's solve changed are restored
        bool allow = false;
        REQUIRE(highs.getOptionValue("allow_unbounded_or_infeasible",
                                     allow) == HighsStatus::kOk);
        REQUIRE(allow);
        std::string presolve_now;
        REQUIRE(highs.getOptionValue("presolve", presolve_now) ==
                HighsStatus::kOk);
        REQUIRE(presolve_now == presolve);
      }
      highs.resetGlobalScheduler(true);
    }
    // Rays-2415: an unbounded MIP, whose ray getPrimalRay finds by a
    // re-solve of the relaxation with presolve off; the options it
    // changed for that solve and the MIP's dual solution status are
    // restored whichever way the solver records the ray
    {
      Highs highs;
      select(highs, selector);
      HighsLp lp;
      lp.num_col_ = 1;
      lp.num_row_ = 1;
      lp.col_cost_ = {-1};
      lp.col_lower_ = {0};
      lp.col_upper_ = {kHighsInf};
      lp.row_lower_ = {0};
      lp.row_upper_ = {kHighsInf};
      lp.a_matrix_.start_ = {0, 1};
      lp.a_matrix_.index_ = {0};
      lp.a_matrix_.value_ = {1};
      lp.integrality_ = {HighsVarType::kInteger};
      REQUIRE(highs.passModel(lp) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
      bool has_primal_ray = false;
      std::vector<double> ray(1);
      REQUIRE(highs.getPrimalRay(has_primal_ray, ray.data()) ==
              HighsStatus::kOk);
      REQUIRE(has_primal_ray);
      REQUIRE(ray[0] > 0);
      std::string presolve_now;
      REQUIRE(highs.getOptionValue("presolve", presolve_now) ==
              HighsStatus::kOk);
      REQUIRE(presolve_now == kHighsChooseString);
      bool relaxation = true;
      REQUIRE(highs.getOptionValue("solve_relaxation", relaxation) ==
              HighsStatus::kOk);
      REQUIRE(!relaxation);
      REQUIRE(highs.getInfo().dual_solution_status == kSolutionStatusNone);
      highs.resetGlobalScheduler(true);
    }
  }
}

// lp-get-iis-time-limit-deletion: the upstream case counts on the
// built-in needing more than its second of IIS time on cplex1. Neutral:
// a limit far below any simplex's IIS time ends the deletion with a valid
// partial set and the time-limit status; without a limit the IIS is
// complete and irreducible.
TEST_CASE("beers-neutral-iis-time-limit", "[beers_simplex_neutral]") {
  for (const char* selector : kSelectors) {
    INFO("selector " << selector);
    for (const double limit : {1e-3, kHighsInf}) {
      INFO("iis_time_limit " << limit);
      Highs highs;
      select(highs, selector);
      REQUIRE(highs.readModel(instance("cplex1")) == HighsStatus::kOk);
      REQUIRE(highs.run() == HighsStatus::kOk);
      REQUIRE(highs.setOptionValue("iis_strategy", kIisStrategyIrreducible) ==
              HighsStatus::kOk);
      REQUIRE(highs.setOptionValue("iis_time_limit", limit) ==
              HighsStatus::kOk);
      HighsIis iis;
      const HighsStatus status = highs.getIis(iis);
      REQUIRE(iis.valid_);
      if (limit < kHighsInf) {
        REQUIRE(status == HighsStatus::kWarning);
        REQUIRE(iis.status_ == kIisModelStatusTimeLimit);
      } else {
        REQUIRE(status == HighsStatus::kOk);
        REQUIRE(iis.status_ == kIisModelStatusIrreducible);
      }
      REQUIRE(iis.col_index_.size() + iis.row_index_.size() > 0);
      highs.resetGlobalScheduler(true);
    }
  }
}
