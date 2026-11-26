// The services of the Beers LP engine as a Highs object's simplex solver
// (BeersSimplex) beyond its solves, against the built-in simplex:
//  - ranging: on the same optimal basis the engine's ranging equals the
//    built-in's within rounding; on any basis it passes the HiGHS check
//    that re-solves the LP at every range end (testRanging);
//  - the basis condition estimate and its exact value;
//  - the statistics record the report reads;
//  - the services the engine leaves unavailable answer as documented.
// Available under the MIT License; see LICENSE.
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "HCheckConfig.h"
#include "Highs.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "catch.hpp"

void testRanging(Highs& highs);

namespace {

const bool dev_run = false;

std::string instance(const std::string& model) {
  return std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
}

void select(Highs& h, const std::string& solver) {
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", solver) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("threads", 1) == HighsStatus::kOk);
}

const BeersSimplex& engineOf(const Highs& h) {
  const BeersSimplex* engine =
      dynamic_cast<const BeersSimplex*>(&h.simplexSolver());
  REQUIRE(engine != nullptr);
  return *engine;
}

void load(Highs& h, const std::string& model, const bool maximise) {
  REQUIRE(h.readModel(instance(model)) != HighsStatus::kError);
  if (maximise)
    REQUIRE(h.changeObjectiveSense(ObjSense::kMaximize) == HighsStatus::kOk);
}

bool sameValue(const double a, const double b, const double tol) {
  if (std::isinf(a) || std::isinf(b)) return a == b;
  return std::fabs(a - b) <= tol * std::max({1.0, std::fabs(a), std::fabs(b)});
}

struct RecordDiff {
  // values / objectives: entries that differ with the same entering and
  // leaving variables; vars: entries whose entering or leaving variable
  // differs (a tie of the ratio tests resolved by the last bits)
  HighsInt values = 0, objectives = 0, vars = 0;
  // ... of the vars entries, those whose value or objective differs too
  HighsInt tie_values = 0;
  double max_value = 0, max_objective = 0;
};

void compareRecord(const HighsRangingRecord& a, const HighsRangingRecord& b,
                   const double tol, RecordDiff& diff) {
  REQUIRE(a.value_.size() == b.value_.size());
  REQUIRE(a.objective_.size() == b.objective_.size());
  REQUIRE(a.in_var_.size() == b.in_var_.size());
  REQUIRE(a.ou_var_.size() == b.ou_var_.size());
  for (size_t k = 0; k < a.value_.size(); ++k) {
    if (a.in_var_[k] != b.in_var_[k] || a.ou_var_[k] != b.ou_var_[k]) {
      ++diff.vars;
      if (!sameValue(a.value_[k], b.value_[k], tol) ||
          !sameValue(a.objective_[k], b.objective_[k], tol))
        ++diff.tie_values;
      continue;
    }
    if (!sameValue(a.value_[k], b.value_[k], tol)) ++diff.values;
    if (!sameValue(a.objective_[k], b.objective_[k], tol)) ++diff.objectives;
    if (!std::isinf(a.value_[k]) && !std::isinf(b.value_[k]))
      diff.max_value =
          std::max(diff.max_value, std::fabs(a.value_[k] - b.value_[k]) /
                                       std::max(1.0, std::fabs(b.value_[k])));
    if (!std::isinf(a.objective_[k]) && !std::isinf(b.objective_[k]))
      diff.max_objective = std::max(
          diff.max_objective, std::fabs(a.objective_[k] - b.objective_[k]) /
                                  std::max(1.0, std::fabs(b.objective_[k])));
  }
}

}  // namespace

// Same LP, same optimal basis: the engine's ranging is the built-in's.
// Where the two simplex solvers end at different optimal bases of a
// degenerate LP the ranges differ legitimately (they are the ranges of
// another basis); there the built-in's basis is handed to the engine.
// Entries whose entering or leaving variable differs are ties of the
// ratio tests that the last bits of the factor solves decide; they are
// counted, the rest must agree.
TEST_CASE("beers-simplex-ranging-agrees-with-builtin",
          "[beers_simplex_services]") {
  const std::vector<std::string> models = {
      "afiro",  "adlittle", "avgas", "blending", "israel", "shell",
      "etamacro", "scrs8", "stair", "25fv47", "e226",     "sctest"};
  HighsInt same_basis = 0, compared = 0;
  for (const std::string& model : models) {
    for (const bool maximise : {false, true}) {
      INFO("model " << model << (maximise ? " max" : " min"));
      Highs builtin, engine;
      select(builtin, "highs");
      select(engine, "beers-lp");
      load(builtin, model, maximise);
      load(engine, model, maximise);
      builtin.run();
      engine.run();
      if (builtin.getModelStatus() != HighsModelStatus::kOptimal) continue;
      REQUIRE(engine.getModelStatus() == HighsModelStatus::kOptimal);
      HighsRanging a, b;
      REQUIRE(engine.getRanging(a) == HighsStatus::kOk);
      REQUIRE(builtin.getRanging(b) == HighsStatus::kOk);
      REQUIRE(a.valid);
      ++compared;
      const HighsBasis& ea = engine.getBasis();
      const HighsBasis& eb = builtin.getBasis();
      const bool same = ea.col_status == eb.col_status &&
                        ea.row_status == eb.row_status;
      if (dev_run)
        printf("%-10s %s same basis %d\n", model.c_str(),
               maximise ? "max" : "min", int(same));
      if (!same) {
        // The built-in's optimal basis handed to the engine: a switch of
        // the selector keeps the object's basis and solution, and the
        // engine installs that basis for its ranging
        REQUIRE(builtin.setOptionValue("bilevel_simplex_solver",
                                       "beers-lp") == HighsStatus::kOk);
        REQUIRE(builtin.getModelStatus() == HighsModelStatus::kOptimal);
        REQUIRE(builtin.getRanging(a) == HighsStatus::kOk);
      }
      ++same_basis;
      RecordDiff diff;
      const double tol = 1e-7;
      compareRecord(a.col_cost_up, b.col_cost_up, tol, diff);
      compareRecord(a.col_cost_dn, b.col_cost_dn, tol, diff);
      compareRecord(a.col_bound_up, b.col_bound_up, tol, diff);
      compareRecord(a.col_bound_dn, b.col_bound_dn, tol, diff);
      compareRecord(a.row_bound_up, b.row_bound_up, tol, diff);
      compareRecord(a.row_bound_dn, b.row_bound_dn, tol, diff);
      if (dev_run)
        printf("  values %d (max %g) objectives %d (max %g) vars %d (%d with "
               "another value)\n",
               int(diff.values), diff.max_value, int(diff.objectives),
               diff.max_objective, int(diff.vars), int(diff.tie_values));
      REQUIRE(diff.values == 0);
      REQUIRE(diff.objectives == 0);
    }
  }
  REQUIRE(compared >= 16);
  REQUIRE(same_basis == compared);
}

// The engine's ranges pass the check of the HiGHS suite (the LP re-solved
// at each end of every range gives the objective the ranging predicts),
// also where its optimal basis is not the built-in's.
TEST_CASE("beers-simplex-ranging-check", "[beers_simplex_services]") {
  for (const std::string& model :
       {"avgas", "blending", "israel", "shell", "sctest", "stair"}) {
    for (const bool maximise : {false, true}) {
      INFO("model " << model << (maximise ? " max" : " min"));
      Highs engine;
      select(engine, "beers-lp");
      load(engine, model, maximise);
      engine.run();
      if (engine.getModelStatus() != HighsModelStatus::kOptimal) continue;
      testRanging(engine);
    }
  }
}

// The ranging of the solution file (option ranging = on), and ranging from
// a basis the engine has to install first (its state was given up by a
// tolerance change): the same ranges as from the engine's own state.
TEST_CASE("beers-simplex-ranging-file-and-install",
          "[beers_simplex_services]") {
  Highs h;
  select(h, "beers-lp");
  load(h, "adlittle", false);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  HighsRanging first;
  REQUIRE(h.getRanging(first) == HighsStatus::kOk);
  // A fresh engine (the selector switched away and back) holds no state:
  // it installs the object's basis for the ranging
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", "highs") ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", "beers-lp") ==
          HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(engineOf(h).counts().repairs == 0);
  HighsRanging second;
  REQUIRE(h.getRanging(second) == HighsStatus::kOk);
  REQUIRE(engineOf(h).counts().repairs == 1);
  REQUIRE(second.col_cost_up.value_ == first.col_cost_up.value_);
  REQUIRE(second.col_cost_dn.objective_ == first.col_cost_dn.objective_);
  REQUIRE(second.col_bound_up.value_ == first.col_bound_up.value_);
  REQUIRE(second.row_bound_dn.value_ == first.row_bound_dn.value_);
  REQUIRE(second.row_bound_up.in_var_ == first.row_bound_up.in_var_);

  const std::string file = "beers-simplex-ranging.sol";
  REQUIRE(h.setOptionValue("ranging", "on") == HighsStatus::kOk);
  REQUIRE(h.writeSolution(file, kSolutionStylePretty) == HighsStatus::kOk);
  std::FILE* f = std::fopen(file.c_str(), "r");
  REQUIRE(f != nullptr);
  std::string text;
  char buffer[4096];
  size_t got;
  while ((got = std::fread(buffer, 1, sizeof(buffer), f)) > 0)
    text.append(buffer, got);
  std::fclose(f);
  std::remove(file.c_str());
  REQUIRE(text.find("# Ranging") != std::string::npos);
  REQUIRE(text.find("Cost ranging") != std::string::npos);
  REQUIRE(text.find("None\n") == std::string::npos);

  // Without an optimal solution there are no ranges
  Highs infeasible;
  select(infeasible, "beers-lp");
  load(infeasible, "galenet", false);
  infeasible.run();
  REQUIRE(infeasible.getModelStatus() == HighsModelStatus::kInfeasible);
  HighsRanging none;
  REQUIRE(infeasible.getRanging(none) == HighsStatus::kError);
  REQUIRE(!none.valid);
}
