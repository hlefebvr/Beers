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
#include "beers/check/BeersTestLp.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "lp_data/HighsIis.h"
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

  // A QP's optimum has no simplex ranging: refused, as by the built-in
  for (const char* selector : {"highs", "beers-lp"}) {
    INFO("selector " << selector);
    Highs qp;
    select(qp, selector);
    REQUIRE(qp.readModel(instance("qjh")) != HighsStatus::kError);
    qp.run();
    REQUIRE(qp.getModelStatus() == HighsModelStatus::kOptimal);
    HighsRanging refused;
    REQUIRE(qp.getRanging(refused) == HighsStatus::kError);
    REQUIRE(!refused.valid);
  }
}

// Ranging of a routed LP (a hinted solve; the routes hold the live state):
// the object's basis is installed in the engine's own state for it, the
// ranges equal those of an engine that solved from the same basis and
// pass the re-solve check, and the LP goes on solving through the routes
// afterwards, also after a bound edit.
TEST_CASE("beers-simplex-ranging-routed", "[beers_simplex_services]") {
  Highs host;
  select(host, "beers-lp");
  std::unique_ptr<BeersTestLp> lp = makeRoutedTestLp(host.getOptions());
  Highs reader;
  select(reader, "beers-lp");
  load(reader, "adlittle", false);
  REQUIRE(lp->loadHighsLp(reader.getLp()) == LpReturn::kOk);
  LpSolveRequest request;
  request.hints = kLpHintBilevelPairTree;
  request.method = LpMethod::kDualSimplex;
  LpSolveResult result;
  REQUIRE(lp->solve(request, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
  const double optimum = result.objective;
  const BeersSimplex* routed =
      dynamic_cast<const BeersSimplex*>(&lp->highs().simplexSolver());
  REQUIRE(routed != nullptr);
  REQUIRE(routed->routes() != nullptr);
  REQUIRE(routed->routes()->hasLive());
  HighsRanging ranging;
  REQUIRE(lp->highs().getRanging(ranging) == HighsStatus::kOk);
  REQUIRE(ranging.valid);
  // The same basis solved by an engine of its own
  Highs own;
  select(own, "beers-lp");
  load(own, "adlittle", false);
  REQUIRE(own.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(own.setBasis(lp->highs().getBasis()) == HighsStatus::kOk);
  own.run();
  REQUIRE(own.getBasis().col_status == lp->highs().getBasis().col_status);
  REQUIRE(own.getBasis().row_status == lp->highs().getBasis().row_status);
  HighsRanging reference;
  REQUIRE(own.getRanging(reference) == HighsStatus::kOk);
  RecordDiff diff;
  const double tol = 1e-9;
  compareRecord(ranging.col_cost_up, reference.col_cost_up, tol, diff);
  compareRecord(ranging.col_cost_dn, reference.col_cost_dn, tol, diff);
  compareRecord(ranging.col_bound_up, reference.col_bound_up, tol, diff);
  compareRecord(ranging.col_bound_dn, reference.col_bound_dn, tol, diff);
  compareRecord(ranging.row_bound_up, reference.row_bound_up, tol, diff);
  compareRecord(ranging.row_bound_dn, reference.row_bound_dn, tol, diff);
  REQUIRE(diff.values == 0);
  REQUIRE(diff.objectives == 0);
  testRanging(lp->highs());
  // Still the routes' LP: the same optimum through them
  REQUIRE(lp->solve(request, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(std::fabs(result.objective - optimum) <=
          1e-9 * (1 + std::fabs(optimum)));
  REQUIRE(routed->routes()->hasLive());
  // A bound edit, a routed re-solve, its ranging
  const LpIndex col = 0;
  const double lower = lp->highs().getLp().col_lower_[0];
  const double upper =
      std::max(lower, 0.5 * lp->highs().getSolution().col_value[0]);
  REQUIRE(lp->changeColBounds(1, &col, &lower, &upper) == LpReturn::kOk);
  REQUIRE(lp->solve(request, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(routed->routes()->hasLive());
  REQUIRE(lp->highs().getRanging(ranging) == HighsStatus::kOk);
  testRanging(lp->highs());
}

// The basis condition (getKappa) on the same basis: the exact value
// ||B^-1||_1 ||B||_1 equals the built-in's within rounding, and Hager's
// estimate is at most the exact value. The routes' live factor (a routed
// LP after a hinted solve) gives the exact value of its basis.
TEST_CASE("beers-simplex-basis-condition", "[beers_simplex_services]") {
  for (const std::string& model :
       {"afiro", "adlittle", "avgas", "israel", "shell", "etamacro"}) {
    INFO("model " << model);
    Highs builtin, engine;
    select(builtin, "highs");
    select(engine, "beers-lp");
    load(builtin, model, false);
    load(engine, model, false);
    REQUIRE(builtin.setOptionValue("presolve", "off") == HighsStatus::kOk);
    REQUIRE(engine.setOptionValue("presolve", "off") == HighsStatus::kOk);
    builtin.run();
    REQUIRE(builtin.getModelStatus() == HighsModelStatus::kOptimal);
    // The engine factors the built-in's optimal basis
    REQUIRE(engine.setBasis(builtin.getBasis()) == HighsStatus::kOk);
    engine.run();
    REQUIRE(engine.getModelStatus() == HighsModelStatus::kOptimal);
    if (engine.getBasis().col_status != builtin.getBasis().col_status ||
        engine.getBasis().row_status != builtin.getBasis().row_status)
      continue;
    double builtin_exact = 0, builtin_estimate = 0, engine_exact = 0,
           engine_estimate = 0;
    REQUIRE(builtin.getKappa(builtin_exact, true) == HighsStatus::kOk);
    REQUIRE(builtin.getKappa(builtin_estimate, false) == HighsStatus::kOk);
    REQUIRE(engine.getKappa(engine_exact, true) == HighsStatus::kOk);
    REQUIRE(engine.getKappa(engine_estimate, false) == HighsStatus::kOk);
    if (dev_run)
      printf("%-10s exact %.10g / %.10g estimate %.10g / %.10g\n",
             model.c_str(), engine_exact, builtin_exact, engine_estimate,
             builtin_estimate);
    REQUIRE(std::fabs(engine_exact - builtin_exact) <=
            1e-6 * builtin_exact);
    REQUIRE(engine_estimate <= engine_exact * (1 + 1e-9));
    REQUIRE(engine_estimate > 0);
  }

  // The routes' live factor
  Highs host;
  select(host, "beers-lp");
  std::unique_ptr<BeersTestLp> lp = makeRoutedTestLp(host.getOptions());
  Highs reader;
  select(reader, "beers-lp");
  load(reader, "adlittle", false);
  REQUIRE(lp->loadHighsLp(reader.getLp()) == LpReturn::kOk);
  LpSolveRequest request;
  request.hints = kLpHintBilevelPairTree;
  request.method = LpMethod::kDualSimplex;
  LpSolveResult result;
  REQUIRE(lp->solve(request, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
  const BeersSimplex* routed =
      dynamic_cast<const BeersSimplex*>(&lp->highs().simplexSolver());
  REQUIRE(routed != nullptr);
  REQUIRE(routed->routes() != nullptr);
  REQUIRE(routed->routes()->hasLive());
  double live_exact = 0, live_estimate = 0;
  REQUIRE(lp->highs().getKappa(live_exact, true) == HighsStatus::kOk);
  REQUIRE(lp->highs().getKappa(live_estimate, false) == HighsStatus::kOk);
  REQUIRE(live_estimate == live_exact);
  // The same basis factored by an engine of its own
  Highs own;
  select(own, "beers-lp");
  load(own, "adlittle", false);
  REQUIRE(own.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(own.setBasis(lp->highs().getBasis()) == HighsStatus::kOk);
  own.run();
  REQUIRE(own.getBasis().col_status == lp->highs().getBasis().col_status);
  double own_exact = 0;
  REQUIRE(own.getKappa(own_exact, true) == HighsStatus::kOk);
  if (dev_run)
    printf("routes exact %.10g own exact %.10g\n", live_exact, own_exact);
  REQUIRE(std::isfinite(live_exact));
  REQUIRE(std::fabs(live_exact - own_exact) <= 1e-6 * own_exact);
}

// The statistics record of the last solve: valid after a solve, the
// solve's own iterations (a second solve does not add the first one's),
// factor builds, fill and basis matrix entries; the engine measures no
// densities. The report prints the record.
TEST_CASE("beers-simplex-stats", "[beers_simplex_services]") {
  Highs h;
  select(h, "beers-lp");
  const HighsSimplexStats& stats = h.getSimplexStats();
  REQUIRE(!stats.valid);
  load(h, "adlittle", false);
  REQUIRE(h.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(stats.valid);
  REQUIRE(stats.iteration_count > 0);
  REQUIRE(stats.iteration_count == h.getInfo().simplex_iteration_count);
  REQUIRE(stats.num_invert > 0);
  REQUIRE(stats.last_invert_num_el > 0);
  REQUIRE(stats.last_factored_basis_num_el >= h.getNumRow());
  REQUIRE(stats.col_aq_density == 0);
  REQUIRE(stats.row_DSE_density == 0);
  // A warm re-solve after a cost change: its own iterations only
  const double cost = h.getLp().col_cost_[0];
  REQUIRE(h.changeColCost(0, cost + 100) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(stats.valid);
  REQUIRE(stats.iteration_count == h.getInfo().simplex_iteration_count);
  // Cleared with the solver data, as the built-in's record
  for (const char* selector : {"highs", "beers-lp"}) {
    INFO("selector " << selector);
    Highs c;
    select(c, selector);
    load(c, "adlittle", false);
    REQUIRE(c.run() == HighsStatus::kOk);
    REQUIRE(c.getSimplexStats().valid);
    REQUIRE(c.clearSolver() == HighsStatus::kOk);
    REQUIRE(!c.getSimplexStats().valid);
  }
  // The presolved run: the record is of the clean-up solve of the
  // original LP, the last solve
  Highs p;
  select(p, "beers-lp");
  load(p, "adlittle", false);
  REQUIRE(p.run() == HighsStatus::kOk);
  REQUIRE(p.getSimplexStats().valid);
  REQUIRE(p.getSimplexStats().iteration_count <=
          p.getInfo().simplex_iteration_count);
  const std::string file = "beers-simplex-stats.txt";
  std::FILE* f = std::fopen(file.c_str(), "w");
  REQUIRE(f != nullptr);
  h.reportSimplexStats(f);
  std::fclose(f);
  f = std::fopen(file.c_str(), "r");
  REQUIRE(f != nullptr);
  char buffer[4096];
  const size_t got = std::fread(buffer, 1, sizeof(buffer) - 1, f);
  std::fclose(f);
  std::remove(file.c_str());
  buffer[got] = 0;
  REQUIRE(std::string(buffer).find("iteration_count") != std::string::npos);
  REQUIRE(std::string(buffer).find("valid                      = 1") !=
          std::string::npos);
}

// Under simplex_strategy = primal the record counts the solve's
// iterations whichever loop made them (the engine counts its primal
// iterations apart from its dual ones).
TEST_CASE("beers-simplex-stats-primal", "[beers_simplex_services]") {
  Highs h;
  select(h, "beers-lp");
  load(h, "afiro", false);
  REQUIRE(h.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("simplex_strategy", kSimplexStrategyPrimal) ==
          HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getSimplexStats().valid);
  REQUIRE(h.getInfo().simplex_iteration_count > 0);
  REQUIRE(h.getSimplexStats().iteration_count ==
          h.getInfo().simplex_iteration_count);
}

namespace {
// Rows of B^-1 by position, squared norms: the exact dual steepest-edge
// weights of the object's basis matrix
std::vector<double> exactWeights(Highs& h) {
  const HighsInt m = h.getNumRow();
  std::vector<double> weights(static_cast<size_t>(m), 0.0);
  std::vector<double> row(static_cast<size_t>(m), 0.0);
  for (HighsInt r = 0; r < m; ++r) {
    REQUIRE(h.getBasisInverseRow(r, row.data()) == HighsStatus::kOk);
    for (const double v : row) weights[size_t(r)] += v * v;
  }
  return weights;
}
}  // namespace

// The dual edge weights: one per basis position, positive, from the
// engine's own state after a solve and from the routes' live state after
// a hinted solve. On an LP the engine does not scale (all entries +-1)
// the weights of a freshly installed basis are the exact squared norms of
// the rows of B^-1, position by position.
TEST_CASE("beers-simplex-dual-edge-weights", "[beers_simplex_services]") {
  {
    Highs h;
    select(h, "beers-lp");
    load(h, "adlittle", false);
    REQUIRE(h.setOptionValue("presolve", "off") == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    const double* weights = h.getDualEdgeWeights();
    REQUIRE(weights != nullptr);
    for (HighsInt r = 0; r < h.getNumRow(); ++r) REQUIRE(weights[r] > 0);
    // No factor, no weights
    REQUIRE(h.clearSolver() == HighsStatus::kOk);
    REQUIRE(h.getDualEdgeWeights() == nullptr);
  }
  {
    // A transportation LP: every coefficient 1
    HighsLp lp;
    const HighsInt supply = 3, demand = 4;
    lp.num_col_ = supply * demand;
    lp.num_row_ = supply + demand;
    lp.col_cost_.resize(size_t(lp.num_col_));
    lp.col_lower_.assign(size_t(lp.num_col_), 0);
    lp.col_upper_.assign(size_t(lp.num_col_), kHighsInf);
    lp.row_lower_ = {-kHighsInf, -kHighsInf, -kHighsInf, 3, 2, 4, 1};
    lp.row_upper_ = {4, 3, 5, kHighsInf, kHighsInf, kHighsInf, kHighsInf};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_.assign(1, 0);
    for (HighsInt s = 0; s < supply; ++s)
      for (HighsInt d = 0; d < demand; ++d) {
        lp.col_cost_[size_t(s * demand + d)] = 1 + (3 * s + 5 * d) % 7;
        lp.a_matrix_.index_.push_back(s);
        lp.a_matrix_.index_.push_back(supply + d);
        lp.a_matrix_.value_.push_back(1);
        lp.a_matrix_.value_.push_back(1);
        lp.a_matrix_.start_.push_back(HighsInt(lp.a_matrix_.index_.size()));
      }
    Highs builtin;
    select(builtin, "highs");
    REQUIRE(builtin.passModel(lp) == HighsStatus::kOk);
    REQUIRE(builtin.run() == HighsStatus::kOk);
    REQUIRE(builtin.getModelStatus() == HighsModelStatus::kOptimal);
    Highs h;
    select(h, "beers-lp");
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    // The installed basis (the built-in's optimal one): exact weights
    REQUIRE(h.setBasis(builtin.getBasis()) == HighsStatus::kOk);
    std::vector<HighsInt> basic(size_t(lp.num_row_));
    REQUIRE(h.getBasicVariables(basic.data()) == HighsStatus::kOk);
    const double* weights = h.getDualEdgeWeights();
    REQUIRE(weights != nullptr);
    const std::vector<double> exact = exactWeights(h);
    for (HighsInt r = 0; r < lp.num_row_; ++r) {
      INFO("position " << r);
      REQUIRE(std::fabs(weights[r] - exact[size_t(r)]) <=
              1e-9 * (1 + exact[size_t(r)]));
    }
  }
  {
    // The routes' live state
    Highs host;
    select(host, "beers-lp");
    std::unique_ptr<BeersTestLp> lp = makeRoutedTestLp(host.getOptions());
    Highs reader;
    select(reader, "beers-lp");
    load(reader, "adlittle", false);
    REQUIRE(lp->loadHighsLp(reader.getLp()) == LpReturn::kOk);
    LpSolveRequest request;
    request.hints = kLpHintBilevelPairTree;
    request.method = LpMethod::kDualSimplex;
    LpSolveResult result;
    REQUIRE(lp->solve(request, result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    const BeersSimplex* routed =
        dynamic_cast<const BeersSimplex*>(&lp->highs().simplexSolver());
    REQUIRE(routed != nullptr);
    REQUIRE(routed->routes() != nullptr);
    REQUIRE(routed->routes()->hasLive());
    const double* weights = lp->highs().getDualEdgeWeights();
    REQUIRE(weights != nullptr);
    for (HighsInt r = 0; r < lp->highs().getNumRow(); ++r)
      REQUIRE(weights[r] > 0);
  }
}

// The two services the engine leaves unavailable, as documented: the
// primal phase-1 duals (an empty vector: their one reader in the IIS sits
// behind a constant-false switch and an assertion, and the IIS of an
// infeasible LP is found without them) and the hot start record (invalid;
// its consumer setHotStart is deprecated and refuses under either
// simplex solver).
TEST_CASE("beers-simplex-unavailable-services", "[beers_simplex_services]") {
  Highs h;
  select(h, "beers-lp");
  load(h, "galenet", false);
  REQUIRE(h.setOptionValue("presolve", "off") == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("simplex_strategy", kSimplexStrategyPrimal) ==
          HighsStatus::kOk);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kInfeasible);
  REQUIRE(h.getPrimalPhase1Dual().empty());
  REQUIRE(h.setOptionValue("iis_strategy", kIisStrategyIrreducible) ==
          HighsStatus::kOk);
  HighsIis iis;
  REQUIRE(h.getIis(iis) == HighsStatus::kOk);
  REQUIRE(iis.valid_);
  REQUIRE(iis.status_ == kIisModelStatusIrreducible);
  REQUIRE(iis.col_index_.size() + iis.row_index_.size() > 0);
  REQUIRE(!h.getHotStart().valid);
  for (const char* selector : {"highs", "beers-lp"}) {
    Highs other;
    select(other, selector);
    REQUIRE(other.setHotStart(h.getHotStart()) == HighsStatus::kError);
  }
}
