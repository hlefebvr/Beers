// The Beers LP engine as a Highs object's simplex solver (BeersSimplex):
//  - the lazy-export contract: an object whose engine holds every part of
//    a direct answer back gives, getter by getter and after every edit,
//    basis or solution set from outside, exactly what the same object
//    gives when its getters are read right after each solve;
//  - agreement with the built-in simplex on status and objective for
//    every solve kind of the object's skeleton (incumbent, presolved,
//    postsolve and interior point clean-up, primal settle) and the direct
//    path, on LPs of check/instances;
//  - the built-in simplex is never entered under beers-lp (route tally),
//    with presolve on, after an interior point solve and on an unhinted
//    solve.
// Available under the MIT License; see LICENSE.
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

#include "HCheckConfig.h"
#include "Highs.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "catch.hpp"
#include "lp_data/HighsSimplex.h"
#include "lp_data/HighsSolution.h"

namespace {

std::string instance(const std::string& model) {
  return std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
}

const BeersSimplex& engineOf(const Highs& h) {
  const BeersSimplex* engine =
      dynamic_cast<const BeersSimplex*>(&h.simplexSolver());
  REQUIRE(engine != nullptr);
  return *engine;
}

void select(Highs& h, const std::string& solver) {
  REQUIRE(h.setOptionValue("bilevel_simplex_solver", solver) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue("output_flag", false) == HighsStatus::kOk);
  REQUIRE(h.setOptionValue("threads", 1) == HighsStatus::kOk);
}

bool relativelyEqual(const double a, const double b, const double tol) {
  return std::fabs(a - b) <= tol * std::max(1.0, std::fabs(a));
}

// Everything a reader of the object sees, compared bitwise.
void requireSameAnswer(const Highs& late, const Highs& early,
                       const std::string& step) {
  INFO("step " << step);
  REQUIRE(late.getModelStatus() == early.getModelStatus());
  const HighsInfo& a = late.getInfo();
  const HighsInfo& b = early.getInfo();
  REQUIRE(a.valid == b.valid);
  REQUIRE(a.objective_function_value == b.objective_function_value);
  REQUIRE(a.simplex_iteration_count == b.simplex_iteration_count);
  REQUIRE(a.primal_solution_status == b.primal_solution_status);
  REQUIRE(a.dual_solution_status == b.dual_solution_status);
  REQUIRE(a.basis_validity == b.basis_validity);
  REQUIRE(a.num_primal_infeasibilities == b.num_primal_infeasibilities);
  REQUIRE(a.max_primal_infeasibility == b.max_primal_infeasibility);
  REQUIRE(a.num_dual_infeasibilities == b.num_dual_infeasibilities);
  REQUIRE(a.max_dual_infeasibility == b.max_dual_infeasibility);
  REQUIRE(a.num_complementarity_violations ==
          b.num_complementarity_violations);
  const HighsSolution& x = late.getSolution();
  const HighsSolution& y = early.getSolution();
  REQUIRE(x.value_valid == y.value_valid);
  REQUIRE(x.dual_valid == y.dual_valid);
  REQUIRE(x.col_value == y.col_value);
  REQUIRE(x.row_value == y.row_value);
  REQUIRE(x.col_dual == y.col_dual);
  REQUIRE(x.row_dual == y.row_dual);
  const HighsBasis& p = late.getBasis();
  const HighsBasis& q = early.getBasis();
  REQUIRE(p.valid == q.valid);
  REQUIRE(p.alien == q.alien);
  REQUIRE(p.useful == q.useful);
  REQUIRE(p.col_status == q.col_status);
  REQUIRE(p.row_status == q.row_status);
}

// Three objects get the same calls: `builtin` under the built-in simplex,
// `late` and `early` under the engine. `early` reads its solution and
// basis right after every solve (nothing stays pending); `late` is read
// only at the checks, after the next edit or set, so its parts are still
// held back when that call reaches the object.
struct Lazy {
  Highs builtin, late, early;
  BeersSimplexRequest request;
  template <typename Call>
  void all(Call call) {
    call(builtin);
    call(late);
    call(early);
  }
  void solve(const std::string& step) {
    INFO("step " << step);
    const int64_t direct = engineOf(late).counts().direct;
    const HighsStatus b = builtin.resolve(request);
    const HighsStatus l = late.resolve(request);
    const HighsStatus e = early.resolve(request);
    REQUIRE(l == e);
    // Reading everything at once: nothing of early's answer is held back
    early.getSolution();
    early.getBasis();
    REQUIRE(early.getModelStatus() == late.getModelStatus());
    // The exported vectors are the answer's own: the object's KKT check on
    // them gives the measures the answer reported (exact, the same
    // function on the same vectors)
    if (early.getSolution().value_valid) {
      HighsInfo kkt = early.getInfo();
      HighsPrimalDualErrors errors;
      getLpKktFailures(early.getOptions(), early.getLp(), early.getSolution(),
                       early.getBasis(), kkt, errors, !early.getBasis().valid);
      const HighsInfo& info = early.getInfo();
      REQUIRE(kkt.num_primal_infeasibilities == info.num_primal_infeasibilities);
      REQUIRE(kkt.max_primal_infeasibility == info.max_primal_infeasibility);
      REQUIRE(kkt.sum_primal_infeasibilities == info.sum_primal_infeasibilities);
      REQUIRE(kkt.num_dual_infeasibilities == info.num_dual_infeasibilities);
      REQUIRE(kkt.max_dual_infeasibility == info.max_dual_infeasibility);
      REQUIRE(kkt.sum_dual_infeasibilities == info.sum_dual_infeasibilities);
      REQUIRE(early.getLp().objectiveValue(early.getSolution().col_value) ==
              info.objective_function_value);
    }
    // The engine and the built-in agree on the outcome
    REQUIRE(builtin.getModelStatus() == late.getModelStatus());
    (void)b;
    if (late.getModelStatus() == HighsModelStatus::kOptimal)
      REQUIRE(relativelyEqual(builtin.getInfo().objective_function_value,
                              late.getInfo().objective_function_value, 1e-6));
    lastDirect = engineOf(late).counts().direct > direct;
  }
  void check(const std::string& step) { requireSameAnswer(late, early, step); }
  // A direct answer whose parts late still holds back (a skeleton answer
  // after a basis was replaced is followed by one more solve)
  void pending(const std::string& step) {
    solve(step);
    if (!lastDirect) solve(step + ", again");
    INFO("step " << step);
    REQUIRE(lastDirect);
  }
  bool lastDirect = false;
};

// Bounds for column j from early's answer (late's must stay pending)
void tightenFrom(const Highs& early, const HighsInt j, double& lo,
                 double& up) {
  lo = early.getLp().col_lower_[j];
  up = early.getLp().col_upper_[j];
  const double x = early.getSolution().col_value[j];
  if (std::isfinite(lo) && x > lo + 1e-6)
    up = lo + 0.5 * (x - lo);
  else if (std::isfinite(up) && x < up - 1e-6)
    lo = up - 0.5 * (up - x);
  else {
    up = std::isfinite(lo) ? lo : (std::isfinite(up) ? up : 0.0);
    lo = up;
  }
}

void runLazySequence(const std::string& model) {
  INFO("model " << model);
  Lazy t;
  select(t.builtin, "highs");
  select(t.late, "beers-lp");
  select(t.early, "beers-lp");
  t.all([&](Highs& h) {
    h.setOptionValue("presolve", "off");
    REQUIRE(h.readModel(instance(model)) != HighsStatus::kError);
  });
  t.solve("cold");
  t.check("cold");
  const HighsInt n = t.early.getLp().num_col_;
  int direct_answers = 0;
  for (int k = 1; k <= 4; ++k) {
    double lo, up;
    tightenFrom(t.early, HighsInt((37 * k) % n), lo, up);
    t.all([&](Highs& h) { h.changeColBounds(HighsInt((37 * k) % n), lo, up); });
    t.solve("bound " + std::to_string(k));
    direct_answers += t.lastDirect;
  }
  t.check("bounds");
  // A cost edit with every part pending, then a re-solve
  t.pending("before cost edit");
  t.all([&](Highs& h) { h.changeColCost(0, h.getLp().col_cost_[0] + 1.0); });
  t.check("cost edit after a pending answer");
  t.solve("cost");
  direct_answers += t.lastDirect;
  // setBasis after a pending answer: the basis set replaces the pending
  // one, the pending solution is still owed
  HighsBasis saved = t.early.getBasis();
  {
    double lo, up;
    tightenFrom(t.early, HighsInt((11 * n) / 13 % n), lo, up);
    t.all([&](Highs& h) {
      h.changeColBounds(HighsInt((11 * n) / 13 % n), lo, up);
    });
  }
  t.pending("before set basis");
  ++direct_answers;
  t.all([&](Highs& h) { REQUIRE(h.setBasis(saved) == HighsStatus::kOk); });
  t.check("set basis after a pending answer");
  t.solve("after set basis");
  // setSolution after a pending answer (merges into the solution)
  t.pending("before set solution");
  {
    HighsSolution primal;
    primal.col_value = t.early.getSolution().col_value;
    primal.value_valid = true;
    t.all([&](Highs& h) { h.setSolution(primal); });
  }
  t.check("set solution after a pending answer");
  t.solve("after set solution");
  // addRows after a pending answer
  t.pending("before add row");
  {
    const HighsInt len = n < 5 ? n : 5;
    std::vector<HighsInt> index(len);
    std::vector<double> value(len, 1.0);
    double activity = 0;
    for (HighsInt c = 0; c < len; ++c) {
      index[c] = c;
      activity += t.early.getSolution().col_value[c];
    }
    const double upper = activity - 1e-3 * std::fabs(activity) - 1e-3;
    t.all([&](Highs& h) {
      h.addRow(-kHighsInf, upper, len, index.data(), value.data());
    });
  }
  t.check("add row after a pending answer");
  t.solve("after add row");
  // deleteCols after a pending answer
  t.pending("before delete column");
  t.all([&](Highs& h) {
    const HighsInt last = h.getLp().num_col_ - 1;
    h.deleteCols(last, last);
  });
  t.check("delete column after a pending answer");
  t.solve("after delete column");
  // clearSolver after a pending answer
  t.pending("before clear solver");
  t.all([&](Highs& h) { h.clearSolver(); });
  t.check("clear solver after a pending answer");
  t.solve("after clear solver");
  // primal strategy, an iteration limit
  t.all([&](Highs& h) {
    h.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
    h.changeColCost(0, h.getLp().col_cost_[0] - 1.0);
  });
  t.solve("primal");
  t.check("primal");
  t.all([&](Highs& h) {
    h.setOptionValue("simplex_strategy", kSimplexStrategyDual);
    h.setOptionValue("simplex_iteration_limit", 3);
    h.deleteRows(h.getLp().num_row_ - 1, h.getLp().num_row_ - 1);
    h.clearSolver();
  });
  // Cold: the skeleton's iteration limit on the engine
  {
    t.late.resolve(t.request);
    t.early.resolve(t.request);
    t.early.getSolution();
    REQUIRE(t.late.getModelStatus() == HighsModelStatus::kIterationLimit);
    t.check("iteration limit");
  }
  t.all([&](Highs& h) {
    h.setOptionValue("simplex_iteration_limit", kHighsIInf);
    h.setOptionValue("presolve", "on");
    h.clearSolver();
  });
  t.solve("presolve");
  t.check("presolve");
  // The direct path was taken, and pending parts were exported on demand
  REQUIRE(direct_answers > 0);
  REQUIRE(engineOf(t.late).counts().exports > 0);
  REQUIRE(engineOf(t.late).counts().direct > 0);
  // The built-in never held a part back
  REQUIRE(dynamic_cast<const HighsSimplex&>(t.builtin.simplexSolver())
              .exportCount() == 0);
}

struct Outcome {
  HighsModelStatus status = HighsModelStatus::kNotset;
  double objective = 0;
};

Outcome solveWith(const std::string& solver, const std::string& model,
                  const std::vector<std::pair<std::string, std::string>>& opts,
                  BeersSimplex::Counts* counts) {
  Highs h;
  select(h, solver);
  for (const auto& o : opts) REQUIRE(h.setOptionValue(o.first, o.second) ==
                                     HighsStatus::kOk);
  REQUIRE(h.readModel(instance(model)) != HighsStatus::kError);
  h.run();
  Outcome out;
  out.status = h.getModelStatus();
  out.objective = h.getInfo().objective_function_value;
  if (counts) *counts = engineOf(h).counts();
  return out;
}

void requireAgreement(const std::string& model,
                      const std::vector<std::pair<std::string, std::string>>&
                          opts,
                      BeersSimplex::Counts& counts) {
  INFO("model " << model);
  const Outcome builtin = solveWith("highs", model, opts, nullptr);
  const Outcome engine = solveWith("beers-lp", model, opts, &counts);
  // An unanswered solve is the engine's allowed outcome; anything it
  // answers agrees with the built-in
  if (engine.status == HighsModelStatus::kUnknown) return;
  REQUIRE(engine.status == builtin.status);
  if (engine.status == HighsModelStatus::kOptimal)
    REQUIRE(relativelyEqual(engine.objective, builtin.objective, 1e-6));
}

}  // namespace

TEST_CASE("beers-simplex-lazy-contract", "[beers_simplex]") {
  for (const char* model : {"adlittle", "etamacro", "shell"})
    runLazySequence(model);
}

TEST_CASE("beers-simplex-agrees-with-builtin", "[beers_simplex]") {
  const std::vector<std::string> optimal = {
      "afiro",   "adlittle", "blending", "etamacro", "shell",   "stair",
      "standata", "standgub", "standmps", "israel",  "25fv47",
      "e226",    "perold"};
  const std::vector<std::string> infeasible = {"bgetam", "box1", "ex72a",
                                               "forest6", "galenet",
                                               "woodinfe"};
  int64_t kinds[5] = {};
  auto add = [&](const BeersSimplex::Counts& c) {
    for (int k = 0; k < 5; ++k) kinds[k] += c.kinds[k];
  };
  std::vector<std::string> models = optimal;
  models.insert(models.end(), infeasible.begin(), infeasible.end());
  for (const std::string& model : models) {
    std::ifstream probe(instance(model));
    if (!probe.good()) continue;
    BeersSimplex::Counts c;
    // The incumbent LP without presolve, from the slack basis
    requireAgreement(model, {{"presolve", "off"}}, c);
    add(c);
    // The presolved LP and the clean-up after postsolve
    requireAgreement(model, {{"presolve", "on"}}, c);
    add(c);
    // The interior point solve with crossover: the clean-up after
    // postsolve from the crossover basis
    requireAgreement(model,
                     {{"solver", "ipm"}, {"run_crossover", "on"},
                      {"presolve", "on"}},
                     c);
    add(c);
    // Maximisation (the engine negates at load)
    {
      Highs builtin, engine;
      select(builtin, "highs");
      select(engine, "beers-lp");
      for (Highs* h : {&builtin, &engine}) {
        h->setOptionValue("presolve", "off");
        REQUIRE(h->readModel(instance(model)) != HighsStatus::kError);
        h->changeObjectiveSense(ObjSense::kMaximize);
        HighsLp lp = h->getLp();
        // A bounded maximisation: costs negated
        for (double& cost : lp.col_cost_) cost = -cost;
        h->passModel(lp);
        h->changeObjectiveSense(ObjSense::kMaximize);
        h->run();
      }
      INFO("model " << model << " maximised");
      if (engine.getModelStatus() != HighsModelStatus::kUnknown) {
        REQUIRE(engine.getModelStatus() == builtin.getModelStatus());
        if (engine.getModelStatus() == HighsModelStatus::kOptimal)
          REQUIRE(relativelyEqual(engine.getInfo().objective_function_value,
                                  builtin.getInfo().objective_function_value,
                                  1e-6));
      }
    }
  }
  // An interior point status the object cleans up with the simplex
  // (unwelcome IPX status, greenbea): the interior point clean-up kind
  {
    BeersSimplex::Counts c;
    requireAgreement("greenbea",
                     {{"solver", "ipm"},
                      {"run_crossover", "on"},
                      {"presolve", "off"},
                      {"ipm_optimality_tolerance", "1e-12"}},
                     c);
    add(c);
  }
  // Presolve's unbounded-or-infeasible verdict: the primal settle kind
  {
    HighsModelStatus status[2];
    for (int e = 0; e < 2; ++e) {
      Highs h;
      select(h, e ? "beers-lp" : "highs");
      HighsLp lp;
      lp.num_col_ = 2;
      lp.num_row_ = 1;
      lp.col_cost_ = {-1, -1};
      lp.col_lower_ = {0, 0};
      lp.col_upper_ = {kHighsInf, kHighsInf};
      lp.row_lower_ = {-kHighsInf};
      lp.row_upper_ = {1};
      lp.a_matrix_.start_ = {0, 1, 2};
      lp.a_matrix_.index_ = {0, 0};
      lp.a_matrix_.value_ = {1, -1};
      REQUIRE(h.passModel(lp) == HighsStatus::kOk);
      h.run();
      status[e] = h.getModelStatus();
      if (e) add(engineOf(h).counts());
    }
    if (status[1] != HighsModelStatus::kUnknown)
      REQUIRE(status[1] == status[0]);
  }
  // Every kind of the skeleton reached the engine
  INFO("kinds " << kinds[0] << " " << kinds[1] << " " << kinds[2] << " "
                << kinds[3] << " " << kinds[4]);
  for (int k = 0; k < 5; ++k) REQUIRE(kinds[k] > 0);
}

TEST_CASE("beers-simplex-never-builtin", "[beers_simplex]") {
  LpRouteCounts before, after;
  lpRouteTallyRead(before);
  // Presolve on, an unhinted solve through the warm re-solve entry, and
  // the interior point clean-up, all on objects that select the engine
  for (const char* model : {"adlittle", "25fv47"}) {
    Highs h;
    select(h, "beers-lp");
    REQUIRE(h.readModel(instance(model)) != HighsStatus::kError);
    h.run();
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    h.changeColBounds(0, h.getLp().col_lower_[0], h.getLp().col_lower_[0]);
    BeersSimplexRequest request;
    h.resolve(request);
    Highs ipm;
    select(ipm, "beers-lp");
    ipm.setOptionValue("solver", "ipm");
    ipm.setOptionValue("run_crossover", "on");
    REQUIRE(ipm.readModel(instance(model)) != HighsStatus::kError);
    ipm.run();
  }
  // A MIP with sub-MIPs (dcmulti: sub-MIP depth 8 within a second): their
  // LPs and the root LP of every sub-MIP
  {
    Highs h;
    select(h, "beers-lp");
    REQUIRE(h.readModel(instance("dcmulti")) != HighsStatus::kError);
    h.run();
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  }
  lpRouteTallyRead(after);
  REQUIRE(after.builtin_simplex_solves == before.builtin_simplex_solves);
  REQUIRE(after.seam_simplex_solves > before.seam_simplex_solves);
  // The control: the same under the built-in is counted
  {
    Highs h;
    select(h, "highs");
    REQUIRE(h.readModel(instance("adlittle")) != HighsStatus::kError);
    h.run();
  }
  LpRouteCounts control;
  lpRouteTallyRead(control);
  REQUIRE(control.builtin_simplex_solves > after.builtin_simplex_solves);
}
