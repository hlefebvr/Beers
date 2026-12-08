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
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "util/HighsUtils.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "catch.hpp"
#include "lp_data/HighsSimplex.h"
#include "lp_data/HighsSolution.h"
#include "lp_data/HighsLpSolverObject.h"
#include "lp_data/HighsModelUtils.h"
#include "lp_data/HighsSolve.h"

namespace {

std::string instance(const std::string& model) {
  return std::string(BEERS_CHECK_LP_DIR) + "/" + model + ".mps";
}

const BeersSimplex& engineOf(const Highs& h) {
  const BeersSimplex* engine =
      dynamic_cast<const BeersSimplex*>(&h.simplexSolver());
  REQUIRE(engine != nullptr);
  return *engine;
}

// One thread: run() refuses threads = 1 on a task scheduler of another
// width (Highs::initializeMultiThreading), and the scheduler is the
// process's, so one a case before left behind is shut down first.
void select(Highs& h, const std::string& solver) {
  Highs::resetGlobalScheduler(true);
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

int unanswered = 0;

void requireAgreement(const std::string& model,
                      const std::vector<std::pair<std::string, std::string>>&
                          opts,
                      BeersSimplex::Counts& counts) {
  INFO("model " << model);
  const Outcome builtin = solveWith("highs", model, opts, nullptr);
  const Outcome engine = solveWith("beers-lp", model, opts, &counts);
  // An unanswered solve is the engine's allowed outcome only where it is
  // listed (none of these LPs): it is counted and the test fails on it
  if (engine.status == HighsModelStatus::kUnknown) {
    ++unanswered;
    return;
  }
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
  unanswered = 0;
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
      if (engine.getModelStatus() == HighsModelStatus::kUnknown) ++unanswered;
      else {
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
    if (status[1] == HighsModelStatus::kUnknown) ++unanswered;
    else
      REQUIRE(status[1] == status[0]);
  }
  // No solve of this set may stay unanswered (allowed list: empty)
  REQUIRE(unanswered == 0);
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
  // The interior point clean-up kind itself (an unwelcome IPX status)
  {
    Highs h;
    select(h, "beers-lp");
    h.setOptionValue("solver", "ipm");
    h.setOptionValue("run_crossover", "on");
    h.setOptionValue("presolve", "off");
    h.setOptionValue("ipm_optimality_tolerance", 1e-12);
    REQUIRE(h.readModel(instance("greenbea")) != HighsStatus::kError);
    h.run();
    REQUIRE(engineOf(h).counts().kinds[int(BeersSimplexSolveKind::kIpmCleanup)] > 0);
  }
  // User scaling, a helper object (the ill-conditioning LP) and a
  // selector switch during the object's life, back to the engine
  {
    Highs h;
    select(h, "beers-lp");
    h.setOptionValue("presolve", "off");
    h.setOptionValue("user_bound_scale", 1);
    REQUIRE(h.readModel(instance("adlittle")) != HighsStatus::kError);
    h.run();
    h.setOptionValue("user_bound_scale", 0);
    h.run();
    HighsIllConditioning ill;
    h.getIllConditioning(ill, true);
    h.setOptionValue("bilevel_simplex_solver", "highs");
    h.setOptionValue("bilevel_simplex_solver", "beers-lp");
    h.clearSolver();
    h.run();
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  }
  lpRouteTallyRead(after);
  REQUIRE(after.builtin_simplex_solves == before.builtin_simplex_solves);
  REQUIRE(after.seam_simplex_solves > before.seam_simplex_solves);
  // Under a host set to highs, the helper objects take the built-in: the
  // ill-conditioning LP is solved by no engine
  {
    LpRouteCounts c0, c1;
    Highs h;
    select(h, "highs");
    h.setOptionValue("presolve", "off");
    REQUIRE(h.readModel(instance("adlittle")) != HighsStatus::kError);
    h.run();
    lpRouteTallyRead(c0);
    HighsIllConditioning ill;
    h.getIllConditioning(ill, true);
    lpRouteTallyRead(c1);
    REQUIRE(c1.seam_simplex_solves == c0.seam_simplex_solves);
    REQUIRE(c1.builtin_simplex_solves > c0.builtin_simplex_solves);
  }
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

// ---------------------------------------------------------------------------
// The lazy-export contract against the built-in simplex: LazyBuiltin is the
// built-in (its own HEkk) behind the interface, which answers a direct
// path as the object's skeleton would and holds every part of that answer
// back. An object over it must give, getter by getter, exactly what an
// object over the built-in gives with every part written.

namespace {

class LazyBuiltin : public BeersSimplexSolver {
 public:
  HighsStatus solve(HighsLpSolverObject& o, BeersSimplexSolveKind kind) override {
    HighsLpSolverObject own = rebind(o);
    own.simplex_solve_kind_ = kind;
    const HighsStatus status = inner_.solve(own, kind);
    o.model_status_ = own.model_status_;
    return status;
  }
  bool mayAnswerDirectly() const override { return true; }
  HighsStatus resolve(BeersSimplexResolveState& state,
                      const BeersSimplexRequest& request) override {
    if (!state.direct_path_admissible)
      return request.entry == BeersSimplexEntry::kRun ? state.highs.run()
                                                      : state.highs.optimizeLp();
    ++direct;
    state.answered_directly = true;
    if (!state.timer.running()) state.timer.start();
    // The skeleton's duties for a useful basis: solve the incumbent LP,
    // then the KKT check on the answer
    HighsSolution solution = state.solution;
    HighsBasis basis = state.basis;
    if (state.pending_parts & kBeersSimplexPartPrimal) {
      solution.col_value = held_solution_.col_value;
      solution.row_value = held_solution_.row_value;
    }
    if (state.pending_parts & kBeersSimplexPartDual) {
      solution.col_dual = held_solution_.col_dual;
      solution.row_dual = held_solution_.row_dual;
    }
    if (state.pending_parts & kBeersSimplexPartBasis) {
      basis.col_status = held_basis_.col_status;
      basis.row_status = held_basis_.row_status;
    }
    state.info.invalidate();
    state.info.simplex_iteration_count = 0;
    state.info.ipm_iteration_count = 0;
    state.info.crossover_iteration_count = 0;
    state.info.pdlp_iteration_count = 0;
    state.info.qp_iteration_count = 0;
    HighsOptions& options = const_cast<HighsOptions&>(state.options);
    HighsLpSolverObject own(state.lp, basis, solution, state.info, ekk_, inner_,
                            state.callback, options, state.timer);
    own.setProfiling(&profiling_);
    HighsStatus status = solveLp(own, "");
    state.model_status = own.model_status_;
    lpKktCheck(state.model_status, state.info, state.lp, solution, basis,
               options, "");
    state.info.valid = true;
    state.solution.value_valid = solution.value_valid;
    state.solution.dual_valid = solution.dual_valid;
    state.basis.valid = basis.valid;
    state.basis.alien = basis.alien;
    state.basis.useful = basis.useful;
    state.basis.was_alien = basis.was_alien;
    state.basis.debug_origin_name = basis.debug_origin_name;
    held_solution_ = std::move(solution);
    held_basis_ = std::move(basis);
    state.pending_parts = kBeersSimplexPartAll;
    return status == HighsStatus::kError
               ? status
               : highsStatusFromHighsModelStatus(state.model_status);
  }
  void exportParts(uint8_t parts, HighsSolution& solution,
                   HighsBasis& basis) override {
    ++exports;
    if (parts & kBeersSimplexPartPrimal) {
      solution.col_value = held_solution_.col_value;
      solution.row_value = held_solution_.row_value;
    }
    if (parts & kBeersSimplexPartDual) {
      solution.col_dual = held_solution_.col_dual;
      solution.row_dual = held_solution_.row_dual;
    }
    if (parts & kBeersSimplexPartBasis) {
      basis.col_status = held_basis_.col_status;
      basis.row_status = held_basis_.row_status;
    }
  }
  void clear() override { inner_.clear(); }
  void invalidate() override { inner_.invalidate(); }
  void setLpName(const std::string& n) override { inner_.setLpName(n); }
  bool pivotThresholdAfterSolve(double& t) const override {
    return inner_.pivotThresholdAfterSolve(t);
  }
  void onAddCols(const HighsLp& lp, const HighsBasis& b,
                 const HighsSparseMatrix& m) override { inner_.onAddCols(lp, b, m); }
  void onAddRows(const HighsLp& lp, const HighsBasis& b,
                 const HighsSparseMatrix& m) override { inner_.onAddRows(lp, b, m); }
  void onDeleteCols(const HighsLp& lp, const HighsIndexCollection& c) override {
    inner_.onDeleteCols(lp, c);
  }
  void onDeleteRows(const HighsLp& lp, const HighsIndexCollection& c) override {
    inner_.onDeleteRows(lp, c);
  }
  void onChangeCosts(const HighsLp& lp, const HighsIndexCollection& c,
                     const HighsInt* order) override {
    inner_.onChangeCosts(lp, c, order);
  }
  // A basis held back is this implementation's to keep current across
  // bound edits (the object leaves it pending): the object's nonbasic
  // status rule on the held statuses, which the built-in then reads.
  void onChangeColBounds(const HighsLp& lp, const HighsBasis& b,
                         const HighsIndexCollection& c,
                         const HighsInt* order) override {
    if (pending_ && (*pending_ & kBeersSimplexPartBasis)) {
      boundRule(lp, c, true, held_basis_);
      inner_.onChangeColBounds(lp, held_basis_, c, order);
      return;
    }
    inner_.onChangeColBounds(lp, b, c, order);
  }
  void onChangeRowBounds(const HighsLp& lp, const HighsBasis& b,
                         const HighsIndexCollection& c,
                         const HighsInt* order) override {
    if (pending_ && (*pending_ & kBeersSimplexPartBasis)) {
      boundRule(lp, c, false, held_basis_);
      inner_.onChangeRowBounds(lp, held_basis_, c, order);
      return;
    }
    inner_.onChangeRowBounds(lp, b, c, order);
  }
  void bind(const BeersSimplexObject& object) override {
    pending_ = &object.pending_parts;
  }
  // Highs::setNonbasicStatusInterface on a basis of its own
  static void boundRule(const HighsLp& lp, const HighsIndexCollection& c,
                        bool cols, HighsBasis& basis) {
    if (!basis.valid) return;
    const std::vector<double>& lower = cols ? lp.col_lower_ : lp.row_lower_;
    const std::vector<double>& upper = cols ? lp.col_upper_ : lp.row_upper_;
    std::vector<HighsBasisStatus>& status =
        cols ? basis.col_status : basis.row_status;
    const HighsInt dim = cols ? lp.num_col_ : lp.num_row_;
    HighsInt from_k, to_k;
    limits(c, from_k, to_k);
    HighsInt set_from, set_to, ignore_from, ignore_to = -1, entry = 0;
    for (HighsInt k = from_k; k <= to_k; k++) {
      updateOutInIndex(c, set_from, set_to, ignore_from, ignore_to, entry);
      for (HighsInt i = set_from; i <= set_to; i++) {
        if (status[i] == HighsBasisStatus::kBasic) continue;
        const double lo = lower[i], up = upper[i];
        HighsBasisStatus st = status[i];
        if (lo == up) {
          if (st == HighsBasisStatus::kNonbasic) st = HighsBasisStatus::kLower;
        } else if (!highs_isInfinity(-lo)) {
          if (!highs_isInfinity(up)) {
            if (st == HighsBasisStatus::kNonbasic)
              st = std::fabs(lo) < std::fabs(up) ? HighsBasisStatus::kLower
                                                 : HighsBasisStatus::kUpper;
          } else {
            st = HighsBasisStatus::kLower;
          }
        } else if (!highs_isInfinity(up)) {
          st = HighsBasisStatus::kUpper;
        } else {
          st = HighsBasisStatus::kZero;
        }
        status[i] = st;
      }
      if (ignore_to >= dim - 1) break;
    }
  }
  void onChangeCoefficient(const HighsLp& lp, HighsInt r, HighsInt c,
                           double v) override {
    inner_.onChangeCoefficient(lp, r, c, v);
  }
  void onScaleCol(const HighsLp& lp, HighsInt c, double v) override {
    inner_.onScaleCol(lp, c, v);
  }
  void onScaleRow(const HighsLp& lp, HighsInt r, double v) override {
    inner_.onScaleRow(lp, r, v);
  }
  void onNewBasis() override { inner_.onNewBasis(); }
  void onLpRewritten() override { inner_.onLpRewritten(); }
  HighsStatus formBasisAndFactor(HighsLpSolverObject& o, bool only) override {
    HighsLpSolverObject own = rebind(o);
    return inner_.formBasisAndFactor(own, only);
  }
  bool hasInvert() const override { return inner_.hasInvert(); }
  const HighsInt* basicIndex() const override { return inner_.basicIndex(); }
  bool isNonbasic(HighsInt v) const override { return inner_.isNonbasic(v); }
  void basisSolve(const HighsLp& lp, HVector& v, bool t) override {
    inner_.basisSolve(lp, v, t);
  }
  void basisInverseRow(const HighsLp& lp, HighsInt r, double v,
                       HVector& e) override { inner_.basisInverseRow(lp, r, v, e); }
  void dualRaySparse(const HighsLp& lp, HVector& e) override {
    inner_.dualRaySparse(lp, e);
  }
  double basisCondition(const HighsLp& lp, bool e, bool r) const override {
    return inner_.basisCondition(lp, e, r);
  }
  HighsRayRecord& dualRayRecord() override { return inner_.dualRayRecord(); }
  HighsRayRecord& primalRayRecord() override { return inner_.primalRayRecord(); }
  void clearRayRecords() override { inner_.clearRayRecords(); }
  bool hasIterateToGet() const override { return inner_.hasIterateToGet(); }
  void putIterate() override { inner_.putIterate(); }
  HighsStatus getIterate(HighsLp& lp, HighsBasis& b) override {
    return inner_.getIterate(lp, b);
  }
  const double* dualEdgeWeights() const override { return inner_.dualEdgeWeights(); }
  HighsStatus ranging(HighsLpSolverObject& o, HighsRanging& r) override {
    HighsLpSolverObject own = rebind(o);
    return inner_.ranging(own, r);
  }
  double cumulativeSyntheticTick() const override {
    return inner_.cumulativeSyntheticTick();
  }
  double cumulativeBuildSyntheticTick() const override {
    return inner_.cumulativeBuildSyntheticTick();
  }
  double cumulativeScanWork() const override { return inner_.cumulativeScanWork(); }
  const HighsSimplexStats& stats() const override { return inner_.stats(); }
  void reportStats(FILE* f) const override { inner_.reportStats(f); }
  bool retainedDataOk(const HighsLp& lp) const override {
    return inner_.retainedDataOk(lp);
  }
  bool factorRowCompatible(HighsInt r) const override {
    return inner_.factorRowCompatible(r);
  }
  int64_t direct = 0, exports = 0;

 private:
  HighsLpSolverObject rebind(HighsLpSolverObject& o) {
    HighsLpSolverObject own(o.lp_, o.basis_, o.solution_, o.highs_info_, ekk_,
                            inner_, o.callback_, o.options_, o.timer_);
    own.profiling_ = o.profiling_ ? o.profiling_ : &profiling_;
    own.ipm_basis_cleanup_ = o.ipm_basis_cleanup_;
    return own;
  }
  HEkk ekk_;
  HighsSimplex inner_{ekk_};
  HighsProfiling profiling_;
  HighsSolution held_solution_;
  HighsBasis held_basis_;
  const uint8_t* pending_ = nullptr;
};

BeersSimplexSolver* makeLazyBuiltin() { return new LazyBuiltin(); }

// Selects LazyBuiltin for the objects built while it lives
struct LazyBuiltinFactory {
  BeersSimplexFactory saved = beersSimplexFactory();
  LazyBuiltinFactory() { setBeersSimplexFactory(&makeLazyBuiltin); }
  ~LazyBuiltinFactory() { setBeersSimplexFactory(saved); }
};

void runLazyAgainstBuiltin(const std::string& model) {
  INFO("model " << model);
  Highs reference;
  select(reference, "highs");
  std::unique_ptr<Highs> lazy_owner;
  {
    LazyBuiltinFactory factory;
    lazy_owner.reset(new Highs);
    select(*lazy_owner, "beers-lp");
  }
  Highs& lazy = *lazy_owner;
  LazyBuiltin& fake = const_cast<LazyBuiltin&>(
      dynamic_cast<const LazyBuiltin&>(lazy.simplexSolver()));
  auto both = [&](const std::function<void(Highs&)>& call) {
    call(reference);
    call(lazy);
  };
  BeersSimplexRequest request;
  // The reference reads everything right after each solve; the lazy one
  // only at the checks, after the next call
  auto solve = [&](const std::string& step) {
    INFO("step " << step);
    const int64_t direct = fake.direct;
    reference.resolve(request);
    reference.getSolution();
    reference.getBasis();
    lazy.resolve(request);
    return fake.direct > direct;
  };
  auto check = [&](const std::string& step) {
    requireSameAnswer(lazy, reference, step);
    REQUIRE(lazy.getInfo().max_dual_infeasibility ==
            reference.getInfo().max_dual_infeasibility);
    REQUIRE(lazy.cumulativeSyntheticTick() ==
            reference.cumulativeSyntheticTick());
  };
  both([&](Highs& h) {
    h.setOptionValue("presolve", "off");
    REQUIRE(h.readModel(instance(model)) != HighsStatus::kError);
  });
  solve("cold");
  check("cold");
  const HighsInt n = reference.getLp().num_col_;
  int direct_answers = 0;
  for (int k = 1; k <= 3; ++k) {
    double lo, up;
    tightenFrom(reference, HighsInt((37 * k) % n), lo, up);
    both([&](Highs& h) { h.changeColBounds(HighsInt((37 * k) % n), lo, up); });
    direct_answers += solve("bound " + std::to_string(k));
  }
  check("bounds");
  both([&](Highs& h) { h.changeColCost(0, h.getLp().col_cost_[0] + 1.0); });
  check("cost edit after a pending answer");
  direct_answers += solve("cost");
  const HighsBasis saved = reference.getBasis();
  direct_answers += solve("before set basis");
  both([&](Highs& h) { REQUIRE(h.setBasis(saved) == HighsStatus::kOk); });
  check("set basis after a pending answer");
  solve("after set basis");
  direct_answers += solve("before set solution");
  {
    HighsSolution primal;
    primal.col_value = reference.getSolution().col_value;
    primal.value_valid = true;
    both([&](Highs& h) { h.setSolution(primal); });
  }
  check("set solution after a pending answer");
  solve("after set solution");
  direct_answers += solve("before add row");
  {
    const HighsInt len = n < 5 ? n : 5;
    std::vector<HighsInt> index(len);
    std::vector<double> value(len, 1.0);
    double activity = 0;
    for (HighsInt c = 0; c < len; ++c) {
      index[c] = c;
      activity += reference.getSolution().col_value[c];
    }
    const double upper = activity - 1e-3 * std::fabs(activity) - 1e-3;
    both([&](Highs& h) {
      h.addRow(-kHighsInf, upper, len, index.data(), value.data());
    });
  }
  check("add row after a pending answer");
  solve("after add row");
  direct_answers += solve("before delete column");
  both([&](Highs& h) {
    const HighsInt last = h.getLp().num_col_ - 1;
    h.deleteCols(last, last);
  });
  check("delete column after a pending answer");
  solve("after delete column");
  direct_answers += solve("before run with presolve");
  // The skeleton entry exports on entry, every path of it
  both([&](Highs& h) {
    h.setOptionValue("presolve", "on");
    h.clearSolver();
  });
  check("clear solver after a pending answer");
  solve("presolve");
  check("presolve");
  REQUIRE(direct_answers > 0);
  REQUIRE(fake.exports > 0);
}

}  // namespace

TEST_CASE("beers-simplex-lazy-contract-builtin", "[beers_simplex]") {
  for (const char* model : {"adlittle", "etamacro", "shell"})
    runLazyAgainstBuiltin(model);
}

// ---------------------------------------------------------------------------
// Regressions of the engine implementation

namespace {

void requireSameOutcome(const Highs& a, const Highs& b, const std::string& what) {
  INFO(what);
  REQUIRE(a.getModelStatus() == b.getModelStatus());
  if (a.getModelStatus() == HighsModelStatus::kOptimal)
    REQUIRE(relativelyEqual(a.getInfo().objective_function_value,
                            b.getInfo().objective_function_value, 1e-6));
}

}  // namespace

// In-place rewrites of the LP (user scaling and unscaling) reach the
// engine's copy: the scaled LP is solved, not the stale unscaled one
TEST_CASE("beers-simplex-user-scaling", "[beers_simplex]") {
  for (const char* model : {"adlittle", "flugpl"}) {
    INFO("model " << model);
    Highs builtin, engine;
    select(builtin, "highs");
    select(engine, "beers-lp");
    for (Highs* h : {&builtin, &engine}) {
      h->setOptionValue("presolve", "off");
      h->setOptionValue("solve_relaxation", true);
      REQUIRE(h->readModel(instance(model)) != HighsStatus::kError);
    }
    const std::vector<std::pair<HighsInt, HighsInt>> scales = {
        {0, 0}, {1, 0}, {1, -2}, {0, 3}, {0, 0}};
    for (const auto& sc : scales) {
      for (Highs* h : {&builtin, &engine}) {
        h->setOptionValue("user_bound_scale", sc.first);
        h->setOptionValue("user_objective_scale", sc.second);
        h->run();
      }
      requireSameOutcome(engine, builtin,
                         "bound scale " + std::to_string(sc.first) +
                             ", objective scale " + std::to_string(sc.second));
    }
  }
}

// A row of B^-1 is never the dual ray: getBasisInverseRowSparse(0) and the
// dense row agree after an infeasible answer
TEST_CASE("beers-simplex-ray-is-no-basis-row", "[beers_simplex]") {
  for (const char* model : {"galenet", "box1", "forest6"}) {
    INFO("model " << model);
    Highs h;
    select(h, "beers-lp");
    h.setOptionValue("presolve", "off");
    REQUIRE(h.readModel(instance(model)) != HighsStatus::kError);
    h.run();
    REQUIRE(h.getModelStatus() == HighsModelStatus::kInfeasible);
    bool has_ray = false;
    std::vector<double> ray(h.getLp().num_row_);
    h.getDualRay(has_ray, ray.data());
    REQUIRE(has_ray);
    const HighsInt m = h.getLp().num_row_;
    for (HighsInt row : {HighsInt(0), HighsInt(m / 2)}) {
      HVector sparse;
      sparse.setup(m);
      REQUIRE(h.getBasisInverseRowSparse(row, sparse) == HighsStatus::kOk);
      std::vector<double> dense(m);
      REQUIRE(h.getBasisInverseRow(row, dense.data()) == HighsStatus::kOk);
      for (HighsInt i = 0; i < m; ++i)
        REQUIRE(std::fabs(sparse.array[i] - dense[i]) <=
                1e-9 * (1 + std::fabs(dense[i])));
    }
  }
}

// A feasible, badly scaled LP (issue #223; entries from 1 to 1e13, every
// feasible point has x1 >= 1e6) is answered Optimal by the engine, with
// presolve off and on; the engine's own test has the mechanism
// (TestBeersLpDualSimplex, testScaledNearDependentFeasible)
TEST_CASE("beers-simplex-scaled-near-dependent-feasible", "[beers_simplex]") {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 5;
  lp.col_cost_ = {0, 0, 0, 0};
  lp.col_lower_ = {0, 0, 0, -kHighsInf};
  lp.col_upper_ = {kHighsInf, kHighsInf, kHighsInf, kHighsInf};
  lp.row_lower_ = {-kHighsInf, -kHighsInf, -kHighsInf, -kHighsInf,
                   -kHighsInf};
  lp.row_upper_ = {0, 0, 0, 0, -1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 4, 8, 11, 14};
  lp.a_matrix_.index_ = {0, 2, 3, 4, 0, 2, 3, 4, 0, 1, 4, 1, 2, 4};
  lp.a_matrix_.value_ = {2, -1, 3e6, -1, -1e13, 1, -3000001,
                         1, 1, 1, -2, 1e7, -1e7, 1};
  for (const char* presolve : {"off", "on"}) {
    INFO("presolve " << presolve);
    Highs h;
    select(h, "beers-lp");
    h.setOptionValue("solver", "simplex");
    h.setOptionValue("presolve", presolve);
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    h.run();
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(h.getInfo().num_primal_infeasibilities == 0);
    REQUIRE(h.getSolution().col_value[1] >= 1e5);
  }
}

// A ray describes the answer it came with: after an infeasible answer, a
// reload (tolerance change) and an optimal answer there is no ray
TEST_CASE("beers-simplex-no-stale-ray", "[beers_simplex]") {
  Highs h;
  select(h, "beers-lp");
  h.setOptionValue("presolve", "off");
  HighsLp lp;
  lp.num_col_ = 1;
  lp.num_row_ = 1;
  lp.col_cost_ = {1};
  lp.col_lower_ = {0};
  lp.col_upper_ = {1};
  lp.row_lower_ = {1 + 1e-6};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.start_ = {0, 1};
  lp.a_matrix_.index_ = {0};
  lp.a_matrix_.value_ = {1};
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kInfeasible);
  bool has_ray = false;
  h.getDualRay(has_ray);
  REQUIRE(has_ray);
  h.setOptionValue("primal_feasibility_tolerance", 1e-5);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  h.getDualRay(has_ray);
  REQUIRE(!has_ray);
}

// Without a registered engine, beers-lp fails loudly; an object built
// before the registration takes the engine at its next solve
TEST_CASE("beers-simplex-unregistered-engine", "[beers_simplex]") {
  const BeersSimplexFactory saved = beersSimplexFactory();
  setBeersSimplexFactory(nullptr);
  Highs h;
  select(h, "beers-lp");
  REQUIRE(h.readModel(instance("adlittle")) != HighsStatus::kError);
  const HighsStatus status = h.run();
  setBeersSimplexFactory(saved);
  REQUIRE(status == HighsStatus::kError);
  REQUIRE(h.getModelStatus() != HighsModelStatus::kOptimal);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(dynamic_cast<const BeersSimplex*>(&h.simplexSolver()) != nullptr);
}

// A user callback that changes the selector during a solve: the running
// simplex solver stays until the solve ends, the next solve switches
TEST_CASE("beers-simplex-switch-from-callback", "[beers_simplex]") {
  Highs h;
  select(h, "beers-lp");
  h.setOptionValue("presolve", "off");
  REQUIRE(h.readModel(instance("etamacro")) != HighsStatus::kError);
  h.setCallback(
      [](int callback_type, const std::string&, const HighsCallbackOutput*,
         HighsCallbackInput*, void* user_data) {
        if (callback_type == kCallbackSimplexInterrupt)
          static_cast<Highs*>(user_data)->setOptionValue(
              "bilevel_simplex_solver", "highs");
      },
      &h);
  h.startCallback(kCallbackSimplexInterrupt);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  h.stopCallback(kCallbackSimplexInterrupt);
  h.clearSolver();
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(dynamic_cast<const HighsSimplex*>(&h.simplexSolver()) != nullptr);
}

// The factor of a presolved LP is never the incumbent LP's
TEST_CASE("beers-simplex-no-foreign-factor", "[beers_simplex]") {
  Highs reader;
  reader.setOptionValue("output_flag", false);
  REQUIRE(reader.readModel(instance("adlittle")) != HighsStatus::kError);
  HighsLp lp = reader.getLp();
  HighsBasis basis;
  HighsSolution solution;
  HighsInfo info;
  HEkk ekk;
  BeersSimplex engine;
  HighsCallback callback(nullptr);
  HighsOptions options;
  options.output_flag = false;
  HighsTimer timer;
  HighsLpSolverObject o(lp, basis, solution, info, ekk, engine, callback,
                        options, timer);
  REQUIRE(engine.solve(o, BeersSimplexSolveKind::kReduced) == HighsStatus::kOk);
  REQUIRE(o.model_status_ == HighsModelStatus::kOptimal);
  REQUIRE(!engine.hasInvert());
  REQUIRE(engine.basicIndex() == nullptr);
}

// A basis install for the object is booked on the build clock
TEST_CASE("beers-simplex-install-booked", "[beers_simplex]") {
  Highs h;
  select(h, "beers-lp");
  h.setOptionValue("presolve", "off");
  REQUIRE(h.readModel(instance("adlittle")) != HighsStatus::kError);
  h.run();
  const double build0 = h.cumulativeBuildSyntheticTick();
  HighsBasis alien = h.getBasis();
  alien.alien = true;
  alien.valid = false;
  for (auto& s : alien.col_status) s = HighsBasisStatus::kLower;
  for (auto& s : alien.row_status) s = HighsBasisStatus::kBasic;
  REQUIRE(h.setBasis(alien) == HighsStatus::kOk);
  REQUIRE(h.cumulativeBuildSyntheticTick() > build0);
}

// Added rows are appended to the engine's copy: no reload, and the answer
// agrees with the built-in
TEST_CASE("beers-simplex-add-rows-in-place", "[beers_simplex]") {
  Highs builtin, engine;
  select(builtin, "highs");
  select(engine, "beers-lp");
  for (Highs* h : {&builtin, &engine}) {
    h->setOptionValue("presolve", "off");
    REQUIRE(h->readModel(instance("etamacro")) != HighsStatus::kError);
    h->run();
  }
  const int64_t loads = engineOf(engine).counts().loads;
  const HighsInt n = engine.getLp().num_col_;
  for (int k = 0; k < 3; ++k) {
    std::vector<HighsInt> index = {HighsInt(k), HighsInt(k + 5), HighsInt(k + 9)};
    std::vector<double> value = {1.0, 1.0, 1.0};
    double activity = 0;
    for (HighsInt c : index) activity += builtin.getSolution().col_value[c];
    for (Highs* h : {&builtin, &engine}) {
      h->addRow(-kHighsInf, activity - 0.1 * std::fabs(activity) - 0.1, 3,
                index.data(), value.data());
      BeersSimplexRequest request;
      h->resolve(request);
    }
    requireSameOutcome(engine, builtin, "row " + std::to_string(k));
  }
  (void)n;
  REQUIRE(engineOf(engine).counts().loads == loads);
}

// Duals, rays and their signs under maximisation agree with the built-in
TEST_CASE("beers-simplex-maximisation-signs", "[beers_simplex]") {
  for (const char* model : {"afiro", "adlittle", "box1", "ex72a", "forest6"}) {
    INFO("model " << model);
    Highs builtin, engine;
    select(builtin, "highs");
    select(engine, "beers-lp");
    for (Highs* h : {&builtin, &engine}) {
      h->setOptionValue("presolve", "off");
      REQUIRE(h->readModel(instance(model)) != HighsStatus::kError);
      HighsLp lp = h->getLp();
      for (double& c : lp.col_cost_) c = -c;
      lp.sense_ = ObjSense::kMaximize;
      REQUIRE(h->passModel(lp) == HighsStatus::kOk);
      h->run();
    }
    requireSameOutcome(engine, builtin, "maximised");
    if (engine.getModelStatus() == HighsModelStatus::kOptimal) {
      // The duals satisfy the object's sign convention for a maximisation
      REQUIRE(engine.getInfo().num_dual_infeasibilities == 0);
      REQUIRE(builtin.getInfo().num_dual_infeasibilities == 0);
      // and give the same dual objective: sum of row duals times the
      // active row bound plus reduced costs times the active column bound
      const HighsLp& lp = engine.getLp();
      auto dual_objective = [&](const Highs& h) {
        const HighsSolution& s = h.getSolution();
        double d = lp.offset_;
        for (HighsInt i = 0; i < lp.num_row_; ++i)
          d += s.row_dual[i] * s.row_value[i];
        for (HighsInt j = 0; j < lp.num_col_; ++j)
          d += s.col_dual[j] * s.col_value[j];
        return d;
      };
      REQUIRE(relativelyEqual(dual_objective(engine), dual_objective(builtin),
                              1e-6));
    }
    if (engine.getModelStatus() == HighsModelStatus::kInfeasible) {
      bool has_b = false, has_e = false;
      const HighsInt m = engine.getLp().num_row_;
      std::vector<double> rb(m), re(m);
      builtin.getDualRay(has_b, rb.data());
      engine.getDualRay(has_e, re.data());
      REQUIRE(has_e);
      if (has_b) {
        // Same direction (a Farkas ray of these LPs is unique up to scale
        // on the rows both use): the sign convention is the built-in's
        double nb = 0, ne = 0, dot = 0;
        for (HighsInt i = 0; i < m; ++i) {
          nb += rb[i] * rb[i];
          ne += re[i] * re[i];
          dot += rb[i] * re[i];
        }
        REQUIRE(dot > 0);
        INFO("cosine " << dot / std::sqrt(nb * ne));
      }
    }
  }
}
