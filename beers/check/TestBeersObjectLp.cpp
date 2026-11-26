// BeersObjectLp: the per-solve recipe of an LP that is a solver object
// itself (the MIP's LP relaxation): the request's option set-up and its
// restore, the refusals, the status mapping (empty LP, work limit,
// interrupt, unanswered, failed call), the basis in the tree's form
// through the object's own-form methods (taken, inconsistent and alien
// bases; a basis the cleanup lane holds; a form id the solver does not
// have), the checked row add, the copy recipe, and the time the routes
// spend before they leave a request: it comes off the request's time
// limit for a request set up before the call and for a deferred set-up.
// Available under the MIT License; see LICENSE.
#include <chrono>
#include <cmath>
#include <string>
#include <thread>
#include <vector>

#include "HCheckConfig.h"
#include "Highs.h"
#include "beers/lp_iface/BeersLpRoutesTestHook.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "catch.hpp"

namespace {

std::string instance(const std::string& model) {
  return std::string(HIGHS_DIR) + "/check/instances/" + model + ".mps";
}

// A solver object holding adlittle, with `selector` as its simplex solver
// and, for beers-lp, the class of an LP with the engine's routes.
struct Fixture {
  Highs highs;
  BeersObjectLp lp;
  explicit Fixture(const std::string& selector, const std::string& model = "adlittle")
      : lp(highs) {
    // run() as the entry, one thread (as the other unit cases: the task
    // scheduler of the process is one thread wide)
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("threads", 1);
    highs.setOptionValue("bilevel_simplex_solver", selector);
    lp.setRunEntry(true);
    HighsOptions host;
    host.bilevel_simplex_solver = selector;
    lp.setUpRouted(host);
    REQUIRE(highs.readModel(instance(model)) != HighsStatus::kError);
    highs.setOptionValue("output_flag", false);
  }
};

struct OptionSnapshot {
  double time_limit, objective_bound;
  HighsInt simplex_iteration_limit, ipm_iteration_limit, simplex_strategy;
  std::string solver, presolve, run_crossover;
  explicit OptionSnapshot(const Highs& h) {
    const HighsOptions& o = h.getOptions();
    time_limit = o.time_limit;
    objective_bound = o.objective_bound;
    simplex_iteration_limit = o.simplex_iteration_limit;
    ipm_iteration_limit = o.ipm_iteration_limit;
    simplex_strategy = o.simplex_strategy;
    solver = o.solver;
    presolve = o.presolve;
    run_crossover = o.run_crossover;
  }
  bool operator==(const OptionSnapshot& b) const {
    return time_limit == b.time_limit && objective_bound == b.objective_bound &&
           simplex_iteration_limit == b.simplex_iteration_limit &&
           ipm_iteration_limit == b.ipm_iteration_limit &&
           simplex_strategy == b.simplex_strategy && solver == b.solver &&
           presolve == b.presolve && run_crossover == b.run_crossover;
  }
};

}  // namespace

TEST_CASE("BeersObjectLp-request-set-up-and-restore", "[beers_object_lp]") {
  for (const std::string selector : {"highs", "beers-lp"}) {
    INFO("selector " << selector);
    Fixture f(selector);
    const OptionSnapshot before(f.highs);
    // Every field the options carry, then the plain request: the options
    // after each solve are the ones before it.
    LpSolveRequest request;
    request.method = LpMethod::kPrimalSimplex;
    request.time_limit = 100;
    request.objective_cutoff = 1e9;
    request.iteration_limit = 100000;
    request.presolve = LpToggle::kOff;
    LpSolveResult result;
    REQUIRE(f.lp.solve(request, result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(OptionSnapshot(f.highs) == before);
    // The routed form of the same request (hints the routes take) sets
    // the options up only for a solve that reads them, and restores them.
    request.hints = kLpHintBilevelPairTree;
    REQUIRE(f.lp.solve(request, result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(OptionSnapshot(f.highs) == before);
    // The request's iteration limit is honoured (cold, one iteration).
    LpSolveRequest limited;
    limited.method = LpMethod::kDualSimplex;
    limited.start = LpStart::kCold;
    limited.iteration_limit = 1;
    f.highs.clearSolver();
    REQUIRE(f.lp.solve(limited, result) != LpReturn::kError);
    REQUIRE(result.status == LpStatus::kIterationLimit);
    REQUIRE(OptionSnapshot(f.highs) == before);
  }
}

TEST_CASE("BeersObjectLp-refusals", "[beers_object_lp]") {
  Fixture f("highs");
  LpSolveResult result;
  // A work limit for a barrier solve without crossover counts nothing.
  LpSolveRequest barrier;
  barrier.method = LpMethod::kBarrier;
  barrier.crossover = LpToggle::kOff;
  barrier.work_limit = 10;
  REQUIRE(f.lp.solve(barrier, result) == LpReturn::kError);
  REQUIRE(result.native_status == -1);
  // An interrupt flag for the first-order method, which polls none.
  std::atomic<bool> flag{false};
  LpSolveRequest pdlp;
  pdlp.method = LpMethod::kFirstOrder;
  pdlp.interrupt = &flag;
  REQUIRE(f.lp.solve(pdlp, result) == LpReturn::kError);
  REQUIRE(result.native_status == -1);
  // A cutoff when maximising.
  f.highs.changeObjectiveSense(ObjSense::kMaximize);
  LpSolveRequest cutoff;
  cutoff.objective_cutoff = 0;
  REQUIRE(f.lp.solve(cutoff, result) == LpReturn::kError);
  REQUIRE(result.native_status == -1);
}

TEST_CASE("BeersObjectLp-status-mapping", "[beers_object_lp]") {
  HighsLp lp;
  lp.num_row_ = 1;
  lp.row_lower_ = {-1};
  lp.row_upper_ = {1};
  lp.offset_ = 3;
  HighsInfo info;
  info.invalidate();
  info.simplex_iteration_count = 7;
  BeersObjectLp::ResultInputs in;
  in.lp = &lp;
  in.info = &info;
  in.primal_tolerance = 1e-7;
  LpSolveResult r;
  // An LP without columns: optimal or infeasible by its row bounds, with
  // the offset as the objective.
  in.model_status = HighsModelStatus::kModelEmpty;
  BeersObjectLp::mapResult(in, r);
  REQUIRE(r.status == LpStatus::kOptimal);
  REQUIRE(r.objective == 3);
  lp.row_lower_ = {1};
  BeersObjectLp::mapResult(in, r);
  REQUIRE(r.status == LpStatus::kInfeasible);
  // A stop by the request's work stop is the work limit, unless the
  // interrupt flag was raised too.
  in.model_status = HighsModelStatus::kInterrupt;
  in.work_stop_fired = true;
  BeersObjectLp::mapResult(in, r);
  REQUIRE(r.status == LpStatus::kWorkLimit);
  in.interrupt_fired = true;
  BeersObjectLp::mapResult(in, r);
  REQUIRE(r.status == LpStatus::kInterrupted);
  in.work_stop_fired = in.interrupt_fired = false;
  // An answer of the simplex solver's own path that its work stop ended.
  in.note.path = BeersSimplexAnswerNote::kOwn;
  in.note.work_stop = true;
  BeersObjectLp::mapResult(in, r);
  REQUIRE(r.status == LpStatus::kWorkLimit);
  REQUIRE(r.route == LpSolveRoute::kSpecialised);
  // Unanswered: no status, an error call, the trivial bound of the sense,
  // the iterations spent.
  in.note = BeersSimplexAnswerNote();
  in.note.path = BeersSimplexAnswerNote::kUnanswered;
  BeersObjectLp::mapResult(in, r);
  REQUIRE(r.status == LpStatus::kUnknown);
  REQUIRE(r.call_status == LpReturn::kError);
  REQUIRE(r.objective == -kLpInf);
  REQUIRE(r.simplex_iterations == 7);
  REQUIRE(r.route == LpSolveRoute::kUnanswered);
  // A failed call reports none of the previous solve.
  in.note = BeersSimplexAnswerNote();
  in.model_status = HighsModelStatus::kOptimal;
  in.call_status = HighsStatus::kError;
  BeersObjectLp::mapResult(in, r);
  REQUIRE(r.status == LpStatus::kError);
  REQUIRE(r.simplex_iterations == -1);

  // The same through real solves: an empty LP, a work deadline.
  for (const std::string selector : {"highs", "beers-lp"}) {
    INFO("selector " << selector);
    Fixture f(selector);
    LpSolveResult result;
    LpSolveRequest stop;
    stop.method = LpMethod::kDualSimplex;
    stop.start = LpStart::kCold;
    stop.work_deadline = f.lp.effort() + 1;
    f.highs.clearSolver();
    f.lp.solve(stop, result);
    REQUIRE(result.status == LpStatus::kWorkLimit);
    REQUIRE(f.lp.currentStatus() == LpStatus::kWorkLimit);
    Highs empty;
    empty.setOptionValue("output_flag", false);
    empty.setOptionValue("threads", 1);
    empty.setOptionValue("bilevel_simplex_solver", selector);
    BeersObjectLp elp(empty);
    HighsLp model;
    model.num_row_ = 1;
    model.row_lower_ = {1};
    model.row_upper_ = {2};
    model.a_matrix_.format_ = MatrixFormat::kColwise;
    model.a_matrix_.start_ = {0};
    REQUIRE(empty.passModel(model) != HighsStatus::kError);
    elp.setRunEntry(true);
    elp.solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kInfeasible);
    REQUIRE(elp.currentStatus() == LpStatus::kInfeasible);
  }
}

TEST_CASE("BeersObjectLp-own-basis", "[beers_object_lp]") {
  Fixture f("beers-lp");
  LpSolveRequest node;
  node.method = LpMethod::kDualSimplex;
  node.hints = kLpHintBilevelPairTree;
  LpSolveResult result;
  REQUIRE(f.lp.solve(node, result) == LpReturn::kOk);
  REQUIRE(result.route == LpSolveRoute::kSpecialised);
  // Held by the routes: read in the tree's form, with its tag.
  LpBasis held;
  REQUIRE(f.highs.getSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp, &held));
  REQUIRE(held.valid);
  REQUIRE(held.exact);
  REQUIRE(held.payload_source != BeersLpSource::kNone);
  // A form id the simplex solver does not have is never handed on.
  LpBasis other;
  REQUIRE(!f.highs.getSimplexOwnBasis(kBeersSimplexOwnBasisNone, &other));
  REQUIRE(!f.highs.getSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp + 1, &other));
  bool done = true;
  f.highs.setSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp + 1, &held, done);
  REQUIRE(!done);
  // Taken: the state that holds it takes it back, the statuses stay
  // pending with it.
  REQUIRE(f.lp.setBasis(held) == LpReturn::kOk);
  LpBasis again;
  REQUIRE(f.highs.getSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp, &again));
  REQUIRE(again.col_status == held.col_status);
  REQUIRE(again.row_status == held.row_status);
  // The plain read agrees with the own-form read.
  std::vector<LpBasisStatus> cs, rs;
  f.lp.getBasisStatuses(cs, rs);
  REQUIRE(cs == held.col_status);
  // Inconsistent (the tag is the held state's, one basic variable too
  // few): the object's consistency check refuses it, as setBasis does.
  LpBasis broken = held;
  for (size_t j = 0; j < broken.col_status.size(); ++j)
    if (broken.col_status[j] == LpBasisStatus::kBasic) {
      broken.col_status[j] = LpBasisStatus::kLower;
      break;
    }
  REQUIRE(f.lp.setBasis(broken) == LpReturn::kError);
  // Alien (not exact, no tag): installed through the object's HighsBasis,
  // repaired, valid.
  LpBasis alien = held;
  alien.exact = false;
  alien.payload_source = BeersLpSource::kNone;
  alien.payload_tags[0] = alien.payload_tags[1] = -1;
  REQUIRE(f.lp.setBasis(alien) != LpReturn::kError);
  REQUIRE(f.highs.basisValid());
  REQUIRE(f.lp.solve(node, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
}

TEST_CASE("BeersObjectLp-cleanup-lane-basis", "[beers_object_lp]") {
  Fixture f("beers-lp");
  LpSolveRequest clean;
  clean.method = LpMethod::kDualSimplex;
  clean.hints = kLpHintBilevelCleanup;
  LpSolveResult result;
  REQUIRE(f.lp.solve(clean, result) == LpReturn::kOk);
  REQUIRE(result.route == LpSolveRoute::kSpecialised);
  // The lane holds the basis: the own-form read gives the statuses the
  // export gives, without exporting.
  LpBasis own;
  REQUIRE(f.highs.getSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp, &own, false));
  REQUIRE(own.valid);
  REQUIRE(own.exact);
  const HighsBasis& exported = f.highs.getBasis();
  REQUIRE(exported.col_status.size() == own.col_status.size());
  for (size_t j = 0; j < own.col_status.size(); ++j)
    REQUIRE(static_cast<int>(exported.col_status[j]) ==
            static_cast<int>(own.col_status[j]));
  for (size_t i = 0; i < own.row_status.size(); ++i)
    REQUIRE(static_cast<int>(exported.row_status[i]) ==
            static_cast<int>(own.row_status[i]));
}

TEST_CASE("BeersObjectLp-checked-row-add", "[beers_object_lp]") {
  Fixture f("highs");
  const HighsInt rows = f.highs.getNumRow();
  const double lower = -1, upper = 1;
  const HighsInt start = 0;
  // A repeated index, an index out of range, a value too large: refused,
  // nothing added.
  const HighsInt repeated[2] = {0, 0};
  const double values[2] = {1, 2};
  REQUIRE(f.lp.addRows(1, &lower, &upper, 2, &start, repeated, values) ==
          LpReturn::kError);
  const HighsInt out_of_range = f.highs.getNumCol();
  REQUIRE(f.lp.addRows(1, &lower, &upper, 1, &start, &out_of_range, values) ==
          LpReturn::kError);
  const HighsInt col = 0;
  const double huge = kLpLargeMatrixValue;
  REQUIRE(f.lp.addRows(1, &lower, &upper, 1, &start, &col, &huge) ==
          LpReturn::kError);
  REQUIRE(f.highs.getNumRow() == rows);
  REQUIRE(f.lp.addRows(1, &lower, &upper, 1, &start, &col, values) ==
          LpReturn::kOk);
  REQUIRE(f.highs.getNumRow() == rows + 1);
}

TEST_CASE("BeersObjectLp-copy-recipe", "[beers_object_lp]") {
  for (const std::string selector : {"highs", "beers-lp"}) {
    INFO("selector " << selector);
    Fixture f(selector);
    LpSettings settings;
    settings.primal_feasibility_tolerance = 1e-8;
    REQUIRE(f.lp.configure(settings) != LpReturn::kError);
    f.lp.setBarrierSolver(kIpxString);
    LpSolveRequest node;
    node.method = LpMethod::kDualSimplex;
    node.hints = kLpHintBilevelPairTree;
    LpSolveResult result;
    REQUIRE(f.lp.solve(node, result) == LpReturn::kOk);
    LpBasis source_basis;
    f.lp.getBasis(source_basis);
    // The copy: same options, model, class and basis; it solves to the
    // same optimum from that basis without an iteration.
    Highs copy_highs;
    BeersObjectLp copy(copy_highs);
    copy.copyFrom(f.lp);
    REQUIRE(copy_highs.getOptions().primal_feasibility_tolerance == 1e-8);
    REQUIRE(copy_highs.getOptions().bilevel_simplex_solver == selector);
    REQUIRE(copy_highs.getLp().num_col_ == f.highs.getLp().num_col_);
    REQUIRE(copy_highs.getLp().a_matrix_.numNz() == f.highs.getLp().a_matrix_.numNz());
    REQUIRE(copy_highs.simplexClass() == f.highs.simplexClass());
    REQUIRE(copy.barrierSolver() == kIpxString);
    std::vector<LpBasisStatus> cs, rs;
    copy.getBasisStatuses(cs, rs);
    REQUIRE(cs == source_basis.col_status);
    REQUIRE(rs == source_basis.row_status);
    LpSolveResult copied;
    REQUIRE(copy.solve(node, copied) == LpReturn::kOk);
    REQUIRE(copied.status == LpStatus::kOptimal);
    REQUIRE(std::fabs(copied.objective - result.objective) <=
            1e-9 * std::max(1.0, std::fabs(result.objective)));
    REQUIRE(copied.simplex_iterations == 0);
  }
}

// The column-wise view of a row-wise HighsLp whose matrix leaves its own
// dimensions unset (the follower recession check builds such an LP): the
// transpose takes the LP's dimensions and keeps every entry; a column-wise
// matrix is returned as it is.
TEST_CASE("BeersObjectLp-colwise-matrix", "[beers_object_lp]") {
  // rows: x0 + 2 x2 ; 3 x1 ; 4 x0 + 5 x1 + 6 x2
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 3;
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 3, 6};
  lp.a_matrix_.index_ = {0, 2, 1, 0, 1, 2};
  lp.a_matrix_.value_ = {1, 2, 3, 4, 5, 6};
  REQUIRE(lp.a_matrix_.num_col_ == 0);
  HighsSparseMatrix scratch;
  const HighsSparseMatrix& a = BeersObjectLp::colwiseMatrix(lp, scratch);
  REQUIRE(&a == &scratch);
  REQUIRE(a.isColwise());
  REQUIRE(a.num_col_ == 3);
  REQUIRE(a.num_row_ == 3);
  REQUIRE(a.start_ == std::vector<HighsInt>({0, 2, 4, 6}));
  REQUIRE(a.index_ == std::vector<HighsInt>({0, 2, 1, 2, 0, 2}));
  REQUIRE(a.value_ == std::vector<double>({1, 4, 3, 5, 2, 6}));
  HighsLp colwise = lp;
  colwise.a_matrix_ = scratch;
  HighsSparseMatrix unused;
  REQUIRE(&BeersObjectLp::colwiseMatrix(colwise, unused) ==
          &colwise.a_matrix_);
}

// The copy recipe keeps the source's clock and timing and books the copied
// model's load on the copy's auxiliary clock (entries + one call), as a
// fresh load would; a request refused before any work is not timed.
TEST_CASE("BeersObjectLp-copy-clock", "[beers_object_lp]") {
  BeersObjectLp source;
  source.setWorkClock(BeersLpWorkClock::kAuxiliary);
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1, 1};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {10, 10};
  lp.row_lower_ = {1};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  REQUIRE(source.loadLp(lp) == LpReturn::kOk);
  const double one_load = BeersObjectLp::kAuxTicksPerLoadEntry * (2 + 1 + 2) +
                          BeersObjectLp::kAuxTicksPerLoadCall;
  REQUIRE(source.loadWork() == one_load);
  LpSolveResult result;
  REQUIRE(source.solve(LpSolveRequest(), result) == LpReturn::kOk);
  BeersObjectLp copy;
  copy.copyFrom(source);
  REQUIRE(copy.workClock() == BeersLpWorkClock::kAuxiliary);
  REQUIRE(copy.loadWork() == one_load);
  REQUIRE(copy.effort() >= one_load);
  // A work limit the copy's clock counts: the copy stops where a fresh
  // auxiliary LP with the same load would.
  BeersObjectLp ticks;
  ticks.copyFrom(source);
  ticks.setWorkClock(BeersLpWorkClock::kTicks);
  REQUIRE(ticks.effort() == 0.0);
  // Refused (cutoff when maximising): no time, no work.
  copy.highs().changeObjectiveSense(ObjSense::kMaximize);
  LpSolveRequest refused;
  refused.objective_cutoff = 1.0;
  LpSolveResult r;
  REQUIRE(copy.solve(refused, r) == LpReturn::kError);
  REQUIRE(r.native_status == -1);
  REQUIRE(r.seconds == 0.0);
}

namespace {
// The routes' wall a test injects: longer than the request's time limit
constexpr double kRoutesWall = 0.4;
constexpr double kRequestTimeLimit = 0.2;
void routesSpendWall() {
  std::this_thread::sleep_for(std::chrono::duration<double>(kRoutesWall));
}
struct RoutesHookScope {
  BeersLpRoutesTestHook previous;
  explicit RoutesHookScope(BeersLpRoutesTestHook hook)
      : previous(setBeersLpRoutesTestHook(hook)) {}
  ~RoutesHookScope() { setBeersLpRoutesTestHook(previous); }
};
// How the request's options are set up: by the caller before the call
// (a crossover choice, which only the options carry), by the object before
// the call (a request whose hints the routes do not take), or deferred to
// the solve that reads them (a request with the routes' hints, which they
// leave because it asks for presolve).
enum class SetUp { kCaller, kObject, kDeferred };
// A cold dual simplex solve of adlittle that the routes leave, so the
// object's own solve answers it from the slack basis (more than the 16
// iterations after which the engine first reads its clock).
LpSolveResult leftColdSolve(Fixture& f, SetUp set_up) {
  LpSolveRequest request;
  request.method = LpMethod::kDualSimplex;
  request.start = LpStart::kCold;
  request.presolve = LpToggle::kOff;
  request.time_limit = kRequestTimeLimit;
  if (set_up == SetUp::kCaller) request.crossover = LpToggle::kOn;
  if (set_up == SetUp::kDeferred) {
    request.hints = kLpHintBilevelPairTree;
    request.presolve = LpToggle::kOn;
  }
  f.highs.clearSolver();
  LpSolveResult result;
  f.lp.solve(request, result);
  return result;
}
}  // namespace

TEST_CASE("BeersObjectLp-routes-wall-on-time-limit", "[beers_object_lp]") {
  for (const SetUp set_up : {SetUp::kCaller, SetUp::kObject, SetUp::kDeferred}) {
    INFO("set-up " << int(set_up));
    Fixture f("beers-lp");
    // Control: without the routes' wall the solve ends optimal well within
    // the time limit
    LpSolveResult control = leftColdSolve(f, set_up);
    REQUIRE(control.route != LpSolveRoute::kSpecialised);
    REQUIRE(control.status == LpStatus::kOptimal);
    REQUIRE(control.simplex_iterations > 16);
    // The routes spend more than the time limit before they leave the
    // request: the object's solve has no time left
    RoutesHookScope hook(&routesSpendWall);
    const double run_time_before = f.highs.getRunTime();
    LpSolveResult result = leftColdSolve(f, set_up);
    REQUIRE(result.route != LpSolveRoute::kSpecialised);
    CHECK(result.status == LpStatus::kTimeLimit);
    // Set up before the call: the time limit is on the object's run clock,
    // which ran while the routes worked
    if (set_up != SetUp::kDeferred)
      CHECK(f.highs.getRunTime() - run_time_before >= kRoutesWall);
  }
}
