#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

#include <Highs.h>
#include "mip/HighsCutPool.h"
#include "mip/HighsMipHeuristicHook.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "TestUtil.hpp"

using hbs_test::check;

namespace {
// x+y=1, x*y=0, and z>=x,z>=y. True min z=1, LP min z=1/2.
// The fixed column w=2 contributes6 in the positive-cost case. In the
// signed variant t=2-z and w is cost-free: min(21-t)=20, giving a
// genuinely negative reduced floor RHS without any presolve assumption.
HighsLp fixture(bool signed_cost = false, double tiny_cost = 0., bool infinite_extreme = false) {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 3;
  lp.sense_ = ObjSense::kMinimize;
  lp.offset_ = signed_cost ? 21. : 13.;
  lp.col_cost_ = {0., 0., signed_cost ? -1. : 1., signed_cost ? 0. : 3.};
  lp.col_lower_ = {0., 0., 0., 2.};
  lp.col_upper_ = {1., 1., 2., 2.};
  lp.row_lower_ = {1., signed_cost ? -kHighsInf : 0.,
                       signed_cost ? -kHighsInf : 0.};
  lp.row_upper_ = {1., signed_cost ? 2. : kHighsInf,
                       signed_cost ? 2. : kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 2, 1, 2};
  lp.a_matrix_.value_ = {1., 1., signed_cost ? 1. : -1., 1.,
                                signed_cost ? 1. : -1., 1.};
  if (tiny_cost != 0) {
    ++lp.num_col_;
    lp.col_cost_.push_back(tiny_cost);
    lp.col_lower_.push_back(infinite_extreme && tiny_cost < 0 ? -kHighsInf : -5.);
    lp.col_upper_.push_back(infinite_extreme && tiny_cost > 0 ? kHighsInf : -2.);
  }
  return lp;
}

HighsLp objective_loss_fixture() {
  auto lp = fixture();
  lp.num_col_ = 5;
  lp.offset_ = 0;
  const double large = std::ldexp(1., 40);
  const double tiny = std::ldexp(1., -32);
  lp.col_cost_ = {0., 0., 1., -(1.-tiny), 1.};
  lp.col_lower_ = {0., 0., 0., large, large};
  lp.col_upper_ = {1., 1., 1., large+1., large+1.};
  ++lp.num_row_;
  lp.row_lower_.push_back(0.);
  lp.row_upper_.push_back(0.);
  lp.a_matrix_.index_.insert(lp.a_matrix_.index_.end(), {3, 4});
  lp.a_matrix_.value_.insert(lp.a_matrix_.value_.end(), {1., -1.});
  lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  // q=v, q in [2^40,2^40+1]: v-(1-2^-32)q=2^-32 q.
  // The original independent optimum is z=1,q=v=2^40: exactly257.
  // Presolve may drop the cancelled 2^-32 coefficient under1e-9. The
  // deferred consumer must refuse that recovery or compensate its loss;
  // it must never turn the original257 bound into an invalid z>=257.
  return lp;
}

struct Observer : HighsMipHeuristicHook {
  HighsMipSolver* solver = nullptr;
  int root_done = 0;
  bool untouched_at_hook = true;
  double before_objective = -kHighsInf;
  double reduced_offset = kHighsInf;
  HighsInt reduced_columns = -1;
  HighsInt before_rows = -1;
  HighsInt before_pool = -1;
  bool add_weaker_parallel = false;
  bool weaker_selected = false;
  bool ordinary_stronger_rejected = false;
  bool objective_loss_control = false;
  double known_reduced_objective = kHighsInf;
  void runHeuristics(HighsMipHeuristicCallPoint point,
                     const HighsCallbackOutput&, HighsCallbackInput&) override {
    if (point != HighsMipHeuristicCallPoint::kRootDone) return;
    ++root_done;
    auto& data = *solver->mipdata_;
    untouched_at_hook = untouched_at_hook && data.deferred_floor_stats_.attempts == 0 &&
        data.deferred_floor_stats_.pooled == 0 && data.deferred_floor_stats_.delivered == 0;
    before_objective = data.getLp().getObjective()+solver->model_->offset_;
    reduced_offset = solver->model_->offset_;
    reduced_columns = solver->numCol();
    before_rows = data.getLp().numRows();
    before_pool = data.getCutPool().getNumCuts();
    if (objective_loss_control) {
      const double large = std::ldexp(1., 40);
      const auto image = data.postSolveStack.getReducedPrimalSolution({1., 0., 1., large, large});
      long double value = solver->model_->offset_;
      for (HighsInt j = 0; j < solver->numCol(); ++j)
        value += (long double)solver->colCost(j)*image[j];
      known_reduced_objective = static_cast<double>(value);
    }
    if (add_weaker_parallel) {
      std::vector<HighsInt> index;
      std::vector<double> coefficients;
      for (HighsInt j = 0; j < solver->numCol(); ++j)
        if (solver->colCost(j) != 0) {
          index.push_back(j);
          coefficients.push_back(solver->colCost(j));
        }
      auto weak_index = index;
      auto weak_coefficients = coefficients;
      const HighsInt weak = data.getCutPool().addCut(
          *solver, weak_index.data(), weak_coefficients.data(), weak_index.size(),
          19.-solver->model_->offset_, HighsCutSense::kGe, false, false, false);
      if (weak >= 0) {
        HighsCutSet selected;
        weaker_selected = data.getCutPool().selectCutForLp(weak, selected);
        if (weaker_selected) data.getLp().addCuts(selected);
      }
      // This proves the control exercises the RHS-blind ordinary filter.
      // The deferred consumer must use its scoped bypass to deliver20.
      ordinary_stronger_rejected = data.getCutPool().addCut(
          *solver, index.data(), coefficients.data(), index.size(),
          20.-solver->model_->offset_, HighsCutSense::kGe, false, false, false) < 0;
    }
  }
};

struct Outcome {
  HighsModelStatus status = HighsModelStatus::kNotset;
  double objective = kHighsInf;
  HighsMipSolverData::DeferredObjectiveFloorStats stats;
  int hooks = 0;
  bool hook_untouched = true;
  double before = -kHighsInf;
  double reduced_offset = kHighsInf;
  HighsInt reduced_columns = -1;
  HighsInt rows_before = -1;
  HighsInt pool_before = -1;
  bool weaker_selected = false;
  bool ordinary_stronger_rejected = false;
  bool recovery_deadline_restored = true;
  double known_reduced_objective = kHighsInf;
};

Outcome run(bool deferred, bool presolve = true, bool signed_cost = false,
            bool stale = false, bool exercise_pool = false, double seconds = 5.,
            bool weaker_parallel = false, double tiny_cost = 0., bool infinite_extreme = false,
            bool objective_loss_control = false) {
  HighsProfiling profiling;
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  owner.setOptionValue("parallel", "off");
  owner.setOptionValue("time_limit", seconds);
  owner.setOptionValue("presolve", presolve ? "on" : "off");
  owner.setOptionValue("mip_complementarity_cuts", false);
  owner.setOptionValue("mip_complementarity_root_cuts", false);
  owner.setOptionValue("mip_complementarity_node_cuts", false);
  owner.setOptionValue("mip_bilevel_root_heuristics", false);
  owner.setOptionValue("mip_heuristic_effort", 0.);
  for (const char* option : {"mip_heuristic_run_feasibility_jump", "mip_heuristic_run_rins",
                            "mip_heuristic_run_rens", "mip_heuristic_run_root_reduced_cost",
                            "mip_heuristic_run_zi_round", "mip_heuristic_run_shifting"})
    owner.setOptionValue(option, false);
  check(owner.passModel(objective_loss_control ? objective_loss_fixture() :
                        fixture(signed_cost, tiny_cost, infinite_extreme)) != HighsStatus::kError,
        "load independent nonzero-offset complementarity control");
  check(owner.addComplementarityPair(0, 1) == HighsStatus::kOk,
        "register the genuine x*y=0 constraint");
  const long double exact_minimum = 20.L +
      (long double)tiny_cost*(tiny_cost > 0 ? -5.L : -2.L);
  const double certified_floor = objective_loss_control ? 257. : tiny_cost == 0 ? 20. :
      std::nextafter(static_cast<double>(exact_minimum), -std::numeric_limits<double>::infinity());
  if (deferred)
    check(owner.setDeferredObjectiveFloor(certified_floor) == HighsStatus::kOk,
          "register independently known full objective floor20 without a row");
  if (stale)
    check(owner.changeColCost(2, signed_cost ? -1.1 : 1.1) == HighsStatus::kOk,
          "change the original objective after registration for stale guard");
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "initialize serial scheduler");
  owner.initializeSingleThreadedProfiling(&profiling);
  HighsCallback callback(nullptr);
  Observer observer;
  observer.add_weaker_parallel = weaker_parallel;
  observer.objective_loss_control = objective_loss_control;
  callback.mip_heuristic_hook = &observer;
  HighsSolution no_solution;
  HighsMipSolver solver(callback, owner.getOptions(), owner.getLp(), no_solution);
  observer.solver = &solver;
  solver.setProfiling(&profiling);
  solver.run();
  Outcome out;
  out.status = solver.modelstatus_;
  out.objective = solver.primal_bound_;
  out.hooks = observer.root_done;
  out.hook_untouched = observer.untouched_at_hook;
  out.before = observer.before_objective;
  out.reduced_offset = observer.reduced_offset;
  out.reduced_columns = observer.reduced_columns;
  out.rows_before = observer.before_rows;
  out.pool_before = observer.before_pool;
  out.weaker_selected = observer.weaker_selected;
  out.ordinary_stronger_rejected = observer.ordinary_stronger_rejected;
  out.known_reduced_objective = observer.known_reduced_objective;
  if (solver.mipdata_) {
    out.stats = solver.mipdata_->deferred_floor_stats_;
    out.recovery_deadline_restored = solver.mipdata_->getLp().recoveryWallDeadline() == kHighsInf;
  }
  if (exercise_pool && solver.mipdata_) {
    auto& pool = solver.mipdata_->getCutPool();
    auto& domain = solver.mipdata_->getDomain();
    // A globally valid, deliberately slack cut tests selection bookkeeping
    // independently of efficacy and of the deferred objective formula.
    HighsInt column = 0;
    double value = 1.;
    const double rhs = domain.col_upper_[column]+2.;
    const HighsInt cut = pool.addCut(solver, &column, &value, 1, rhs,
                                    HighsCutSense::kLe, false, false, false);
    check(cut >= 0, "register a fresh slack global cut for lifecycle control");
    if (cut >= 0) {
      HighsCutSet selected;
      check(pool.selectCutForLp(cut, selected) && selected.numCuts() == 1 &&
            selected.cutindices[0] == cut && selected.cutpools[0] == pool.index_ &&
            selected.ARstart_ == std::vector<HighsInt>({0, 1}) &&
            selected.ARindex_ == std::vector<HighsInt>({column}) && selected.upper_[0] == rhs,
            "exact-one selection retains row, pool identity and CSR shape despite zero efficacy");
      HighsCutSet twice;
      check(!pool.selectCutForLp(cut, twice) && twice.empty(),
            "an in-use slot cannot be selected twice");
      // The test does not append this synthetic selection to an LP; release
      // its one artificial reference exactly as an LP row removal would.
      pool.lpCutRemoved(cut);
      selected.clear();
      check(pool.selectCutForLp(cut, selected), "a released slot can be selected again");
      pool.lpCutRemoved(cut);
      selected.clear();
      pool.retractCut(cut);
      check(!pool.selectCutForLp(cut, selected) && selected.empty(),
            "a retracted/deleted slot is refused without a fake LP reference");
      check(!pool.selectCutForLp(-1, selected), "negative pool indices are refused");
    }
  }
  std::cerr << "deferred-control late=" << deferred << " presolve=" << presolve
            << " signed=" << signed_cost << " stale=" << stale
            << " weak=" << weaker_parallel << " tiny=" << tiny_cost
            << " loss=" << objective_loss_control
            << " status=" << int(out.status) << " objective=" << out.objective
            << " hooks=" << out.hooks << " attempts=" << out.stats.attempts
            << " pooled=" << out.stats.pooled << " delivered=" << out.stats.delivered
            << " before=" << out.before << " rhs=" << out.stats.reduced_rhs
            << " offset=" << out.reduced_offset << " columns=" << out.reduced_columns
            << " witness=" << out.known_reduced_objective
            << " reason=" << out.stats.reason << '\n';
  return out;
}
}  // namespace

int main() {
  // Complementarity probing already proves z>=1 on this tiny fixture and
  // finishes the root before the delivery hook. Disable only that existing
  // research gate: ordinary presolve still eliminates w and substitutes q=v.
  check(setenv("HBS_PRESOLVE_COMPL_PROBING", "0", 1) == 0,
        "keep the root gap open while retaining ordinary presolve transformations");
  Highs registration;
  registration.setOptionValue("output_flag", false);
  registration.passModel(fixture());
  const auto costs = registration.getLp().col_cost_;
  const auto bounds = registration.getLp().row_lower_;
  check(registration.setDeferredObjectiveFloor(19.5) == HighsStatus::kOk &&
        registration.getLp().num_row_ == 3 && registration.getLp().col_cost_ == costs &&
        registration.getLp().row_lower_ == bounds && registration.getLp().bilevel_.empty() &&
        !registration.getLp().isMip(),
        "scalar metadata changes no row, cost, bound or pure-LP routing");
  check(registration.getLp().bilevel_.deferred_objective_floor.original_offset == 13. &&
        registration.getLp().bilevel_.deferred_objective_floor.original_cost == costs,
        "registration snapshots full objective costs and nonzero offset");
  registration.clearDeferredObjectiveFloor();
  check(!registration.getLp().bilevel_.deferred_objective_floor.enabled &&
        registration.getLp().bilevel_.deferred_objective_floor.original_cost.empty(),
        "explicit clear releases the proof snapshot");
  for (double invalid : {std::numeric_limits<double>::quiet_NaN(),
                         std::numeric_limits<double>::infinity()})
    check(registration.setDeferredObjectiveFloor(invalid) == HighsStatus::kError,
          "nonfinite scalar proofs are refused");
  registration.setOptionValue("user_objective_scale", 1);
  check(registration.setDeferredObjectiveFloor(19.5) == HighsStatus::kError,
        "unsupported user objective scale refuses registration");
  registration.setOptionValue("user_objective_scale", 0);
  registration.setOptionValue("user_bound_scale", 1);
  check(registration.setDeferredObjectiveFloor(19.5) == HighsStatus::kError,
        "unsupported user bound scale refuses registration");
  registration.setOptionValue("user_bound_scale", 0);
  registration.changeObjectiveSense(ObjSense::kMaximize);
  check(registration.setDeferredObjectiveFloor(19.5) == HighsStatus::kError,
        "maximization refuses the minimization-only contract");
  registration.changeObjectiveSense(ObjSense::kMinimize);
  registration.setDeferredObjectiveFloor(19.5);
  registration.clearModel();
  check(!registration.getLp().bilevel_.deferred_objective_floor.enabled,
        "model clear discards deferred proof metadata");

  const auto baseline = run(false);
  const auto delayed = run(true, true, false, false, true);
  check(baseline.status == HighsModelStatus::kOptimal && std::abs(baseline.objective-20.) < 1e-6 &&
        baseline.hooks == 1 && baseline.stats.attempts == 0 &&
        baseline.stats.pooled == 0 && baseline.stats.delivered == 0,
        "empty metadata preserves the independent baseline optimum with no consumer work");
  check(delayed.status == HighsModelStatus::kOptimal && std::abs(delayed.objective-20.) < 1e-6 &&
        delayed.hooks == 1 && delayed.hook_untouched && delayed.stats.attempts == 1 &&
        delayed.stats.pooled == 1 && delayed.stats.delivered == 1,
        "exactly one floor is registered and delivered after the existing root-done hook");
  check(delayed.recovery_deadline_restored,
        "feature-scoped recovery wall deadline is restored after the extra root solve");
  check(std::abs(delayed.before-19.5) < 1e-6 && std::abs(delayed.before-baseline.before) < 1e-9 &&
        delayed.rows_before == baseline.rows_before && delayed.pool_before == baseline.pool_before,
        "baseline root rows, pool count and objective survive untouched up to insertion");
  check(delayed.reduced_columns == 3 && delayed.reduced_offset == 19. &&
        baseline.reduced_columns == delayed.reduced_columns &&
        baseline.reduced_offset == delayed.reduced_offset &&
        std::abs(delayed.stats.reduced_rhs-1.) < 1e-6 &&
        std::abs(delayed.stats.objective_after-20.) < 1e-6,
        "fixed positive-cost elimination moves the offset and the floor re-solve uses current units");
  const auto no_presolve = run(true, false);
  check(no_presolve.stats.delivered == 1 && no_presolve.reduced_columns == 4 &&
        no_presolve.reduced_offset == 13. &&
        std::abs(no_presolve.stats.reduced_rhs-7.) < 1e-6 &&
        no_presolve.status == HighsModelStatus::kOptimal && std::abs(no_presolve.objective-20.) < 1e-6,
        "unpresolved delivery includes fixed-column costs instead of double-counting their offset");
  const auto signed_cost = run(true, false, true);
  check(signed_cost.stats.delivered == 1 && signed_cost.status == HighsModelStatus::kOptimal &&
        signed_cost.stats.reduced_rhs < 0 &&
        std::abs(signed_cost.objective-20.) < 1e-6 &&
        std::abs(signed_cost.stats.objective_after-20.) < 1e-6,
        "signed reduced costs and a negative floor RHS preserve the independent optimum");
  const auto parallel = run(true, true, false, false, false, 5., true);
  check(parallel.weaker_selected && parallel.ordinary_stronger_rejected &&
        parallel.stats.pooled == 1 && parallel.stats.delivered == 1 &&
        parallel.status == HighsModelStatus::kOptimal && std::abs(parallel.objective-20.) < 1e-6,
        "strong deferred floor is delivered despite an in-use parallel weaker pooled row");
  for (double tiny : {1e-10, -1e-10}) {
    const auto finite_box = run(true, false, false, false, false, 5., false, tiny);
    const double omitted_max = tiny*(tiny > 0 ? -2. : -5.);
    const long double expected_rhs = (long double)finite_box.stats.original_floor-13.-omitted_max;
    check(finite_box.stats.delivered == 1 && finite_box.status == HighsModelStatus::kOptimal &&
          std::abs((long double)finite_box.stats.reduced_rhs-expected_rhs) < 1e-12L &&
          std::abs(finite_box.objective-20.) < 1e-6,
          "tiny signed cost is compensated at its true maximum over the signed global box");
    const auto infinite_box = run(true, false, false, false, false, 5., false, tiny, true);
    check(infinite_box.stats.attempts == 1 && infinite_box.stats.pooled == 0 &&
          infinite_box.stats.delivered == 0 && infinite_box.stats.reason.find("infinite") != std::string::npos,
          "required infinite tiny-cost extreme refuses delivery despite a finite original optimum");
  }
  const auto stale = run(true, true, false, true);
  check(stale.stats.attempts == 1 && stale.stats.pooled == 0 && stale.stats.delivered == 0 &&
        stale.stats.reason.find("stale") != std::string::npos,
        "an objective change after registration is refused before pool mutation");
  const auto loss_baseline = run(false, true, false, false, false, 5., false, 0., false, true);
  const auto loss = run(true, true, false, false, false, 5., false, 0., false, true);
  check(loss_baseline.status == HighsModelStatus::kOptimal &&
        std::abs(loss_baseline.objective-257.) < 1e-6 && loss_baseline.hooks == 1 &&
        loss_baseline.stats.attempts == 0 && loss.status == HighsModelStatus::kOptimal &&
        std::abs(loss.objective-loss_baseline.objective) < 1e-6,
        "large-bound objective cancellation preserves the independently known original optimum257");
  check(loss.hooks == 1 && loss.stats.attempts == 1 && loss.hook_untouched &&
        std::abs(loss.known_reduced_objective-1.) < 1e-6 &&
        std::abs(loss.before-.5) < 1e-6 &&
        std::abs(loss.known_reduced_objective-loss_baseline.known_reduced_objective) < 1e-6,
        "the live presolved witness loses256 objective units before the consumer is attempted");
  check((loss.stats.delivered == 0 && loss.stats.pooled == 0 &&
         loss.stats.reason.find("recovery") != std::string::npos) ||
        (loss.stats.delivered == 1 && loss.stats.pooled == 1 &&
         loss.stats.original_floor-loss.stats.objective_transfer_loss <= loss.known_reduced_objective+1e-6),
        "large-bound cancelled tiny cost is refused or compensated, never an invalid z>=257 floor");
  const auto stopped = run(true, true, false, false, false, 0.);
  check(stopped.stats.pooled == 0 && stopped.stats.delivered == 0,
        "an exhausted user deadline never registers or delivers a floor");
  return hbs_test::failures ? 1 : 0;
}
