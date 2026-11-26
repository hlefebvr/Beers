/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/BeersObjectLp.cpp
 * @brief The per-solve recipe of an LP that is a solver object itself.
 */
#include "beers/lp_iface/BeersObjectLp.h"

#include <algorithm>
#include <cassert>
#include <cmath>

#include "beers/core/feature_controls.h"
#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/lp_iface/LpRequestDump.h"
#include "beers/mip/HighsAuxiliarySolve.h"
#include "simplex/SimplexConst.h"

namespace {
const std::string& toggleString(const LpToggle toggle) {
  return toggle == LpToggle::kOn ? kHighsOnString : kHighsOffString;
}
HighsInt countToHighs(const LpCount count) {
  return count >= static_cast<LpCount>(kHighsIInf) ? kHighsIInf
                                                   : static_cast<HighsInt>(count);
}
LpSolutionStatus solutionStatusOf(const HighsInt status) {
  if (status == kSolutionStatusFeasible) return LpSolutionStatus::kFeasible;
  if (status == kSolutionStatusInfeasible) return LpSolutionStatus::kInfeasible;
  return LpSolutionStatus::kNone;
}
// Whether a solve with this method and these options runs the simplex,
// which goes through the object's per-solve entry (Highs::resolve);
// interior point, first order, centring and iCrash solves keep the
// skeleton's entries.  iCrash overrides any method.
bool solvesBySimplex(const LpMethod method, const HighsOptions& options) {
  if (options.run_centring || options.icrash) return false;
  if (method == LpMethod::kDualSimplex || method == LpMethod::kPrimalSimplex)
    return true;
  if (method != LpMethod::kDefault) return false;
  return options.solver == kSimplexString ||
         options.solver == kHighsChooseString;
}
void prepareDense(const HighsInt dim, LpSparseVector& v) {
  if (v.dim != dim || static_cast<HighsInt>(v.array.size()) != dim)
    v.setup(dim);
  else
    v.clear();
}
// An HVector's listed nonzeros, in their order.
void copySparse(const HVector& from, const HighsInt dim, const double sign,
                LpSparseVector& to) {
  prepareDense(dim, to);
  for (HighsInt k = 0; k < from.count; k++) {
    const HighsInt i = from.index[k];
    to.index[k] = i;
    to.array[i] = sign * from.array[i];
  }
  to.count = from.count;
}
// A start tag with the caller's holder slot (moved in and back by the
// simplex solver, never copied).
BeersSimplexStartTag startTag(const LpStartTag& tag) {
  BeersSimplexStartTag out;
  out.kind = int32_t(tag.backend);
  out.tags[0] = tag.tags[0];
  out.tags[1] = tag.tags[1];
  out.holder = const_cast<std::shared_ptr<void>*>(&tag.holder);
  return out;
}
BeersSimplexStartTag payloadTag(const LpBasis& basis) {
  BeersSimplexStartTag tag;
  if (basis.payload_backend != LpBackendKind::kNone) {
    tag.kind = int32_t(basis.payload_backend);
    tag.tags[0] = basis.payload_tags[0];
    tag.tags[1] = basis.payload_tags[1];
  }
  return tag;
}
void toHighsBasis(const LpBasis& from, HighsBasis& to) {
  to.valid = from.valid;
  to.alien = !from.exact;
  // was_alien only feeds a debug assertion in HEkk::setBasis; an exact
  // basis from getBasis() after a solve has was_alien = false.
  to.was_alien = !from.exact;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = static_cast<HighsBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = static_cast<HighsBasisStatus>(from.row_status[i]);
}
void fromHighsBasis(const HighsBasis& from, LpBasis& to) {
  to.valid = from.valid;
  to.exact = !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = static_cast<LpBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = static_cast<LpBasisStatus>(from.row_status[i]);
  to.payload_backend = LpBackendKind::kNone;
  to.payload_values.clear();
  to.payload_tags[0] = to.payload_tags[1] = -1;
}
}  // namespace

BeersObjectLp::BeersObjectLp(Highs& lp) : lp_(lp) {
  // HVector's default constructor leaves `size` uninitialised, and the
  // queries compare it with num_row before calling setup().
  hvector_scratch_.setup(0);
}

LpReturn BeersObjectLp::lpReturn(const HighsStatus status) {
  if (status == HighsStatus::kOk) return LpReturn::kOk;
  if (status == HighsStatus::kWarning) return LpReturn::kWarning;
  return LpReturn::kError;
}

// ---- Set-up --------------------------------------------------------------------

void BeersObjectLp::setUpRouted(const HighsOptions& host) {
  lp_.setOptionValue("output_flag", false);
  if (lp_.getOptions().infinite_bound != kLpInfiniteBound)
    lp_.setOptionValue("infinite_bound", kLpInfiniteBound);
  if (beers::core::beers_lp_selected(host)) {
    BeersSimplexClass cls;
    cls.lanes = kBeersSimplexLaneStates | kBeersSimplexLaneCleanup;
    lp_.setSimplexClass(cls);
    if (!host.bilevel_node_lp_cleanup_lane) {
      cls.lanes &= ~uint32_t(kBeersSimplexLaneCleanup);
      lp_.setSimplexClass(cls);
    }
  }
  // Under "highs" no object of the run builds the engine, under "beers-lp"
  // none the built-in.
  if (lp_.getOptions().bilevel_simplex_solver != host.bilevel_simplex_solver)
    setOption("bilevel_simplex_solver", host.bilevel_simplex_solver);
}

void BeersObjectLp::copyFrom(BeersObjectLp& source) {
  Highs& from = source.lp_;
  lp_.setOptionValue("output_flag", false);
  if (lp_.getOptions().infinite_bound != kLpInfiniteBound)
    lp_.setOptionValue("infinite_bound", kLpInfiniteBound);
  lp_.setOptionValue("output_flag", false);
  lp_.passOptions(from.getOptions());
  lp_.passModel(from.getLp());
  // The LP's class and the simplex solver's immutable LP data; the copy's
  // basis is the source's current basis, with its tag while it is the
  // source's retained state (the copy then knows it as handed over)
  lp_.shareSimplexDataFrom(from);
  LpBasis cloned;
  source.getBasis(cloned);
  BeersSimplexStartTag tag;
  bool held = false;
  from.getBasisTag(tag, held);
  toHighsBasis(cloned, basis_scratch_);
  lp_.setBasis(basis_scratch_, held ? tag : BeersSimplexStartTag());
  settings_ = source.settings_;
  barrier_solver_ = source.barrier_solver_;
  run_entry_ = source.run_entry_;
}

void BeersObjectLp::setOption(const std::string& name, const bool value) {
  lp_.dropSimplexRetainedStates();
  lp_.setOptionValue(name, value);
}
void BeersObjectLp::setOption(const std::string& name, const HighsInt value) {
  lp_.dropSimplexRetainedStates();
  lp_.setOptionValue(name, value);
}
void BeersObjectLp::setOption(const std::string& name, const double value) {
  lp_.dropSimplexRetainedStates();
  lp_.setOptionValue(name, value);
}
void BeersObjectLp::setOption(const std::string& name,
                              const std::string& value) {
  lp_.dropSimplexRetainedStates();
  lp_.setOptionValue(name, value);
}

LpReturn BeersObjectLp::configure(const LpSettings& settings) {
  settings_ = settings;
  HighsStatus status = HighsStatus::kOk;
  if (settings.primal_feasibility_tolerance >= 0)
    status = worseStatus(
        status, lp_.setOptionValue("primal_feasibility_tolerance",
                                   settings.primal_feasibility_tolerance));
  if (settings.dual_feasibility_tolerance >= 0)
    status = worseStatus(
        status, lp_.setOptionValue("dual_feasibility_tolerance",
                                   settings.dual_feasibility_tolerance));
  if (settings.random_seed >= 0)
    status = worseStatus(status, lp_.setOptionValue(
                                     "random_seed", HighsInt{settings.random_seed}));
  if (settings.output != LpToggle::kDefault)
    status = worseStatus(status, lp_.setOptionValue(
                                     "output_flag", settings.output == LpToggle::kOn));
  if (settings.presolve != LpToggle::kDefault)
    status = worseStatus(
        status, lp_.setOptionValue("presolve", toggleString(settings.presolve)));
  if (settings.parallel != LpToggle::kDefault)
    status = worseStatus(
        status, lp_.setOptionValue("parallel", toggleString(settings.parallel)));
  if (settings.iteration_limit >= 0)
    status = worseStatus(status,
                         lp_.setOptionValue("simplex_iteration_limit",
                                            countToHighs(settings.iteration_limit)));
  switch (settings.method) {
    case LpMethod::kDefault:
      break;
    case LpMethod::kDualSimplex:
    case LpMethod::kPrimalSimplex:
      status = worseStatus(status, lp_.setOptionValue("solver", kSimplexString));
      status = worseStatus(
          status, lp_.setOptionValue("simplex_strategy",
                                     HighsInt{settings.method == LpMethod::kDualSimplex
                                                  ? kSimplexStrategyDual
                                                  : kSimplexStrategyPrimal}));
      break;
    case LpMethod::kBarrier:
      status = worseStatus(status, lp_.setOptionValue("solver", barrier_solver_));
      break;
    case LpMethod::kFirstOrder:
      status = worseStatus(status, lp_.setOptionValue("solver", kPdlpString));
      break;
  }
  return lpReturn(status);
}

// ---- Methods the request may name -------------------------------------------------

LpMethod BeersObjectLp::effectiveMethod(const LpMethod method) const {
  return HighsLpBackend::effectiveMethodOf(lp_.getOptions(), method);
}

bool BeersObjectLp::honoursWorkLimit(const LpMethod method,
                                     const LpToggle crossover) const {
  const HighsOptions& options = lp_.getOptions();
  if (options.run_centring) return false;
  const LpMethod m = effectiveMethod(method);
  if (m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex) return true;
  if (m != LpMethod::kBarrier) return false;
  // Barrier counts only the simplex clean-up after crossover.
  if (crossover == LpToggle::kOn) return true;
  if (crossover == LpToggle::kOff) return false;
  return options.run_crossover != kHighsOffString;
}

bool BeersObjectLp::honoursInterrupt(const LpMethod method) const {
  const LpMethod m = effectiveMethod(method);
  return m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex ||
         m == LpMethod::kBarrier;
}

// ---- One solve ---------------------------------------------------------------------

LpReturn BeersObjectLp::applyRequest(const LpSolveRequest& request,
                                     SavedOptions& saved) {
  const HighsOptions& options = lp_.getOptions();
  HighsStatus status = HighsStatus::kOk;
  saved = SavedOptions();
  if (request.time_limit < kLpInf) {
    saved.time_limit = options.time_limit;
    saved.time_limit_set = true;
    // Never negative: IPX and HiPO read a negative limit as "none".
    status = worseStatus(
        status, lp_.setOptionValue(
                    "time_limit", std::max(lp_.getRunTime() + request.time_limit, 0.0)));
  }
  if (request.objective_cutoff < kLpInf) {
    saved.objective_bound = options.objective_bound;
    saved.objective_bound_set = true;
    status = worseStatus(status, lp_.setOptionValue("objective_bound",
                                                    request.objective_cutoff));
  }
  if (request.iteration_limit < kLpCountInf) {
    saved.simplex_iteration_limit = options.simplex_iteration_limit;
    saved.simplex_iteration_limit_set = true;
    status = worseStatus(status,
                         lp_.setOptionValue("simplex_iteration_limit",
                                            countToHighs(request.iteration_limit)));
  }
  if (request.ipm_iteration_limit < kLpCountInf) {
    saved.ipm_iteration_limit = options.ipm_iteration_limit;
    saved.ipm_iteration_limit_set = true;
    status = worseStatus(status,
                         lp_.setOptionValue("ipm_iteration_limit",
                                            countToHighs(request.ipm_iteration_limit)));
  }
  if (request.presolve != LpToggle::kDefault) {
    saved.presolve = options.presolve;
    saved.presolve_set = true;
    status = worseStatus(
        status, lp_.setOptionValue("presolve", toggleString(request.presolve)));
  }
  if (request.crossover != LpToggle::kDefault) {
    saved.run_crossover = options.run_crossover;
    saved.run_crossover_set = true;
    status = worseStatus(status, lp_.setOptionValue(
                                     "run_crossover", toggleString(request.crossover)));
  }
  if (request.crossover_cleanup == LpToggle::kOff && lp_.ipmBasisCleanup()) {
    saved.ipm_basis_cleanup_set = true;
    lp_.setIpmBasisCleanup(false);
  }
  if (request.method != LpMethod::kDefault) {
    saved.solver = options.solver;
    saved.solver_set = true;
    switch (request.method) {
      case LpMethod::kDefault:
        break;
      case LpMethod::kDualSimplex:
      case LpMethod::kPrimalSimplex: {
        status = worseStatus(status, lp_.setOptionValue("solver", kSimplexString));
        const HighsInt strategy = request.method == LpMethod::kDualSimplex
                                      ? kSimplexStrategyDual
                                      : kSimplexStrategyPrimal;
        // Only an actual change is written (and restored): setOptionValue
        // is a linear option-name scan, and a node LP passes its method on
        // every re-solve.
        if (options.simplex_strategy != strategy) {
          saved.simplex_strategy = options.simplex_strategy;
          saved.simplex_strategy_set = true;
          status = worseStatus(status,
                               lp_.setOptionValue("simplex_strategy", strategy));
        }
        break;
      }
      case LpMethod::kBarrier:
        status = worseStatus(status, lp_.setOptionValue("solver", barrier_solver_));
        break;
      case LpMethod::kFirstOrder:
        status = worseStatus(status, lp_.setOptionValue("solver", kPdlpString));
        break;
    }
  }
  return lpReturn(status);
}

void BeersObjectLp::restoreRequest(const SavedOptions& saved) {
  if (saved.time_limit_set) lp_.setOptionValue("time_limit", saved.time_limit);
  if (saved.objective_bound_set)
    lp_.setOptionValue("objective_bound", saved.objective_bound);
  if (saved.simplex_iteration_limit_set)
    lp_.setOptionValue("simplex_iteration_limit", saved.simplex_iteration_limit);
  if (saved.ipm_iteration_limit_set)
    lp_.setOptionValue("ipm_iteration_limit", saved.ipm_iteration_limit);
  if (saved.presolve_set) lp_.setOptionValue("presolve", saved.presolve);
  if (saved.run_crossover_set)
    lp_.setOptionValue("run_crossover", saved.run_crossover);
  if (saved.ipm_basis_cleanup_set) lp_.setIpmBasisCleanup(true);
  if (saved.simplex_strategy_set)
    lp_.setOptionValue("simplex_strategy", saved.simplex_strategy);
  if (saved.solver_set) lp_.setOptionValue("solver", saved.solver);
}

LpReturn BeersObjectLp::applyThreadPolicy() {
  const HighsOptions& options = lp_.getOptions();
  HighsStatus status = HighsStatus::kOk;
  // Applied at solve time, not restored; only an actual change is written.
  if (settings_.threads == LpThreads::kSerial) {
    const HighsInt threads = auxiliarySolveThreads();
    if (options.threads != threads)
      status = worseStatus(status, lp_.setOptionValue("threads", threads));
    if (options.parallel != kHighsOffString)
      status = worseStatus(status, lp_.setOptionValue("parallel", kHighsOffString));
  } else if (settings_.threads == LpThreads::kFixed) {
    if (options.threads != HighsInt{settings_.num_threads})
      status = worseStatus(status, lp_.setOptionValue(
                                       "threads", HighsInt{settings_.num_threads}));
  }
  return lpReturn(status);
}

void BeersObjectLp::armCallback(const LpSolveRequest& request,
                                const double work_stop) {
  stop_work_ = work_stop;
  stop_flag_ = request.interrupt;
  stop_work_fired_ = false;
  stop_flag_fired_ = false;
  if (!(work_stop < kLpInf) && stop_flag_ == nullptr) {
    disarmCallback();
    return;
  }
  if (!callback_installed_) {
    BeersObjectLp* self = this;
    lp_.setCallback(
        [self](int callback_type, const std::string&, const HighsCallbackOutput*,
               HighsCallbackInput* data_in, void*) {
          const bool fired = callback_type == kCallbackSimplexInterrupt &&
                             self->lp_.cumulativeSyntheticTick() > self->stop_work_;
          const bool flag = self->stop_flag_ != nullptr &&
                            self->stop_flag_->load(std::memory_order_relaxed);
          if (flag) {
            self->stop_flag_fired_ = true;
          } else if (fired && !self->stop_flag_fired_) {
            self->stop_work_fired_ = true;
          }
          data_in->user_interrupt = fired || flag;
        },
        nullptr);
    callback_installed_ = true;
  }
  lp_.startCallback(kCallbackSimplexInterrupt);
  // The interrupt point of the interior point serves the flag; the work
  // stop is simplex-only (the interior point counts no ticks).
  if (stop_flag_ != nullptr)
    lp_.startCallback(kCallbackIpmInterrupt);
  else
    lp_.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = true;
}

void BeersObjectLp::disarmCallback() {
  if (!callback_started_) return;
  lp_.stopCallback(kCallbackSimplexInterrupt);
  lp_.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = false;
}

bool BeersObjectLp::setUpOf(void* data, const bool begin) {
  BeersObjectLp& self = *static_cast<BeersObjectLp*>(data);
  SolveSetUp& set_up = self.set_up_;
  if (set_up.request == nullptr || set_up.applied == begin) return true;
  if (begin) {
    set_up.applied = true;
    // The time spent since the call began (the engine's routes) comes off
    // the request's time limit
    LpSolveRequest request = *set_up.request;
    if (request.time_limit < kLpInf)
      request.time_limit = std::max(
          0.0, request.time_limit -
                   std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - set_up.since)
                       .count());
    if (self.applyRequest(request, set_up.saved) == LpReturn::kError)
      return false;
    self.armCallback(*set_up.request, set_up.work_stop);
  } else {
    set_up.applied = false;
    self.disarmCallback();
    self.restoreRequest(set_up.saved);
    set_up.saved = SavedOptions();
  }
  return true;
}

double BeersObjectLp::workClockOf(const void* data) {
  return static_cast<const BeersObjectLp*>(data)->lp_.cumulativeSyntheticTick();
}

void BeersObjectLp::mapResult(const ResultInputs& in, LpSolveResult& result) {
  const HighsLp& lp = *in.lp;
  if (in.note.path == BeersSimplexAnswerNote::kUnanswered) {
    // The simplex solver's own path left the request unanswered: no
    // status, no solution, the trivial bound of the model's sense, and the
    // iterations it spent (until the next solve)
    result = LpSolveResult();
    result.status = LpStatus::kUnknown;
    result.call_status = LpReturn::kError;
    result.native_status = static_cast<int>(HighsModelStatus::kSolveError);
    result.objective = lp.sense_ == ObjSense::kMaximize ? kLpInf : -kLpInf;
    result.basis_valid = in.basis_valid;
    result.simplex_iterations =
        std::max<LpCount>(0, in.info->simplex_iteration_count);
    result.ipm_iterations = 0;
    result.crossover_iterations = 0;
    result.primal_status = LpSolutionStatus::kNone;
    result.dual_status = LpSolutionStatus::kNone;
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    result.route = LpSolveRoute::kDeclined;
    return;
  }
  const HighsModelStatus model_status = in.model_status;
  const HighsInfo& info = *in.info;
  result.call_status = lpReturn(in.call_status);
  result.native_status = static_cast<int>(model_status);
  result.status = HighsLpBackend::statusFromHighs(model_status);
  if (model_status == HighsModelStatus::kModelEmpty) {
    // No columns, so every row activity is 0: infeasible iff some row's
    // bounds exclude 0 (beyond the primal feasibility tolerance).
    result.status = LpStatus::kOptimal;
    for (HighsInt i = 0; i < lp.num_row_; i++)
      if (lp.row_lower_[i] > in.primal_tolerance ||
          lp.row_upper_[i] < -in.primal_tolerance) {
        result.status = LpStatus::kInfeasible;
        break;
      }
  }
  if (model_status == HighsModelStatus::kInterrupt && in.work_stop_fired &&
      !in.interrupt_fired)
    result.status = LpStatus::kWorkLimit;
  result.objective = info.objective_function_value;
  // An LP without columns: its objective is the offset (HiGHS invalidates
  // its info and reports 0).
  if (model_status == HighsModelStatus::kModelEmpty) result.objective = lp.offset_;
  result.primal_status = solutionStatusOf(info.primal_solution_status);
  result.dual_status = solutionStatusOf(info.dual_solution_status);
  result.basis_valid = info.basis_validity == kBasisValidityValid;
  // HiGHS reports an unknown measure as kHighsIllegalInfeasibilityMeasure,
  // which is +infinity: the neutral kLpInf.
  result.max_primal_infeasibility = info.max_primal_infeasibility;
  result.max_dual_infeasibility = info.max_dual_infeasibility;
  result.simplex_iterations = info.simplex_iteration_count;
  result.ipm_iterations = info.ipm_iteration_count;
  result.crossover_iterations = info.crossover_iteration_count;
  if (in.call_status == HighsStatus::kError) {
    // The call can fail before solving, leaving the previous solve's model
    // status and info in place: report none of it.  native_status keeps
    // the raw model status for diagnostics.
    result.status = LpStatus::kError;
    result.objective = kLpInf;
    result.primal_status = LpSolutionStatus::kNone;
    result.dual_status = LpSolutionStatus::kNone;
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    result.simplex_iterations = -1;
    result.ipm_iterations = -1;
    result.crossover_iterations = -1;
  }
  if (in.note.path == BeersSimplexAnswerNote::kOwn) {
    // Answered by the simplex solver's own path: a stop at the request's
    // work stop is the work limit
    if (in.note.work_stop && model_status == HighsModelStatus::kInterrupt)
      result.status = LpStatus::kWorkLimit;
    result.max_step_work = in.note.max_step_work;
    result.route = LpSolveRoute::kSpecialised;
  }
}

void BeersObjectLp::fillResult(const HighsStatus call_status,
                               LpSolveResult& result) const {
  ResultInputs in;
  in.call_status = call_status;
  in.model_status = lp_.getModelStatus();
  in.info = &lp_.getInfo();
  in.lp = &lp_.getLp();
  in.note = lp_.simplexAnswerNote();
  in.basis_valid = lp_.basisValid();
  in.primal_tolerance = solved_primal_tolerance_ >= 0
                            ? solved_primal_tolerance_
                            : lp_.getOptions().primal_feasibility_tolerance;
  in.work_stop_fired = stop_work_fired_;
  in.interrupt_fired = stop_flag_fired_;
  mapResult(in, result);
}

LpReturn BeersObjectLp::solveState(LpSolveResult& state) const {
  state = LpSolveResult();
  // An unanswered request reads so until the next solve
  if (lp_.simplexAnswerNote().path == BeersSimplexAnswerNote::kUnanswered) {
    fillResult(HighsStatus::kOk, state);
    return LpReturn::kOk;
  }
  // No solve outcome (nothing loaded, never solved, or invalidated by an
  // edit): report nothing.  This also avoids HighsInfo::valid, which HiGHS
  // leaves uninitialised until the first model load.
  if (lp_.getModelStatus() == HighsModelStatus::kNotset) {
    state.native_status = static_cast<int>(HighsModelStatus::kNotset);
    state.status = LpStatus::kNotSolved;
    return LpReturn::kWarning;
  }
  fillResult(HighsStatus::kOk, state);
  return lp_.getInfo().valid ? LpReturn::kOk : LpReturn::kWarning;
}

LpStatus BeersObjectLp::currentStatus() const {
  const BeersSimplexAnswerNote& note = lp_.simplexAnswerNote();
  if (note.path == BeersSimplexAnswerNote::kUnanswered) return LpStatus::kUnknown;
  const HighsModelStatus model_status = lp_.getModelStatus();
  if (model_status == HighsModelStatus::kNotset) return LpStatus::kNotSolved;
  LpStatus status = HighsLpBackend::statusFromHighs(model_status);
  if (model_status == HighsModelStatus::kModelEmpty) {
    const HighsLp& lp = lp_.getLp();
    const double tol = solved_primal_tolerance_ >= 0
                           ? solved_primal_tolerance_
                           : lp_.getOptions().primal_feasibility_tolerance;
    status = LpStatus::kOptimal;
    for (HighsInt i = 0; i < lp.num_row_; i++)
      if (lp.row_lower_[i] > tol || lp.row_upper_[i] < -tol) {
        status = LpStatus::kInfeasible;
        break;
      }
  }
  if (model_status == HighsModelStatus::kInterrupt &&
      ((stop_work_fired_ && !stop_flag_fired_) ||
       (note.path == BeersSimplexAnswerNote::kOwn && note.work_stop)))
    status = LpStatus::kWorkLimit;
  return status;
}

bool BeersObjectLp::solveInfoCurrent() const {
  if (lp_.simplexAnswerNote().path == BeersSimplexAnswerNote::kUnanswered)
    return true;
  if (lp_.getModelStatus() == HighsModelStatus::kNotset) return false;
  return lp_.getInfo().valid;
}

double BeersObjectLp::objectiveValue() const {
  double value = 0;
  if (lp_.simplexAnswerObjective(value)) return value;
  if (lp_.getModelStatus() == HighsModelStatus::kModelEmpty)
    return lp_.getLp().offset_;
  return lp_.getInfo().objective_function_value;
}

void BeersObjectLp::finish(const LpSolveRequest& request, LpSolveResult& result,
                           const LpRequestDumpTicket& dump,
                           const std::chrono::steady_clock::time_point start) {
  // The wall time only for the diagnostics that read it, on every exit
  static const bool slow_log = lpSlowLogActive();
  if (dump.selected || slow_log)
    result.seconds = std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - start)
                         .count();
  last_result_ = result;
  if (dump.selected) lpRequestDumpAfter(lp_, result, dump);
  if (slow_log) lpSlowLogNote(request, result, result.seconds);
}

LpReturn BeersObjectLp::solve(const LpSolveRequest& request,
                              LpSolveResult& result) {
  const auto whole_start = std::chrono::steady_clock::now();
  // The work stop on the synthetic tick clock: a work limit counts from
  // this solve's start, a deadline is absolute.
  const double effort_now = lp_.cumulativeSyntheticTick();
  const double work_stop = std::min(
      request.work_limit < kLpInf ? effort_now + request.work_limit : kLpInf,
      request.work_deadline < kLpInf ? request.work_deadline : kLpInf);
  // Diagnostic (BEERS_LP_DUMP): the selected requests of this LP.
  LpRequestDumpTicket dump;
  if (lpRequestDumpActive()) lpRequestDumpBefore(lp_, request, dump);
  result = LpSolveResult();
  // Refused before any work, with no side effect: a work limit for a
  // method that counts none of its work, an interrupt flag for one that
  // polls none, a cutoff when maximising.
  const bool work_limited =
      request.work_limit < kLpInf || request.work_deadline < kLpInf;
  if ((work_limited && !honoursWorkLimit(request.method, request.crossover)) ||
      (request.interrupt != nullptr && !honoursInterrupt(request.method)) ||
      (request.objective_cutoff < kLpInf &&
       lp_.getLp().sense_ == ObjSense::kMaximize)) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    finish(request, result, dump, whole_start);
    return LpReturn::kError;
  }
  // Restores the request's option overrides and stops the callback on
  // every exit.
  struct Scope {
    BeersObjectLp& self;
    ~Scope() {
      self.disarmCallback();
      self.restoreRequest(self.set_up_.saved);
      self.set_up_ = SolveSetUp();
      self.stop_flag_ = nullptr;
      self.stop_work_ = kLpInf;
    }
  } scope{*this};
  // An LP whose simplex solver takes hinted requests by its own routes:
  // every request goes to them first.  A simplex request without the
  // fields only the options carry leaves the options and the callback to
  // the object's set-up call (setUpOf), made only for a solve that reads
  // them; any other request is set up here (the routes then read the
  // method from the options and leave the request).
  const bool routed = lp_.simplexTakesHints(kLpHintBilevelPairTree) ||
                      lp_.simplexTakesHints(kLpHintBilevelCleanup);
  const bool by_simplex = solvesBySimplex(request.method, lp_.getOptions());
  const bool deferred_set_up =
      routed && by_simplex && request.crossover == LpToggle::kDefault &&
      request.crossover_cleanup != LpToggle::kOff &&
      request.ipm_iteration_limit >= kLpCountInf;
  const bool threads_ok = applyThreadPolicy() != LpReturn::kError;
  set_up_.request = &request;
  set_up_.since = whole_start;
  set_up_.work_stop = work_stop;
  set_up_.applied = false;
  if (!threads_ok || (!deferred_set_up && !setUpOf(this, true))) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    finish(request, result, dump, whole_start);
    return LpReturn::kError;
  }
  // After the options are in, so a refused request leaves the basis alone.
  if (request.start == LpStart::kCold && !routed) lp_.clearSolver();
  stop_work_fired_ = false;
  stop_flag_fired_ = false;
  HighsStatus call_status;
  if (routed || by_simplex) {
    BeersSimplexRequest simplex_request;
    simplex_request.entry =
        run_entry_ ? BeersSimplexEntry::kRun : BeersSimplexEntry::kOptimizeLp;
    simplex_request.hints = request.hints;
    simplex_request.start = request.start == LpStart::kCold
                                ? BeersSimplexStart::kCold
                                : BeersSimplexStart::kWarm;
    simplex_request.presolve =
        request.presolve == LpToggle::kOn    ? BeersSimplexToggle::kOn
        : request.presolve == LpToggle::kOff ? BeersSimplexToggle::kOff
                                             : BeersSimplexToggle::kDefault;
    simplex_request.method =
        request.method == LpMethod::kDualSimplex     ? BeersSimplexMethod::kDual
        : request.method == LpMethod::kPrimalSimplex ? BeersSimplexMethod::kPrimal
                                                     : BeersSimplexMethod::kDefault;
    simplex_request.time_limit = request.time_limit;
    if (request.iteration_limit < kLpCountInf)
      simplex_request.iteration_limit = request.iteration_limit;
    simplex_request.objective_cutoff = request.objective_cutoff;
    simplex_request.interrupt = request.interrupt;
    if (deferred_set_up) {
      simplex_request.set_up = &BeersObjectLp::setUpOf;
      simplex_request.set_up_data = this;
    }
    // Every routed request carries its work stop, and the clock (the
    // routes report their work on it)
    if (routed) {
      if (work_stop < kLpInf) simplex_request.work_stop = work_stop;
      simplex_request.work_clock = &BeersObjectLp::workClockOf;
      simplex_request.work_clock_data = this;
    }
    call_status = lp_.resolve(simplex_request);
  } else {
    call_status = run_entry_ ? lp_.run() : lp_.optimizeLp();
  }
  solved_primal_tolerance_ = lp_.getOptions().primal_feasibility_tolerance;
  fillResult(call_status, result);
  result.work = lp_.cumulativeSyntheticTick() - effort_now;
  finish(request, result, dump, whole_start);
  return result.call_status;
}

// ---- Basis -------------------------------------------------------------------------

void BeersObjectLp::getBasis(LpBasis& basis) const {
  // While the simplex solver's retained state holds the basis in this
  // form: no HighsBasis
  if (lp_.getSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp, &basis)) return;
  fromHighsBasis(lp_.getBasis(), basis);
  // The tag the simplex solver knows the basis by (its retained state):
  // the payload a later setBasis hands back
  BeersSimplexStartTag tag;
  bool held = false;
  if (lp_.getBasisTag(tag, held) && tag.kind != 0) {
    basis.payload_backend = LpBackendKind(tag.kind);
    basis.payload_tags[0] = tag.tags[0];
    basis.payload_tags[1] = tag.tags[1];
  }
}

void BeersObjectLp::getBasis(HighsBasis& basis) const {
  const HighsBasis& from = lp_.getBasis();
  basis.valid = from.valid;
  basis.alien = from.alien;
  basis.was_alien = from.alien;
  basis.col_status = from.col_status;
  basis.row_status = from.row_status;
  // A valid HiGHS basis is always "useful" (setBasis and the solves set
  // both).
  basis.useful = basis.valid;
  // (read as the basis is handed out: the simplex solver may remember the
  // state it came from)
  BeersSimplexStartTag tag;
  bool held = false;
  lp_.getBasisTag(tag, held);
}

LpReturn BeersObjectLp::setBasis(const LpBasis& basis) {
  // The tree's basis as it is, to a simplex solver whose own form it is
  bool done = false;
  const HighsStatus own =
      lp_.setSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp, &basis, done);
  if (done) return lpReturn(own);
  // A member scratch keeps its capacity, so installing a stored basis (once
  // per backtrack) allocates nothing; Highs::setBasis copies it in.
  toHighsBasis(basis, basis_scratch_);
  return lpReturn(lp_.setBasis(basis_scratch_, payloadTag(basis)));
}

void BeersObjectLp::getBasisStatuses(std::vector<LpBasisStatus>& col_status,
                                     std::vector<LpBasisStatus>& row_status) const {
  if (lp_.getSimplexOwnBasis(kBeersSimplexOwnBasisNeutralLp, &status_scratch_,
                             false)) {
    col_status = status_scratch_.col_status;
    row_status = status_scratch_.row_status;
    return;
  }
  const HighsInt num_col = lp_.getNumCol();
  const HighsInt num_row = lp_.getNumRow();
  const HighsBasis& basis = lp_.getBasis();
  col_status.resize(num_col);
  row_status.resize(num_row);
  for (HighsInt col = 0; col < num_col; col++)
    col_status[col] = static_cast<LpBasisStatus>(basis.col_status[col]);
  for (HighsInt row = 0; row < num_row; row++)
    row_status[row] = static_cast<LpBasisStatus>(basis.row_status[row]);
}

void BeersObjectLp::keepStart(LpStartTag& tag) {
  BeersSimplexStartTag start = startTag(tag);
  lp_.keepSimplexStart(start);
}

void BeersObjectLp::releaseStart(const LpStartTag& tag) {
  lp_.releaseSimplexStart(startTag(tag));
}

void BeersObjectLp::preferStart(const LpStartTag& tag) {
  lp_.preferSimplexStart(startTag(tag));
}

// ---- Checked edits ----------------------------------------------------------------

LpReturn BeersObjectLp::addRows(const HighsInt num, const double* lower,
                                const double* upper, const HighsInt num_nz,
                                const HighsInt* start, const HighsInt* index,
                                const double* value) {
  // The adapter's check (LpSolverInterface::validAddVectors): HiGHS can
  // refuse a bad call after appending part of it.
  const HighsInt dim = lp_.getNumCol();
  bool valid = num >= 0 && num_nz >= 0;
  if (valid && num_nz > 0) {
    valid = start != nullptr && index != nullptr && value != nullptr && num > 0;
    for (HighsInt el = 0; valid && el < num_nz; el++)
      if (!(std::fabs(value[el]) < kLpLargeMatrixValue)) valid = false;  // NaN too
    if (valid) {
      if (static_cast<HighsInt>(add_vector_marks_.size()) < dim)
        add_vector_marks_.resize(dim, -1);
      HighsInt checked = 0;
      for (HighsInt k = 0; k < num && valid; k++) {
        const HighsInt from = start[k];
        const HighsInt to = k + 1 < num ? start[k + 1] : num_nz;
        if (from != checked || from > to || to > num_nz) {
          valid = false;
          break;
        }
        for (HighsInt el = from; el < to; el++, checked++) {
          const HighsInt i = index[el];
          if (i < 0 || i >= dim || add_vector_marks_[i] == k) {
            valid = false;
            break;
          }
          add_vector_marks_[i] = k;
        }
      }
      for (HighsInt el = 0; el < checked; el++) {
        const HighsInt i = index[el];
        if (i >= 0 && i < dim) add_vector_marks_[i] = -1;
      }
    }
  }
  if (!valid) return LpReturn::kError;
  const HighsInt num_row_before = lp_.getNumRow();
  const HighsStatus status =
      lp_.addRows(num, lower, upper, num_nz, start, index, value);
  // A refused add leaves the row count as it was
  if (status == HighsStatus::kError && lp_.getNumRow() != num_row_before)
    lp_.deleteRows(num_row_before, lp_.getNumRow() - 1);
  return lpReturn(status);
}

// ---- Tableau and ray --------------------------------------------------------------

LpReturn BeersObjectLp::basisInverseRow(const HighsInt position,
                                        LpSparseVector& row) {
  const HighsInt num_row = lp_.getNumRow();
  if (!lp_.hasInvert() || position < 0 || position >= num_row) {
    prepareDense(num_row, row);
    return LpReturn::kError;
  }
  if (hvector_scratch_.size != num_row) hvector_scratch_.setup(num_row);
  const HighsStatus status = lp_.getBasisInverseRowSparse(position, hvector_scratch_);
  copySparse(hvector_scratch_, num_row, 1.0, row);
  return lpReturn(status);
}

LpReturn BeersObjectLp::basisInverseRowDense(const HighsInt position,
                                             double* row) {
  if (row == nullptr) return LpReturn::kError;
  return lpReturn(lp_.getBasisInverseRow(position, row, nullptr, nullptr));
}

LpReturn BeersObjectLp::tableauRow(const HighsInt position, LpSparseVector& row,
                                   const LpSparseVector* binv_row) {
  const HighsInt num_col = lp_.getNumCol();
  // Cleared first, so an error leaves an empty vector.  On success
  // getReducedRow overwrites every entry of the dense row and lists the
  // nonzeros in column order.
  prepareDense(num_col, row);
  // getReducedRow reads binv_row densely over num_row entries.
  const HighsInt num_row = lp_.getNumRow();
  if (binv_row != nullptr &&
      (binv_row->dim != num_row ||
       static_cast<HighsInt>(binv_row->array.size()) != num_row))
    return LpReturn::kError;
  const double* binv = binv_row ? binv_row->array.data() : nullptr;
  HighsInt count = 0;
  const HighsStatus status =
      lp_.getReducedRow(position, row.array.data(), &count, row.index.data(), binv);
  row.count = count;
  return lpReturn(status);
}

LpReturn BeersObjectLp::tableauRowDense(const HighsInt position, double* row,
                                        const double* binv_row) {
  if (row == nullptr) return LpReturn::kError;
  return lpReturn(lp_.getReducedRow(position, row, nullptr, nullptr, binv_row));
}

LpReturn BeersObjectLp::farkasRay(bool& has_ray, LpSparseVector& multipliers) {
  const HighsInt num_row = lp_.getNumRow();
  if (hvector_scratch_.size != num_row) hvector_scratch_.setup(num_row);
  has_ray = false;
  const HighsStatus status = lp_.getDualRaySparse(has_ray, hvector_scratch_);
  if (status == HighsStatus::kError || !has_ray) {
    has_ray = false;
    prepareDense(num_row, multipliers);
    return lpReturn(status);
  }
  copySparse(hvector_scratch_, num_row, -1.0, multipliers);
  return lpReturn(status);
}
