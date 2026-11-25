// The Beers LP engine as the simplex solver of a Highs object (see
// BeersSimplex.h)
// Available under the MIT License; see LICENSE.
#include "beers/lp_iface/BeersSimplex.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "Highs.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "lp_data/HighsLpSolverObject.h"
#include "lp_data/HighsModelUtils.h"
#include "lp_data/HighsSolution.h"
#include "util/HighsUtils.h"

// What one engine solve gave: the result of the attempt that ended it,
// the iterations of every attempt, and whether the answer is one the
// object may report (Optimal, Infeasible with a ray, Unbounded with a
// ray, Cutoff, the caller's limits, an interrupt).
struct BeersSimplex::Outcome {
  beers::lp::Result res;
  LpCount iterations = 0;
  bool answered = false;
  bool has_state = false;
  HighsModelStatus model_status = HighsModelStatus::kUnknown;
};

struct BeersSimplex::PollContext {
  BeersSimplex* self = nullptr;
  HighsCallback* callback = nullptr;
  HighsInt iteration_base = 0;
};

namespace {

// The neutral model of a HighsLp (column-wise; integrality is not part
// of an LP solve).
void lpModelOf(const HighsLp& lp, LpModel& model) {
  model.clear();
  const HighsSparseMatrix* matrix = &lp.a_matrix_;
  HighsSparseMatrix colwise;
  if (!lp.a_matrix_.isColwise()) {
    colwise = lp.a_matrix_;
    colwise.num_col_ = lp.num_col_;
    colwise.num_row_ = lp.num_row_;
    colwise.ensureColwise();
    matrix = &colwise;
  }
  model.num_col = LpIndex(lp.num_col_);
  model.num_row = LpIndex(lp.num_row_);
  model.sense = lp.sense_ == ObjSense::kMaximize ? LpSense::kMaximize
                                                 : LpSense::kMinimize;
  model.offset = lp.offset_;
  model.col_cost = lp.col_cost_;
  model.col_lower = lp.col_lower_;
  model.col_upper = lp.col_upper_;
  model.row_lower = lp.row_lower_;
  model.row_upper = lp.row_upper_;
  model.a_start.assign(matrix->start_.begin(), matrix->start_.end());
  if (model.a_start.empty()) model.a_start.assign(1, 0);
  const size_t nnz = size_t(model.a_start.back());
  model.a_index.assign(matrix->index_.begin(),
                       matrix->index_.begin() +
                           std::min(nnz, matrix->index_.size()));
  model.a_value.assign(matrix->value_.begin(),
                       matrix->value_.begin() +
                           std::min(nnz, matrix->value_.size()));
}

void toLpBasis(const HighsBasis& from, LpBasis& to) {
  to.clear();
  to.valid = from.valid || from.useful;
  // A caller's alien basis (or one that is only useful) may be singular
  // or have the wrong number of basic variables: the engine repairs it.
  to.exact = from.valid && !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); ++j)
    to.col_status[j] = static_cast<LpBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); ++i)
    to.row_status[i] = static_cast<LpBasisStatus>(from.row_status[i]);
}

void fromLpBasis(const LpBasis& from, HighsBasis& to) {
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); ++j)
    to.col_status[j] = static_cast<HighsBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); ++i)
    to.row_status[i] = static_cast<HighsBasisStatus>(from.row_status[i]);
}

// An answer the object may report: anything else is left unanswered.
bool answeredStatus(const beers::lp::Result& res) {
  switch (res.status) {
    case beers::lp::Status::kOptimal:
    case beers::lp::Status::kCutoff:
    case beers::lp::Status::kTimeLimit:
    case beers::lp::Status::kInterrupted:
      return true;
    case beers::lp::Status::kInfeasible:
      return res.hasRay;
    case beers::lp::Status::kUnbounded:
      return true;
    case beers::lp::Status::kIterationLimit:
      // The engine's own cap is a stall, not the caller's limit.
      return !res.internalCap;
    default:
      return false;
  }
}

HighsModelStatus modelStatusOf(const beers::lp::Result& res) {
  switch (res.status) {
    case beers::lp::Status::kOptimal:
      return HighsModelStatus::kOptimal;
    case beers::lp::Status::kCutoff:
      return HighsModelStatus::kObjectiveBound;
    case beers::lp::Status::kInfeasible:
      return HighsModelStatus::kInfeasible;
    case beers::lp::Status::kUnbounded:
      return HighsModelStatus::kUnbounded;
    case beers::lp::Status::kIterationLimit:
      return HighsModelStatus::kIterationLimit;
    case beers::lp::Status::kTimeLimit:
      return HighsModelStatus::kTimeLimit;
    case beers::lp::Status::kInterrupted:
      return HighsModelStatus::kInterrupt;
    default:
      return HighsModelStatus::kUnknown;
  }
}

// Method values of beers::lp::Method, passed as int through the header.
int methodFor(const BeersSimplexSolveKind kind, const HighsOptions& options,
              const bool has_start) {
  switch (kind) {
    case BeersSimplexSolveKind::kPrimalSettle:
      // An unbounded verdict needs a feasible point and a ray: primal
      // phase 1 and 2.
      return int(beers::lp::Method::kPrimal);
    case BeersSimplexSolveKind::kPostsolveCleanup:
    case BeersSimplexSolveKind::kIpmCleanup:
      // From the postsolved or crossover basis: primal phase 2 when it is
      // primal feasible, else the dual path.
      return int(has_start ? beers::lp::Method::kPrimalIfFeasible
                           : beers::lp::Method::kAuto);
    default:
      break;
  }
  // A primal request is a speed choice for a start the caller holds
  // primal feasible; from the slack basis the dual path is the faster one.
  if (options.simplex_strategy == kSimplexStrategyPrimal && has_start)
    return int(beers::lp::Method::kPrimalIfFeasible);
  return int(beers::lp::Method::kAuto);
}

}  // namespace

BeersSimplex::BeersSimplex() {
  dual_ray_.clear();
  primal_ray_.clear();
  no_stats_.initialise();
  no_stats_.valid = false;
}

BeersSimplex::~BeersSimplex() = default;

bool BeersSimplex::prepare(const HighsLp& lp, const HighsOptions& options,
                           const bool foreign) {
  const bool same =
      ds_ && !stale_ && !foreign && !foreign_ && loaded_lp_ == &lp &&
      ds_->numCol() == int(lp.num_col_) && ds_->numRow() == int(lp.num_row_) &&
      loaded_sense_ == int(lp.sense_) && loaded_offset_ == lp.offset_ &&
      loaded_primal_tolerance_ == options.primal_feasibility_tolerance &&
      loaded_dual_tolerance_ == options.dual_feasibility_tolerance &&
      loaded_seed_ == options.random_seed;
  if (same) return true;
  ds_.reset();
  loaded_lp_ = nullptr;
  state_ok_ = false;
  log_complete_ = false;
  has_saved_ = false;
  dirty_.clear();
  basic_index_.clear();
  if (options.primal_feasibility_tolerance <= 0 ||
      options.dual_feasibility_tolerance <= 0)
    return false;
  std::unique_ptr<beers::lp::DualSimplex> ds(new beers::lp::DualSimplex);
  // The configuration of an engine that answers alone (the cold route's):
  // certified infeasibility, the standalone recoveries, entry perturbation
  // on every solve, and the engine's own restarts before a decline.
  ds->tolerances().primal = options.primal_feasibility_tolerance;
  ds->tolerances().dual = options.dual_feasibility_tolerance;
  ds->config().certifiedInfeasible = true;
  ds->config().standalone = true;
  ds->config().entryPerturb = true;
  ds->config().perturbColdSolves = true;
  ds->config().recoverDeclines = true;
  ds->config().seed = uint64_t(uint32_t(options.random_seed));
  LpModel model;
  lpModelOf(lp, model);
  if (!ds->load(model)) return false;
  ds_ = std::move(ds);
  ++counts_.loads;
  loaded_lp_ = &lp;
  foreign_ = foreign;
  stale_ = false;
  loaded_sense_ = int(lp.sense_);
  loaded_offset_ = lp.offset_;
  loaded_primal_tolerance_ = options.primal_feasibility_tolerance;
  loaded_dual_tolerance_ = options.dual_feasibility_tolerance;
  loaded_seed_ = options.random_seed;
  meter_.seen = 0;
  return true;
}

void BeersSimplex::chargeWork() {
  if (!ds_) return;
  // The node route's calibration: one engine tick costs about the wall of
  // one built-in tick.
  ticks_ += meter_.charge(ds_->factor().iterationWork()) * kBeersLpTickScale;
}

bool BeersSimplex::pollCallback(void* data, LpCount iterations) {
  PollContext& c = *static_cast<PollContext*>(data);
  c.self->chargeWork();
  HighsCallback& cb = *c.callback;
  if (!cb.user_callback || !cb.active[kCallbackSimplexInterrupt]) return false;
  cb.clearHighsCallbackOutput();
  cb.data_out.simplex_iteration_count =
      c.iteration_base + HighsInt(iterations);
  return cb.callbackAction(kCallbackSimplexInterrupt, "Simplex interrupt");
}

void BeersSimplex::runEngine(const HighsLp& lp, const HighsBasis* start,
                             const bool warm, const bool direct,
                             const int method,
                             const beers::lp::Request& request,
                             Outcome& outcome) {
  beers::lp::DualSimplex& ds = *ds_;
  const auto start_time = std::chrono::steady_clock::now();
  beers::lp::Request req = request;
  req.method = beers::lp::Method(method);
  beers::lp::Edits edits;
  edits.colLower = lp.col_lower_.data();
  edits.colUpper = lp.col_upper_.data();
  edits.rowLower = lp.row_lower_.data();
  edits.rowUpper = lp.row_upper_.data();
  LpBasis basis;
  if (start) toLpBasis(*start, basis);
  if (warm) {
    ++counts_.warm;
    // The edit log is complete only between direct answers: an entry
    // through the object's skeleton may write the LP in place without a
    // hook (infinite costs, user scaling, a fixed-discrete solve, the
    // dual-ray re-solve's costs), so those solves, and the first direct
    // answer after one, compare every bound and cost with the state.
    if (!log_complete_ || dirty_.overflow()) {
      edits.full = true;
      edits.colCost = lp.col_cost_.data();
    } else {
      for (LpIndex j : dirty_.list(0))
        edits.cols.push_back(
            {j, lp.col_lower_[size_t(j)], lp.col_upper_[size_t(j)]});
      for (LpIndex i : dirty_.list(1))
        edits.rows.push_back(
            {i, lp.row_lower_[size_t(i)], lp.row_upper_[size_t(i)]});
      for (LpIndex j : dirty_.list(2))
        edits.costs.push_back({j, lp.col_cost_[size_t(j)]});
    }
    outcome.res = ds.solve(edits, req);
  } else {
    if (basis.valid)
      ++counts_.from_basis;
    else
      ++counts_.from_slack;
    edits.full = true;
    edits.colCost = lp.col_cost_.data();
    outcome.res = ds.solveFromBasis(basis, req,
                                    beers::lp::WeightMode::kExactIfSmall, &edits);
  }
  outcome.iterations = outcome.res.iterations;
  dirty_.clear();
  // After a direct answer the log holds every hooked edit until the next
  // solve; after a skeleton solve it may miss in-place writes (see above).
  log_complete_ = direct;
  // A dual path that gave up is tried once more by the primal simplex
  // (phase 1 and 2), from the start basis (or the slack basis), with what
  // the limits leave: an unbounded LP ends there with a verified ray.
  if (!answeredStatus(outcome.res) &&
      req.method != beers::lp::Method::kPrimal &&
      (req.iterationLimit == kLpCountInf ||
       outcome.iterations < req.iterationLimit)) {
    ++counts_.primal_retries;
    beers::lp::Request again = req;
    again.method = beers::lp::Method::kPrimal;
    if (again.iterationLimit < kLpCountInf)
      again.iterationLimit = req.iterationLimit - outcome.iterations;
    // ... and what the time limit leaves
    if (again.timeLimit < kLpInf)
      again.timeLimit = std::max(
          0.0, req.timeLimit - std::chrono::duration<double>(
                                   std::chrono::steady_clock::now() - start_time)
                                   .count());
    edits.clear();
    edits.full = true;
    edits.colLower = lp.col_lower_.data();
    edits.colUpper = lp.col_upper_.data();
    edits.rowLower = lp.row_lower_.data();
    edits.rowUpper = lp.row_upper_.data();
    edits.colCost = lp.col_cost_.data();
    const LpCount first = outcome.iterations;
    outcome.res = ds.solveFromBasis(basis, again,
                                    beers::lp::WeightMode::kExactIfSmall, &edits);
    outcome.iterations = first + outcome.res.iterations;
  }
  chargeWork();
  outcome.answered = answeredStatus(outcome.res);
  outcome.has_state = ds.hasState();
  outcome.model_status = outcome.answered ? modelStatusOf(outcome.res)
                                          : HighsModelStatus::kUnknown;
  counts_.iterations += outcome.iterations;
  state_ok_ = outcome.has_state;
  basis_replaced_ = false;
}

void BeersSimplex::engineBasis(HighsBasis& basis) const {
  LpBasis lp_basis;
  const beers::lp::DualState& s = ds_->state();
  const int n = ds_->numCol(), m = ds_->numRow();
  basis.col_status.resize(size_t(n));
  basis.row_status.resize(size_t(m));
  for (int v = 0; v < n + m; ++v) {
    HighsBasisStatus status = HighsBasisStatus::kLower;
    switch (s.status[size_t(v)]) {
      case beers::lp::kVarBasic:
        status = HighsBasisStatus::kBasic;
        break;
      case beers::lp::kVarUpper:
        status = HighsBasisStatus::kUpper;
        break;
      case beers::lp::kVarFree:
        status = HighsBasisStatus::kZero;
        break;
      case beers::lp::kVarFixed:
        // The built-in's convention for a fixed variable: by the sign
        // of its dual (a row's dual is reported with the opposite sign)
        if (v < n)
          status = ds_->colDual(v) >= 0 ? HighsBasisStatus::kLower
                                        : HighsBasisStatus::kUpper;
        else
          status = ds_->rowDual(v - n) <= 0 ? HighsBasisStatus::kLower
                                            : HighsBasisStatus::kUpper;
        break;
      default:
        break;
    }
    if (v < n)
      basis.col_status[size_t(v)] = status;
    else
      basis.row_status[size_t(v - n)] = status;
  }
}

bool BeersSimplex::basisIsEngineState(const HighsBasis& basis) const {
  if (!ds_ || !ds_->hasState()) return false;
  const int n = ds_->numCol(), m = ds_->numRow();
  if (basis.col_status.size() != size_t(n) ||
      basis.row_status.size() != size_t(m))
    return false;
  HighsBasis engine;
  engineBasis(engine);
  return engine.col_status == basis.col_status &&
         engine.row_status == basis.row_status;
}

void BeersSimplex::exportAnswer(const HighsLp& lp, const Outcome& outcome,
                                HighsSolution& solution, HighsBasis& basis) {
  const size_t n = size_t(lp.num_col_), m = size_t(lp.num_row_);
  if (outcome.has_state) {
    ds_->getColValues(solution.col_value);
    ds_->getRowValues(solution.row_value);
    ds_->getColDuals(solution.col_dual);
    ds_->getRowDuals(solution.row_dual);
    engineBasis(basis);
  } else {
    solution.col_value.assign(n, 0);
    solution.row_value.assign(m, 0);
    solution.col_dual.assign(n, 0);
    solution.row_dual.assign(m, 0);
  }
  // Ray records are kept until an edit, a new basis or a clear drops
  // them, as the built-in keeps its own (the object saves and restores the
  // primal ray around the cost change of its dual-ray re-solve): a solve
  // sets the record of the ray it found.
  if (outcome.answered &&
      outcome.res.status == beers::lp::Status::kInfeasible) {
    // The object's dual ray is the engine's Farkas multipliers negated
    // (the engine exports w = -ybar), recorded by value: the object reads
    // it through dualRaySparse and the values, never as a row of B^-1
    // (the index and sign only mark the record as holding a ray).
    LpSparseVector ray;
    if (ds_->farkasRay(ray)) {
      dual_ray_.index = 0;
      dual_ray_.sign = 1;
      dual_ray_.value.assign(m, 0);
      for (LpIndex k = 0; k < ray.count; ++k) {
        const LpIndex i = ray.index[size_t(k)];
        dual_ray_.value[size_t(i)] = -ray.array[size_t(i)];
      }
    }
  }
  if (outcome.answered &&
      outcome.res.status == beers::lp::Status::kUnbounded) {
    std::vector<double> ray;
    if (ds_->primalRay(ray) && ray.size() == n) {
      primal_ray_.index = 0;
      primal_ray_.sign = 1;
      primal_ray_.value = ray;
    }
  }
}

HighsStatus BeersSimplex::solve(HighsLpSolverObject& solver_object,
                                const BeersSimplexSolveKind kind) {
  ++counts_.solves;
  ++counts_.kinds[int(kind)];
  // Ray records describe the last answer only
  clearRayRecords();
  HighsLp& lp = solver_object.lp_;
  const HighsOptions& options = solver_object.options_;
  HighsBasis& basis = solver_object.basis_;
  HighsSolution& solution = solver_object.solution_;
  HighsInfo& info = solver_object.highs_info_;
  const bool foreign = kind == BeersSimplexSolveKind::kReduced;
  Outcome outcome;
  bool loaded = prepare(lp, options, foreign);
  const bool has_start =
      (basis.valid || basis.useful) &&
      basis.col_status.size() == size_t(lp.num_col_) &&
      basis.row_status.size() == size_t(lp.num_row_);
  if (loaded) {
    const bool warm = !foreign && state_ok_ && ds_->hasState() &&
                      (!basis_replaced_ || basisIsEngineState(basis));
    beers::lp::Request request;
    // The skeleton's limits, as the built-in reads them: the iteration
    // count is cumulative over the run, the time limit on its run clock,
    // the objective bound a dual cutoff when minimising.
    if (options.simplex_iteration_limit < kHighsIInf)
      request.iterationLimit = std::max<LpCount>(
          0, LpCount(options.simplex_iteration_limit) -
                 LpCount(info.simplex_iteration_count));
    if (options.time_limit < kHighsInf)
      request.timeLimit =
          std::max(0.0, options.time_limit - solver_object.timer_.read());
    if (options.objective_bound < kHighsInf &&
        lp.sense_ == ObjSense::kMinimize)
      request.cutoff = options.objective_bound;
    PollContext poll;
    poll.self = this;
    poll.callback = &solver_object.callback_;
    poll.iteration_base = info.simplex_iteration_count;
    if (solver_object.callback_.user_callback &&
        solver_object.callback_.active[kCallbackSimplexInterrupt]) {
      request.poll = &BeersSimplex::pollCallback;
      request.pollData = &poll;
    }
    runEngine(lp, has_start && !warm ? &basis : nullptr, warm, false,
              methodFor(kind, options, has_start || warm), request, outcome);
  }
  exportAnswer(lp, outcome, solution, basis);
  info.simplex_iteration_count += HighsInt(outcome.iterations);
  solver_object.model_status_ = outcome.model_status;
  const bool point = outcome.has_state;
  // The values of an unanswered solve of the presolved LP are kept valid:
  // postsolve needs a primal solution, and the clean-up solve of the
  // original LP from the postsolved basis is its second chance.
  solution.value_valid =
      point && (outcome.answered || kind == BeersSimplexSolveKind::kReduced);
  solution.dual_valid = solution.value_valid;
  if (point) {
    basis.valid = true;
    basis.alien = false;
    basis.useful = true;
    basis.was_alien = false;
    basis.debug_origin_name = "Beers LP simplex";
    info.basis_validity = kBasisValidityValid;
  }
  // The objective of the point the solve ended at, as the built-in
  // reports it for every status
  info.objective_function_value =
      point ? lp.objectiveValue(solution.col_value) : 0;
  if (solution.value_valid)
    getLpKktFailures(options, lp, solution, basis, info);
  else {
    info.primal_solution_status = kSolutionStatusNone;
    info.dual_solution_status = kSolutionStatusNone;
  }
  if (outcome.model_status == HighsModelStatus::kOptimal) {
    info.num_complementarity_violations = 0;
    info.max_complementarity_violation = 0;
  }
  if (!outcome.answered) ++counts_.unanswered;
  lpRouteTallySeamSimplex(outcome.iterations, outcome.answered);
  return highsStatusFromHighsModelStatus(outcome.model_status);
}

HighsStatus BeersSimplex::resolve(BeersSimplexResolveState& state,
                                  const BeersSimplexRequest& request) {
  // Ray records describe the last answer only (the skeleton's solve
  // clears them again)
  clearRayRecords();
  if (!state.direct_path_admissible) {
    ++counts_.skeleton;
    return request.entry == BeersSimplexEntry::kRun ? state.highs.run()
                                                    : state.highs.optimizeLp();
  }
  // The direct path: the incumbent LP from its useful basis (or the
  // engine's own state), with the completed request's limits. The
  // previous answer stays exportable while the engine runs (a callback
  // may read it): the held parts are replaced only once this answer is
  // complete.
  ++counts_.direct;
  state.answered_directly = true;
  if (!state.timer.running()) state.timer.start();
  const HighsLp& lp = state.lp;
  const HighsOptions& options = state.options;
  state.info.invalidate();
  Outcome outcome;
  // The object's basis statuses as they are now: the held ones while the
  // basis is pending.
  HighsBasis current = state.basis;
  if (state.pending_parts & kBeersSimplexPartBasis) {
    current.col_status = held_basis_.col_status;
    current.row_status = held_basis_.row_status;
  }
  if (prepare(lp, options, false)) {
    const bool warm = state_ok_ && ds_->hasState() &&
                      (!basis_replaced_ || basisIsEngineState(current));
    beers::lp::Request req;
    if (request.iteration_limit != BeersSimplexRequest::kNoIterationLimit)
      req.iterationLimit = LpCount(request.iteration_limit);
    if (request.time_limit < kHighsInf) req.timeLimit = request.time_limit;
    if (request.objective_cutoff < kHighsInf &&
        lp.sense_ == ObjSense::kMinimize)
      req.cutoff = request.objective_cutoff;
    PollContext poll;
    poll.self = this;
    poll.callback = &state.callback;
    poll.iteration_base = 0;
    if (state.callback.user_callback &&
        state.callback.active[kCallbackSimplexInterrupt]) {
      req.poll = &BeersSimplex::pollCallback;
      req.pollData = &poll;
    }
    // The basis is valid and useful by the predicate.
    runEngine(lp, warm ? nullptr : &current, warm, true,
              methodFor(BeersSimplexSolveKind::kIncumbent, options, true), req,
              outcome);
  }
  // The answer into the held parts, then what the skeleton's KKT check
  // writes, on the same vectors.
  HighsSolution answer;
  HighsBasis answer_basis = current;
  exportAnswer(lp, outcome, answer, answer_basis);
  answer.value_valid = outcome.has_state && outcome.answered;
  answer.dual_valid = answer.value_valid;
  answer_basis.valid = true;
  answer_basis.alien = false;
  answer_basis.useful = true;
  answer_basis.was_alien = false;
  answer_basis.debug_origin_name = "Beers LP simplex";
  state.model_status = outcome.model_status;
  state.info.simplex_iteration_count = HighsInt(outcome.iterations);
  state.info.ipm_iteration_count = 0;
  state.info.crossover_iteration_count = 0;
  state.info.pdlp_iteration_count = 0;
  state.info.qp_iteration_count = 0;
  state.info.basis_validity = kBasisValidityValid;
  state.info.objective_function_value =
      outcome.has_state ? lp.objectiveValue(answer.col_value) : 0;
  lpKktCheck(state.model_status, state.info, lp, answer, answer_basis,
             options, "");
  if (!answer.value_valid) {
    state.info.primal_solution_status = kSolutionStatusNone;
    state.info.dual_solution_status = kSolutionStatusNone;
  }
  state.info.valid = true;
  // Flags eagerly, vectors held back
  state.solution.value_valid = answer.value_valid;
  state.solution.dual_valid = answer.dual_valid;
  state.basis.valid = answer_basis.valid;
  state.basis.alien = false;
  state.basis.useful = true;
  state.basis.was_alien = false;
  state.basis.debug_origin_name = answer_basis.debug_origin_name;
  held_solution_ = std::move(answer);
  held_basis_ = std::move(answer_basis);
  if (!outcome.answered) ++counts_.unanswered;
  lpRouteTallySeamSimplex(outcome.iterations, outcome.answered);
  state.pending_parts = kBeersSimplexPartAll;
  return highsStatusFromHighsModelStatus(state.model_status);
}

void BeersSimplex::exportParts(const uint8_t parts, HighsSolution& solution,
                               HighsBasis& basis) {
  ++counts_.exports;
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

void BeersSimplex::clear() {
  ds_.reset();
  loaded_lp_ = nullptr;
  foreign_ = false;
  stale_ = true;
  state_ok_ = false;
  basis_replaced_ = false;
  log_complete_ = false;
  dirty_.clear();
  held_solution_ = HighsSolution();
  held_basis_ = HighsBasis();
  saved_.reset();
  has_saved_ = false;
  basic_index_.clear();
  clearRayRecords();
}

void BeersSimplex::invalidate() {
  state_ok_ = false;
  log_complete_ = false;
  dirty_.clear();
}

void BeersSimplex::setLpName(const std::string& /*name*/) {}

bool BeersSimplex::pivotThresholdAfterSolve(double& /*threshold*/) const {
  return false;
}

void BeersSimplex::noteEdits(const int kind, const HighsLp& lp,
                             const HighsIndexCollection& changed) {
  // Ray records stay until the next solve, as the built-in keeps its own
  // across bound and cost edits
  if (!state_ok_ || dirty_.overflow()) return;
  const LpIndex dim = LpIndex(kind == 1 ? lp.num_row_ : lp.num_col_);
  const size_t total = size_t(lp.num_col_) + size_t(lp.num_row_);
  if (changed.is_interval_) {
    dirty_.noteRange(kind, LpIndex(changed.from_), LpIndex(changed.to_), dim,
                     total);
  } else if (changed.is_set_) {
    std::vector<LpIndex> set(changed.set_.begin(),
                             changed.set_.begin() + changed.set_num_entries_);
    dirty_.note(kind, LpIndex(set.size()), set.data(), dim, total);
  } else if (changed.is_mask_) {
    std::vector<LpIndex> set;
    for (HighsInt k = 0; k < HighsInt(changed.mask_.size()); ++k)
      if (changed.mask_[size_t(k)]) set.push_back(LpIndex(k));
    dirty_.note(kind, LpIndex(set.size()), set.data(), dim, total);
  } else {
    dirty_.noteRange(kind, 0, dim - 1, dim, total);
  }
}

void BeersSimplex::structuralEdit() {
  // The engine reloads the LP at the next solve and starts from the
  // object's basis, which the object keeps in step with the edit.
  stale_ = true;
  state_ok_ = false;
  has_saved_ = false;
  dirty_.clear();
  clearRayRecords();
}

void BeersSimplex::onAddCols(const HighsLp&, const HighsBasis&,
                             const HighsSparseMatrix&) {
  structuralEdit();
}
void BeersSimplex::onAddRows(const HighsLp& lp, const HighsBasis&,
                             const HighsSparseMatrix& new_rows) {
  // Appended in place to the loaded LP when the engine holds the state of
  // the incumbent LP: the new logicals are basic, as in the object's
  // basis, and the state stays warm. Otherwise the LP is reloaded.
  const HighsInt k = new_rows.num_row_;
  const bool appendable = ds_ && !stale_ && !foreign_ && state_ok_ &&
                          ds_->hasState() && loaded_lp_ == &lp &&
                          !lp.scale_.has_scaling && new_rows.isRowwise() &&
                          ds_->numRow() + int(k) == int(lp.num_row_);
  if (!appendable) {
    structuralEdit();
    return;
  }
  clearRayRecords();
  const size_t first = size_t(lp.num_row_ - k);
  std::vector<LpIndex> start(new_rows.start_.begin(),
                             new_rows.start_.begin() + k + 1);
  std::vector<LpIndex> index(new_rows.index_.begin(),
                             new_rows.index_.begin() + start.back());
  if (!ds_->appendRows(int(k), lp.row_lower_.data() + first,
                       lp.row_upper_.data() + first, start.data(),
                       index.data(), new_rows.value_.data())) {
    structuralEdit();
    return;
  }
  ++counts_.row_appends;
}
void BeersSimplex::onDeleteCols(const HighsLp&, const HighsIndexCollection&) {
  structuralEdit();
}
void BeersSimplex::onDeleteRows(const HighsLp&, const HighsIndexCollection&) {
  structuralEdit();
}
void BeersSimplex::onChangeCoefficient(const HighsLp&, HighsInt, HighsInt,
                                       double) {
  structuralEdit();
}
void BeersSimplex::onScaleCol(const HighsLp&, HighsInt, double) {
  structuralEdit();
}
void BeersSimplex::onScaleRow(const HighsLp&, HighsInt, double) {
  structuralEdit();
}
void BeersSimplex::onChangeCosts(const HighsLp& lp,
                                 const HighsIndexCollection& changed) {
  noteEdits(2, lp, changed);
}
void BeersSimplex::onChangeColBounds(const HighsLp& lp, const HighsBasis&,
                                     const HighsIndexCollection& changed) {
  noteEdits(0, lp, changed);
}
void BeersSimplex::onChangeRowBounds(const HighsLp& lp, const HighsBasis&,
                                     const HighsIndexCollection& changed) {
  noteEdits(1, lp, changed);
}
void BeersSimplex::onLpRewritten() {
  // A reload, keeping the ray records: the object's rewrites around a
  // solve (restoring infinite costs, unscaling) leave its answer standing
  stale_ = true;
  state_ok_ = false;
  has_saved_ = false;
  dirty_.clear();
}

void BeersSimplex::onNewBasis() {
  basis_replaced_ = true;
  clearRayRecords();
}

HighsStatus BeersSimplex::formBasisAndFactor(HighsLpSolverObject& solver_object,
                                             const bool /*only_from_known_basis*/) {
  HighsBasis& basis = solver_object.basis_;
  const HighsLp& lp = solver_object.lp_;
  if (!prepare(lp, solver_object.options_, false)) return HighsStatus::kError;
  const bool repair = basis.alien || !basis.valid;
  // The statuses as given: an alien basis (any statuses of the LP's
  // dimensions, for example without a single basic variable) is a start
  // the engine's factor completes
  if (basis.col_status.size() != size_t(lp.num_col_) ||
      basis.row_status.size() != size_t(lp.num_row_))
    return HighsStatus::kError;
  LpBasis start;
  toLpBasis(basis, start);
  start.valid = true;
  // The engine's factor completes a short basis by logicals and replaces
  // the columns of a singular one; an exact basis must factor as it is.
  if (!ds_->installBasis(start, beers::lp::WeightMode::kExactIfSmall)) {
    state_ok_ = false;
    return HighsStatus::kError;
  }
  ++counts_.repairs;
  lpRouteTallySeamRepair();
  {
    // The install's factor build, booked on the build clock: the entries
    // of the basis matrix (the engine counts no build work of its own)
    const std::vector<int32_t>& head = ds_->basicHeader();
    double entries = 0;
    if (lp.a_matrix_.isColwise())
      for (const int32_t v : head)
      entries += v < int32_t(lp.num_col_)
                     ? double(lp.a_matrix_.start_[size_t(v) + 1] -
                              lp.a_matrix_.start_[size_t(v)])
                     : 1.0;
    build_ticks_ += entries;
  }
  dirty_.clear();
  // The installed state has the bounds and costs of the load: the next
  // solve compares them all with the LP.
  log_complete_ = false;
  state_ok_ = true;
  basis_replaced_ = false;
  if (repair) {
    engineBasis(basis);
    basis.valid = true;
    basis.alien = false;
    basis.useful = true;
  } else if (!basisIsEngineState(basis)) {
    // An exact basis the factor had to repair is not the basis asked for
    state_ok_ = false;
    return HighsStatus::kError;
  }
  return HighsStatus::kOk;
}

bool BeersSimplex::hasInvert() const {
  // A factor of the presolved LP (foreign) is never served for the
  // object's incumbent LP
  return ds_ && !stale_ && !foreign_ && state_ok_ && ds_->hasState();
}

const HighsInt* BeersSimplex::basicIndex() const {
  if (!hasInvert()) return nullptr;
  const std::vector<int32_t>& head = ds_->basicHeader();
  basic_index_.assign(head.begin(), head.end());
  return basic_index_.data();
}

bool BeersSimplex::isNonbasic(const HighsInt var) const {
  if (!hasInvert()) return false;
  return ds_->state().status[size_t(var)] != beers::lp::kVarBasic;
}

void BeersSimplex::basisSolve(const HighsLp& lp, HVector& vector,
                              const bool transpose) {
  const HighsInt m = lp.num_row_;
  std::vector<double> rhs(static_cast<size_t>(m)), out(static_cast<size_t>(m), 0.0);
  for (HighsInt i = 0; i < m; ++i) rhs[size_t(i)] = vector.array[size_t(i)];
  vector.clear();
  if (!hasInvert()) return;
  // The object's basis matrix has the logical column +e_i, the engine's
  // -e_i: B = B_engine D with D = -1 at the positions of basic logicals.
  const std::vector<int32_t>& head = ds_->basicHeader();
  const int n = ds_->numCol();
  if (transpose)
    for (HighsInt r = 0; r < m; ++r)
      if (head[size_t(r)] >= n) rhs[size_t(r)] = -rhs[size_t(r)];
  if (!ds_->basisSolve(rhs.data(), out.data(), transpose)) return;
  if (!transpose)
    for (HighsInt r = 0; r < m; ++r)
      if (head[size_t(r)] >= n) out[size_t(r)] = -out[size_t(r)];
  for (HighsInt i = 0; i < m; ++i)
    if (out[size_t(i)] != 0) {
      vector.array[size_t(i)] = out[size_t(i)];
      vector.index[size_t(vector.count++)] = i;
    }
}

void BeersSimplex::basisInverseRow(const HighsLp& lp, const HighsInt row,
                                   const double value, HVector& row_ep) {
  const HighsInt m = lp.num_row_;
  row_ep.clear();
  if (!hasInvert() || row < 0 || row >= m) return;
  std::vector<double> out(size_t(m), 0);
  if (!ds_->basisInverseRow(int(row), out.data())) return;
  const double sign =
      ds_->basicHeader()[size_t(row)] >= ds_->numCol() ? -value : value;
  for (HighsInt i = 0; i < m; ++i)
    if (out[size_t(i)] != 0) {
      row_ep.array[size_t(i)] = sign * out[size_t(i)];
      row_ep.index[size_t(row_ep.count++)] = i;
    }
}

void BeersSimplex::dualRaySparse(const HighsLp& lp, HVector& row_ep) {
  const HighsInt m = lp.num_row_;
  row_ep.clear();
  if (dual_ray_.value.size() != size_t(m)) return;
  for (HighsInt i = 0; i < m; ++i)
    if (dual_ray_.value[size_t(i)] != 0) {
      row_ep.array[size_t(i)] = dual_ray_.value[size_t(i)];
      row_ep.index[size_t(row_ep.count++)] = i;
    }
}

double BeersSimplex::basisCondition(const HighsLp& lp, const bool exact,
                                    const bool /*report*/) const {
  if (!hasInvert()) return kHighsInf;
  beers::lp::DualSimplex& ds = *ds_;
  const int m = int(lp.num_row_), n = int(lp.num_col_);
  if (m == 0) return 1;
  const std::vector<int32_t>& head = ds.basicHeader();
  // ||B||_1 of the object's basis matrix (logical columns +e_i)
  double norm_b = 0;
  for (int r = 0; r < m; ++r) {
    const int v = head[size_t(r)];
    double c_norm = 0;
    if (v < n)
      for (HighsInt e = lp.a_matrix_.start_[v]; e < lp.a_matrix_.start_[v + 1];
           ++e)
        c_norm += std::fabs(lp.a_matrix_.value_[size_t(e)]);
    else
      c_norm = 1;
    norm_b = std::max(norm_b, c_norm);
  }
  const size_t dim = static_cast<size_t>(m);
  std::vector<double> x(dim), y(dim), z(dim), w(dim);
  if (exact) {
    // ||B^-1||_1: the largest column sum (signs do not matter)
    double norm_binv = 0;
    for (int r = 0; r < m; ++r) {
      std::fill(x.begin(), x.end(), 0.0);
      x[size_t(r)] = 1;
      if (!ds.basisSolve(x.data(), y.data(), false)) return kHighsInf;
      double c_norm = 0;
      for (int i = 0; i < m; ++i) c_norm += std::fabs(y[size_t(i)]);
      norm_binv = std::max(norm_binv, c_norm);
    }
    return norm_binv * norm_b;
  }
  // Hager's estimate of ||B^-1||_1, as the built-in computes it
  std::fill(x.begin(), x.end(), 1.0 / m);
  double norm_binv = 0;
  for (int pass = 1; pass <= 5; ++pass) {
    if (!ds.basisSolve(x.data(), y.data(), false)) return kHighsInf;
    for (int r = 0; r < m; ++r)
      w[size_t(r)] = y[size_t(r)] > 0 ? 1.0 : y[size_t(r)] < 0 ? -1.0 : 0.0;
    if (!ds.basisSolve(w.data(), z.data(), true)) return kHighsInf;
    double norm_z = 0, ztx = 0;
    int argmax = 0;
    norm_binv = 0;
    for (int r = 0; r < m; ++r) {
      const double a = std::fabs(z[size_t(r)]);
      if (a > norm_z) {
        norm_z = a;
        argmax = r;
      }
      ztx += z[size_t(r)] * x[size_t(r)];
      norm_binv += std::fabs(y[size_t(r)]);
    }
    if (norm_z <= ztx) break;
    std::fill(x.begin(), x.end(), 0.0);
    x[size_t(argmax)] = 1;
  }
  return norm_binv * norm_b;
}

void BeersSimplex::clearRayRecords() {
  dual_ray_.clear();
  primal_ray_.clear();
}

bool BeersSimplex::hasIterateToGet() const { return has_saved_; }

void BeersSimplex::putIterate() {
  if (!hasInvert()) return;
  if (!saved_) saved_.reset(new beers::lp::Checkpoint);
  ds_->checkpoint(*saved_);
  ds_->getBasis(saved_basis_);
  saved_generation_ = ds_->generation();
  has_saved_ = true;
}

HighsStatus BeersSimplex::getIterate(HighsLp& lp, HighsBasis& basis) {
  if (!has_saved_) return HighsStatus::kError;
  const bool same_lp = ds_ && !stale_ && !foreign_ && loaded_lp_ == &lp &&
                       ds_->generation() == saved_generation_;
  if (same_lp && ds_->activate(*saved_)) {
    state_ok_ = true;
    basis_replaced_ = false;
    dirty_.clear();
    // Bounds and costs may have been edited since the iterate was put:
    // the next solve compares them all with the state.
    log_complete_ = false;
    engineBasis(basis);
  } else {
    state_ok_ = false;
    fromLpBasis(saved_basis_, basis);
  }
  basis.valid = true;
  basis.alien = false;
  basis.useful = true;
  basis.was_alien = false;
  basis.debug_origin_name = "Beers LP simplex iterate";
  return HighsStatus::kOk;
}

HighsStatus BeersSimplex::ranging(HighsLpSolverObject& solver_object,
                                  HighsRanging& /*ranging*/) {
  highsLogUser(solver_object.options_.log_options, HighsLogType::kError,
               "Ranging is not available with bilevel_simplex_solver = "
               "beers-lp\n");
  return HighsStatus::kError;
}

void BeersSimplex::reportStats(FILE* file) const {
  if (file)
    std::fprintf(file, "Simplex statistics: not available with "
                       "bilevel_simplex_solver = beers-lp\n");
}

bool BeersSimplex::retainedDataOk(const HighsLp& /*lp*/) const { return true; }

bool BeersSimplex::factorRowCompatible(const HighsInt num_row) const {
  return !hasInvert() || ds_->numRow() == int(num_row);
}

// The factory the object builds its simplex solver with under
// bilevel_simplex_solver = beers-lp (registered by LpSolverFactory.cpp).
BeersSimplexSolver* createBeersSimplex() { return new BeersSimplex(); }
