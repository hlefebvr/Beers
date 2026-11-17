/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "UpstreamBackend.h"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <type_traits>
#include <utility>

#include "parallel/HighsTaskExecutor.h"
#include "simplex/SimplexConst.h"

static_assert(sizeof(LpBasisStatus) == sizeof(HighsBasisStatus),
              "LpBasisStatus must have HighsBasisStatus's size");
static_assert(static_cast<int>(LpBasisStatus::kLower) ==
                      static_cast<int>(HighsBasisStatus::kLower) &&
                  static_cast<int>(LpBasisStatus::kBasic) ==
                      static_cast<int>(HighsBasisStatus::kBasic) &&
                  static_cast<int>(LpBasisStatus::kUpper) ==
                      static_cast<int>(HighsBasisStatus::kUpper) &&
                  static_cast<int>(LpBasisStatus::kZero) ==
                      static_cast<int>(HighsBasisStatus::kZero) &&
                  static_cast<int>(LpBasisStatus::kNonbasic) ==
                      static_cast<int>(HighsBasisStatus::kNonbasic),
              "LpBasisStatus must mirror HighsBasisStatus");
static_assert(sizeof(LpIndex) <= sizeof(HighsInt),
              "LpIndex must not be wider than HighsInt");

namespace lp_iface_upstream {

const double kWorkQuantum = 100000.0;

const bool kSameIndex = std::is_same<LpIndex, HighsInt>::value;

const std::string& toggleString(LpToggle toggle) {
  return toggle == LpToggle::kOn ? kHighsOnString : kHighsOffString;
}

LpSolutionStatus solutionStatusFromHighs(HighsInt status) {
  if (status == kSolutionStatusFeasible) return LpSolutionStatus::kFeasible;
  if (status == kSolutionStatusInfeasible) return LpSolutionStatus::kInfeasible;
  return LpSolutionStatus::kNone;
}

ObjSense senseToHighs(LpSense sense) {
  return sense == LpSense::kMaximize ? ObjSense::kMaximize
                                     : ObjSense::kMinimize;
}

LpSense senseFromHighs(ObjSense sense) {
  return sense == ObjSense::kMaximize ? LpSense::kMaximize : LpSense::kMinimize;
}

HighsInt countToHighs(LpCount count) {
  return count >= static_cast<LpCount>(kHighsIInf)
             ? kHighsIInf
             : static_cast<HighsInt>(count);
}

bool boundsValid(const HighsLp& lp) {
  const LpIndex n = static_cast<LpIndex>(lp.col_lower_.size());
  const LpIndex m = static_cast<LpIndex>(lp.row_lower_.size());
  return n == static_cast<LpIndex>(lp.col_upper_.size()) &&
         m == static_cast<LpIndex>(lp.row_upper_.size()) &&
         lpBoundsValid(n, lp.col_lower_.data(), lp.col_upper_.data()) &&
         lpBoundsValid(m, lp.row_lower_.data(), lp.row_upper_.data());
}

bool hasNonContinuous(const HighsLp& lp) {
  for (size_t j = 0; j < lp.integrality_.size(); j++)
    if (lp.integrality_[j] != HighsVarType::kContinuous) return true;
  return false;
}

void prepareDense(LpIndex dim, LpSparseVector& v) {
  if (v.dim != dim || static_cast<LpIndex>(v.array.size()) != dim)
    v.setup(dim);
  else
    v.clear();
}

void copySparse(const HVector& from, LpIndex dim, double sign,
                LpSparseVector& to) {
  prepareDense(dim, to);
  for (HighsInt k = 0; k < from.count; k++) {
    const HighsInt i = from.index[k];
    to.index[k] = static_cast<LpIndex>(i);
    to.array[i] = sign * from.array[i];
  }
  to.count = static_cast<LpIndex>(from.count);
}

template <typename To, typename From>
void convertVector(const std::vector<From>& from, std::vector<To>& to) {
  to.resize(from.size());
  for (size_t k = 0; k < from.size(); k++) to[k] = static_cast<To>(from[k]);
}

void takeIndices(std::vector<LpIndex>&& from, std::vector<HighsInt>& to,
                 std::true_type) {
  to.swap(reinterpret_cast<std::vector<HighsInt>&>(from));
}
void takeIndices(std::vector<LpIndex>&& from, std::vector<HighsInt>& to,
                 std::false_type) {
  convertVector(from, to);
}

}  // namespace lp_iface_upstream

LpStatus UpstreamBackend::statusFromHighs(HighsModelStatus model_status) {
  switch (model_status) {
    case HighsModelStatus::kNotset:
      return LpStatus::kNotSolved;
    case HighsModelStatus::kOptimal:
      return LpStatus::kOptimal;
    case HighsModelStatus::kModelEmpty:
      return LpStatus::kUnknown;
    case HighsModelStatus::kInfeasible:
      return LpStatus::kInfeasible;
    case HighsModelStatus::kUnbounded:
      return LpStatus::kUnbounded;
    case HighsModelStatus::kUnboundedOrInfeasible:
      return LpStatus::kUnboundedOrInfeasible;
    case HighsModelStatus::kObjectiveBound:
      return LpStatus::kObjectiveCutoff;
    case HighsModelStatus::kIterationLimit:
      return LpStatus::kIterationLimit;
    case HighsModelStatus::kTimeLimit:
      return LpStatus::kTimeLimit;
    case HighsModelStatus::kInterrupt:
    case HighsModelStatus::kHighsInterrupt:
      return LpStatus::kInterrupted;
    case HighsModelStatus::kUnknown:
    case HighsModelStatus::kObjectiveTarget:
      return LpStatus::kUnknown;
    case HighsModelStatus::kLoadError:
    case HighsModelStatus::kModelError:
    case HighsModelStatus::kPresolveError:
    case HighsModelStatus::kSolveError:
    case HighsModelStatus::kPostsolveError:
    case HighsModelStatus::kMemoryLimit:
    case HighsModelStatus::kSolutionLimit:
      return LpStatus::kError;
  }
  return LpStatus::kError;
}

LpReturn UpstreamBackend::returnFromHighs(HighsStatus status) {
  if (status == HighsStatus::kOk) return LpReturn::kOk;
  if (status == HighsStatus::kWarning) return LpReturn::kWarning;
  return LpReturn::kError;
}

const HighsInt* UpstreamBackend::highsIndex(
    const LpIndex* data, LpIndex num, std::vector<HighsInt>& buffer) const {
  if (!convert_index_ || data == nullptr)
    return reinterpret_cast<const HighsInt*>(data);
  buffer.resize(num > 0 ? num : 0);
  for (LpIndex k = 0; k < num; k++) buffer[k] = data[k];
  return buffer.data();
}

LpReturn UpstreamBackend::fromHighsLp(const HighsLp& from, LpModel& to) {
  if (lp_iface_upstream::hasNonContinuous(from)) return LpReturn::kError;
  const HighsSparseMatrix* matrix = &from.a_matrix_;
  HighsSparseMatrix colwise;
  if (!from.a_matrix_.isColwise()) {
    colwise = from.a_matrix_;
    colwise.num_col_ = from.num_col_;
    colwise.num_row_ = from.num_row_;
    colwise.ensureColwise();
    matrix = &colwise;
  }
  to.num_col = static_cast<LpIndex>(from.num_col_);
  to.num_row = static_cast<LpIndex>(from.num_row_);
  to.sense = lp_iface_upstream::senseFromHighs(from.sense_);
  to.offset = from.offset_;
  to.col_cost = from.col_cost_;
  to.col_lower = from.col_lower_;
  to.col_upper = from.col_upper_;
  to.row_lower = from.row_lower_;
  to.row_upper = from.row_upper_;
  lp_iface_upstream::convertVector(matrix->start_, to.a_start);
  if (to.a_start.empty()) to.a_start.assign(1, 0);
  lp_iface_upstream::convertVector(matrix->index_, to.a_index);
  to.a_value = matrix->value_;
  return LpReturn::kOk;
}

void UpstreamBackend::toHighsLp(const LpModel& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = lp_iface_upstream::senseToHighs(from.sense);
  to.offset_ = from.offset;
  to.col_cost_ = from.col_cost;
  to.col_lower_ = from.col_lower;
  to.col_upper_ = from.col_upper;
  to.row_lower_ = from.row_lower;
  to.row_upper_ = from.row_upper;
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  lp_iface_upstream::convertVector(from.a_start, to.a_matrix_.start_);
  lp_iface_upstream::convertVector(from.a_index, to.a_matrix_.index_);
  to.a_matrix_.value_ = from.a_value;
}

void UpstreamBackend::toHighsLp(LpModel&& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = lp_iface_upstream::senseToHighs(from.sense);
  to.offset_ = from.offset;
  to.col_cost_.swap(from.col_cost);
  to.col_lower_.swap(from.col_lower);
  to.col_upper_.swap(from.col_upper);
  to.row_lower_.swap(from.row_lower);
  to.row_upper_.swap(from.row_upper);
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  const std::integral_constant<bool, std::is_same<LpIndex, HighsInt>::value>
      same;
  lp_iface_upstream::takeIndices(std::move(from.a_start), to.a_matrix_.start_,
                                 same);
  lp_iface_upstream::takeIndices(std::move(from.a_index), to.a_matrix_.index_,
                                 same);
  to.a_matrix_.value_.swap(from.a_value);
  from.clear();
}

void UpstreamBackend::fromHighsBasis(const HighsBasis& from, LpBasis& to) {
  to.clear();
  to.valid = from.valid;
  to.exact = !from.alien;
  for (auto x : from.col_status)
    to.col_status.push_back(static_cast<LpBasisStatus>(x));
  for (auto x : from.row_status)
    to.row_status.push_back(static_cast<LpBasisStatus>(x));
}

void UpstreamBackend::toHighsBasis(const LpBasis& from, HighsBasis& to) {
  to.clear();
  to.valid = from.valid;
  to.alien = !from.exact;
  to.was_alien = !from.exact;
  for (auto x : from.col_status)
    to.col_status.push_back(static_cast<HighsBasisStatus>(x));
  for (auto x : from.row_status)
    to.row_status.push_back(static_cast<HighsBasisStatus>(x));
}

UpstreamBackend::UpstreamBackend()
    : convert_index_(!lp_iface_upstream::kSameIndex) {
  highs_.setOptionValue("output_flag", false);
  scratch_.setup(0);
}

UpstreamBackend::~UpstreamBackend() {}

LpSolveDefaults UpstreamBackend::solveDefaults() const {
  const HighsOptions& options = highs_.getOptions();
  LpSolveDefaults defaults;
  defaults.primal_feasibility_tolerance = options.primal_feasibility_tolerance;
  defaults.dual_feasibility_tolerance = options.dual_feasibility_tolerance;
  defaults.iteration_limit =
      options.simplex_iteration_limit >= kHighsIInf
          ? kLpCountInf
          : static_cast<LpCount>(options.simplex_iteration_limit);
  defaults.time_limit = options.time_limit;
  defaults.small_matrix_value = options.small_matrix_value;
  return defaults;
}

int UpstreamBackend::nativeStatusCode(LpStatus status) const {
  switch (status) {
    case LpStatus::kOptimal:
      return static_cast<int>(HighsModelStatus::kOptimal);
    case LpStatus::kInfeasible:
      return static_cast<int>(HighsModelStatus::kInfeasible);
    case LpStatus::kUnbounded:
      return static_cast<int>(HighsModelStatus::kUnbounded);
    case LpStatus::kObjectiveCutoff:
      return static_cast<int>(HighsModelStatus::kObjectiveBound);
    case LpStatus::kIterationLimit:
      return static_cast<int>(HighsModelStatus::kIterationLimit);
    case LpStatus::kTimeLimit:
      return static_cast<int>(HighsModelStatus::kTimeLimit);
    default:
      return -1;
  }
}

uint32_t UpstreamBackend::capabilities() const {
  return kLpCapabilityFarkasRay | kLpCapabilityTableau |
         kLpCapabilityPrimalSimplex | kLpCapabilityBarrier |
         kLpCapabilityCrossover | kLpCapabilityPrimalStart;
}

std::unique_ptr<LpSolverInterface> UpstreamBackend::clone() const {
  UpstreamBackend* copy = new UpstreamBackend();
  copy->highs_.setOptionValue("output_flag", false);
  copy->highs_.passOptions(highs_.getOptions());
  copy->highs_.passModel(highs_.getLp());
  copy->highs_.setBasis(highs_.getBasis());
  copy->settings_ = settings_;
  copy->convert_index_ = convert_index_;
  copy->recountCrossed();
  return std::unique_ptr<LpSolverInterface>(copy);
}

LpReturn UpstreamBackend::configure(const LpSettings& settings) {
  if (settings.method == LpMethod::kFirstOrder) return LpReturn::kError;
  settings_ = settings;
  HighsStatus status = HighsStatus::kOk;
  if (settings.primal_feasibility_tolerance >= 0)
    status = worseStatus(
        status, highs_.setOptionValue("primal_feasibility_tolerance",
                                      settings.primal_feasibility_tolerance));
  if (settings.dual_feasibility_tolerance >= 0)
    status = worseStatus(
        status, highs_.setOptionValue("dual_feasibility_tolerance",
                                      settings.dual_feasibility_tolerance));
  if (settings.random_seed >= 0)
    status = worseStatus(
        status,
        highs_.setOptionValue("random_seed", HighsInt{settings.random_seed}));
  if (settings.output != LpToggle::kDefault)
    status = worseStatus(
        status,
        highs_.setOptionValue("output_flag", settings.output == LpToggle::kOn));
  if (settings.presolve != LpToggle::kDefault)
    status = worseStatus(
        status,
        highs_.setOptionValue(
            "presolve", lp_iface_upstream::toggleString(settings.presolve)));
  if (settings.parallel != LpToggle::kDefault)
    status = worseStatus(
        status,
        highs_.setOptionValue(
            "parallel", lp_iface_upstream::toggleString(settings.parallel)));
  if (settings.iteration_limit >= 0)
    status = worseStatus(
        status, highs_.setOptionValue(
                    "simplex_iteration_limit",
                    lp_iface_upstream::countToHighs(settings.iteration_limit)));
  switch (settings.method) {
    case LpMethod::kDefault:
      break;
    case LpMethod::kDualSimplex:
      status =
          worseStatus(status, highs_.setOptionValue("solver", kSimplexString));
      status = worseStatus(
          status, highs_.setOptionValue("simplex_strategy",
                                        HighsInt{kSimplexStrategyDual}));
      break;
    case LpMethod::kPrimalSimplex:
      status =
          worseStatus(status, highs_.setOptionValue("solver", kSimplexString));
      status = worseStatus(
          status, highs_.setOptionValue("simplex_strategy",
                                        HighsInt{kSimplexStrategyPrimal}));
      break;
    case LpMethod::kBarrier:
      status = worseStatus(status, highs_.setOptionValue("solver", kIpmString));
      break;
    case LpMethod::kFirstOrder:
      status =
          worseStatus(status, highs_.setOptionValue("solver", kPdlpString));
      break;
  }
  return mutationResult(status);
}

LpMethod UpstreamBackend::effectiveMethod(LpMethod method) const {
  const HighsOptions& options = highs_.getOptions();
  if (options.icrash) return LpMethod::kDefault;
  if (options.run_centring) return LpMethod::kBarrier;
  if (method != LpMethod::kDefault) return method;
  const std::string& solver = options.solver;
  if (solver == kSimplexString || solver == kHighsChooseString)
    return options.simplex_strategy == kSimplexStrategyPrimal
               ? LpMethod::kPrimalSimplex
               : LpMethod::kDualSimplex;
  if (solver == kIpmString || solver == kIpxString || solver == kHipoString)
    return LpMethod::kBarrier;
  if (solver == kPdlpString) return LpMethod::kFirstOrder;
  return LpMethod::kDefault;  // unknown: honours nothing
}

bool UpstreamBackend::honoursWorkLimit(LpMethod method, LpToggle) const {
  const LpMethod m = effectiveMethod(method);
  return m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex ||
         m == LpMethod::kBarrier;
}

bool UpstreamBackend::countsAllWork(LpMethod, LpToggle) const { return false; }

bool UpstreamBackend::honoursInterrupt(LpMethod method) const {
  const LpMethod m = effectiveMethod(method);
  return m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex ||
         m == LpMethod::kBarrier;
}

LpReturn UpstreamBackend::loadModel(const LpModel& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  HighsLp lp;
  toHighsLp(model, lp);
  dropEmulatedIterate();
  const LpReturn status = mutationResult(highs_.passModel(std::move(lp)));
  recountCrossed();
  return status;
}

LpReturn UpstreamBackend::loadModel(LpModel&& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  HighsLp lp;
  if (convert_index_ && lp_iface_upstream::kSameIndex) {
    toHighsLp(static_cast<const LpModel&>(model), lp);
    model.clear();
  } else {
    toHighsLp(std::move(model), lp);
  }
  dropEmulatedIterate();
  const LpReturn status = mutationResult(highs_.passModel(std::move(lp)));
  recountCrossed();
  return status;
}

LpIndex UpstreamBackend::numCols() const {
  return static_cast<LpIndex>(highs_.getLp().num_col_);
}

LpIndex UpstreamBackend::numRows() const {
  return static_cast<LpIndex>(highs_.getLp().num_row_);
}

LpSense UpstreamBackend::objectiveSense() const {
  return lp_iface_upstream::senseFromHighs(highs_.getLp().sense_);
}

double UpstreamBackend::objectiveOffset() const {
  return highs_.getLp().offset_;
}

LpReturn UpstreamBackend::getColCosts(LpIndex from, LpIndex to,
                                      double* cost) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_col_ || (from <= to && cost == nullptr))
    return LpReturn::kError;
  for (LpIndex j = from; j <= to; j++) cost[j - from] = lp.col_cost_[j];
  return LpReturn::kOk;
}

LpReturn UpstreamBackend::getColBounds(LpIndex from, LpIndex to, double* lower,
                                       double* upper) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_col_) return LpReturn::kError;
  for (LpIndex j = from; j <= to; j++) {
    if (lower) lower[j - from] = lp.col_lower_[j];
    if (upper) upper[j - from] = lp.col_upper_[j];
  }
  return LpReturn::kOk;
}

LpReturn UpstreamBackend::getRowBounds(LpIndex from, LpIndex to, double* lower,
                                       double* upper) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_row_) return LpReturn::kError;
  for (LpIndex i = from; i <= to; i++) {
    if (lower) lower[i - from] = lp.row_lower_[i];
    if (upper) upper[i - from] = lp.row_upper_[i];
  }
  return LpReturn::kOk;
}

LpReturn UpstreamBackend::getColumn(LpIndex col, std::vector<LpIndex>& index,
                                    std::vector<double>& value) const {
  const HighsLp& lp = highs_.getLp();
  index.clear();
  value.clear();
  if (col < 0 || col >= lp.num_col_) return LpReturn::kError;
  const HighsSparseMatrix& a = lp.a_matrix_;
  if (a.isColwise()) {
    for (HighsInt el = a.start_[col]; el < a.start_[col + 1]; el++) {
      index.push_back(static_cast<LpIndex>(a.index_[el]));
      value.push_back(a.value_[el]);
    }
  } else {
    for (HighsInt i = 0; i < lp.num_row_; i++)
      for (HighsInt el = a.start_[i]; el < a.start_[i + 1]; el++)
        if (a.index_[el] == col) {
          index.push_back(static_cast<LpIndex>(i));
          value.push_back(a.value_[el]);
        }
  }
  return LpReturn::kOk;
}

LpReturn UpstreamBackend::getRow(LpIndex row, std::vector<LpIndex>& index,
                                 std::vector<double>& value) const {
  const HighsLp& lp = highs_.getLp();
  index.clear();
  value.clear();
  if (row < 0 || row >= lp.num_row_) return LpReturn::kError;
  const HighsSparseMatrix& a = lp.a_matrix_;
  if (a.isColwise()) {
    for (HighsInt j = 0; j < lp.num_col_; j++)
      for (HighsInt el = a.start_[j]; el < a.start_[j + 1]; el++)
        if (a.index_[el] == row) {
          index.push_back(static_cast<LpIndex>(j));
          value.push_back(a.value_[el]);
        }
  } else {
    for (HighsInt el = a.start_[row]; el < a.start_[row + 1]; el++) {
      index.push_back(static_cast<LpIndex>(a.index_[el]));
      value.push_back(a.value_[el]);
    }
  }
  return LpReturn::kOk;
}

LpCount UpstreamBackend::numNonzeros() const {
  return static_cast<LpCount>(highs_.getLp().a_matrix_.numNz());
}

const double* UpstreamBackend::colCostData() const {
  return highs_.getLp().col_cost_.data();
}

const double* UpstreamBackend::colLowerData() const {
  return highs_.getLp().col_lower_.data();
}

const double* UpstreamBackend::colUpperData() const {
  return highs_.getLp().col_upper_.data();
}

const double* UpstreamBackend::rowLowerData() const {
  return highs_.getLp().row_lower_.data();
}

const double* UpstreamBackend::rowUpperData() const {
  return highs_.getLp().row_upper_.data();
}

bool UpstreamBackend::colwiseMatrixData(const LpIndex*& start,
                                        const LpIndex*& index,
                                        const double*& value) const {
  const HighsSparseMatrix& a = highs_.getLp().a_matrix_;
  if (!a.isColwise()) {
    LpModel copy;
    if (fromHighsLp(highs_.getLp(), copy) != LpReturn::kOk) return false;
    matrix_start_scratch_.swap(copy.a_start);
    matrix_index_scratch_.swap(copy.a_index);
    matrix_value_scratch_.swap(copy.a_value);
    start = matrix_start_scratch_.data();
    index = matrix_index_scratch_.data();
    value = matrix_value_scratch_.data();
    return true;
  }
  if (!convert_index_) {
    start = reinterpret_cast<const LpIndex*>(a.start_.data());
    index = reinterpret_cast<const LpIndex*>(a.index_.data());
  } else {
    lp_iface_upstream::convertVector(a.start_, matrix_start_scratch_);
    lp_iface_upstream::convertVector(a.index_, matrix_index_scratch_);
    start = matrix_start_scratch_.data();
    index = matrix_index_scratch_.data();
  }
  value = a.value_.data();
  return true;
}

LpReturn UpstreamBackend::getModel(LpModel& model) const {
  model.clear();
  return fromHighsLp(highs_.getLp(), model);
}

LpReturn UpstreamBackend::changeObjectiveSense(LpSense sense) {
  return mutationResult(
      highs_.changeObjectiveSense(lp_iface_upstream::senseToHighs(sense)));
}

LpReturn UpstreamBackend::changeObjectiveOffset(double offset) {
  return mutationResult(highs_.changeObjectiveOffset(offset));
}

LpReturn UpstreamBackend::changeColCosts(LpIndex num, const LpIndex* cols,
                                         const double* cost) {
  return mutationResult(
      highs_.changeColsCost(num, highsIndex(cols, num, index_scratch_), cost));
}

LpReturn UpstreamBackend::changeColCostsRange(LpIndex from, LpIndex to,
                                              const double* cost) {
  return mutationResult(
      highs_.changeColsCost(HighsInt{from}, HighsInt{to}, cost));
}

HighsInt UpstreamBackend::crossedAmong(bool cols, LpIndex num,
                                       const LpIndex* set) const {
  const HighsLp& lp = highs_.getLp();
  const std::vector<double>& lo = cols ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& up = cols ? lp.col_upper_ : lp.row_upper_;
  const LpIndex size = static_cast<LpIndex>(lo.size());
  HighsInt count = 0;
  for (LpIndex k = 0; k < num; k++) {
    const LpIndex i = set[k];
    if (i >= 0 && i < size && lo[i] > up[i]) count++;
  }
  return count;
}

HighsInt UpstreamBackend::crossedInRange(bool cols, LpIndex from,
                                         LpIndex to) const {
  const HighsLp& lp = highs_.getLp();
  const std::vector<double>& lo = cols ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& up = cols ? lp.col_upper_ : lp.row_upper_;
  const LpIndex size = static_cast<LpIndex>(lo.size());
  HighsInt count = 0;
  for (LpIndex i = std::max(from, LpIndex{0}); i <= to && i < size; i++)
    if (lo[i] > up[i]) count++;
  return count;
}

void UpstreamBackend::recountCrossed() {
  num_crossed_ = crossedInRange(true, 0, numCols() - 1) +
                 crossedInRange(false, 0, numRows() - 1);
}

LpReturn UpstreamBackend::changeColBounds(LpIndex num, const LpIndex* cols,
                                          const double* lower,
                                          const double* upper) {
  const HighsInt before = crossedAmong(true, num, cols);
  const LpReturn status = mutationResult(highs_.changeColsBounds(
      num, highsIndex(cols, num, index_scratch_), lower, upper));
  num_crossed_ += crossedAmong(true, num, cols) - before;
  return status;
}

LpReturn UpstreamBackend::changeColBoundsRange(LpIndex from, LpIndex to,
                                               const double* lower,
                                               const double* upper) {
  const HighsInt before = crossedInRange(true, from, to);
  const LpReturn status = mutationResult(
      highs_.changeColsBounds(HighsInt{from}, HighsInt{to}, lower, upper));
  num_crossed_ += crossedInRange(true, from, to) - before;
  return status;
}

LpReturn UpstreamBackend::changeRowBounds(LpIndex num, const LpIndex* rows,
                                          const double* lower,
                                          const double* upper) {
  const HighsInt before = crossedAmong(false, num, rows);
  const LpReturn status = mutationResult(highs_.changeRowsBounds(
      num, highsIndex(rows, num, index_scratch_), lower, upper));
  num_crossed_ += crossedAmong(false, num, rows) - before;
  return status;
}

LpReturn UpstreamBackend::changeRowBoundsRange(LpIndex from, LpIndex to,
                                               const double* lower,
                                               const double* upper) {
  const HighsInt before = crossedInRange(false, from, to);
  const LpReturn status = mutationResult(
      highs_.changeRowsBounds(HighsInt{from}, HighsInt{to}, lower, upper));
  num_crossed_ += crossedInRange(false, from, to) - before;
  return status;
}

LpReturn UpstreamBackend::changeCoefficient(LpIndex row, LpIndex col,
                                            double value) {
  dropEmulatedIterate();
  return mutationResult(highs_.changeCoeff(row, col, value));
}

LpReturn UpstreamBackend::addRows(LpIndex num, const double* lower,
                                  const double* upper, LpIndex num_nz,
                                  const LpIndex* start, const LpIndex* index,
                                  const double* value) {
  if (!validAddVectors(num, num_nz, start, index, value, numCols()))
    return LpReturn::kError;
  dropEmulatedIterate();
  const LpIndex m0 = numRows();
  const LpReturn status = mutationResult(highs_.addRows(
      num, lower, upper, num_nz, highsIndex(start, num, index_scratch_),
      highsIndex(index, num_nz, index_scratch2_), value));
  num_crossed_ += crossedInRange(false, m0, numRows() - 1);
  return status;
}

LpReturn UpstreamBackend::addCols(LpIndex num, const double* cost,
                                  const double* lower, const double* upper,
                                  LpIndex num_nz, const LpIndex* start,
                                  const LpIndex* index, const double* value) {
  if (!validAddVectors(num, num_nz, start, index, value, numRows()))
    return LpReturn::kError;
  dropEmulatedIterate();
  const LpIndex n0 = numCols();
  const LpReturn status = mutationResult(highs_.addCols(
      num, cost, lower, upper, num_nz, highsIndex(start, num, index_scratch_),
      highsIndex(index, num_nz, index_scratch2_), value));
  num_crossed_ += crossedInRange(true, n0, numCols() - 1);
  return status;
}

LpReturn UpstreamBackend::deleteRowsRange(LpIndex from, LpIndex to) {
  dropEmulatedIterate();
  const LpReturn status =
      mutationResult(highs_.deleteRows(HighsInt{from}, HighsInt{to}));
  if (num_crossed_ > 0) recountCrossed();
  return status;
}

LpReturn UpstreamBackend::deleteRowsMask(LpIndex* mask) {
  dropEmulatedIterate();
  struct Recount {
    UpstreamBackend& self;
    ~Recount() {
      if (self.num_crossed_ > 0) self.recountCrossed();
    }
  } recount{*this};
  if (!convert_index_)
    return mutationResult(highs_.deleteRows(reinterpret_cast<HighsInt*>(mask)));
  const LpIndex num = numRows();
  lp_iface_upstream::convertVector(std::vector<LpIndex>(mask, mask + num),
                                   index_scratch_);
  const HighsStatus status = highs_.deleteRows(index_scratch_.data());
  for (LpIndex i = 0; i < num; i++)
    mask[i] = static_cast<LpIndex>(index_scratch_[i]);
  return mutationResult(status);
}

LpReturn UpstreamBackend::deleteColsRange(LpIndex from, LpIndex to) {
  dropEmulatedIterate();
  const LpReturn status =
      mutationResult(highs_.deleteCols(HighsInt{from}, HighsInt{to}));
  if (num_crossed_ > 0) recountCrossed();
  return status;
}

LpReturn UpstreamBackend::deleteColsMask(LpIndex* mask) {
  dropEmulatedIterate();
  struct Recount {
    UpstreamBackend& self;
    ~Recount() {
      if (self.num_crossed_ > 0) self.recountCrossed();
    }
  } recount{*this};
  if (!convert_index_)
    return mutationResult(highs_.deleteCols(reinterpret_cast<HighsInt*>(mask)));
  const LpIndex num = numCols();
  lp_iface_upstream::convertVector(std::vector<LpIndex>(mask, mask + num),
                                   index_scratch_);
  const HighsStatus status = highs_.deleteCols(index_scratch_.data());
  for (LpIndex j = 0; j < num; j++)
    mask[j] = static_cast<LpIndex>(index_scratch_[j]);
  return mutationResult(status);
}

LpReturn UpstreamBackend::getBasis(LpBasis& basis) const {
  fromHighsBasis(highs_.getBasis(), basis);
  return LpReturn::kOk;
}

LpReturn UpstreamBackend::setBasis(const LpBasis& basis) {
  toHighsBasis(basis, basis_scratch_);
  return mutationResult(highs_.setBasis(basis_scratch_));
}

bool UpstreamBackend::basisValid() const { return highs_.getBasis().valid; }

LpBasisStatus UpstreamBackend::colBasisStatus(LpIndex col) const {
  return static_cast<LpBasisStatus>(highs_.getBasis().col_status[col]);
}

LpBasisStatus UpstreamBackend::rowBasisStatus(LpIndex row) const {
  return static_cast<LpBasisStatus>(highs_.getBasis().row_status[row]);
}

LpReturn UpstreamBackend::clearSolverState() {
  return mutationResult(highs_.clearSolver());
}

LpReturn UpstreamBackend::applyRequest(const LpSolveRequest& request,
                                       SavedOptions& saved) {
  const HighsOptions& options = highs_.getOptions();
  HighsStatus status = HighsStatus::kOk;
  saved.time_limit_set = false;
  saved.objective_bound_set = false;
  saved.simplex_iteration_limit_set = false;
  saved.ipm_iteration_limit_set = false;
  saved.simplex_strategy_set = false;
  saved.solver_set = false;
  saved.presolve_set = false;
  saved.run_crossover_set = false;

  if (request.time_limit < kLpInf) {
    saved.time_limit = options.time_limit;
    saved.time_limit_set = true;
    highs_.setOptionValue(
        "time_limit", std::max(highs_.getRunTime() + request.time_limit, 0.0));
  }
  if (request.objective_cutoff < kLpInf) {
    saved.objective_bound = options.objective_bound;
    saved.objective_bound_set = true;
    highs_.setOptionValue("objective_bound", request.objective_cutoff);
  }
  if (request.iteration_limit < kLpCountInf) {
    saved.simplex_iteration_limit = options.simplex_iteration_limit;
    saved.simplex_iteration_limit_set = true;
    status = worseStatus(
        status, highs_.setOptionValue(
                    "simplex_iteration_limit",
                    lp_iface_upstream::countToHighs(request.iteration_limit)));
  }
  if (request.ipm_iteration_limit < kLpCountInf) {
    saved.ipm_iteration_limit = options.ipm_iteration_limit;
    saved.ipm_iteration_limit_set = true;
    status = worseStatus(
        status, highs_.setOptionValue("ipm_iteration_limit",
                                      lp_iface_upstream::countToHighs(
                                          request.ipm_iteration_limit)));
  }
  if (request.presolve != LpToggle::kDefault) {
    saved.presolve = options.presolve;
    saved.presolve_set = true;
    status = worseStatus(
        status,
        highs_.setOptionValue(
            "presolve", lp_iface_upstream::toggleString(request.presolve)));
  }
  if (request.crossover != LpToggle::kDefault) {
    saved.run_crossover = options.run_crossover;
    saved.run_crossover_set = true;
    status = worseStatus(
        status, highs_.setOptionValue(
                    "run_crossover",
                    lp_iface_upstream::toggleString(request.crossover)));
  }
  if (request.method != LpMethod::kDefault) {
    saved.solver = options.solver;
    saved.solver_set = true;
    switch (request.method) {
      case LpMethod::kDefault:
        break;
      case LpMethod::kDualSimplex:
      case LpMethod::kPrimalSimplex: {
        highs_.setOptionValue("solver", kSimplexString);
        const HighsInt strategy = request.method == LpMethod::kDualSimplex
                                      ? kSimplexStrategyDual
                                      : kSimplexStrategyPrimal;
        if (options.simplex_strategy != strategy) {
          saved.simplex_strategy = options.simplex_strategy;
          saved.simplex_strategy_set = true;
          status = worseStatus(
              status, highs_.setOptionValue("simplex_strategy", strategy));
        }
        break;
      }
      case LpMethod::kBarrier:
        highs_.setOptionValue("solver", kIpmString);
        break;
      case LpMethod::kFirstOrder:
        highs_.setOptionValue("solver", kPdlpString);
        break;
    }
  }
  if (settings_.threads == LpThreads::kSerial ||
      settings_.threads == LpThreads::kInherit) {
    // Serial LP work must remain compatible with the pristine scheduler
    // already attached to this thread (possibly created by a two-thread LP).
    // These are upstream accessors; no fork scheduler state crosses the DSO.
    //
    // kInherit means the same scheduler, with the parallel toggle left as
    // configured.  The fork's scheduler, which the tuned backend inherits,
    // is out of reach here; upstream's default threads=0 would start an
    // automatic-width ((hardware_concurrency + 1) / 2) pristine scheduler on
    // the first solve of each thread, whatever the caller's thread budget,
    // and refuse every later threads=1 LP on that thread.  As on CPLEX, the
    // backend's own automatic count is not inherited: one thread unless a
    // kFixed policy (here or earlier on this thread) chose more.
    const auto* attached = HighsTaskExecutor::getThisWorkerDeque();
    const HighsInt threads = attached ? attached->getNumWorkers() : 1;
    status = worseStatus(status, highs_.setOptionValue("threads", threads));
    if (settings_.threads == LpThreads::kSerial)
      status = worseStatus(status,
                           highs_.setOptionValue("parallel", kHighsOffString));
  } else if (settings_.threads == LpThreads::kFixed) {
    status = worseStatus(
        status,
        highs_.setOptionValue("threads", HighsInt{settings_.num_threads}));
  }
  return returnFromHighs(status);
}

void UpstreamBackend::restoreRequest(const SavedOptions& saved) {
  if (saved.time_limit_set)
    highs_.setOptionValue("time_limit", saved.time_limit);
  if (saved.objective_bound_set)
    highs_.setOptionValue("objective_bound", saved.objective_bound);
  if (saved.simplex_iteration_limit_set)
    highs_.setOptionValue("simplex_iteration_limit",
                          saved.simplex_iteration_limit);
  if (saved.ipm_iteration_limit_set)
    highs_.setOptionValue("ipm_iteration_limit", saved.ipm_iteration_limit);
  if (saved.presolve_set) highs_.setOptionValue("presolve", saved.presolve);
  if (saved.run_crossover_set)
    highs_.setOptionValue("run_crossover", saved.run_crossover);
  if (saved.simplex_strategy_set)
    highs_.setOptionValue("simplex_strategy", saved.simplex_strategy);
  if (saved.solver_set) highs_.setOptionValue("solver", saved.solver);
}

// Public upstream callbacks give deterministic iteration counts and IPM inner
// polls. No upstream source or HEkk synthetic-tick instrumentation is changed.
void UpstreamBackend::armCallback(const LpSolveRequest& request, double stop) {
  interrupt_ = request.interrupt;
  work_stop_ = stop;
  seen_simplex_ = 0;
  seen_ipm_ = 0;
  work_stop_fired_ = false;
  interrupt_fired_ = false;
  if (!callback_installed_) {
    highs_.setCallback(
        [this](int kind, const std::string&, const HighsCallbackOutput* output,
               HighsCallbackInput* input, void*) {
          if (kind == kCallbackSimplexInterrupt)
            observeSimplex(output->simplex_iteration_count);
          else if (kind == kCallbackIpmInterrupt)
            observeIpm(output->ipm_iteration_count);
          interrupt_fired_ =
              interrupt_ && interrupt_->load(std::memory_order_relaxed);
          work_stop_fired_ = nativeEffort() >= work_stop_;
          input->user_interrupt = interrupt_fired_ || work_stop_fired_;
        },
        nullptr);
    callback_installed_ = true;
  }
  highs_.startCallback(kCallbackSimplexInterrupt);
  highs_.startCallback(kCallbackIpmInterrupt);
  callback_started_ = true;
}

void UpstreamBackend::observeSimplex(HighsInt iterations) {
  if (iterations > seen_simplex_) {
    native_effort_ +=
        lp_iface_upstream::kWorkQuantum * (iterations - seen_simplex_);
    seen_simplex_ = iterations;
  }
}

void UpstreamBackend::observeIpm(HighsInt iterations) {
  if (iterations < 0) {
    // IPX passes -1 from crossover, basis updates and inner linear solves.
    native_effort_ += lp_iface_upstream::kWorkQuantum;
  } else if (iterations > seen_ipm_) {
    native_effort_ +=
        20.0 * lp_iface_upstream::kWorkQuantum * (iterations - seen_ipm_);
    seen_ipm_ = iterations;
  }
}

LpReturn UpstreamBackend::mutationResult(HighsStatus status) {
  if (status != HighsStatus::kError) stopped_before_solve_ = false;
  return returnFromHighs(status);
}

LpReturn UpstreamBackend::stopBeforeSolve(LpStatus status,
                                          LpSolveResult& result) {
  result = LpSolveResult();
  result.status = status;
  result.call_status = LpReturn::kWarning;
  result.basis_valid = basisValid();
  result.simplex_iterations = result.ipm_iterations =
      result.crossover_iterations = 0;
  pre_solve_result_ = result;
  stopped_before_solve_ = true;
  return result.call_status;
}

void UpstreamBackend::disarmCallback() {
  if (!callback_started_) return;
  highs_.stopCallback(kCallbackSimplexInterrupt);
  highs_.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = false;
}

void UpstreamBackend::fillResult(HighsStatus call_status,
                                 LpSolveResult& result) const {
  const HighsModelStatus model_status = highs_.getModelStatus();
  const HighsInfo& info = highs_.getInfo();
  result.call_status = returnFromHighs(call_status);
  result.native_status = static_cast<int>(model_status);
  result.status = statusFromHighs(model_status);
  if (model_status == HighsModelStatus::kModelEmpty) {
    const HighsLp& lp = highs_.getLp();
    const double tol = highs_.getOptions().primal_feasibility_tolerance;
    result.status = LpStatus::kOptimal;
    for (HighsInt i = 0; i < lp.num_row_; i++)
      if (lp.row_lower_[i] > tol || lp.row_upper_[i] < -tol) {
        result.status = LpStatus::kInfeasible;
        break;
      }
  }
  if (((model_status == HighsModelStatus::kInterrupt ||
        model_status == HighsModelStatus::kHighsInterrupt) &&
       work_stop_fired_ && !interrupt_fired_) ||
      (model_status == HighsModelStatus::kIterationLimit &&
       ((proxy_simplex_cap_ &&
         info.simplex_iteration_count >= proxy_simplex_limit_) ||
        (proxy_ipm_cap_ && info.ipm_iteration_count >= proxy_ipm_limit_))))
    result.status = LpStatus::kWorkLimit;
  result.objective = info.objective_function_value;
  if (model_status == HighsModelStatus::kModelEmpty)
    result.objective = highs_.getLp().offset_;
  result.primal_status =
      lp_iface_upstream::solutionStatusFromHighs(info.primal_solution_status);
  result.dual_status =
      lp_iface_upstream::solutionStatusFromHighs(info.dual_solution_status);
  result.basis_valid = info.basis_validity == kBasisValidityValid;
  result.max_primal_infeasibility = info.max_primal_infeasibility;
  result.max_dual_infeasibility = info.max_dual_infeasibility;
  result.simplex_iterations = info.simplex_iteration_count;
  result.ipm_iterations = info.ipm_iteration_count;
  result.crossover_iterations = info.crossover_iteration_count;
  if (call_status == HighsStatus::kError) {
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
}

LpReturn UpstreamBackend::solveNative(const LpSolveRequest& request,
                                      double native_work_stop,
                                      LpSolveResult& result) {
  bool refuse = request.objective_cutoff < kLpInf &&
                highs_.getLp().sense_ == ObjSense::kMaximize;
  uint32_t needed = 0;
  if (request.method == LpMethod::kPrimalSimplex)
    needed = kLpCapabilityPrimalSimplex;
  else if (request.method == LpMethod::kBarrier)
    needed = kLpCapabilityBarrier;
  else if (request.method == LpMethod::kFirstOrder)
    needed = kLpCapabilityFirstOrder;
  if (request.crossover != LpToggle::kDefault) needed |= kLpCapabilityCrossover;
  if ((capabilities() & needed) != needed) refuse = true;
  if (refuse) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    return LpReturn::kError;
  }

  stopped_before_solve_ = false;
  proxy_simplex_cap_ = proxy_ipm_cap_ = false;
  if (request.interrupt && request.interrupt->load(std::memory_order_relaxed))
    return stopBeforeSolve(LpStatus::kInterrupted, result);
  const double remaining = native_work_stop - nativeEffort();
  if (remaining < lp_iface_upstream::kWorkQuantum) {
    // Consume a positive sub-quantum remainder without entering the solver.
    // This closes small outer budgets instead of repeatedly making no progress.
    if (remaining > 0) native_effort_ += remaining;
    return stopBeforeSolve(LpStatus::kWorkLimit, result);
  }
  // Every admitted solve, including presolved/error/0-pivot.
  native_effort_ += lp_iface_upstream::kWorkQuantum;

  struct RequestScope {
    UpstreamBackend& self;
    SavedOptions saved;
    explicit RequestScope(UpstreamBackend& backend) : self(backend) {}
    ~RequestScope() {
      self.disarmCallback();
      self.restoreRequest(saved);
      self.interrupt_ = nullptr;
      self.work_stop_ = kLpInf;
    }
  } scope(*this);

  if (applyRequest(request, scope.saved) == LpReturn::kError) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    return LpReturn::kError;
  }
  if (native_work_stop < kLpInf) {
    const double left = std::max(0.0, native_work_stop - nativeEffort()) /
                        lp_iface_upstream::kWorkQuantum;
    const HighsInt max_iter = std::numeric_limits<HighsInt>::max();
    const HighsInt simplex_cap =
        left >= max_iter ? max_iter : HighsInt(std::floor(left));
    const HighsInt ipm_cap =
        left / 20 >= max_iter ? max_iter : HighsInt(std::floor(left / 20));
    if (simplex_cap < highs_.getOptions().simplex_iteration_limit) {
      if (!scope.saved.simplex_iteration_limit_set) {
        scope.saved.simplex_iteration_limit =
            highs_.getOptions().simplex_iteration_limit;
        scope.saved.simplex_iteration_limit_set = true;
      }
      highs_.setOptionValue("simplex_iteration_limit", simplex_cap);
      proxy_simplex_limit_ = simplex_cap;
      proxy_simplex_cap_ = true;
    }
    if (effectiveMethod(request.method) == LpMethod::kBarrier &&
        ipm_cap < highs_.getOptions().ipm_iteration_limit) {
      if (!scope.saved.ipm_iteration_limit_set) {
        scope.saved.ipm_iteration_limit =
            highs_.getOptions().ipm_iteration_limit;
        scope.saved.ipm_iteration_limit_set = true;
      }
      highs_.setOptionValue("ipm_iteration_limit", ipm_cap);
      proxy_ipm_limit_ = ipm_cap;
      proxy_ipm_cap_ = true;
    }
  }
  if (request.start == LpStart::kCold) highs_.clearSolver();
  armCallback(request, native_work_stop);

  const std::chrono::steady_clock::time_point start =
      std::chrono::steady_clock::now();
  HighsStatus call_status;
  call_status = highs_.run();
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();

  const HighsInfo& info = highs_.getInfo();
  observeSimplex(std::max(HighsInt{0}, info.simplex_iteration_count));
  observeIpm(std::max(HighsInt{0}, info.ipm_iteration_count));
  if (num_crossed_ > 0) recountCrossed();
  fillResult(call_status, result);
  result.seconds = seconds;
  return result.call_status;
}

LpReturn UpstreamBackend::currentSolveState(LpSolveResult& state) const {
  if (stopped_before_solve_) {
    state = pre_solve_result_;
    return LpReturn::kOk;
  }
  state = LpSolveResult();
  if (highs_.getModelStatus() == HighsModelStatus::kNotset) {
    state.native_status = static_cast<int>(HighsModelStatus::kNotset);
    state.status = LpStatus::kNotSolved;
    return LpReturn::kWarning;
  }
  fillResult(HighsStatus::kOk, state);
  return highs_.getInfo().valid ? LpReturn::kOk : LpReturn::kWarning;
}

bool UpstreamBackend::primalValuesValid() const {
  return highs_.getSolution().value_valid;
}

bool UpstreamBackend::dualValuesValid() const {
  return highs_.getSolution().dual_valid;
}

const std::vector<double>& UpstreamBackend::colValues() const {
  return highs_.getSolution().col_value;
}

const std::vector<double>& UpstreamBackend::colDuals() const {
  return highs_.getSolution().col_dual;
}

const std::vector<double>& UpstreamBackend::rowValues() const {
  return highs_.getSolution().row_value;
}

const std::vector<double>& UpstreamBackend::rowDuals() const {
  return highs_.getSolution().row_dual;
}

double UpstreamBackend::objectiveValue() const {
  if (highs_.getModelStatus() == HighsModelStatus::kModelEmpty)
    return highs_.getLp().offset_;
  return highs_.getInfo().objective_function_value;
}

std::vector<double>& UpstreamBackend::mutableColValues() {
  return const_cast<std::vector<double>&>(highs_.getSolution().col_value);
}

std::vector<double>& UpstreamBackend::mutableColDuals() {
  return const_cast<std::vector<double>&>(highs_.getSolution().col_dual);
}

LpReturn UpstreamBackend::getFarkasRay(bool& has_ray,
                                       LpSparseVector& multipliers) {
  const LpIndex num_row = numRows();
  if (scratch_.size != num_row) scratch_.setup(num_row);
  has_ray = false;
  const HighsStatus status = highs_.getDualRaySparse(has_ray, scratch_);
  if (status == HighsStatus::kError || !has_ray) {
    has_ray = false;
    lp_iface_upstream::prepareDense(num_row, multipliers);
    return returnFromHighs(status);
  }
  lp_iface_upstream::copySparse(scratch_, num_row, -1.0, multipliers);
  return returnFromHighs(status);
}

bool UpstreamBackend::hasFactorization() const { return highs_.hasInvert(); }

const LpIndex* UpstreamBackend::basicHeader() const {
  if (!highs_.hasInvert()) return nullptr;
  const HighsInt* header = highs_.getBasicVariablesArray();
  if (!convert_index_) return reinterpret_cast<const LpIndex*>(header);
  const LpIndex num_row = numRows();
  header_scratch_.resize(num_row);
  for (LpIndex i = 0; i < num_row; i++)
    header_scratch_[i] = static_cast<LpIndex>(header[i]);
  return header_scratch_.data();
}

LpReturn UpstreamBackend::basisInverseRow(LpIndex position,
                                          LpSparseVector& row) {
  const LpIndex num_row = numRows();
  if (!highs_.hasInvert() || position < 0 || position >= num_row) {
    lp_iface_upstream::prepareDense(num_row, row);
    return LpReturn::kError;
  }
  if (scratch_.size != num_row) scratch_.setup(num_row);
  const HighsStatus status =
      highs_.getBasisInverseRowSparse(position, scratch_);
  lp_iface_upstream::copySparse(scratch_, num_row, 1.0, row);
  return returnFromHighs(status);
}

LpReturn UpstreamBackend::basisInverseRowDense(LpIndex position, double* row) {
  if (row == nullptr) return LpReturn::kError;
  return returnFromHighs(
      highs_.getBasisInverseRow(position, row, nullptr, nullptr));
}

LpReturn UpstreamBackend::tableauRow(LpIndex position, LpSparseVector& row,
                                     const LpSparseVector* binv_row) {
  const LpIndex num_col = numCols();
  lp_iface_upstream::prepareDense(num_col, row);
  if (binv_row != nullptr &&
      (binv_row->dim != numRows() ||
       static_cast<LpIndex>(binv_row->array.size()) != numRows()))
    return LpReturn::kError;
  const double* binv = binv_row ? binv_row->array.data() : nullptr;
  if (!convert_index_) {
    HighsInt count = 0;
    const HighsStatus status = highs_.getReducedRow(
        position, row.array.data(), &count,
        reinterpret_cast<HighsInt*>(row.index.data()), binv);
    row.count = static_cast<LpIndex>(count);
    return returnFromHighs(status);
  }
  index_scratch_.resize(num_col);
  HighsInt count = 0;
  const HighsStatus status = highs_.getReducedRow(
      position, row.array.data(), &count, index_scratch_.data(), binv);
  for (HighsInt k = 0; k < count; k++)
    row.index[k] = static_cast<LpIndex>(index_scratch_[k]);
  row.count = static_cast<LpIndex>(count);
  return returnFromHighs(status);
}

LpReturn UpstreamBackend::tableauRowDense(LpIndex position, double* row,
                                          const double* binv_row) {
  if (row == nullptr) return LpReturn::kError;
  return returnFromHighs(
      highs_.getReducedRow(position, row, nullptr, nullptr, binv_row));
}

LpReturn UpstreamBackend::tableauColumn(LpIndex col, LpSparseVector& column) {
  const LpIndex num_row = numRows();
  lp_iface_upstream::prepareDense(num_row, column);
  HighsInt count = 0;
  HighsStatus status;
  if (!convert_index_) {
    status = highs_.getReducedColumn(
        col, column.array.data(), &count,
        reinterpret_cast<HighsInt*>(column.index.data()));
  } else {
    index_scratch_.resize(num_row);
    status = highs_.getReducedColumn(col, column.array.data(), &count,
                                     index_scratch_.data());
    if (status != HighsStatus::kError)
      for (HighsInt k = 0; k < count; k++)
        column.index[k] = static_cast<LpIndex>(index_scratch_[k]);
  }
  if (status == HighsStatus::kError) {
    lp_iface_upstream::prepareDense(num_row, column);
    return LpReturn::kError;
  }
  column.count = static_cast<LpIndex>(count);
  return returnFromHighs(status);
}

LpReturn UpstreamBackend::setPrimalStart(LpIndex num,
                                         const double* col_values) {
  if (col_values == nullptr || num != numCols() || num <= 0)
    return LpReturn::kError;
  HighsSolution start;
  start.col_value.assign(col_values, col_values + num);
  return mutationResult(highs_.setSolution(start));
}

const double* UpstreamBackend::dualEdgeWeights() const { return nullptr; }

LpReturn UpstreamBackend::saveIterate() {
  return LpSolverInterface::saveIterate();
}

LpReturn UpstreamBackend::restoreIterate() {
  return LpSolverInterface::restoreIterate();
}

void UpstreamBackend::notifyExternalChange(uint32_t changes) {
  LpSolverInterface::notifyExternalChange(changes);
  if (changes) stopped_before_solve_ = false;
  if (changes & (kLpExternalChangeBounds | kLpExternalChangeStructure))
    recountCrossed();
}

extern "C" __attribute__((visibility("default"))) LpSolverInterface*
hbs_upstream_lp_create_v1() {
  return new UpstreamBackend();
}

extern "C" __attribute__((visibility("default"))) const char*
hbs_upstream_lp_provenance_v1() {
  return "HiGHS 1.15.1 04024d701f79feb8e2f18bc3df0dffc04ef05088";
}
