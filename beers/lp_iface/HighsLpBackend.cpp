/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/HighsLpBackend.cpp
 * @brief HiGHS adapter: every neutral call forwards to the Highs method the
 * call sites use today (forwarding table: lp_solver_interface.md), plus the
 * neutral <-> HiGHS conversions and the status mapping.
 */
#include "beers/lp_iface/HighsLpBackend.h"


#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#if defined(__GLIBC__) || defined(__APPLE__)
#include <execinfo.h>
#define BEERS_HAVE_BACKTRACE 1
#endif
#include <string>
#include <type_traits>
#include <utility>

#include "beers/lp_iface/BeersLpBackend.h"
#include "beers/lp_iface/BeersSimplex.h"
#include "beers/mip/HighsAuxiliarySolve.h"
#include "lp_data/HighsSolution.h"
#include "presolve/PresolveComponent.h"
#include "simplex/SimplexConst.h"

// ---- Layout compatibility of the neutral types ------------------------------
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
// LpIndex is never wider than HighsInt: LpIndex -> HighsInt is exact, and
// HighsInt -> LpIndex is exact for every value a model of LpIndex size has.
static_assert(sizeof(LpIndex) <= sizeof(HighsInt),
              "LpIndex must not be wider than HighsInt");

// Named, not anonymous: the library is built as a unity build, where an
// anonymous namespace is shared with neighbouring files.
namespace lp_iface_highs {

const bool kSameIndex = std::is_same<LpIndex, HighsInt>::value;

const std::string& toggleString(LpToggle toggle) {
  return toggle == LpToggle::kOn ? kHighsOnString : kHighsOffString;
}

LpSolutionStatus solutionStatusFromHighs(HighsInt status) {
  if (status == kSolutionStatusFeasible) return LpSolutionStatus::kFeasible;
  if (status == kSolutionStatusInfeasible)
    return LpSolutionStatus::kInfeasible;
  return LpSolutionStatus::kNone;
}

ObjSense senseToHighs(LpSense sense) {
  return sense == LpSense::kMaximize ? ObjSense::kMaximize
                                     : ObjSense::kMinimize;
}

LpSense senseFromHighs(ObjSense sense) {
  return sense == ObjSense::kMaximize ? LpSense::kMaximize
                                      : LpSense::kMinimize;
}

HighsInt countToHighs(LpCount count) {
  return count >= static_cast<LpCount>(kHighsIInf)
             ? kHighsIInf
             : static_cast<HighsInt>(count);
}

// HiGHS's passModel refuses a lower bound of +inf or an upper bound of
// -inf with kError but keeps the model; the backend refuses it first.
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

// Copy an HVector's listed nonzeros into `to`, preserving their order.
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

// Move when the element types coincide, convert otherwise.
void takeIndices(std::vector<LpIndex>&& from, std::vector<HighsInt>& to,
                 std::true_type) {
  to.swap(reinterpret_cast<std::vector<HighsInt>&>(from));
}
void takeIndices(std::vector<LpIndex>&& from, std::vector<HighsInt>& to,
                 std::false_type) {
  convertVector(from, to);
}

// BEERS_LP_SLOW_LOG=S[,bt]: S (-1: off), and whether ",bt" was given; parsed
// once per process.
struct SlowLogConfig {
  double seconds = -1.0;
  bool backtrace = false;
  SlowLogConfig() {
    if (const char* e = std::getenv("BEERS_LP_SLOW_LOG")) {
      seconds = std::atof(e);
      backtrace = std::strstr(e, ",bt") != nullptr;
    }
  }
};
const SlowLogConfig& slowLog() {
  static const SlowLogConfig config;
  return config;
}
double slowLogSeconds() { return slowLog().seconds; }
bool slowLogBacktrace() { return slowLog().backtrace; }

// Whether a solve with this method and these options runs the simplex,
// which goes through the object's warm re-solve entry; interior point,
// first order, centring and iCrash solves keep run() / optimizeLp().
// iCrash overrides any method (effectiveMethod).
static bool solvesBySimplex(LpMethod method, const HighsOptions& options) {
  if (options.run_centring || options.icrash) return false;
  if (method == LpMethod::kDualSimplex || method == LpMethod::kPrimalSimplex)
    return true;
  if (method != LpMethod::kDefault) return false;
  return options.solver == kSimplexString ||
         options.solver == kHighsChooseString;
}

// The object's per-solve request for one solve of the request through the
// given entry. Its limits are also in the options (applyRequest), and the
// object completes them with the options it holds; the work stop and the
// interrupt flag act through the callback (armCallback).
static BeersSimplexRequest simplexRequest(HighsLpEntry entry,
                                          const LpSolveRequest& request) {
  BeersSimplexRequest simplex_request;
  simplex_request.entry = entry == HighsLpEntry::kRun
                              ? BeersSimplexEntry::kRun
                              : BeersSimplexEntry::kOptimizeLp;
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
  return simplex_request;
}

// Whether the object's simplex solver takes hinted requests by its own
// paths (its LP object has a route or lane on): any of its classes.
static bool takesAnyHints(const Highs& highs) {
  return highs.simplexTakesHints(kLpHintBilevelPairTree) ||
         highs.simplexTakesHints(kLpHintBilevelCleanup);
}

}  // namespace lp_iface_highs

// ---- Mappings -----------------------------------------------------------------

LpStatus HighsLpBackend::statusFromHighs(HighsModelStatus model_status) {
  switch (model_status) {
    case HighsModelStatus::kNotset:
      return LpStatus::kNotSolved;
    case HighsModelStatus::kOptimal:
      return LpStatus::kOptimal;
    // An LP without columns: optimal or infeasible depending on its row
    // bounds, which this mapping does not see (fillResult decides).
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
    // kWorkLimit is told apart by the backend, which knows whether its own
    // work stop fired.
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
    // A MIP-only stop (the open-node memory check); no LP solve reports it.
    case HighsModelStatus::kMemoryStop:
      return LpStatus::kError;
  }
  return LpStatus::kError;
}

LpReturn HighsLpBackend::returnFromHighs(HighsStatus status) {
  if (status == HighsStatus::kOk) return LpReturn::kOk;
  if (status == HighsStatus::kWarning) return LpReturn::kWarning;
  return LpReturn::kError;
}

const HighsInt* HighsLpBackend::highsIndex(const LpIndex* data, LpIndex num,
                                           std::vector<HighsInt>& buffer) const {
  if (!convert_index_ || data == nullptr)
    return reinterpret_cast<const HighsInt*>(data);
  buffer.resize(num > 0 ? num : 0);
  for (LpIndex k = 0; k < num; k++) buffer[k] = data[k];
  return buffer.data();
}

LpReturn HighsLpBackend::fromHighsLp(const HighsLp& from, LpModel& to) {
  if (lp_iface_highs::hasNonContinuous(from)) return LpReturn::kError;
  const HighsSparseMatrix* matrix = &from.a_matrix_;
  HighsSparseMatrix colwise;
  if (!from.a_matrix_.isColwise()) {
    colwise = from.a_matrix_;
    // The LP's dimensions, as Highs::passModel takes them: a HighsLp built
    // by hand may leave the matrix's own num_col_ / num_row_ unset (the
    // follower recession check's row-wise LP does), and the transpose would
    // then drop every entry.
    colwise.num_col_ = from.num_col_;
    colwise.num_row_ = from.num_row_;
    colwise.ensureColwise();
    matrix = &colwise;
  }
  to.num_col = static_cast<LpIndex>(from.num_col_);
  to.num_row = static_cast<LpIndex>(from.num_row_);
  to.sense = lp_iface_highs::senseFromHighs(from.sense_);
  to.offset = from.offset_;
  to.col_cost = from.col_cost_;
  to.col_lower = from.col_lower_;
  to.col_upper = from.col_upper_;
  to.row_lower = from.row_lower_;
  to.row_upper = from.row_upper_;
  lp_iface_highs::convertVector(matrix->start_, to.a_start);
  if (to.a_start.empty()) to.a_start.assign(1, 0);
  lp_iface_highs::convertVector(matrix->index_, to.a_index);
  to.a_value = matrix->value_;
  // The solver object may keep entries past start_[num_col] after a column
  // deletion; the model holds exactly the matrix's entries
  // (LpModel::consistent).
  const size_t nnz = size_t(to.a_start.back());
  if (to.a_index.size() > nnz) to.a_index.resize(nnz);
  if (to.a_value.size() > nnz) to.a_value.resize(nnz);
  return LpReturn::kOk;
}

void HighsLpBackend::toHighsLp(const LpModel& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = lp_iface_highs::senseToHighs(from.sense);
  to.offset_ = from.offset;
  to.col_cost_ = from.col_cost;
  to.col_lower_ = from.col_lower;
  to.col_upper_ = from.col_upper;
  to.row_lower_ = from.row_lower;
  to.row_upper_ = from.row_upper;
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  lp_iface_highs::convertVector(from.a_start, to.a_matrix_.start_);
  lp_iface_highs::convertVector(from.a_index, to.a_matrix_.index_);
  to.a_matrix_.value_ = from.a_value;
}

void HighsLpBackend::toHighsLp(LpModel&& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = lp_iface_highs::senseToHighs(from.sense);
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
  lp_iface_highs::takeIndices(std::move(from.a_start), to.a_matrix_.start_, same);
  lp_iface_highs::takeIndices(std::move(from.a_index), to.a_matrix_.index_, same);
  to.a_matrix_.value_.swap(from.a_value);
  from.clear();
}

void HighsLpBackend::fromHighsBasis(const HighsBasis& from, LpBasis& to) {
  to.valid = from.valid;
  to.exact = !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = static_cast<LpBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = static_cast<LpBasisStatus>(from.row_status[i]);
  // The untuned HighsBasis carries no payload (no DSE carry).
  to.payload_backend = LpBackendKind::kNone;
  to.payload_values.clear();
  to.payload_tags[0] = to.payload_tags[1] = -1;
}

void HighsLpBackend::toHighsBasis(const LpBasis& from, HighsBasis& to) {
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
  // The untuned HighsBasis has no payload slots: any payload is dropped.
}

// The per-row and per-column term of a presolve run's work
// (Highs::runPresolve).
static const double kReductionWorkPerRowCol = 4.0;

// The presolve component of reduceModel, with the options and the clock it
// ran with.
struct HighsLpBackend::Reduction {
  PresolveComponent component;
  HighsOptions options;
  HighsTimer timer;
};

// ---- Lifecycle ------------------------------------------------------------------

HighsLpBackend::HighsLpBackend(const HighsLpBackendConfig& config)
    : config_(config), convert_index_(!lp_iface_highs::kSameIndex) {
  // Both are +infinity (numeric_limits); not a constant expression in C++11.
  assert(kLpInf == kHighsInf);
  assert(kHighsIllegalInfeasibilityMeasure == kLpInf);
  if (config_.silent) highs_.setOptionValue("output_flag", false);
  if (config_.options) highs_.passOptions(*config_.options);
  construction_status_ = enforceInfiniteBound();
  if (config_.profiling) highs_.setProfiling(config_.profiling);
  // Used at construction only; do not keep a pointer the owner may free.
  config_.options = nullptr;
  // HVector's default constructor leaves `size` uninitialised, and the
  // queries below compare it with num_row before calling setup().
  scratch_.setup(0);
}

HighsLpBackend::~HighsLpBackend() {}




Highs& HighsLpBackend::highs() {
  // An owning composite syncs its specialised solver's state into this
  // backend first and drops it (the caller may mutate model or options
  // before notifying the interface); when that solver answered the last
  // solve, native factors and scalar statuses must be truthful on the raw
  // escape hatch too: this uncommon path pays for a native warm solve.
  if (notifyDelegateOwner(LpDelegateEvent::kRawWrite)) nativeResolve();
  return highs_;
}
const Highs& HighsLpBackend::highs() const {
  if (notifyDelegateOwner(LpDelegateEvent::kRawRead))
    const_cast<HighsLpBackend*>(this)->nativeResolve();
  return highs_;
}

void HighsLpBackend::nativeResolve() {
  if (lp_iface_highs::solvesBySimplex(LpMethod::kDefault, highs_.getOptions()))
    highs_.resolve(
        lp_iface_highs::simplexRequest(config_.entry, LpSolveRequest()));
  else if (config_.entry == HighsLpEntry::kRun)
    highs_.run();
  else
    highs_.optimizeLp();
}

// ---- Model reduction --------------------------------------------------------

void HighsLpBackend::releaseReduction() { reduction_.reset(); }

LpReturn HighsLpBackend::reduceModel(double time_limit,
                                     LpReduction& reduction) {
  reduction = LpReduction();
  reduction.decided = LpStatus::kError;
  reduction_.reset();
  const HighsLp& lp = highs_.getLp();
  if (lp.num_col_ <= 0 || lp.num_row_ <= 0 || !lp.a_matrix_.isColwise() ||
      lp_iface_highs::hasNonContinuous(lp) || num_crossed_ != 0 ||
      highs_.getModel().isQp() ||
      highs_.getModel().needsMods(highs_.getOptions().infinite_cost))
    return LpReturn::kError;
  if (time_limit <= 0) {
    reduction.decided = LpStatus::kTimeLimit;
    return LpReturn::kOk;
  }
  std::unique_ptr<Reduction> r(new Reduction);
  // The options of a solve with LP presolve on; the time limit counts on
  // the component's own clock.
  r->options = highs_.getOptions();
  r->options.presolve = kHighsOnString;
  r->options.output_flag = false;
  r->options.time_limit = time_limit < kLpInf ? time_limit : kHighsInf;
  r->timer.start();
  r->component.init(lp, r->timer);
  r->component.options_ = &r->options;
  const HighsPresolveStatus status = r->component.run();
  if (config_.work == HighsLpWork::kAuxiliary ||
      config_.work == HighsLpWork::kBlock)
    reduction.work =
        (config_.work == HighsLpWork::kBlock ? kPolicyTicksPerPresolveWork
                                             : kAuxTicksPerPresolveWork) *
        (double(lp.a_matrix_.numNz()) +
         kReductionWorkPerRowCol * double(lp.num_row_ + lp.num_col_) +
         r->component.matrix_edits);
  switch (status) {
    case HighsPresolveStatus::kInfeasible:
      reduction.decided = LpStatus::kInfeasible;
      return LpReturn::kOk;
    case HighsPresolveStatus::kUnboundedOrInfeasible:
      reduction.decided = LpStatus::kUnboundedOrInfeasible;
      return LpReturn::kOk;
    case HighsPresolveStatus::kTimeout:
      reduction.decided = LpStatus::kTimeLimit;
      return LpReturn::kOk;
    case HighsPresolveStatus::kNotReduced:
    case HighsPresolveStatus::kReduced:
    case HighsPresolveStatus::kReducedToEmpty:
      break;
    default:
      return LpReturn::kError;
  }
  HighsLp& reduced = r->component.getReducedProblem();
  if (status == HighsPresolveStatus::kReducedToEmpty) {
    reduced.clear();
    reduced.offset_ = 0;
  }
  // As Highs::runPresolve leaves it: no scaling, no integrality vector.
  reduced.clearScale();
  reduced.integrality_.clear();
  reduced.setMatrixDimensions();
  reduced.ensureColwise();
  // The reduced LP is a minimisation (presolve negates a maximisation's
  // costs and offset).
  if (reduced.sense_ != ObjSense::kMinimize ||
      fromHighsLp(reduced, reduction.model) != LpReturn::kOk)
    return LpReturn::kError;
  reduction.changed = status != HighsPresolveStatus::kNotReduced;
  reduction.decided = LpStatus::kNotSolved;
  reduction_ = std::move(r);
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::expandReduced(
    const LpBasis& reduced_basis, const std::vector<double>& col_value_reduced,
    const std::vector<double>& col_dual_reduced,
    const std::vector<double>& row_dual_reduced, LpBasis& basis,
    std::vector<double>& col_value) {
  basis.clear();
  col_value.clear();
  if (!reduction_) return LpReturn::kError;
  PresolveComponentData& data = reduction_->component.data_;
  const HighsLp& reduced = data.reduced_lp_;
  const HighsLp& lp = highs_.getLp();
  const size_t num_col = size_t(reduced.num_col_);
  const size_t num_row = size_t(reduced.num_row_);
  if (col_value_reduced.size() != num_col ||
      col_dual_reduced.size() != num_col ||
      row_dual_reduced.size() != num_row || !reduced_basis.valid ||
      reduced_basis.col_status.size() != num_col ||
      reduced_basis.row_status.size() != num_row)
    return LpReturn::kError;
  HighsSolution& solution = data.recovered_solution_;
  solution.clear();
  solution.col_value = col_value_reduced;
  solution.col_dual = col_dual_reduced;
  solution.row_dual = row_dual_reduced;
  // The postsolve stack recomputes the activities it needs.
  solution.row_value.assign(num_row, 0.0);
  solution.value_valid = true;
  solution.dual_valid = true;
  HighsBasis& native = data.recovered_basis_;
  toHighsBasis(reduced_basis, native);
  native.valid = true;
  native.alien = false;
  native.was_alien = false;
  native.useful = true;
  if (!isBasisConsistent(reduced, native)) return LpReturn::kError;
  data.postSolveStack.undo(reduction_->options, solution, native);
  if (solution.col_value.size() != size_t(lp.num_col_) ||
      native.col_status.size() != size_t(lp.num_col_) ||
      native.row_status.size() != size_t(lp.num_row_) || !native.valid)
    return LpReturn::kError;
  calculateRowValuesQuad(lp, solution);
  // Postsolve tells basic from nonbasic only; the bound of a nonbasic
  // variable follows from the point.
  refineBasis(lp, solution, native);
  fromHighsBasis(native, basis);
  basis.valid = true;
  basis.exact = isBasisConsistent(lp, native);
  col_value = solution.col_value;
  return LpReturn::kOk;
}

uint32_t HighsLpBackend::capabilities() const {
  return kLpCapabilityFarkasRay | kLpCapabilityTableau |
         kLpCapabilityIterateSnapshot | kLpCapabilityDualEdgeWeights |
         kLpCapabilityPrimalSimplex |
         kLpCapabilityBarrier | kLpCapabilityCrossover |
         kLpCapabilityFirstOrder | kLpCapabilityPrimalStart |
         kLpCapabilityReduction;
}

std::unique_ptr<LpSolverInterface> HighsLpBackend::clone() const {
  HighsLpBackendConfig config = config_;
  config.options = nullptr;
  // The new backend runs its constructor (silent, profiling); the recipe
  // below is then the HighsLpRelaxation copy constructor's, unconditional.
  HighsLpBackend* copy = new HighsLpBackend(config);
  copy->highs_.setOptionValue("output_flag", false);
  copy->highs_.passOptions(highs_.getOptions());
  copy->highs_.passModel(highs_.getLp());
  // The LP's class and the simplex solver's immutable LP data; the copy's
  // basis is this one's current basis, with its tag while it is the
  // simplex solver's own state (the copy then knows it as handed over)
  copy->highs_.shareSimplexDataFrom(const_cast<Highs&>(highs_));
  LpBasis cloned_basis;
  getBasis(cloned_basis);
  BeersSimplexStartTag tag;
  bool held = false;
  const_cast<Highs&>(highs_).getBasisTag(tag, held);
  toHighsBasis(cloned_basis, copy->basis_scratch_);
  copy->highs_.setBasis(copy->basis_scratch_,
                        held ? tag : BeersSimplexStartTag());
  copy->settings_ = settings_;
  copy->convert_index_ = convert_index_;
  copy->recountCrossed();
  copy->noteLoad(double(copy->numNonzeros()) + double(copy->numRows()) +
                 double(copy->numCols()));
  return std::unique_ptr<LpSolverInterface>(copy);
}

LpReturn HighsLpBackend::configure(const LpSettings& settings) {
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
        status, highs_.setOptionValue("random_seed",
                                      HighsInt{settings.random_seed}));
  if (settings.output != LpToggle::kDefault)
    status = worseStatus(
        status, highs_.setOptionValue("output_flag",
                                      settings.output == LpToggle::kOn));
  if (settings.presolve != LpToggle::kDefault)
    status = worseStatus(
        status,
        highs_.setOptionValue("presolve", lp_iface_highs::toggleString(settings.presolve)));
  if (settings.parallel != LpToggle::kDefault)
    status = worseStatus(
        status, highs_.setOptionValue("parallel", lp_iface_highs::toggleString(
                                                      settings.parallel)));
  if (settings.iteration_limit >= 0)
    status = worseStatus(
        status,
        highs_.setOptionValue(
            "simplex_iteration_limit",
            lp_iface_highs::countToHighs(settings.iteration_limit)));
  switch (settings.method) {
    case LpMethod::kDefault:
      break;
    case LpMethod::kDualSimplex:
      status = worseStatus(status,
                           highs_.setOptionValue("solver", kSimplexString));
      status = worseStatus(
          status, highs_.setOptionValue("simplex_strategy",
                                        HighsInt{kSimplexStrategyDual}));
      break;
    case LpMethod::kPrimalSimplex:
      status = worseStatus(status,
                           highs_.setOptionValue("solver", kSimplexString));
      status = worseStatus(
          status, highs_.setOptionValue("simplex_strategy",
                                        HighsInt{kSimplexStrategyPrimal}));
      break;
    case LpMethod::kBarrier:
      status = worseStatus(
          status, highs_.setOptionValue("solver", config_.barrier_solver));
      break;
    case LpMethod::kFirstOrder:
      status =
          worseStatus(status, highs_.setOptionValue("solver", kPdlpString));
      break;
  }
  return returnFromHighs(status);
}

LpSolveDefaults HighsLpBackend::solveDefaults() const {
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
  defaults.presolve =
      options.presolve == kHighsOffString ? LpToggle::kOff : LpToggle::kOn;
  defaults.random_seed = static_cast<int>(options.random_seed);
  return defaults;
}

int HighsLpBackend::nativeStatusCode(LpStatus status) const {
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
    case LpStatus::kInterrupted:
      return static_cast<int>(HighsModelStatus::kInterrupt);
    // A solve that produced no answer (a composite's declined request).
    case LpStatus::kError:
      return static_cast<int>(HighsModelStatus::kSolveError);
    default:
      return -1;
  }
}

LpMethod HighsLpBackend::effectiveMethod(LpMethod method) const {
  const HighsOptions& options = highs_.getOptions();
  // Options that override any method choice, explicit ones included (a
  // request's method only sets `solver`):
  //  icrash        calledOptimizeModel runs ICrash first, which polls no
  //                callback and counts no ticks: honours nothing
  //  run_centring  solveLp runs IPX (HighsSolve.cpp, use_only_ipm)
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

bool HighsLpBackend::honoursWorkLimit(LpMethod method,
                                      LpToggle crossover) const {
  const HighsOptions& options = highs_.getOptions();
  // The analytic centre runs no crossover clean-up worth a limit.
  if (options.run_centring) return false;
  const LpMethod m = effectiveMethod(method);
  if (m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex)
    return true;
  if (m != LpMethod::kBarrier) return false;
  // Barrier counts only the simplex clean-up after crossover.
  if (crossover == LpToggle::kOn) return true;
  if (crossover == LpToggle::kOff) return false;
  return options.run_crossover != kHighsOffString;
}

bool HighsLpBackend::countsAllWork(LpMethod method, LpToggle) const {
  if (highs_.getOptions().run_centring) return false;
  const LpMethod m = effectiveMethod(method);
  return m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex;
}

bool HighsLpBackend::honoursInterrupt(LpMethod method) const {
  const LpMethod m = effectiveMethod(method);
  return m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex ||
         m == LpMethod::kBarrier;
}

// ---- Model ----------------------------------------------------------------------

LpReturn HighsLpBackend::loadModel(const LpModel& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  HighsLp lp;
  toHighsLp(model, lp);
  dropEmulatedIterate();
  const LpReturn status = returnFromHighs(highs_.passModel(std::move(lp)));
  recountCrossed();
  noteLoad(double(numNonzeros()) + double(numRows()) + double(numCols()));
  return status;
}

LpReturn HighsLpBackend::loadModel(LpModel&& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  HighsLp lp;
  if (convert_index_ && lp_iface_highs::kSameIndex) {
    // forceIndexConversionForTesting(): take the converting copy a HIGHSINT64 build
    // takes for the index vectors.
    toHighsLp(static_cast<const LpModel&>(model), lp);
    model.clear();
  } else {
    toHighsLp(std::move(model), lp);
  }
  dropEmulatedIterate();
  const LpReturn status = returnFromHighs(highs_.passModel(std::move(lp)));
  recountCrossed();
  noteLoad(double(numNonzeros()) + double(numRows()) + double(numCols()));
  return status;
}

LpReturn HighsLpBackend::loadHighsLp(const HighsLp& lp) {
  if (lp_iface_highs::hasNonContinuous(lp) || !lp_iface_highs::boundsValid(lp))
    return LpReturn::kError;
  notifyDelegateOwner(LpDelegateEvent::kModel);
  dropEmulatedIterate();
  const LpReturn status = returnFromHighs(highs_.passModel(lp));
  recountCrossed();
  noteLoad(double(numNonzeros()) + double(numRows()) + double(numCols()));
  return status;
}

LpReturn HighsLpBackend::loadHighsLp(HighsLp&& lp) {
  if (lp_iface_highs::hasNonContinuous(lp) || !lp_iface_highs::boundsValid(lp))
    return LpReturn::kError;
  notifyDelegateOwner(LpDelegateEvent::kModel);
  dropEmulatedIterate();
  const LpReturn status = returnFromHighs(highs_.passModel(std::move(lp)));
  recountCrossed();
  noteLoad(double(numNonzeros()) + double(numRows()) + double(numCols()));
  return status;
}

LpReturn HighsLpBackend::loadHighsLpInto(LpSolverInterface& solver,
                                         const HighsLp& lp) {
  if (HighsLpBackend* backend = from(&solver)) return backend->loadHighsLp(lp);
  LpModel model;
  if (fromHighsLp(lp, model) == LpReturn::kError) return LpReturn::kError;
  return solver.loadModel(std::move(model));
}

LpReturn HighsLpBackend::loadHighsLpInto(LpSolverInterface& solver,
                                         HighsLp&& lp) {
  if (HighsLpBackend* backend = from(&solver))
    return backend->loadHighsLp(std::move(lp));
  LpModel model;
  if (fromHighsLp(lp, model) == LpReturn::kError) return LpReturn::kError;
  return solver.loadModel(std::move(model));
}

LpIndex HighsLpBackend::numCols() const {
  return static_cast<LpIndex>(highs_.getLp().num_col_);
}

LpIndex HighsLpBackend::numRows() const {
  return static_cast<LpIndex>(highs_.getLp().num_row_);
}

LpSense HighsLpBackend::objectiveSense() const {
  return lp_iface_highs::senseFromHighs(highs_.getLp().sense_);
}

double HighsLpBackend::objectiveOffset() const {
  return highs_.getLp().offset_;
}

LpReturn HighsLpBackend::getColCosts(LpIndex from, LpIndex to,
                                     double* cost) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_col_ || (from <= to && cost == nullptr))
    return LpReturn::kError;
  for (LpIndex j = from; j <= to; j++) cost[j - from] = lp.col_cost_[j];
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::getColBounds(LpIndex from, LpIndex to, double* lower,
                                      double* upper) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_col_) return LpReturn::kError;
  for (LpIndex j = from; j <= to; j++) {
    if (lower) lower[j - from] = lp.col_lower_[j];
    if (upper) upper[j - from] = lp.col_upper_[j];
  }
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::getRowBounds(LpIndex from, LpIndex to, double* lower,
                                      double* upper) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_row_) return LpReturn::kError;
  for (LpIndex i = from; i <= to; i++) {
    if (lower) lower[i - from] = lp.row_lower_[i];
    if (upper) upper[i - from] = lp.row_upper_[i];
  }
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::getColumn(LpIndex col, std::vector<LpIndex>& index,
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

LpReturn HighsLpBackend::getRow(LpIndex row, std::vector<LpIndex>& index,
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

LpCount HighsLpBackend::numNonzeros() const {
  return static_cast<LpCount>(highs_.getLp().a_matrix_.numNz());
}

const double* HighsLpBackend::colCostData() const {
  return highs_.getLp().col_cost_.data();
}

const double* HighsLpBackend::colLowerData() const {
  return highs_.getLp().col_lower_.data();
}

const double* HighsLpBackend::colUpperData() const {
  return highs_.getLp().col_upper_.data();
}

const double* HighsLpBackend::rowLowerData() const {
  return highs_.getLp().row_lower_.data();
}

const double* HighsLpBackend::rowUpperData() const {
  return highs_.getLp().row_upper_.data();
}

bool HighsLpBackend::colwiseMatrixData(const LpIndex*& start,
                                       const LpIndex*& index,
                                       const double*& value) const {
  const HighsSparseMatrix& a = highs_.getLp().a_matrix_;
  if (!a.isColwise()) {
    // HiGHS keeps the incumbent column-wise; should it not, serve a
    // converted copy rather than fail.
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
    lp_iface_highs::convertVector(a.start_, matrix_start_scratch_);
    lp_iface_highs::convertVector(a.index_, matrix_index_scratch_);
    start = matrix_start_scratch_.data();
    index = matrix_index_scratch_.data();
  }
  value = a.value_.data();
  return true;
}

LpReturn HighsLpBackend::getModel(LpModel& model) const {
  model.clear();
  return fromHighsLp(highs_.getLp(), model);
}

// ---- Edits ----------------------------------------------------------------------

LpReturn HighsLpBackend::changeObjectiveSense(LpSense sense) {
  return returnFromHighs(highs_.changeObjectiveSense(lp_iface_highs::senseToHighs(sense)));
}

LpReturn HighsLpBackend::changeObjectiveOffset(double offset) {
  return returnFromHighs(highs_.changeObjectiveOffset(offset));
}

LpReturn HighsLpBackend::changeColCosts(LpIndex num, const LpIndex* cols,
                                        const double* cost) {
  return returnFromHighs(highs_.changeColsCost(
      num, highsIndex(cols, num, index_scratch_), cost));
}

LpReturn HighsLpBackend::changeColCostsRange(LpIndex from, LpIndex to,
                                             const double* cost) {
  return returnFromHighs(highs_.changeColsCost(HighsInt{from}, HighsInt{to},
                                               cost));
}

// ---- Crossed-bound tracker ----------------------------------------------------
// num_crossed_ counts columns and rows with lower > upper in the incumbent
// HighsLp.  Bound edits update it for the entries they touch, O(k);
// loads, structural edits that can add or remove a crossed entry,
// external changes and a solve while any crossing exists recount, O(n + m).

HighsInt HighsLpBackend::crossedAmong(bool cols, LpIndex num,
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

HighsInt HighsLpBackend::crossedInRange(bool cols, LpIndex from,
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

void HighsLpBackend::recountCrossed() {
  num_crossed_ = crossedInRange(true, 0, numCols() - 1) +
                 crossedInRange(false, 0, numRows() - 1);
}

LpReturn HighsLpBackend::changeColBounds(LpIndex num, const LpIndex* cols,
                                         const double* lower,
                                         const double* upper) {
  const HighsInt before = crossedAmong(true, num, cols);
  const LpReturn status = returnFromHighs(highs_.changeColsBounds(
      num, highsIndex(cols, num, index_scratch_), lower, upper));
  num_crossed_ += crossedAmong(true, num, cols) - before;
  return status;
}

LpReturn HighsLpBackend::changeColBoundsRange(LpIndex from, LpIndex to,
                                              const double* lower,
                                              const double* upper) {
  const HighsInt before = crossedInRange(true, from, to);
  const LpReturn status = returnFromHighs(highs_.changeColsBounds(
      HighsInt{from}, HighsInt{to}, lower, upper));
  num_crossed_ += crossedInRange(true, from, to) - before;
  return status;
}

LpReturn HighsLpBackend::changeRowBounds(LpIndex num, const LpIndex* rows,
                                         const double* lower,
                                         const double* upper) {
  const HighsInt before = crossedAmong(false, num, rows);
  const LpReturn status = returnFromHighs(highs_.changeRowsBounds(
      num, highsIndex(rows, num, index_scratch_), lower, upper));
  num_crossed_ += crossedAmong(false, num, rows) - before;
  return status;
}

LpReturn HighsLpBackend::changeRowBoundsRange(LpIndex from, LpIndex to,
                                              const double* lower,
                                              const double* upper) {
  const HighsInt before = crossedInRange(false, from, to);
  const LpReturn status = returnFromHighs(highs_.changeRowsBounds(
      HighsInt{from}, HighsInt{to}, lower, upper));
  num_crossed_ += crossedInRange(false, from, to) - before;
  return status;
}

LpReturn HighsLpBackend::changeCoefficient(LpIndex row, LpIndex col,
                                           double value) {
  dropEmulatedIterate();
  return returnFromHighs(highs_.changeCoeff(row, col, value));
}

LpReturn HighsLpBackend::addRows(LpIndex num, const double* lower,
                                 const double* upper, LpIndex num_nz,
                                 const LpIndex* start, const LpIndex* index,
                                 const double* value) {
  // Checked here: HiGHS can refuse a bad call after appending part of it
  // (the cost and bounds of an addCols refused for a duplicate index or a
  // value >= large_matrix_value stayed in col_cost_ etc.).
  if (!validAddVectors(num, num_nz, start, index, value, numCols()))
    return LpReturn::kError;
  dropEmulatedIterate();
  const LpIndex m0 = numRows();
  const LpReturn status = returnFromHighs(highs_.addRows(
      num, lower, upper, num_nz, highsIndex(start, num, index_scratch_),
      highsIndex(index, num_nz, index_scratch2_), value));
  num_crossed_ += crossedInRange(false, m0, numRows() - 1);
  noteLoad(double(num) + double(num_nz));
  return status;
}

LpReturn HighsLpBackend::addCols(LpIndex num, const double* cost,
                                 const double* lower, const double* upper,
                                 LpIndex num_nz, const LpIndex* start,
                                 const LpIndex* index, const double* value) {
  if (!validAddVectors(num, num_nz, start, index, value, numRows()))
    return LpReturn::kError;
  dropEmulatedIterate();
  const LpIndex n0 = numCols();
  const LpReturn status = returnFromHighs(highs_.addCols(
      num, cost, lower, upper, num_nz, highsIndex(start, num, index_scratch_),
      highsIndex(index, num_nz, index_scratch2_), value));
  num_crossed_ += crossedInRange(true, n0, numCols() - 1);
  noteLoad(double(num) + double(num_nz));
  return status;
}

LpReturn HighsLpBackend::deleteRowsRange(LpIndex from, LpIndex to) {
  dropEmulatedIterate();
  const LpReturn status =
      returnFromHighs(highs_.deleteRows(HighsInt{from}, HighsInt{to}));
  if (num_crossed_ > 0) recountCrossed();
  return status;
}

LpReturn HighsLpBackend::deleteRowsMask(LpIndex* mask) {
  dropEmulatedIterate();
  struct Recount {
    HighsLpBackend& self;
    ~Recount() {
      if (self.num_crossed_ > 0) self.recountCrossed();
    }
  } recount{*this};
  if (!convert_index_)
    return returnFromHighs(
        highs_.deleteRows(reinterpret_cast<HighsInt*>(mask)));
  const LpIndex num = numRows();
  lp_iface_highs::convertVector(std::vector<LpIndex>(mask, mask + num), index_scratch_);
  const HighsStatus hs = highs_.deleteRows(index_scratch_.data());
  for (LpIndex i = 0; i < num; i++)
    mask[i] = static_cast<LpIndex>(index_scratch_[i]);
  return returnFromHighs(hs);
}

// ---- Row events on the engine ------------------------------
// The workspace's model, the live owner's state (in place)
// and the edit log follow the event; snapshots keep their row set and are
// reconciled at activation; a pending engine (a basis to install) is
// abandoned first (its statuses go to the native basis, which HiGHS then
// extends / shrinks itself).





LpReturn HighsLpBackend::deleteColsRange(LpIndex from, LpIndex to) {
  dropEmulatedIterate();
  const LpReturn status =
      returnFromHighs(highs_.deleteCols(HighsInt{from}, HighsInt{to}));
  if (num_crossed_ > 0) recountCrossed();
  return status;
}

LpReturn HighsLpBackend::deleteColsMask(LpIndex* mask) {
  dropEmulatedIterate();
  struct Recount {
    HighsLpBackend& self;
    ~Recount() {
      if (self.num_crossed_ > 0) self.recountCrossed();
    }
  } recount{*this};
  if (!convert_index_)
    return returnFromHighs(
        highs_.deleteCols(reinterpret_cast<HighsInt*>(mask)));
  const LpIndex num = numCols();
  lp_iface_highs::convertVector(std::vector<LpIndex>(mask, mask + num), index_scratch_);
  const HighsStatus status = highs_.deleteCols(index_scratch_.data());
  for (LpIndex j = 0; j < num; j++)
    mask[j] = static_cast<LpIndex>(index_scratch_[j]);
  return returnFromHighs(status);
}

// ---- Basis --------------------------------------------------------------------

LpReturn HighsLpBackend::getBasis(LpBasis& basis) const {
  fromHighsBasis(highs_.getBasis(), basis);
  // The tag the simplex solver knows the basis by (its retained state):
  // the payload a later setBasis hands back
  BeersSimplexStartTag tag;
  bool held = false;
  if (const_cast<Highs&>(highs_).getBasisTag(tag, held) && tag.kind != 0) {
    basis.payload_backend = LpBackendKind(tag.kind);
    basis.payload_tags[0] = tag.tags[0];
    basis.payload_tags[1] = tag.tags[1];
  }
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::setBasis(const LpBasis& basis) {
  // A member scratch keeps its capacity, so installing a stored basis (once
  // per backtrack) allocates nothing; Highs::setBasis copies it in.
  toHighsBasis(basis, basis_scratch_);
  BeersSimplexStartTag tag;
  if (basis.payload_backend != LpBackendKind::kNone) {
    tag.kind = int32_t(basis.payload_backend);
    tag.tags[0] = basis.payload_tags[0];
    tag.tags[1] = basis.payload_tags[1];
  }
  return returnFromHighs(highs_.setBasis(basis_scratch_, tag));
}

bool HighsLpBackend::basisValid() const { return highs_.basisValid(); }

LpBasisStatus HighsLpBackend::colBasisStatus(LpIndex col) const {
  return static_cast<LpBasisStatus>(highs_.getBasis().col_status[col]);
}

LpBasisStatus HighsLpBackend::rowBasisStatus(LpIndex row) const {
  return static_cast<LpBasisStatus>(highs_.getBasis().row_status[row]);
}

LpReturn HighsLpBackend::clearSolverState() {
  // (the simplex solver's retained states go too, Highs::clearSolver)
  return returnFromHighs(highs_.clearSolver());
}

// ---- Retained states of the object's simplex solver --------------------------

namespace lp_iface_highs {
// (the holder slot is the caller's: moved in and back, never copied)
static BeersSimplexStartTag startTag(const LpStartTag& tag) {
  BeersSimplexStartTag out;
  out.kind = int32_t(tag.backend);
  out.tags[0] = tag.tags[0];
  out.tags[1] = tag.tags[1];
  out.holder = const_cast<std::shared_ptr<void>*>(&tag.holder);
  return out;
}
}  // namespace lp_iface_highs

LpReturn HighsLpBackend::saveIterateForHints(uint32_t hints) {
  return highs_.putRetainedIterate(hints) == HighsStatus::kOk
             ? LpReturn::kOk
             : LpReturn::kWarning;
}

bool HighsLpBackend::hintedIterateSaved() const {
  return highs_.retainedIterateSaved();
}

void HighsLpBackend::keepStart(LpStartTag& tag) {
  BeersSimplexStartTag start = lp_iface_highs::startTag(tag);
  highs_.keepSimplexStart(start);
}

void HighsLpBackend::releaseStart(const LpStartTag& tag) {
  highs_.releaseSimplexStart(lp_iface_highs::startTag(tag));
}

void HighsLpBackend::preferStart(const LpStartTag& tag) {
  highs_.preferSimplexStart(lp_iface_highs::startTag(tag));
}

size_t HighsLpBackend::retainedBytes() const {
  return highs_.simplexRetainedBytes();
}

bool HighsLpBackend::routesHints(uint32_t hints) const {
  return highs_.simplexTakesHints(hints);
}

void HighsLpBackend::setRouteClass(const BeersSimplexClass& cls) {
  highs_.setSimplexClass(cls);
}

const BeersSimplexClass& HighsLpBackend::routeClass() const {
  return highs_.simplexClass();
}

void HighsLpBackend::enableCleanupLane(bool on) {
  BeersSimplexClass cls = highs_.simplexClass();
  if (on)
    cls.lanes |= kBeersSimplexLaneCleanup;
  else
    cls.lanes &= ~uint32_t(kBeersSimplexLaneCleanup);
  highs_.setSimplexClass(cls);
}

void HighsLpBackend::setAuxiliaryClass(LpRouteClass cls) {
  BeersSimplexClass c = highs_.simplexClass();
  c.owner = int32_t(cls);
  highs_.setSimplexClass(c);
}

void HighsLpBackend::setReportLevel(int level) {
  BeersSimplexClass c = highs_.simplexClass();
  c.report_level = level;
  highs_.setSimplexClass(c);
}

const BeersLpRoutes* HighsLpBackend::routes() const {
  const BeersSimplex* engine =
      dynamic_cast<const BeersSimplex*>(&highs_.simplexSolver());
  return engine ? engine->routes() : nullptr;
}

BeersLpRoutes* HighsLpBackend::routes() {
  return const_cast<BeersLpRoutes*>(
      static_cast<const HighsLpBackend*>(this)->routes());
}

// ---- Solve ----------------------------------------------------------------------

LpReturn HighsLpBackend::applyRequest(const LpSolveRequest& request,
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
  saved.ipm_basis_cleanup_set = false;

  if (request.time_limit < kLpInf) {
    saved.time_limit = options.time_limit;
    saved.time_limit_set = true;
    // Never negative: IPX and HiPO read a negative limit as "none".
    status = worseStatus(
        status,
        highs_.setOptionValue(
            "time_limit", std::max(highs_.getRunTime() + request.time_limit, 0.0)));
  }
  if (request.objective_cutoff < kLpInf) {
    saved.objective_bound = options.objective_bound;
    saved.objective_bound_set = true;
    status = worseStatus(status, highs_.setOptionValue(
                                     "objective_bound", request.objective_cutoff));
  }
  if (request.iteration_limit < kLpCountInf) {
    saved.simplex_iteration_limit = options.simplex_iteration_limit;
    saved.simplex_iteration_limit_set = true;
    status = worseStatus(
        status, highs_.setOptionValue("simplex_iteration_limit",
                                      lp_iface_highs::countToHighs(request.iteration_limit)));
  }
  if (request.ipm_iteration_limit < kLpCountInf) {
    saved.ipm_iteration_limit = options.ipm_iteration_limit;
    saved.ipm_iteration_limit_set = true;
    status = worseStatus(
        status,
        highs_.setOptionValue("ipm_iteration_limit",
                              lp_iface_highs::countToHighs(request.ipm_iteration_limit)));
  }
  if (request.presolve != LpToggle::kDefault) {
    saved.presolve = options.presolve;
    saved.presolve_set = true;
    status = worseStatus(
        status,
        highs_.setOptionValue("presolve", lp_iface_highs::toggleString(request.presolve)));
  }
  if (request.crossover != LpToggle::kDefault) {
    saved.run_crossover = options.run_crossover;
    saved.run_crossover_set = true;
    status = worseStatus(
        status, highs_.setOptionValue("run_crossover",
                                      lp_iface_highs::toggleString(request.crossover)));
  }
  if (request.crossover_cleanup == LpToggle::kOff &&
      highs_.ipmBasisCleanup()) {
    saved.ipm_basis_cleanup_set = true;
    highs_.setIpmBasisCleanup(false);
  }
  if (request.method != LpMethod::kDefault) {
    saved.solver = options.solver;
    saved.solver_set = true;
    switch (request.method) {
      case LpMethod::kDefault:
        break;
      case LpMethod::kDualSimplex:
      case LpMethod::kPrimalSimplex: {
        status = worseStatus(status, highs_.setOptionValue("solver", kSimplexString));
        const HighsInt strategy = request.method == LpMethod::kDualSimplex
                                      ? kSimplexStrategyDual
                                      : kSimplexStrategyPrimal;
        // Only an actual change is written (and restored): setOptionValue
        // is a linear option-name scan, and a node LP passes its method on
        // every re-solve.
        if (options.simplex_strategy != strategy) {
          saved.simplex_strategy = options.simplex_strategy;
          saved.simplex_strategy_set = true;
          status = worseStatus(
              status, highs_.setOptionValue("simplex_strategy", strategy));
        }
        break;
      }
      case LpMethod::kBarrier:
        status = worseStatus(status,
                             highs_.setOptionValue("solver", config_.barrier_solver));
        break;
      case LpMethod::kFirstOrder:
        status = worseStatus(status, highs_.setOptionValue("solver", kPdlpString));
        break;
    }
  }
  // Thread policy: applied at solve time, not restored (the next solve sets
  // it again; beers/mip/HighsAuxiliarySolve.h).  Only an actual change is
  // written: setOptionValue is a linear option-name scan, and the λ-cleanup
  // and DVS LPs pass this policy on every one of their many tiny re-solves.
  if (settings_.threads == LpThreads::kSerial) {
    const HighsInt threads = auxiliarySolveThreads();
    if (options.threads != threads)
      status =
          worseStatus(status, highs_.setOptionValue("threads", threads));
    if (options.parallel != kHighsOffString)
      status = worseStatus(status,
                           highs_.setOptionValue("parallel", kHighsOffString));
  } else if (settings_.threads == LpThreads::kFixed) {
    if (options.threads != HighsInt{settings_.num_threads})
      status = worseStatus(
          status,
          highs_.setOptionValue("threads", HighsInt{settings_.num_threads}));
  }
  return returnFromHighs(status);
}

void HighsLpBackend::restoreRequest(const SavedOptions& saved) {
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
  if (saved.ipm_basis_cleanup_set) highs_.setIpmBasisCleanup(true);
  if (saved.simplex_strategy_set)
    highs_.setOptionValue("simplex_strategy", saved.simplex_strategy);
  if (saved.solver_set) highs_.setOptionValue("solver", saved.solver);
}

void HighsLpBackend::armCallback(const LpSolveRequest& request,
                                 double native_work_stop) {
  work_stop_ = native_work_stop;
  interrupt_ = request.interrupt;
  work_stop_fired_ = false;
  interrupt_fired_ = false;
  const bool needed =
      native_work_stop < kLpInf || interrupt_ != nullptr || bool(chain_);
  if (!needed) {
    disarmCallback();
    return;
  }
  if (!callback_installed_) {
    HighsLpBackend* self = this;
    highs_.setCallback(
        [self](int callback_type, const std::string& message,
               const HighsCallbackOutput* data_out,
               HighsCallbackInput* data_in, void* user_data) {
          const bool fired =
              callback_type == kCallbackSimplexInterrupt &&
              self->nativeEffort() > self->work_stop_;
          const bool flag =
              self->interrupt_ != nullptr &&
              self->interrupt_->load(std::memory_order_relaxed);
          const bool ours = fired || flag;
          if (flag) {
            self->interrupt_fired_ = true;
          } else if (fired && !self->interrupt_fired_) {
            self->work_stop_fired_ = true;
          }
          data_in->user_interrupt = ours;
          if (self->chain_) {
            self->chain_(callback_type, message, data_out, data_in,
                         self->chain_data_);
            if (data_in->user_interrupt && !ours)
              self->interrupt_fired_ = true;
            data_in->user_interrupt = data_in->user_interrupt || ours;
          }
          (void)user_data;
        },
        nullptr);
    callback_installed_ = true;
  }
  highs_.startCallback(kCallbackSimplexInterrupt);
  // The IPM interrupt point serves the flag and the chain; the work stop is
  // simplex-only (IPM counts no ticks).
  if (interrupt_ != nullptr || bool(chain_))
    highs_.startCallback(kCallbackIpmInterrupt);
  else
    highs_.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = true;
}

void HighsLpBackend::disarmCallback() {
  if (!callback_started_) return;
  highs_.stopCallback(kCallbackSimplexInterrupt);
  highs_.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = false;
}

void HighsLpBackend::fillResult(HighsStatus call_status,
                                LpSolveResult& result) const {
  const BeersSimplexAnswerNote& note = highs_.simplexAnswerNote();
  if (note.path == BeersSimplexAnswerNote::kUnanswered) {
    // The simplex solver's own path left the request unanswered: no
    // status, no solution, the trivial bound of the model's sense, and the
    // iterations it spent (until the next solve)
    result = LpSolveResult();
    result.status = LpStatus::kUnknown;
    result.call_status = LpReturn::kError;
    result.native_status = static_cast<int>(HighsModelStatus::kSolveError);
    result.objective =
        highs_.getLp().sense_ == ObjSense::kMaximize ? kLpInf : -kLpInf;
    result.basis_valid = highs_.basisValid();
    result.simplex_iterations =
        std::max<LpCount>(0, highs_.getInfo().simplex_iteration_count);
    result.ipm_iterations = 0;
    result.crossover_iterations = 0;
    result.primal_status = LpSolutionStatus::kNone;
    result.dual_status = LpSolutionStatus::kNone;
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    result.route = LpSolveRoute::kDeclined;
    return;
  }
  const HighsModelStatus model_status = highs_.getModelStatus();
  const HighsInfo& info = highs_.getInfo();
  result.call_status = returnFromHighs(call_status);
  result.native_status = static_cast<int>(model_status);
  result.status = statusFromHighs(model_status);
  if (model_status == HighsModelStatus::kModelEmpty) {
    // No columns, so every row activity is 0: infeasible iff some row's
    // bounds exclude 0 (beyond the primal feasibility tolerance).
    const HighsLp& lp = highs_.getLp();
    const double tol = solved_primal_tolerance_ >= 0
                           ? solved_primal_tolerance_
                           : highs_.getOptions().primal_feasibility_tolerance;
    result.status = LpStatus::kOptimal;
    for (HighsInt i = 0; i < lp.num_row_; i++)
      if (lp.row_lower_[i] > tol || lp.row_upper_[i] < -tol) {
        result.status = LpStatus::kInfeasible;
        break;
      }
  }
  if (model_status == HighsModelStatus::kInterrupt && work_stop_fired_ &&
      !interrupt_fired_)
    result.status = LpStatus::kWorkLimit;
  result.objective = info.objective_function_value;
  // An LP without columns: its objective is the offset (HiGHS invalidates
  // its info and reports 0).
  if (model_status == HighsModelStatus::kModelEmpty)
    result.objective = highs_.getLp().offset_;
  result.primal_status = lp_iface_highs::solutionStatusFromHighs(info.primal_solution_status);
  result.dual_status = lp_iface_highs::solutionStatusFromHighs(info.dual_solution_status);
  result.basis_valid = info.basis_validity == kBasisValidityValid;
  // HiGHS reports an unknown measure as kHighsIllegalInfeasibilityMeasure,
  // which is +infinity: the neutral kLpInf (asserted at construction).
  result.max_primal_infeasibility = info.max_primal_infeasibility;
  result.max_dual_infeasibility = info.max_dual_infeasibility;
  result.simplex_iterations = info.simplex_iteration_count;
  result.ipm_iterations = info.ipm_iteration_count;
  result.crossover_iterations = info.crossover_iteration_count;
  if (call_status == HighsStatus::kError) {
    // run() can fail before solving (a kFixed thread mismatch), leaving the
    // previous solve's model status and info in place: report none of it.
    // native_status keeps the raw model status for diagnostics.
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
  if (note.path == BeersSimplexAnswerNote::kOwn) {
    // Answered by the simplex solver's own path: a stop at the request's
    // work stop is the interface's work limit
    if (note.work_stop && model_status == HighsModelStatus::kInterrupt)
      result.status = LpStatus::kWorkLimit;
    result.max_step_work = note.max_step_work;
    result.route = LpSolveRoute::kSpecialised;
  }
}

LpReturn HighsLpBackend::solveNative(const LpSolveRequest& request,
                                     double native_work_stop,
                                     LpSolveResult& result) {
  // Refusals come first, so a refused request has no side effect at all
  // (not even the kCold clear).
  bool refuse = request.objective_cutoff < kLpInf &&
                highs_.getLp().sense_ == ObjSense::kMaximize;
  uint32_t needed = 0;
  if (request.method == LpMethod::kPrimalSimplex)
    needed = kLpCapabilityPrimalSimplex;
  else if (request.method == LpMethod::kBarrier)
    needed = kLpCapabilityBarrier;
  else if (request.method == LpMethod::kFirstOrder)
    needed = kLpCapabilityFirstOrder;
  if (request.crossover != LpToggle::kDefault)
    needed |= kLpCapabilityCrossover;
  if ((capabilities() & needed) != needed) refuse = true;
  if (refuse) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    return LpReturn::kError;
  }

  const auto whole_start=std::chrono::steady_clock::now();
  // BEERS_LP_SLOW_LOG=S[,bt] (diagnostic): one stderr line per solve taking
  // more than S seconds (hints, time limit handed in, outcome, method / IPM
  // / crossover iterations); ",bt" adds the caller's backtrace where the C
  // library provides one.  A composite owner's engine-answered solves never
  // reach this backend; its declined ones arrive here as the fallback.
  static const double slow_log = lp_iface_highs::slowLogSeconds();
  static const bool slow_bt = lp_iface_highs::slowLogBacktrace();
  struct SlowScope {
    const LpSolveRequest& q; const LpSolveResult& r;
    std::chrono::steady_clock::time_point t0;
    ~SlowScope() {
      if (slow_log < 0) return;
      const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      if (w <= slow_log) return;
      std::fprintf(stderr, "LPSLOW s=%.3f hints=0x%x tlim=%.3f ilim=%lld status=%d it=%lld\n",
                   w, unsigned(q.hints), q.time_limit, (long long)q.iteration_limit, int(r.status),
                   (long long)r.simplex_iterations);
      std::fprintf(stderr, "LPSLOW+ method=%d ipm=%lld xo=%lld start=%d presolve=%d\n", int(q.method),
                   (long long)r.ipm_iterations, (long long)r.crossover_iterations, int(q.start), int(q.presolve));
#if defined(BEERS_HAVE_BACKTRACE)
      if (slow_bt) {
        void* bt[24];
        const int nb = backtrace(bt, 24);
        backtrace_symbols_fd(bt, nb, 2);
      }
#else
      (void)slow_bt;
#endif
    }
  } slow_scope{request, result, whole_start};

  // Restores the request's option overrides, stops the callback and drops
  // the pointer to the caller's flag on every exit, exceptions included.
  struct RequestScope {
    HighsLpBackend& self;
    SavedOptions saved;
    explicit RequestScope(HighsLpBackend& backend) : self(backend) {}
    ~RequestScope() {
      self.disarmCallback();
      self.restoreRequest(saved);
      self.interrupt_ = nullptr;
      self.work_stop_ = kLpInf;
    }
  } scope(*this);

  // The time spent before the call comes off the request's time limit.
  LpSolveRequest native_request = request;
  if (native_request.time_limit < kLpInf)
    native_request.time_limit = std::max(
        0.0, native_request.time_limit -
                 std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - whole_start)
                     .count());
  if (applyRequest(native_request, scope.saved) == LpReturn::kError) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    return LpReturn::kError;
  }
  // An LP whose simplex solver has routes of its own: every request goes
  // to them first (they take the start, the method and the limits from
  // the request, and leave what they do not take to the object).
  const bool routed = lp_iface_highs::takesAnyHints(highs_);
  // After the options are in, so a refused request leaves the basis alone.
  if (request.start == LpStart::kCold && !routed) highs_.clearSolver();
  armCallback(native_request, native_work_stop);
  // Under the auxiliary and the block clock the presolve is counted work,
  // so a work stop bounds it too: what is left of the stop, in presolve
  // units.
  struct PresolveLimitScope {
    Highs* highs = nullptr;
    ~PresolveLimitScope() {
      if (highs) highs->setPresolveWorkLimit(kHighsInf);
    }
  } presolve_limit_scope;
  if (config_.work == HighsLpWork::kBlock && native_work_stop < kLpInf) {
    // The request's own limit where that is the stop (no deadline): the
    // difference to the stop would round.
    const double left = request.work_deadline < kLpInf
                            ? std::max(0.0, native_work_stop - nativeEffort())
                            : request.work_limit;
    highs_.setPresolveWorkLimit(left / kPolicyTicksPerPresolveWork);
    presolve_limit_scope.highs = &highs_;
  } else if (config_.work == HighsLpWork::kAuxiliary &&
             native_work_stop < kLpInf) {
    highs_.setPresolveWorkLimit(
        std::max(0.0, native_work_stop - nativeEffort()) /
        kAuxTicksPerPresolveWork);
    presolve_limit_scope.highs = &highs_;
  }

  // A simplex solve goes through the object's warm re-solve entry, with
  // the request (the time left after the set-up above) travelling along.
  HighsStatus call_status;
  if (routed ||
      lp_iface_highs::solvesBySimplex(request.method, highs_.getOptions())) {
    BeersSimplexRequest simplex_request =
        lp_iface_highs::simplexRequest(config_.entry, native_request);
    // A callback chain must see every iteration: the routes leave the
    // request to the object's own solve
    simplex_request.callback_required = bool(chain_);
    if (routed && native_work_stop < kLpInf) {
      simplex_request.work_stop = native_work_stop;
      simplex_request.work_clock = &HighsLpBackend::workClockOf;
      simplex_request.work_clock_data = this;
    }
    call_status = highs_.resolve(simplex_request);
  } else {
    call_status = config_.entry == HighsLpEntry::kRun ? highs_.run()
                                                      : highs_.optimizeLp();
  }

  // HiGHS fixes crossings below the primal feasibility tolerance in place.
  if (num_crossed_ > 0) recountCrossed();
  solved_primal_tolerance_ = highs_.getOptions().primal_feasibility_tolerance;
  fillResult(call_status, result);
  result.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-whole_start).count();
  return result.call_status;
}

double HighsLpBackend::workClockOf(const void* data) {
  return static_cast<const HighsLpBackend*>(data)->nativeEffort();
}

LpReturn HighsLpBackend::currentSolveState(LpSolveResult& state) const {
  state = LpSolveResult();
  // An unanswered request reads so until the next solve
  if (highs_.simplexAnswerNote().path == BeersSimplexAnswerNote::kUnanswered) {
    fillResult(HighsStatus::kOk, state);
    return LpReturn::kOk;
  }
  // No solve outcome (nothing loaded, never solved, or invalidated by an
  // edit): report nothing.  This also avoids HighsInfo::valid, which HiGHS
  // leaves uninitialised until the first model load.
  if (highs_.getModelStatus() == HighsModelStatus::kNotset) {
    state.native_status = static_cast<int>(HighsModelStatus::kNotset);
    state.status = LpStatus::kNotSolved;
    return LpReturn::kWarning;
  }
  fillResult(HighsStatus::kOk, state);
  return highs_.getInfo().valid ? LpReturn::kOk : LpReturn::kWarning;
}

HighsLpBackend::NativeWork HighsLpBackend::nativeWorkOf(const Highs& solver) {
  NativeWork work;
  work.update = solver.cumulativeSyntheticTick();
  work.build = solver.cumulativeBuildSyntheticTick();
  work.scan = solver.cumulativeScanWork();
  work.presolve = solver.cumulativePresolveWork();
  work.postsolve = solver.cumulativePostsolveWork();
  work.run_time = solver.getRunTime();
  return work;
}

// ---- Results --------------------------------------------------------------------

bool HighsLpBackend::primalValuesValid() const {
  return highs_.primalValuesValid();
}

bool HighsLpBackend::dualValuesValid() const {
  return highs_.dualValuesValid();
}

// One vector at a time, without a copy while the simplex solver holds the
// answer (Highs::getSolutionVector)
const std::vector<double>& HighsLpBackend::colValues() const {
  return highs_.getSolutionVector(BeersSimplexVector::kColValue);
}

const std::vector<double>& HighsLpBackend::colDuals() const {
  return highs_.getSolutionVector(BeersSimplexVector::kColDual);
}

const std::vector<double>& HighsLpBackend::rowValues() const {
  return highs_.getSolutionVector(BeersSimplexVector::kRowValue);
}

const std::vector<double>& HighsLpBackend::rowDuals() const {
  return highs_.getSolutionVector(BeersSimplexVector::kRowDual);
}

double HighsLpBackend::objectiveValue() const {
  // The simplex solver's own report of its answer, when it holds one
  double value = 0;
  if (highs_.simplexAnswerObjective(value)) return value;
  // An LP without columns (kModelEmpty): the offset, as fillResult reports.
  if (highs_.getModelStatus() == HighsModelStatus::kModelEmpty)
    return highs_.getLp().offset_;
  return highs_.getInfo().objective_function_value;
}

std::vector<double>& HighsLpBackend::mutableColValues() {
  return highs_.mutableSolutionVector(BeersSimplexVector::kColValue);
}

std::vector<double>& HighsLpBackend::mutableColDuals() {
  return highs_.mutableSolutionVector(BeersSimplexVector::kColDual);
}

void HighsLpBackend::deferDualExport() { highs_.deferSimplexDualExport(); }

// ---- Optional queries ---------------------------------------------------------

LpReturn HighsLpBackend::getFarkasRay(bool& has_ray,
                                      LpSparseVector& multipliers) {
  const LpIndex num_row = numRows();
  if (scratch_.size != num_row) scratch_.setup(num_row);
  has_ray = false;
  const HighsStatus status = highs_.getDualRaySparse(has_ray, scratch_);
  if (status == HighsStatus::kError || !has_ray) {
    has_ray = false;
    lp_iface_highs::prepareDense(num_row, multipliers);
    return returnFromHighs(status);
  }
  lp_iface_highs::copySparse(scratch_, num_row, -1.0, multipliers);
  return returnFromHighs(status);
}

bool HighsLpBackend::hasFactorization() const { return highs_.hasInvert(); }

const LpIndex* HighsLpBackend::basicHeader() const {
  if (!highs_.hasInvert()) return nullptr;
  const HighsInt* header = highs_.getBasicVariablesArray();
  if (!convert_index_) return reinterpret_cast<const LpIndex*>(header);
  const LpIndex num_row = numRows();
  header_scratch_.resize(num_row);
  for (LpIndex i = 0; i < num_row; i++)
    header_scratch_[i] = static_cast<LpIndex>(header[i]);
  return header_scratch_.data();
}

LpReturn HighsLpBackend::basisInverseRow(LpIndex position,
                                         LpSparseVector& row) {
  const LpIndex num_row = numRows();
  if (!highs_.hasInvert() || position < 0 || position >= num_row) {
    lp_iface_highs::prepareDense(num_row, row);
    return LpReturn::kError;
  }
  if (scratch_.size != num_row) scratch_.setup(num_row);
  const HighsStatus status =
      highs_.getBasisInverseRowSparse(position, scratch_);
  lp_iface_highs::copySparse(scratch_, num_row, 1.0, row);
  return returnFromHighs(status);
}

LpReturn HighsLpBackend::basisInverseRowDense(LpIndex position, double* row) {
  if (row == nullptr) return LpReturn::kError;
  return returnFromHighs(
      highs_.getBasisInverseRow(position, row, nullptr, nullptr));
}

LpReturn HighsLpBackend::tableauRow(LpIndex position, LpSparseVector& row,
                                    const LpSparseVector* binv_row) {
  const LpIndex num_col = numCols();
  // Cleared first, so an error leaves an empty vector.  On success
  // getReducedRow overwrites every entry of the dense row and lists the
  // nonzeros in column order.
  lp_iface_highs::prepareDense(num_col, row);
  // getReducedRow reads binv_row densely over num_row entries.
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

LpReturn HighsLpBackend::tableauRowDense(LpIndex position, double* row,
                                        const double* binv_row) {
  if (row == nullptr) return LpReturn::kError;
  return returnFromHighs(
      highs_.getReducedRow(position, row, nullptr, nullptr, binv_row));
}

LpReturn HighsLpBackend::tableauColumn(LpIndex col, LpSparseVector& column) {
  const LpIndex num_row = numRows();
  lp_iface_highs::prepareDense(num_row, column);
  // The indexed form, so the nonzeros keep the order the FTRAN produced
  // them in (what a raw getReducedColumn caller with an index buffer reads;
  // the dual-vertex search's ratio test breaks ties in that order).  The
  // dense values are the same either way.  Highs::basisSolveInterface's
  // branch for a result whose nonzeros are "not known" (count > num_row)
  // assigns `solution_num_nz = 0` to the pointer and then dereferences it,
  // but it is unreachable here: basisSolveInterface starts the FTRAN with
  // a known count, and HFactor::ftranCall then reIndex()es, which leaves
  // count <= num_row (kept below 10% density, rebuilt otherwise).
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
    lp_iface_highs::prepareDense(num_row, column);
    return LpReturn::kError;
  }
  column.count = static_cast<LpIndex>(count);
  return returnFromHighs(status);
}

LpReturn HighsLpBackend::setPrimalStart(LpIndex num,
                                        const double* col_values) {
  if (col_values == nullptr || num != numCols() || num <= 0)
    return LpReturn::kError;
  HighsSolution start;
  start.col_value.assign(col_values, col_values + num);
  return returnFromHighs(highs_.setSolution(start));
}

const double* HighsLpBackend::dualEdgeWeights() const {
  return highs_.getDualEdgeWeights();
}

LpReturn HighsLpBackend::saveIterate() {
  return returnFromHighs(highs_.putIterate());
}


LpReturn HighsLpBackend::restoreIterate() {
  return returnFromHighs(highs_.getIterate());
}

void HighsLpBackend::notifyExternalChange(uint32_t changes) {
  if (changes) highs_.dropSimplexRetainedStates();
  LpSolverInterface::notifyExternalChange(changes);
  if (changes & (kLpExternalChangeBounds | kLpExternalChangeStructure))
    recountCrossed();
}

// ---- HiGHS-only set-up ---------------------------------------------------------

HighsStatus HighsLpBackend::passHighsOptions(const HighsOptions& options) {
  notifyDelegateOwner(LpDelegateEvent::kOptions);
  highs_.dropSimplexRetainedStates();
  const HighsStatus status = highs_.passOptions(options);
  return worseStatus(status, enforceInfiniteBound());
}

HighsStatus HighsLpBackend::enforceInfiniteBound() {
  if (highs_.getOptions().infinite_bound == kLpInfiniteBound)
    return HighsStatus::kOk;
  highs_.setOptionValue("infinite_bound", kLpInfiniteBound);
  return HighsStatus::kWarning;
}

void HighsLpBackend::setProfiling(HighsProfiling* profiling) {
  highs_.setProfiling(profiling);
}

void HighsLpBackend::initializeSingleThreadedProfiling(
    HighsProfiling* profiling) {
  highs_.initializeSingleThreadedProfiling(profiling);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                bool value) {
  if (name == "infinite_bound") return HighsStatus::kError;
  notifyDelegateOwner(LpDelegateEvent::kOptions);
  highs_.dropSimplexRetainedStates();
  return highs_.setOptionValue(name, value);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                HighsInt value) {
  if (name == "infinite_bound") return HighsStatus::kError;
  notifyDelegateOwner(LpDelegateEvent::kOptions);
  highs_.dropSimplexRetainedStates();
  return highs_.setOptionValue(name, value);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                double value) {
  if (name == "infinite_bound") return HighsStatus::kError;
  notifyDelegateOwner(LpDelegateEvent::kOptions);
  highs_.dropSimplexRetainedStates();
  return highs_.setOptionValue(name, value);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                const std::string& value) {
  if (name == "infinite_bound") return HighsStatus::kError;
  notifyDelegateOwner(LpDelegateEvent::kOptions);
  highs_.dropSimplexRetainedStates();
  return highs_.setOptionValue(name, value);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                const char* value) {
  return setHighsOptionValue(name, std::string(value));
}

bool HighsLpBackend::barrierSolverAvailable(const std::string& solver) {
  Highs probe;
  probe.setOptionValue("output_flag", false);
  return probe.setOptionValue("solver", solver) == HighsStatus::kOk;
}

void HighsLpBackend::setCallbackChain(HighsCallbackFunctionType chain,
                                      void* chain_data) {
  chain_ = chain;
  chain_data_ = chain_data;
}

void HighsLpBackend::forceIndexConversionForTesting() { convert_index_ = true; }

LpNodeEngine lpNodeEngineFromOptions(const HighsOptions& options) {
  return beers::core::beers_lp_selected(options) ? LpNodeEngine::kBeersLp
                                                 : LpNodeEngine::kNone;
}

std::unique_ptr<LpSolverInterface> createRoutedLpSolver(
    const HighsOptions& options) {
  const LpNodeEngine engine = lpNodeEngineFromOptions(options);
  std::unique_ptr<LpSolverInterface> lp = createLpSolver(engine);
  if (engine == LpNodeEngine::kBeersLp && !options.bilevel_node_lp_cleanup_lane)
    if (HighsLpBackend* backend = HighsLpBackend::from(lp.get()))
      backend->enableCleanupLane(false);
  selectHostSimplexSolver(*lp, options);
  return lp;
}

void selectHostSimplexSolver(LpSolverInterface& lp,
                             const beers::core::FeatureControlFields& controls) {
  HighsLpBackend* backend = HighsLpBackend::from(&lp);
  if (!backend) return;
  if (backend->highs().getOptions().bilevel_simplex_solver !=
      controls.bilevel_simplex_solver)
    backend->setHighsOptionValue("bilevel_simplex_solver",
                                 controls.bilevel_simplex_solver);
}
