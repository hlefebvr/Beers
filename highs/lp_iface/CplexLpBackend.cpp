/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/CplexLpBackend.cpp
 * @brief CPLEX backend (callable C library).  Compiled only with
 * LP_IFACE_HAVE_CPLEX (CMake option LP_IFACE_CPLEX); otherwise this file is
 * empty, so a build that globs the lp_iface sources stays CPLEX-free.
 *
 * Conventions and the status table: lp_solver_interface.md, "Stage 5a".
 */
#ifdef LP_IFACE_HAVE_CPLEX

#include "lp_iface/CplexLpBackend.h"

#include <ilcplex/cplex.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <type_traits>

static_assert(std::is_same<LpIndex, int>::value,
              "the CPLEX backend passes LpIndex arrays as CPLEX int arrays");
static_assert(std::is_same<CPXENVptr, cpxenv*>::value &&
                  std::is_same<CPXLPptr, cpxlp*>::value,
              "CplexLpBackend.h forward-declares CPLEX's handle types");

// Named, not anonymous: the library may be built as a unity build.
namespace lp_iface_cplex {

const double kCpxInf = CPX_INFBOUND;
// CPLEX's largest accepted time / deterministic time limit.
const double kCpxMaxLimit = 1e75;
// CPLEX's largest iteration limit (CPXinfolongparam on CPX_PARAM_ITLIM).
const long long kCpxMaxIterations = 9223372036800000000LL;
// CPLEX's default (no limit) for CPX_PARAM_OBJULIM / -OBJLLIM.
const double kCpxNoObjLimit = 1e75;

// Input value -> neutral (|v| >= 1e20 is infinite).
double neutral(double v) {
  if (v >= kLpInfiniteBound) return kLpInf;
  if (v <= -kLpInfiniteBound) return -kLpInf;
  return v;
}

// Neutral value -> CPLEX (infinite -> +-CPX_INFBOUND).
double toCpx(double v) {
  if (v >= kLpInfiniteBound) return kCpxInf;
  if (v <= -kLpInfiniteBound) return -kCpxInf;
  return v;
}

// The single value a crossed pair [lo > up] is held at: HiGHS's rule for
// a crossing below the tolerance (infeasibleBoundsOk): the lower bound if
// it is an integer, else the upper bound if it is, else the midpoint.
double snapCrossed(double lo, double up) {
  if (lo == std::floor(lo + 0.5)) return lo;
  if (up == std::floor(up + 0.5)) return up;
  return 0.5 * (lo + up);
}

// The CPLEX bounds for a column: crossed bounds become the snap value (the
// true ones stay in the mirror; a solve answers a wide crossing itself and
// snaps a narrow one).
void colForm(double lower, double upper, double& lb, double& ub) {
  const double lo = neutral(lower), up = neutral(upper);
  if (lo > up) {
    lb = ub = toCpx(snapCrossed(lo, up));
  } else {
    lb = toCpx(lo);
    ub = toCpx(up);
  }
}

int objsen(LpSense sense) {
  return sense == LpSense::kMaximize ? CPX_MAX : CPX_MIN;
}

LpReturn ret(int status) { return status == 0 ? LpReturn::kOk : LpReturn::kError; }

void prepareDense(LpIndex dim, LpSparseVector& v) {
  if (v.dim != dim || static_cast<LpIndex>(v.array.size()) != dim)
    v.setup(dim);
  else
    v.clear();
}

// List the nonzeros of v.array (dimension v.dim) in index order.
void indexDense(LpSparseVector& v) {
  v.count = 0;
  for (LpIndex i = 0; i < v.dim; i++)
    if (v.array[i] != 0.0) v.index[v.count++] = i;
}

// A pointer CPLEX may read even for zero entries (it rejects some nulls).
template <typename T>
const T* dataOr(const std::vector<T>& v, const T* fallback) {
  return v.empty() ? fallback : v.data();
}

// Saves CPLEX parameters before a solve sets them, restores them after.
class ParamScope {
 public:
  explicit ParamScope(CPXENVptr env) : env_(env) {}
  ~ParamScope() {
    for (size_t k = saved_.size(); k-- > 0;) {
      const Saved& s = saved_[k];
      if (s.type == CPX_PARAMTYPE_INT)
        CPXsetintparam(env_, s.which, static_cast<CPXINT>(s.i));
      else if (s.type == CPX_PARAMTYPE_LONG)
        CPXsetlongparam(env_, s.which, static_cast<CPXLONG>(s.i));
      else
        CPXsetdblparam(env_, s.which, s.d);
    }
  }
  int setInt(int which, int value) {
    Saved s{which, CPX_PARAMTYPE_INT, 0, 0.0};
    CPXINT old = 0;
    int status = CPXgetintparam(env_, which, &old);
    if (status) return status;
    s.i = old;
    saved_.push_back(s);
    return CPXsetintparam(env_, which, value);
  }
  int setLong(int which, long long value) {
    Saved s{which, CPX_PARAMTYPE_LONG, 0, 0.0};
    CPXLONG old = 0;
    int status = CPXgetlongparam(env_, which, &old);
    if (status) return status;
    s.i = old;
    saved_.push_back(s);
    return CPXsetlongparam(env_, which, static_cast<CPXLONG>(value));
  }
  int setDbl(int which, double value) {
    Saved s{which, CPX_PARAMTYPE_DOUBLE, 0, 0.0};
    double old = 0;
    int status = CPXgetdblparam(env_, which, &old);
    if (status) return status;
    s.d = old;
    saved_.push_back(s);
    return CPXsetdblparam(env_, which, value);
  }

 private:
  struct Saved {
    int which;
    int type;
    long long i;
    double d;
  };
  CPXENVptr env_;
  std::vector<Saved> saved_;
};

int CPXPUBLIC lpCallback(CPXCENVptr, void*, int, void* handle) {
  return static_cast<CplexLpBackend*>(handle)->pollInterrupt();
}

double clampLimit(double v) {
  return std::min(std::max(v, 0.0), kCpxMaxLimit);
}

}  // namespace lp_iface_cplex

// ---- Mappings -----------------------------------------------------------------

LpStatus CplexLpBackend::statusFromCplex(int stat) {
  switch (stat) {
    case 0:
      return LpStatus::kNotSolved;
    case CPX_STAT_OPTIMAL:
      return LpStatus::kOptimal;
    case CPX_STAT_INFEASIBLE:
      return LpStatus::kInfeasible;
    case CPX_STAT_UNBOUNDED:
      return LpStatus::kUnbounded;
    case CPX_STAT_INForUNBD:
      return LpStatus::kUnboundedOrInfeasible;
    case CPX_STAT_ABORT_OBJ_LIM:
    case CPX_STAT_ABORT_DUAL_OBJ_LIM:
      return LpStatus::kObjectiveCutoff;
    case CPX_STAT_ABORT_IT_LIM:
      return LpStatus::kIterationLimit;
    case CPX_STAT_ABORT_TIME_LIM:
      return LpStatus::kTimeLimit;
    case CPX_STAT_ABORT_DETTIME_LIM:
      return LpStatus::kWorkLimit;
    case CPX_STAT_ABORT_USER:
      return LpStatus::kInterrupted;
    case CPX_STAT_OPTIMAL_INFEAS:
    case CPX_STAT_NUM_BEST:
    case CPX_STAT_FEASIBLE:
    case CPX_STAT_ABORT_PRIM_OBJ_LIM:
    case CPX_STAT_OPTIMAL_FACE_UNBOUNDED:
      return LpStatus::kUnknown;
    default:
      return LpStatus::kError;
  }
}

bool CplexLpBackend::rowForm(double lower, double upper, char& sense,
                             double& rhs, double& range) {
  const double lo = lp_iface_cplex::neutral(lower);
  const double up = lp_iface_cplex::neutral(upper);
  range = 0.0;
  if (lo > up) {
    // Crossed: no CPLEX row says this.  The placeholder is an equality at
    // the snap value (what HiGHS solves with a crossing below the primal
    // feasibility tolerance); a wider crossing is answered at the solve.
    sense = 'E';
    rhs = lp_iface_cplex::toCpx(lp_iface_cplex::snapCrossed(lo, up));
    return false;
  }
  if (lo == -kLpInf && up == kLpInf) {
    sense = 'L';
    rhs = lp_iface_cplex::kCpxInf;
  } else if (lo == -kLpInf) {
    sense = 'L';
    rhs = lp_iface_cplex::toCpx(up);
  } else if (up == kLpInf) {
    sense = 'G';
    rhs = lp_iface_cplex::toCpx(lo);
  } else if (lo == up) {
    sense = 'E';
    rhs = lo;
  } else {
    sense = 'R';
    rhs = lo;
    // CPLEX's range is [rhs, rhs + rngval]: pick rngval so that the upper
    // end is the caller's value exactly when a double allows it.
    // Not every pair has one (the sums lo + r are on lo's grid): take the
    // closest, at most a few ulps of range away.
    range = up - lo;
    double best = range;
    double best_error = std::fabs((lo + range) - up);
    for (int direction = -1; direction <= 1 && best_error > 0; direction += 2) {
      double r = range;
      for (int k = 0; k < 4 && best_error > 0; k++) {
        r = std::nextafter(r, direction > 0 ? kLpInf : 0.0);
        const double error = std::fabs((lo + r) - up);
        if (r > 0 && error < best_error) {
          best = r;
          best_error = error;
        }
      }
    }
    range = best;
  }
  return true;
}

// ---- Lifecycle ------------------------------------------------------------------

CplexLpBackend::CplexLpBackend() {
  int status = 0;
  env_ = CPXopenCPLEX(&status);
  if (env_ == nullptr) {
    char buffer[CPXMESSAGEBUFSIZE];
    construction_error_ = std::string("CPLEX environment not opened: ") +
                          (CPXgeterrorstring(nullptr, status, buffer)
                               ? buffer
                               : std::to_string(status));
    return;
  }
  CPXsetintparam(env_, CPX_PARAM_SCRIND, CPX_OFF);
  // One thread unless asked (stage 5b): CPLEX's own default (0) is its
  // automatic count, which lets CPXlpopt and the barrier take every core
  // for an instance whose policy is kInherit (the node LP, the M7 barrier
  // recovery).  HiGHS's LP solves are serial unless `parallel` is on, so
  // this matches it; only a kFixed policy chooses more (configure()), and
  // clone() copies the value.  CPLEX's barrier, concurrent (CPXlpopt) and
  // sifting threads are all bounded by this parameter (barrier and CPXlpopt
  // at 1: user+sys CPU / wall 1.00 on the ex9_50_50 root LP).
  CPXsetintparam(env_, CPX_PARAM_THREADS, 1);
  // No list of changed parameters at the start of each optimization.  CPLEX
  // builds that list (a scan of its whole parameter table, a binary search
  // per entry) on every optimizer call even with no output channel; on the
  // node LP's warm re-solves it was most of the per-call cost (a
  // 0-iteration dual re-solve of a 46-row LP: 24 us with it, 1.7 us
  // without).  Display only: deterministic time and results are unchanged.
  CPXsetintparam(env_, CPX_PARAM_PARAMDISPLAY, CPX_OFF);
  lp_ = CPXcreateprob(env_, &status, "lp_iface");
  if (lp_ == nullptr) {
    construction_error_ = "CPLEX problem not created: " + std::to_string(status);
    return;
  }
  CPXsetterminate(env_, &terminate_);
}

CplexLpBackend::~CplexLpBackend() {
  if (env_ != nullptr) {
    CPXsetterminate(env_, nullptr);
    if (lp_ != nullptr) CPXfreeprob(env_, &lp_);
    CPXcloseCPLEX(&env_);
  }
}

std::unique_ptr<CplexLpBackend> CplexLpBackend::create(std::string* error) {
  std::unique_ptr<CplexLpBackend> backend(new CplexLpBackend());
  if (!backend->ok()) {
    if (error) *error = backend->constructionError();
    return std::unique_ptr<CplexLpBackend>();
  }
  return backend;
}

uint32_t CplexLpBackend::capabilities() const {
  return kLpCapabilityFarkasRay | kLpCapabilityTableau |
         kLpCapabilityDualEdgeWeights | kLpCapabilityBasisEdgeWeights |
         kLpCapabilityPrimalSimplex | kLpCapabilityBarrier |
         kLpCapabilityCrossover | kLpCapabilityPrimalStart;
}

std::unique_ptr<LpSolverInterface> CplexLpBackend::clone() const {
  std::unique_ptr<CplexLpBackend> copy(new CplexLpBackend());
  if (!copy->ok() || !ok()) return std::unique_ptr<LpSolverInterface>();
  // Every parameter that differs from its default, whoever set it.
  int count = 0, surplus = 0;
  CPXgetchgparam(env_, &count, nullptr, 0, &surplus);
  if (surplus < 0) {
    std::vector<int> params(-surplus);
    if (CPXgetchgparam(env_, &count, params.data(), -surplus, &surplus) == 0) {
      for (int k = 0; k < count; k++) {
        const int which = params[k];
        int type = CPX_PARAMTYPE_NONE;
        if (CPXgetparamtype(env_, which, &type)) continue;
        if (type == CPX_PARAMTYPE_INT) {
          CPXINT v;
          if (!CPXgetintparam(env_, which, &v))
            CPXsetintparam(copy->env_, which, v);
        } else if (type == CPX_PARAMTYPE_LONG) {
          CPXLONG v;
          if (!CPXgetlongparam(env_, which, &v))
            CPXsetlongparam(copy->env_, which, v);
        } else if (type == CPX_PARAMTYPE_DOUBLE) {
          double v;
          if (!CPXgetdblparam(env_, which, &v))
            CPXsetdblparam(copy->env_, which, v);
        }
      }
    }
  }
  copy->settings_ = settings_;
  LpModel model;
  if (getModel(model) != LpReturn::kOk ||
      copy->loadModel(std::move(model)) != LpReturn::kOk)
    return std::unique_ptr<LpSolverInterface>();
  if (basisValid()) {
    LpBasis basis;
    getBasis(basis);
    copy->setBasis(basis);
  }
  return std::unique_ptr<LpSolverInterface>(copy.release());
}

LpReturn CplexLpBackend::configure(const LpSettings& settings) {
  if (!ok()) return LpReturn::kError;
  settings_ = settings;
  LpReturn status = LpReturn::kOk;
  // Tolerances outside CPLEX's range [1e-9, 1e-1] are clamped (kWarning).
  const double tol_lo = 1e-9, tol_hi = 1e-1;
  const int tol_params[2] = {CPX_PARAM_EPRHS, CPX_PARAM_EPOPT};
  const double tols[2] = {settings.primal_feasibility_tolerance,
                          settings.dual_feasibility_tolerance};
  for (int k = 0; k < 2; k++) {
    if (tols[k] < 0) continue;
    const double v = std::min(std::max(tols[k], tol_lo), tol_hi);
    if (v != tols[k]) status = lpWorseReturn(status, LpReturn::kWarning);
    status = lpWorseReturn(
        status, lp_iface_cplex::ret(CPXsetdblparam(env_, tol_params[k], v)));
  }
  if (settings.random_seed >= 0)
    status = lpWorseReturn(status, lp_iface_cplex::ret(CPXsetintparam(
                                       env_, CPX_PARAM_RANDOMSEED,
                                       settings.random_seed)));
  if (settings.output != LpToggle::kDefault)
    status = lpWorseReturn(
        status, lp_iface_cplex::ret(CPXsetintparam(
                    env_, CPX_PARAM_SCRIND,
                    settings.output == LpToggle::kOn ? CPX_ON : CPX_OFF)));
  if (settings.presolve != LpToggle::kDefault)
    status = lpWorseReturn(
        status, lp_iface_cplex::ret(CPXsetintparam(
                    env_, CPX_PARAM_PREIND,
                    settings.presolve == LpToggle::kOn ? CPX_ON : CPX_OFF)));
  if (settings.iteration_limit >= 0)
    status = lpWorseReturn(
        status,
        lp_iface_cplex::ret(CPXsetlongparam(
            env_, CPX_PARAM_ITLIM,
            static_cast<CPXLONG>(std::min<long long>(
                settings.iteration_limit, lp_iface_cplex::kCpxMaxIterations)))));
  // Intra-solve parallelism under kInherit: off = one thread; on leaves
  // the count as it is (1 unless a kFixed policy chose more).  CPLEX has no
  // scheduler to inherit a size from, and its own automatic count (0) is
  // every core of the machine, which would oversubscribe a -j run; a caller
  // that wants CPLEX threads names the count with kFixed.  A kSerial or
  // kFixed policy sets the count at each solve.
  if (settings.parallel == LpToggle::kOff &&
      settings.threads == LpThreads::kInherit)
    status = lpWorseReturn(status, lp_iface_cplex::ret(CPXsetintparam(
                                       env_, CPX_PARAM_THREADS, 1)));
  // The method is applied per solve (each maps to its own optimizer call);
  // a first-order method does not exist here.
  if (settings.method == LpMethod::kFirstOrder) status = LpReturn::kError;
  return status;
}

double CplexLpBackend::dualFeasibilityTolerance() const {
  double v = 1e-6;
  if (env_ != nullptr) CPXgetdblparam(env_, CPX_PARAM_EPOPT, &v);
  return v;
}

bool CplexLpBackend::honoursWorkLimit(LpMethod method, LpToggle) const {
  const LpMethod m = method == LpMethod::kDefault ? settings_.method : method;
  return m != LpMethod::kFirstOrder;
}

bool CplexLpBackend::countsAllWork(LpMethod method, LpToggle) const {
  const LpMethod m = method == LpMethod::kDefault ? settings_.method : method;
  return m != LpMethod::kFirstOrder;
}

bool CplexLpBackend::honoursInterrupt(LpMethod method) const {
  const LpMethod m = method == LpMethod::kDefault ? settings_.method : method;
  return m != LpMethod::kFirstOrder;
}

// ---- Model ----------------------------------------------------------------------

void CplexLpBackend::touched(bool structural) {
  crossed_verdict_ = false;
  solve_state_valid_ = false;
  basis_state_ = 0;
  header_state_ = 0;
  primal_valid_ = false;
  dual_valid_ = false;
  if (structural) {
    matrix_valid_ = false;
    dropEmulatedIterate();
  }
}

LpReturn CplexLpBackend::loadModelInternal(const LpModel& model) {
  if (!ok() || !model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  const LpIndex n = model.num_col, m = model.num_row;
  std::vector<char> sense(m);
  std::vector<double> rhs(m), range(m);
  for (LpIndex i = 0; i < m; i++)
    rowForm(model.row_lower[i], model.row_upper[i], sense[i], rhs[i],
            range[i]);
  std::vector<int> count(n);
  for (LpIndex j = 0; j < n; j++)
    count[j] = model.a_start[j + 1] - model.a_start[j];
  std::vector<double> lb(n), ub(n);
  for (LpIndex j = 0; j < n; j++)
    lp_iface_cplex::colForm(model.col_lower[j], model.col_upper[j], lb[j],
                            ub[j]);
  const int zero_int = 0;
  const double zero_dbl = 0.0;
  const char zero_char = 'L';
  int status = CPXcopylp(
      env_, lp_, n, m, lp_iface_cplex::objsen(model.sense),
      lp_iface_cplex::dataOr(model.col_cost, &zero_dbl),
      lp_iface_cplex::dataOr(rhs, &zero_dbl),
      lp_iface_cplex::dataOr(sense, &zero_char),
      lp_iface_cplex::dataOr(model.a_start, &zero_int),
      lp_iface_cplex::dataOr(count, &zero_int),
      lp_iface_cplex::dataOr(model.a_index, &zero_int),
      lp_iface_cplex::dataOr(model.a_value, &zero_dbl),
      lp_iface_cplex::dataOr(lb, &zero_dbl),
      lp_iface_cplex::dataOr(ub, &zero_dbl),
      lp_iface_cplex::dataOr(range, &zero_dbl));
  if (status == 0) status = CPXchgobjoffset(env_, lp_, model.offset);
  if (status != 0) {
    // CPXcopylp may have half-replaced the problem: re-read the mirror.
    // The old model's crossed entries say nothing about what CPLEX holds
    // now, so none is carried over; the count is what CPLEX holds.
    num_crossed_ = 0;
    refreshMirror();
    touched(true);
    return LpReturn::kError;
  }
  sense_ = model.sense;
  offset_ = model.offset;
  col_cost_ = model.col_cost;
  col_lower_.resize(n);
  col_upper_.resize(n);
  for (LpIndex j = 0; j < n; j++) {
    col_lower_[j] = lp_iface_cplex::neutral(model.col_lower[j]);
    col_upper_[j] = lp_iface_cplex::neutral(model.col_upper[j]);
  }
  row_lower_.resize(m);
  row_upper_.resize(m);
  for (LpIndex i = 0; i < m; i++) {
    row_lower_[i] = lp_iface_cplex::neutral(model.row_lower[i]);
    row_upper_[i] = lp_iface_cplex::neutral(model.row_upper[i]);
  }
  row_sense_.swap(sense);
  row_rhs_.swap(rhs);
  recountCrossed();
  cleared_ = false;
  start_pending_ = false;
  touched(true);
  col_value_.assign(n, 0.0);
  col_dual_.assign(n, 0.0);
  row_value_.assign(m, 0.0);
  row_dual_.assign(m, 0.0);
  objective_ = kLpInf;
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::loadModel(const LpModel& model) {
  return loadModelInternal(model);
}

LpReturn CplexLpBackend::loadModel(LpModel&& model) {
  const LpReturn status = loadModelInternal(model);
  if (status == LpReturn::kOk) model.clear();
  return status;
}

void CplexLpBackend::refreshMirror() {
  if (!ok()) return;
  // CPLEX holds a snap-value placeholder for each crossed row or column; keep
  // the true bounds of every crossed entry whose placeholder is still there
  // (a failed call leaves the entries it did not touch as they were).
  struct Crossed {
    bool col;
    LpIndex index;
    double lower, upper;
  };
  std::vector<Crossed> crossed;
  if (num_crossed_ > 0) {
    for (size_t j = 0; j < col_lower_.size(); j++)
      if (col_lower_[j] > col_upper_[j])
        crossed.push_back({true, LpIndex(j), col_lower_[j], col_upper_[j]});
    for (size_t i = 0; i < row_lower_.size(); i++)
      if (row_lower_[i] > row_upper_[i])
        crossed.push_back({false, LpIndex(i), row_lower_[i], row_upper_[i]});
  }
  const int n = CPXgetnumcols(env_, lp_), m = CPXgetnumrows(env_, lp_);
  sense_ = CPXgetobjsen(env_, lp_) == CPX_MAX ? LpSense::kMaximize
                                              : LpSense::kMinimize;
  CPXgetobjoffset(env_, lp_, &offset_);
  col_cost_.assign(n, 0.0);
  col_lower_.assign(n, 0.0);
  col_upper_.assign(n, 0.0);
  if (n > 0) {
    CPXgetobj(env_, lp_, col_cost_.data(), 0, n - 1);
    CPXgetlb(env_, lp_, col_lower_.data(), 0, n - 1);
    CPXgetub(env_, lp_, col_upper_.data(), 0, n - 1);
  }
  for (int j = 0; j < n; j++) {
    col_lower_[j] = lp_iface_cplex::neutral(col_lower_[j]);
    col_upper_[j] = lp_iface_cplex::neutral(col_upper_[j]);
  }
  row_sense_.assign(m, 'L');
  row_rhs_.assign(m, 0.0);
  std::vector<double> range(m, 0.0);
  if (m > 0) {
    CPXgetsense(env_, lp_, row_sense_.data(), 0, m - 1);
    CPXgetrhs(env_, lp_, row_rhs_.data(), 0, m - 1);
    CPXgetrngval(env_, lp_, range.data(), 0, m - 1);
  }
  row_lower_.assign(m, -kLpInf);
  row_upper_.assign(m, kLpInf);
  for (int i = 0; i < m; i++) {
    const double rhs = row_rhs_[i];
    switch (row_sense_[i]) {
      case 'L':
        row_upper_[i] = lp_iface_cplex::neutral(rhs);
        break;
      case 'G':
        row_lower_[i] = lp_iface_cplex::neutral(rhs);
        break;
      case 'E':
        row_lower_[i] = row_upper_[i] = rhs;
        break;
      default:  // 'R': [rhs, rhs + range], or [rhs + range, rhs] if < 0
        row_lower_[i] = range[i] >= 0 ? rhs : rhs + range[i];
        row_upper_[i] = range[i] >= 0 ? rhs + range[i] : rhs;
        break;
    }
  }
  for (const Crossed& c : crossed) {
    const double mid = lp_iface_cplex::neutral(
        lp_iface_cplex::toCpx(lp_iface_cplex::snapCrossed(c.lower, c.upper)));
    if (c.col && c.index < n && col_lower_[c.index] == mid &&
        col_upper_[c.index] == mid) {
      col_lower_[c.index] = c.lower;
      col_upper_[c.index] = c.upper;
    } else if (!c.col && c.index < m && row_sense_[c.index] == 'E' &&
               row_lower_[c.index] == mid) {
      row_lower_[c.index] = c.lower;
      row_upper_[c.index] = c.upper;
    }
  }
  recountCrossed();
}

void CplexLpBackend::recountCrossed() {
  num_crossed_ = 0;
  for (size_t j = 0; j < col_lower_.size(); j++)
    if (col_lower_[j] > col_upper_[j]) num_crossed_++;
  for (size_t i = 0; i < row_lower_.size(); i++)
    if (row_lower_[i] > row_upper_[i]) num_crossed_++;
}

LpIndex CplexLpBackend::numCols() const {
  return static_cast<LpIndex>(col_cost_.size());
}

LpIndex CplexLpBackend::numRows() const {
  return static_cast<LpIndex>(row_lower_.size());
}

LpSense CplexLpBackend::objectiveSense() const { return sense_; }

double CplexLpBackend::objectiveOffset() const { return offset_; }

LpReturn CplexLpBackend::getColCosts(LpIndex from, LpIndex to,
                                     double* cost) const {
  if (from < 0 || to >= numCols() || (from <= to && cost == nullptr))
    return LpReturn::kError;
  for (LpIndex j = from; j <= to; j++) cost[j - from] = col_cost_[j];
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::getColBounds(LpIndex from, LpIndex to, double* lower,
                                      double* upper) const {
  if (from < 0 || to >= numCols()) return LpReturn::kError;
  for (LpIndex j = from; j <= to; j++) {
    if (lower) lower[j - from] = col_lower_[j];
    if (upper) upper[j - from] = col_upper_[j];
  }
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::getRowBounds(LpIndex from, LpIndex to, double* lower,
                                      double* upper) const {
  if (from < 0 || to >= numRows()) return LpReturn::kError;
  for (LpIndex i = from; i <= to; i++) {
    if (lower) lower[i - from] = row_lower_[i];
    if (upper) upper[i - from] = row_upper_[i];
  }
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::getColumn(LpIndex col, std::vector<LpIndex>& index,
                                   std::vector<double>& value) const {
  index.clear();
  value.clear();
  if (!ok() || col < 0 || col >= numCols()) return LpReturn::kError;
  int nz = 0, beg = 0, surplus = 0;
  CPXgetcols(env_, lp_, &nz, &beg, nullptr, nullptr, 0, &surplus, col, col);
  const int space = -surplus;
  if (space <= 0) return LpReturn::kOk;
  index.resize(space);
  value.resize(space);
  if (CPXgetcols(env_, lp_, &nz, &beg, index.data(), value.data(), space,
                 &surplus, col, col)) {
    index.clear();
    value.clear();
    return LpReturn::kError;
  }
  index.resize(nz);
  value.resize(nz);
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::getRow(LpIndex row, std::vector<LpIndex>& index,
                                std::vector<double>& value) const {
  index.clear();
  value.clear();
  if (!ok() || row < 0 || row >= numRows()) return LpReturn::kError;
  int nz = 0, beg = 0, surplus = 0;
  CPXgetrows(env_, lp_, &nz, &beg, nullptr, nullptr, 0, &surplus, row, row);
  const int space = -surplus;
  if (space <= 0) return LpReturn::kOk;
  index.resize(space);
  value.resize(space);
  if (CPXgetrows(env_, lp_, &nz, &beg, index.data(), value.data(), space,
                 &surplus, row, row)) {
    index.clear();
    value.clear();
    return LpReturn::kError;
  }
  index.resize(nz);
  value.resize(nz);
  return LpReturn::kOk;
}

LpCount CplexLpBackend::numNonzeros() const {
  return ok() ? static_cast<LpCount>(CPXgetnumnz(env_, lp_)) : 0;
}

const double* CplexLpBackend::colCostData() const { return col_cost_.data(); }
const double* CplexLpBackend::colLowerData() const { return col_lower_.data(); }
const double* CplexLpBackend::colUpperData() const { return col_upper_.data(); }
const double* CplexLpBackend::rowLowerData() const { return row_lower_.data(); }
const double* CplexLpBackend::rowUpperData() const { return row_upper_.data(); }

void CplexLpBackend::ensureMatrix() const {
  if (matrix_valid_) return;
  const LpIndex n = numCols();
  matrix_start_.assign(n + 1, 0);
  const int nnz = ok() ? CPXgetnumnz(env_, lp_) : 0;
  matrix_index_.resize(nnz);
  matrix_value_.resize(nnz);
  if (n > 0 && nnz > 0) {
    int got = 0, surplus = 0;
    if (CPXgetcols(env_, lp_, &got, matrix_start_.data(), matrix_index_.data(),
                   matrix_value_.data(), nnz, &surplus, 0, n - 1) == 0) {
      matrix_start_[n] = got;
      matrix_index_.resize(got);
      matrix_value_.resize(got);
    } else {
      matrix_start_.assign(n + 1, 0);
      matrix_index_.clear();
      matrix_value_.clear();
    }
  } else {
    matrix_start_[n] = 0;
  }
  matrix_valid_ = true;
}

bool CplexLpBackend::colwiseMatrixData(const LpIndex*& start,
                                       const LpIndex*& index,
                                       const double*& value) const {
  if (!ok()) return false;
  ensureMatrix();
  start = matrix_start_.data();
  index = matrix_index_.data();
  value = matrix_value_.data();
  return true;
}

LpReturn CplexLpBackend::getModel(LpModel& model) const {
  model.clear();
  if (!ok()) return LpReturn::kError;
  ensureMatrix();
  model.num_col = numCols();
  model.num_row = numRows();
  model.sense = sense_;
  model.offset = offset_;
  model.col_cost = col_cost_;
  model.col_lower = col_lower_;
  model.col_upper = col_upper_;
  model.row_lower = row_lower_;
  model.row_upper = row_upper_;
  model.a_start = matrix_start_;
  model.a_index = matrix_index_;
  model.a_value = matrix_value_;
  return LpReturn::kOk;
}

// ---- Edits ----------------------------------------------------------------------

LpReturn CplexLpBackend::changeObjectiveSense(LpSense sense) {
  if (!ok()) return LpReturn::kError;
  const int status = CPXchgobjsen(env_, lp_, lp_iface_cplex::objsen(sense));
  if (status == 0) sense_ = sense;
  touched(false);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::changeObjectiveOffset(double offset) {
  if (!ok()) return LpReturn::kError;
  const int status = CPXchgobjoffset(env_, lp_, offset);
  if (status == 0) offset_ = offset;
  touched(false);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::changeColCosts(LpIndex num, const LpIndex* cols,
                                        const double* cost) {
  if (!ok() || num < 0 || (num > 0 && (cols == nullptr || cost == nullptr)))
    return LpReturn::kError;
  // In range and no index twice (CPLEX would let the last value win).
  if (!validIndexSet(num, cols, numCols())) return LpReturn::kError;
  if (num == 0) return LpReturn::kOk;
  const int status = CPXchgobj(env_, lp_, num, cols, cost);
  if (status == 0)
    for (LpIndex k = 0; k < num; k++) col_cost_[cols[k]] = cost[k];
  touched(false);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::changeColCostsRange(LpIndex from, LpIndex to,
                                             const double* cost) {
  if (to < from) return LpReturn::kOk;
  int_scratch_.resize(to - from + 1);
  for (LpIndex j = from; j <= to; j++) int_scratch_[j - from] = j;
  const std::vector<int> cols(int_scratch_);
  return changeColCosts(to - from + 1, cols.data(), cost);
}

LpReturn CplexLpBackend::writeColBounds(LpIndex num, const LpIndex* cols,
                                        const double* lower,
                                        const double* upper) {
  if (!ok() || num < 0 ||
      (num > 0 && (cols == nullptr || lower == nullptr || upper == nullptr)))
    return LpReturn::kError;
  if (!validIndexSet(num, cols, numCols())) return LpReturn::kError;
  if (!lpBoundsValid(num, lower, upper)) return LpReturn::kError;
  if (num == 0) return LpReturn::kOk;
  std::vector<int> index(2 * num);
  std::vector<char> lu(2 * num);
  std::vector<double> bd(2 * num);
  for (LpIndex k = 0; k < num; k++) {
    index[2 * k] = index[2 * k + 1] = cols[k];
    lu[2 * k] = 'L';
    lu[2 * k + 1] = 'U';
    lp_iface_cplex::colForm(lower[k], upper[k], bd[2 * k], bd[2 * k + 1]);
  }
  const int status =
      CPXchgbds(env_, lp_, 2 * num, index.data(), lu.data(), bd.data());
  if (status == 0) {
    for (LpIndex k = 0; k < num; k++) {
      const LpIndex j = cols[k];
      if (col_lower_[j] > col_upper_[j]) num_crossed_--;
      col_lower_[j] = lp_iface_cplex::neutral(lower[k]);
      col_upper_[j] = lp_iface_cplex::neutral(upper[k]);
      if (col_lower_[j] > col_upper_[j]) num_crossed_++;
    }
  } else {
    refreshMirror();
  }
  touched(false);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::changeColBounds(LpIndex num, const LpIndex* cols,
                                         const double* lower,
                                         const double* upper) {
  return writeColBounds(num, cols, lower, upper);
}

LpReturn CplexLpBackend::changeColBoundsRange(LpIndex from, LpIndex to,
                                              const double* lower,
                                              const double* upper) {
  if (to < from) return LpReturn::kOk;
  std::vector<int> cols(to - from + 1);
  for (LpIndex j = from; j <= to; j++) cols[j - from] = j;
  return writeColBounds(to - from + 1, cols.data(), lower, upper);
}

LpReturn CplexLpBackend::writeRowBounds(LpIndex num, const LpIndex* rows,
                                        const double* lower,
                                        const double* upper) {
  if (!ok() || num < 0 ||
      (num > 0 && (rows == nullptr || lower == nullptr || upper == nullptr)))
    return LpReturn::kError;
  if (!lpBoundsValid(num, lower, upper)) return LpReturn::kError;
  if (!validIndexSet(num, rows, numRows())) return LpReturn::kError;
  std::vector<char> sense(num);
  std::vector<double> rhs(num), range(num);
  for (LpIndex k = 0; k < num; k++) {
    rowForm(lower[k], upper[k], sense[k], rhs[k], range[k]);
  }
  if (num == 0) return LpReturn::kOk;
  // Write only what changed: CPXchgsense drops CPLEX's factorization even
  // when the sense is the same, a changed rhs or range keeps it.  The
  // mirror's row_sense_ / row_rhs_ are what CPLEX holds; a range is
  // rewritten for every row that is or was ranged (CPLEX's rngval of other
  // rows stays 0, as the full rewrite left it).
  std::vector<int> sense_rows, rhs_rows, range_rows;
  std::vector<char> sense_val;
  std::vector<double> rhs_val, range_val;
  for (LpIndex k = 0; k < num; k++) {
    const LpIndex i = rows[k];
    if (sense[k] != row_sense_[i]) {
      sense_rows.push_back(i);
      sense_val.push_back(sense[k]);
    }
    if (rhs[k] != row_rhs_[i] || sense[k] != row_sense_[i]) {
      rhs_rows.push_back(i);
      rhs_val.push_back(rhs[k]);
    }
    if (sense[k] == 'R' || row_sense_[i] == 'R') {
      range_rows.push_back(i);
      range_val.push_back(range[k]);
    }
  }
  int status = 0;
  if (!sense_rows.empty())
    status = CPXchgsense(env_, lp_, static_cast<int>(sense_rows.size()),
                         sense_rows.data(), sense_val.data());
  if (status == 0 && !rhs_rows.empty())
    status = CPXchgrhs(env_, lp_, static_cast<int>(rhs_rows.size()),
                       rhs_rows.data(), rhs_val.data());
  if (status == 0 && !range_rows.empty())
    status = CPXchgrngval(env_, lp_, static_cast<int>(range_rows.size()),
                          range_rows.data(), range_val.data());
  if (status == 0) {
    for (LpIndex k = 0; k < num; k++) {
      const LpIndex i = rows[k];
      if (row_lower_[i] > row_upper_[i]) num_crossed_--;
      row_lower_[i] = lp_iface_cplex::neutral(lower[k]);
      row_upper_[i] = lp_iface_cplex::neutral(upper[k]);
      if (row_lower_[i] > row_upper_[i]) num_crossed_++;
      row_sense_[i] = sense[k];
      row_rhs_[i] = rhs[k];
    }
  } else {
    refreshMirror();
  }
  touched(false);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::changeRowBounds(LpIndex num, const LpIndex* rows,
                                         const double* lower,
                                         const double* upper) {
  return writeRowBounds(num, rows, lower, upper);
}

LpReturn CplexLpBackend::changeRowBoundsRange(LpIndex from, LpIndex to,
                                              const double* lower,
                                              const double* upper) {
  if (to < from) return LpReturn::kOk;
  std::vector<int> rows(to - from + 1);
  for (LpIndex i = from; i <= to; i++) rows[i - from] = i;
  return writeRowBounds(to - from + 1, rows.data(), lower, upper);
}

LpReturn CplexLpBackend::changeCoefficient(LpIndex row, LpIndex col,
                                           double value) {
  if (!ok() || row < 0 || row >= numRows() || col < 0 || col >= numCols())
    return LpReturn::kError;
  const int status = CPXchgcoef(env_, lp_, row, col, value);
  touched(true);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::addRows(LpIndex num, const double* lower,
                                 const double* upper, LpIndex num_nz,
                                 const LpIndex* start, const LpIndex* index,
                                 const double* value) {
  if (!ok() || num < 0 || num_nz < 0) return LpReturn::kError;
  if (num == 0) return LpReturn::kOk;
  if (lower == nullptr || upper == nullptr ||
      (num_nz > 0 && (start == nullptr || index == nullptr || value == nullptr)))
    return LpReturn::kError;
  if (!validAddVectors(num, num_nz, start, index, value, numCols()) ||
      !lpBoundsValid(num, lower, upper))
    return LpReturn::kError;
  std::vector<char> sense(num);
  std::vector<double> rhs(num), range(num);
  for (LpIndex k = 0; k < num; k++)
    rowForm(lower[k], upper[k], sense[k], rhs[k], range[k]);
  const std::vector<int> zero_start(start == nullptr ? num : 0, 0);
  const int zero_int = 0;
  const double zero_dbl = 0.0;
  const LpIndex m0 = numRows();
  int status = CPXaddrows(env_, lp_, 0, num, num_nz, rhs.data(), sense.data(),
                          start != nullptr ? start : zero_start.data(),
                          index != nullptr ? index : &zero_int,
                          value != nullptr ? value : &zero_dbl, nullptr,
                          nullptr);
  if (status == 0) {
    std::vector<int> ranged;
    std::vector<double> ranges;
    for (LpIndex k = 0; k < num; k++)
      if (sense[k] == 'R') {
        ranged.push_back(m0 + k);
        ranges.push_back(range[k]);
      }
    if (!ranged.empty())
      status = CPXchgrngval(env_, lp_, static_cast<int>(ranged.size()),
                            ranged.data(), ranges.data());
  }
  if (status == 0) {
    for (LpIndex k = 0; k < num; k++) {
      row_lower_.push_back(lp_iface_cplex::neutral(lower[k]));
      row_upper_.push_back(lp_iface_cplex::neutral(upper[k]));
      row_sense_.push_back(sense[k]);
      row_rhs_.push_back(rhs[k]);
      if (row_lower_.back() > row_upper_.back()) num_crossed_++;
    }
  } else {
    refreshMirror();
  }
  touched(true);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::addCols(LpIndex num, const double* cost,
                                 const double* lower, const double* upper,
                                 LpIndex num_nz, const LpIndex* start,
                                 const LpIndex* index, const double* value) {
  if (!ok() || num < 0 || num_nz < 0) return LpReturn::kError;
  if (num == 0) return LpReturn::kOk;
  if (cost == nullptr || lower == nullptr || upper == nullptr ||
      (num_nz > 0 && (start == nullptr || index == nullptr || value == nullptr)))
    return LpReturn::kError;
  if (!validAddVectors(num, num_nz, start, index, value, numRows()) ||
      !lpBoundsValid(num, lower, upper))
    return LpReturn::kError;
  std::vector<double> lb(num), ub(num);
  for (LpIndex k = 0; k < num; k++)
    lp_iface_cplex::colForm(lower[k], upper[k], lb[k], ub[k]);
  const std::vector<int> zero_start(start == nullptr ? num : 0, 0);
  const int zero_int = 0;
  const double zero_dbl = 0.0;
  const int status = CPXaddcols(
      env_, lp_, num, num_nz, cost,
      start != nullptr ? start : zero_start.data(),
      index != nullptr ? index : &zero_int,
      value != nullptr ? value : &zero_dbl, lb.data(), ub.data(), nullptr);
  if (status == 0) {
    for (LpIndex k = 0; k < num; k++) {
      col_cost_.push_back(cost[k]);
      col_lower_.push_back(lp_iface_cplex::neutral(lower[k]));
      col_upper_.push_back(lp_iface_cplex::neutral(upper[k]));
      if (col_lower_.back() > col_upper_.back()) num_crossed_++;
    }
  } else {
    refreshMirror();
  }
  touched(true);
  return lp_iface_cplex::ret(status);
}

namespace lp_iface_cplex {
// Keep the entries whose mask is >= 0 (CPXdelset*'s output convention).
template <typename T>
void compact(std::vector<T>& v, const LpIndex* mask) {
  size_t out = 0;
  for (size_t k = 0; k < v.size(); k++)
    if (mask[k] >= 0) v[out++] = v[k];
  v.resize(out);
}
}  // namespace lp_iface_cplex

LpReturn CplexLpBackend::deleteRowsRange(LpIndex from, LpIndex to) {
  if (!ok() || from < 0 || to >= numRows()) return LpReturn::kError;
  if (to < from) return LpReturn::kOk;
  const int status = CPXdelrows(env_, lp_, from, to);
  if (status == 0) {
    row_lower_.erase(row_lower_.begin() + from, row_lower_.begin() + to + 1);
    row_upper_.erase(row_upper_.begin() + from, row_upper_.begin() + to + 1);
    row_sense_.erase(row_sense_.begin() + from, row_sense_.begin() + to + 1);
    row_rhs_.erase(row_rhs_.begin() + from, row_rhs_.begin() + to + 1);
    if (num_crossed_ > 0) recountCrossed();
  } else {
    refreshMirror();
  }
  touched(true);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::deleteRowsMask(LpIndex* mask) {
  if (!ok() || mask == nullptr) return LpReturn::kError;
  if (numRows() == 0) return LpReturn::kOk;
  const int status = CPXdelsetrows(env_, lp_, mask);
  if (status == 0) {
    lp_iface_cplex::compact(row_lower_, mask);
    lp_iface_cplex::compact(row_upper_, mask);
    lp_iface_cplex::compact(row_sense_, mask);
    lp_iface_cplex::compact(row_rhs_, mask);
    if (num_crossed_ > 0) recountCrossed();
  } else {
    refreshMirror();
  }
  touched(true);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::deleteColsRange(LpIndex from, LpIndex to) {
  if (!ok() || from < 0 || to >= numCols()) return LpReturn::kError;
  if (to < from) return LpReturn::kOk;
  const int status = CPXdelcols(env_, lp_, from, to);
  if (status == 0) {
    col_cost_.erase(col_cost_.begin() + from, col_cost_.begin() + to + 1);
    col_lower_.erase(col_lower_.begin() + from, col_lower_.begin() + to + 1);
    col_upper_.erase(col_upper_.begin() + from, col_upper_.begin() + to + 1);
    if (num_crossed_ > 0) recountCrossed();
  } else {
    refreshMirror();
  }
  touched(true);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::deleteColsMask(LpIndex* mask) {
  if (!ok() || mask == nullptr) return LpReturn::kError;
  if (numCols() == 0) return LpReturn::kOk;
  const int status = CPXdelsetcols(env_, lp_, mask);
  if (status == 0) {
    lp_iface_cplex::compact(col_cost_, mask);
    lp_iface_cplex::compact(col_lower_, mask);
    lp_iface_cplex::compact(col_upper_, mask);
    if (num_crossed_ > 0) recountCrossed();
  } else {
    refreshMirror();
  }
  touched(true);
  return lp_iface_cplex::ret(status);
}

// ---- Basis --------------------------------------------------------------------

bool CplexLpBackend::ensureBasis() const {
  if (basis_state_ != 0) return basis_state_ > 0;
  basis_state_ = -1;
  if (!ok() || cleared_ || start_pending_) return false;
  cstat_.resize(numCols());
  rstat_.resize(numRows());
  if (CPXgetbase(env_, lp_, numCols() > 0 ? cstat_.data() : nullptr,
                 numRows() > 0 ? rstat_.data() : nullptr) == 0)
    basis_state_ = 1;
  return basis_state_ > 0;
}

bool CplexLpBackend::basisValid() const { return ensureBasis(); }

LpBasisStatus CplexLpBackend::colBasisStatus(LpIndex col) const {
  if (!ensureBasis() || col < 0 || col >= numCols())
    return LpBasisStatus::kNonbasic;
  switch (cstat_[col]) {
    case CPX_BASIC:
      return LpBasisStatus::kBasic;
    case CPX_AT_UPPER:
      return LpBasisStatus::kUpper;
    case CPX_FREE_SUPER:
      return LpBasisStatus::kZero;
    default:
      return LpBasisStatus::kLower;
  }
}

LpBasisStatus CplexLpBackend::rowBasisStatus(LpIndex row) const {
  if (!ensureBasis() || row < 0 || row >= numRows())
    return LpBasisStatus::kNonbasic;
  const int s = rstat_[row];
  if (s == CPX_BASIC) return LpBasisStatus::kBasic;
  // A free row (both bounds infinite) nonbasic: at zero, as HiGHS says.
  if (row_lower_[row] == -kLpInf && row_upper_[row] == kLpInf)
    return LpBasisStatus::kZero;
  switch (row_sense_[row]) {
    case 'L':
      // a x + s = rhs, s >= 0 nonbasic at 0: activity at rhs = upper.
      return LpBasisStatus::kUpper;
    case 'R':
      // CPXgetslack is a x - rhs in [0, rngval]: at lower = activity at
      // rhs = row_lower, at upper = row_upper (fixture-verified).
      return s == CPX_AT_UPPER ? LpBasisStatus::kUpper : LpBasisStatus::kLower;
    default:  // 'G', 'E': activity at rhs = row_lower
      return LpBasisStatus::kLower;
  }
}

LpReturn CplexLpBackend::getBasis(LpBasis& basis) const {
  basis.valid = false;
  basis.exact = false;
  basis.payload_backend = LpBackendKind::kNone;
  basis.payload_values.clear();
  basis.payload_tags[0] = basis.payload_tags[1] = -1;
  if (!ensureBasis()) {
    basis.col_status.clear();
    basis.row_status.clear();
    return LpReturn::kOk;
  }
  const LpIndex n = numCols(), m = numRows();
  basis.col_status.resize(n);
  basis.row_status.resize(m);
  for (LpIndex j = 0; j < n; j++) basis.col_status[j] = colBasisStatus(j);
  for (LpIndex i = 0; i < m; i++) basis.row_status[i] = rowBasisStatus(i);
  basis.valid = true;
  basis.exact = true;
  // Payload: CPLEX's dual norms scattered by variable index.
  if (m > 0) {
    dnorms_.resize(m);
    dnorm_head_.resize(m);
    int len = 0;
    if (CPXgetdnorms(env_, lp_, dnorms_.data(), dnorm_head_.data(), &len) == 0 &&
        len == m) {
      basis.payload_values.assign(n + m, 0.0);
      bool fine = true;
      for (int k = 0; k < len && fine; k++) {
        const int h = dnorm_head_[k];
        const LpIndex var = h >= 0 ? h : n + (-h - 1);
        if (var < 0 || var >= n + m) fine = false;
        else basis.payload_values[var] = dnorms_[k];
      }
      if (fine) {
        basis.payload_backend = LpBackendKind::kCplex;
        basis.payload_tags[0] = n;
        basis.payload_tags[1] = m;
      } else {
        basis.payload_values.clear();
      }
    }
  }
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::setBasis(const LpBasis& basis) {
  const LpIndex n = numCols(), m = numRows();
  if (!ok() || !basis.valid ||
      static_cast<LpIndex>(basis.col_status.size()) != n ||
      static_cast<LpIndex>(basis.row_status.size()) != m)
    return LpReturn::kError;
  std::vector<int> cstat(n), rstat(m);
  int num_basic = 0;
  for (LpIndex j = 0; j < n; j++) {
    const bool has_lo = col_lower_[j] > -kLpInf;
    const bool has_up = col_upper_[j] < kLpInf;
    const int nonbasic = has_lo ? CPX_AT_LOWER
                                : (has_up ? CPX_AT_UPPER : CPX_FREE_SUPER);
    switch (basis.col_status[j]) {
      case LpBasisStatus::kBasic:
        cstat[j] = CPX_BASIC;
        num_basic++;
        break;
      case LpBasisStatus::kLower:
        cstat[j] = has_lo ? CPX_AT_LOWER : nonbasic;
        break;
      case LpBasisStatus::kUpper:
        cstat[j] = has_up ? CPX_AT_UPPER : nonbasic;
        break;
      default:  // kZero, kNonbasic
        cstat[j] = nonbasic;
        break;
    }
  }
  for (LpIndex i = 0; i < m; i++) {
    if (basis.row_status[i] == LpBasisStatus::kBasic) {
      rstat[i] = CPX_BASIC;
      num_basic++;
    } else if (row_sense_[i] == 'R' &&
               basis.row_status[i] == LpBasisStatus::kUpper) {
      rstat[i] = CPX_AT_UPPER;
    } else {
      rstat[i] = CPX_AT_LOWER;
    }
  }
  // Repair the count of basic variables (an inexact basis); CPLEX repairs
  // a singular basis itself at the next solve.
  for (LpIndex i = 0; i < m && num_basic < m; i++)
    if (rstat[i] != CPX_BASIC) {
      rstat[i] = CPX_BASIC;
      num_basic++;
    }
  for (LpIndex j = n; j-- > 0 && num_basic > m;)
    if (cstat[j] == CPX_BASIC) {
      const bool has_lo = col_lower_[j] > -kLpInf;
      const bool has_up = col_upper_[j] < kLpInf;
      cstat[j] = has_lo ? CPX_AT_LOWER
                        : (has_up ? CPX_AT_UPPER : CPX_FREE_SUPER);
      num_basic--;
    }
  // Reinstalling the basis CPLEX already holds: nothing to copy.
  // CPXcopybase would drop the factorization and the pricing norms, so the
  // next solve refactors and restarts its norms for an unchanged basis (the
  // node LP does this on backtracks: 464 of 13,378 setBasis calls on
  // 2AP05-1, 2,931 of 27,790 on enigma-0.5).  CPLEX's own norms for the
  // basis it holds come from its last solve, as current as any payload, so
  // a payload is not copied either.
  if (ensureBasis() && cstat == cstat_ && rstat == rstat_) {
    cleared_ = false;
    start_pending_ = false;
    touched(false);
    return LpReturn::kOk;
  }
  int status = CPXcopybase(env_, lp_, n > 0 ? cstat.data() : nullptr,
                           m > 0 ? rstat.data() : nullptr);
  if (status == 0 && basis.payload_backend == LpBackendKind::kCplex &&
      basis.payload_tags[0] == n && basis.payload_tags[1] == m &&
      static_cast<LpIndex>(basis.payload_values.size()) == n + m && m > 0) {
    std::vector<int> head;
    std::vector<double> norm;
    for (LpIndex j = 0; j < n; j++)
      if (cstat[j] == CPX_BASIC && basis.payload_values[j] > 0) {
        head.push_back(j);
        norm.push_back(basis.payload_values[j]);
      }
    for (LpIndex i = 0; i < m; i++)
      if (rstat[i] == CPX_BASIC && basis.payload_values[n + i] > 0) {
        head.push_back(-i - 1);
        norm.push_back(basis.payload_values[n + i]);
      }
    // Weights are performance only: a basis they do not match is kept.
    if (static_cast<LpIndex>(head.size()) == m)
      CPXcopydnorms(env_, lp_, norm.data(), head.data(), m);
  }
  cleared_ = false;
  start_pending_ = false;
  touched(false);
  return lp_iface_cplex::ret(status);
}

LpReturn CplexLpBackend::clearSolverState() {
  cleared_ = true;
  start_pending_ = false;
  touched(false);
  return LpReturn::kOk;
}

// ---- Solve ----------------------------------------------------------------------

bool CplexLpBackend::widelyCrossed() const {
  if (num_crossed_ == 0) return false;
  double tol = 1e-6;
  CPXgetdblparam(env_, CPX_PARAM_EPRHS, &tol);
  for (size_t j = 0; j < col_lower_.size(); j++)
    if (col_lower_[j] - col_upper_[j] >= tol) return true;
  for (size_t i = 0; i < row_lower_.size(); i++)
    if (row_lower_[i] - row_upper_[i] >= tol) return true;
  return false;
}

void CplexLpBackend::snapNarrowCrossings() {
  for (size_t j = 0; j < col_lower_.size(); j++)
    if (col_lower_[j] > col_upper_[j])
      col_lower_[j] = col_upper_[j] =
          lp_iface_cplex::snapCrossed(col_lower_[j], col_upper_[j]);
  for (size_t i = 0; i < row_lower_.size(); i++)
    if (row_lower_[i] > row_upper_[i])
      row_lower_[i] = row_upper_[i] =
          lp_iface_cplex::snapCrossed(row_lower_[i], row_upper_[i]);
  num_crossed_ = 0;
}

int CplexLpBackend::pollInterrupt() {
  if (interrupt_ != nullptr && interrupt_->load(std::memory_order_relaxed))
    terminate_ = 1;
  return terminate_ ? 1 : 0;
}

double CplexLpBackend::rowActivity(LpIndex row, const double* x) const {
  std::vector<LpIndex> index;
  std::vector<double> value;
  getRow(row, index, value);
  double activity = 0.0;
  for (size_t k = 0; k < index.size(); k++) activity += value[k] * x[index[k]];
  return activity;
}

void CplexLpBackend::fillResult(int call_status, LpSolveResult& result,
                                bool fetch_vectors) {
  const LpIndex n = numCols(), m = numRows();
  const int stat = CPXgetstat(env_, lp_);
  result.native_status = stat;
  result.call_status = lp_iface_cplex::ret(call_status);
  int method = 0, type = CPX_NO_SOLN, pfeas = 0, dfeas = 0;
  CPXsolninfo(env_, lp_, &method, &type, &pfeas, &dfeas);
  if (call_status != 0) {
    result.status = LpStatus::kError;
    result.objective = kLpInf;
    result.primal_status = LpSolutionStatus::kNone;
    result.dual_status = LpSolutionStatus::kNone;
    result.basis_valid = false;
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    result.simplex_iterations = -1;
    result.ipm_iterations = -1;
    result.crossover_iterations = -1;
    if (fetch_vectors) {
      primal_valid_ = dual_valid_ = false;
      objective_ = kLpInf;
    }
    return;
  }
  result.status = statusFromCplex(stat);
  // An objective-limit stop is a cutoff only when the request set one and a
  // simplex method stopped on it.  Barrier also ends with
  // CPX_STAT_ABORT_DUAL_OBJ_LIM / _PRIM_OBJ_LIM when its objective leaves
  // CPX_PARAM_BAROBJRNG (1e20): a sign of a diverging, typically infeasible
  // LP, not a proof and not a cutoff (forced-M7 runs: 14 of 56 barrier
  // recoveries on eil33-2_0_100, all infeasible by simplex).  No
  // certificate: kUnknown.
  if (result.status == LpStatus::kObjectiveCutoff &&
      (!cutoff_in_force_ || CPXgetmethod(env_, lp_) == CPX_ALG_BARRIER))
    result.status = LpStatus::kUnknown;
  const bool has_soln = type != CPX_NO_SOLN;
  const bool has_dual = has_soln && type != CPX_PRIMAL_SOLN;
  double objective = kLpInf;
  if (has_soln && CPXgetobjval(env_, lp_, &objective) != 0) objective = kLpInf;
  result.objective = objective;
  result.primal_status =
      has_soln ? (pfeas ? LpSolutionStatus::kFeasible
                        : LpSolutionStatus::kInfeasible)
               : LpSolutionStatus::kNone;
  result.dual_status =
      has_dual ? (dfeas ? LpSolutionStatus::kFeasible
                        : LpSolutionStatus::kInfeasible)
               : LpSolutionStatus::kNone;
  result.basis_valid = type == CPX_BASIC_SOLN;
  // An optimal basic solution's infeasibilities are computed below from the
  // vectors this call fetches anyway; CPXgetdblquality recomputes them over
  // the model on every call (about 7 % of a pure-pair tree's run).  Other
  // stops keep CPLEX's measures: there CPLEX's primal measure is not the
  // plain violation of the returned point (it reported 0 where the point
  // violated a bound by 0.66 after an objective-limit stop).  On 170,000
  // optimal node and auxiliary solves of six instances the dual values were
  // identical and the primal ones within 4e-9 (CPLEX recomputes A x, the
  // slacks here come from its basic solution).
  // The dual measure is the same computation at every stop with a basic
  // solution, so it is computed from the vectors there too and only the
  // primal one is asked of CPLEX: bit-identical to CPXgetdblquality on
  // 166,000 solves of seven instances, 40,000 of them non-optimal
  // (objective-limit, infeasible, iteration-limit stops).
  const bool own_quality =
      fetch_vectors && type == CPX_BASIC_SOLN && stat == CPX_STAT_OPTIMAL;
  const bool own_dual = fetch_vectors && type == CPX_BASIC_SOLN && has_dual;
  double q = 0;
  result.max_primal_infeasibility =
      !own_quality && has_soln &&
              CPXgetdblquality(env_, lp_, &q, CPX_MAX_PRIMAL_INFEAS) == 0
          ? q
          : kLpInf;
  result.max_dual_infeasibility =
      !own_dual && has_dual &&
              CPXgetdblquality(env_, lp_, &q, CPX_MAX_DUAL_INFEAS) == 0
          ? q
          : kLpInf;
  result.simplex_iterations = std::max(0, CPXgetitcnt(env_, lp_));
  result.ipm_iterations = std::max(0, CPXgetbaritcnt(env_, lp_));
  result.crossover_iterations =
      std::max(0, CPXgetcrossppushcnt(env_, lp_)) +
      std::max(0, CPXgetcrosspexchcnt(env_, lp_)) +
      std::max(0, CPXgetcrossdpushcnt(env_, lp_)) +
      std::max(0, CPXgetcrossdexchcnt(env_, lp_));
  if (!fetch_vectors) return;
  objective_ = objective;
  col_value_.assign(n, 0.0);
  col_dual_.assign(n, 0.0);
  row_value_.assign(m, 0.0);
  row_dual_.assign(m, 0.0);
  primal_valid_ = has_soln && n >= 0;
  dual_valid_ = has_dual;
  if (has_soln && n > 0 &&
      CPXgetx(env_, lp_, col_value_.data(), 0, n - 1) != 0)
    primal_valid_ = false;
  if (primal_valid_ && m > 0) {
    std::vector<double> slack(m);
    if (CPXgetslack(env_, lp_, slack.data(), 0, m - 1) != 0) {
      primal_valid_ = false;
    } else {
      for (LpIndex i = 0; i < m; i++) {
        if (row_lower_[i] == -kLpInf && row_upper_[i] == kLpInf)
          row_value_[i] = rowActivity(i, col_value_.data());
        else if (row_sense_[i] == 'R')
          row_value_[i] = row_rhs_[i] + slack[i];
        else
          row_value_[i] = row_rhs_[i] - slack[i];
      }
    }
  }
  if (has_dual) {
    if (m > 0 && CPXgetpi(env_, lp_, row_dual_.data(), 0, m - 1) != 0)
      dual_valid_ = false;
    if (n > 0 && CPXgetdj(env_, lp_, col_dual_.data(), 0, n - 1) != 0)
      dual_valid_ = false;
  }
  if (own_dual) {
    double primal = kLpInf, dual = kLpInf;
    if (!infeasibilitiesFromVectors(own_quality, primal, dual)) {
      // Vectors or basis unavailable: CPLEX's measures.
      if (own_quality &&
          CPXgetdblquality(env_, lp_, &q, CPX_MAX_PRIMAL_INFEAS) == 0)
        primal = q;
      if (CPXgetdblquality(env_, lp_, &q, CPX_MAX_DUAL_INFEAS) == 0)
        dual = q;
    }
    if (own_quality)
      result.max_primal_infeasibility = has_soln ? primal : kLpInf;
    result.max_dual_infeasibility = dual;
  }
}

bool CplexLpBackend::infeasibilitiesFromVectors(bool with_primal,
                                                double& primal,
                                                double& dual) const {
  const LpIndex n = numCols(), m = numRows();
  if ((with_primal && !primal_valid_) || !dual_valid_ || !ensureBasis())
    return false;
  // Primal: bound and row violations of the solution, in the mirror's
  // (true) bounds.
  double p = 0.0;
  for (LpIndex j = 0; j < n && with_primal; j++) {
    const double x = col_value_[j];
    p = std::max(p, std::max(col_lower_[j] - x, x - col_upper_[j]));
  }
  for (LpIndex i = 0; i < m && with_primal; i++) {
    const double r = row_value_[i];
    p = std::max(p, std::max(row_lower_[i] - r, r - row_upper_[i]));
  }
  // Dual: the reduced cost of every variable against its basis status, in
  // minimisation form.  CPLEX's d = c - A^T y; a row's logical is +e_i
  // ('L', 'E') or -e_i ('G', 'R'), so its reduced cost is -y_i or y_i.
  const double s = sense_ == LpSense::kMaximize ? -1.0 : 1.0;
  auto violation = [](int status, double d) {
    switch (status) {
      case CPX_AT_LOWER:
        return std::max(0.0, -d);
      case CPX_AT_UPPER:
        return std::max(0.0, d);
      default:  // basic, free nonbasic
        return std::fabs(d);
    }
  };
  double d = 0.0;
  for (LpIndex j = 0; j < n; j++) {
    int status = cstat_[j];
    // A fixed column may sit at either bound.
    if (status != CPX_BASIC && col_lower_[j] == col_upper_[j]) continue;
    d = std::max(d, violation(status, s * col_dual_[j]));
  }
  for (LpIndex i = 0; i < m; i++) {
    int status = rstat_[i];
    const char sense = row_sense_[i];
    if (status != CPX_BASIC && sense == 'E') continue;
    const double y = s * row_dual_[i];
    double dj = sense == 'G' || sense == 'R' ? y : -y;
    if (status != CPX_BASIC && sense == 'L' &&
        row_upper_[i] == kLpInf && row_lower_[i] == -kLpInf)
      status = CPX_FREE_SUPER;  // free row
    d = std::max(d, violation(status, dj));
  }
  if (with_primal) primal = p;
  dual = d;
  return true;
}

LpReturn CplexLpBackend::solveNative(const LpSolveRequest& request,
                                     double native_work_stop,
                                     LpSolveResult& result) {
  // Refusals first: no side effect at all.
  bool refuse = !ok() || (request.objective_cutoff < kLpInf &&
                          sense_ == LpSense::kMaximize);
  const LpMethod method =
      request.method != LpMethod::kDefault ? request.method : settings_.method;
  uint32_t needed = 0;
  if (method == LpMethod::kPrimalSimplex) needed = kLpCapabilityPrimalSimplex;
  if (method == LpMethod::kBarrier) needed = kLpCapabilityBarrier;
  if (method == LpMethod::kFirstOrder) needed = kLpCapabilityFirstOrder;
  if (request.crossover != LpToggle::kDefault) needed |= kLpCapabilityCrossover;
  if ((capabilities() & needed) != needed) refuse = true;
  if (refuse) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    return LpReturn::kError;
  }

  // Bounds crossed by at least the primal feasibility tolerance: kInfeasible
  // without a solve (contract; HiGHS's calledOptimizeModel does the same).
  // Narrower crossings are snapped (snapCrossed, HiGHS's rule) in the
  // mirror, which then matches the placeholder CPLEX solves: as on HiGHS,
  // the views show the bounds solved and the crossing is gone for good.
  if (widelyCrossed()) {
    touched(false);
    crossed_verdict_ = true;
    result.status = LpStatus::kInfeasible;
    result.call_status = LpReturn::kOk;
    result.native_status = CPX_STAT_INFEASIBLE;
    result.objective = kLpInf;
    result.primal_status = LpSolutionStatus::kNone;
    result.dual_status = LpSolutionStatus::kNone;
    result.basis_valid = false;
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    result.simplex_iterations = 0;
    result.ipm_iterations = 0;
    result.crossover_iterations = 0;
    result.seconds = 0.0;
    objective_ = kLpInf;
    return LpReturn::kOk;
  }

  if (num_crossed_ > 0) snapNarrowCrossings();

  // Thread policy: applied at solve time, not restored (as on HiGHS).
  if (settings_.threads == LpThreads::kSerial)
    CPXsetintparam(env_, CPX_PARAM_THREADS, 1);
  else if (settings_.threads == LpThreads::kFixed)
    CPXsetintparam(env_, CPX_PARAM_THREADS, std::max(0, settings_.num_threads));

  const std::chrono::steady_clock::time_point start =
      std::chrono::steady_clock::now();
  double dettime_start = 0.0;
  CPXgetdettime(env_, &dettime_start);
  int status = 0;
  {
    lp_iface_cplex::ParamScope scope(env_);
    if (request.time_limit < kLpInf)
      status |= scope.setDbl(CPX_PARAM_TILIM,
                             lp_iface_cplex::clampLimit(request.time_limit));
    if (native_work_stop < kLpInf)
      status |= scope.setDbl(
          CPX_PARAM_DETTILIM,
          lp_iface_cplex::clampLimit(native_work_stop - effort_));
    if (request.iteration_limit < kLpCountInf)
      status |= scope.setLong(
          CPX_PARAM_ITLIM, std::min<long long>(std::max<LpCount>(
                                                   request.iteration_limit, 0),
                                               lp_iface_cplex::kCpxMaxIterations));
    if (request.ipm_iteration_limit < kLpCountInf)
      status |= scope.setLong(
          CPX_PARAM_BARITLIM,
          std::min<long long>(std::max<LpCount>(request.ipm_iteration_limit, 0),
                              lp_iface_cplex::kCpxMaxIterations));
    // Objective limits: the request's cutoff, else explicitly none (CPLEX's
    // +-1e75), so no parameter left on the environment can stop a solve that
    // asked for no cutoff.
    cutoff_in_force_ = request.objective_cutoff < kLpInf;
    status |= scope.setDbl(CPX_PARAM_OBJULIM, cutoff_in_force_
                                                  ? request.objective_cutoff
                                                  : lp_iface_cplex::kCpxNoObjLimit);
    status |= scope.setDbl(CPX_PARAM_OBJLLIM, -lp_iface_cplex::kCpxNoObjLimit);
    if (request.presolve != LpToggle::kDefault)
      status |= scope.setInt(CPX_PARAM_PREIND, request.presolve == LpToggle::kOn
                                                   ? CPX_ON
                                                   : CPX_OFF);
    // Barrier runs through CPXhybbaropt, whose argument is the crossover:
    // CPXbaropt never crosses over, whatever CPX_PARAM_BARCROSSALG says,
    // and CPXlpopt crosses over even at BARCROSSALG = -1 (fixture-checked).
    // kDefault reads BARCROSSALG (-1 none, 0 automatic, 1 primal, 2 dual;
    // CPLEX's default 0 crosses over, as HiGHS's run_crossover = on does).
    int crossover = CPX_ALG_AUTOMATIC;
    if (request.crossover == LpToggle::kOn) {
      crossover = CPX_ALG_AUTOMATIC;
    } else if (request.crossover == LpToggle::kOff) {
      crossover = CPX_ALG_NONE;
    } else {
      CPXINT configured = 0;
      CPXgetintparam(env_, CPX_PARAM_BARCROSSALG, &configured);
      crossover = configured < 0 ? CPX_ALG_NONE : configured;
    }
    if (request.start == LpStart::kCold || cleared_)
      status |= scope.setInt(CPX_PARAM_ADVIND, 0);
    if (status != 0) {
      result.status = LpStatus::kError;
      result.call_status = LpReturn::kError;
      result.native_status = -1;
      return LpReturn::kError;
    }

    // Interrupt: a preset flag stops CPLEX before its first iteration
    // (CPXsetterminate is checked at once); a flag raised later is seen
    // by the LP callback, polled once per iteration of every algorithm.
    interrupt_ = request.interrupt;
    terminate_ = 0;
    if (interrupt_ != nullptr) {
      pollInterrupt();
      CPXsetlpcallbackfunc(env_, lp_iface_cplex::lpCallback, this);
    }

    auto run = [&](LpMethod m) -> int {
      switch (m) {
        case LpMethod::kDualSimplex:
          return CPXdualopt(env_, lp_);
        case LpMethod::kPrimalSimplex:
          return CPXprimopt(env_, lp_);
        case LpMethod::kBarrier:
          return CPXhybbaropt(env_, lp_, crossover);
        default:
          return CPXlpopt(env_, lp_);
      }
    };
    // CPLEX uses a primal start (CPXcopystart) in primal simplex and
    // crossover only; dual simplex and CPXlpopt's automatic choice ignore
    // it.  So kDefault with a pending start runs primal simplex, unless
    // CPX_PARAM_LPMETHOD was set to something other than automatic.
    LpMethod run_method = method;
    if (method == LpMethod::kDefault && start_pending_) {
      CPXINT lpmethod = CPX_ALG_AUTOMATIC;
      CPXgetintparam(env_, CPX_PARAM_LPMETHOD, &lpmethod);
      if (lpmethod == CPX_ALG_AUTOMATIC) run_method = LpMethod::kPrimalSimplex;
    }
    status = run(run_method);
    LpCount extra_simplex = 0;
    // Presolve could not tell infeasible from unbounded: like HiGHS, solve
    // the original LP with primal simplex (remaining limits only).
    int preind = CPX_OFF;
    CPXgetintparam(env_, CPX_PARAM_PREIND, &preind);
    if (status == 0 && CPXgetstat(env_, lp_) == CPX_STAT_INForUNBD &&
        preind == CPX_ON && !terminate_) {
      extra_simplex = std::max(0, CPXgetitcnt(env_, lp_));
      double now = 0.0;
      CPXgetdettime(env_, &now);
      int sub = scope.setInt(CPX_PARAM_PREIND, CPX_OFF);
      // The iteration limit in force (the request's or the configured
      // one) covers both calls: the re-solve gets what the first left.
      CPXLONG itlim = lp_iface_cplex::kCpxMaxIterations;
      CPXgetlongparam(env_, CPX_PARAM_ITLIM, &itlim);
      sub |= scope.setLong(CPX_PARAM_ITLIM,
                           std::max<long long>(0, itlim - extra_simplex));
      if (native_work_stop < kLpInf)
        sub |= scope.setDbl(CPX_PARAM_DETTILIM,
                            lp_iface_cplex::clampLimit(
                                native_work_stop - effort_ -
                                (now - dettime_start)));
      if (request.time_limit < kLpInf)
        sub |= scope.setDbl(
            CPX_PARAM_TILIM,
            lp_iface_cplex::clampLimit(
                request.time_limit -
                std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - start)
                    .count()));
      if (sub == 0) status = CPXprimopt(env_, lp_);
    }

    if (interrupt_ != nullptr) CPXsetlpcallbackfunc(env_, nullptr, nullptr);
    interrupt_ = nullptr;
    terminate_ = 0;

    double dettime_end = dettime_start;
    CPXgetdettime(env_, &dettime_end);
    effort_ += std::max(0.0, dettime_end - dettime_start);
    cleared_ = false;
    start_pending_ = false;
    touched(false);
    fillResult(status, result, true);
    // What currentSolveState's fillResult(0, ., false) would read now: the
    // scalars of a successful call, with no time or work.
    if (status == 0) {
      solve_state_ = result;
      solve_state_.seconds = 0.0;
      solve_state_.work = 0.0;
      solve_state_valid_ = true;
    }
    if (result.simplex_iterations >= 0)
      result.simplex_iterations += extra_simplex;
    // The call outcome follows HiGHS's rule: a stop short of a verdict is
    // kWarning; optimal, infeasible, unbounded and cutoff are kOk.
    if (result.call_status == LpReturn::kOk &&
        (result.status == LpStatus::kTimeLimit ||
         result.status == LpStatus::kIterationLimit ||
         result.status == LpStatus::kWorkLimit ||
         result.status == LpStatus::kInterrupted ||
         result.status == LpStatus::kUnknown ||
         result.status == LpStatus::kUnboundedOrInfeasible))
      result.call_status = LpReturn::kWarning;
  }
  result.seconds = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - start)
                       .count();
  return result.call_status;
}

LpReturn CplexLpBackend::currentSolveState(LpSolveResult& state) const {
  state = LpSolveResult();
  if (crossed_verdict_) {
    state.status = LpStatus::kInfeasible;
    state.native_status = CPX_STAT_INFEASIBLE;
    state.simplex_iterations = state.ipm_iterations =
        state.crossover_iterations = 0;
    return LpReturn::kOk;
  }
  if (solve_state_valid_) {
    state = solve_state_;
    return LpReturn::kOk;
  }
  const int stat = ok() ? CPXgetstat(env_, lp_) : 0;
  if (stat == 0) {
    state.native_status = 0;
    state.status = LpStatus::kNotSolved;
    return LpReturn::kWarning;
  }
  // fillResult without the vectors does not touch the instance's state.
  const_cast<CplexLpBackend*>(this)->fillResult(0, state, false);
  return LpReturn::kOk;
}

// ---- Optional queries ---------------------------------------------------------

LpReturn CplexLpBackend::getFarkasRay(bool& has_ray,
                                      LpSparseVector& multipliers) {
  const LpIndex m = numRows();
  has_ray = false;
  lp_iface_cplex::prepareDense(m, multipliers);
  if (!ok()) return LpReturn::kError;
  // Infeasible from crossed bounds: no solve, no ray.
  if (m == 0 || crossed_verdict_) return LpReturn::kOk;
  std::vector<double> y(m);
  double proof = 0.0;
  // No ray unless the last solve was a dual simplex that proved
  // infeasibility: has_ray = false (kOk), as after a presolve proof.
  if (CPXdualfarkas(env_, lp_, y.data(), &proof) != 0) return LpReturn::kOk;
  // CPLEX: y'A x >= y'b for every x satisfying the rows (y >= 0 on 'G',
  // <= 0 on 'L'); the contract's multipliers are w = -y (fixture-verified,
  // ranged rows included).
  for (LpIndex i = 0; i < m; i++) multipliers.array[i] = y[i] == 0.0 ? 0.0 : -y[i];
  lp_iface_cplex::indexDense(multipliers);
  has_ray = true;
  return LpReturn::kOk;
}

bool CplexLpBackend::ensureHeader() const {
  if (header_state_ != 0) return header_state_ > 0;
  header_state_ = -1;
  const LpIndex n = numCols(), m = numRows();
  if (!ok() || m == 0 || cleared_ || start_pending_) return false;
  head_raw_.resize(m);
  if (CPXgetbhead(env_, lp_, head_raw_.data(), nullptr) != 0) return false;
  header_.resize(m);
  head_sign_.resize(m);
  for (LpIndex p = 0; p < m; p++) {
    const int h = head_raw_[p];
    if (h >= 0) {
      header_[p] = h;
      head_sign_[p] = 1.0;
    } else {
      const LpIndex i = -h - 1;
      header_[p] = n + i;
      // CPLEX's logical is -e_i in B for 'G' and 'R' rows (fixture-
      // verified); the neutral logical is +e_i.
      head_sign_[p] = row_sense_[i] == 'G' || row_sense_[i] == 'R' ? -1.0 : 1.0;
    }
  }
  header_state_ = 1;
  return true;
}

bool CplexLpBackend::hasFactorization() const { return ensureHeader(); }

const LpIndex* CplexLpBackend::basicHeader() const {
  return ensureHeader() ? header_.data() : nullptr;
}

LpReturn CplexLpBackend::basisInverseRow(LpIndex position,
                                         LpSparseVector& row) {
  const LpIndex m = numRows();
  lp_iface_cplex::prepareDense(m, row);
  if (!ensureHeader() || position < 0 || position >= m) return LpReturn::kError;
  if (CPXbinvrow(env_, lp_, position, row.array.data()) != 0) {
    lp_iface_cplex::prepareDense(m, row);
    for (double& x : row.array) x = 0.0;
    return LpReturn::kError;
  }
  const double sign = head_sign_[position];
  for (LpIndex i = 0; i < m; i++) row.array[i] *= sign;
  lp_iface_cplex::indexDense(row);
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::basisInverseRowDense(LpIndex position, double* row) {
  const LpIndex m = numRows();
  if (row == nullptr || !ensureHeader() || position < 0 || position >= m)
    return LpReturn::kError;
  if (CPXbinvrow(env_, lp_, position, row) != 0) return LpReturn::kError;
  const double sign = head_sign_[position];
  for (LpIndex i = 0; i < m; i++) row[i] *= sign;
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::tableauRow(LpIndex position, LpSparseVector& row,
                                    const LpSparseVector* binv_row) {
  const LpIndex n = numCols(), m = numRows();
  lp_iface_cplex::prepareDense(n, row);
  if (binv_row != nullptr &&
      (binv_row->dim != m || static_cast<LpIndex>(binv_row->array.size()) != m))
    return LpReturn::kError;
  if (!ensureHeader() || position < 0 || position >= m) return LpReturn::kError;
  if (n == 0) return LpReturn::kOk;
  if (CPXbinvarow(env_, lp_, position, row.array.data()) != 0) {
    for (double& x : row.array) x = 0.0;
    return LpReturn::kError;
  }
  const double sign = head_sign_[position];
  for (LpIndex j = 0; j < n; j++) row.array[j] *= sign;
  lp_iface_cplex::indexDense(row);
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::tableauRowDense(LpIndex position, double* row,
                                         const double*) {
  const LpIndex n = numCols(), m = numRows();
  if (row == nullptr || !ensureHeader() || position < 0 || position >= m)
    return LpReturn::kError;
  if (n == 0) return LpReturn::kOk;
  if (CPXbinvarow(env_, lp_, position, row) != 0) return LpReturn::kError;
  const double sign = head_sign_[position];
  for (LpIndex j = 0; j < n; j++) row[j] *= sign;
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::tableauColumn(LpIndex col, LpSparseVector& column) {
  const LpIndex m = numRows();
  lp_iface_cplex::prepareDense(m, column);
  if (!ensureHeader() || col < 0 || col >= numCols()) return LpReturn::kError;
  if (CPXbinvacol(env_, lp_, col, column.array.data()) != 0) {
    for (double& x : column.array) x = 0.0;
    return LpReturn::kError;
  }
  for (LpIndex p = 0; p < m; p++) column.array[p] *= head_sign_[p];
  lp_iface_cplex::indexDense(column);
  return LpReturn::kOk;
}

LpReturn CplexLpBackend::setPrimalStart(LpIndex num, const double* col_values) {
  if (!ok() || col_values == nullptr || num != numCols() || num <= 0)
    return LpReturn::kError;
  const int status = CPXcopystart(env_, lp_, nullptr, nullptr, col_values,
                                  nullptr, nullptr, nullptr);
  if (status != 0) return LpReturn::kError;
  cleared_ = false;
  start_pending_ = true;
  touched(false);
  return LpReturn::kOk;
}

const double* CplexLpBackend::dualEdgeWeights() const {
  const LpIndex m = numRows();
  if (!ensureHeader()) return nullptr;
  dnorms_.resize(m);
  dnorm_head_.resize(m);
  int len = 0;
  if (CPXgetdnorms(env_, lp_, dnorms_.data(), dnorm_head_.data(), &len) != 0 ||
      len != m)
    return nullptr;
  // CPLEX lists the norms in basis-header order (fixture-verified); refuse
  // anything else rather than reorder silently.
  for (LpIndex p = 0; p < m; p++)
    if (dnorm_head_[p] != head_raw_[p]) return nullptr;
  return dnorms_.data();
}

void CplexLpBackend::notifyExternalChange(uint32_t changes) {
  LpSolverInterface::notifyExternalChange(changes);
  if (changes & (kLpExternalChangeBounds | kLpExternalChangeCosts |
                 kLpExternalChangeStructure))
    refreshMirror();
  if (changes & kLpExternalChangeBasis) {
    cleared_ = false;
    start_pending_ = false;
  }
  touched((changes & kLpExternalChangeStructure) != 0);
}

// ---- CPLEX-only set-up ---------------------------------------------------------

LpReturn CplexLpBackend::setCplexIntParam(int which, int value) {
  return ok() ? lp_iface_cplex::ret(CPXsetintparam(env_, which, value))
              : LpReturn::kError;
}

LpReturn CplexLpBackend::setCplexLongParam(int which, long long value) {
  return ok() ? lp_iface_cplex::ret(CPXsetlongparam(
                    env_, which, static_cast<CPXLONG>(value)))
              : LpReturn::kError;
}

LpReturn CplexLpBackend::setCplexDblParam(int which, double value) {
  return ok() ? lp_iface_cplex::ret(CPXsetdblparam(env_, which, value))
              : LpReturn::kError;
}

#endif  // LP_IFACE_HAVE_CPLEX
