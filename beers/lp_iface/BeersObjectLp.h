/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/BeersObjectLp.h
 * @brief An LP that is a solver object itself, with the per-solve recipe.
 *
 * The owner holds the Highs object (the MIP's LP relaxation holds it as a
 * member, as upstream does) or lets this class own one, and solves it
 * through this class, which carries what is done around each solve: the
 * request's option overrides and their restore, the callback for its work
 * stop, interrupt flag and an owner's callback chain, the deferred set-up
 * of a request the engine's routes may answer, the refusals of requests
 * the object cannot honour, the status mapping, the work clocks, the copy
 * recipe of a clone, the request dump and the slow-solve log; the checked
 * loads and adds; and the reads and sets of the basis in the tree's form
 * (LpBasis) through the object's own-form methods.  The rules:
 * beers/docs/simplex_interface.md, "LPs on their solver objects".  An LP
 * that owns its object (the default constructor) gets it silent, with the
 * infinite bound enforced, run() as its entry and every solve timed; a
 * borrowed object solves through optimizeLp() unless the owner selects
 * run().  The work clock is the object's synthetic tick counter unless the
 * owner selects the auxiliary or the block clock (BeersLpWorkClock).  Not
 * thread-safe; one per solver object.
 */
#ifndef LP_IFACE_BEERS_OBJECT_LP_H_
#define LP_IFACE_BEERS_OBJECT_LP_H_

#include <atomic>
#include <chrono>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/BeersHighsConversions.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp_iface/LpSolverTypes.h"
#include "util/HVector.h"

struct LpRequestDumpTicket;
namespace beers {
namespace core {
struct FeatureControlFields;
}
}  // namespace beers

// The clock an LP's work is counted on: effort(), the request's work limit
// and deadline, and the work the routes report.
//  kTicks      the object's synthetic tick counter (the MIP's node LPs).
//  kAuxiliary  the auxiliary-LP clock: the ticks plus the scans, presolve
//              and postsolve the ticks leave out, and the model loads
//              (the primal heuristics' and the model build's LPs).
//  kBlock      the block clock of the alternating-direction heuristic's
//              block LPs: the ticks plus the factor builds, scans,
//              presolve and postsolve in policy-tick units.
// Under the auxiliary and the block clock a work stop bounds the LP
// presolve too.
enum class BeersLpWorkClock { kTicks = 0, kAuxiliary, kBlock };

// A solver object's raw work counters (diagnostics: the block trace).
struct BeersLpWorkCounters {
  double update = 0.0, build = 0.0, scan = 0.0;
  double presolve = 0.0, postsolve = 0.0;
  double run_time = 0.0;
  static BeersLpWorkCounters of(const Highs& solver) {
    BeersLpWorkCounters work;
    work.update = solver.cumulativeSyntheticTick();
    work.build = solver.cumulativeBuildSyntheticTick();
    work.scan = solver.cumulativeScanWork();
    work.presolve = solver.cumulativePresolveWork();
    work.postsolve = solver.cumulativePostsolveWork();
    work.run_time = solver.getRunTime();
    return work;
  }
};

class BeersObjectLp {
 public:
  explicit BeersObjectLp(Highs& lp);
  // An LP that owns its solver object (see the file comment).
  BeersObjectLp();
  BeersObjectLp(const BeersObjectLp&) = delete;
  BeersObjectLp& operator=(const BeersObjectLp&) = delete;

  Highs& highs() { return lp_; }
  const Highs& highs() const { return lp_; }

  // ---- Clocks --------------------------------------------------------------
  void setWorkClock(BeersLpWorkClock clock) { work_clock_ = clock; }
  BeersLpWorkClock workClock() const { return work_clock_; }
  // The auxiliary clock's terms: per scanned entry, per presolve and
  // postsolve work unit, per loaded entry and per load call.
  static constexpr double kAuxTicksPerScanEntry = 0.36;
  static constexpr double kAuxTicksPerPresolveWork = 39.0;
  static constexpr double kAuxTicksPerPostsolveWork = 0.85;
  static constexpr double kAuxTicksPerLoadEntry = 15.0;
  static constexpr double kAuxTicksPerLoadCall = 980.0;
  // The block clock's terms: build ticks per policy tick, policy ticks per
  // scanned entry, per presolve and per postsolve work unit.
  static constexpr double kBuildTicksPerPolicyTick = 64.0;
  static constexpr double kPolicyTicksPerScanEntry = 0.25;
  static constexpr double kPolicyTicksPerPresolveWork = 26.0;
  static constexpr double kPolicyTicksPerPostsolveWork = 0.73;
  static double blockWorkOf(const Highs& solver) {
    return solver.cumulativeSyntheticTick() +
           solver.cumulativeBuildSyntheticTick() / kBuildTicksPerPolicyTick +
           solver.cumulativeScanWork() * kPolicyTicksPerScanEntry +
           solver.cumulativePresolveWork() * kPolicyTicksPerPresolveWork +
           solver.cumulativePostsolveWork() * kPolicyTicksPerPostsolveWork;
  }
  // The load work the auxiliary clock has counted so far.
  double loadWork() const { return load_work_; }

  // ---- Work account ------------------------------------------------------
  // The account this LP books its work into (nullptr: none), in the units
  // of effort(): the solve's own work clock attaches the LPs that count as
  // the solve's work (beers/mip/SolveWork.h).  The work since the last
  // booking is added at the end of every solve and before every model load,
  // so the account trails effort() at most by the work done outside a
  // solve since the last one.  A new LP and a copy (copyFrom) start without
  // an account.  Only the thread that solves this LP may own the account.
  void setWorkAccount(double* account);
  double* workAccount() const { return work_account_; }
  void bookWork();

  // ---- Set-up ------------------------------------------------------------
  // Silent, bounds of magnitude kLpInfiniteBound and above infinite; with
  // the engine selected in `host`, the class of an LP with routes (the
  // node route's states and the cleanup lane); and the host's simplex
  // solver.
  void setUpRouted(const HighsOptions& host);
  // The host's simplex solver (bilevel_simplex_solver), written only when
  // it differs: under "highs" no object of the run builds the engine,
  // under "beers-lp" none the built-in.
  void selectSimplexSolver(const beers::core::FeatureControlFields& host);
  // The copy recipe of a clone: silent, the source's options and model,
  // its class and the simplex solver's immutable LP data, its current
  // basis (with its tag while it is the source's retained state), its
  // entry, barrier solver, settings, work clock and timing; the copied
  // model's load is booked on the copy's clock.  No callback, no
  // profiling.
  void copyFrom(BeersObjectLp& source);
  // The sticky settings as options.  A
  // thread policy other than kInherit is applied at each solve
  // (applyThreadPolicy).
  LpReturn configure(const LpSettings& settings);
  const LpSettings& settings() const { return settings_; }
  // `solver` value for LpMethod::kBarrier.
  void setBarrierSolver(const std::string& solver) { barrier_solver_ = solver; }
  const std::string& barrierSolver() const { return barrier_solver_; }
  // run() instead of optimizeLp() as the solve entry.
  void setRunEntry(bool run) { run_entry_ = run; }
  bool runEntry() const { return run_entry_; }
  // A HiGHS option set from outside: the simplex solver's retained states
  // go first.
  // infinite_bound is refused (kError): it stays at kLpInfiniteBound.
  HighsStatus setOption(const std::string& name, bool value);
  HighsStatus setOption(const std::string& name, HighsInt value);
  HighsStatus setOption(const std::string& name, double value);
  HighsStatus setOption(const std::string& name, const std::string& value);
  HighsStatus setOption(const std::string& name, const char* value) {
    return setOption(name, std::string(value));
  }
  // Options passed in whole (retained states first), the infinite bound
  // enforced again.
  HighsStatus passOptions(const HighsOptions& options);
  // A callback run after this LP's own at every callback point it arms
  // (both interrupt points stay armed while it is set); an interrupt it
  // raises is the caller's interrupt.  Routed requests then leave the
  // routes (the chain must see every iteration).
  void setCallbackChain(HighsCallbackFunctionType chain, void* chain_data);

  // ---- The routes' class -------------------------------------------------
  // The class of an LP with the engine's routes: the node route's states
  // and the cleanup lane (which the simplex solver runs under beers-lp).
  void takeEngineRoutes();
  // The node route alone, counted under `cls` in the LP-route tally (an
  // auxiliary LP's routes); nothing on an LP without routes.
  void setAuxiliaryRoutes(LpRouteClass cls);
  void enableCleanupLane(bool on);
  void setReportLevel(int level);
  bool routesHints(uint32_t hints) const { return lp_.simplexTakesHints(hints); }

  // ---- Model loads ---------------------------------------------------------
  // The checked loads: a model with invalid bounds, an
  // inconsistent LpModel or a non-continuous HighsLp is refused (kError,
  // object untouched); the auxiliary clock counts each load.
  LpReturn loadModel(const LpModel& model);
  LpReturn loadModel(LpModel&& model);
  LpReturn loadLp(const HighsLp& lp);
  LpReturn loadLp(HighsLp&& lp);

  // ---- Solve -----------------------------------------------------------
  // One solve with `request`:
  // refused before any work (kError, native_status -1) when a work limit
  // or deadline is set for a method that does not honour it, an interrupt
  // flag for one that does not poll it, or a cutoff when maximising.
  LpReturn solve(const LpSolveRequest& request, LpSolveResult& result);
  const LpSolveResult& lastResult() const { return last_result_; }
  // The last solve's outcome as the object reports it now
  // (an edit or basis change may have invalidated it: kNotSolved).
  LpReturn solveState(LpSolveResult& state) const;
  // Its status alone, and whether it is still current.
  LpStatus currentStatus() const;
  bool solveInfoCurrent() const;
  // The objective of the current answer.
  double objectiveValue() const;
  // Cumulative work in LP work units on the LP's clock.
  double effort() const {
    switch (work_clock_) {
      case BeersLpWorkClock::kAuxiliary:
        return lp_.cumulativeSyntheticTick() +
               kAuxTicksPerScanEntry * lp_.cumulativeScanWork() +
               kAuxTicksPerPresolveWork * lp_.cumulativePresolveWork() +
               kAuxTicksPerPostsolveWork * lp_.cumulativePostsolveWork() +
               load_work_;
      case BeersLpWorkClock::kBlock:
        return blockWorkOf(lp_);
      case BeersLpWorkClock::kTicks:
        break;
    }
    return lp_.cumulativeSyntheticTick();
  }

  // ---- Answer views --------------------------------------------------------
  // One vector at a time, without a copy while the simplex solver holds the
  // answer (Highs::getSolutionVector).
  const std::vector<double>& colValues() const {
    return lp_.getSolutionVector(BeersSimplexVector::kColValue);
  }
  const std::vector<double>& colDuals() const {
    return lp_.getSolutionVector(BeersSimplexVector::kColDual);
  }
  const std::vector<double>& rowValues() const {
    return lp_.getSolutionVector(BeersSimplexVector::kRowValue);
  }
  const std::vector<double>& rowDuals() const {
    return lp_.getSolutionVector(BeersSimplexVector::kRowDual);
  }
  std::vector<double>& mutableColValues() {
    return lp_.mutableSolutionVector(BeersSimplexVector::kColValue);
  }
  std::vector<double>& mutableColDuals() {
    return lp_.mutableSolutionVector(BeersSimplexVector::kColDual);
  }
  // Whether a method honours a work limit / an interrupt flag here.
  bool honoursWorkLimit(LpMethod method,
                        LpToggle crossover = LpToggle::kDefault) const;
  bool honoursInterrupt(LpMethod method) const;

  // The status mapping of a solve's outcome, as a pure function of what
  // the object reports (tested on its own).
  struct ResultInputs {
    HighsStatus call_status = HighsStatus::kOk;
    HighsModelStatus model_status = HighsModelStatus::kNotset;
    const HighsInfo* info = nullptr;
    const HighsLp* lp = nullptr;
    BeersSimplexAnswerNote note;
    bool basis_valid = false;
    double primal_tolerance = 0;
    bool work_stop_fired = false;
    bool interrupt_fired = false;
  };
  static void mapResult(const ResultInputs& in, LpSolveResult& result);

  // ---- Basis in the tree's form ----------------------------------------
  // getBasis / setBasis with the payload tag (the state the basis was
  // handed out from); a basis the
  // simplex solver holds in this form is read and set without the
  // object's HighsBasis (Highs::getSimplexOwnBasis, setSimplexOwnBasis;
  // where they decline, the plain path).
  void getBasis(LpBasis& basis) const;
  void getBasis(HighsBasis& basis) const;
  LpReturn setBasis(const LpBasis& basis);
  // The statuses alone (no tag read).
  void getBasisStatuses(std::vector<LpBasisStatus>& col_status,
                        std::vector<LpBasisStatus>& row_status) const;
  LpBasisStatus colBasisStatus(HighsInt col) const {
    return lp_iface_conversions::lpBasisStatus(lp_.getBasisStatus(col));
  }
  LpBasisStatus rowBasisStatus(HighsInt row) const {
    return lp_iface_conversions::lpBasisStatus(
        lp_.getBasisStatus(lp_.getNumCol() + row));
  }
  void keepStart(LpStartTag& tag);
  void releaseStart(const LpStartTag& tag);
  void preferStart(const LpStartTag& tag);

  // ---- Edits that need checking ----------------------------------------
  // addRows with a check of the added vectors (starts tiling
  // [0, num_nz], indices in range and not repeated in a row, finite values
  // below kLpLargeMatrixValue); kError and nothing added when it fails.
  LpReturn addRows(HighsInt num, const double* lower, const double* upper,
                   HighsInt num_nz, const HighsInt* start,
                   const HighsInt* index, const double* value);
  // addCols with the same check against the row count.
  LpReturn addCols(HighsInt num, const double* cost, const double* lower,
                   const double* upper, HighsInt num_nz, const HighsInt* start,
                   const HighsInt* index, const double* value);
  // A primal start for the next solve (col_values of all numCol columns).
  LpReturn setPrimalStart(HighsInt num, const double* col_values);

  // ---- Tableau and ray ---------------------------------------------------
  LpReturn basisInverseRow(HighsInt position, LpSparseVector& row);
  LpReturn basisInverseRowDense(HighsInt position, double* row);
  LpReturn tableauRow(HighsInt position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr);
  LpReturn tableauRowDense(HighsInt position, double* row,
                           const double* binv_row = nullptr);
  // A tableau column B^-1 a_col, its nonzeros in the order the solve
  // produced them.
  LpReturn tableauColumn(HighsInt col, LpSparseVector& column);
  // The basic variable of each basis position, nullptr without a factor.
  const HighsInt* basicHeader() const {
    return lp_.hasInvert() ? lp_.getBasicVariablesArray() : nullptr;
  }
  // The Farkas multipliers of an infeasible LP (the negated dual ray).
  LpReturn farkasRay(bool& has_ray, LpSparseVector& multipliers);

  static LpReturn lpReturn(HighsStatus status);
  // The neutral model of a continuous HighsLp (kError for any other) and
  // back; the rvalue form moves the vectors (BeersHighsConversions.h).
  static LpReturn fromHighsLp(const HighsLp& from, LpModel& to);
  // The LP's matrix column-wise (BeersHighsConversions.h).
  static const HighsSparseMatrix& colwiseMatrix(const HighsLp& lp,
                                                HighsSparseMatrix& scratch);
  static void toHighsLp(const LpModel& from, HighsLp& to);
  static void toHighsLp(LpModel&& from, HighsLp& to);
  // The neutral status of a model status (kModelEmpty is decided by the
  // row bounds and kWorkLimit by the work stop: mapResult).
  static LpStatus statusFromHighs(HighsModelStatus status);
  // The method a solve with these options and the request's method runs:
  // the analytic centre overrides any method.
  static LpMethod effectiveMethodOf(const HighsOptions& options,
                                    LpMethod method);
  // The option values a request leaves in force.
  static LpSolveDefaults solveDefaultsOf(const HighsOptions& options);
  // What an LP on a solver object offers, as the request dump records it.
  static const uint32_t kCapabilities;
  // A HighsBasis as the tree's basis (no payload) and back (any payload
  // dropped): basisFromObject and basisToObject of BeersHighsConversions.h.
  static void fromHighsBasis(const HighsBasis& from, LpBasis& to);
  static void toHighsBasis(const LpBasis& from, HighsBasis& to);

 private:
  // The request's per-solve option overrides with the values they
  // replace (restored after the solve).
  struct SavedOptions {
    double time_limit = 0, objective_bound = 0;
    HighsInt simplex_iteration_limit = 0, ipm_iteration_limit = 0,
             simplex_strategy = 0;
    std::string solver, presolve, run_crossover;
    bool time_limit_set = false, objective_bound_set = false,
         simplex_iteration_limit_set = false, ipm_iteration_limit_set = false,
         simplex_strategy_set = false, solver_set = false,
         presolve_set = false, run_crossover_set = false,
         ipm_basis_cleanup_set = false;
    bool any() const {
      return time_limit_set || objective_bound_set ||
             simplex_iteration_limit_set || ipm_iteration_limit_set ||
             simplex_strategy_set || solver_set || presolve_set ||
             run_crossover_set || ipm_basis_cleanup_set;
    }
    // Nothing saved (the values are read only under their flags)
    void clearFlags() {
      time_limit_set = objective_bound_set = simplex_iteration_limit_set =
          ipm_iteration_limit_set = simplex_strategy_set = solver_set =
              presolve_set = run_crossover_set = ipm_basis_cleanup_set = false;
    }
  };
  // The set-up of one solve: made before the solve or, for a request the
  // routes may answer, by the object when a solve reads it (setUpOf).
  struct SolveSetUp {
    const LpSolveRequest* request = nullptr;
    double work_stop = kHighsInf;
    SavedOptions saved;
    bool applied = false;
    std::chrono::steady_clock::time_point since;
  };
  LpReturn applyRequest(const LpSolveRequest& request, SavedOptions& saved);
  void restoreRequest(const SavedOptions& saved);
  LpReturn applyThreadPolicy();
  void armCallback(const LpSolveRequest& request, double work_stop);
  void disarmCallback();
  static bool setUpOf(void* data, bool begin);
  bool validAddVectors(HighsInt num, HighsInt num_nz, const HighsInt* start,
                       const HighsInt* index, const double* value,
                       HighsInt dim);
  void noteLoad(double entries) {
    if (work_clock_ == BeersLpWorkClock::kAuxiliary)
      load_work_ += kAuxTicksPerLoadEntry * entries + kAuxTicksPerLoadCall;
  }
  void noteLoad() {
    noteLoad(double(lp_.getNumNz()) + double(lp_.getNumRow()) +
             double(lp_.getNumCol()));
  }
  static double workClockOf(const void* data);
  LpMethod effectiveMethod(LpMethod method) const;
  void fillResult(HighsStatus call_status, LpSolveResult& result) const;
  void finish(const LpSolveRequest& request, LpSolveResult& result,
              const LpRequestDumpTicket& dump,
              std::chrono::steady_clock::time_point start);

  // The object of an LP that owns it (declared first: lp_ refers to it).
  std::unique_ptr<Highs> owned_;
  Highs& lp_;
  BeersLpWorkClock work_clock_ = BeersLpWorkClock::kTicks;
  double load_work_ = 0;
  // The work account (setWorkAccount) and effort() at its last booking.
  double* work_account_ = nullptr;
  double work_booked_ = 0;
  bool timed_solves_ = false;
  HighsCallbackFunctionType chain_;
  void* chain_data_ = nullptr;
  LpSettings settings_;
  std::string barrier_solver_ = kIpmString;
  bool run_entry_ = false;
  LpSolveResult last_result_;
  SolveSetUp set_up_;
  double stop_work_ = kHighsInf;
  const std::atomic<bool>* stop_flag_ = nullptr;
  bool stop_work_fired_ = false;
  bool stop_flag_fired_ = false;
  bool callback_installed_ = false;
  bool callback_started_ = false;
  double solved_primal_tolerance_ = -1.0;
  HVector hvector_scratch_;
  HighsBasis basis_scratch_;
  mutable LpBasis status_scratch_;
  std::vector<LpIndex> add_vector_marks_;
};

#endif  // LP_IFACE_BEERS_OBJECT_LP_H_
