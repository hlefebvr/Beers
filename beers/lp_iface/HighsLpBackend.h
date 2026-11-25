/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/HighsLpBackend.h
 * @brief The HiGHS adapter behind LpSolverInterface: forwards to Highs.
 *
 * This class and its .cpp are the only code of the interface that touches
 * Highs.  Stage 1 contract: every neutral call is a direct forward to the
 * Highs method the call sites use today, with no extra arithmetic, so
 * migrating a site through this class is bitwise neutral.  The per-method
 * forwarding table is in beers/docs/lp_solver_interface.md.
 *
 * Neutral -> native conversions done here: LpReturn <-> HighsStatus,
 * LpSense <-> ObjSense, LpBasisStatus <-> HighsBasisStatus (same
 * numbering, asserted), LpModel <-> HighsLp (copied, or moved for the
 * rvalue load), and LpIndex <-> HighsInt.  LpIndex is 32-bit; in a
 * HIGHSINT64 build HighsInt is 64-bit and index arrays are converted
 * through scratch buffers, otherwise the types coincide and nothing is
 * copied.
 *
 * HiGHS-only set-up and the raw solver live on this class (its public
 * methods use HiGHS names and types freely).  Callers reach them by
 * checking LpSolverInterface::kind() and casting, through
 * HighsLpBackend::from().  Every such use outside set-up is tagged
 * `LPIFACE-HATCH(<site id>): <reason>` (design note, access rule).
 */
#ifndef LP_IFACE_HIGHS_LP_BACKEND_H_
#define LP_IFACE_HIGHS_LP_BACKEND_H_

#include <atomic>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp_iface/LpSolverInterface.h"

class BeersLpRoutes;
#include "util/HVector.h"


// Which Highs entry point solve() calls.
//  kRun         Highs::run(), what the auxiliary LPs use (hgs_optimize, the
//               lambda-cleanup LP, the SD root probe and EF)
//  kOptimizeLp  Highs::optimizeLp(), the MIP layer's minimal LP solve
enum class HighsLpEntry { kRun = 0, kOptimizeLp };

// What effort() counts on an instance (HighsLpBackend::setWorkAccounting).
// One mode per instance; the modes do not combine.
//  kTicks      HEkk's cumulative synthetic ticks only: the MIP's node-LP
//              route and every LP not marked otherwise (the default).
//  kAuxiliary  the auxiliary-LP clock (make_aux_lp): the ticks plus the
//              scan, presolve, postsolve and model-load terms at the kAux*
//              constants, in synthetic ticks.
//  kBlock      the PADM block clock: blockWorkOf(), in policy ticks.  Model
//              loads are not booked (the block was loaded once, before its
//              first solve, as a solver object it booked none either).
// Under kAuxiliary and kBlock a request with a work stop also stops its LP
// presolve on that stop.
enum class HighsLpWork { kTicks = 0, kAuxiliary, kBlock };

struct HighsLpBackendConfig {
  HighsLpEntry entry = HighsLpEntry::kRun;
  // Passed with Highs::passOptions before anything else, if non-null.
  // Used by the constructor only; not kept.
  const HighsOptions* options = nullptr;
  // Highs::setProfiling target, if non-null.  Required for kOptimizeLp:
  // Highs::optimizeLp does not set one up itself (run() does), and
  // returnFromSolveLpSimplex dereferences it.  Give it here, through
  // setProfiling, or with Highs::initializeSingleThreadedProfiling on
  // highs(), exactly as a raw Highs needs it today.
  // kOptimizeLp also requires the calling thread to belong to a task
  // scheduler (the MIP's solve thread or one of its workers):
  // Highs::optimizeLp does not initialise one (run() does, in
  // initializeMultiThreading), and HEkk::chooseSimplexStrategyThreads
  // dereferences it.  On a bare thread, call
  // highs::parallel::initialize_scheduler() first.
  HighsProfiling* profiling = nullptr;
  // output_flag = false at construction (every internal LP today).
  bool silent = true;
  // `solver` value for LpMethod::kBarrier: kIpmString (HiGHS chooses),
  // kIpxString or kHipoString (HighsLpRelaxation picks from mip_ipm_solver).
  std::string barrier_solver = kIpmString;
  // What effort() counts (setWorkAccounting).
  HighsLpWork work = HighsLpWork::kTicks;
};

class HighsLpBackend : public LpSolverInterface {
 public:
  explicit HighsLpBackend(
      const HighsLpBackendConfig& config = HighsLpBackendConfig());
  ~HighsLpBackend() override;

  // The concrete adapter behind `solver` (its standard solver, for a
  // composite), or nullptr if that is another backend (checks kind()).
  static HighsLpBackend* from(LpSolverInterface* solver) {
    if (solver != nullptr) solver = solver->standardSolver();
    return solver != nullptr && solver->kind() == LpBackendKind::kDefault
               ? static_cast<HighsLpBackend*>(solver)
               : nullptr;
  }
  static const HighsLpBackend* from(const LpSolverInterface* solver) {
    if (solver != nullptr) solver = solver->standardSolver();
    return solver != nullptr && solver->kind() == LpBackendKind::kDefault
               ? static_cast<const HighsLpBackend*>(solver)
               : nullptr;
  }

  // ---- LpSolverInterface ---------------------------------------------------
  LpBackendKind kind() const override { return LpBackendKind::kDefault; }
  uint32_t capabilities() const override;
  std::unique_ptr<LpSolverInterface> clone() const override;
  LpReturn configure(const LpSettings& settings) override;
  double dualFeasibilityTolerance() const override {
    return highs_.getOptions().dual_feasibility_tolerance;
  }
  // The HiGHS options: feasibility tolerances, simplex_iteration_limit,
  // time_limit, small_matrix_value.
  LpSolveDefaults solveDefaults() const override;
  // effectiveMethod: `solver` / `simplex_strategy`, with icrash and
  // run_centring overriding any method.
  LpMethod resolvedMethod(LpMethod method) const override {
    return effectiveMethod(method);
  }
  // The HighsModelStatus of an Optimal, Infeasible, Unbounded, cutoff
  // (kObjectiveBound), iteration- or time-limit outcome; -1 otherwise.
  int nativeStatusCode(LpStatus status) const override;
  // The LP presolve of HiGHS run on the incumbent LP by a presolve
  // component of this backend (no Highs::run, no simplex), and its
  // postsolve stack undone on the reduced LP's solution and basis, with
  // the basis refined as before the clean-up solve of Highs::run.  The
  // Highs object's solver state is not touched.  On an auxiliary LP
  // (HighsLpWork::kAuxiliary) the reduction reports its presolve work in
  // ticks, on a block LP (HighsLpWork::kBlock) in policy ticks.
  LpReturn reduceModel(double time_limit, LpReduction& reduction) override;
  LpReturn expandReduced(const LpBasis& reduced_basis,
                         const std::vector<double>& col_value_reduced,
                         const std::vector<double>& col_dual_reduced,
                         const std::vector<double>& row_dual_reduced,
                         LpBasis& basis,
                         std::vector<double>& col_value) override;
  void releaseReduction() override;
  // A callback chain armed, or a crossed bound.
  bool nativeSolveRequired() const override {
    return chain_ != nullptr || num_crossed_ != 0;
  }
  // Simplex (dual or primal) honours both; it is also what kDefault means
  // when `solver` is "simplex" or "choose" (HiGHS's LP path takes simplex
  // for "choose": solveLp's useIpm).  Barrier (IPX, HiPO) polls
  // kCallbackIpmInterrupt, so it honours the interrupt flag.  Its counted
  // work is the simplex clean-up after crossover (HEkk ticks; the interior
  // point and IPX's own crossover count none), which polls
  // kCallbackSimplexInterrupt: barrier honours the work limit, stopping
  // within that clean-up, whenever crossover can run (`crossover` kOn, or
  // kDefault with run_crossover "on" or "choose"); without crossover it
  // counts nothing and refuses.  The clean-up runs only in two cases:
  // (1) IPX/HiPO returns an unwelcome status (kUnknown, or
  // kUnboundedOrInfeasible without allow_unbounded_or_infeasible) and
  // run_crossover != "off" and !run_centring (HighsSolve.cpp, solveLp);
  // (2) after postsolve of a presolved LP that recovered a valid basis
  // (crossover ran): a simplex solve of the original LP from that basis,
  // often 0 iterations (Highs.cpp, "Solving the original LP from the
  // solution after postsolve").  A request with crossover_cleanup kOff
  // runs neither (Highs::setIpmBasisCleanup): it returns the postsolved
  // crossover basis (kUnknown unless the KKT check confirms optimality).
  // Otherwise a barrier solve does no counted
  // work, and the limit never binds.  First order (PDLP) polls no callback and
  // counts no ticks: neither.  Any other `solver` value: neither.  Two
  // options override every method, explicit ones included: run_centring
  // (IPX for the analytic centre: the interrupt only) and icrash (ICrash
  // first: neither).
  //
  // Thread policy (applied at each solve, not restored): kSerial sets
  // threads = auxiliarySolveThreads() and parallel = off
  // (beers/mip/HighsAuxiliarySolve.h).
  // kFixed sets threads = num_threads; Highs::run() then refuses the solve
  // (kError before any work) unless num_threads equals the size of the
  // scheduler the calling thread belongs to.  On a thread with no
  // scheduler, run() creates one of num_threads.
  bool honoursWorkLimit(LpMethod method,
                        LpToggle crossover = LpToggle::kDefault) const override;
  // Simplex only: barrier's interior point (and IPX's own crossover) count
  // no ticks, first order counts none at all.
  bool countsAllWork(LpMethod method,
                     LpToggle crossover = LpToggle::kDefault) const override;
  bool honoursInterrupt(LpMethod method) const override;

  LpReturn loadModel(const LpModel& model) override;
  LpReturn loadModel(LpModel&& model) override;
  LpIndex numCols() const override;
  LpIndex numRows() const override;
  LpSense objectiveSense() const override;
  double objectiveOffset() const override;
  LpReturn getColCosts(LpIndex from, LpIndex to, double* cost) const override;
  LpReturn getColBounds(LpIndex from, LpIndex to, double* lower,
                        double* upper) const override;
  LpReturn getRowBounds(LpIndex from, LpIndex to, double* lower,
                        double* upper) const override;
  LpReturn getColumn(LpIndex col, std::vector<LpIndex>& index,
                     std::vector<double>& value) const override;
  LpReturn getRow(LpIndex row, std::vector<LpIndex>& index,
                  std::vector<double>& value) const override;
  LpCount numNonzeros() const override;
  // The views are the arrays of Highs's incumbent HighsLp.  HiGHS may
  // change them itself during a solve (calledOptimizeModel's
  // infeasibleBoundsOk() fixes bounds that cross by less than the primal
  // feasibility tolerance); the views show that.
  const double* colCostData() const override;
  const double* colLowerData() const override;
  const double* colUpperData() const override;
  const double* rowLowerData() const override;
  const double* rowUpperData() const override;
  // The incumbent HighsLp's a_matrix_ arrays when it is column-wise (HiGHS
  // keeps it so: passModel and the edits preserve the format), else a
  // column-wise copy.  Converted copies when LpIndex and HighsInt differ.  Entry
  // order within a column: the load order, with rows added later appended
  // (deleteRows keeps the relative order).
  bool colwiseMatrixData(const LpIndex*& start, const LpIndex*& index,
                         const double*& value) const override;
  // fromHighsLp of the incumbent HighsLp (a row-wise matrix is converted).
  LpReturn getModel(LpModel& model) const override;

  LpReturn changeObjectiveSense(LpSense sense) override;
  LpReturn changeObjectiveOffset(double offset) override;
  LpReturn changeColCosts(LpIndex num, const LpIndex* cols,
                          const double* cost) override;
  LpReturn changeColCostsRange(LpIndex from, LpIndex to,
                               const double* cost) override;
  LpReturn changeColBounds(LpIndex num, const LpIndex* cols,
                           const double* lower, const double* upper) override;
  LpReturn changeColBoundsRange(LpIndex from, LpIndex to, const double* lower,
                                const double* upper) override;
  LpReturn changeRowBounds(LpIndex num, const LpIndex* rows,
                           const double* lower, const double* upper) override;
  LpReturn changeRowBoundsRange(LpIndex from, LpIndex to, const double* lower,
                                const double* upper) override;
  LpReturn changeCoefficient(LpIndex row, LpIndex col, double value) override;
  LpReturn addRows(LpIndex num, const double* lower, const double* upper,
                   LpIndex num_nz, const LpIndex* start, const LpIndex* index,
                   const double* value) override;
  LpReturn addCols(LpIndex num, const double* cost, const double* lower,
                   const double* upper, LpIndex num_nz, const LpIndex* start,
                   const LpIndex* index, const double* value) override;
  LpReturn deleteRowsRange(LpIndex from, LpIndex to) override;
  LpReturn deleteRowsMask(LpIndex* mask) override;
  LpReturn deleteColsRange(LpIndex from, LpIndex to) override;
  LpReturn deleteColsMask(LpIndex* mask) override;

  LpReturn getBasis(LpBasis& basis) const override;
  LpReturn setBasis(const LpBasis& basis) override;
  bool basisValid() const override;
  LpBasisStatus colBasisStatus(LpIndex col) const override;
  LpBasisStatus rowBasisStatus(LpIndex row) const override;
  LpReturn clearSolverState() override;
  // fillResult of the live model status and HighsInfo; kWarning (and
  // kNotSolved, scalars unknown) while the model status is kNotset --
  // nothing loaded, never solved, or invalidated -- and when
  // HighsInfo::valid is false.
  LpReturn currentSolveState(LpSolveResult& state) const override;

  bool primalValuesValid() const override;
  bool dualValuesValid() const override;
  const std::vector<double>& colValues() const override;
  const std::vector<double>& colDuals() const override;
  const std::vector<double>& rowValues() const override;
  const std::vector<double>& rowDuals() const override;
  double objectiveValue() const override;
  // Highs::solution_'s vectors: calledOptimizeModel may build a starting
  // basis from them (basisForSolution) when the basis is not valid.
  std::vector<double>& mutableColValues() override;
  std::vector<double>& mutableColDuals() override;
  void deferDualExport() override;

  LpReturn getFarkasRay(bool& has_ray, LpSparseVector& multipliers) override;
  bool hasFactorization() const override;
  const LpIndex* basicHeader() const override;
  LpReturn basisInverseRow(LpIndex position, LpSparseVector& row) override;
  // Highs::getBasisInverseRow (dense right-hand side, expected density 1)
  // where basisInverseRow() calls getBasisInverseRowSparse (the simplex's
  // row_ep density): the kernels differ, so the results can differ in the
  // last bits.
  LpReturn basisInverseRowDense(LpIndex position, double* row) override;
  LpReturn tableauRow(LpIndex position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr) override;
  // Highs::getReducedRow without an index list.
  LpReturn tableauRowDense(LpIndex position, double* row,
                           const double* binv_row = nullptr) override;
  LpReturn tableauColumn(LpIndex col, LpSparseVector& column) override;
  // Highs::setSolution with the column values only (basisForSolution then
  // crashes a basis from them at the next solve).
  LpReturn setPrimalStart(LpIndex num, const double* col_values) override;
  const double* dualEdgeWeights() const override;
  LpReturn saveIterate() override;
  LpReturn restoreIterate() override;
  void notifyExternalChange(uint32_t changes) override;
  // The retained states of the object's simplex solver (the engine's
  // routes under bilevel_simplex_solver = beers-lp, none under highs):
  // the probe's saved iterate, kept starts, their bytes, whether the
  // routes take a hinted request.
  LpReturn saveIterateForHints(uint32_t hints) override;
  bool hintedIterateSaved() const override;
  void keepStart(LpStartTag& tag) override;
  void releaseStart(const LpStartTag& tag) override;
  void preferStart(const LpStartTag& tag) override;
  size_t retainedBytes() const override;
  bool routesHints(uint32_t hints) const override;

  // ---- The LP's class for the object's simplex solver ---------------------
  // Which routes of the engine implementation the LP takes
  // (Highs::setSimplexClass): the node route's states and the cleanup lane
  // (createRoutedLpSolver sets them), the tally class of its auxiliary
  // requests, the label of its report lines.
  void setRouteClass(const BeersSimplexClass& cls);
  const BeersSimplexClass& routeClass() const;
  void enableCleanupLane(bool on);
  void setAuxiliaryClass(LpRouteClass cls);
  void setReportLevel(int level);
  // The engine's routes of the object (null under highs, or while the LP's
  // class takes no route): counters for the request dump and tests.
  const BeersLpRoutes* routes() const;
  BeersLpRoutes* routes();

  // ---- HiGHS-only set-up (reached through from()) ------------------------
  // kLpInfiniteBound holds as long as the HiGHS option infinite_bound keeps
  // its default (1e20): HiGHS then stores every bound with |v| >= 1e20 as
  // +-kHighsInf.  The constructor and passHighsOptions() reset any other
  // value to 1e20 and report it as kWarning (constructionStatus() for the
  // constructor).  Setting it through highs() breaks the contract.
  HighsStatus constructionStatus() const { return construction_status_; }
  void setEntry(HighsLpEntry entry) { config_.entry = entry; }
  HighsLpEntry entry() const { return config_.entry; }
  // The native options as they stand, read without a hand-out (no
  // delegate event, unlike highs()): the request dump records them.
  const HighsOptions& nativeOptions() const { return highs_.getOptions(); }
  // Highs::passOptions; for owners that derive the LP's options from a MIP's
  // (HighsLpRelaxation::applyRelaxationTuning stays with its owner).
  // kWarning if the options' infinite_bound had to be reset (see above).
  HighsStatus passHighsOptions(const HighsOptions& options);
  void setProfiling(HighsProfiling* profiling);
  // Highs::initializeSingleThreadedProfiling: a private profiling target
  // for an instance solved off the MIP's solve thread.
  void initializeSingleThreadedProfiling(HighsProfiling* profiling);
  // HiGHS-only options that have no neutral meaning (scaling, pricing,
  // edge weights, perturbation, console logging): Highs::setOptionValue,
  // for set-up.  infinite_bound is refused (kError, nothing set); see
  // above.  The const char* overload keeps a string literal from binding
  // to bool.
  HighsStatus setHighsOptionValue(const std::string& name, bool value);
  HighsStatus setHighsOptionValue(const std::string& name, HighsInt value);
  HighsStatus setHighsOptionValue(const std::string& name, double value);
  HighsStatus setHighsOptionValue(const std::string& name,
                                  const std::string& value);
  HighsStatus setHighsOptionValue(const std::string& name, const char* value);
  // The `solver` value LpMethod::kBarrier selects from now on.
  void setBarrierSolver(const std::string& solver) {
    config_.barrier_solver = solver;
  }
  // Whether this build accepts `solver` (kHipoString needs the HiPO extras
  // library) as a barrier solver.
  static bool barrierSolverAvailable(const std::string& solver);
  // The backend owns the Highs callback slot: it installs one callback for
  // kCallbackSimplexInterrupt and kCallbackIpmInterrupt that evaluates the
  // request's work stop (simplex only) and interrupt flag, then calls
  // `chain` (if set) with the original arguments.  With a chain both
  // interrupt points are active during every solve.  The root-LP race's
  // HiGHS lanes chain their IPM-phase clock here.
  void setCallbackChain(HighsCallbackFunctionType chain, void* chain_data);
  // Load a HighsLp directly (no LpModel copy), for owners that already hold
  // one.  Refuses a non-continuous integrality_ (kError, model untouched).
  // Annotation channels (bilevel_, ...) are forwarded unchanged.
  LpReturn loadHighsLp(const HighsLp& lp);
  LpReturn loadHighsLp(HighsLp&& lp);
  // Load a HighsLp into any backend: loadHighsLp on this adapter (no
  // LpModel copy; annotation channels forwarded), fromHighsLp + loadModel
  // on any other.  For owners whose model is a HighsLp (the MIP's own
  // models).  kError (instance untouched) for a non-continuous integrality_.
  static LpReturn loadHighsLpInto(LpSolverInterface& solver, const HighsLp& lp);
  static LpReturn loadHighsLpInto(LpSolverInterface& solver, HighsLp&& lp);

  // Route every index array through the conversion buffers even when
  // LpIndex and HighsInt coincide, so the HIGHSINT64 code paths run in a
  // default build.  For tests; one way only (a build whose types differ
  // always converts).
  void forceIndexConversionForTesting();

  // ---- Raw solver (migration and out-of-scope features only) -------------
  // Every use is tagged LPIFACE-HATCH(<site id>) and reports mutations with
  // notifyExternalChange().  Nobody may call setCallback on it.
  // An owning composite (setDelegateOwner) first hands its specialised
  // solver's state to this backend (a native warm re-solve when that solver
  // answered last); mutable access also makes it drop its independent
  // state, const access keeps it.
  Highs& highs();
  const Highs& highs() const;

  // ---- Work accounting --------------------------------------------------
  // Selects what effort() and a request's work limit count (HighsLpWork).
  // Set before the first solve; clone() keeps it.
  void setWorkAccounting(HighsLpWork work) { config_.work = work; }
  HighsLpWork workAccounting() const { return config_.work; }

  // The auxiliary-LP clock (kAuxiliary; the bilevel heuristics' and
  // services' LPs, make_aux_lp) adds the work the synthetic ticks leave
  // out, each at a constant number of ticks per unit calibrated against
  // the ticks these LPs already book per wall second (measurement:
  // docs/determinism.md, "Auxiliary-LP clock"):
  //   synthetic ticks
  //   + scan entries x kAuxTicksPerScanEntry     (Highs::cumulativeScanWork:
  //                                               PRICE / CHUZC / CHUZR)
  //   + presolve units x kAuxTicksPerPresolveWork
  //   + postsolve units x kAuxTicksPerPostsolveWork
  //   + loadWork().
  static constexpr double kAuxTicksPerScanEntry = 0.36;
  static constexpr double kAuxTicksPerPresolveWork = 39.0;
  static constexpr double kAuxTicksPerPostsolveWork = 0.85;
  static constexpr double kAuxTicksPerLoadEntry = 15.0;
  static constexpr double kAuxTicksPerLoadCall = 980.0;
  // Model-load work booked so far, in ticks (0 unless kAuxiliary):
  // kAuxTicksPerLoadEntry per nonzero, row and column loaded plus
  // kAuxTicksPerLoadCall per load / addRows / addCols call.
  double loadWork() const { return load_work_; }

  // The PADM block clock (kBlock; make_lp_from in beers/data/aux_lp.h),
  // the deterministic clock the heuristic's budgets and its per-solve clamp
  // are denominated in, in policy ticks (det_ticks_per_sec()):
  //   update ticks
  //   + build ticks / kBuildTicksPerPolicyTick
  //   + scan entries x kPolicyTicksPerScanEntry
  //   + presolve units x kPolicyTicksPerPresolveWork
  //   + postsolve units x kPolicyTicksPerPostsolveWork.
  // Update ticks are HEkk's synthetic ticks (FTRAN / BTRAN / DSE updates);
  // build ticks the HFactor builds that leave no update tick; scan entries
  // the PRICE / CHUZC / CHUZR entries visited; presolve and postsolve units
  // those of Highs::cumulativePresolveWork / cumulativePostsolveWork.  The
  // calibration of each constant (instances, timings) is in
  // docs/determinism.md: "Node-PADM work budget inside block solves"
  // (build ticks), "PADM block solves: PRICE/CHUZC/CHUZR scan work" and
  // "PADM block presolve and postsolve".
  static constexpr double kBuildTicksPerPolicyTick = 64.0;
  static constexpr double kPolicyTicksPerScanEntry = 0.25;
  static constexpr double kPolicyTicksPerPresolveWork = 26.0;
  static constexpr double kPolicyTicksPerPostsolveWork = 0.73;
  // The block work of a solver object: of this backend's own (kBlock), and
  // of a PADM block that is solved as a whole solver object (a MIP or QP
  // block).
  static double blockWorkOf(const Highs& solver) {
    return solver.cumulativeSyntheticTick() +
           solver.cumulativeBuildSyntheticTick() / kBuildTicksPerPolicyTick +
           solver.cumulativeScanWork() * kPolicyTicksPerScanEntry +
           solver.cumulativePresolveWork() * kPolicyTicksPerPresolveWork +
           solver.cumulativePostsolveWork() * kPolicyTicksPerPostsolveWork;
  }
  // The raw counters behind the work measures and the run clock, of this
  // instance or of a solver object, for diagnostics (the PADM block trace).
  struct NativeWork {
    double update = 0.0, build = 0.0, scan = 0.0;
    double presolve = 0.0, postsolve = 0.0;
    double run_time = 0.0;
  };
  static NativeWork nativeWorkOf(const Highs& solver);
  NativeWork nativeWork() const { return nativeWorkOf(highs_); }

  // ---- Conversions ---------------------------------------------------------
  // HighsLp -> LpModel (column-wise copy).  kError for a non-continuous
  // integrality_; names and annotation channels are not carried.
  static LpReturn fromHighsLp(const HighsLp& from, LpModel& to);
  static void toHighsLp(const LpModel& from, HighsLp& to);
  static void toHighsLp(LpModel&& from, HighsLp& to);
  static void toHighsBasis(const LpBasis& from, HighsBasis& to);
  static void fromHighsBasis(const HighsBasis& from, LpBasis& to);
  // Status table of the design note; kInterrupt maps to kInterrupted (the
  // backend itself tells kWorkLimit apart).
  static LpStatus statusFromHighs(HighsModelStatus status);
  static LpReturn returnFromHighs(HighsStatus status);

 protected:
  LpReturn solveNative(const LpSolveRequest& request, double native_work_stop,
                       LpSolveResult& result) override;
  // Native effort, as the work accounting selects (HighsLpWork).  One LP
  // work unit is one unit of that clock exactly.
  double nativeEffort() const override {
    switch (config_.work) {
      case HighsLpWork::kAuxiliary:
        return highs_.cumulativeSyntheticTick() + auxiliaryExtraWork();
      case HighsLpWork::kBlock:
        return blockWorkOf(highs_);
      case HighsLpWork::kTicks:
        break;
    }
    return highs_.cumulativeSyntheticTick();
  }
  double auxiliaryExtraWork() const {
    return kAuxTicksPerScanEntry * highs_.cumulativeScanWork() +
           kAuxTicksPerPresolveWork * highs_.cumulativePresolveWork() +
           kAuxTicksPerPostsolveWork * highs_.cumulativePostsolveWork() +
           load_work_;
  }
  // Book one model load of `entries` nonzeros, rows and columns
  // (kAuxiliary only).
  void noteLoad(double entries) {
    if (config_.work == HighsLpWork::kAuxiliary)
      load_work_ += kAuxTicksPerLoadEntry * entries + kAuxTicksPerLoadCall;
  }
  double nativeEffortPerUnit() const override { return 1.0; }

 private:
  // Apply the request's per-solve overrides, remembering the values they
  // replace; restore them afterwards.
  struct SavedOptions {
    double time_limit;
    double objective_bound;
    HighsInt simplex_iteration_limit;
    HighsInt ipm_iteration_limit;
    HighsInt simplex_strategy;
    std::string solver;
    std::string presolve;
    std::string run_crossover;
    bool time_limit_set = false, objective_bound_set = false,
         simplex_iteration_limit_set = false, ipm_iteration_limit_set = false,
         simplex_strategy_set = false, solver_set = false,
         presolve_set = false, run_crossover_set = false,
         ipm_basis_cleanup_set = false;
  };
  LpReturn applyRequest(const LpSolveRequest& request, SavedOptions& saved);
  void restoreRequest(const SavedOptions& saved);
  void armCallback(const LpSolveRequest& request, double native_work_stop);
  void disarmCallback();
  void fillResult(HighsStatus call_status, LpSolveResult& result) const;
  // This backend's clock (nativeEffort), as the request's work clock.
  static double workClockOf(const void* data);
  // The method a request runs: request.method, or the one `solver` selects.
  LpMethod effectiveMethod(LpMethod method) const;
  // Crossed-bound tracker (num_crossed_): crossed entries among a set or a
  // range of columns (cols) or rows, and a full recount.
  HighsInt crossedAmong(bool cols, LpIndex num, const LpIndex* set) const;
  HighsInt crossedInRange(bool cols, LpIndex from, LpIndex to) const;
  void recountCrossed();
  // Reset infinite_bound to kLpInfiniteBound; kWarning if it differed.
  HighsStatus enforceInfiniteBound();
  // LpIndex array as HighsInt array: the array itself when the types
  // coincide, otherwise a converted copy in `buffer`.
  const HighsInt* highsIndex(const LpIndex* data, LpIndex num,
                             std::vector<HighsInt>& buffer) const;

  // The native warm re-solve of a raw hand-out (highs()).
  void nativeResolve();
  // Auxiliary-LP model-load work, in ticks (noteLoad), part of
  // nativeEffort().
  double load_work_ = 0;

  Highs highs_;
  HighsLpBackendConfig config_;
  LpSettings settings_;
  HighsStatus construction_status_ = HighsStatus::kOk;

  // Callback state (read by the installed callback during a solve).
  HighsCallbackFunctionType chain_;
  void* chain_data_ = nullptr;
  bool callback_installed_ = false;
  bool callback_started_ = false;
  double work_stop_ = kLpInf;
  const std::atomic<bool>* interrupt_ = nullptr;
  bool work_stop_fired_ = false;
  bool interrupt_fired_ = false;
  // The primal feasibility tolerance of the last solve: the status of an LP
  // without columns is decided at it, also when the solve state is read
  // after the tolerance changed.  < 0: no solve yet.
  double solved_primal_tolerance_ = -1.0;

  // Columns and rows with lower > upper (contract: crossed bounds; a
  // composite owner reads it through nativeSolveRequired()).
  HighsInt num_crossed_ = 0;


  // The presolve component of the last reduceModel (its postsolve stack).
  struct Reduction;
  std::unique_ptr<Reduction> reduction_;

  // setBasis's HighsBasis (every field toHighsBasis writes is overwritten).
  HighsBasis basis_scratch_;
  // Scratch for sparse tableau/ray queries (HiGHS fills HVector).
  HVector scratch_;
  // Convert index arrays (LpIndex != HighsInt, or forceIndexConversionForTesting()).
  bool convert_index_;
  // Index conversion scratch (used only when convert_index_).
  std::vector<HighsInt> index_scratch_;
  std::vector<HighsInt> index_scratch2_;
  mutable std::vector<LpIndex> header_scratch_;
  mutable std::vector<LpIndex> matrix_start_scratch_;
  mutable std::vector<LpIndex> matrix_index_scratch_;
  mutable std::vector<double> matrix_value_scratch_;
};

// ---- Selection from HiGHS options ------------------------------------------
// The node engine the solver option bilevel_simplex_solver selects: kBeersLp
// for beers-lp (the default), kNone for highs.  Every LP that carries routed
// hints takes it from the options of the model it serves, so the choice is
// per solver instance, not process-wide.
LpNodeEngine lpNodeEngineFromOptions(const HighsOptions& options);
// A fresh solver for an LP that carries routed hints:
// createLpSolver(lpNodeEngineFromOptions(options)), with the composite's
// cleanup lane as bilevel_node_lp_cleanup_lane says, and the solver
// object selecting the host's simplex solver (selectHostSimplexSolver).
std::unique_ptr<LpSolverInterface> createRoutedLpSolver(
    const HighsOptions& options);
// The solver object behind `lp` (the adapter, or the composite's standard
// backend) selects the simplex solver of its host (bilevel_simplex_solver
// of `controls`): an LP built for a host solves with the host's simplex
// solver whatever routes sit above it, so that under "highs" no object of
// the run builds the engine and under "beers-lp" none the built-in.
void selectHostSimplexSolver(LpSolverInterface& lp,
                             const beers::core::FeatureControlFields& controls);

#endif  // LP_IFACE_HIGHS_LP_BACKEND_H_
