/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/HighsLpBackend.h
 * @brief The HiGHS adapter behind LpSolverInterface: forwards to Highs.
 *
 * This class and its .cpp are the only code of the interface that touches
 * Highs.  Stage 1 contract: every neutral call is a direct forward to the
 * Highs method the call sites use today, with no extra arithmetic, so
 * migrating a site through this class is bitwise neutral.  The per-method
 * forwarding table is in highs/bilevel/docs/lp_solver_interface.md.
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
#include "lp_iface/LpRouteTally.h"
#include "lp_iface/LpSolverInterface.h"
#include "util/HVector.h"

class HighsNodeLpTrace;
class PinCleanupLane;
struct PinCleanupStats;
struct PinNodeStats;
namespace pinlp {
class DualSimplex;
}

// Which Highs entry point solve() calls.
//  kRun         Highs::run(), what the auxiliary LPs use (hgs_optimize, the
//               lambda-cleanup LP, the SD root probe and EF)
//  kOptimizeLp  Highs::optimizeLp(), the MIP layer's minimal LP solve; with
//               kLpHintNodeResolve, Highs::optimizeLpNodeResolve()
enum class HighsLpEntry { kRun = 0, kOptimizeLp };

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
  // Auxiliary-LP work accounting (setAuxiliaryWork): effort() also counts
  // the PRICE / CHUZC / CHUZR scans and the LP presolve and postsolve.
  bool auxiliary_work = false;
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
    return solver != nullptr && solver->kind() == LpBackendKind::kHiGHS
               ? static_cast<HighsLpBackend*>(solver)
               : nullptr;
  }
  static const HighsLpBackend* from(const LpSolverInterface* solver) {
    if (solver != nullptr) solver = solver->standardSolver();
    return solver != nullptr && solver->kind() == LpBackendKind::kHiGHS
               ? static_cast<const HighsLpBackend*>(solver)
               : nullptr;
  }

  // ---- LpSolverInterface ---------------------------------------------------
  LpBackendKind kind() const override { return LpBackendKind::kHiGHS; }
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
  // A node-LP trace or a callback chain armed, or a crossed bound.
  bool nativeSolveRequired() const override {
    return node_lp_trace_ != nullptr || chain_ != nullptr || num_crossed_ != 0;
  }
  // Booked in the same term of nativeEffort() as the engine lanes' charge.
  bool addExternalEffort(double native_effort) override {
    pin_effort_ += native_effort;
    return true;
  }
  double ownEffort() const override {
    return highs_.cumulativeSyntheticTick() +
           (config_.auxiliary_work ? auxiliaryExtraWork() : 0.0);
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
  // solution after postsolve").  Otherwise a barrier solve does no counted
  // work, and the limit never binds.  First order (PDLP) polls no callback and
  // counts no ticks: neither.  Any other `solver` value: neither.  Two
  // options override every method, explicit ones included: run_centring
  // (IPX for the analytic centre: the interrupt only) and icrash (ICrash
  // first: neither).
  //
  // Thread policy (applied at each solve, not restored): kSerial sets
  // threads = auxiliarySolveThreads() and parallel = off
  // (mip/HighsAuxiliarySolve.h).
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
  // Hinted-route checkpoints (LpSolverInterface).  The specialised solver
  // is the node engine (pinlp, HBS_PIN_NODE_LP); its routes are the tree,
  // root and probe hints.  saveIterateForHints seeds the engine from the
  // last native Optimal solve when none is loaded (the
  // complementarity probe's pass base; MIP-node workspace settings unless
  // `hints` carries kLpHintBilevelPairTree) and keeps it as the checkpoint.
  // leaveHintedRoute releases the live engine WITHOUT handing its basis to
  // HiGHS (the probe route guard): the next native solve continues from
  // HiGHS's own iterate (basis, factor, edge weights) as the native probe's
  // warm chain does; a sync would cost a refactor and fresh dual edge
  // weights.
  LpReturn saveIterateForHints(uint32_t hints) override;
  bool hintedIterateSaved() const override;
  void leaveHintedRoute() override;
  void keepStart(LpStartTag& tag) override;
  void releaseStart(const LpStartTag& tag) override;
  void preferStart(const LpStartTag& tag) override;
  size_t retainedBytes() const override;
  bool routesHints(uint32_t hints) const override;

  // ---- HiGHS-only set-up (reached through from()) ------------------------
  // kLpInfiniteBound holds as long as the HiGHS option infinite_bound keeps
  // its default (1e20): HiGHS then stores every bound with |v| >= 1e20 as
  // +-kHighsInf.  The constructor and passHighsOptions() reset any other
  // value to 1e20 and report it as kWarning (constructionStatus() for the
  // constructor).  Setting it through highs() breaks the contract.
  HighsStatus constructionStatus() const { return construction_status_; }
  void setEntry(HighsLpEntry entry) { config_.entry = entry; }
  HighsLpEntry entry() const { return config_.entry; }
  // Highs::passOptions; for owners that derive the LP's options from a MIP's
  // (HighsLpRelaxation::applyRelaxationTuning stays with its owner).
  // kWarning if the options' infinite_bound had to be reset (see above).
  HighsStatus passHighsOptions(const HighsOptions& options);
  void setProfiling(HighsProfiling* profiling);
  // Highs::initializeSingleThreadedProfiling: a private profiling target
  // for an instance solved off the MIP's solve thread.
  void initializeSingleThreadedProfiling(HighsProfiling* profiling);
  // HiGHS-only tuning that has no neutral meaning (scaling, pricing, edge
  // weights, carries, intra-solve parallelism): Highs::setOptionValue,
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
  // Adaptive frozen-randvec guard (docs/node_lp_fast_lanes.md).  Freezing
  // the simplex tie-break vectors across warm node re-solves saves the
  // per-call regeneration but is not bit-identical; on some instances the
  // frozen sequence makes warm node re-solves degenerate (iteration count
  // up ~100x).  The owner reports the simplex iteration count of every warm
  // node re-solve here (a performance-only latch); once a window of samples
  // shows a high mean, freezing is latched OFF for the rest of this
  // instance's life (== the safe regenerate-every-call baseline).  A false
  // trip only costs regeneration; a missed blow-up costs ~13x, so the trip
  // is deliberately biased aggressive.  Samples are ignored while freezing
  // is already off on this solver: they would measure regenerated, not
  // frozen, vectors.  A clone starts with a fresh guard.
  void sampleNodeResolveIterations(HighsInt iterations);
  // HBS_NODE_LP_TRACE (docs/node_lp_trace.md): while `trace` is set, every
  // solve records its native Highs call -- the model, basis and per-solve
  // options in place just before it, the outcome and the HEkk timing scopes
  // -- into `trace`, as a tree record if `tree`.  The owner arms it around
  // the solves it wants recorded and disarms it with nullptr; the backend
  // does not own the trace.  A tuned-backend diagnostic: no other backend
  // has it.
  // Label of the PIN_NODE_LP report lines (HBS_PIN_NODE_LP_REPORT): the
  // owning MIP's sub-MIP level (0 = main MIP), -1 when not set.
  void setPinReportLevel(int level);
  void setNodeLpTrace(HighsNodeLpTrace* trace, bool tree) {
    node_lp_trace_ = trace;
    node_lp_trace_tree_ = tree;
  }
  void disableFrozenRandvec() { highs_.disableFrozenRandvec(); }
  bool frozenRandvecLatchedOff() const {
    return highs_.frozenRandvecLatchedOff();
  }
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
  // Mutable access also discards independent checkpoints; const access
  // synchronizes native state while retaining those read-only checkpoints.
  Highs& highs();
  const Highs& highs() const;

  // Counters of the node-engine route (HighsLpBackendPin.h).
  const PinNodeStats& pinNodeStats() const;
  // With HBS_PIN_NODE_LP_REPORT set: the engine lanes' report lines
  // (PIN_CLEANUP*, PIN_NODE_*; HighsLpBackendReport.cpp) to stderr, once per
  // backend; the live workspace's counters join the totals.  The destructor
  // reports for an owner that did not call it.
  void reportPin();
  // Node engine: snapshots that shared their base checkpoint so far
  // (dropped workspaces and the current one).
  int64_t pinSharedSnapshots() const;
  // Explicit testing / embedding override of the environment switch
  // HBS_PIN_NODE_LP (default on).
  void enablePinNodeLp(bool on);

  // ---- Auxiliary-LP work accounting ----------------------------------
  // On an auxiliary LP (the bilevel heuristics' and services' LPs,
  // make_aux_lp) effort() counts the work the synthetic ticks leave out:
  // the PRICE / CHUZC / CHUZR scan entries (Highs::cumulativeScanWork),
  // the LP presolve's and postsolve's work (Highs::cumulativePresolveWork /
  // cumulativePostsolveWork) and the model loads (loadWork(): the
  // nonzeros, rows and columns every load, addRows and addCols hands over,
  // and the calls), each at a constant number of ticks per unit
  // calibrated against the ticks these LPs already book per wall second
  // (kAux* below; measurement in docs/determinism.md).  A request with a
  // work stop also stops its presolve on that stop.  Off (the default),
  // effort() is the synthetic ticks only: the MIP's node-LP route and every
  // other LP keep their clock.  Set before the first solve; clone() keeps
  // it.
  void setAuxiliaryWork(bool on) { config_.auxiliary_work = on; }
  bool auxiliaryWork() const { return config_.auxiliary_work; }
  static constexpr double kAuxTicksPerScanEntry = 0.36;
  static constexpr double kAuxTicksPerPresolveWork = 39.0;
  static constexpr double kAuxTicksPerPostsolveWork = 0.85;
  static constexpr double kAuxTicksPerLoadEntry = 15.0;
  static constexpr double kAuxTicksPerLoadCall = 980.0;
  // Model-load work booked so far, in ticks (0 on an unmarked backend):
  // kAuxTicksPerLoadEntry per nonzero, row and column loaded plus
  // kAuxTicksPerLoadCall per load / addRows / addCols call.
  double loadWork() const { return load_work_; }

  // ---- Cleanup lane (HBS_PIN_CLEANUP; PinCleanupLane.h) ---------------
  const PinCleanupStats& pinCleanupStats() const;
  // The lane's engine (nullptr before its first solve); counters only.
  const pinlp::DualSimplex* pinCleanupEngine() const;
  // Testing / replay override of the environment switch.
  void enablePinCleanup(bool on);
  bool pinCleanupEnabled() const;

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
  // Native effort: HEkk's cumulative synthetic tick count, plus on an
  // auxiliary LP the scan, presolve and postsolve terms (setAuxiliaryWork);
  // one LP work unit is one tick exactly.
  double nativeEffort() const override {
    return highs_.cumulativeSyntheticTick() + pin_effort_ +
           (config_.auxiliary_work ? auxiliaryExtraWork() : 0.0);
  }
  double auxiliaryExtraWork() const {
    return kAuxTicksPerScanEntry * highs_.cumulativeScanWork() +
           kAuxTicksPerPresolveWork * highs_.cumulativePresolveWork() +
           kAuxTicksPerPostsolveWork * highs_.cumulativePostsolveWork() +
           load_work_;
  }
  // Book one model load of `entries` nonzeros, rows and columns
  // (auxiliary LPs only).
  void noteLoad(double entries) {
    if (config_.auxiliary_work)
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
         presolve_set = false, run_crossover_set = false;
  };
  LpReturn applyRequest(const LpSolveRequest& request, SavedOptions& saved);
  void restoreRequest(const SavedOptions& saved);
  void armCallback(const LpSolveRequest& request, double native_work_stop);
  void disarmCallback();
  void fillResult(HighsStatus call_status, LpSolveResult& result) const;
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

  // abandon the live engine, drop the node route's states and workspace
  // and the cleanup lane (structural, option or raw changes).
  void dropPinState();
  // The node-engine route (HighsLpBackendPin.h) and the cleanup lane
  // (PinCleanupLane.h); both always exist.
  class PinRoute;
  std::unique_ptr<PinRoute> pin_;
  std::unique_ptr<PinCleanupLane> clean_;
  bool pin_reported_ = false;  // reportPin ran
  // Effort charged by the engine lanes (native synthetic ticks), part of
  // nativeEffort().
  double pin_effort_ = 0;
  // The `standard` row of the route tally for this LP (LpRouteTally.h).
  LpRouteStandardBuffer route_standard_;
  // Auxiliary-LP model-load work, in ticks (noteLoad), part of
  // nativeEffort().
  double load_work_ = 0;
  // Engine pivots of a declined attempt, added to the native solve's
  // reported iterations (fillResult).
  LpCount native_pin_iterations_ = 0;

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

  // Columns and rows with lower > upper.  While nonzero, a
  // kLpHintNodeResolve solve takes optimizeLp instead of the fast lane,
  // which skips the crossed-bound check (contract: crossed bounds).
  HighsInt num_crossed_ = 0;

  // setNodeLpTrace: the armed capture, if any.
  HighsNodeLpTrace* node_lp_trace_ = nullptr;
  bool node_lp_trace_tree_ = false;

  // Frozen-randvec guard state (sampleNodeResolveIterations).
  static const HighsInt kFreezeGuardWindow = 32;
  static const HighsInt kFreezeGuardMinSamples = 16;
  static const HighsInt kFreezeGuardIterMean = 24;
  bool freeze_guard_latched_ = false;
  HighsInt freeze_guard_iters_[kFreezeGuardWindow] = {0};
  HighsInt freeze_guard_pos_ = 0;
  HighsInt freeze_guard_count_ = 0;
  int64_t freeze_guard_sum_ = 0;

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
// The backend the HiGHS option `lp_backend` selects.  The option is
// validated when set (optionLpBackendOk: a known name, compiled into this
// build), so this never falls back; an unparsable value (impossible through
// the option setters) is defaultLpBackend().  Every LP the solver builds on
// the interface takes its backend from the options of the model it serves,
// so the choice is per solver instance, not process-wide.
LpBackendKind lpBackendFromOptions(const HighsOptions& options);

#endif  // LP_IFACE_HIGHS_LP_BACKEND_H_
