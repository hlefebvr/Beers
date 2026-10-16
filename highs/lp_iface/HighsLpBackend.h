/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/HighsLpBackend.h
 * @brief The HiGHS implementation of LpSolverInterface: forwards to Highs.
 *
 * Stage 1 contract: every neutral call is a direct forward to the Highs
 * method the call sites use today, with no extra arithmetic, so migrating a
 * site through this class is bitwise neutral.  The per-method forwarding
 * table is in highs/bilevel/docs/lp_solver_interface.md (stage 1 brief).
 *
 * HiGHS-only tuning lives on this class, reached through
 * LpSolverInterface::highsBackendOrNull() at set-up time.  None of it is
 * visible through the neutral interface.
 */
#ifndef LP_IFACE_HIGHS_LP_BACKEND_H_
#define LP_IFACE_HIGHS_LP_BACKEND_H_

#include <memory>
#include <string>

#include "Highs.h"
#include "lp_iface/LpSolverInterface.h"
#include "util/HVector.h"

// Which Highs entry point solve() calls.
//  kRun         Highs::run(), what the auxiliary LPs use (hgs_optimize,
//               runAuxiliary)
//  kOptimizeLp  Highs::optimizeLp(), the MIP layer's minimal LP solve; with
//               kLpHintNodeResolve, Highs::optimizeLpNodeResolve()
enum class HighsLpEntry { kRun = 0, kOptimizeLp };

struct HighsLpBackendConfig {
  HighsLpEntry entry = HighsLpEntry::kRun;
  // Passed with Highs::passOptions before anything else, if non-null.
  const HighsOptions* options = nullptr;
  // Highs::setProfiling target, if non-null (solveLp dereferences it on
  // some paths; see HighsLambdaCleanup).
  HighsProfiling* profiling = nullptr;
  // output_flag = false at construction (every internal LP today).
  bool silent = true;
  // `solver` value for LpMethod::kBarrier: kIpmString (HiGHS chooses),
  // kIpxString or kHipoString (HighsLpRelaxation picks from mip_ipm_solver).
  std::string barrier_solver = kIpmString;
};

class HighsLpBackend : public LpSolverInterface {
 public:
  explicit HighsLpBackend(
      const HighsLpBackendConfig& config = HighsLpBackendConfig());
  ~HighsLpBackend() override;

  // ---- LpSolverInterface ---------------------------------------------------
  LpBackendKind kind() const override { return LpBackendKind::kHighs; }
  uint32_t capabilities() const override;
  std::unique_ptr<LpSolverInterface> clone() const override;
  HighsStatus configure(const LpSettings& settings) override;

  HighsStatus loadModel(const HighsLp& lp) override;
  HighsStatus loadModel(HighsLp&& lp) override;
  const HighsLp& model() const override;
  HighsStatus changeObjectiveSense(ObjSense sense) override;
  HighsStatus changeObjectiveOffset(double offset) override;
  HighsStatus changeColCosts(HighsInt num, const HighsInt* cols,
                             const double* cost) override;
  HighsStatus changeColCostsRange(HighsInt from, HighsInt to,
                                  const double* cost) override;
  HighsStatus changeColBounds(HighsInt num, const HighsInt* cols,
                              const double* lower,
                              const double* upper) override;
  HighsStatus changeColBoundsRange(HighsInt from, HighsInt to,
                                   const double* lower,
                                   const double* upper) override;
  HighsStatus changeRowBounds(HighsInt num, const HighsInt* rows,
                              const double* lower,
                              const double* upper) override;
  HighsStatus changeRowBoundsRange(HighsInt from, HighsInt to,
                                   const double* lower,
                                   const double* upper) override;
  HighsStatus changeCoefficient(HighsInt row, HighsInt col,
                                double value) override;
  HighsStatus addRows(HighsInt num, const double* lower, const double* upper,
                      HighsInt num_nz, const HighsInt* start,
                      const HighsInt* index, const double* value) override;
  HighsStatus addCols(HighsInt num, const double* cost, const double* lower,
                      const double* upper, HighsInt num_nz,
                      const HighsInt* start, const HighsInt* index,
                      const double* value) override;
  HighsStatus deleteRowsRange(HighsInt from, HighsInt to) override;
  HighsStatus deleteRowsMask(HighsInt* mask) override;
  HighsStatus deleteColsRange(HighsInt from, HighsInt to) override;
  HighsStatus deleteColsMask(HighsInt* mask) override;

  HighsStatus getBasis(LpBasis& basis) const override;
  HighsStatus setBasis(const LpBasis& basis) override;
  bool basisValid() const override;
  HighsStatus clearSolverState() override;

  bool primalValuesValid() const override;
  bool dualValuesValid() const override;
  const std::vector<double>& colValues() const override;
  const std::vector<double>& colDuals() const override;
  const std::vector<double>& rowValues() const override;
  const std::vector<double>& rowDuals() const override;
  double objectiveValue() const override;

  HighsStatus getFarkasRay(bool& has_ray,
                           LpSparseVector& multipliers) override;
  bool hasFactorization() const override;
  const HighsInt* basicHeader() const override;
  HighsStatus basisInverseRow(HighsInt position,
                              LpSparseVector& row) override;
  HighsStatus tableauRow(HighsInt position, LpSparseVector& row,
                         const LpSparseVector* binv_row = nullptr) override;
  HighsStatus tableauColumn(HighsInt col, LpSparseVector& column) override;
  const double* dualEdgeWeights() const override;
  HighsStatus saveIterate() override;
  HighsStatus restoreIterate() override;

  HighsLpBackend* highsBackendOrNull() override { return this; }
  Highs* highsOrNull() override { return &highs_; }
  void notifyExternalChange(uint32_t changes) override;

  // ---- HiGHS-only tuning (configuration hatch) ---------------------------
  void setEntry(HighsLpEntry entry) { config_.entry = entry; }
  HighsLpEntry entry() const { return config_.entry; }
  // Highs::passOptions; for owners that derive the LP's options from a MIP's
  // (HighsLpRelaxation::applyRelaxationSolverOptions stays with its owner).
  HighsStatus passHighsOptions(const HighsOptions& options);
  void setProfiling(HighsProfiling* profiling);
  // The backend owns the Highs callback slot: it installs one
  // kCallbackSimplexInterrupt callback that evaluates the request's work
  // stop and interrupt flag, then calls `chain` (if set) with the original
  // arguments.  Root-LP racing (out of scope, stays HiGHS-specific) chains
  // its wall-deadline callback here instead of calling Highs::setCallback.
  void setCallbackChain(HighsCallbackFunctionType chain, void* chain_data);
  // Frozen-randvec guard (docs/node_lp_fast_lanes.md).
  void disableFrozenRandvec() { highs_.disableFrozenRandvec(); }
  bool frozenRandvecLatchedOff() const {
    return highs_.frozenRandvecLatchedOff();
  }
  // Basis conversions, exposed for the stage-1 unit tests and for callers
  // that still hold HighsBasis values during migration.
  static void toHighsBasis(const LpBasis& from, HighsBasis& to);
  static void fromHighsBasis(const HighsBasis& from, LpBasis& to);

 protected:
  HighsStatus solveNative(const LpSolveRequest& request,
                          double native_work_stop,
                          LpSolveResult& result) override;
  double nativeEffort() const override {
    return highs_.cumulativeSyntheticTick();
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
    HighsInt threads;
    std::string parallel;
    bool time_limit_set, objective_bound_set, simplex_iteration_limit_set,
        ipm_iteration_limit_set, simplex_strategy_set, solver_set,
        presolve_set, run_crossover_set, threads_set;
  };
  HighsStatus applyRequest(const LpSolveRequest& request, SavedOptions& saved);
  void restoreRequest(const SavedOptions& saved);
  void armCallback(const LpSolveRequest& request, double native_work_stop);
  void disarmCallback();
  void fillResult(HighsStatus call_status, LpSolveResult& result) const;

  Highs highs_;
  HighsLpBackendConfig config_;
  LpSettings settings_;

  // Callback state (read by the installed callback during a solve).
  HighsCallbackFunctionType chain_;
  void* chain_data_ = nullptr;
  bool callback_installed_ = false;
  bool callback_started_ = false;
  double work_stop_ = kHighsInf;
  const std::atomic<bool>* interrupt_ = nullptr;
  bool work_stop_fired_ = false;
  bool interrupt_fired_ = false;

  // Scratch for sparse tableau/ray queries (HiGHS fills HVector).
  HVector scratch_;
};

#endif  // LP_IFACE_HIGHS_LP_BACKEND_H_
