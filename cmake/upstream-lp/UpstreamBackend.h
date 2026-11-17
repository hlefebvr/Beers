/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HBS_UPSTREAM_BACKEND_H_
#define HBS_UPSTREAM_BACKEND_H_

#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "lp_iface/LpSolverInterface.h"
#include "util/HVector.h"

class UpstreamBackend : public LpSolverInterface {
 public:
  explicit UpstreamBackend();
  ~UpstreamBackend() override;

  LpBackendKind kind() const override { return LpBackendKind::kHiGHSUpstream; }
  uint32_t capabilities() const override;
  std::unique_ptr<LpSolverInterface> clone() const override;
  LpReturn configure(const LpSettings& settings) override;
  double dualFeasibilityTolerance() const override {
    return highs_.getOptions().dual_feasibility_tolerance;
  }
  LpSolveDefaults solveDefaults() const override;
  LpMethod resolvedMethod(LpMethod method) const override {
    return effectiveMethod(method);
  }
  int nativeStatusCode(LpStatus status) const override;
  bool nativeSolveRequired() const override { return num_crossed_ != 0; }
  bool addExternalEffort(double native_effort) override {
    external_effort_ += native_effort;
    return true;
  }
  double ownEffort() const override { return native_effort_; }
  bool honoursWorkLimit(LpMethod method,
                        LpToggle crossover = LpToggle::kDefault) const override;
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
  const double* colCostData() const override;
  const double* colLowerData() const override;
  const double* colUpperData() const override;
  const double* rowLowerData() const override;
  const double* rowUpperData() const override;
  bool colwiseMatrixData(const LpIndex*& start, const LpIndex*& index,
                         const double*& value) const override;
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
  LpReturn currentSolveState(LpSolveResult& state) const override;

  bool primalValuesValid() const override;
  bool dualValuesValid() const override;
  const std::vector<double>& colValues() const override;
  const std::vector<double>& colDuals() const override;
  const std::vector<double>& rowValues() const override;
  const std::vector<double>& rowDuals() const override;
  double objectiveValue() const override;
  std::vector<double>& mutableColValues() override;
  std::vector<double>& mutableColDuals() override;

  LpReturn getFarkasRay(bool& has_ray, LpSparseVector& multipliers) override;
  bool hasFactorization() const override;
  const LpIndex* basicHeader() const override;
  LpReturn basisInverseRow(LpIndex position, LpSparseVector& row) override;
  LpReturn basisInverseRowDense(LpIndex position, double* row) override;
  LpReturn tableauRow(LpIndex position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr) override;
  LpReturn tableauRowDense(LpIndex position, double* row,
                           const double* binv_row = nullptr) override;
  LpReturn tableauColumn(LpIndex col, LpSparseVector& column) override;
  LpReturn setPrimalStart(LpIndex num, const double* col_values) override;
  const double* dualEdgeWeights() const override;
  LpReturn saveIterate() override;
  LpReturn restoreIterate() override;
  void notifyExternalChange(uint32_t changes) override;

  static LpReturn fromHighsLp(const HighsLp& from, LpModel& to);
  static void toHighsLp(const LpModel& from, HighsLp& to);
  static void toHighsLp(LpModel&& from, HighsLp& to);
  static void toHighsBasis(const LpBasis& from, HighsBasis& to);
  static void fromHighsBasis(const HighsBasis& from, LpBasis& to);
  static LpStatus statusFromHighs(HighsModelStatus status);
  static LpReturn returnFromHighs(HighsStatus status);

 protected:
  // Upstream has no calibrated deterministic work; finite work requests use the
  // public-API proxy.
  LpReturn solveNative(const LpSolveRequest& request, double native_work_stop,
                       LpSolveResult& result) override;
  double nativeEffort() const override {
    return native_effort_ + external_effort_;
  }
  // One public-API proxy quantum is 100000 policy work units, not HEkk ticks.
  double nativeEffortPerUnit() const override { return 1.0; }

 private:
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
         simplex_strategy_set = false, solver_set = false, presolve_set = false,
         run_crossover_set = false;
  };
  LpReturn applyRequest(const LpSolveRequest& request, SavedOptions& saved);
  void restoreRequest(const SavedOptions& saved);
  void armCallback(const LpSolveRequest& request, double native_work_stop);
  void disarmCallback();
  void observeSimplex(HighsInt iterations);
  void observeIpm(HighsInt iterations);
  LpReturn mutationResult(HighsStatus status);
  LpReturn stopBeforeSolve(LpStatus status, LpSolveResult& result);
  void fillResult(HighsStatus call_status, LpSolveResult& result) const;
  LpMethod effectiveMethod(LpMethod method) const;
  HighsInt crossedAmong(bool cols, LpIndex num, const LpIndex* set) const;
  HighsInt crossedInRange(bool cols, LpIndex from, LpIndex to) const;
  void recountCrossed();

  const HighsInt* highsIndex(const LpIndex* data, LpIndex num,
                             std::vector<HighsInt>& buffer) const;

  Highs highs_;

  LpSettings settings_;
  HighsStatus construction_status_ = HighsStatus::kOk;

  bool callback_installed_ = false;
  bool callback_started_ = false;
  double work_stop_ = kLpInf;
  double native_effort_ = 0;
  // Work booked by an owning composite's specialised solver
  // (addExternalEffort).
  double external_effort_ = 0;
  HighsInt seen_simplex_ = 0;
  HighsInt seen_ipm_ = 0;
  HighsInt proxy_simplex_limit_ = 0;
  HighsInt proxy_ipm_limit_ = 0;
  bool proxy_simplex_cap_ = false;
  bool proxy_ipm_cap_ = false;
  bool stopped_before_solve_ = false;
  LpSolveResult pre_solve_result_;
  const std::atomic<bool>* interrupt_ = nullptr;
  bool work_stop_fired_ = false;
  bool interrupt_fired_ = false;

  HighsInt num_crossed_ = 0;

  HighsBasis basis_scratch_;
  HVector scratch_;
  bool convert_index_;
  std::vector<HighsInt> index_scratch_;
  std::vector<HighsInt> index_scratch2_;
  mutable std::vector<LpIndex> header_scratch_;
  mutable std::vector<LpIndex> matrix_start_scratch_;
  mutable std::vector<LpIndex> matrix_index_scratch_;
  mutable std::vector<double> matrix_value_scratch_;
};

#endif
