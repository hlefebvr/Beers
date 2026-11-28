// The built-in simplex (HEkk) behind BeersSimplexSolver
// Available under the MIT License; see LICENSE.
#ifndef LP_DATA_HIGHS_SIMPLEX_H_
#define LP_DATA_HIGHS_SIMPLEX_H_

#include "lp_data/BeersSimplexSolver.h"

class HEkk;

// Forwards every call to the HEkk instance of the owning Highs object,
// which outlives this wrapper. It keeps no state of its own.
class HighsSimplex : public BeersSimplexSolver {
 public:
  explicit HighsSimplex(HEkk& ekk_instance)
      : ekk_instance_(ekk_instance) {}

  HighsStatus solve(HighsLpSolverObject& solver_object,
                    BeersSimplexSolveKind kind) override;
  bool mayAnswerDirectly() const override { return false; }
  // Exactly the object's run() or optimizeLp(), as request.entry says
  HighsStatus resolve(BeersSimplexResolveState& state,
                      const BeersSimplexRequest& request) override;
  // Never called: the built-in holds no part back (counted, so that a
  // test sees a hook that fires wrongly)
  void exportParts(uint8_t parts, HighsSolution& solution,
                   HighsBasis& basis) override;

  // For inspection: the calls of resolve and exportParts so far, and
  // the last completed request and direct-path decision resolve got
  int64_t resolveCount() const { return resolve_count_; }
  int64_t exportCount() const { return export_count_; }
  const BeersSimplexRequest& lastRequest() const { return last_request_; }
  bool lastDirectPathAdmissible() const {
    return last_direct_path_admissible_;
  }
  void clear() override;
  void invalidate() override;
  void setLpName(const std::string& name) override;
  bool pivotThresholdAfterSolve(double& threshold) const override;

  void onAddCols(const HighsLp& lp, const HighsBasis& basis,
                 const HighsSparseMatrix& new_cols) override;
  void onAddRows(const HighsLp& lp, const HighsBasis& basis,
                 const HighsSparseMatrix& new_rows) override;
  void onDeleteCols(const HighsLp& lp,
                    const HighsIndexCollection& deleted) override;
  void onDeleteRows(const HighsLp& lp,
                    const HighsIndexCollection& deleted) override;
  void onChangeCosts(const HighsLp& lp, const HighsIndexCollection& changed,
                     const HighsInt* order) override;
  void onChangeColBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed,
                         const HighsInt* order) override;
  void onChangeRowBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed,
                         const HighsInt* order) override;
  void onChangeCoefficient(const HighsLp& lp, HighsInt row, HighsInt col,
                           double value) override;
  void onScaleCol(const HighsLp& lp, HighsInt col,
                  double scale_value) override;
  void onScaleRow(const HighsLp& lp, HighsInt row,
                  double scale_value) override;
  void onNewBasis() override;
  void onLpRewritten() override {}

  HighsStatus formBasisAndFactor(HighsLpSolverObject& solver_object,
                                 bool only_from_known_basis) override;
  bool hasInvert() const override;
  const HighsInt* basicIndex() const override;
  bool isNonbasic(HighsInt var) const override;
  void basisSolve(const HighsLp& lp, HVector& vector, bool transpose) override;
  void basisInverseRow(const HighsLp& lp, HighsInt row, double value,
                       HVector& row_ep) override;
  void dualRaySparse(const HighsLp& lp, HVector& row_ep) override;
  double basisCondition(const HighsLp& lp, bool exact,
                        bool report) const override;

  HighsRayRecord& dualRayRecord() override;
  HighsRayRecord& primalRayRecord() override;
  void clearRayRecords() override;

  bool hasIterateToGet() const override;
  void putIterate() override;
  HighsStatus getIterate(HighsLp& lp, HighsBasis& basis) override;
  const double* dualEdgeWeights() const override;
  const std::vector<double>& primalPhase1Dual() const override;
  const HotStart& hotStart() const override;

  HighsStatus ranging(HighsLpSolverObject& solver_object,
                      HighsRanging& ranging) override;

  double cumulativeSyntheticTick() const override;
  double cumulativeBuildSyntheticTick() const override;
  double cumulativeScanWork() const override;
  const HighsSimplexStats& stats() const override;
  void reportStats(FILE* file) const override;

  bool retainedDataOk(const HighsLp& lp) const override;
  bool factorRowCompatible(HighsInt num_row) const override;

 private:
  // Keeps the simplex basis's nonbasic moves in step with the object's
  // basis statuses after a bound change
  void setNonbasicMoves(const HighsLp& lp, const HighsBasis& basis,
                        const HighsIndexCollection& changed, bool columns);

  HEkk& ekk_instance_;
  int64_t resolve_count_ = 0;
  int64_t export_count_ = 0;
  BeersSimplexRequest last_request_;
  bool last_direct_path_admissible_ = false;
};

// The simplex solver of an object whose bilevel_simplex_solver selects
// the engine while no engine factory is registered: every solve, resolve
// and basis install fails with an error and a log line, so that no solve
// silently goes to the built-in simplex. The object replaces it with the
// engine at its next solve once a factory is registered.
class BeersSimplexUnregistered : public HighsSimplex {
 public:
  using HighsSimplex::HighsSimplex;
  HighsStatus solve(HighsLpSolverObject& solver_object,
                    BeersSimplexSolveKind kind) override;
  HighsStatus resolve(BeersSimplexResolveState& state,
                      const BeersSimplexRequest& request) override;
  HighsStatus formBasisAndFactor(HighsLpSolverObject& solver_object,
                                 bool only_from_known_basis) override;
};

#endif  // LP_DATA_HIGHS_SIMPLEX_H_
