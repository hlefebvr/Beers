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
  void onChangeCosts(const HighsLp& lp,
                     const HighsIndexCollection& changed) override;
  void onChangeColBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed) override;
  void onChangeRowBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed) override;
  void onChangeCoefficient(const HighsLp& lp, HighsInt row, HighsInt col,
                           double value) override;
  void onScaleCol(const HighsLp& lp, HighsInt col,
                  double scale_value) override;
  void onScaleRow(const HighsLp& lp, HighsInt row,
                  double scale_value) override;
  void onNewBasis() override;

 private:
  // Keeps the simplex basis's nonbasic moves in step with the object's
  // basis statuses after a bound change
  void setNonbasicMoves(const HighsLp& lp, const HighsBasis& basis,
                        const HighsIndexCollection& changed, bool columns);

  HEkk& ekk_instance_;
};

#endif  // LP_DATA_HIGHS_SIMPLEX_H_
