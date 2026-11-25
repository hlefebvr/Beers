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

 private:
  HEkk& ekk_instance_;
};

#endif  // LP_DATA_HIGHS_SIMPLEX_H_
