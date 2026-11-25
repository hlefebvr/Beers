/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsBuiltinSimplex.h
 * @brief The built-in simplex (HEkk) behind HighsSimplexSolver
 */
#ifndef LP_DATA_HIGHS_BUILTIN_SIMPLEX_H_
#define LP_DATA_HIGHS_BUILTIN_SIMPLEX_H_

#include "lp_data/HighsSimplexSolver.h"

class HEkk;

// Forwards every call to the HEkk instance of the owning Highs object,
// which outlives this wrapper. It keeps no state of its own.
class HighsBuiltinSimplex : public HighsSimplexSolver {
 public:
  explicit HighsBuiltinSimplex(HEkk& ekk_instance)
      : ekk_instance_(ekk_instance) {}

  HighsStatus solve(HighsLpSolverObject& solver_object,
                    HighsSimplexSolveKind kind) override;
  void clear() override;
  void invalidate() override;
  void setLpName(const std::string& name) override;
  bool pivotThresholdAfterSolve(double& threshold) const override;

 private:
  HEkk& ekk_instance_;
};

#endif  // LP_DATA_HIGHS_BUILTIN_SIMPLEX_H_
