/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsRanging.h
 * @brief
 */
#ifndef LP_DATA_HIGHS_RANGING_H_
#define LP_DATA_HIGHS_RANGING_H_

#include <cstdint>
#include <functional>
#include <vector>

#include "lp_data/HighsLpSolverObject.h"

struct HighsRangingRecord {
  std::vector<double> value_;
  std::vector<double> objective_;
  std::vector<HighsInt> in_var_;
  std::vector<HighsInt> ou_var_;
};

struct HighsRanging {
  bool valid = false;
  HighsRangingRecord col_cost_up;
  HighsRangingRecord col_cost_dn;
  HighsRangingRecord col_bound_up;
  HighsRangingRecord col_bound_dn;
  HighsRangingRecord row_bound_up;
  HighsRangingRecord row_bound_dn;
  void invalidate();
  void clear();
};

// The built-in simplex's ranging (HighsSimplex::ranging), from the
// state ekk_instance kept of its last solve of solver_object.lp_
HighsStatus getRangingData(HighsRanging& ranging,
                           HighsLpSolverObject& solver_object,
                           HEkk& ekk_instance);

// An optimal basis of an LP as the ranging computation reads it, in the
// variable convention of the built-in simplex and in the LP's own units.
// Variables 0..num_col-1 are the columns and num_col + i is the logical of
// row i: its column in the basis matrix is +e_i, its value is minus the
// row activity, its bounds are [-row_upper, -row_lower] and its cost is 0.
// Costs and duals are those of the minimisation (the LP's multiplied by
// its sense), nonbasic values sit exactly at the bound nonbasic_move
// points away from (+1: at the lower bound, -1: at the upper bound, 0:
// fixed or free), duals of basic variables are 0.
struct BeersRangingBasis {
  // num_col + num_row entries
  const std::vector<double>* value = nullptr;
  const std::vector<double>* dual = nullptr;
  const std::vector<double>* cost = nullptr;
  const std::vector<double>* lower = nullptr;
  const std::vector<double>* upper = nullptr;
  const std::vector<int8_t>* nonbasic_flag = nullptr;
  const std::vector<int8_t>* nonbasic_move = nullptr;
  // num_row entries, by basis position
  const std::vector<double>* base_value = nullptr;
  const std::vector<double>* base_lower = nullptr;
  const std::vector<double>* base_upper = nullptr;
  const std::vector<HighsInt>* basic_index = nullptr;
  // column := B^-1 column, the result by basis position
  std::function<void(HVector&)> ftran;
};

// Cost and bound ranging of the LP at basis (objective: the LP's optimal
// objective value); sets ranging.valid
void computeRangingData(HighsRanging& ranging, const HighsLp& lp,
                        double objective, const BeersRangingBasis& basis);
void writeRangingFile(FILE* file, const HighsLp& lp,
                      const double objective_function_value,
                      const HighsBasis& basis, const HighsSolution& solution,
                      const HighsRanging& ranging, const HighsInt style);
#endif
