// -----------------------------------------------------------------------------
/// @file
/// @brief  Small complementarity models for the end-to-end tests that drive
///         the public Highs API (TestComplementarityBranching,
///         TestNodeRelaxationSeam), with an optimum enumerated by plain LPs
///         over every pair side.  Test-side only.
// -----------------------------------------------------------------------------
#ifndef BEERS_CHECK_COMPL_TEST_MODELS_HPP
#define BEERS_CHECK_COMPL_TEST_MODELS_HPP 1

#include <algorithm>
#include <utility>
#include <vector>

#include "Highs.h"

namespace compl_test_models {

struct PairSpec {
  HighsInt s;
  HighsInt lam;
  bool at_upper;
};
struct RowPairSpec {
  HighsInt row;
  HighsInt lam;
};

struct ComplModel {
  HighsLp lp;
  std::vector<PairSpec> pairs;
  std::vector<RowPairSpec> row_pairs;
};

// Brute-force optimum: every pair side combination as a plain LP.
inline double enumerateOptimum(const ComplModel& m) {
  const size_t k = m.pairs.size() + m.row_pairs.size();
  double best = kHighsInf;
  for (size_t mask = 0; mask < (size_t(1) << k); ++mask) {
    HighsLp lp = m.lp;
    lp.integrality_.clear();
    for (size_t i = 0; i < k; ++i) {
      const bool primal_side = (mask >> i) & 1;
      if (i < m.pairs.size()) {
        const PairSpec& p = m.pairs[i];
        if (primal_side) {
          if (p.at_upper)
            lp.col_lower_[p.s] = lp.col_upper_[p.s];
          else
            lp.col_upper_[p.s] = lp.col_lower_[p.s];
        } else {
          lp.col_upper_[p.lam] = 0.0;
        }
      } else {
        const RowPairSpec& r = m.row_pairs[i - m.pairs.size()];
        if (primal_side)
          lp.row_lower_[r.row] = lp.row_upper_[r.row];  // <= row active
        else
          lp.col_upper_[r.lam] = 0.0;
      }
    }
    Highs h;
    h.setOptionValue("output_flag", false);
    h.passModel(lp);
    h.run();
    if (h.getModelStatus() == HighsModelStatus::kOptimal)
      best = std::min(best, h.getInfo().objective_function_value);
  }
  return best;
}

// x_i and y_i complementary at their lower bound 0, u_i complementary to
// v_i at u_i's UPPER bound, and a row pair (sum_i x_i <= cap, w); a knapsack
// row couples everything so the LP relaxation violates many pairs at once.
inline ComplModel buildModel(HighsInt n) {
  ComplModel m;
  // columns: x (n), y (n), u (n), v (n), w
  const HighsInt ncol = 4 * n + 1;
  HighsLp& lp = m.lp;
  lp.num_col_ = ncol;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_.assign(ncol, 0.0);
  lp.col_lower_.assign(ncol, 0.0);
  lp.col_upper_.assign(ncol, 1.0);
  for (HighsInt i = 0; i < n; ++i) {
    lp.col_cost_[i] = -(1.0 + 0.37 * i);            // x_i
    lp.col_cost_[n + i] = -(1.3 + 0.21 * (n - i));  // y_i
    lp.col_cost_[2 * n + i] = 0.5 + 0.11 * i;       // u_i (wants 0)
    lp.col_cost_[3 * n + i] = -(0.8 + 0.17 * i);    // v_i
    lp.col_upper_[2 * n + i] = 2.0;                 // u_i in [0,2]
  }
  lp.col_cost_[4 * n] = -1.7;  // w
  // rows: 0: sum x_i <= cap (the row pair's row)
  //       1: sum (x_i + y_i + 0.5 v_i) <= 0.6 n (knapsack)
  std::vector<std::vector<std::pair<HighsInt, double>>> rows(2);
  for (HighsInt i = 0; i < n; ++i) {
    rows[0].push_back({i, 1.0});
    rows[1].push_back({i, 1.0});
    rows[1].push_back({n + i, 1.0});
    rows[1].push_back({3 * n + i, 0.5});
  }
  lp.num_row_ = 2;
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {0.4 * n + 0.3, 0.6 * n};
  // column-wise matrix
  std::vector<std::vector<std::pair<HighsInt, double>>> cols(ncol);
  for (HighsInt r = 0; r < 2; ++r)
    for (const auto& e : rows[r]) cols[e.first].push_back({r, e.second});
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_.assign(1, 0);
  for (HighsInt c = 0; c < ncol; ++c) {
    for (const auto& e : cols[c]) {
      lp.a_matrix_.index_.push_back(e.first);
      lp.a_matrix_.value_.push_back(e.second);
    }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  for (HighsInt i = 0; i < n; ++i) {
    m.pairs.push_back({i, n + i, false});
    m.pairs.push_back({2 * n + i, 3 * n + i, true});
  }
  m.row_pairs.push_back({0, 4 * n});
  return m;
}

}  // namespace compl_test_models

#endif
