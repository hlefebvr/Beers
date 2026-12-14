// Presolve with complementarity pairs: the scratch bound tightening of the
// pair certificates on a KKT model, the registration of row pairs, the
// remap of the pairs when columns and rows are deleted, and a
// complementarity doubleton that must keep the integrality of its leader
// column.
// Available under the MIT License; see LICENSE.
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "Highs.h"
#include "catch.hpp"

const bool dev_run = false;

TEST_CASE("compl-scratch-fbbt", "[highs_test_presolve]") {
  // Component C2 of the lower-level presolve spec: the certificates of
  // complementarityBoundTighten are strengthened from one-level residuals
  // over committed hard bounds to a bounded scratch fixpoint FBBT
  // (BEERS_COMPL_FBBT_ROUNDS, default 2).  The instance is the KKT
  // reformulation of BOBILib general20-20-20-20-20-2, the motivating class:
  // cols 0-39 are the leader x, 40-79 the follower y, 80-119 the follower
  // row duals lambda_20..59, 120-159 the y lower-bound duals; rows 20-59
  // are the follower rows (paired with their duals), 60-99 stationarity.
  // The 20 'inter' follower rows imply finite y upper bounds, but the y
  // columns are pair members, so those facts are never recorded as implied
  // bounds and one-level certificates (the K=0 behaviour) see none of them:
  // no pair resolves in presolve.  The scratch pass propagates through the
  // members, and (BEERS_COMPL_FBBT_LOG=1 shows the firings with original
  // indices):
  //   - y22 >= 84 > 0        -> lambda_lb_y22 (col 142) := 0  (col rule)
  //   - max act(lower_20) 96 < rhs 148 -> lambda_20 (col 80) := 0
  //                                                      (non-binding rule)
  //   - the stationarity doubleton then pins lambda_22 = 1e5 > 0 -> row
  //     lower_22 (row 22) is pinned active            (pin-row-active rule)
  // plus one further cascade fixing (y20), resolving 2 column pairs and 2
  // row pairs.
  std::string model_file = std::string(BEERS_INSTANCE_ROOT) +
                           "/general20-20-20-20-20-2.kkt.mps";
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  REQUIRE(highs.readModel(model_file) == HighsStatus::kOk);
  // Register the complementarity pairs of the KKT reformulation: column
  // pairs (y_j, lambda_lb_y_j) and row pairs (follower row i, lambda_i).
  for (HighsInt i = 0; i < 40; i++) {
    REQUIRE(highs.addComplementarityPair(40 + i, 120 + i) == HighsStatus::kOk);
    REQUIRE(highs.addComplementarityRowPair(20 + i, 80 + i) ==
            HighsStatus::kOk);
  }

  REQUIRE(highs.presolve() == HighsStatus::kOk);
  const HighsLp& presolved = highs.getPresolvedLp();
  // The env knob is read once per process; only assert the strengthened
  // outcome when the default (or an explicit positive round count) applies.
  const char* rounds_env = std::getenv("BEERS_COMPL_FBBT_ROUNDS");
  const bool scratch_on = rounds_env == nullptr || std::atoi(rounds_env) > 0;
  if (scratch_on) {
    REQUIRE(presolved.bilevel_.pairs.size() <= 38);
    REQUIRE(presolved.bilevel_.row_pairs.size() <= 38);
  } else {
    // K=0 gives the one-level certificates exactly: nothing resolves.
    REQUIRE(presolved.bilevel_.pairs.size() == 40);
    REQUIRE(presolved.bilevel_.row_pairs.size() == 40);
  }
  highs.resetGlobalScheduler(true);
}

TEST_CASE("compl-row-pair-registration", "[highs_test_presolve]") {
  // Row pairs carry explicit {at_upper, bound_val} metadata, mirroring the
  // column pairs: the residual side is stated once at registration instead
  // of being re-derived from the row's bound structure by every consumer.
  // This pins the registration contract -- including the ranged-row case,
  // which the metadata makes representable (one pair per side).
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  // Four rows over two columns: <= 5, >= 1, ranged [1, 5], and == 3.
  REQUIRE(highs.addCol(0.0, 0.0, 10.0, 0, nullptr, nullptr) ==
          HighsStatus::kOk);
  REQUIRE(highs.addCol(0.0, 0.0, 10.0, 0, nullptr, nullptr) ==
          HighsStatus::kOk);
  const HighsInt index[2] = {0, 1};
  const double value[2] = {1.0, 1.0};
  REQUIRE(highs.addRow(-kHighsInf, 5.0, 2, index, value) == HighsStatus::kOk);
  REQUIRE(highs.addRow(1.0, kHighsInf, 2, index, value) == HighsStatus::kOk);
  REQUIRE(highs.addRow(1.0, 5.0, 2, index, value) == HighsStatus::kOk);
  REQUIRE(highs.addRow(3.0, 3.0, 2, index, value) == HighsStatus::kOk);

  // One-sided rows infer their side: <= -> upper bound, >= -> lower bound.
  REQUIRE(highs.addComplementarityRowPair(0, 0) == HighsStatus::kOk);
  REQUIRE(highs.addComplementarityRowPair(1, 1) == HighsStatus::kOk);
  // A ranged row must name its side; inference is an error.
  REQUIRE(highs.addComplementarityRowPair(2, 0) == HighsStatus::kError);
  // ... and then carries one pair per side, like a bounded column's
  // lb-pair + ub-pair.
  REQUIRE(highs.addComplementarityRowPair(2, 0, 1) == HighsStatus::kOk);
  REQUIRE(highs.addComplementarityRowPair(2, 1, 0) == HighsStatus::kOk);
  // Equality rows are trivially resolved (residual identically zero) and
  // an explicit side on an infinite bound has an infinite residual.
  REQUIRE(highs.addComplementarityRowPair(3, 0) == HighsStatus::kError);
  REQUIRE(highs.addComplementarityRowPair(0, 0, 0) == HighsStatus::kError);
  REQUIRE(highs.addComplementarityRowPair(1, 1, 1) == HighsStatus::kError);

  const auto& rp = highs.getLp().bilevel_.row_pairs;
  REQUIRE(rp.size() == 4);
  REQUIRE(rp[0].first == 0);
  REQUIRE(rp[0].at_upper);
  REQUIRE(rp[0].bound_val == 5.0);
  REQUIRE(rp[1].first == 1);
  REQUIRE(!rp[1].at_upper);
  REQUIRE(rp[1].bound_val == 1.0);
  REQUIRE(rp[2].first == 2);
  REQUIRE(rp[2].at_upper);
  REQUIRE(rp[2].bound_val == 5.0);
  REQUIRE(rp[3].first == 2);
  REQUIRE(!rp[3].at_upper);
  REQUIRE(rp[3].bound_val == 1.0);
  highs.resetGlobalScheduler(true);
}

TEST_CASE("compl-pair-delete-remap", "[highs_test_presolve]") {
  // deleteCols/deleteRows compact the LP's index spaces, and every index in
  // bilevel_ addresses THAT space.  Without a remap the registered pairs
  // silently come to address unrelated columns/rows -- an in-range, plausible
  // index, so nothing crashes and the model quietly changes meaning.
  //
  // Read the assertions as an instrument: with the remap missing, every
  // `pairs[k].first/second` and `row_pairs[k].first` below keeps its
  // PRE-deletion value, so each shifted expectation fails.
  Highs highs;
  highs.setOptionValue("output_flag", dev_run);
  for (HighsInt col = 0; col < 6; col++)
    REQUIRE(highs.addCol(0.0, 0.0, 10.0, 0, nullptr, nullptr) ==
            HighsStatus::kOk);
  const HighsInt index[2] = {0, 1};
  const double value[2] = {1.0, 1.0};
  for (HighsInt row = 0; row < 3; row++)
    REQUIRE(highs.addRow(-kHighsInf, 5.0, 2, index, value) == HighsStatus::kOk);

  REQUIRE(highs.addComplementarityPair(1, 4) == HighsStatus::kOk);
  REQUIRE(highs.addComplementarityPair(2, 5) == HighsStatus::kOk);
  REQUIRE(highs.addComplementarityRowPair(1, 4) == HighsStatus::kOk);

  // (a) interval deletion of a non-member column shifts every index above it
  REQUIRE(highs.deleteCols(0, 0) == HighsStatus::kOk);
  {
    const auto& p = highs.getLp().bilevel_.pairs;
    const auto& r = highs.getLp().bilevel_.row_pairs;
    REQUIRE(p.size() == 2);
    REQUIRE(p[0].first == 0);
    REQUIRE(p[0].second == 3);
    REQUIRE(p[1].first == 1);
    REQUIRE(p[1].second == 4);
    // The bound metadata must ride along with the index
    REQUIRE(!p[0].at_upper);
    REQUIRE(p[0].bound_val == 0.0);
    REQUIRE(r.size() == 1);
    REQUIRE(r[0].first == 1);   // row space untouched by a column deletion
    REQUIRE(r[0].second == 3);
    REQUIRE(r[0].at_upper);
    REQUIRE(r[0].bound_val == 5.0);
  }

  // (b) row deletion moves row_pairs only
  REQUIRE(highs.deleteRows(0, 0) == HighsStatus::kOk);
  {
    const auto& p = highs.getLp().bilevel_.pairs;
    const auto& r = highs.getLp().bilevel_.row_pairs;
    REQUIRE(p.size() == 2);
    REQUIRE(p[0].second == 3);
    REQUIRE(r.size() == 1);
    REQUIRE(r[0].first == 0);
    REQUIRE(r[0].second == 3);
  }

  // (c) set-form deletion of a column that IS a pair member: that pair can no
  // longer be expressed, so it is dropped (and reported); the other survives,
  // remapped.  Columns are now {0=s0, 1=s1, 2=?, 3=lam0, 4=lam1}; delete 3.
  const HighsInt del_set[1] = {3};
  REQUIRE(highs.deleteCols(1, del_set) == HighsStatus::kOk);
  {
    const auto& p = highs.getLp().bilevel_.pairs;
    const auto& r = highs.getLp().bilevel_.row_pairs;
    REQUIRE(p.size() == 1);
    REQUIRE(p[0].first == 1);
    REQUIRE(p[0].second == 3);
    REQUIRE(r.empty());  // its dual column was 3
  }

  // (d) mask-form deletion, on the surviving pair's primal side
  std::vector<HighsInt> mask(highs.getLp().num_col_, 0);
  mask[0] = 1;
  REQUIRE(highs.deleteCols(mask.data()) == HighsStatus::kOk);
  {
    const auto& p = highs.getLp().bilevel_.pairs;
    REQUIRE(p.size() == 1);
    REQUIRE(p[0].first == 0);
    REQUIRE(p[0].second == 2);
  }
  highs.resetGlobalScheduler(true);
}

TEST_CASE("complementarity-doubleton-retains-integer",
          "[highs_test_presolve_rules]") {
  // Three binary leader choices, with continuous complements y = 1 - x.
  // The best feasible choice is x = {1, 0, 1}: weight 6, objective 2.9.
  // Protecting y from substitution must not instead eliminate its integer x.
  // A presolve that loses the three integer restrictions solves the LP at
  // 2.625, repairs to 3.5 and declares that optimal.
  HighsLp lp;
  lp.num_col_ = 9;
  lp.num_row_ = 4;
  lp.col_cost_ = {0, 0, 0, 2, 2.9, 3.5, 0, 0, 0};
  lp.col_lower_.assign(9, 0);
  lp.col_upper_.assign(9, 1);
  lp.integrality_.assign(9, HighsVarType::kContinuous);
  for (HighsInt j = 0; j < 3; ++j) lp.integrality_[j] = HighsVarType::kInteger;
  lp.row_lower_ = {1, 1, 1, -kHighsInf};
  lp.row_upper_ = {1, 1, 1, 6};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4, 6, 9};
  lp.a_matrix_.index_ = {0, 3, 1, 4, 2, 5, 0, 1, 2};
  lp.a_matrix_.value_ = {1, 1, 1, 1, 1, 1, 2, 3, 4};

  {
    for (const std::string& presolve : {"off", "on"}) {
      INFO("presolve=" << presolve);
      Highs h;
      REQUIRE(h.setOptionValue("output_flag", false) == HighsStatus::kOk);
      REQUIRE(h.setOptionValue("presolve", presolve) == HighsStatus::kOk);
      REQUIRE(h.passModel(lp) == HighsStatus::kOk);
      for (HighsInt j = 0; j < 3; ++j)
        REQUIRE(h.addComplementarityPair(j + 3, j + 6) == HighsStatus::kOk);
      REQUIRE(h.run() == HighsStatus::kOk);
      REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
      REQUIRE(h.getObjectiveValue() == Approx(2.9));
      REQUIRE(h.getInfo().mip_dual_bound == Approx(2.9));
      const auto& value = h.getSolution().col_value;
      REQUIRE(2 * value[0] + 3 * value[1] + 4 * value[2] <= 6 + 1e-7);
      for (HighsInt j = 0; j < 3; ++j) {
        REQUIRE(std::abs(value[j] - std::round(value[j])) <= 1e-7);
        REQUIRE(value[j] + value[j + 3] == Approx(1));
        REQUIRE(std::abs(value[j + 3] * value[j + 6]) <= 1e-7);
        REQUIRE(h.getLp().integrality_[j] == HighsVarType::kInteger);
      }
      h.resetGlobalScheduler(true);
    }
  }
}
