// A follower equality can have a free dual which is not in any pair.
// It must never be handed to a relaxation that accepts only primal cuts.
#include "TestUtil.hpp"
#include "beers/mip/LambdaCleanup.h"
#include "beers/node/cut_handover.h"
#include "lp_data/HighsLp.h"

using namespace beers::mip;

int main() {
  HighsLp model;
  model.num_col_ = 4;
  model.num_row_ = 2;
  model.col_cost_ = {0, 0, 0, 0};
  model.col_lower_ = {0, 0, -kHighsInf, -kHighsInf};
  model.col_upper_ = {1, kHighsInf, kHighsInf, kHighsInf};
  model.row_lower_ = {0, 0};
  model.row_upper_ = {0, 0};
  // Stationarity rows: paired lambda + free lambda_1 = 0; independently,
  // free lambda_2 = 0. A cut may mention either free multiplier.
  model.a_matrix_.start_ = {0, 0, 1, 2, 3};
  model.a_matrix_.index_ = {0, 0, 1};
  model.a_matrix_.value_ = {1, 1, 1};
  model.bilevel_.pairs.emplace_back(0, 1);
  // Column 2 stands for an unpaired equality-row multiplier. Column 3 is
  // another such multiplier disconnected from the pair's cleanup closure.
  LambdaCleanup cleanup;
  auto mask = beers::nodeCutDualMask(model, cleanup);
  beers_test::check(mask.size() == 4 && mask[1] && mask[2] && mask[3],
                    "disabled cleanup must not expose unpaired duals");
  cleanup.built = true;
  cleanup.float_cols = {1, 2};
  mask = beers::nodeCutDualMask(model, cleanup);
  beers_test::check(mask.size() == 4 && mask[1] && mask[2] && mask[3],
                    "cleanup closure is not a complete dual classification");
  return beers_test::failures ? 1 : 0;
}
