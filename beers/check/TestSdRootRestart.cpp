#include <algorithm>

#include "Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

namespace {

void checkRestarts(HighsProfiling& profiling, bool appendInitially,
                   HighsInt cutAtRestart) {
  using beers_test::check;

  // The original row x + y >= 2 implies the SD row 2x + y >= 2 and
  // the lower-only cut x + 2y >= 2. Keep presolve reductions off so
  // the test isolates restart bookkeeping and cut-pool reinsertion.
  HighsLp original;
  original.num_col_ = 2;
  original.num_row_ = 1;
  original.col_cost_ = {1, 1};
  original.col_lower_ = {0, 0};
  original.col_upper_ = {10, 10};
  original.row_lower_ = {2};
  original.row_upper_ = {kHighsInf};
  original.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger};
  original.a_matrix_.start_ = {0, 1, 2};
  original.a_matrix_.index_ = {0, 0};
  original.a_matrix_.value_ = {1, 1};
  original.setMatrixDimensions();
  auto& sd = original.bilevel_.sd_template;
  sd.aggregate_root = true;
  sd.base_index = {0, 1};
  sd.base_value = {2, 1};
  sd.base_const = -2;

  HighsOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  options.bilevel_sd_root_block = appendInitially;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  HighsMipSolver solver(callback, options, original, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  HighsMipSolverData& data = *solver.mipdata_;
  data.getLp().setProfiling(&profiling);
  check(data.sd_root_agg_rows_done == appendInitially &&
            solver.numRow() == (appendInitially ? 2 : 1),
        "initial SD delivery follows the option");
  options.bilevel_sd_root_block = true;

  for (HighsInt restart = 1; restart <= 2; ++restart) {
    // Keep a starting basis from before the restart, including the case
    // where the SD row is first appended after this basis was captured.
    data.firstrootbasis.col_status.assign(2, HighsBasisStatus::kLower);
    data.firstrootbasis.row_status.assign(solver.numRow(),
                                          HighsBasisStatus::kBasic);
    data.firstrootbasis.valid = true;
    data.getLp().loadModel();
    const bool addCut = restart == cutAtRestart;
    if (addCut) {
      // Simulate a rolled-in lower-only LP row. Cut-pool storage has to
      // normalize it to -x - 2y <= -2.
      HighsCutSet cuts;
      cuts.cutindices = {0};
      cuts.cutpools = {0};
      cuts.lower_ = {2};
      cuts.upper_ = {kHighsInf};
      cuts.ARstart_ = {0, 2};
      cuts.ARindex_ = {0, 1};
      cuts.ARvalue_ = {1, 2};
      data.getLp().addCuts(cuts);
    }
    data.performRestart();

    check(data.numRestarts == restart &&
              solver.modelstatus_ == HighsModelStatus::kNotset,
          "restart completed");
    check(data.sd_root_agg_rows_done && solver.numRow() == 2 &&
              solver.rowLower(1) == 2 &&
              solver.rowUpper(1) == kHighsInf,
          "the lower-only SD row remains a model row");
    check(data.firstrootbasis.row_status.size() == 2 &&
              data.firstrootbasis.row_status[1] == HighsBasisStatus::kBasic,
          "the restarted basis includes the SD row");
    check(data.postSolveStack.getNumRowIndex() == 2 &&
              data.postSolveStack.getOrigNumRow() == 2 &&
              data.postSolveStack.getOrigRowIndex(1) == 1,
          "the postsolve row map retains the SD row's index");

    const HighsCutPool& pool = data.getCutPool();
    check(pool.getNumCuts() == (addCut ? 1 : 0),
          "the pool contains only temporary rows present at restart");
    if (addCut) {
      const auto& rhs = pool.getRhs();
      const auto normalized = std::find(rhs.begin(), rhs.end(), -2);
      check(normalized != rhs.end(), "the pool has the cut's finite side");
      if (normalized == rhs.end()) continue;
      HighsInt length;
      const HighsInt* indices;
      const double* values;
      pool.getCut(normalized - rhs.begin(), length, indices, values);
      check(length == 2 && indices[0] == 0 && values[0] == -1 &&
                indices[1] == 1 && values[1] == -2,
            "lower-only temporary row is stored with the finite side negated");
    }
  }
}

void checkPairBound(HighsProfiling& profiling) {
  using beers_test::check;

  // Both columns participate in x*y = 0. With y <= 6 and x - y <= 6,
  // the appended row x + y <= 6 is valid on either complementarity side.
  // It tightens x's upper bound from 10 in the LP relaxation.
  HighsLp original;
  original.num_col_ = 2;
  original.num_row_ = 1;
  original.col_cost_ = {-1, 1};
  original.col_lower_ = {0, 0};
  original.col_upper_ = {10, 6};
  original.row_lower_ = {-kHighsInf};
  original.row_upper_ = {6};
  original.integrality_.assign(2, HighsVarType::kContinuous);
  original.a_matrix_.start_ = {0, 1, 2};
  original.a_matrix_.index_ = {0, 0};
  original.a_matrix_.value_ = {1, -1};
  original.setMatrixDimensions();
  original.bilevel_.pairs.emplace_back(0, 1);
  auto& sd = original.bilevel_.sd_template;
  sd.aggregate_root = true;
  sd.base_index = {0, 1};
  sd.base_value = {-1, -1};
  sd.base_const = 6;

  HighsOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  // Isolate the row-derived bound from probing the complementarity sides.
  options.bilevel_presolve_compl_probing = false;
  options.presolve_rule_off = HighsInt{1} << kPresolveRuleProbing;
  HighsCallback callback(nullptr);
  const HighsSolution start;
  HighsMipSolver solver(callback, options, original, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  HighsMipSolverData& data = *solver.mipdata_;
  data.getLp().setProfiling(&profiling);
  check(solver.numRow() == 2 && solver.model_->col_upper_[0] == 10,
        "the SD row is present before the pair-member bound is tightened");

  options.presolve = "on";
  data.getLp().loadModel();
  data.performRestart();
  check(solver.modelstatus_ == HighsModelStatus::kNotset &&
            solver.numCol() == 2 && solver.model_->bilevel_.pairs.size() == 1,
        "the pair remains active after restart presolve");
  check(solver.numCol() == 2 && beers_test::near(solver.model_->col_upper_[0], 6),
        "restart presolve writes the SD-derived upper bound to the pair member");
}

void checkVacuousFallback(HighsProfiling& profiling) {
  using beers_test::check;

  // x + y >= 2 over [0, 10]^2, and a free column u that is the multiplier
  // of the template's one link u * x.  A free u leaves the link without an
  // overestimator, so the SD root block is skipped as vacuous and asks the
  // row source, which answers with the valid row x + 2y >= 2 and a row
  // whose support does not exist (dropped).
  HighsLp original;
  original.num_col_ = 3;
  original.num_row_ = 1;
  original.col_cost_ = {1, 1, 0};
  original.col_lower_ = {0, 0, -kHighsInf};
  original.col_upper_ = {10, 10, kHighsInf};
  original.row_lower_ = {2};
  original.row_upper_ = {kHighsInf};
  original.integrality_ = {HighsVarType::kInteger, HighsVarType::kInteger,
                           HighsVarType::kContinuous};
  original.a_matrix_.start_ = {0, 1, 2, 2};
  original.a_matrix_.index_ = {0, 0};
  original.a_matrix_.value_ = {1, 1};
  original.setMatrixDimensions();
  auto& sd = original.bilevel_.sd_template;
  sd.aggregate_root = true;
  sd.base_index = {0, 1};
  sd.base_value = {2, 1};
  sd.base_const = -2;
  sd.links.emplace_back();
  sd.links.back().u_col = 2;
  sd.links.back().expr_index = {0};
  sd.links.back().expr_value = {1};
  int calls = 0;
  using Row = HighsLp::HighsBilevelAnnotations::HighsOriginalSpaceRow;
  original.bilevel_.sd_vacuous_row_source =
      [&calls](double, std::vector<Row>& rows) {
        ++calls;
        rows.emplace_back();
        rows.back().index = {0, 1};
        rows.back().value = {1, 2};
        rows.back().lower = 2;
        rows.emplace_back();
        rows.back().index = {7};
        rows.back().value = {1};
        rows.back().lower = 1;
      };

  HighsOptions options;
  options.output_flag = false;
  options.threads = 1;
  options.presolve = "off";
  HighsCallback callback(nullptr);
  const HighsSolution start;
  HighsMipSolver solver(callback, options, original, start);
  solver.setProfiling(&profiling);
  solver.timer_.start();
  solver.runMipPresolve(-1);
  HighsMipSolverData& data = *solver.mipdata_;
  data.getLp().setProfiling(&profiling);
  check(calls == 1 && data.sd_vacuous_rows_done &&
            !data.sd_root_agg_rows_done,
        "a vacuous SD root block calls the row source once");
  check(solver.numRow() == 2 && solver.rowLower(1) == 2 &&
            solver.rowUpper(1) == kHighsInf,
        "the mappable fallback row is a model row, the other is dropped");

  for (HighsInt restart = 1; restart <= 2; ++restart) {
    data.firstrootbasis.col_status.assign(3, HighsBasisStatus::kLower);
    data.firstrootbasis.row_status.assign(solver.numRow(),
                                          HighsBasisStatus::kBasic);
    data.firstrootbasis.valid = true;
    data.getLp().loadModel();
    data.performRestart();
    check(data.numRestarts == restart &&
              solver.modelstatus_ == HighsModelStatus::kNotset,
          "restart completed with the fallback row");
    check(calls == 1, "a restart does not call the row source again");
    check(solver.numRow() == 2 && solver.rowLower(1) == 2 &&
              solver.rowUpper(1) == kHighsInf &&
              data.postSolveStack.getOrigRowIndex(1) == 1,
          "the fallback row remains a model row across the restart");
  }
}

}  // namespace

int main() {
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  if (owner.initializeMultiThreading() != HighsStatus::kOk) return 1;
  HighsProfiling profiling;
  owner.initializeSingleThreadedProfiling(&profiling);
  checkRestarts(profiling, true, 1);
  checkRestarts(profiling, false, 2);
  checkRestarts(profiling, false, 1);
  checkPairBound(profiling);
  checkVacuousFallback(profiling);

  return beers_test::failures ? 1 : 0;
}
