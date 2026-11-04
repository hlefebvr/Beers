// A warning from Highs::addRow can mean "row appended with coefficients
// discarded", not "no row appended". SD delivery must discard its whole
// temporary model if that happens, including earlier accepted rows.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>

#include "Highs.h"
#include "lp_data/HighsCallback.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsSdRootAggregate.h"

namespace {
int failures = 0;
void check(bool condition, const char* message) {
  if (!condition) {
    std::fprintf(stderr, "FAIL: %s\n", message);
    ++failures;
  } else {
    std::printf("ok: %s\n", message);
  }
}
struct EnvGuard {
  std::string name, old;
  bool present;
  EnvGuard(const char* key, const char* value) : name(key) {
    const char* previous = std::getenv(key);
    present = previous != nullptr;
    if (present) old = previous;
    setenv(key, value, 1);
  }
  ~EnvGuard() {
    if (present) setenv(name.c_str(), old.c_str(), 1);
    else unsetenv(name.c_str());
  }
};

HighsLp fixture() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {0, 0};
  lp.integrality_.assign(2, HighsVarType::kContinuous);
  lp.col_lower_ = {0, 0};
  // u has no finite upper bound: dropping 5e-10*u from a >= row
  // cannot be repaired by a finite maximum-box-contribution shift.
  lp.col_upper_ = {kHighsInf, 1};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 2;
  lp.a_matrix_.num_row_ = 0;
  lp.a_matrix_.start_ = {0, 0, 0};
  auto& sd = lp.bilevel_.sd_template;
  sd.aggregate_root = true;
  sd.base_index = {0};
  sd.base_value = {5e-10};
  sd.base_const = -1;
  HighsLp::HighsSdLink link;
  link.u_col = 0;
  link.u_lb = 0;
  link.u_ub = kHighsInf;
  link.expr_index = {1};
  link.expr_value = {1};
  link.expr_lb = 0;
  link.expr_ub = 1;
  link.has_compl_form = true;
  link.compl_b = 0;
  link.expr2_index = {1};
  link.expr2_value = {1};
  link.expr2_lb = 0;
  link.expr2_ub = 1;
  sd.links.push_back(link);
  // The (u,v)=(2e9,0) reference point satisfies the SD inequality
  // 5e-10*u - 1 + u*v >= 0, and both supplied expressions have uv=0.
  // OE1 yields (1+5e-10)*u >= 1 (accepted). C1 yields 5e-10*u >= 1
  // (kWarning: tiny term dropped, an infeasible empty row is appended).
  return lp;
}
}  // namespace

int main() {
  EnvGuard scale_off("HBS_SD_ROOT_AGG_EXACT_SCALE", "0");
  EnvGuard ef("HBS_SD_AGGREGATE_EF", "0");
  EnvGuard enabled("HBS_SD_AGGREGATE_ROWS", "1");
  EnvGuard mix("HBS_SD_GATE_MIX", "1");
  EnvGuard families("HBS_SD_ROOT_AGG_ONLY_FAM", "0");
  const HighsLp base = fixture();
  const HighsInt column = 0;
  const double ordinary = 1 + 5e-10, tiny = 5e-10;
  Highs direct;
  direct.setOptionValue("output_flag", false);
  check(direct.passModel(base) == HighsStatus::kOk, "warning control model accepted unchanged");
  check(direct.addRow(1, kHighsInf, 1, &column, &ordinary) == HighsStatus::kOk &&
            direct.getNumRow() == 1,
        "an earlier ordinary append succeeds before the warning");
  check(direct.addRow(1, kHighsInf, 1, &column, &tiny) == HighsStatus::kWarning &&
            direct.getNumRow() == 2 && direct.getNumNz() == 1,
        "instrument live: kWarning actually appends a truncated empty row");
  check(tiny * 2e9 >= 1 && direct.getLp().row_lower_[1] == 1,
        "truncation cuts off the original row's feasible point");

  HighsOptions options;
  options.output_flag = false;
  options.log_to_console = false;
  options.setLogOptions();
  HighsCallback callback(nullptr);
  HighsSolution solution;
  HighsMipSolver solver(callback, options, base, solution);
  solver.mipdata_ = std::make_unique<HighsMipSolverData>(solver);
  auto& data = *solver.mipdata_;
  data.presolvedModel = base;
  data.feastol = 1e-6;
  data.postSolveStack.initializeIndexMaps(0, 2);
  solver.model_ = &data.presolvedModel;
  const HighsInt registered_before = data.postSolveStack.getNumRowIndex();
  const HighsInt added = addSdRootAggregateModelRows(data);
  check(added == 0, "a warning refuses the entire SD row batch");
  check(data.presolvedModel.num_row_ == 0 && data.presolvedModel.a_matrix_.value_.empty(),
        "earlier accepted and warning-truncated rows both stay outside the solving model");
  check(data.presolvedModel.col_lower_ == base.col_lower_ &&
            data.presolvedModel.col_upper_ == base.col_upper_ &&
            data.presolvedModel.col_cost_ == base.col_cost_,
        "failed delivery preserves the original columns and objective");
  check(data.postSolveStack.getNumRowIndex() == registered_before,
        "failed delivery registers no postsolve rows");
  check(data.ARvalue_.empty() && data.maxAbsRowCoef.empty(),
        "failed delivery does not rebuild propagation for uncommitted rows");
  {
    EnvGuard scale_on("HBS_SD_ROOT_AGG_EXACT_SCALE", "1");
    HighsMipSolver scaled_solver(callback, options, base, solution);
    scaled_solver.mipdata_ = std::make_unique<HighsMipSolverData>(scaled_solver);
    auto& scaled_data = *scaled_solver.mipdata_;
    scaled_data.presolvedModel = base;
    scaled_data.feastol = 1e-6;
    scaled_data.postSolveStack.initializeIndexMaps(0, 2);
    scaled_solver.model_ = &scaled_data.presolvedModel;
    const HighsInt added_scaled = addSdRootAggregateModelRows(scaled_data);
    check(added_scaled > 0 && scaled_data.presolvedModel.num_row_ == added_scaled,
          "enabled exact scaling reaches actual SD append and preserves the whole batch");
    check(scaled_data.postSolveStack.getNumRowIndex() == added_scaled &&
              scaled_data.maxAbsRowCoef.size() == size_t(added_scaled),
          "scaled delivery registers actual rows and rebuilds propagation");
    auto lp = scaled_data.presolvedModel;
    lp.a_matrix_.ensureRowwise();
    bool feasible = true, tiny_survived = false;
    for (HighsInt r = 0; r < lp.num_row_; ++r) {
      double activity = 0;
      for (HighsInt k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r + 1]; ++k) {
        if (lp.a_matrix_.index_[k] == 0) {
          activity += lp.a_matrix_.value_[k] * 2e9;
          tiny_survived |= lp.a_matrix_.value_[k] > 1e-9 && lp.a_matrix_.value_[k] < 1e-7;
        }
      }
      feasible &= activity >= lp.row_lower_[r] - 1e-9;
    }
    check(feasible && tiny_survived,
          "actual scaled SD rows retain the tiny term and the original feasible reference point");
    check(lp.col_lower_ == base.col_lower_ && lp.col_upper_ == base.col_upper_ &&
              lp.col_cost_ == base.col_cost_ && lp.integrality_ == base.integrality_,
          "scaled delivery preserves column boxes, objective and types");
  }
  return failures ? 1 : 0;
}
