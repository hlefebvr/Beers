// Exercise the real iteration-limit -> IPX recovery path. No timing threshold:
// the existing root-completion hook expires the MIP budget after simplex,
// and the resident LP status proves that no subsequent solve overwrote it.
#include <cmath>

#include "Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

namespace {
void recovery(bool expire) {
  using beers_test::check;
  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  check(owner.readModel(BEERS_E226_MPS) == HighsStatus::kOk, "read e226");
  HighsOptions options = owner.getOptions();
  options.presolve = "off";
  options.mip_root_presolve_only = true;
  options.time_limit = 30;
  HighsCallback callback(nullptr);
  HighsSolution solution;
  HighsMipSolver mip(callback, options, owner.getLp(), solution);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  mip.mipdata_.reset(new HighsMipSolverData(mip));
  mip.mipdata_->feastol = options.mip_feasibility_tolerance;
  auto& lp = mip.mipdata_->getLp();
  lp.setProfiling(&profiling);
  lp.loadModel();
  lp.setPresolve(false);
  lp.setIterationLimit(1);
  bool hook = false;
  lp.setRootLpDoneHook([&] {
    hook = true;
    check(lp.currentLpStatus() == LpStatus::kIterationLimit,
          "real simplex iteration limit triggers recovery");
    // HighsMipSolver keeps a pointer to `options` (options_mip_), so this
    // expires the budget of the running solve; a refactor that copies the
    // options would turn this case vacuous (the expire check below fails).
    if (expire) options.time_limit = 0;
  });
  const auto status = lp.run();
  check(hook, "root completion hook fired");
  std::printf("recovery expire=%d status=%d resident=%d\n",
              int(expire), int(status), int(lp.currentLpStatus()));
  if (expire) {
    check(status == HighsLpRelaxation::Status::kError,
          "expired recovery cannot publish a bound");
    check(lp.currentLpStatus() == LpStatus::kIterationLimit,
          "expired recovery preserves the limited simplex state");
  } else {
    check(status == HighsLpRelaxation::Status::kOptimal,
          "positive-budget recovery reaches the known LP optimum");
    double objective = owner.getLp().offset_;
    for (HighsInt j = 0; j < owner.getLp().num_col_; ++j)
      objective += owner.getLp().col_cost_[j] * lp.colValues()[j];
    // The independent reference also pinned by check/TestLpSolvers.cpp.
    check(std::fabs(objective - (-11.638929066)) < 1e-6,
          "recovered e226 objective");
  }
  owner.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  recovery(false);
  recovery(true);
  return beers_test::failures ? 1 : 0;
}
