// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/PinConfig.h"

#include <algorithm>
#include <cstdlib>

#include "lp_iface/pin/PinEnv.h"

namespace pinlp {

const PinConfig& PinConfig::defaults() {
  static const PinConfig config = [] {
    PinConfig c;
    c.entryPerturb = pinEnvOn("HBS_PIN_PERTURB", c.entryPerturb);
    if (const char* e = pinEnv("HBS_PIN_POLISH")) c.polishFraction = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_PERTURB_MAX_ROWS")) c.perturbMaxRows = std::atoi(e);
    if (const char* e = pinEnv("HBS_PIN_PERTURB_FREE_SHARE")) c.perturbFreeShare = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_PERTURB_FREE_MIN")) c.perturbFreeMin = std::atoi(e);
    if (const char* e = pinEnv("HBS_PIN_ELIG_DIFF")) c.eligDiffCost = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_FRESH_OBJ_ERROR")) c.freshObjError = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_ROWWISE_DUALS")) c.rowwiseDualFraction = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_DENSE_RATIO")) c.denseRatio = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_CUTOFF_MARGIN")) c.cutoffScreenMargin = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_CUTOFF_BACKOFF")) c.cutoffBackoffCap = std::max(1, std::atoi(e));
    if (const char* e = pinEnv("HBS_PIN_CUTOFF_SCREEN_EVERY")) c.cutoffScreenEvery = std::max(1, std::atoi(e));
    if (const char* e = pinEnv("HBS_PIN_PHASE1_FREE_BOX")) c.phase1FreeBox = std::atoi(e);
    if (const char* e = pinEnv("HBS_PIN_PHASE1_LARGE_ROWS")) c.phase1LargeRows = std::atoi(e);
    if (const char* e = pinEnv("HBS_PIN_UNBOXED_TOL")) c.unboxedCleanupTol = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_UNBOXED_TOL_LARGE")) c.unboxedCleanupTolLarge = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_SHIFT_MARGIN_SCALE")) c.shiftMarginScale = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_TIE_SCALE")) c.perturbScale = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_TIE_SCALE_LARGE")) c.perturbScaleLarge = std::atof(e);
    if (const char* e = pinEnv("HBS_PIN_TIE_AFTER")) c.perturbAfterDegenerate = std::atoi(e);
    if (const char* e = pinEnv("HBS_PIN_TIE_PERTURBED_MININF")) c.tiePerturbedMinInfeas = std::atoi(e);
    if (const char* e = pinEnv("HBS_PIN_PHASE1_FREE_BOUND")) c.phase1FreeBound = std::atof(e);
    c.tieBreak = pinEnvOn("HBS_PIN_TIE_BREAK", c.tieBreak);
    c.tiePinnedGate = pinEnvOn("HBS_PIN_TIE_PINNED", c.tiePinnedGate);
    if (const char* e = pinEnv("HBS_PIN_TIE_BREAK_LARGE")) c.tieBreakLarge = std::atoi(e);
    if (const char* e = pinEnv("HBS_PIN_TIE_PINNED_ROWS")) c.tiePinnedMinRows = std::atoi(e);
    if (const char* e = pinEnv("HBS_PIN_TIE_PINNED_MAX_FREE")) c.tiePinnedMaxFree = std::atoi(e);
    // Kernel knobs.
    c.driftLog = pinEnvOn("HBS_PIN_DRIFT_LOG", c.driftLog);
    // Primal phase 2 knobs.
    c.primalPerturb = pinEnvOn("HBS_PIN_PRIMAL_PERTURB", c.primalPerturb);
    c.rayExemptOn = pinEnvOn("HBS_PIN_RAY_EXEMPT", c.rayExemptOn);
    if (const char* e = pinEnv("HBS_PIN_NOISE_REFINES")) c.maxNoiseRefines = std::atoi(e);
    // Diagnostics: one line per ordinary dual iteration (densities of
    // rho / alphaRow / alphaCol, leaving weight and violation, ratio-test
    // outcome) and one per solve entry; the watched variables' lines.
    if (const char* e = pinEnv("HBS_PIN_ITLOG")) {
      c.itLog = std::fopen(e, "a");
      if (c.itLog) std::setvbuf(c.itLog, nullptr, _IOFBF, 1 << 20);
    }
    if (const char* e = pinEnv("HBS_PIN_ITLOG_VARS")) {
      for (const char* p = e; *p;) {
        c.itLogVars.push_back(std::atoi(p));
        while (*p && *p != ',') ++p;
        if (*p == ',') ++p;
      }
    }
    // One line per solve: cold entry, primal infeasibilities at entry,
    // columns perturbed at entry, iterations, status.
    if (const char* path = pinEnv("HBS_PIN_SOLVE_LOG")) c.solveLog = std::fopen(path, "w");
    c.perturbLog = pinEnv("HBS_PIN_PERTURB_LOG") != nullptr;
    if (const char* e = pinEnv("HBS_PIN_MAX_UPDATES")) c.maxUpdates.put(std::max(1, std::atoi(e)));
    if (const char* e = pinEnv("HBS_PIN_REFACTOR_EXTEND_MAX")) c.extendMaxUpdates.put(std::max(1, std::atoi(e)));
    if (const char* e = pinEnv("HBS_PIN_REFACTOR_EXTEND_MIN")) c.extendMinBuild.put(std::atof(e));
    if (const char* e = pinEnv("HBS_PIN_FT_LARGE")) c.ftLargeMinor.put(std::max(0, std::atoi(e)));
    if (const char* e = pinEnv("HBS_PIN_FT_MULT")) c.ftMultLimit.put(std::atof(e));
    if (const char* e = pinEnv("HBS_PIN_ETA_SHARE")) c.compactShare.put(std::atof(e));
    return c;
  }();
  return config;
}

}  // namespace pinlp
