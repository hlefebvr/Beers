// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/PinEnv.h"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

namespace pinlp {
namespace {

// Every HBS_PIN_* variable an engine file reads (solver_options.md has a
// row for each).
const char* const kNames[] = {
    "HBS_PIN_CUTOFF_BACKOFF",
    "HBS_PIN_CUTOFF_MARGIN",
    "HBS_PIN_CUTOFF_SCREEN_EVERY",
    "HBS_PIN_DENSE_RATIO",
    "HBS_PIN_DRIFT_LOG",
    "HBS_PIN_ELIG_DIFF",
    "HBS_PIN_ETA_SHARE",
    "HBS_PIN_FRESH_OBJ_ERROR",
    "HBS_PIN_FT_LARGE",
    "HBS_PIN_FT_MULT",
    "HBS_PIN_ITLOG",
    "HBS_PIN_ITLOG_VARS",
    "HBS_PIN_MAX_UPDATES",
    "HBS_PIN_NOISE_REFINES",
    "HBS_PIN_PERTURB",
    "HBS_PIN_PERTURB_FREE_MIN",
    "HBS_PIN_PERTURB_FREE_SHARE",
    "HBS_PIN_PERTURB_LOG",
    "HBS_PIN_PERTURB_MAX_ROWS",
    "HBS_PIN_PHASE1_FREE_BOUND",
    "HBS_PIN_PHASE1_FREE_BOX",
    "HBS_PIN_PHASE1_LARGE_ROWS",
    "HBS_PIN_POLISH",
    "HBS_PIN_PRIMAL_PERTURB",
    "HBS_PIN_RAY_EXEMPT",
    "HBS_PIN_REFACTOR_EXTEND_MAX",
    "HBS_PIN_REFACTOR_EXTEND_MIN",
    "HBS_PIN_ROWWISE_DUALS",
    "HBS_PIN_SCALE_DENSE",
    "HBS_PIN_SCALE_DENSE_MAXSHARE",
    "HBS_PIN_SCALE_DENSE_MIN",
    "HBS_PIN_SCALE_DENSE_MINNZ",
    "HBS_PIN_SCALE_DENSE_ROWMAX",
    "HBS_PIN_SHIFT_MARGIN_SCALE",
    "HBS_PIN_SOLVE_LOG",
    "HBS_PIN_TIE_AFTER",
    "HBS_PIN_TIE_BREAK",
    "HBS_PIN_TIE_BREAK_LARGE",
    "HBS_PIN_TIE_PERTURBED_MININF",
    "HBS_PIN_TIE_PINNED",
    "HBS_PIN_TIE_PINNED_MAX_FREE",
    "HBS_PIN_TIE_PINNED_ROWS",
    "HBS_PIN_TIE_SCALE",
    "HBS_PIN_TIE_SCALE_LARGE",
    "HBS_PIN_TIMERS",
    "HBS_PIN_UNBOXED_TOL",
    "HBS_PIN_UNBOXED_TOL_LARGE",
};

struct Snapshot {
  std::vector<std::pair<const char*, std::string>> set;  // name, value
  Snapshot() {
    for (const char* name : kNames)
      if (const char* v = std::getenv(name)) set.emplace_back(name, v);
  }
};

const Snapshot& snapshot() {
  static const Snapshot s;
  return s;
}

}  // namespace

const char* pinEnv(const char* name) {
  assert(std::find_if(std::begin(kNames), std::end(kNames), [&](const char* k) { return std::strcmp(k, name) == 0; }) !=
         std::end(kNames));
  for (const auto& kv : snapshot().set)
    if (std::strcmp(kv.first, name) == 0) return kv.second.c_str();
  return nullptr;
}

bool pinEnvOn(const char* name, bool dflt) {
  const char* v = pinEnv(name);
  if (!v) return dflt;
  std::string s(v);
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return char(std::tolower(c)); });
  return !(s == "0" || s == "off" || s == "false" || s == "no");
}

}  // namespace pinlp
