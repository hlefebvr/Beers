#ifndef HIGHS_BILEVEL_CORE_PACKING_CUT_POLICY_H_
#define HIGHS_BILEVEL_CORE_PACKING_CUT_POLICY_H_

#include <string>
#include <bilevel/data/instance_data.h>

namespace highs::bilevel::core::packing_cut_policy {

// Root activation and effort only. This object is not a bound or a primal
// certificate; the producer and normal heuristic sink still certify both.
struct PriceRootPolicy {
  bool row = false;
  bool primal = false;
  bool compact = false;
  // Nonzero only for automatic four-resource original-mode preparation.
  int compact_fallback_work_scale = 0;
  double seconds = 10.0;
  int work_scale = 1;
  bool matched = false;
  int resources = 0;
  int budgets = 0;
  bool automatic = false;
  std::string reason;
};

// Uses the strict original-data vector-price detector without solving an LP
// or copying InstanceData. Explicit parent/primal gates retain their old
// meaning even on unsupported raw data, so the producer can report refusal.
// Higher-resource automatic cached-primal use is restricted to LP-LP.
PriceRootPolicy resolve_price(const util::InstanceData& raw, bool lp_lp);

enum class ResourceCoreActivation { kAutomatic, kOff, kManual };

// Unset/auto selects the provisional structural profile. All other values
// retain the shared boolean parser's manual ON/OFF behavior.
ResourceCoreActivation resource_core_activation();

struct ResourceCoreRootPolicy {
  bool enabled = false;
  bool automatic = false;
  bool matched = false;
  int items = 0;
  int resources = 0;
  int budgets = 0;
  int max_cores = 3;
  int max_rows = 10;
  int full_policy_trials = 8;
  int probe_mode = 0;
  // Keep the measured outer allowance; the producer independently caps its
  // one full-resource search at three seconds, leaving publication reserve.
  double seconds = 10.0;
  double leader_ratio_upper = 0.0;
  double max_resource_ratio_upper = 0.0;
  std::string reason;
};

// Explicit OFF returns before any raw matrix parsing or child parsing.
// Explicit ON retains legacy manual child settings and detailed producer
// refusals. Automatic misses are silent and perform no auxiliary solves.
ResourceCoreRootPolicy resolve_resource_core(const util::InstanceData& raw,
                                           bool lp_lp);

enum class ConicAutomaticProfile { kDisabled, kUnitOnly, kSlackRadial };

// Release policy is deliberately held off until the complete eligible-class
// paired evidence is reviewed. No environment knob selects an auto profile.
ConicAutomaticProfile conic_automatic_profile();

// Size/resource policy only: callers must separately establish the strict
// original-data packing structure and the LP-LP/continuous-target contract.
bool conic_automatic_class(int items, int resources, int budgets);

struct ConicRootPolicy {
  bool enabled = false;
  bool automatic = false;
  bool matched = false;
  bool rank_three = false;
  bool slack_assisted = false;
  bool global_menu = false;
  bool radial_companion = false;
  double seconds = 5.0;
  int rounds = 3;
  int max_cuts = 20;
  int items = 0;
  int resources = 0;
  int budgets = 0;
  std::string reason;

  bool has_work() const {
    return enabled && seconds > 0.0 && rounds > 0 && max_cuts > 0;
  }
};

// Explicit parent off returns before parsing children or inspecting raw data.
// Explicit on retains legacy manual producer admission/child defaults. Unset
// uses only the selected structural automatic profile. The explicit profile
// parameter lets pure tests exercise alternatives without a global switch.
ConicRootPolicy resolve_conic(
    const util::InstanceData& raw, bool lp_lp,
    ConicAutomaticProfile profile = conic_automatic_profile());

}  // namespace highs::bilevel::core::packing_cut_policy
#endif
