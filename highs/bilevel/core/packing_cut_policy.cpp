#include <bilevel/core/packing_cut_policy.h>

#include <bilevel/core/conic_exchange_cuts.h>
#include <bilevel/core/resource_core_price_floor.h>
#include <bilevel/core/vector_price_bound.h>
#include <bilevel/data/env_flag.hpp>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>

namespace highs::bilevel::core::packing_cut_policy {
namespace {
constexpr const char* kParent = "HBS_VECTOR_PRICE_BOUND";
constexpr const char* kPrimal = "HBS_VECTOR_PRICE_PRIMAL";
constexpr const char* kResourceCore = "HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS";

bool at_most_one_third(const vector_price_bound::Row& row, double capacity,
                      double& ratio_upper) {
  const long double infinity = std::numeric_limits<long double>::infinity();
  long double sum_lower = 0.;
  for (const auto& entry : row) {
    // The strict detector already requires positive finite coefficients and
    // round-to-nearest IEEE arithmetic. Keep threshold admission conservative
    // rather than rounding a borderline ratio into the automatic class.
    if (sum_lower == 0.) sum_lower = entry.value;
    else sum_lower = std::nextafter(sum_lower + entry.value, -infinity);
  }
  if (!(sum_lower > 0.) || !std::isfinite(sum_lower)) return false;
  const long double ratio = std::nextafter((long double)capacity / sum_lower,
                                           infinity);
  ratio_upper = std::nextafter(static_cast<double>(ratio),
                              std::numeric_limits<double>::infinity());
  const long double triple_upper = std::nextafter(3.L * capacity, infinity);
  return std::isfinite(ratio_upper) && triple_upper <= sum_lower;
}
}

PriceRootPolicy resolve_price(const util::InstanceData& raw, bool lp_lp) {
  PriceRootPolicy policy;
  const bool parent_set = std::getenv(kParent) != nullptr;
  const bool primal_set = std::getenv(kPrimal) != nullptr;
  const bool manual_row = parent_set && util::hbs_env_on(kParent, false);
  const bool manual_primal = primal_set && util::hbs_env_on(kPrimal, false);

  // The common ablation path must not inspect or copy the raw matrices.
  // Child effort settings never activate a disabled parent or primal gate.
  if (parent_set && !manual_row && !manual_primal) {
    policy.reason = "explicit vector price parent disabled; no explicit primal request";
    return policy;
  }

  vector_price_bound::Data data;
  std::string refusal;
  policy.matched = vector_price_bound::detect(raw, data, refusal);
  if (policy.matched) {
    policy.resources = static_cast<int>(data.follower_rows.size());
    policy.budgets = static_cast<int>(data.leader_rows.size());
  }

  policy.row = manual_row;
  policy.primal = manual_primal;
  if (!parent_set && policy.matched) {
    if (policy.resources == 2) {
      // Preserve the existing two-resource automatic row-only behavior,
      // including the valid continuous lower bound in MIP-LP mode.
      policy.row = true;
      policy.automatic = true;
      policy.reason = "automatic strict two-resource price bound";
    } else if (lp_lp && (policy.resources == 4 || policy.resources == 5)) {
      policy.row = true;
      policy.primal = primal_set ? manual_primal : true;
      policy.automatic = true;
      if (policy.resources == 4) {
        policy.seconds = 30.0;
        policy.reason = "automatic strict four-resource price bound and cached primal";
      } else {
        policy.compact = true;
        policy.seconds = 60.0;
        policy.work_scale = 10;
        policy.reason = "automatic strict five-resource compact price bound and cached primal";
      }
      if (primal_set && !manual_primal)
        policy.reason += "; explicit cached-primal disable retained";
    }
  }

  if (!policy.automatic) {
    if (parent_set || manual_primal)
      policy.reason = "explicit vector price activation; legacy effort defaults";
    else if (!policy.matched)
      policy.reason = "automatic vector price structure refused: " + refusal;
    else if (!lp_lp && (policy.resources == 4 || policy.resources == 5))
      policy.reason = "higher-resource automatic price preparation requires lp-lp";
    else
      policy.reason = "no automatic price policy for detected resource count";
  }
  // Manual requests intentionally remain enabled on a detector nonmatch.
  // The existing producer owns the detailed refusal and target-type guards.
  // A manually set parent does not inherit the higher-resource auto effort.
  if (parent_set) {
    policy.compact = false;
    policy.seconds = 10.0;
    policy.work_scale = 1;
  }
  if (policy.row || policy.primal) {
    // Explicit children use the established parser, caps and invalid-value
    // behavior. Presence matters: an explicit invalid value keeps the old
    // helper fallback, rather than inheriting a higher automatic default.
    if (std::getenv("HBS_VECTOR_PRICE_COMPACT"))
      policy.compact = vector_price_bound::compact_enabled();
    if (std::getenv("HBS_VECTOR_PRICE_SECONDS"))
      policy.seconds = vector_price_bound::root_time_limit();
    if (std::getenv("HBS_VECTOR_PRICE_WORK_SCALE"))
      policy.work_scale = vector_price_bound::root_work_scale();
  }
  // A failed original auxiliary LP can be retried independently with the
  // compact cover inside the SAME wall allowance. Explicit compact values
  // (including 0 or invalid values) retain control of the formulation.
  if (policy.automatic && lp_lp && policy.resources == 4 && !policy.compact &&
      !std::getenv("HBS_VECTOR_PRICE_COMPACT"))
    policy.compact_fallback_work_scale = std::getenv("HBS_VECTOR_PRICE_WORK_SCALE")
        ? policy.work_scale : 10;
  return policy;
}

ResourceCoreActivation resource_core_activation() {
  const char* value = std::getenv(kResourceCore);
  if (!value) return ResourceCoreActivation::kAutomatic;
  std::string word(value);
  std::transform(word.begin(), word.end(), word.begin(),
      [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (word == "auto") return ResourceCoreActivation::kAutomatic;
  return util::hbs_env_on(kResourceCore, false) ?
      ResourceCoreActivation::kManual : ResourceCoreActivation::kOff;
}

ResourceCoreRootPolicy resolve_resource_core(const util::InstanceData& raw,
                                           bool lp_lp) {
  ResourceCoreRootPolicy policy;
  const auto activation = resource_core_activation();
  if (activation == ResourceCoreActivation::kOff) {
    policy.reason = "explicit resource-core parent disabled";
    return policy;
  }
  if (activation == ResourceCoreActivation::kManual) {
    policy.enabled = true;
    policy.max_cores = resource_core_price_floor::core_limit();
    policy.full_policy_trials = resource_core_price_floor::full_trial_limit();
    policy.probe_mode = resource_core_price_floor::probe_mode();
    policy.reason = "explicit resource-core activation; legacy manual children";
    return policy;
  }
  if (!lp_lp) {
    policy.reason = "automatic resource-core floor requires lp-lp";
    return policy;
  }
  const int n = raw.ll_num_primal_vars;
  if (n <= 0 || n > 500 || raw.ul_num_primal_vars != n ||
      raw.num_primal_vars != 2*n || raw.ul_num_primal_constraints != 1 ||
      raw.ll_num_primal_constraints < n ||
      raw.ll_num_primal_constraints-n < 6 ||
      raw.ll_num_primal_constraints-n > 32) {
    policy.reason = "automatic resource-core dimension class refused";
    return policy;
  }
  vector_price_bound::Settings detection;
  detection.max_items = 500;
  detection.max_resources = 32;
  detection.max_leader_budgets = 1;
  vector_price_bound::Data data;
  std::string refusal;
  policy.matched = vector_price_bound::detect(raw, data, refusal, detection);
  if (!policy.matched) {
    policy.reason = "automatic resource-core structure refused: " + refusal;
    return policy;
  }
  policy.items = data.item_count;
  policy.resources = int(data.follower_rows.size());
  policy.budgets = int(data.leader_rows.size());
  if (policy.budgets != 1 || policy.resources < 6 || policy.resources > 32 ||
      !at_most_one_third(data.leader_rows[0], data.d[0],
                         policy.leader_ratio_upper)) {
    policy.reason = "automatic resource-core leader capacity class refused";
    return policy;
  }
  for (size_t r = 0; r < data.follower_rows.size(); ++r) {
    double ratio = 0.;
    if (data.follower_rows[r].size() != size_t(n) ||
        !at_most_one_third(data.follower_rows[r], data.b[r], ratio)) {
      policy.reason = "automatic resource-core dense resource capacity class refused";
      return policy;
    }
    policy.max_resource_ratio_upper = std::max(policy.max_resource_ratio_upper, ratio);
  }
  policy.enabled = policy.automatic = true;
  policy.max_cores = 0;
  policy.max_rows = 1;
  // Child knobs remain manual controls. Automatic activation is exactly the
  // provisional full-only profile, even if a manual child is inherited.
  policy.full_policy_trials = 8;
  policy.probe_mode = 0;
  policy.reason = "PROVISIONAL automatic full-only tight-capacity single-budget packing floor";
  return policy;
}

ConicAutomaticProfile conic_automatic_profile() {
  return ConicAutomaticProfile::kDisabled;
}

bool conic_automatic_class(int items, int resources, int budgets) {
  return items > 0 && items <= 128 && resources > 5 && resources <= 32 &&
      budgets > 1 && budgets <= 64;
}

ConicRootPolicy resolve_conic(const util::InstanceData& raw, bool lp_lp,
                              ConicAutomaticProfile profile) {
  constexpr const char* parent = "HBS_CONIC_EXCHANGE_CUTS";
  ConicRootPolicy policy;
  const bool parent_set = std::getenv(parent) != nullptr;
  if (parent_set && !util::hbs_env_on(parent, false)) {
    policy.reason = "explicit conic exchange parent disabled";
    return policy;
  }
  if (parent_set) {
    // Preserve unsupported manual requests for the producer's detailed
    // refusal, including its separate LP-LP/target-type guard.
    policy.enabled = true;
    policy.reason = "explicit conic exchange activation; legacy child defaults";
  } else {
    if (profile == ConicAutomaticProfile::kDisabled) {
      policy.reason = "automatic conic exchange profile held off pending review";
      return policy;
    }
    if (!lp_lp) {
      policy.reason = "automatic conic exchange requires lp-lp";
      return policy;
    }
    const int n = raw.ll_num_primal_vars;
    // Reject ordinary misses without traversing/copying raw matrices. These
    // tentative resource dimensions become exact only after gate detection.
    if (n <= 0 || n > 128 || raw.ul_num_primal_vars != n ||
        raw.num_primal_vars != 2*n ||
        raw.ll_num_primal_constraints < n ||
        !conic_automatic_class(n, raw.ll_num_primal_constraints-n,
                              raw.ul_num_primal_constraints)) {
      policy.reason = "automatic conic exchange dimension class refused";
      return policy;
    }
    vector_price_bound::Settings detection;
    detection.max_items = 128;
    detection.max_resources = 32;
    detection.max_leader_budgets = 64;
    vector_price_bound::Data data;
    std::string refusal;
    policy.matched = vector_price_bound::detect(raw, data, refusal, detection);
    if (!policy.matched) {
      policy.reason = "automatic conic exchange structure refused: " + refusal;
      return policy;
    }
    policy.items = data.item_count;
    policy.resources = static_cast<int>(data.follower_rows.size());
    policy.budgets = static_cast<int>(data.leader_rows.size());
    if (!conic_automatic_class(policy.items, policy.resources, policy.budgets)) {
      policy.reason = "automatic conic exchange detected class refused";
      return policy;
    }
    policy.enabled = policy.automatic = true;
    policy.slack_assisted = profile == ConicAutomaticProfile::kSlackRadial;
    policy.reason = policy.slack_assisted ?
        "automatic strict multi-budget high-resource conic/slack/radial profile" :
        "automatic strict multi-budget high-resource conic unit profile";
  }
  policy.seconds = conic_exchange_cuts::root_time_limit();
  policy.rounds = conic_exchange_cuts::root_round_limit();
  policy.max_cuts = conic_exchange_cuts::root_cut_limit();
  policy.rank_three = conic_exchange_cuts::rank_three_enabled();
  policy.global_menu = conic_exchange_cuts::global_menu_enabled();
  if (std::getenv("HBS_CONIC_EXCHANGE_SLACK_CUTS"))
    policy.slack_assisted = conic_exchange_cuts::slack_assisted_enabled();
  // An independent explicit radial request/disable keeps its established
  // owner and semantics. The companion is only the unset radial addition.
  policy.radial_companion = policy.automatic &&
      profile == ConicAutomaticProfile::kSlackRadial && policy.has_work() &&
      std::getenv("HBS_RADIAL_POLICY_BOUND") == nullptr;
  if (!policy.has_work()) policy.reason += "; explicit zero conic effort";
  return policy;
}

}  // namespace highs::bilevel::core::packing_cut_policy
