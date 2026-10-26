#ifndef HIGHS_BILEVEL_CORE_RADIAL_POLICY_BOUND_H_
#define HIGHS_BILEVEL_CORE_RADIAL_POLICY_BOUND_H_

#include <string>

#include <bilevel/core/vector_price_bound.h>

class Highs;

namespace highs::bilevel::core::radial_policy_bound {

struct Settings {
  bool activation_override = false;
  bool activate = false;
  // Private preparation logs its own counters and must not report worker
  // rows as deliveries on the owning main model.
  bool quiet = false;
  double time_limit = 5.0;
  bool deferred_delivery = false;
  bool automatic_exact = false;
  // Only the resolved strict conic LP-LP bundle may request this mode. It
  // installs the ordinary certified floor without the old exact-gap seed.
  bool automatic_companion = false;
  int max_items = 2000;
  int max_resources = 64;
  int max_leader_budgets = 64;
  int max_lp_solves = 65;
  long long max_simplex_iterations = 200000;
};

struct BoundResult {
  bool valid = false;
  int branches = 0;
  int expected_branches = 0;
  int lp_solves = 0;
  long long simplex_iterations = 0;
  double lower_bound = 0.0;
  double linear_lower_bound = 0.0;
  double seconds = 0.0;
  std::string reason;
};

struct Stats : BoundResult {
  bool enabled = false;
  bool automatic_exact = false;
  bool automatic_companion = false;
  double search_upper_bound = kLpInf;
  bool matched = false;
  int added = 0;
  int queued = 0;
  bool deferred_delivery = false;
};

bool enabled();
// Unset parent: the legacy single-budget LP-LP path requires exact gap
// closure. An explicit companion request instead checks the strict conic
// high-resource/multi-budget LP-LP class; it does not select a release profile.
bool enabled_for(const util::InstanceData& raw, bool lp_lp);
bool enabled_for(const util::InstanceData& raw, bool lp_lp,
                 bool automatic_companion);

// A whole-problem bound from the follower-feasible radial availability
// policy. Positive dense follower resources and a positive availability
// budget give finite Charnes-Cooper boxes. Every branch must certify;
// interruption/failure never produces a partial minimum certificate.
BoundResult compute_bound(const vector_price_bound::Data& data,
                          double wall_cap = kLpInf,
                          const Settings& settings = Settings());

// Broader manual global objective row; the KKT binding may request the
// conservative automatic exact-gap policy or the separately scoped companion.
// Direct activation retains the legacy gate unless explicitly overridden.
Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                     double wall_cap = kLpInf,
                     const Settings& settings = Settings());

}  // namespace highs::bilevel::core::radial_policy_bound
#endif
