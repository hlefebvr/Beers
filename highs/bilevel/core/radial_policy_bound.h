#ifndef HIGHS_BILEVEL_CORE_RADIAL_POLICY_BOUND_H_
#define HIGHS_BILEVEL_CORE_RADIAL_POLICY_BOUND_H_

#include <string>

#include <bilevel/core/vector_price_bound.h>

class Highs;

namespace highs::bilevel::core::radial_policy_bound {

struct Settings {
  double time_limit = 5.0;
  bool deferred_delivery = false;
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
  bool matched = false;
  int added = 0;
  int queued = 0;
  bool deferred_delivery = false;
};

bool enabled();

// A whole-problem bound from the follower-feasible radial availability
// policy. Positive dense follower resources and a positive availability
// budget give finite Charnes-Cooper boxes. Every branch must certify;
// interruption/failure never produces a partial minimum certificate.
BoundResult compute_bound(const vector_price_bound::Data& data,
                          double wall_cap = kLpInf,
                          const Settings& settings = Settings());

// Default-off experimental global objective row. The raw coefficient
// detector is shared with vector-price packing; no automatic policy changes.
Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                     double wall_cap = kLpInf,
                     const Settings& settings = Settings());

}  // namespace highs::bilevel::core::radial_policy_bound
#endif
