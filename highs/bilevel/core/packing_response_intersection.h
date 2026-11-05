#ifndef HIGHS_BILEVEL_CORE_PACKING_RESPONSE_INTERSECTION_H_
#define HIGHS_BILEVEL_CORE_PACKING_RESPONSE_INTERSECTION_H_

#include <bilevel/core/vector_price_bound.h>

#include <string>
#include <vector>

namespace highs::bilevel::core::packing_response_intersection {

struct Settings {
  double time_limit = .25;
  int max_items = 2000, max_resources = 32, max_leader_budgets = 64;
  int max_simplex_iterations = 200000;
  double min_relative_improvement = 1e-7;
  double min_margin = 1e-10;
};

// Original KKT structural columns: every facet is value'z<=upper. The
// caller maps these forms into the CURRENT native LP before constructing
// an intersection cut. Shrinking the represented free set is safe; its
// apex must still be independently proved strictly inside every facet.
struct Facet {
  std::vector<int> index;
  std::vector<double> value;
  double upper = 0.;
};

struct Result {
  bool valid = false, matched = false;
  std::vector<Facet> facets;
  std::vector<double> response;
  double lower_profit = 0., current_profit_upper = 0.;
  double response_seconds = 0., seconds = 0.;
  int lp_solves = 0, lp_status = -1;
  long long simplex_iterations = 0;
  std::string reason;
};

// Pure arithmetic, no solver or environment reads. Caller supplies genuine
// raw packing data (unit bijective gates, actual lower0 and upper>=1).
// Rechecks every resource, box, positive-support availability facet, and
// strict profit margin. No leader row enters the alternative-response
// certificate. No support truncation, dual cap, or LP status is trusted.
Result certify_response(const vector_price_bound::Data& data,
                        int leader_columns,
                        const std::vector<double>& original_point,
                        const std::vector<double>& response,
                        const Settings& settings = Settings());

// Raw PRE-bilevel-presolve snapshot; never selected-optimum effective
// follower bounds. One bounded serial continuous follower LP supplies
// guidance only. Clips, scales and shrinks that guidance, then invokes the
// independent certificate above. Returns the whole free set or no set.
// Does not mutate a target, submit a point, or change the branch policy.
Result produce(const util::InstanceData& raw,
               const std::vector<double>& original_point,
               double wall_cap,
               const Settings& settings = Settings());

}  // namespace highs::bilevel::core::packing_response_intersection
#endif
