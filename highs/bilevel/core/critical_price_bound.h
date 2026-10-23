// -----------------------------------------------------------------------------
// Known continuous bilevel-knapsack algorithm as an automatically detected
// whole-problem objective bound. Leader constraints occur ONLY in that bound, never
// in a certificate of feasibility/optimality for an alternative follower.
// -----------------------------------------------------------------------------
#ifndef HIGHS_BILEVEL_CORE_CRITICAL_PRICE_BOUND_H_
#define HIGHS_BILEVEL_CORE_CRITICAL_PRICE_BOUND_H_

#include <cstdint>
#include <string>
#include <vector>

#include <bilevel/data/instance_data.h>
#include "lp_iface/LpSolverTypes.h"

class Highs;

namespace highs::bilevel::core::critical_price_bound {

struct Settings {
  int max_items = 2000;
  std::int64_t max_price_item_scans = 4000000;
  int max_leader_budgets = 64;
  std::int64_t max_certificate_scans = 128000000;
  double max_aux_lp_work = 2.1e9;
  std::int64_t max_aux_simplex_iterations = 200000;
};

struct Structure {
  bool valid = false;
  std::string reason;
  int num_primal = 0;
  std::vector<int> leader_col;  // indexed by corresponding follower item
  std::vector<int> follower_col;
  std::vector<double> leader_weight;
  // Additional leader-only budgets, indexed by follower item just like the
  // first budget above. Empty keeps the original analytic fast path.
  std::vector<std::vector<double>> extra_leader_weight;
  std::vector<double> extra_leader_capacity;
  std::vector<double> follower_weight;
  std::vector<double> profit;  // both stored MAX follower and MIN leader costs
  double leader_capacity = 0.0;
  double follower_capacity = 0.0;
  double objective_offset = 0.0;
};

struct BoundResult {
  bool valid = false;
  int prices = 0;
  std::int64_t scanned_items = 0;
  int aux_lp_solves = 0;
  double aux_lp_work = 0.0;
  double linear_lower_bound = 0.0;  // lower bound on profit' y (excludes offset)
  double total_lower_bound = 0.0;   // safely includes original leader offset
  double seconds = 0.0;
  std::string reason;
};

struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0;
  int prices = 0;
  std::int64_t scanned_items = 0;
  int leader_budgets = 0;
  int aux_lp_solves = 0;
  double aux_lp_work = 0.0;
  double linear_lower_bound = 0.0;
  double certified_lower_bound = 0.0;  // total leader objective, includes offset
  double seconds = 0.0;
  std::string reason;
};

// Strict original-data detector. One or more leader-only nonnegative budgets,
// exactly one positive-weight follower resource, bijective unit gate caps,
// genuine leader [0,1] boxes, genuine follower lower 0 and upper >=1, cu=0,
// du==dl>0 exactly. Original integer types do not change the continuous bound:
// for mip-lp it remains a valid lower bound, without claiming exactness there.
Structure detect(const util::InstanceData& raw,
                 const Settings& settings = Settings());

// One-budget computation is analytic. Multiple budgets use warm-started leader
// LPs only to choose nonnegative dual multipliers; their reported objectives
// are never certificates. Outward arithmetic certifies every true critical
// follower price. Refuses incomplete price enumeration or auxiliary work stops.
BoundResult compute_bound(const Structure& structure,
                          double wall_cap = kLpInf,
                          const Settings& settings = Settings(),
                          LpBackendKind backend = LpBackendKind::kHiGHS);

// Automatically detected by default; HBS_CRITICAL_PRICE_BOUND=0 disables.
// Appends profit' y >= linear bound;
// preserves target integrality/pair metadata and original column indices.
Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                      double wall_cap = kLpInf,
                      const Settings& settings = Settings());

}  // namespace highs::bilevel::core::critical_price_bound
#endif
