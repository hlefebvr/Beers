#ifndef HIGHS_BILEVEL_CORE_CONIC_EXCHANGE_CUTS_H_
#define HIGHS_BILEVEL_CORE_CONIC_EXCHANGE_CUTS_H_

#include <bilevel/core/vector_price_bound.h>
#include <string>
#include <vector>
class Highs;

namespace highs::bilevel::core::conic_exchange_cuts {
struct Settings {
  // Resolved KKT policy only. Direct calls retain the established environment
  // parent unless an explicit caller supplies this override.
  bool activation_override = false;
  bool activate = false;
  double time_limit = 5.0;
  double probe_time_limit = 0.5;
  int max_rounds = 3;
  int max_cuts = 20;
  int max_selectors = 100;
  int max_simplex_iterations = 200000;
  int max_items = 128;
  int max_resources = 32;
  int max_leader_budgets = 64;
  bool annotated_probe = true;
  bool rank_three = false;
  int max_rank_cuts = 3;
  bool slack_assisted = false;
  int max_slack_cuts = 10;
  // Explicit owner-certified GLOBAL p'y floor, in raw profit units. This
  // child never discovers a premise from model rows or starts radial work.
  bool slack_floor_cap = false;
  double certified_profit_floor = 0.0;
  bool slack_rank_three = false;
  bool private_rank = false;
  // Internal clone preparation may suppress delivery-style diagnostics.
  bool quiet = false;
};
struct Certificate {
  bool valid = false;
  int receiver = -1;
  std::vector<int> donors;
  std::vector<double> weights;
  // Outward bounds for F_i-F_D alpha and p_i-p_D alpha.
  std::vector<double> resource_residual_upper;
  double profit_gain_lower = 0.0;
  double violation = 0.0;
  std::string reason;
};
struct Result {
  std::vector<Certificate> cuts;
  // Optional bounded selector guidance; these directions need not be valid.
  std::vector<Certificate> candidate_directions;
  int selector_solves = 0;
  int certified = 0;
  long long simplex_iterations = 0;
  double seconds = 0.0;
  std::string reason;
};
struct RankCut {
  // Distinct typed blocker sets: cap_i=a_i-y_i and donor_j=y_j.
  // Their item sets may overlap, causing exact follower-column cancellation.
  std::vector<int> receivers;
  std::vector<int> donors;
  double violation = 0.0;
};
struct RankResult {
  std::vector<RankCut> cuts;
  int candidates = 0;
  int certified = 0;
  double seconds = 0.0;
  std::string reason;
};
struct SlackCertificate {
  bool valid = false;
  int receiver = -1;
  int resource = -1;
  std::vector<int> donors;
  std::vector<double> weights;
  // All entries except resource must be <=0. Omitted change is separately
  // bounded below and required strictly positive, distinguishing unit cuts.
  std::vector<double> resource_residual_upper;
  double omitted_change_lower = 0.0;
  double profit_gain_lower = 0.0;
  // Safe represented >= row in original item order, before target omission.
  double leader_coefficient = 0.0;
  std::vector<double> follower_coefficients;
  double rhs = 0.0;
  double violation = 0.0;
  bool floor_capped = false;
  double residual_cap = 0.0;
  std::string reason;
};
struct SlackFloorCaps {
  // Conditional on the caller's genuine global p'y>=profit_floor premise.
  bool valid = false;
  double profit_floor = 0.0;
  std::vector<double> resource_minimum_lower;
  std::vector<double> residual_upper;
  int tightened = 0;
  std::string reason;
};
struct SlackRankResult {
  bool valid = false;
  int resource = -1;
  std::vector<int> receivers, donors;
  double leader_coefficient = 0.0;
  std::vector<double> follower_coefficients;
  double rhs = 0.0, violation = 0.0;
  int candidates = 0, certified = 0, source_certified = 0;
  std::string reason;
};
struct SlackResult {
  std::vector<SlackCertificate> cuts;
  // Rank-only guidance: certified clauses, including nonviolated ones.
  std::vector<SlackCertificate> candidate_clauses;
  int candidates = 0;
  int certified = 0;
  double seconds = 0.0;
  std::string reason;
};
struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0;  // Total main-model unit, rank and slack rows.
  int prepared = 0;
  int registered = 0;
  int unit_added = 0;
  int rank_added = 0;
  int rank_candidates = 0;
  int rank_certified = 0;
  int slack_added = 0;
  int slack_candidates = 0;
  int slack_certified = 0;
  bool slack_floor_cap = false;
  double certified_profit_floor = 0.0;
  int floor_cap_resources = 0;
  int floor_cap_added = 0;
  bool floor_cap_fallback = false;
  bool slack_rank_three = false;
  int base_cut_limit = 0, slack_rank_reserved = 0, slack_rank_clauses = 0;
  int slack_rank_candidates = 0, slack_rank_certified = 0, slack_rank_added = 0;
  int rounds = 0;
  int probes = 0;
  int captures = 0;
  int selector_solves = 0;
  int certified = 0;
  long long simplex_iterations = 0;
  double last_violation = 0.0;
  double seconds = 0.0;
  std::string source;
  std::string reason;
};

// Separate counters: private worker rows are never main conic deliveries.
struct PrivateRankStats {
  bool enabled = false, matched = false, passive = false, rank_found = false;
  int added = 0, registered = 0, payload_rows = 0;
  int worker_radial_added = 0, worker_radial_solves = 0;
  long long worker_radial_iterations = 0;
  int worker_prepared = 0, worker_base = 0, worker_rank = 0;
  int selectors = 0, probes = 0;
  long long worker_conic_iterations = 0;
  double profit_floor = 0.0, radial_seconds = 0.0, seconds = 0.0;
  std::string reason;
};

bool enabled();
bool rank_three_enabled();
bool slack_assisted_enabled();
bool slack_floor_cap_enabled();
bool slack_rank_three_enabled();
bool private_rank_enabled();
bool global_menu_enabled();
double root_time_limit();
int root_round_limit();
int root_cut_limit();

// Candidate weights need not be LP optimal or even feasible. Filter tiny
// weights, scale upward, and certify every resource and strict profit gain.
// Only follower resources and profits enter this proof. No leader row,
// incumbent, resource dual bound, or supplied point is used.
Certificate certify(const vector_price_bound::Data& data, int receiver,
                    const std::vector<int>& donors,
                    const std::vector<double>& candidate_weights);
// A valid certificate gives (a_i-y_i)+sum_D y_j <= |D| on the unit box.
// The point guides the selector; returned cuts pass the actual violation test.
Result separate(const vector_price_bound::Data& data,
                const std::vector<double>& availability,
                const std::vector<double>& follower, double wall_cap,
                const Settings& settings = Settings());
// Three pairwise-intersecting blocker clauses with empty triple intersection
// require at least two distinct zero blockers. This yields the global row
// sum_R(x_partner+y)-sum_D y >= 2-|D|. Every supplied source certificate is
// re-certified against data; its public valid flag is never trusted.
// At most 20 distinct source clauses, 1140 triples, and three returned rows.
RankResult separate_rank_three(const vector_price_bound::Data& data,
                              const std::vector<Certificate>& certificates,
                              const std::vector<double>& availability,
                              const std::vector<double>& follower,
                              double wall_cap, int max_cuts = 3);
// A continuous improving direction may increase exactly one genuine follower
// resource. Its positive resource slack supplies one additional blocker.
// Rechecks every other resource and strict profit, independent of LP status.
SlackCertificate certify_slack(const vector_price_bound::Data& data, int receiver,
                               const std::vector<int>& donors,
                               const std::vector<double>& candidate_weights,
                               int resource);
// No LPs. For each genuine resource, arbitrary nonnegative breakpoint
// guidance is independently certified by the min-cover Lagrangian identity.
// The caller must prove the floor for ALL feasible bilevel points; no row
// installation is required. Malformed/nonfinite premises refuse.
SlackFloorCaps certify_slack_floor_caps(const vector_price_bound::Data& data,
                                       double certified_profit_floor);
// Independently re-certify the direction and cap; never trust public valid
// flags or caller-supplied residual caps. This is conditional on the same
// explicit global floor premise as certify_slack_floor_caps.
SlackCertificate certify_floor_capped_slack(const vector_price_bound::Data& data,
                               int receiver, const std::vector<int>& donors,
                               const std::vector<double>& candidate_weights,
                               int resource, double certified_profit_floor);
// At most100 source clauses and10000 triples; every direction is rechecked.
// Three pairwise-intersecting remaining cap/donor edges with empty triple
// intersection and a common resource have zero rank2. Returns at most one
// actually violated >= row. A positive floor is an explicit caller-certified
// global p'y premise; zero uses the original capacity normalization.
SlackRankResult separate_common_slack_rank(const vector_price_bound::Data& data,
                          const std::vector<SlackCertificate>& sources,
                          const std::vector<double>& availability,
                          const std::vector<double>& follower, double wall_cap,
                          double certified_profit_floor = 0.0,
                          int max_candidates = 10000);
// Source directions are GUIDANCE, including failed full-cone selector
// directions. Singleton and one-donor-deletion bases are independently
// re-certified for each omitted resource; no additional LP is solved.
SlackResult separate_slack(const vector_price_bound::Data& data,
                           const std::vector<Certificate>& candidate_directions,
                           const std::vector<double>& availability,
                           const std::vector<double>& follower, double wall_cap,
                           int max_cuts = 10, int max_candidates = 10000);
// Guidance-only clause collection independent of rank activation/reservation.
// Keeps up to100 independently certified clauses, including NONVIOLATED box
// rows, from the existing singleton/full/one-deletion algebraic family. No
// LPs, target mutation, floor premise or cached-valid-flag proof is introduced.
SlackResult collect_slack_clauses(const vector_price_bound::Data& data,
                           const std::vector<Certificate>& candidate_directions,
                           const std::vector<double>& availability,
                           const std::vector<double>& follower, double wall_cap,
                           int max_clauses = 100, int max_candidates = 10000);
// Default-off bounded root preparation. This first implementation refuses
// integer target primal columns, and preserves types and annotations.
// Prepare only in a private model clone, extract rows by the original row
// count, and register their immutable original-space menu on target. Main
// rows/bounds/pairs/types stay unchanged; main added remains zero.
Stats prepare_global_menu(Highs& target, const util::InstanceData& raw,
                          double wall_cap = kLpInf,
                          const Settings& settings = Settings());
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
// Internal caller-certified publication boundary, also used by exact-row
// controls. The caller must prove the final worker row globally valid on
// target's ORIGINAL proof domain. Stats are provenance, not a validity proof.
// All other worker rows (including radial guidance) are discarded.
bool publish_final_private_rank(Highs& target, const Highs& worker,
                               const util::InstanceData& raw,
                               int conic_first_row, const Stats& prepared,
                               bool passive, std::string& reason,
                               double wall_cap = kLpInf);
// Entire radial proof, base preparation and rank search stay in one private
// clone, within the existing five-second total allowance. A certified final
// rank supplies exactly one static row or passive menu row; otherwise zero.
PrivateRankStats prepare_private_rank(Highs& target,
                                     const util::InstanceData& raw,
                                     double wall_cap = kLpInf,
                                     const Settings& settings = Settings());
}  // namespace highs::bilevel::core::conic_exchange_cuts
#endif
