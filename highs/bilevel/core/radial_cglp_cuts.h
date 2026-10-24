#ifndef HIGHS_BILEVEL_CORE_RADIAL_CGLP_CUTS_H_
#define HIGHS_BILEVEL_CORE_RADIAL_CGLP_CUTS_H_

#include <bilevel/core/vector_price_bound.h>
#include <limits>
#include <string>
#include <vector>

class Highs;
namespace highs::bilevel::core::radial_cglp_cuts {
struct Settings {
  double time_limit = 10.0;
  double seed_time_limit = 2.0;
  double probe_time_limit = 0.25;
  int max_rounds = 3;
  int max_items = 250;
  int max_resources = 32;
  int max_leader_budgets = 64;
  int max_simplex_iterations = 200000;
  bool annotated_probe = true;
  bool local_policy = false;
  double local_policy_time_limit = 0.25;
  int local_policy_max_simplex_iterations = 20000;
  // Empty selects the uniform policy. Otherwise item-order weights in [0,1].
  // separate() uses this policy; add_root_cuts() tries both this policy and
  // the uniform policy at each point and appends at most one row per round.
  std::vector<double> policy_weights;
};
struct CutResult {
  bool valid = false;
  std::vector<double> gamma;
  double delta = 0.0;
  double violation = 0.0;
  int terms = 0;
  int expected_terms = 0;
  int lp_solves = 0;
  long long simplex_iterations = 0;
  double seconds = 0.0;
  std::string reason;
};
struct LocalPolicyResult {
  bool valid = false;
  std::vector<double> theta;
  int lp_solves = 0;
  long long simplex_iterations = 0;
  double seconds = 0.0;
  std::string reason;
};
struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0;
  int rounds = 0;
  int seed_lp_solves = 0;
  int cglp_solves = 0;
  int uniform_cglp_solves = 0;
  int weighted_cglp_solves = 0;
  bool local_policy = false;
  int local_lp_solves = 0;
  int local_candidates = 0;
  int local_cglp_solves = 0;
  int local_selected = 0;
  long long local_simplex_iterations = 0;
  int probes = 0;
  int probe_captures = 0;
  double upper = std::numeric_limits<double>::infinity();
  double last_violation = 0.0;
  double seconds = 0.0;
  std::string source;
  std::string chosen_policy;
  std::string reason;
};
bool enabled();
// Environment child gate: false unless HBS_RADIAL_CGLP_CUTS is also enabled.
bool local_policy_enabled();
// At most one serial packing follower LP, capped at .25s and the supplied
// allowance. Returns arbitrary finite theta in [0,1]; approximate follower
// objective/feasibility are guidance only, never cut certificates. Explicit
// helper calls do not consult either environment gate or Settings.local_policy.
LocalPolicyResult select_local_policy(const vector_price_bound::Data& data,
                   const std::vector<double>& availability, double wall_cap,
                   const Settings& settings = Settings(),
                   LpBackendKind backend = LpBackendKind::kHiGHS);
// Caller supplies a VALID objective upper bound. The returned gamma'a>=delta
// preserves all competitive solutions with objective <= upper. Every disjunct
// is checked using an outward finite-box residual certificate; the CGLP
// objective and reported equality feasibility are never certificates.
CutResult separate(const vector_price_bound::Data& data, double upper,
                   const std::vector<double>& availability, double wall_cap,
                   const Settings& settings = Settings());
// Default-off LP-LP experiment; refuses integer TARGET leaders before the
// guarded continuous-leader upper seed. Appends original-leader rows only.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
}  // namespace highs::bilevel::core::radial_cglp_cuts
#endif
