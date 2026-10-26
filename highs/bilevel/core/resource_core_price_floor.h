#ifndef HIGHS_BILEVEL_CORE_RESOURCE_CORE_PRICE_FLOOR_H_
#define HIGHS_BILEVEL_CORE_RESOURCE_CORE_PRICE_FLOOR_H_
#include <bilevel/core/vector_price_bound.h>
#include <limits>
#include <string>
#include <vector>
class Highs;
namespace highs::bilevel::core::resource_core_price_floor {
struct Settings {
  double time_limit = 10.;
  double probe_time_limit = .5;
  int max_cores = 3;
  int max_rows = 10;
  int max_policy_trials = 8;
  int max_lp_solves = 200;
  long long max_simplex_iterations = 200000;
  int max_items = 250;
  int max_resources = 32;
  int max_leader_budgets = 64;
};
struct ConsumptionCertificate {
  bool valid = false;
  double capacity_upper = 0.;
  // Rounded UP for a >= LHS with nonnegative resource lambda.
  double price_coefficient = 0.;
  std::string reason;
};
// Pure arithmetic: for any nonnegative mu,tau this bounds F_s*q above over
// 0<=q<=1,F_core*q<=b_core,p'q>=profit_floor. Caller separately proves
// profit_floor valid for its chosen reduced-resource policy. No LP/status
// or cached valid flag is trusted. All resources use canonical item order.
ConsumptionCertificate certify_consumption(
    const vector_price_bound::Data& data, const std::vector<int>& core,
    int resource, double profit_floor, const std::vector<double>& mu,
    double tau = 0.);
struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0, full_rows = 0, core_rows = 0, cores = 0;
  int policy_lp_solves = 0, usage_lp_solves = 0, probes = 0, captures = 0;
  int full_policy_trials = 0, full_policy_lp_solves = 0, final_capture = 0;
  int fallback_cores = 0;
  long long full_policy_iterations = 0;
  int usage_fallbacks = 0, signed_penalties = 0, inflated_tiny = 0;
  long long simplex_iterations = 0;
  double full_floor = 0., best_core_floor = 0., last_violation = 0.;
  double first_probe_objective = std::numeric_limits<double>::quiet_NaN();
  double last_probe_objective = std::numeric_limits<double>::quiet_NaN();
  double seconds = 0.;
  std::string reason;
};
bool enabled();
int core_limit();
// Eager original-KKT rows only; strict internally detected canonical binding.
// Full-resource policy floor first, then <=3 distinct probe-guided resource
// cores. L_core is NEVER an unconditional floor without its price penalties.
// LP-LP only; all work and delivery share 10s/200k iterations/10 total rows.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
}
#endif
