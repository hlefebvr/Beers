#ifndef HIGHS_BILEVEL_CORE_RESOURCE_CORE_PRICE_FLOOR_H_
#define HIGHS_BILEVEL_CORE_RESOURCE_CORE_PRICE_FLOOR_H_
#include <bilevel/core/vector_price_bound.h>
#include <limits>
#include <string>
#include <vector>
#include "util/HighsInt.h"
class Highs;
namespace highs::bilevel::core::resource_core_price_floor {
struct Settings {
  // Resolved KKT policy. Direct callers retain the explicit manual gate.
  bool activation_override = false;
  bool activate = false;
  bool automatic = false;
  double time_limit = 10.;
  double probe_time_limit = .5;
  int max_cores = 3;
  int max_rows = 10;
  int max_policy_trials = 8;
  int full_policy_trials = 8;
  // 0 unchanged plain clone; 1 private SD resource row; 2 native first LP.
  int probe_mode = 0;
  int max_lp_solves = 200;
  long long max_simplex_iterations = 200000;
  int max_items = 500;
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
struct SdProbeRow {
  bool valid = false;
  std::vector<HighsInt> index;
  std::vector<double> value;
  double upper = 0.;
  std::string reason;
};
// Pure original-space SD consequence b_resource'lambda<=p'y. Caller proves
// canonical KKT binding. Backend tiny omissions weaken, never strengthen.
SdProbeRow sd_resource_probe_row(const vector_price_bound::Data& data,
    int leader_columns, const std::vector<int>& resource_dual_columns,
    double small_matrix_value);
struct CoreTrace {
  std::vector<int> resources, follower_rows, dual_columns;
  std::vector<double> prices, consumption_upper, price_coefficients;
  bool fallback = false, duplicate = false, appended = false;
  double lower = 0.;
};
struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0, full_rows = 0, core_rows = 0, cores = 0;
  int policy_lp_solves = 0, usage_lp_solves = 0, probes = 0, captures = 0;
  int full_policy_trials = 0, full_policy_lp_solves = 0, final_capture = 0;
  int fallback_cores = 0;
  long long full_policy_iterations = 0;
  int full_policy_branches = 0;
  double full_uniform_floor = 0.;
  int usage_fallbacks = 0, signed_penalties = 0, inflated_tiny = 0;
  long long simplex_iterations = 0;
  int probe_mode = 0, native_probe_calls = 0, native_probe_captures = 0;
  int native_probe_status = 0;
  long long native_probe_iterations = 0;
  double native_probe_seconds = 0., native_probe_requested_seconds = 0.;
  double first_probe_resource_cost = std::numeric_limits<double>::quiet_NaN();
  double last_probe_resource_cost = std::numeric_limits<double>::quiet_NaN();
  std::vector<CoreTrace> core_trace;
  double full_floor = 0., best_core_floor = 0., last_violation = 0.;
  double first_probe_objective = std::numeric_limits<double>::quiet_NaN();
  double last_probe_objective = std::numeric_limits<double>::quiet_NaN();
  double seconds = 0.;
  std::string reason;
};
struct NativeFirstLpResult {
  bool valid = false;
  std::vector<double> point;
  long long iterations = 0;
  double requested_seconds = 0., seconds = 0.;
  int status = 0;
  std::string reason;
};
// Shared serial, original-space native first-LP probe. The already validated
// immediate-stop hook prevents any post-first re-solve, including empty seeds.
// At most1s per call; native MIP iterations are reported, never direct-LP capped.
NativeFirstLpResult capture_native_first_lp(Highs& target, double wall_cap = .5);
// Explicit manual activation only; automatic admission belongs to the raw
// packing policy and is passed through Settings by KktReformulation.
bool enabled();
int core_limit();
int full_trial_limit();
int probe_mode();
// Eager original-KKT rows only; strict internally detected canonical binding.
// Full-resource policy floor first, then <=3 distinct probe-guided resource
// cores. L_core is NEVER an unconditional floor without its price penalties.
// LP-LP only; all preparation shares 10s/10 rows. Policy/usage/direct probes
// share 200k simplex iterations. Native probe work is separately reported;
// it is NOT covered by the direct-LP iteration cap.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
}
#endif
