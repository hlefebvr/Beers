#ifndef HIGHS_BILEVEL_CORE_PACKING_PRICE_MIXING_CUTS_H_
#define HIGHS_BILEVEL_CORE_PACKING_PRICE_MIXING_CUTS_H_

#include <bilevel/core/vector_price_bound.h>
#include <limits>
#include <string>
#include <vector>
class Highs;
namespace highs::bilevel::core::packing_price_mixing_cuts {
// Original-space binding for global packing KKT inequalities. Detection is
// internal: callers cannot supply reordered coefficients with a stale dual
// map. The returned resource columns have the same order as data's rows/b.
// No environment reads, LP calls, probes, upper seeds, or target mutation.
struct KktBinding {
  bool valid = false;
  vector_price_bound::Data data;
  std::vector<int> resource_dual_columns;
  std::string reason;
};
KktBinding bind_original_kkt(
    const Highs& target, const util::InstanceData& raw,
    const util::InstanceData& built, int first_dual_var_idx,
    const vector_price_bound::Settings& detection_settings =
        vector_price_bound::Settings());

// Density-specific admission (one resource, bounded larger item count).
// Reuses the exact same actual-KKT validator as bind_original_kkt().
KktBinding bind_density_original_kkt(
    const Highs& target, const util::InstanceData& raw,
    const util::InstanceData& built, int first_dual_var_idx,
    const vector_price_bound::Settings& detection_settings);

struct Settings {
  double time_limit = 10.;
  double seed_time_limit = 1.;
  double probe_time_limit = .25;
  int max_rounds = 10;
  int max_items = 250;
  int max_resources = 32;
  int max_leader_budgets = 64;
  int max_simplex_iterations = 200000;
  bool annotated_probe = true;
};
struct CutResult {
  bool valid = false;
  // p'y >= A'a+H'lambda, for all competitive optimal packing KKT
  // points p'y<=upper. Both A and H are rounded DOWN pointwise.
  std::vector<double> availability, resource, tau;
  double violation = 0.;
  int nonzero_tau = 0;
  std::string reason;
};
struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0;
  int rounds = 0;
  int seed_lp_solves = 0;
  int probes = 0;
  int captures = 0;
  int nonzero_tau = 0;
  double first_probe_objective = std::numeric_limits<double>::quiet_NaN();
  double last_probe_objective = std::numeric_limits<double>::quiet_NaN();
  long long simplex_iterations = 0;
  double upper = std::numeric_limits<double>::infinity();
  double last_violation = 0.;
  double seconds = 0.;
  std::string source;
  std::string reason;
};
bool enabled();
int root_round_limit();
// Explicit mathematical helper; no environment reads or LP calls. Caller
// proves upper valid for the same continuous leader domain. Guidance only
// chooses nonnegative tau; point validity is not a cut certificate.
CutResult separate(const vector_price_bound::Data& data, double upper,
                   const std::vector<double>& availability,
                   const std::vector<double>& follower,
                   const std::vector<double>& resource_prices,
                   const Settings& settings = Settings());
// Internal original-KKT root binding: validate actual stationarity, full
// complementarity coverage, signs, names, costs, and bound-dual guards.
// Only eager rows are supported: ordinary MIP presolve owns their remap.
// Refuses integer target leaders, changed original leader boxes, and
// follower ub<1 unless its actual upper-bound dual is identically zero.
// All seed/probe/repair/delivery work shares the supplied root allowance.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
}
#endif
