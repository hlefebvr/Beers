#ifndef HIGHS_BILEVEL_CORE_RADIAL_VALUE_CGLP_H_
#define HIGHS_BILEVEL_CORE_RADIAL_VALUE_CGLP_H_

#include <bilevel/core/vector_price_bound.h>
#include <limits>
#include <string>
#include <vector>

class Highs;
namespace highs::bilevel::core::radial_value_cglp {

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
  bool box_width_normalization = true;
  // A certified whole-problem lower bound, never a recorded LP objective.
  double global_lower_bound = 0.0;
  // Empty selects the uniform policy; otherwise arbitrary boxed weights.
  std::vector<double> policy_weights;
};

struct CutResult {
  bool valid = false;
  std::vector<double> gamma;
  double beta = 0.0;
  double delta = 0.0;
  double scale = 1.0;
  double t_lower = 0.0;
  double t_upper = 1.0;
  double objective_normalization_weight = 1.0;
  double availability_lower_bound = 0.0;
  double violation = 0.0;
  int terms = 0;
  int expected_terms = 0;
  int lp_solves = 0;
  long long simplex_iterations = 0;
  double seconds = 0.0;
  std::string reason;
};

struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0;
  int objective_rows = 0;
  int above_floor_rows = 0;
  int rounds = 0;
  int seed_lp_solves = 0;
  int cglp_solves = 0;
  int probes = 0;
  int probe_captures = 0;
  int local_lp_solves = 0;
  int local_candidates = 0;
  long long simplex_iterations = 0;
  double upper = std::numeric_limits<double>::infinity();
  double lower = 0.0;
  double last_beta = 0.0;
  double last_violation = 0.0;
  double sampled_z = std::numeric_limits<double>::quiet_NaN();
  // At the sampled leader, not a certified global objective bound.
  double required_z = std::numeric_limits<double>::quiet_NaN();
  bool below_floor = false;
  bool above_upper = false;
  double objective_normalization_weight = 1.0;
  double seconds = 0.0;
  std::string source;
  std::string chosen_policy;
  std::string reason;
};

bool enabled();

// Returns gamma'a + beta*(z/scale) >= delta, optimality-valid for L<=z<=U.
// Caller supplies a genuine feasible U and a certified global L (zero is
// safe). Arbitrary boxed policy weights are valid. All multi-row terms are
// certified by finite-box outward residual repair; LP claims are guidance.
CutResult separate(const vector_price_bound::Data& data, double upper,
                   const std::vector<double>& availability, double objective,
                   double wall_cap, const Settings& settings = Settings());

// Root-only LP-LP experiment. Refuses integral target leaders before the
// guarded continuous-leader upper seed. Probes retain actual original p'y,
// never a bound or a coordinate silently raised to L. All effort shares one
// wall allowance and reported iteration charges. Nested annotated-probe
// auxiliary work is bounded by wall time, not fully reflected in those
// iteration counters. Target annotations and integrality are retained.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());

}  // namespace highs::bilevel::core::radial_value_cglp
#endif
