#ifndef HIGHS_BILEVEL_CORE_CONIC_EXCHANGE_CUTS_H_
#define HIGHS_BILEVEL_CORE_CONIC_EXCHANGE_CUTS_H_

#include <bilevel/core/vector_price_bound.h>
#include <string>
#include <vector>
class Highs;

namespace highs::bilevel::core::conic_exchange_cuts {
struct Settings {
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
  int selector_solves = 0;
  int certified = 0;
  long long simplex_iterations = 0;
  double seconds = 0.0;
  std::string reason;
};
struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0;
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

bool enabled();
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
// Default-off bounded root preparation. This first implementation refuses
// integer target primal columns, and preserves types and annotations.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
}  // namespace highs::bilevel::core::conic_exchange_cuts
#endif
