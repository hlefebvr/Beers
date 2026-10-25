#ifndef HIGHS_BILEVEL_CORE_PACKING_MAXIMALITY_CUTS_H_
#define HIGHS_BILEVEL_CORE_PACKING_MAXIMALITY_CUTS_H_

#include <bilevel/core/vector_price_bound.h>
#include <string>
#include <vector>
class Highs;

namespace highs::bilevel::core::packing_maximality_cuts {
struct Settings {
  double time_limit = 10.0;
  double probe_time_limit = 0.25;
  int max_rounds = 3;
  int max_items = 128;
  int max_resources = 32;
  int max_leader_budgets = 64;
  int max_simplex_iterations = 200000;
  bool annotated_probe = true;
};
struct CutResult {
  bool valid = false;
  // gamma'(a,y) >= delta, in follower-item/gate-partner order.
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
struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0;
  int rounds = 0;
  int probes = 0;
  int captures = 0;
  int cglp_solves = 0;
  int certified_terms = 0;
  int expected_terms = 0;
  long long simplex_iterations = 0;
  double last_violation = 0.0;
  double seconds = 0.0;
  std::string source;
  std::string reason;
};

bool enabled();
// Root binding may use these bounded child settings; direct callers retain
// explicit Settings and no environment dependency in separate().
double root_time_limit();
int root_round_limit();

// Positive packing follower optima lie in {y=a} union {F_s y=b_s, some s}.
// No incumbent cutoff or radial approximation enters this certificate.
// All terms must be covered; finite-box outward residual repair certifies
// arbitrary rounded candidate multipliers independently of LP feasibility.
CutResult separate(const vector_price_bound::Data& data,
                   const std::vector<double>& availability,
                   const std::vector<double>& follower, double wall_cap,
                   const Settings& settings = Settings());
// Default-off root-only experiment. Refuses integer target leaders; retains
// target annotations/types. All probes, CGLPs, repair and delivery share one
// wall allowance. Nested annotated-probe work is wall bounded; iteration
// counters do not represent every nested auxiliary solve.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
}
#endif
