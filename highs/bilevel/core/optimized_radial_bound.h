#ifndef HIGHS_BILEVEL_CORE_OPTIMIZED_RADIAL_BOUND_H_
#define HIGHS_BILEVEL_CORE_OPTIMIZED_RADIAL_BOUND_H_

#include <limits>
#include <string>
#include <vector>

#include <bilevel/core/vector_price_bound.h>

class Highs;

namespace highs::bilevel::core::optimized_radial_bound {

struct Settings {
  double time_limit = 5.0;
  int max_trials = 16;
  int max_lp_solves = 100;
  long long max_simplex_iterations = 200000;
  int max_items = 2000;
  int max_resources = 64;
  int max_leader_budgets = 64;
  int max_lp_columns = 25000;
  int max_lp_rows = 20000;
  int max_lp_nonzeros = 2000000;
  // Candidate generation only; certificates do not depend on the basis.
  bool warm_start = true;
  // Search guidance only. Even an invalid ceiling cannot invalidate a
  // returned lower bound; no incumbent-cutoff premise enters the proof.
  double search_upper_bound = std::numeric_limits<double>::infinity();
};

struct Result {
  bool valid = false;
  bool uniform_valid = false;
  int trials = 0;
  int certified_trials = 0;
  int branches = 0;
  int expected_branches = 0;
  int lp_solves = 0;
  long long simplex_iterations = 0;
  double lower_bound = 0.0;
  double uniform_lower_bound = 0.0;
  double availability_lower_bound = 0.0;
  double search_upper_bound = 0.0;
  double seconds = 0.0;
  std::vector<double> theta;
  std::string reason;
};

struct Stats : Result {
  bool enabled = false;
  bool matched = false;
  int added = 0;
  int seed_lp_solves = 0;
};

bool enabled();

// Whole-problem lower bound, also valid for integral leaders: a feasible
// weighted radial follower policy is minimized over the enlarged continuous
// leader domain. Every resource term must certify for a candidate to count.
// LP feasibility and objective values are never used as certificates.
Result compute_bound(const vector_price_bound::Data& data,
                     double wall_cap = kLpInf,
                     const Settings& settings = Settings());

// Default-off global objective row. Original columns, integrality and
// complementarity metadata are retained. A guarded continuous-leader upper
// seed may guide bisection but is not a validity assumption for this row.
Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                     double wall_cap = kLpInf,
                     const Settings& settings = Settings());

}  // namespace highs::bilevel::core::optimized_radial_bound
#endif
