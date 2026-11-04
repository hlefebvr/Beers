#ifndef HIGHS_BILEVEL_CORE_OTHER_RESOURCE_DENSITY_PRICE_BOUND_H_
#define HIGHS_BILEVEL_CORE_OTHER_RESOURCE_DENSITY_PRICE_BOUND_H_

#include <bilevel/core/vector_price_bound.h>

#include <limits>
#include <string>
#include <vector>

class Highs;
namespace highs::bilevel::core::other_resource_density_price_bound {
struct Settings {
  bool enabled = false;
  double time_limit = 2., lp_time_limit = .25;
  int max_items = 2000, max_resources = 32, max_leader_budgets = 64;
  int max_lp_solves = 128, max_simplex_iterations = 200000;
};
struct Certificate {
  bool valid = false;
  int resource = -1, possibly_high_items = 0;
  double cap = std::numeric_limits<double>::infinity();
  double load_upper = std::numeric_limits<double>::infinity();
  // In resource order, with the target resource's price exactly zero.
  std::vector<double> prices;
  std::string reason;
};
struct Stats {
  bool enabled = false, matched = false;
  int added = 0, lp_solves = 0, refused_guidance = 0;
  long long simplex_iterations = 0;
  double seconds = 0.;
  std::vector<int> original_columns, follower_rows;
  std::vector<double> old_caps, caps;
  std::vector<Certificate> certificates;
  std::string reason;
};

// Experimental only. Neither function changes automatic density admission.
bool enabled();
double root_time_limit();

// Every positive y at lambda_r>M has p_i>M*F_ri. Independently bounds
// target consumption on a conservative enclosure of this high set, using
// all OTHER resources and unit boxes. A strict upper below b_r certifies
// lambda_r<=M at EVERY optimal follower KKT selection and availability.
// Numerical LP status/objective is never a certificate premise.
Certificate certify(const vector_price_bound::Data& data, int resource,
                    double cap, const std::vector<double>& other_prices,
                    int max_items = 2000);

// Serial bounded LP guidance, shared wall allowance including binding/proof.
// Retains only improvements over independently certified rowwise density.
// Publication uses ordinary eager unit rows before presolve; no column
// bounds, auxiliary columns, custom propagation, incumbent or branching edits.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
}  // namespace highs::bilevel::core::other_resource_density_price_bound
#endif
