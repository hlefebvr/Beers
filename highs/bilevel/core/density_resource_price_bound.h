#ifndef HIGHS_BILEVEL_CORE_DENSITY_RESOURCE_PRICE_BOUND_H_
#define HIGHS_BILEVEL_CORE_DENSITY_RESOURCE_PRICE_BOUND_H_

#include <bilevel/core/vector_price_bound.h>

#include <limits>
#include <string>
#include <vector>

class Highs;
namespace highs::bilevel::core::density_resource_price_bound {
struct Settings {
  // Explicit opt-in only. No environment option or solver registration here.
  bool enabled = false;
  int max_items = 128, max_resources = 32, max_leader_budgets = 64;
};
struct RowCertificate {
  double cap = std::numeric_limits<double>::infinity();
  // Encloses sum F_ri over every possibly strict-high item p_i > cap*F_ri.
  // Validity requires this represented upper to be STRICTLY below b_r.
  double high_load_upper = std::numeric_limits<double>::infinity();
  int possibly_high_items = 0;
};
struct Certificate {
  bool valid = false;
  std::vector<RowCertificate> resources;
  std::string reason;
};
struct Stats {
  bool enabled = false, matched = false;
  int added = 0, finite_caps = 0, unbounded_before = 0;
  Certificate certificate;
  // Parallel arrays in detected resource order, with actual original KKT
  // columns and follower-local row indices. Publication adds
  // lambda[column]<=caps[r], coefficient one.
  std::vector<int> original_columns, follower_rows;
  std::vector<double> caps, capacities;
  std::string reason;
};

// Default-off HBS_DENSITY_RESOURCE_PRICE_BOUND gate.
bool enabled();

// Ioslovich and Gutman, Algorithmic Operations Research 3 (2008), 51--58,
// Section 2, Theorem 1 / equations (8)--(9), specialized to unit gates.
// For nonnegative packing with 0<=y<=a<=1 and actual lower bounds zero,
// sum_{i:p_i>M*F_ri} F_ri < b_r implies lambda_r<=M for EVERY optimal KKT
// dual selection and every availability a. Zero capacities refuse.
// This pure helper validates the represented data and independently checks
// the strict certificate; ratios/order only generate candidate caps.
Certificate certify(const vector_price_bound::Data& data);

// Rebinds raw/built/actual original KKT internally, then recertifies. No
// cached proof input, solves, column-bound changes, or custom propagation.
// Adds one eager ordinary row per resource; ordinary presolve remaps rows.
// Default off through explicit Settings; no solver integration is registered.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    const Settings& settings = Settings());
}  // namespace highs::bilevel::core::density_resource_price_bound
#endif
