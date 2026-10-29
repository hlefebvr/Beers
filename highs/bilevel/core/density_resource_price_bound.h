#ifndef HIGHS_BILEVEL_CORE_DENSITY_RESOURCE_PRICE_BOUND_H_
#define HIGHS_BILEVEL_CORE_DENSITY_RESOURCE_PRICE_BOUND_H_

#include <bilevel/core/vector_price_bound.h>

#include <limits>
#include <string>
#include <vector>

class Highs;
namespace highs::bilevel::core::density_resource_price_bound {
struct Settings {
  // Explicit opt-in for direct calls; KKT resolves the activation mode.
  bool enabled = false;
  int minimum_resources = 1;  // KKT automatic mode requires three.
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

// Unset/empty/auto: automatic for a strict canonical packing match with at
// least three resources and at most 128 items. Force admits one resource
// and at most 2000 items. Shared boolean off/on words select off/force.
enum class Activation { kOff, kAutomatic, kForce };
Activation activation();
bool enabled();
// Raw structural prefilter for retaining original data before presolve.
// Publication still performs its own single raw/built/actual KKT binding.
// Force retains the original data even for a later visible refusal.
bool enabled_for(const util::InstanceData& raw, bool lp_lp = true);

// Ioslovich and Gutman, Algorithmic Operations Research 3 (2008), 51--58,
// Section 2, Theorem 1 / equations (8)--(9), specialized to unit gates.
// For nonnegative packing with 0<=y<=a<=1 and actual lower bounds zero,
// sum_{i:p_i>M*F_ri} F_ri < b_r implies lambda_r<=M for EVERY optimal KKT
// dual selection and every availability a. Zero capacities refuse.
// This pure helper validates the represented data and independently checks
// the strict certificate; ratios/order only generate candidate caps.
Certificate certify(const vector_price_bound::Data& data);
// Explicit larger allowance, 1..2000. The compatibility entry above remains
// limited to 128 items, including callers from experimental pair modules.
Certificate certify(const vector_price_bound::Data& data, int max_items);

// Rebinds raw/built/actual original KKT internally, then recertifies. No
// cached proof input, solves, column-bound changes, or custom propagation.
// Adds one eager ordinary row per resource; ordinary presolve remaps rows.
// Direct calls default off through Settings; KKT resolves activation().
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    const Settings& settings = Settings());
}  // namespace highs::bilevel::core::density_resource_price_bound
#endif
