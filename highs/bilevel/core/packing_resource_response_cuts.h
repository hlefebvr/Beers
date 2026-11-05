#ifndef HIGHS_BILEVEL_CORE_PACKING_RESOURCE_RESPONSE_CUTS_H_
#define HIGHS_BILEVEL_CORE_PACKING_RESOURCE_RESPONSE_CUTS_H_

#include <bilevel/core/density_resource_price_bound.h>

#include <string>
#include <vector>

class Highs;
namespace highs::bilevel::core::packing_resource_response_cuts {
struct Settings {
  bool enabled = false;
  double time_limit = 2.;
  int max_items = 2000, max_resources = 32, max_leader_budgets = 64;
};
struct ItemCertificate {
  int item = -1;
  bool active = false;
  double resource_box_upper = 0., resource_upper = 0., support_price = 0.;
  double response_coefficient = 0., rhs = 0.;
};
struct Certificate {
  bool valid = false;
  double profit_box_upper = 0., profit_upper = 0.;
  std::vector<double> profit_prices;
  density_resource_price_bound::Certificate density;
  std::vector<ItemCertificate> items;
  std::string reason;
};
struct PublishedRow {
  int item = -1, follower_column = -1;
  std::vector<int> columns;
  std::vector<double> coefficients;
  double rhs = 0.;
};
struct Stats {
  bool enabled = false, matched = false;
  int added = 0, omitted_tiny = 0;
  double seconds = 0.;
  Certificate certificate;
  std::vector<int> resource_columns;
  std::vector<PublishedRow> rows;
  std::string reason;
};

// Default-off global KKT rows; no auxiliary LP or native branching work.
bool enabled();

// Independently recomputes rowwise ALL-KKT resource caps M. For item i,
// S_i=sum F_si*lambda_s and U_i an independent upper on S_i. Start with
// sum F_si*M_s and tighten using the ALL-KKT aggregate b'lambda<=p'y
// <=Q, where Q starts at P=sum p_i and is independently tightened by
// weak-dual full-box profit certificates from single-cap and fixed average
// price guidance. Any theta>=0 certifies
// U_i(theta)=theta*Q+sum M_s*max(0,F_si-theta*b_s).
// Outward arithmetic certifies arbitrary represented theta guidance;
// rounded F_si/b_s breakpoints only choose candidates. Positive follower y_i
// implies S_i<=p_i by lower complementarity and stationarity; zero y_i
// implies S_i<=U_i. Thus S_i+B_i*y_i<=R_i for B_i>=0 and
// R_i>=max(U_i,p_i+B_i), provided the genuine gate gives y_i<=1.
// B_i encloses max(0,U_i-p_i) upward; R_i is independently rounded upward.
// Rows with U_i<=p_i are redundant and remain inactive.
Certificate certify(const vector_price_bound::Data& data, int max_items = 2000);

// Rebinds raw/built/actual KKT internally. Publishes at most one eager
// all-resource row per item before presolve, with staged actual-row checks.
// Positive tiny terms may be dropped only in the weakening direction.
// No column bounds, leader rows, incumbent, custom propagation, or probes.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    double wall_cap = kLpInf,
                    const Settings& settings = Settings());
}  // namespace highs::bilevel::core::packing_resource_response_cuts
#endif
