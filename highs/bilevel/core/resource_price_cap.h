#ifndef HIGHS_BILEVEL_CORE_RESOURCE_PRICE_CAP_H_
#define HIGHS_BILEVEL_CORE_RESOURCE_PRICE_CAP_H_

#include <bilevel/core/vector_price_bound.h>

#include <limits>
#include <string>
#include <vector>

class Highs;
namespace highs::bilevel::core::resource_price_cap {
struct Settings {
  double time_limit = 2., lp_time_limit = 1.;
  int mode = 1;  // 0: box upper bound; 1: one packing LP supplies price guidance.
  int max_simplex_iterations = 200000;
  int max_items = 128, max_resources = 32, max_leader_budgets = 64;
};
struct Certificate {
  bool valid = false;
  // For every 0<=y<=1,Fy<=b, p'y<=upper. Arbitrary represented prices
  // are independently checked; neither LP status nor dual feasibility is proof.
  std::vector<double> prices, residual_upper;
  double upper = std::numeric_limits<double>::infinity();
  std::string reason;
};
struct Stats {
  bool enabled = false, matched = false;
  int added = 0, mode = 1, lp_solves = 0, lp_status = 0;
  int omitted_tiny = 0, unbounded_before = 0, finite_implied = 0;
  long long simplex_iterations = 0;
  double upper = std::numeric_limits<double>::infinity(), seconds = 0.;
  vector_price_bound::Data data;
  Certificate certificate;
  // Actual original resource-dual indices, kept row coefficients, and RHS.
  // finite_implied counts positive kept terms giving lambda_s<=upper/b_s;
  // this module never changes column bounds or invokes custom propagation.
  std::vector<int> original_columns;
  std::vector<double> coefficients;
  std::string source, reason;
};

bool enabled();
int guidance_mode();
// Pure upper certificate b'prices + sum max(0,p_i-(F'prices)_i), enclosed
// upward. Negative/nonfinite/malformed guidance refuses. Zero prices give
// the independently valid box upper bound. No supplied cached proof is read.
Certificate certify_upper(const vector_price_bound::Data& data,
                          const std::vector<double>& prices);
// Explicit publication boundary: internally binds raw/built/actual KKT and
// recertifies prices. Requires zero follower lower bounds and nonnegative
// omitted SD terms, so the row retains ALL optimal KKT dual selections.
Stats add_price_cut(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    const std::vector<double>& prices, double wall_cap = kLpInf,
                    const Settings& settings = Settings());
// Default off, LP-LP/native backend only. At most one original-dual row,
// one serial packing LP (<=1s/200k iterations), and a shared <=2s allowance.
// No probes, candidates, auxiliary target columns, or branching changes.
Stats add_root_cut(Highs& target, const util::InstanceData& raw,
                   const util::InstanceData& built, int first_dual_var_idx,
                   double wall_cap = kLpInf,
                   const Settings& settings = Settings());
}  // namespace highs::bilevel::core::resource_price_cap
#endif
