#ifndef HIGHS_BILEVEL_CORE_QUANTITATIVE_RECOURSE_POLICY_H_
#define HIGHS_BILEVEL_CORE_QUANTITATIVE_RECOURSE_POLICY_H_

#include <bilevel/core/vector_price_bound.h>

#include <string>
#include <vector>

namespace highs::bilevel::core::quantitative_recourse_policy {
struct Settings {
  double time_limit = 1.;
  int max_simplex_iterations = 200000;
  int max_items = 128, max_resources = 32, max_leader_budgets = 64;
  int max_terms = 33;
  // Search restriction only: affine mode uses 0<=v<=p; floor mode fixes v=0.
  bool floor_only = false;
};
struct TermProof {
  int resource = -1;  // -1 receiver-cap term; otherwise normalized resource row
  double constant_lower = 0.;
  // lambda refers to normalized leader rows, in their original row order.
  std::vector<double> h_lower, lambda;
  double bound_lower = 0.;
};
struct Certificate {
  // Exact power-of-two row normalization of the input. Entries ALREADY use
  // follower-item order; leader_column is metadata, never a row permutation.
  vector_price_bound::Data normalized_data;
  std::vector<double> leader_scale, resource_scale, leader_rhs_lower;
  std::vector<TermProof> terms;
};
struct Result {
  bool valid = false;
  int receiver = -1, terms = 0, expected_terms = 0, lp_solves = 0;
  long long simplex_iterations = 0;
  double beta = 0., violation = 0., seconds = 0.;
  std::vector<double> q, v;
  std::string reason;
  Certificate certificate;
};

// Pure supported-data primitive: the caller must supply the genuine continuous
// packing follower max{p'y: 0<=y<=a, Fy<=b}, with unit gates and zero follower
// lower bounds, and global leader domain {0<=a<=1, Wa>=W1-B}. This API does
// not detect or bind an original model, nor validate an external cached proof.
//
// No LP/environment reads/model mutation. Candidates are guidance: finite q
// and v are clipped, q_receiver=0 WLOG, q is conservatively scaled DOWN until
// resource feasible, lambda is clamped nonnegative. Rebuilds EVERY source
// branch and proves phi(a)>=beta+v'a over the global leader domain. Hence the
// inequality holds for every genuinely optimal follower response, including
// ties; it need not hold for an arbitrary feasible suboptimal follower point.
// All coordinates of a,y are finite boxed scoring guidance only. No supplied
// validity flag or cached term payload is accepted. Directed bounds are not
// rational exact arithmetic. Unsupported IEEE/normalization/overflow refuses.
Result certify(const vector_price_bound::Data& data, int receiver,
               const std::vector<double>& q, const std::vector<double>& v,
               const std::vector<std::vector<double>>& lambda,
               const std::vector<double>& a, const std::vector<double>& y,
               const Settings& settings = Settings());

// At most ONE serial native HiGHS LP, at most 1s including setup and proof,
// sharing caller wall_cap and at most 200000 iterations. Status/objective/link
// equations never certify the result. No row publication or root integration.
Result separate(const vector_price_bound::Data& data, int receiver,
                const std::vector<double>& a, const std::vector<double>& y,
                double wall_cap, const Settings& settings = Settings());
}  // namespace highs::bilevel::core::quantitative_recourse_policy
#endif
