#ifndef HIGHS_BILEVEL_CORE_SLACK_CLAUSE_CGLP_H_
#define HIGHS_BILEVEL_CORE_SLACK_CLAUSE_CGLP_H_

#include <bilevel/core/conic_exchange_cuts.h>
#include <string>
#include <vector>

namespace highs::bilevel::core::slack_clause_cglp {
struct Settings {
  double time_limit = 1.;
  int max_simplex_iterations = 200000;
  int max_items = 128;
  int max_resources = 32;
  int max_leader_budgets = 64;
  int max_blockers = 8;
};
struct ProofRow {
  std::vector<int> index;
  std::vector<double> value;
  double rhs = 0.;
};
struct Certificate {
  int item_count = 0;
  // Effective repaired source, not the caller's untrusted guidance weights.
  conic_exchange_cuts::SlackCertificate source;
  // Actual represented, normalized <= rows used in the Farkas combinations.
  std::vector<ProofRow> common, branches;
  std::vector<std::vector<double>> multipliers;
};
struct CutResult {
  bool valid = false;
  // Certified GLOBAL gamma'(a,y)>=delta. a/y are in follower-item order;
  // Data.leader_rows already use that order, not raw leader-column order.
  std::vector<double> gamma;
  double delta = 0., violation = 0.;
  int terms = 0, expected_terms = 0, lp_solves = 0;
  long long simplex_iterations = 0;
  double seconds = 0.;
  std::string reason;
  // Bounded proof payload for independent zero-LP rational replay. Raw Data
  // or a hash-checked original instance is also needed to replay the source.
  Certificate certificate;
};

// No LP or environment reads. Re-certifies the source direction. Rows for
// each nonnegative multiplier vector are: leader budgets in availability
// coordinates, follower resources, n gates, lower/upper boxes interleaved
// for each of the 2n (a,y) columns, and its branch inequality last. Rows are
// normalized by the next power of two >=max(1,abs(rhs),maxabs(coeff)). The
// leader RHS is outward enlarged. Branch order: receiver cap, each donor
// in the independently re-certified source order, resource residual.
// No arbitrary supplied valid flag, floor cap or stored residual is trusted.
// Finite boxed guidance is used only for scoring; it need not satisfy P.
CutResult certify(const vector_price_bound::Data& data,
                  const conic_exchange_cuts::SlackCertificate& source,
                  const std::vector<std::vector<double>>& multipliers,
                  const std::vector<double>& availability,
                  const std::vector<double>& follower,
                  const Settings& settings = Settings());

// At most ONE serial native HiGHS CGLP, <=1s including preparation and
// certification, with a direct simplex iteration allowance. LP status and
// approximate CGLP equalities never certify the row: finite multipliers are
// clamped nonnegative then independently passed through the Farkas proof.
// Common coefficients are upper enclosures of all term coefficients;
// common RHS is a lower enclosure of every term RHS, valid on (a,y)>=0.
CutResult separate(const vector_price_bound::Data& data,
                   const conic_exchange_cuts::SlackCertificate& source,
                   const std::vector<double>& availability,
                   const std::vector<double>& follower, double wall_cap,
                   const Settings& settings = Settings());
}  // namespace highs::bilevel::core::slack_clause_cglp
#endif
