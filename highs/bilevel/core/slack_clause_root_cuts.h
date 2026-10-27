#ifndef HIGHS_BILEVEL_CORE_SLACK_CLAUSE_ROOT_CUTS_H_
#define HIGHS_BILEVEL_CORE_SLACK_CLAUSE_ROOT_CUTS_H_
#include <bilevel/core/conic_exchange_cuts.h>
#include <bilevel/core/slack_clause_cglp.h>
#include <limits>
#include <string>
#include <vector>
class Highs;
namespace highs::bilevel::core::slack_clause_root_cuts {
struct Settings {
  double time_limit=10., probe_time_limit=.5, cglp_time_limit=1.;
  int max_cglps=3, max_rows=3, max_selectors=100;
  int max_clauses=100, max_candidates=10000, max_blockers=8;
  int max_items=128, max_resources=32, max_leader_budgets=64;
  long long max_simplex_iterations=200000;
};
struct PublishedCut {
  slack_clause_cglp::CutResult proof;
  std::vector<int> original_columns;
  std::vector<double> coefficients;
  double lower=0.;
};
struct Stats {
  bool enabled=false, matched=false;
  int added=0, row_limit=0, selectors=0, algebra_candidates=0, clauses=0;
  int probes=0, captures=0, final_capture=0, native_status=0;
  int cglp_calls=0, cglp_solves=0, certified_terms=0, expected_terms=0;
  long long simplex_iterations=0, native_iterations=0;
  double native_seconds=0., native_requested_seconds=0., discovery_seconds=0.;
  double first_probe_objective=std::numeric_limits<double>::quiet_NaN();
  double last_probe_objective=std::numeric_limits<double>::quiet_NaN();
  double last_violation=0., seconds=0.;
  std::string reason;
  // At most3 actual payloads, including mathematical certificate and final
  // mapped row after tiny compensation. No logging/dump side effect.
  std::vector<PublishedCut> published;
};
bool enabled();
int root_row_limit();
// Explicit one-clause proof boundary, independent of environment. Internally
// detects/binds canonical raw KKT data, re-certifies the source and recomputes
// the mathematical CGLP certificate before publishing. Supplied points and
// cached source valid flags are guidance only. No probe or base row is added.
Stats add_clause_cut(Highs& target,const util::InstanceData& raw,
    const util::InstanceData& built,int first_dual_var_idx,
    const conic_exchange_cuts::SlackCertificate& source,
    const std::vector<double>& availability,const std::vector<double>& follower,
    double wall_cap=kLpInf,const Settings& settings=Settings());
// Default-off LP-LP first version. Only newly certified primal CGLP rows are
// published: no unit/slack/rank/radial base rows or auxiliary columns. All
// native probes, selector LPs, mining, CGLPs, certificates and delivery share
// 10s. Direct LPs share200k iterations; native work is separately reported.
Stats add_root_cuts(Highs& target,const util::InstanceData& raw,
    const util::InstanceData& built,int first_dual_var_idx,
    double wall_cap=kLpInf,const Settings& settings=Settings());
}
#endif
