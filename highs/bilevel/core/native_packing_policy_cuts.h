#ifndef HIGHS_BILEVEL_CORE_NATIVE_PACKING_POLICY_CUTS_H_
#define HIGHS_BILEVEL_CORE_NATIVE_PACKING_POLICY_CUTS_H_
#include <bilevel/core/vector_price_bound.h>
#include <limits>
#include <string>
#include <vector>
class Highs;
namespace highs::bilevel::core::native_packing_policy_cuts {
struct Settings {
  double time_limit=10., probe_time_limit=.5, policy_time_limit=1.;
  int max_rows=1, max_items=128, max_resources=32, max_leader_budgets=64;
  long long max_simplex_iterations=200000;
};
struct Certificate {
  bool valid=false;
  // Independently feasible represented q: Fq<=b,0<=q<=1. For every
  // availability a in the unit box, q*a is a feasible follower response.
  std::vector<double> q, availability;
  int nonzeros=0;
  bool rescaled=false;
  std::string reason;
};
struct PublishedCut {
  Certificate certificate;
  // Captured source point in follower order, retained separately from the
  // represented p_i*q_i coefficients in certificate.availability.
  std::vector<double> source_availability, source_follower;
  std::vector<int> original_columns;
  std::vector<double> coefficients;
  double lower=0.;
};
struct Stats {
  bool enabled=false, matched=false;
  int added=0, row_limit=0, direct_lps=0, probes=0, captures=0, final_capture=0, native_status=0;
  int source_nonzeros=0;
  long long simplex_iterations=0, native_iterations=0;
  double native_seconds=0., native_requested_seconds=0., seconds=0., last_violation=0.;
  double first_probe_objective=std::numeric_limits<double>::quiet_NaN();
  double last_probe_objective=std::numeric_limits<double>::quiet_NaN();
  // Retain canonical raw packing data and <=3 feasible policy/actual-row
  // payloads for later independent rational replay. No dumping side effect.
  vector_price_bound::Data data;
  std::vector<PublishedCut> published;
  std::string reason;
};
bool enabled();
int root_row_limit();
// Pure arithmetic; no LP, environment read or cached-valid input. Finite
// nonnegative guidance is scaled downward and resource feasibility is
// independently checked outward. availability_i is DOWN(p_i*q_i).
Certificate certify_policy(const vector_price_bound::Data& data,
                           const std::vector<double>& candidate_q);
// Deterministic explicit proof boundary: internally detects and strictly
// binds original KKT, then re-certifies q before publishing one row.
Stats add_policy_cut(Highs& target,const util::InstanceData& raw,
    const util::InstanceData& built,int first_dual_var_idx,
    const std::vector<double>& q,const std::vector<double>& availability,
    const std::vector<double>& follower,double wall_cap=kLpInf,
    const Settings& settings=Settings());
// Default-off, native-backend LP-LP root control. <=3 diagonal LPs/rows,
// <=4 native FIRST captures, shared10s and200k direct simplex iterations.
Stats add_root_cuts(Highs& target,const util::InstanceData& raw,
    const util::InstanceData& built,int first_dual_var_idx,
    double wall_cap=kLpInf,const Settings& settings=Settings());
}
#endif
