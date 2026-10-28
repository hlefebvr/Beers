#ifndef HIGHS_BILEVEL_CORE_RESOURCE_PRICE_COVER_PAIRS_H_
#define HIGHS_BILEVEL_CORE_RESOURCE_PRICE_COVER_PAIRS_H_

#include <bilevel/core/density_resource_price_bound.h>

#include <limits>
#include <string>
#include <vector>

class Highs;
namespace highs::bilevel::core::resource_price_cover_pairs {
struct Settings {
  // Source-only explicit opt-in; no environment gate or solver registration.
  bool enabled = false;
  int max_rows = 15;
  int max_items = 128, max_resources = 32, max_leader_budgets = 64;
};
struct PairCertificate {
  bool valid = false;
  int anchor = -1, other = -1, covered_items = 0;
  double anchor_cap = 0., other_cap = 0., threshold = 0.;
  double anchor_coefficient = 0., other_coefficient = 0.;
  double outside_load_upper = std::numeric_limits<double>::infinity();
  std::string reason;
};
struct Selection {
  bool valid = false;
  int certified_pairs = 0, refused_pairs = 0, deduplicated = 0;
  density_resource_price_bound::Certificate density;
  std::vector<PairCertificate> pairs;
  std::string reason;
};
struct PublishedRow {
  int anchor = -1, other = -1;
  // Actual original KKT indices, sorted, after safe tiny-term omission.
  std::vector<int> columns;
  std::vector<double> coefficients;
};
struct Stats {
  bool enabled = false, matched = false;
  int added = 0, omitted_tiny = 0, refused_backend = 0;
  Selection selection;
  std::vector<PublishedRow> rows;
  std::string reason;
};

// Known disjunctive convexification/KKT implication, no novelty claim.
// Let Mr,Ms be independently certified density caps, Ts>=Ms>0, Mr>0.
// With dr<=1/Mr, ds<=1/Ts and J satisfying F_ri>=p_i*dr and
// F_si>=p_i*ds, sum_{i outside J} F_ri < b_r proves
//       dr*lambda_r + ds*lambda_s <= 1
// for EVERY optimal KKT dual selection and every unit-box availability.
// If lambda_r=0, ds*Ms<=1 proves the row. Otherwise resource r binds;
// violating the row makes y_i=0 on J by nonnegative stationarity and
// actual lower-bound complementarity, contradicting that strict load test.
// Recomputes density caps internally; no caller-supplied cached proof.
PairCertificate certify_pair(const vector_price_bound::Data& data,
                             int anchor, int other, double threshold);
// Pure deterministic selection: least certified Ts for each ordered pair,
// then minimum Ts/Ms per anchor, original-row tie break, identical normalized
// row deduplication, and at most min(15,max_rows) retained rows.
Selection select(const vector_price_bound::Data& data,
                 const Settings& settings = Settings());
// Rebinds raw/built/actual KKT, selects/rechecks, then adds ordinary eager
// rows. Nonnegative lambdas allow dropping positive tiny LHS terms safely.
// No bound setters, auxiliary solves, candidates, probes, or branching work.
// Source-only and unregistered; disabled by default through Settings.
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first_dual_var_idx,
                    const Settings& settings = Settings());
}  // namespace highs::bilevel::core::resource_price_cover_pairs
#endif
