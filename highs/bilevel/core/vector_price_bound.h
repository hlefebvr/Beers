#ifndef HIGHS_BILEVEL_VECTOR_PRICE_BOUND_H
#define HIGHS_BILEVEL_VECTOR_PRICE_BOUND_H

#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <bilevel/data/instance_data.h>
#include "lp_iface/LpSolverTypes.h"

class Highs;
namespace highs::bilevel { class BilevelHeuristic; }

namespace highs::bilevel::core::vector_price_bound {

struct Entry {
  int column = 0;
  double value = 0;
};
using Row = std::vector<Entry>;

// min_x max_y p'y, Lx <= d, Fy <= b, 0 <= x,y <= 1,
// x_j + y_j <= 1. Columns in these rows use follower-item order.
struct Data {
  int item_count = 0;
  std::vector<Row> leader_rows;
  std::vector<Row> follower_rows;
  std::vector<double> d, b, p;
  // Item j's leader column in InstanceData. Empty means identity ordering
  // for directly constructed Data. Returned x uses original leader order.
  std::vector<int> leader_column;
  // Original local follower-row indices, for consumers building a KKT
  // model. Empty for directly constructed spatial-search Data.
  std::vector<int> follower_row, cap_row;
};

// Bounded root preparation; this returns a continuous-relaxation objective
// certificate, never an alternative-follower feasibility certificate.
struct Settings {
  double time_limit = 10.0;
  double relative_gap = 1e-4;
  bool compact_relaxation = false;
  // add_root_bound only: retry an original auxiliary numerical failure with
  // a fresh compact cover, sharing the initial wall allowance. Zero is off;
  // 1..10 selects cumulative work ceilings as multiples of default Settings.
  // Resolved only by the automatic four-resource KKT policy by default.
  int compact_fallback_work_scale = 0;
  // Competitive-simplex item planes, rebuilt for each covered price box.
  // Requires compact_relaxation; never supplies a main-MIP upper bound.
  bool simplex_mixing = false;
  // Resolved KKT policy; direct callers retain legacy environment activation.
  bool activation_override = false;
  bool activate_row = false;
  bool activate_primal = false;
  int threads = 1;
  int max_splits = 10000;
  int max_boxes = 5000;
  int max_items = 2000;
  int max_resources = 64;
  int max_leader_budgets = 64;
  int max_lp_solves = 20000;
  int max_simplex_iterations = 2000000;
};

bool detect(const util::InstanceData& instance, Data& data, std::string& refusal,
            const Settings& settings = Settings());

// Density-only structural entry: same canonical checks, admitting one
// resource, capped at 2000 items / 32 resources / 64 leader budgets.
// Other consumers retain detect()'s minimum of two resources.
bool detect_density_packing(const util::InstanceData& instance, Data& data,
                            std::string& refusal, const Settings& settings);

enum class Status {
  kUnsupported,
  kOptimal,
  kTimeLimit,
  kSearchLimit,
  kNumerical
};

struct Result {
  Status status = Status::kUnsupported;
  std::string message;
  double lower_bound = 0;
  double upper_bound = std::numeric_limits<double>::infinity();
  // Upper bound is a feasible follower-dual value, not merely p'y.
  double primal_objective = std::numeric_limits<double>::infinity();
  bool has_incumbent = false;
  std::vector<double> x, y, pi, q;
  int price_dimensions = 0;
  int lp_solves = 0;
  long long simplex_iterations = 0;
  int splits = 0;
  int primal_calls = 0;
  int active_boxes = 0;
  int relaxation_columns = 0;
  int relaxation_rows = 0;
  int mixing_rows = 0;
  long long mixing_rows_generated = 0;
  int mixing_boxes_skipped = 0;
  double elapsed_seconds = 0;
  double max_lp_primal_residual = 0;
  double max_lp_dual_residual = 0;
  double max_witness_duality_gap = 0;
  // Distinguishes actual auxiliary solve/status/residual failures from other
  // numerical certificate refusals. Only the former admit compact retry.
  bool auxiliary_failure = false;
};

// Bounded spatial search on follower resource prices for supported structure.
// All auxiliary solves
// share one deadline. Numerical failures retain unprocessed box bounds and
// cannot result in kOptimal. Lower bounds are repaired LP-dual bounds with
// conservative floating-point guards; this is not rational arithmetic.
Result compute_bound(const Data& data, const Settings& settings = Settings());

// Combine independently certified complete covers of the SAME Data: retain
// the stronger global lower bound and the best feasible upper/witness. This
// performs no proof validation; callers must use genuine compute_bound results.
Result combine_independent_covers(const Result& first, const Result& second);

struct Stats {
  bool enabled = false;
  bool matched = false;
  int added = 0;
  int price_dimensions = 0;
  int lp_solves = 0;
  int splits = 0;
  bool compact_relaxation = false;
  bool compact_retry = false;
  bool simplex_mixing = false;
  int relaxation_columns = 0;
  int relaxation_rows = 0;
  int mixing_rows = 0;
  long long mixing_rows_generated = 0;
  int mixing_boxes_skipped = 0;
  double certified_lower_bound = 0.0;
  double search_upper_bound = std::numeric_limits<double>::infinity();
  // Diagnostic signature of the owned search x/y, independent of whether
  // primal submission is enabled. Not a feasibility certificate.
  std::string witness_fingerprint = "none";
  double seconds = 0.0;
  std::string reason;
  // Candidate only: the normal bilevel heuristic sink must complete and
  // certify this point before it can become a main-search incumbent.
  bool has_primal = false;
  std::vector<double> x, y;
};

// Unset: automatically enable only a strict two-follower-resource match.
// HBS_VECTOR_PRICE_BOUND=0 disables; =1 enables the broader supported
// multi-resource research class. Uses the shared boolean environment parser.
bool enabled_for(const util::InstanceData& raw);

// Default-off research delivery of the search's cached primal witness.
// Independent of the objective-row gate, allowing a primal-only ablation.
bool primal_enabled();

// Root preparation budget from HBS_VECTOR_PRICE_SECONDS: default 10 s,
// finite nonnegative values capped at 60 s. Invalid values keep 10 s.
// compute_bound itself remains controlled solely by its explicit Settings.
double root_time_limit();
// Bounded research effort multiplier; only KKT applies it to defaults.
int root_work_scale();

// Default-off compact price-box LP for root experiments. Direct
// compute_bound/add_root_bound callers select via explicit Settings.
bool compact_enabled();
// Default-off child of the compact root search; direct callers use Settings.
bool simplex_mixing_enabled();

// Root-first, one-shot submission through the ordinary certification sink.
// Returns nullptr when the search did not retain a finite candidate.
std::shared_ptr<BilevelHeuristic> make_primal_heuristic(const Stats& stats);

// The root cut is global and remains valid at all descendants. Retains
// target types and complementarity indices; activation follows enabled_for.
Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                     double wall_cap = kLpInf,
                     const Settings& settings = Settings());

}  // namespace highs::bilevel::core::vector_price_bound
#endif
