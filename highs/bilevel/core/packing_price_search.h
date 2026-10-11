#ifndef HIGHS_BILEVEL_PACKING_PRICE_SEARCH_H
#define HIGHS_BILEVEL_PACKING_PRICE_SEARCH_H

#include <limits>
#include <string>
#include <vector>

#include <bilevel/data/instance_data.h>

namespace highs::bilevel::core::packing_price {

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

// Detect against the unpresolved instance. Original integer column types
// are accepted only if that level's integrality is explicitly relaxed.
// This gate performs exact structural comparisons, never filename matching.
bool detect(const util::InstanceData& instance, bool leader_relaxed,
            bool follower_relaxed, Data& data, std::string& refusal);

struct Options {
  double time_limit = std::numeric_limits<double>::infinity();
  double relative_gap = 1e-4;
  int threads = 1;
  int max_splits = 100000;
  int max_boxes = 50000;
};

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
  int splits = 0;
  int primal_calls = 0;
  int active_boxes = 0;
  double elapsed_seconds = 0;
  double max_lp_primal_residual = 0;
  double max_lp_dual_residual = 0;
  double max_witness_duality_gap = 0;
};

// Spatial search on follower resource prices, selected automatically by
// HiGHSBilevelSolver for supported structure. All auxiliary solves
// share one deadline. Numerical failures retain unprocessed box bounds and
// cannot result in kOptimal. Lower bounds are repaired LP-dual bounds with
// conservative floating-point guards; this is not rational arithmetic.
Result solve(const Data& data, const Options& options = Options());

}  // namespace highs::bilevel::core::packing_price
#endif
