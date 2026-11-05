#include <bilevel/core/vector_price_bound.h>

#include <Highs.h>
#include <bilevel/core/bilevel_heuristic.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include "mip/HighsAuxiliarySolve.h"
#include <cfenv>
#include <iostream>
#include <bilevel/data/highs_model_ops.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <map>
#include <queue>
#include <sstream>
#include <utility>

namespace highs::bilevel::core::vector_price_bound {
namespace {

using Clock = std::chrono::steady_clock;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr double eps = std::numeric_limits<double>::epsilon();

std::string witness_fingerprint(const std::vector<double>& x,
                                const std::vector<double>& y) {
  // FNV-1a over length-delimited IEEE bits, in explicit low-byte-first
  // order. This observes the owned search result without changing it.
  static_assert(sizeof(double) == sizeof(std::uint64_t),
                "witness signatures require 64-bit doubles");
  std::uint64_t hash = UINT64_C(14695981039346656037);
  auto mix = [&](std::uint64_t bits) {
    for (int i = 0; i < 8; ++i) {
      hash ^= bits & UINT64_C(255);
      hash *= UINT64_C(1099511628211);
      bits >>= 8;
    }
  };
  for (const auto* values : {&x, &y}) {
    mix(static_cast<std::uint64_t>(values->size()));
    for (double value : *values) {
      std::uint64_t bits;
      std::memcpy(&bits, &value, sizeof(bits));
      mix(bits);
    }
  }
  std::ostringstream result;
  result << std::hex << std::setfill('0') << std::setw(16) << hash;
  return result.str();
}

long double arithmetic_guard(long double magnitude, size_t operations) {
  // Account for both long-double accumulation and the final conversion.
  // The operation count matters on platforms where long double == double.
  const long double coefficient = 128 * (long double)eps +
      8 * (long double)std::numeric_limits<long double>::epsilon() * operations;
  return coefficient * std::max(1.0L, magnitude);
}

double down(long double value) {
  return std::nextafter(static_cast<double>(value), -inf);
}
double up(long double value) {
  return std::nextafter(static_cast<double>(value), inf);
}
double dot(const Row& row, const std::vector<double>& v) {
  long double value = 0;
  for (const auto& e : row) value += (long double)e.value * v[e.column];
  return static_cast<double>(value);
}
bool finite_positive(double value) {
  return std::isfinite(value) && value > 0;
}

bool validate(const Data& d, std::string& why) {
  const int n = d.item_count;
  if (n <= 0 || n > (std::numeric_limits<int>::max() - 1) / 5 ||
      d.p.size() != size_t(n) || d.d.size() != d.leader_rows.size() ||
      d.b.size() != d.follower_rows.size() || d.follower_rows.empty()) {
    why = "inconsistent packing dimensions or no follower resource row";
    return false;
  }
  if (!d.leader_column.empty()) {
    if (d.leader_column.size() != size_t(n)) {
      why = "inconsistent leader column mapping";
      return false;
    }
    std::vector<bool> seen(n, false);
    for (int j : d.leader_column) {
      if (j < 0 || j >= n || seen[j]) {
        why = "leader column mapping is not a bijection";
        return false;
      }
      seen[j] = true;
    }
  }
  for (double p : d.p) if (!finite_positive(p)) {
    why = "profits must be finite and strictly positive";
    return false;
  }
  for (double b : d.b) if (!finite_positive(b)) {
    why = "follower resource capacities must be finite and positive";
    return false;
  }
  for (double b : d.d) if (!finite_positive(b)) {
    why = "leader resource capacities must be finite and positive";
    return false;
  }
  for (const auto* rows : {&d.leader_rows, &d.follower_rows})
    for (const auto& row : *rows) {
      if (row.empty()) {
        why = "empty resource row";
        return false;
      }
      int previous = -1;
      for (const auto& e : row) {
        if (e.column <= previous || e.column < 0 || e.column >= n ||
            !finite_positive(e.value)) {
          why = "resource coefficients must be positive, finite and sorted";
          return false;
        }
        previous = e.column;
      }
    }
  return true;
}

// All index checks are performed before looking up an instance coefficient.
bool matrix_rows(const util::SparseMatrix& matrix, int first_row, int count,
                 int first_col, int cols,
                 std::vector<std::map<int, double>>& rows) {
  rows.resize(count);
  for (int i = 0; i < matrix.num_nonzeros(); ++i) {
    const int r = matrix.row(i) - first_row;
    const int c = matrix.col(i) - first_col;
    const double v = matrix.value(i);
    if (r < 0 || r >= count || c < 0 || c >= cols || !std::isfinite(v))
      return false;
    if (v == 0.0) continue;
    if (!rows[r].emplace(c, v).second) return false;
  }
  for (auto& row : rows)
    for (auto it = row.begin(); it != row.end();)
      if (it->second == 0) it = row.erase(it); else ++it;
  return true;
}
bool dense_vector(const util::SparseVector& sparse, int first, int count,
                  std::vector<double>& v) {
  v.assign(count, 0);
  std::vector<char> seen(count, 0);
  for (int i = 0; i < sparse.num_nonzeros(); ++i) {
    const int j = sparse.index(i) - first;
    if (j < 0 || j >= count || !std::isfinite(sparse.value(i))) return false;
    if (sparse.value(i) == 0.0) continue;
    if (seen[j]) return false;
    seen[j] = 1;
    v[j] = sparse.value(i);
  }
  return true;
}
bool zero_matrix(const util::SparseMatrix& matrix) {
  for (double value : matrix.values()) if (value != 0) return false;
  return true;
}
bool zero_vector(const util::SparseVector& vector) {
  for (double value : vector.values()) if (value != 0) return false;
  return true;
}

struct Failure { Status status; std::string message; };

void add_row(HighsLp& lp, const Row& entries, double lower, double upper) {
  for (const auto& e : entries) {
    lp.a_matrix_.index_.push_back(e.column);
    lp.a_matrix_.value_.push_back(e.value);
  }
  lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  lp.row_lower_.push_back(lower);
  lp.row_upper_.push_back(upper);
  ++lp.num_row_;
}
HighsLp model(int columns) {
  HighsLp lp;
  lp.num_col_ = columns;
  lp.col_cost_.assign(columns, 0);
  lp.col_lower_.assign(columns, 0);
  lp.col_upper_.assign(columns, 1);
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_.assign(1, 0);
  return lp;
}

struct Box {
  double bound = 0;
  std::uint64_t serial = 0;
  std::vector<double> lo, hi, solution;
};
struct Later {
  bool operator()(const Box& a, const Box& b) const {
    return a.bound != b.bound ? a.bound > b.bound : a.serial > b.serial;
  }
};

class Search {
 public:
  Search(const Data& data, const Settings& options)
      : d(data), o(options), n(d.item_count), k(d.b.size()), start(Clock::now()) {
    r.price_dimensions = k;
    configure(leader);
    configure(follower);
    configure(relaxation);
    indices.resize(n);
    for (int j = 0; j < n; ++j) indices[j] = j;
    zeros.assign(n, 0);
    leader_lp = model(n);
    for (size_t i = 0; i < d.leader_rows.size(); ++i)
      add_row(leader_lp, d.leader_rows[i], -kHighsInf, d.d[i]);
    follower_lp = model(n);
    follower_lp.sense_ = ObjSense::kMaximize;
    follower_lp.col_cost_ = d.p;
    for (int i = 0; i < k; ++i)
      add_row(follower_lp, d.follower_rows[i], -kHighsInf, d.b[i]);
    check(leader.passModel(leader_lp), "leader model");
    check(follower.passModel(follower_lp), "follower model");
    build_relaxation();
    // A completely independent safe initial upper bound: x=0, pi=0, q=p.
    // It is a value bound, not an optimal follower witness.
    long double upper = 0;
    for (double p : d.p) upper += p;
    r.upper_bound = up(upper + arithmetic_guard(std::abs(upper), n));
  }

  Result run() {
    try {
      std::vector<double> initial_x(n, 0);
      evaluate(initial_x);
      std::vector<double> cap(k);
      for (int i = 0; i < k; ++i) {
        cap[i] = up((long double)r.upper_bound / d.b[i]);
        if (!std::isfinite(cap[i]) || cap[i] >= kHighsInf / 10)
          fail(Status::kNumerical, "resource price cap is not numerically finite");
      }
      Box root;
      root.lo.assign(k, 0);
      root.hi = cap;
      solve_box(root);
      root_bound = root.bound;
      evaluate(leader_point(root.solution));
      alternate(prices(root.solution), 12);
      alternate(std::vector<double>(k, 0), 6);
      std::vector<double> middle = cap;
      for (double& v : middle) v /= 2;
      alternate(middle, 6);
      for (int i = 0; i < k; ++i)
        cap[i] = std::min(cap[i], up((long double)r.upper_bound / d.b[i]));
      root.hi = cap;
      solve_box(root);
      root.bound = std::max(root.bound, root_bound);
      root_bound = root.bound;
      boxes.push(std::move(root));
      while (true) {
        const double bound = lower_bound();
        if (r.has_incumbent && r.upper_bound - bound <= tolerance()) {
          r.status = Status::kOptimal;
          r.message = "resource price gap closed";
          break;
        }
        require_time();
        if (r.splits >= o.max_splits || int(boxes.size()) >= o.max_boxes) {
          r.status = Status::kSearchLimit;
          r.message = "resource price search limit reached";
          break;
        }
        if (boxes.empty())
          fail(Status::kNumerical, "no active boxes but gap remains open");
        Box parent = boxes.top();
        boxes.pop();
        pending_bound = parent.bound;
        if (parent.bound >= r.upper_bound - tolerance()) {
          pruned_bound = std::min(pruned_bound, parent.bound);
          pending_bound = inf;
          continue;
        }
        if (r.splits % 32 == 0) {
          evaluate(leader_point(parent.solution));
          alternate(prices(parent.solution), 3);
          if (parent.bound >= r.upper_bound - tolerance()) {
            pruned_bound = std::min(pruned_bound, parent.bound);
            pending_bound = inf;
            continue;
          }
        }
        const int dimension = split_dimension(parent, cap);
        const double width = parent.hi[dimension] - parent.lo[dimension];
        double split = parent.solution[n + dimension];
        if (split <= parent.lo[dimension] + 0.1 * width ||
            split >= parent.hi[dimension] - 0.1 * width)
          split = parent.lo[dimension] + width / 2;
        if (!(split > parent.lo[dimension] && split < parent.hi[dimension]))
          fail(Status::kNumerical, "price box cannot be subdivided further");
        for (int side = 0; side < 2; ++side) {
          Box child;
          child.lo = parent.lo;
          child.hi = parent.hi;
          if (side == 0) child.hi[dimension] = split;
          else child.lo[dimension] = split;
          solve_box(child);
          child.bound = std::max(child.bound, parent.bound);
          child.serial = ++serial;
          if (child.bound >= r.upper_bound - tolerance())
            pruned_bound = std::min(pruned_bound, child.bound);
          else boxes.push(std::move(child));
        }
        // Both children have valid bounds before the parent's coverage is
        // released. A failed second child leaves pending_bound intact.
        pending_bound = inf;
        ++r.splits;
      }
    } catch (const Failure& failure) {
      r.status = failure.status;
      r.message = failure.message;
    }
    r.lower_bound = lower_bound();
    r.active_boxes = boxes.size() + (std::isfinite(pending_bound) ? 1 : 0);
    r.elapsed_seconds = elapsed();
    return r;
  }

 private:
  const Data& d;
  const Settings& o;
  const int n, k;
  Clock::time_point start;
  Result r;
  Highs leader, follower, relaxation;
  HighsLp leader_lp, follower_lp, box_lp;
  HighsBasis previous_basis;
  std::vector<HighsInt> indices;
  std::vector<double> zeros;
  std::vector<int> mc_position, mc_row;
  struct MixingPlane {
    int item, row;
    HighsInt position;
    double tau;
  };
  std::vector<MixingPlane> mixing_planes;
  std::vector<std::vector<double>> mixing_resource;
  int simplex_row = -1;
  std::priority_queue<Box, std::vector<Box>, Later> boxes;
  std::uint64_t serial = 0;
  double root_bound = 0, pending_bound = inf, pruned_bound = inf;
  double last_candidate_upper = inf;

  [[noreturn]] void fail(Status status, const std::string& message) const {
    throw Failure{status, message};
  }
  void check(HighsStatus status, const std::string& action) const {
    if (status == HighsStatus::kError)
      fail(Status::kNumerical, "HiGHS rejected " + action);
  }
  void configure(Highs& h) {
    check(h.setOptionValue("output_flag", false), "output option");
    check(h.setOptionValue("threads", o.threads), "thread option");
    check(h.setOptionValue("solver", "simplex"), "simplex option");
    check(h.setOptionValue("primal_feasibility_tolerance", 1e-8), "primal tolerance");
    check(h.setOptionValue("dual_feasibility_tolerance", 1e-8), "dual tolerance");
    check(h.setOptionValue("small_matrix_value", 1e-12), "matrix threshold");
  }
  double elapsed() const {
    return std::chrono::duration<double>(Clock::now() - start).count();
  }
  void require_time() const {
    if (r.lp_solves >= o.max_lp_solves || r.simplex_iterations >= o.max_simplex_iterations)
      fail(Status::kSearchLimit, "auxiliary LP work allowance reached");
    if (elapsed() >= o.time_limit)
      fail(Status::kTimeLimit, "resource price time limit reached");
  }
  void run_lp(Highs& h) {
    require_time();
    const double remaining = o.time_limit - elapsed();
    // HiGHS timers accumulate over repeated run() calls.
    const double limit = std::isfinite(remaining)
                             ? h.getRunTime() + std::max(0.0, remaining)
                             : kHighsInf;
    check(h.setOptionValue("time_limit", limit), "auxiliary time limit");
    // Match the calling thread's scheduler while keeping each LP serial.
    check(h.setOptionValue("threads", auxiliarySolveThreads()), "auxiliary threads");
    check(h.setOptionValue("parallel", "off"), "auxiliary serial mode");
    check(h.setOptionValue("simplex_iteration_limit", (HighsInt)std::max<long long>(
        0, (long long)o.max_simplex_iterations-r.simplex_iterations)), "auxiliary iteration limit");
    const HighsStatus status = h.run();
    r.simplex_iterations += std::max<HighsInt>(0, h.getInfo().simplex_iteration_count);
    ++r.lp_solves;
    if (h.getModelStatus() == HighsModelStatus::kTimeLimit)
      fail(Status::kTimeLimit, "auxiliary LP reached the shared time limit");
    if (h.getModelStatus() == HighsModelStatus::kIterationLimit)
      fail(Status::kSearchLimit, "auxiliary LP iteration allowance reached");
    if (status == HighsStatus::kError) {
      r.auxiliary_failure = true;
      fail(Status::kNumerical, "HiGHS rejected auxiliary solve");
    }
    if (h.getModelStatus() != HighsModelStatus::kOptimal) {
      r.auxiliary_failure = true;
      fail(Status::kNumerical, "auxiliary packing LP is not optimal");
    }
    const auto& info = h.getInfo();
    r.max_lp_primal_residual = std::max(r.max_lp_primal_residual,
                                      info.max_primal_infeasibility);
    r.max_lp_dual_residual = std::max(r.max_lp_dual_residual,
                                    info.max_dual_infeasibility);
    if (!std::isfinite(info.max_primal_infeasibility) ||
        !std::isfinite(info.max_dual_infeasibility) ||
        info.max_primal_infeasibility > 1e-6 ||
        info.max_dual_infeasibility > 1e-6 ||
        !h.getSolution().value_valid || !h.getSolution().dual_valid) {
      r.auxiliary_failure = true;
      fail(Status::kNumerical, "auxiliary packing LP residual check failed");
    }
  }
  double tolerance() const {
    return o.relative_gap * std::max(1.0, std::abs(r.upper_bound));
  }
  double lower_bound() const {
    double bound = std::min(pruned_bound, pending_bound);
    if (!boxes.empty()) bound = std::min(bound, boxes.top().bound);
    if (!std::isfinite(bound)) bound = root_bound;
    const double result = std::max(root_bound, std::min(bound, r.upper_bound));
    // Mixing only covers competitive prices. The omitted complement has
    // value above the guarded U; never promote its lower bound past U.
    return o.simplex_mixing ? std::min(result, r.upper_bound) : result;
  }
  std::vector<double> leader_point(const std::vector<double>& solution) const {
    std::vector<double> x(n);
    for (int j = 0; j < n; ++j) x[j] = 1 - solution[j];
    return x;
  }
  std::vector<double> prices(const std::vector<double>& solution) const {
    return std::vector<double>(solution.begin() + n, solution.begin() + n + k);
  }
  std::vector<double> cap_prices(const std::vector<double>& pi, bool guard) const {
    std::vector<long double> sum(n, 0), magnitude(n, 0);
    for (int i = 0; i < k; ++i)
      for (const auto& e : d.follower_rows[i]) {
        const long double v = (long double)e.value * pi[i];
        sum[e.column] += v;
        magnitude[e.column] += std::abs(v);
      }
    std::vector<double> q(n);
    for (int j = 0; j < n; ++j) {
      const long double padding = guard ? arithmetic_guard(d.p[j] + magnitude[j], k + 1) : 0;
      q[j] = std::max(0.0, guard ? up(d.p[j] - sum[j] + padding)
                                : static_cast<double>(d.p[j] - sum[j]));
    }
    return q;
  }
  void repair_packing(std::vector<double>& x, const std::vector<Row>& rows,
                      const std::vector<double>& rhs) const {
    // An outward activity upper bound makes the repair valid even when
    // long double has double precision and a positive product underflows.
    // All coefficients and coordinates are nonnegative. Uniform downward
    // scaling therefore preserves the box/gates and satisfies every row.
    const long double ld_inf = std::numeric_limits<long double>::infinity();
    long double scale = 1.0L;
    for (size_t i = 0; i < rows.size(); ++i) {
      long double lhs = 0;
      for (const auto& e : rows[i]) {
        if (x[e.column] == 0.0) continue;
        const long double product = std::nextafter(
            (long double)e.value * x[e.column], ld_inf);
        lhs = std::nextafter(lhs + product, ld_inf);
      }
      if (lhs > rhs[i]) {
        // Infinite outward activity safely forces the zero vector. A
        // quotient rounded to zero may step negative; clamp it back to zero.
        const long double row_scale = std::max(0.0L,
            std::nextafter((long double)rhs[i] / lhs, -ld_inf));
        scale = std::min(scale, row_scale);
      }
    }
    for (double& v : x)
      if (v != 0.0) v = std::max(0.0, down((long double)v * scale));
  }
  std::vector<double> evaluate(std::vector<double> x) {
    for (double& v : x) {
      if (!std::isfinite(v)) fail(Status::kNumerical, "nonfinite leader candidate");
      v = std::min(1.0, std::max(0.0, v));
    }
    repair_packing(x, d.leader_rows, d.d);
    std::vector<double> available(n);
    for (int j = 0; j < n; ++j) available[j] = std::max(0.0, 1 - x[j]);
    check(follower.changeColsBounds(n, indices.data(), zeros.data(), available.data()),
          "follower availability bounds");
    run_lp(follower);
    ++r.primal_calls;
    const auto& solution = follower.getSolution();
    std::vector<double> y = solution.col_value;
    std::vector<double> pi = solution.row_dual;
    for (int j = 0; j < n; ++j)
      y[j] = std::min(std::max(0.0, down(1 - (long double)x[j])),
                      std::max(0.0, y[j]));
    repair_packing(y, d.follower_rows, d.b);
    for (double& v : pi) {
      if (!std::isfinite(v)) fail(Status::kNumerical, "nonfinite follower dual");
      v = std::max(0.0, v);
    }
    const auto q = cap_prices(pi, true);
    long double primal = 0, dual = 0;
    for (int j = 0; j < n; ++j) {
      primal += (long double)d.p[j] * y[j];
      // Evaluate 1-x in long double so that rounded availability cannot
      // underestimate the feasible dual objective.
      dual += (1 - (long double)x[j]) * q[j];
    }
    for (int i = 0; i < k; ++i) dual += (long double)d.b[i] * pi[i];
    const double upper = up(dual + arithmetic_guard(std::abs(dual), n + k));
    last_candidate_upper = upper;
    const double gap = (upper - static_cast<double>(primal)) /
                       std::max(1.0, std::abs(upper));
    if (!std::isfinite(upper) || gap < -1e-8 || gap > 1e-7)
      fail(Status::kNumerical, "follower witness primal-dual gap check failed");
    r.max_witness_duality_gap = std::max(r.max_witness_duality_gap, gap);
    if (upper < r.upper_bound || !r.has_incumbent) {
      r.has_incumbent = true;
      r.upper_bound = upper;
      r.primal_objective = static_cast<double>(primal);
      r.x.assign(n, 0);
      for (int j = 0; j < n; ++j)
        r.x[d.leader_column.empty() ? j : d.leader_column[j]] = x[j];
      r.y = std::move(y);
      r.pi = pi;
      r.q = q;
    }
    return pi;
  }
  void alternate(std::vector<double> pi, int rounds) {
    double previous = inf;
    for (int iteration = 0; iteration < rounds; ++iteration) {
      auto q = cap_prices(pi, false);
      for (double& v : q) v = -v;
      check(leader.changeColsCost(n, indices.data(), q.data()), "leader profit costs");
      run_lp(leader);
      pi = evaluate(leader.getSolution().col_value);
      const double value = last_candidate_upper;
      if (previous - value <= 1e-8 * std::max(1.0, std::abs(value))) break;
      previous = value;
    }
  }
  void build_relaxation() {
    // The first block always stores availability r=1-x, then resource
    // prices lambda. Compact mode projects out explicit cap prices q and
    // keeps only product lower-envelope z after lambda.
    box_lp = model((o.compact_relaxation ? 2 : 3) * n + k);
    for (int i = 0; i < k; ++i) box_lp.col_cost_[n + i] = d.b[i];
    for (int j = 0; j < n; ++j) {
      const int product = (o.compact_relaxation ? n : 2 * n) + k + j;
      box_lp.col_cost_[product] = 1;
      box_lp.col_upper_[n + k + j] = d.p[j];
      box_lp.col_upper_[product] = d.p[j];
    }
    for (size_t i = 0; i < d.leader_rows.size(); ++i) {
      Row row;
      long double rhs = d.d[i];
      long double magnitude = std::abs(rhs);
      for (const auto& e : d.leader_rows[i]) {
        row.push_back({e.column, -e.value});
        rhs -= e.value;
        magnitude += e.value;
      }
      add_row(box_lp, row, -kHighsInf,
              up(rhs + arithmetic_guard(magnitude, row.size() + 1)));
    }
    std::vector<Row> item_rows(n);
    for (int i = 0; i < k; ++i)
      for (const auto& e : d.follower_rows[i])
        item_rows[e.column].push_back({n + i, e.value});
    for (int j = 0; j < n; ++j) {
      if (o.compact_relaxation) {
        const int z = n + k + j;
        // z >= qL*r, and z+F'lambda-qU*r >= p-qU. These
        // are the projected McCormick lower planes. Finite z in [0,p]
        // makes the unchanged repaired LP residual certificate apply.
        mc_position.push_back(box_lp.a_matrix_.value_.size());
        mc_row.push_back(box_lp.num_row_);
        add_row(box_lp, Row{{j, 0}, {z, 1}}, 0, kHighsInf);
        Row row{{j, 0}};
        row.insert(row.end(), item_rows[j].begin(), item_rows[j].end());
        row.push_back({z, 1});
        mc_position.push_back(box_lp.a_matrix_.value_.size());
        mc_row.push_back(box_lp.num_row_);
        add_row(box_lp, row, 0, kHighsInf);
        continue;
      }
      const int q = n + k + j, w = 2 * n + k + j;
      item_rows[j].push_back({q, 1});
      add_row(box_lp, item_rows[j], d.p[j], kHighsInf);
      for (int side = 0; side < 4; ++side) {
        mc_position.push_back(box_lp.a_matrix_.value_.size());
        mc_row.push_back(box_lp.num_row_);
        const Row row = (side % 2 == 0) ? Row{{j, 0}, {w, 1}}
                                       : Row{{j, 0}, {q, -1}, {w, 1}};
        add_row(box_lp, row, side < 2 ? 0 : -kHighsInf,
                side < 2 ? kHighsInf : 0);
      }
    }
    r.relaxation_columns = box_lp.num_col_;
    if (o.simplex_mixing) build_mixing_rows();
    r.relaxation_rows = box_lp.num_row_;
  }
  void build_mixing_rows() {
    // Fixed CSR slots keep ordinary per-box McCormick updates independent
    // of these rows. Every slot is rewritten, including disabled planes.
    // The first block of this LP is AVAILABILITY a, not leader x=1-a.
    constexpr size_t max_rows = 20000, max_nonzeros = 1000000;
    if (size_t(n) * size_t(k) > max_nonzeros)
      fail(Status::kSearchLimit, "simplex mixing construction allowance reached");
    mixing_resource.assign(n, std::vector<double>(k, 0));
    for (int s = 0; s < k; ++s) {
      require_time();
      for (const auto& e : d.follower_rows[s])
        mixing_resource[e.column][s] = e.value;
    }
    Row simplex;
    for (int s = 0; s < k; ++s) simplex.push_back({n+s, d.b[s]});
    simplex_row = box_lp.num_row_;
    add_row(box_lp, simplex, -kHighsInf, kHighsInf);
    size_t nonzeros = 0;
    for (int j = 0; j < n; ++j) {
      require_time();
      std::vector<double> tau{0};
      for (int s = 0; s < k; ++s) {
        // Any represented finite nonnegative tau is valid. Breakpoint
        // division guides selection; it is not a proof arithmetic step.
        const double value = mixing_resource[j][s] / d.b[s];
        if (!std::isfinite(value))
          fail(Status::kNumerical, "nonfinite simplex mixing breakpoint");
        if (value > 0) tau.push_back(value);
      }
      std::sort(tau.begin(), tau.end());
      tau.erase(std::unique(tau.begin(), tau.end()), tau.end());
      if (mixing_planes.size()+tau.size() > max_rows ||
          nonzeros+tau.size()*size_t(k+2) > max_nonzeros)
        fail(Status::kSearchLimit, "simplex mixing construction allowance reached");
      for (double value : tau) {
        MixingPlane plane{j, int(box_lp.num_row_),
                          HighsInt(box_lp.a_matrix_.value_.size()), value};
        Row row{{j, 0}};
        for (int s = 0; s < k; ++s) row.push_back({n+s, 0});
        row.push_back({n+k+j, -1});
        add_row(box_lp, row, -kHighsInf, 0);
        mixing_planes.push_back(plane);
      }
      nonzeros += tau.size()*size_t(k+2);
    }
    r.mixing_rows = int(mixing_planes.size());
  }

  bool update_mixing_rows(const Box& box) {
    constexpr long double ld_inf = std::numeric_limits<long double>::infinity();
    const auto lo = [](long double v) { return std::nextafter(v, -ld_inf); };
    const auto hi = [](long double v) { return std::nextafter(v, ld_inf); };
    if (!std::isfinite(r.upper_bound))
      fail(Status::kNumerical, "simplex mixing has no finite guarded upper bound");
    long double price_lo = 0;
    for (int s = 0; s < k; ++s)
      price_lo = lo(price_lo+lo((long double)d.b[s]*box.lo[s]));
    const long double capacity_hi = hi((long double)r.upper_bound-price_lo);
    // Only a rigorous empty competitive intersection can skip a box. The
    // caller keeps its parent's pending bound until BOTH children finish.
    if (capacity_hi < 0) {
      ++r.mixing_boxes_skipped;
      return false;
    }
    box_lp.row_upper_[simplex_row] = r.upper_bound;
    std::vector<long double> profit_lo(d.p.begin(), d.p.end());
    for (int j = 0; j < n; ++j) {
      require_time();
      for (int s = 0; s < k; ++s)
        if (mixing_resource[j][s] != 0 && box.lo[s] != 0)
          profit_lo[j] = lo(profit_lo[j]-hi(
              (long double)mixing_resource[j][s]*box.lo[s]));
    }
    for (const auto& plane : mixing_planes) {
      require_time();
      const double a = down(lo(profit_lo[plane.item]-hi(capacity_hi*plane.tau)));
      HighsInt position = plane.position;
      box_lp.a_matrix_.value_[position++] = 0;
      for (int s = 0; s < k; ++s)
        box_lp.a_matrix_.value_[position+s] = 0;
      box_lp.row_upper_[plane.row] = 0;
      // a<=0 makes a*a_i-c'pi<=0<=z; retain just the redundant -z<=0
      // slot rather than a stale plane from the previously solved box.
      if (a <= 0) continue;
      if (!std::isfinite(a))
        fail(Status::kNumerical, "nonfinite simplex mixing availability coefficient");
      box_lp.a_matrix_.value_[plane.position] = a;
      long double rhs_hi = 0;
      for (int s = 0; s < k; ++s) {
        const double f = mixing_resource[plane.item][s];
        const long double c_hi = std::max(0.0L,
            hi((long double)f-lo((long double)d.b[s]*plane.tau)));
        // A rounded-up c weakens -c*(lambda-low), since lambda>=low.
        const double c = c_hi == 0 ? 0 : up(c_hi);
        if (!std::isfinite(c) || c >= kHighsInf)
          fail(Status::kNumerical, "nonfinite simplex mixing resource coefficient");
        box_lp.a_matrix_.value_[position+s] = -c;
        if (c != 0 && box.lo[s] != 0)
          rhs_hi = hi(rhs_hi-lo((long double)c*box.lo[s]));
      }
      const double rhs = up(rhs_hi);
      if (!std::isfinite(rhs) || std::abs(rhs) >= kHighsInf)
        fail(Status::kNumerical, "nonfinite shifted simplex mixing RHS");
      box_lp.row_upper_[plane.row] = rhs;
      ++r.mixing_rows_generated;
    }
    return true;
  }
  // Any row multipliers give a rigorous Lagrangian lower bound after
  // minimizing their stationarity residual over the finite column box.
  // In particular, a returned floating-point dual need not be dual feasible.
  double repaired_lower(const HighsLp& lp, const HighsSolution& solution) const {
    // Outward intervals are maintained at each individual arithmetic
    // operation. A whole-model error count times the whole-model magnitude
    // unnecessarily repeats unrelated errors, and can prevent small gaps
    // from closing on platforms where long double has double precision.
    // No fast-math or reassociation is permissible for this certificate.
    constexpr long double ld_inf = std::numeric_limits<long double>::infinity();
    const auto round_lo = [](long double value) {
      return std::nextafter(value, -ld_inf);
    };
    const auto round_hi = [](long double value) {
      return std::nextafter(value, ld_inf);
    };
    std::vector<long double> reduced_lo(lp.col_cost_.begin(), lp.col_cost_.end());
    std::vector<long double> reduced_hi = reduced_lo;
    long double bound_lo = 0;
    for (int i = 0; i < lp.num_row_; ++i) {
      double z = solution.row_dual[i];
      if (!std::isfinite(z)) fail(Status::kNumerical, "nonfinite LP row dual");
      if ((z > 0 && lp.row_lower_[i] <= -kHighsInf) ||
          (z < 0 && lp.row_upper_[i] >= kHighsInf)) z = 0;
      if (z != 0) {
        const long double row_bound = z > 0 ? lp.row_lower_[i] : lp.row_upper_[i];
        const long double term_lo = round_lo((long double)z * row_bound);
        bound_lo = round_lo(bound_lo + term_lo);
      }
      for (HighsInt p = lp.a_matrix_.start_[i]; p < lp.a_matrix_.start_[i + 1]; ++p) {
        if (z == 0 || lp.a_matrix_.value_[p] == 0) continue;
        const int j = lp.a_matrix_.index_[p];
        const long double product = (long double)z * lp.a_matrix_.value_[p];
        const long double term_lo = round_lo(product);
        const long double term_hi = round_hi(product);
        reduced_lo[j] = round_lo(reduced_lo[j] - term_hi);
        reduced_hi[j] = round_hi(reduced_hi[j] - term_lo);
      }
    }
    for (int j = 0; j < lp.num_col_; ++j) {
      if (!std::isfinite(reduced_lo[j]) || !std::isfinite(reduced_hi[j]) ||
          !std::isfinite(lp.col_lower_[j]) || !std::isfinite(lp.col_upper_[j]))
        fail(Status::kNumerical, "nonfinite repaired LP residual interval");
      // Minimize both the coefficient interval and the column interval.
      // Four endpoint products also remain valid if a future relaxation
      // has negative finite column bounds.
      const long double term_lo = std::min({
          round_lo(reduced_lo[j] * lp.col_lower_[j]),
          round_lo(reduced_lo[j] * lp.col_upper_[j]),
          round_lo(reduced_hi[j] * lp.col_lower_[j]),
          round_lo(reduced_hi[j] * lp.col_upper_[j])});
      bound_lo = round_lo(bound_lo + term_lo);
    }
    if (!std::isfinite(bound_lo))
      fail(Status::kNumerical, "nonfinite repaired LP lower bound");
    const double bound = down(bound_lo);
    if (!std::isfinite(bound))
      fail(Status::kNumerical, "repaired LP lower bound is out of range");
    return std::max(0.0, bound);
  }
  void solve_box(Box& box) {
    require_time();
    if (o.simplex_mixing && !update_mixing_rows(box)) {
      box.bound = r.upper_bound;
      return;
    }
    std::vector<long double> at_lo(n, 0), at_hi(n, 0);
    for (int i = 0; i < k; ++i) {
      box_lp.col_lower_[n + i] = box.lo[i];
      box_lp.col_upper_[n + i] = box.hi[i];
      for (const auto& e : d.follower_rows[i]) {
        at_lo[e.column] += (long double)e.value * box.lo[i];
        at_hi[e.column] += (long double)e.value * box.hi[i];
      }
    }
    for (int j = 0; j < n; ++j) {
      const double ql = std::max(0.0, down(d.p[j] - at_hi[j] -
                             arithmetic_guard(d.p[j] + at_hi[j], k + 1)));
      const double qu = std::min(d.p[j], std::max(0.0, up(d.p[j] - at_lo[j] +
                             arithmetic_guard(d.p[j] + at_lo[j], k + 1))));
      if (o.compact_relaxation) {
        const int offset = 2 * j;
        box_lp.a_matrix_.value_[mc_position[offset]] = -ql;
        box_lp.a_matrix_.value_[mc_position[offset + 1]] = -qu;
        // Round the only new subtraction outward: a rounded-up p-qU
        // would exclude a true product and invalidate the lower bound.
        box_lp.row_lower_[mc_row[offset + 1]] = down((long double)d.p[j] - qu);
      } else {
        box_lp.col_lower_[n + k + j] = ql;
        box_lp.col_upper_[n + k + j] = qu;
        const int offset = 4 * j;
        box_lp.a_matrix_.value_[mc_position[offset]] = -ql;
        box_lp.a_matrix_.value_[mc_position[offset + 1]] = -qu;
        box_lp.a_matrix_.value_[mc_position[offset + 2]] = -qu;
        box_lp.a_matrix_.value_[mc_position[offset + 3]] = -ql;
        box_lp.row_lower_[mc_row[offset + 1]] = -qu;
        box_lp.row_upper_[mc_row[offset + 3]] = -ql;
      }
    }
    check(relaxation.passModel(box_lp), "price-box relaxation");
    if (previous_basis.valid) {
      if (relaxation.setBasis(previous_basis) == HighsStatus::kError)
        check(relaxation.setBasis(), "cold relaxation basis");
    }
    run_lp(relaxation);
    box.bound = repaired_lower(box_lp, relaxation.getSolution());
    if (o.simplex_mixing) box.bound = std::min(box.bound, r.upper_bound);
    box.solution = relaxation.getSolution().col_value;
    previous_basis = relaxation.getBasis();
  }
  int split_dimension(const Box& box, const std::vector<double>& cap) const {
    std::vector<double> violation(n), scores(k);
    // Compact mode has no q column. Its canonical q(lambda) is enough
    // for the branching score; this heuristic is never a certificate.
    const std::vector<double> canonical = o.compact_relaxation
        ? cap_prices(prices(box.solution), false) : std::vector<double>();
    for (int j = 0; j < n; ++j) {
      const double q = o.compact_relaxation ? canonical[j] : box.solution[n + k + j];
      const int z = (o.compact_relaxation ? n : 2 * n) + k + j;
      const double product = box.solution[j] * q;
      violation[j] = std::max(0.0, product - box.solution[z]) /
                     std::max(1.0, d.p[j]);
    }
    for (int i = 0; i < k; ++i)
      scores[i] = (box.hi[i] - box.lo[i]) * dot(d.follower_rows[i], violation);
    if (*std::max_element(scores.begin(), scores.end()) <= 1e-12)
      for (int i = 0; i < k; ++i)
        scores[i] = (box.hi[i] - box.lo[i]) / std::max(1e-12, cap[i]);
    return std::max_element(scores.begin(), scores.end()) - scores.begin();
  }
};

}  // namespace

namespace {
bool detect_packing(const util::InstanceData& instance, Data& data,
                    std::string& refusal, const Settings& settings,
                    int minimum_resources) {
  data = Data();
  auto reject = [&](const std::string& why) { refusal = why; return false; };
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return reject("packing search requires IEEE floating-point semantics");
#endif
  // The current loader refuses ranged follower rows. A missing extra side
  // of a leader range only enlarges the leader domain, which is safe for
  // this lower-bound certificate (unlike a replacement exact solver).
  if (std::fegetround() != FE_TONEAREST ||
      !std::numeric_limits<double>::is_iec559 ||
      !std::numeric_limits<long double>::is_iec559)
    return reject("vector price bound requires round-to-nearest IEEE arithmetic");
  const int n = instance.ll_num_primal_vars;
  const int l = instance.ul_num_primal_constraints;
  const int m = instance.ll_num_primal_constraints;
  if (settings.max_items <= 0 || n <= 0 || n > settings.max_items ||
      n > (std::numeric_limits<int>::max() - 1) / 5 ||
      instance.ul_num_primal_vars != n ||
      instance.num_primal_vars != 2 * n || instance.primal_vars.size() != 2 * n ||
      l < 0 || l > settings.max_leader_budgets || m < n + minimum_resources ||
      m-n > settings.max_resources || instance.num_primal_constraints != l + m ||
      instance.constraint_sense.size() != size_t(l + m))
    return reject("packing search requires equally many leader/follower items and resource rows");
  for (int j = 0; j < 2 * n; ++j) {
    const char type = instance.primal_vars.type(j);
    if (type != util::hgs_continuous() &&
        type != util::hgs_integer() && type != util::hgs_binary())
      return reject("unsupported primal variable type");
    // Original integer types are deliberately relaxed: a continuous leader
    // lower bound remains valid for an integer leader. Follower integrality
    // is relaxed by both LP-LP and MIP-LP solver modes.
    if (instance.primal_vars.lb(j) != 0 ||
        (j < n ? instance.primal_vars.ub(j) != 1 : !(instance.primal_vars.ub(j) >= 1)))
      return reject("packing price search requires exact unit variable boxes");
  }
  if (!zero_matrix(instance.Hu) || !zero_matrix(instance.Gu) ||
      !zero_matrix(instance.Hl) || !zero_matrix(instance.Gl) ||
      !zero_vector(instance.cu) || !zero_vector(instance.cl) ||
      instance.ul_obj_const != 0 || !zero_matrix(instance.B))
    return reject("packing search requires linear zero-sum objectives and leader-only rows");
  std::vector<double> du, dl, a, b;
  if (!dense_vector(instance.du, n, n, du) ||
      !dense_vector(instance.dl, n, n, dl) ||
      !dense_vector(instance.a, 0, l, a) ||
      !dense_vector(instance.b, l, m, b))
    return reject("invalid objective or right-hand-side indexing");
  for (int j = 0; j < n; ++j)
    if (!finite_positive(dl[j]) || du[j] != dl[j])
      return reject("leader objective must exactly minimize the positive follower profit");
  std::vector<std::map<int, double>> A, C, D;
  if (!matrix_rows(instance.A, 0, l, 0, n, A) ||
      !matrix_rows(instance.C, l, m, 0, n, C) ||
      !matrix_rows(instance.D, l, m, n, n, D))
    return reject("invalid constraint block indexing");
  Data candidate;
  candidate.item_count = n;
  candidate.p = dl;
  candidate.leader_column.assign(n, -1);
  candidate.cap_row.assign(n, -1);
  std::vector<int> reverse(n, -1);
  for (int i = 0; i < m; ++i) {
    if (instance.constraint_sense[l + i] != util::hgs_less_equal())
      return reject("follower equalities or nonnormalized rows are unsupported");
    if (!C[i].empty()) {
      if (C[i].size() != 1 || D[i].size() != 1 || b[i] != 1 ||
          C[i].begin()->second != 1 || D[i].begin()->second != 1)
        return reject("each coupling row must be exactly x_j+y_j<=1");
      const int x = C[i].begin()->first, y = D[i].begin()->first;
      if (candidate.leader_column[y] != -1 || reverse[x] != -1)
        return reject("item cap coupling is not a bijection");
      candidate.leader_column[y] = x;
      candidate.cap_row[y] = i;
      reverse[x] = y;
    } else {
      if (!finite_positive(b[i]) || D[i].empty())
        return reject("follower resource rows require positive capacities");
      Row row;
      for (const auto& e : D[i]) {
        if (!finite_positive(e.second))
          return reject("follower resource coefficients must be nonnegative");
        row.push_back({e.first, e.second});
      }
      candidate.follower_rows.push_back(std::move(row));
      candidate.follower_row.push_back(i);
      candidate.b.push_back(b[i]);
    }
  }
  for (int x : candidate.leader_column)
    if (x < 0) return reject("missing item cap coupling");
  for (int i = 0; i < l; ++i) {
    if (instance.constraint_sense[i] != util::hgs_greater_equal() ||
        !finite_positive(-a[i]) || A[i].empty())
      return reject("leader rows must be normalized positive packing budgets");
    Row row;
    for (const auto& e : A[i]) {
      if (!finite_positive(-e.second))
        return reject("leader resource coefficients must be nonnegative packing coefficients");
      row.push_back({reverse[e.first], -e.second});
    }
    std::sort(row.begin(), row.end(), [](const Entry& a, const Entry& b) {
      return a.column < b.column;
    });
    candidate.leader_rows.push_back(std::move(row));
    candidate.d.push_back(-a[i]);
  }
  if (!validate(candidate, refusal)) return false;
  data = std::move(candidate);
  refusal.clear();
  return true;
}

}  // namespace

bool detect(const util::InstanceData& instance, Data& data, std::string& refusal,
            const Settings& settings) {
  return detect_packing(instance, data, refusal, settings, 2);
}

bool detect_density_packing(const util::InstanceData& instance, Data& data,
                            std::string& refusal, const Settings& settings) {
  Settings bounded = settings;
  bounded.max_items = std::min(2000, settings.max_items);
  bounded.max_resources = std::min(32, settings.max_resources);
  bounded.max_leader_budgets = std::min(64, settings.max_leader_budgets);
  return detect_packing(instance, data, refusal, bounded, 1);
}

Result compute_bound(const Data& data, const Settings& options) {
  Result result;
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  // The outward intervals and nonfinite checks require ordinary IEEE
  // floating-point semantics. Never report a proof when the compiler has
  // explicitly disabled those semantics.
  result.message = "packing price search requires IEEE floating-point semantics; "
                   "fast-math and finite-math-only builds are unsupported";
  return result;
#endif
  if (std::fegetround() != FE_TONEAREST ||
      !std::numeric_limits<double>::is_iec559 ||
      !std::numeric_limits<long double>::is_iec559) {
    result.message = "vector price bound requires round-to-nearest IEEE arithmetic";
    return result;
  }
  if (!validate(data, result.message)) return result;
  if (options.simplex_mixing && !options.compact_relaxation) {
    result.message = "simplex mixing requires the compact price relaxation";
    return result;
  }
  if (data.item_count > options.max_items || options.max_items <= 0 ||
      data.follower_rows.size() > (std::size_t)options.max_resources || options.max_resources <= 0 ||
      data.leader_rows.size() > (std::size_t)options.max_leader_budgets || options.max_leader_budgets < 0) {
    result.message = "vector price bound size allowance refused";
    return result;
  }
  if ((!std::isfinite(options.time_limit) && options.time_limit != inf) ||
      options.time_limit < 0 || !std::isfinite(options.relative_gap) ||
      options.relative_gap <= 0 || options.relative_gap >= 1 ||
      options.threads != 1 || options.max_splits < 0 || options.max_boxes < 1 ||
      options.max_lp_solves < 0 || options.max_simplex_iterations < 0) {
    result.message = "invalid price-search options (only one thread is supported)";
    return result;
  }
  try {
    Search search(data, options);
    return search.run();
  } catch (const Failure& failure) {
    result.status = failure.status;
    result.message = failure.message;
    return result;
  }
}


Result combine_independent_covers(const Result& first, const Result& second) {
  Result combined = second;
  combined.upper_bound = std::min(first.upper_bound, second.upper_bound);
  // Capping only weakens an independently valid lower bound. Keep the same
  // guard used by each individual search if represented bounds nearly meet.
  combined.lower_bound = std::min(combined.upper_bound,
      std::max(first.lower_bound, second.lower_bound));
  const Result* witness = nullptr;
  if (first.has_incumbent) witness = &first;
  if (second.has_incumbent &&
      (!witness || second.upper_bound < witness->upper_bound)) witness = &second;
  combined.has_incumbent = witness != nullptr;
  if (witness) {
    combined.x = witness->x; combined.y = witness->y;
    combined.pi = witness->pi; combined.q = witness->q;
    combined.primal_objective = witness->primal_objective;
  }
  combined.lp_solves += first.lp_solves;
  combined.simplex_iterations += first.simplex_iterations;
  combined.splits += first.splits;
  combined.primal_calls += first.primal_calls;
  combined.elapsed_seconds += first.elapsed_seconds;
  combined.mixing_rows_generated += first.mixing_rows_generated;
  combined.mixing_boxes_skipped += first.mixing_boxes_skipped;
  combined.max_lp_primal_residual = std::max(first.max_lp_primal_residual,
      second.max_lp_primal_residual);
  combined.max_lp_dual_residual = std::max(first.max_lp_dual_residual,
      second.max_lp_dual_residual);
  combined.max_witness_duality_gap = std::max(first.max_witness_duality_gap,
      second.max_witness_duality_gap);
  return combined;
}

bool enabled_for(const util::InstanceData& raw) {
  if (std::getenv("HBS_VECTOR_PRICE_BOUND"))
    return util::hbs_env_on("HBS_VECTOR_PRICE_BOUND", false);
  Data data;
  std::string refusal;
  return detect(raw, data, refusal) && data.follower_rows.size() == 2;
}

bool primal_enabled() {
  return util::hbs_env_on("HBS_VECTOR_PRICE_PRIMAL", false);
}

double root_time_limit() {
  const double value = util::hbs_env_double("HBS_VECTOR_PRICE_SECONDS", 10.0);
  if (!std::isfinite(value) || value < 0.0) return 10.0;
  return std::min(60.0, value);
}

bool compact_enabled() {
  return util::hbs_env_on("HBS_VECTOR_PRICE_COMPACT", false);
}

bool simplex_mixing_enabled() {
  return util::hbs_env_on("HBS_VECTOR_PRICE_SIMPLEX_MIXING", false);
}

int root_work_scale() {
  const double value = util::hbs_env_double("HBS_VECTOR_PRICE_WORK_SCALE", 1.0);
  if (!std::isfinite(value) || value < 1.0 || std::floor(value) != value) return 1;
  return static_cast<int>(std::min(10.0, value));
}

namespace {
class CachedPricePrimal final : public BilevelHeuristic {
 public:
  CachedPricePrimal(std::vector<double> x, std::vector<double> y)
      : x_(std::move(x)), y_(std::move(y)) {}

  std::string name() const override { return "vector-price-primal"; }
  HeuristicSchedule schedule() const override {
    HeuristicSchedule result;
    result.call_points = unsigned(HeuristicCallPoint::kRoot);
    result.root_slot = RootSlot::kFirst;
    result.time_cap = 2.0;
    result.source_letter = 'V';
    return result;
  }
  void on_solve_start(const BilevelHeuristicContext&) override { used_ = false; }
  void run(const BilevelHeuristicContext& context,
           BilevelCandidateSink& sink) override {
    if (used_) return;
    used_ = true;
    if (context.should_stop()) {
      std::cerr << "[vector-price-primal] submitted=0 reason=call budget exhausted\n";
      return;
    }
    if ((int)x_.size() != context.num_leader() ||
        (int)y_.size() != context.num_follower()) {
      std::cerr << "[vector-price-primal] submitted=0 reason=original primal dimensions differ\n";
      return;
    }
    // The price search's rounded packing witness is a candidate, never a
    // certificate of KKT feasibility. Complete and certify through the same
    // route used by external heuristics; do not transfer private pi/q.
    const SubmitStatus primal = sink.submit_primal(x_, y_);
    log("primal", primal, sink);
    if ((primal == SubmitStatus::kRejected || primal == SubmitStatus::kInvalid) &&
        !context.should_stop()) {
      // Presolve-effective boxes may make the cached y unusable. Re-solving
      // the follower at x still passes through ordinary full certification.
      const SubmitStatus leader = sink.submit_leader(x_);
      log("leader", leader, sink);
    }
  }

 private:
  static void log(const char* route, SubmitStatus status,
                  const BilevelCandidateSink& sink) {
    const char* name = "invalid";
    switch (status) {
      case SubmitStatus::kQueued: name = "queued"; break;
      case SubmitStatus::kAccepted: name = "accepted"; break;
      case SubmitStatus::kRejected: name = "rejected"; break;
      case SubmitStatus::kInvalid: break;
    }
    // Root submissions are buffered: queued does NOT mean accepted.
    std::cerr << "[vector-price-primal] submitted=1 route=" << route
              << " status=" << name;
    if (status == SubmitStatus::kRejected || status == SubmitStatus::kInvalid)
      std::cerr << " reason=" << sink.last_reason();
    std::cerr << '\n';
  }
  std::vector<double> x_, y_;
  bool used_ = false;
};
}  // namespace

std::shared_ptr<BilevelHeuristic> make_primal_heuristic(const Stats& stats) {
  if (!stats.has_primal || stats.x.empty() || stats.y.empty()) return nullptr;
  for (double v : stats.x) if (!std::isfinite(v)) return nullptr;
  for (double v : stats.y) if (!std::isfinite(v)) return nullptr;
  return std::make_shared<CachedPricePrimal>(stats.x, stats.y);
}

Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                     double wall_cap, const Settings& settings) {
  Stats stats;
  stats.compact_relaxation = settings.compact_relaxation;
  stats.simplex_mixing = settings.simplex_mixing;
  const bool bound_enabled = settings.activation_override ? settings.activate_row : enabled_for(raw);
  const bool want_primal = settings.activation_override ? settings.activate_primal : primal_enabled();
  stats.enabled = bound_enabled || want_primal;
  if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    stats.reason = reason;
    stats.seconds = std::chrono::duration<double>(Clock::now()-start).count();
    std::ostringstream upper;
    upper << std::setprecision(17) << stats.search_upper_bound;
    std::cout << "[vector-price-bound] matched=" << stats.matched
              << " dimensions=" << stats.price_dimensions << " added=" << stats.added
              << " compact=" << stats.compact_relaxation
              << " compact_retry=" << stats.compact_retry
              << " simplex_mixing=" << stats.simplex_mixing
              << " relax_cols=" << stats.relaxation_columns
              << " relax_rows=" << stats.relaxation_rows
              << " mixing_rows=" << stats.mixing_rows
              << " mixing_generated=" << stats.mixing_rows_generated
              << " mixing_skipped=" << stats.mixing_boxes_skipped
              << " max_boxes=" << settings.max_boxes
              << " max_lps=" << settings.max_lp_solves
              << " lower=" << stats.certified_lower_bound
              << " upper=" << upper.str() << " witness=" << stats.witness_fingerprint
              << " lp_solves=" << stats.lp_solves
              << " splits=" << stats.splits << " seconds=" << stats.seconds
              << " reason=" << reason << '\n';
    return stats;
  };
  if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
    return finish("vector price bound currently supports the native HiGHS LP backend only");
  if (std::isnan(wall_cap) || !(wall_cap > 0.0)) return finish("no root wall allowance");
  const double requested_seconds = settings.activation_override ? settings.time_limit : root_time_limit();
  if (!(requested_seconds > 0.0) || !(settings.time_limit > 0.0))
    return finish("root price allowance disabled");
  Data data;
  std::string reason;
  if (!detect(raw, data, reason, settings)) return finish(reason);
  stats.matched = true;
  stats.price_dimensions = (int)data.follower_rows.size();
  if (target.getNumCol() < raw.num_primal_vars) return finish("target original primal prefix missing");
  Settings limited = settings;
  limited.time_limit = std::min({limited.time_limit, requested_seconds,
      wall_cap-std::chrono::duration<double>(Clock::now()-start).count()});
  const auto cover_start = Clock::now();
  Result bound = compute_bound(data, limited);
  if (settings.compact_fallback_work_scale >= 1 &&
      settings.compact_fallback_work_scale <= 10 && !limited.compact_relaxation &&
      !limited.simplex_mixing && bound.status == Status::kNumerical &&
      bound.auxiliary_failure) {
    Settings retry = limited;
    retry.time_limit = std::min(
        limited.time_limit-std::chrono::duration<double>(Clock::now()-cover_start).count(),
        wall_cap-std::chrono::duration<double>(Clock::now()-start).count());
    retry.compact_relaxation = true;
    retry.compact_fallback_work_scale = 0;
    const Settings defaults;
    const int scale = settings.compact_fallback_work_scale;
    // The two searches share cumulative work ceilings as well as one wall
    // deadline. A caller's larger explicit ceilings are never multiplied.
    retry.max_boxes = std::max(limited.max_boxes, defaults.max_boxes*scale);
    retry.max_splits = std::max(limited.max_splits, defaults.max_splits*scale)-bound.splits;
    retry.max_lp_solves = std::max(limited.max_lp_solves, defaults.max_lp_solves*scale)-bound.lp_solves;
    retry.max_simplex_iterations = int(std::max<long long>(0,
        std::max(limited.max_simplex_iterations, defaults.max_simplex_iterations*scale)-
        bound.simplex_iterations));
    if (retry.time_limit > 0 && retry.max_splits >= 0 &&
        retry.max_lp_solves > 0 && retry.max_simplex_iterations > 0) {
      stats.compact_retry = true;
      const double original_seconds = std::chrono::duration<double>(Clock::now()-cover_start).count();
      const Result retried = compute_bound(data, retry);
      const std::string original_reason = bound.message;
      const double original_lower = bound.lower_bound;
      const int original_lps = bound.lp_solves;
      const long long original_iterations = bound.simplex_iterations;
      bound = combine_independent_covers(bound, retried);
      bound.message = "compact retry after auxiliary failure: " + retried.message;
      std::ostringstream retry_log;
      retry_log << std::setprecision(17)
          << "[vector-price-compact-retry] attempted=1 remaining=" << retry.time_limit
          << " original_lower=" << original_lower << " retry_lower=" << retried.lower_bound
          << " combined_lower=" << bound.lower_bound << " upper=" << bound.upper_bound
          << " original_seconds=" << original_seconds
          << " retry_seconds=" << retried.elapsed_seconds
          << " original_lps=" << original_lps << " retry_lps=" << retried.lp_solves
          << " original_iterations=" << original_iterations
          << " retry_iterations=" << retried.simplex_iterations
          << " original_reason=" << original_reason << '\n';
      std::cout << retry_log.str();
    }
  }
  stats.lp_solves = bound.lp_solves;
  stats.splits = bound.splits;
  stats.relaxation_columns = bound.relaxation_columns;
  stats.relaxation_rows = bound.relaxation_rows;
  stats.mixing_rows = bound.mixing_rows;
  stats.mixing_rows_generated = bound.mixing_rows_generated;
  stats.mixing_boxes_skipped = bound.mixing_boxes_skipped;
  stats.certified_lower_bound = bound.lower_bound;
  stats.search_upper_bound = bound.upper_bound;
  if (bound.has_incumbent)
    stats.witness_fingerprint = witness_fingerprint(bound.x, bound.y);
  if (want_primal && bound.has_incumbent) {
    stats.has_primal = true;
    stats.x = bound.x;
    stats.y = bound.y;
  }
  if (!bound_enabled) return finish(bound.message);
  double threshold = 1e-9;
  target.getOptionValue("small_matrix_value", threshold);
  threshold = std::max(1e-9, threshold);
  long double rhs = bound.lower_bound;
  std::vector<int> index;
  std::vector<double> value;
  for (int i = 0; i < data.item_count; ++i) {
    if (data.p[i] <= threshold) {
      // Genuine gates and x>=0 imply y<=1. Compensate every omitted term.
      rhs = std::nextafter(rhs-(long double)data.p[i], -(long double)inf);
    } else {
      index.push_back(raw.ul_num_primal_vars+i);
      value.push_back(data.p[i]);
    }
  }
  if (index.empty() || !(rhs > 1e-8) || !std::isfinite(rhs)) return finish(bound.message);
  util::hgs_add_constr(target, (int)index.size(), index, value,
      util::hgs_greater_equal(), down(rhs), "vector_price_objective_bound");
  util::hgs_update(target);
  stats.added = 1;
  return finish(bound.message);
}

}  // namespace highs::bilevel::core::vector_price_bound
