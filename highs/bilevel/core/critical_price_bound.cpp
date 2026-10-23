#include <bilevel/core/critical_price_bound.h>

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <utility>

#include <Highs.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/ll_row_view.hpp>

namespace highs::bilevel::core::critical_price_bound {
namespace {
using Clock = std::chrono::steady_clock;
const long double kInf = std::numeric_limits<long double>::infinity();

// Outward one-ULP intervals for basic correctly rounded IEEE operations.
// No change of the process rounding mode, and no dependence on LP tolerances.
struct Interval {
  long double lo, hi;
};
Interval point(long double x) { return {x, x}; }
Interval plus(Interval a, Interval b) {
  return {std::nextafter(a.lo + b.lo, -kInf),
          std::nextafter(a.hi + b.hi, kInf)};
}
Interval minus(Interval a, Interval b) {
  return {std::nextafter(a.lo - b.hi, -kInf),
          std::nextafter(a.hi - b.lo, kInf)};
}
// Only nonnegative arguments are used by this algorithm.
Interval times(Interval a, Interval b) {
  if (a.hi == 0.0L || b.hi == 0.0L) return point(0.0L);
  return {std::max(0.0L, std::nextafter(a.lo * b.lo, -kInf)),
          std::nextafter(a.hi * b.hi, kInf)};
}
Interval positive_part(Interval x) {
  return {std::max(0.0L, x.lo), std::max(0.0L, x.hi)};
}
Interval minimum(Interval a, Interval b) {
  return {std::min(a.lo, b.lo), std::min(a.hi, b.hi)};
}
bool finite(Interval x) {
  return std::isfinite(x.lo) && std::isfinite(x.hi) && x.lo <= x.hi;
}
bool finite_input(double x) {
  return std::isfinite(x) && std::abs(x) < kLpInfiniteBound;
}
bool safe_arithmetic() {
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#endif
  return std::fegetround() == FE_TONEAREST &&
         std::numeric_limits<double>::is_iec559 &&
         std::numeric_limits<long double>::is_iec559;
}
double lower_double(long double x) {
  return std::nextafter((double)x, -std::numeric_limits<double>::infinity());
}

// Dense scratch assembly refuses duplicate nonzero entries instead of
// silently introducing unaccounted coefficient-summation roundoff.
bool dense_vector(const util::SparseVector& source, int size,
                   std::vector<double>& result) {
  result.assign(size, 0.0);
  std::vector<char> seen(size, 0);
  for (int k = 0; k < source.num_nonzeros(); ++k) {
    const int j = source.index(k);
    const double v = source.value(k);
    if (j < 0 || j >= size || !finite_input(v)) return false;
    if (v == 0.0) continue;
    if (seen[j]) return false;
    seen[j] = 1;
    result[j] = v;
  }
  return true;
}

bool validate_structure(const Structure& s, const Settings& settings,
                         std::string& reason) {
  const std::size_t n = s.profit.size();
  if (!s.valid || n == 0 || settings.max_items <= 0 ||
      n > (std::size_t)settings.max_items || s.leader_col.size() != n ||
      s.follower_col.size() != n || s.leader_weight.size() != n ||
      s.follower_weight.size() != n || s.num_primal != (int)(2*n) ||
      !finite_input(s.leader_capacity) || s.leader_capacity < 0.0 ||
      !finite_input(s.follower_capacity) || s.follower_capacity < 0.0 ||
      !finite_input(s.objective_offset)) {
    reason = "invalid/oversized continuous knapsack structure";
    return false;
  }
  for (std::size_t i = 0; i < n; ++i)
    if (!finite_input(s.profit[i]) || !(s.profit[i] > 0.0) ||
        !finite_input(s.follower_weight[i]) || !(s.follower_weight[i] > 0.0) ||
        !finite_input(s.leader_weight[i]) || s.leader_weight[i] < 0.0) {
      reason = "invalid positive profit/follower weight or leader weight";
      return false;
    }
  const std::int64_t count = (std::int64_t)n * ((std::int64_t)n+1);
  if (settings.max_price_item_scans < count) {
    reason = "deterministic full-price scan budget refused";
    return false;
  }
  return true;
}
}  // namespace

Structure detect(const util::InstanceData& raw, const Settings& settings) {
  Structure s;
  auto refuse = [&](const char* why) { s.reason = why; return s; };
  const int n = raw.ll_num_primal_vars;
  if (n <= 0 || settings.max_items <= 0 || n > settings.max_items ||
      raw.ul_num_primal_vars != n || raw.num_primal_vars != 2*n ||
      raw.primal_vars.size() != 2*n || raw.ul_num_primal_constraints != 1 ||
      raw.ll_num_primal_constraints != n+1 || raw.num_primal_constraints != n+2 ||
      raw.constraint_sense.size() != (std::size_t)(n+2))
    return refuse("requires bounded-size bijective single-resource knapsacks");
  if (raw.Hu.num_nonzeros() || raw.Gu.num_nonzeros() ||
      raw.Hl.num_nonzeros() || raw.Gl.num_nonzeros())
    return refuse("requires linear leader and follower objectives");
  const std::int64_t entries = (std::int64_t)raw.A.num_nonzeros() + raw.B.num_nonzeros() +
      raw.C.num_nonzeros() + raw.D.num_nonzeros() + raw.a.num_nonzeros() +
      raw.b.num_nonzeros() + raw.cu.num_nonzeros() + raw.du.num_nonzeros() +
      raw.dl.num_nonzeros();
  if (entries > 12LL*n + 64) return refuse("structural scan budget refused");
  if (raw.constraint_sense[0] != '>')
    return refuse("leader budget must use normalized >= convention");
  std::vector<double> leader_rhs, leader_obj, follower_obj, leader_cost;
  if (!dense_vector(raw.a, n+2, leader_rhs) ||
      !dense_vector(raw.du, 2*n, leader_obj) ||
      !dense_vector(raw.dl, 2*n, follower_obj) ||
      !dense_vector(raw.cu, 2*n, leader_cost))
    return refuse("invalid/duplicate objective or leader RHS entries");
  for (int r = 1; r < n+2; ++r)
    if (leader_rhs[r] != 0.0) return refuse("leader RHS outside original leader row");
  if (leader_rhs[0] > 0.0 || !finite_input(raw.ul_obj_const))
    return refuse("invalid nonnegative leader capacity or objective offset");
  std::vector<double> weights(n, 0.0);
  std::vector<char> weight_seen(n, 0);
  for (int k = 0; k < raw.A.num_nonzeros(); ++k) {
    const int j = raw.A.col(k);
    const double v = raw.A.value(k);
    if (raw.A.row(k) != 0 || j < 0 || j >= n || !finite_input(v) || v > 0.0)
      return refuse("leader row is not a nonnegative budget");
    if (v == 0.0) continue;
    if (weight_seen[j]) return refuse("duplicate leader budget coefficient");
    weight_seen[j] = 1;
    weights[j] = -v;
  }
  for (int k = 0; k < raw.B.num_nonzeros(); ++k)
    if (raw.B.value(k) != 0.0) return refuse("leader row involves follower variables");
  s.num_primal = raw.num_primal_vars;
  s.leader_capacity = -leader_rhs[0];
  s.objective_offset = raw.ul_obj_const;
  s.leader_col.assign(n, -1);
  s.leader_weight.assign(n, 0.0);
  s.follower_weight.assign(n, 0.0);
  for (int i = 0; i < n; ++i) {
    if (raw.primal_vars.lb(i) != 0.0 || raw.primal_vars.ub(i) != 1.0 ||
        raw.primal_vars.lb(n+i) != 0.0 || !(raw.primal_vars.ub(n+i) >= 1.0))
      return refuse("requires genuine unit leader boxes and follower [0,>=1] bounds");
    if (leader_obj[i] != 0.0 || follower_obj[i] != 0.0 ||
        leader_cost[i] != 0.0 || leader_cost[n+i] != 0.0 ||
        !(follower_obj[n+i] > 0.0) || leader_obj[n+i] != follower_obj[n+i])
      return refuse("requires cu=0 and exactly identical positive du=dl");
    s.follower_col.push_back(n+i);
    s.profit.push_back(follower_obj[n+i]);
  }
  // Explicit duplicate checks before the common row view accumulates RHS.
  std::map<std::pair<int,int>, bool> seen_c, seen_d;
  for (int k = 0; k < raw.C.num_nonzeros(); ++k) {
    const int r = raw.C.row(k), j = raw.C.col(k);
    const double v = raw.C.value(k);
    if (r < 1 || r >= n+2 || j < 0 || j >= n || !finite_input(v))
      return refuse("invalid follower C entry");
    if (v != 0.0 && !seen_c.emplace(std::make_pair(r,j), true).second)
      return refuse("duplicate follower C coefficient");
  }
  for (int k = 0; k < raw.D.num_nonzeros(); ++k) {
    const int r = raw.D.row(k), j = raw.D.col(k);
    const double v = raw.D.value(k);
    if (r < 1 || r >= n+2 || j < n || j >= 2*n || !finite_input(v))
      return refuse("invalid follower D entry");
    if (v != 0.0 && !seen_d.emplace(std::make_pair(r,j), true).second)
      return refuse("duplicate follower D coefficient");
  }
  std::vector<double> raw_rhs;
  if (!dense_vector(raw.b, n+2, raw_rhs) || raw_rhs[0] != 0.0)
    return refuse("invalid/duplicate follower RHS");
  const auto view = util::build_ll_row_view(raw);
  int resource_count = 0;
  std::vector<char> partner_seen(n, 0);
  for (int r = 0; r < n+1; ++r) {
    if (raw.constraint_sense[r+1] != '<') return refuse("follower equality/other row sense");
    std::map<int,double> c, d;
    for (const auto& e : view.C[r]) if (e.second != 0.0) c.emplace(e.first, e.second);
    for (const auto& e : view.D[r]) if (e.second != 0.0) d.emplace(e.first, e.second);
    if (c.empty()) {
      if (++resource_count != 1 || (int)d.size() != n || view.rhs[r] < 0.0)
        return refuse("requires exactly one positive-weight follower resource");
      s.follower_capacity = view.rhs[r];
      for (const auto& e : d) {
        if (!(e.second > 0.0)) return refuse("follower resource weights must be positive");
        s.follower_weight[e.first-n] = e.second;
      }
    } else {
      if (c.size() != 1 || d.size() != 1 || c.begin()->second != 1.0 ||
          d.begin()->second != 1.0 || view.rhs[r] != 1.0)
        return refuse("requires exact unit interdiction gates");
      const int i = d.begin()->first-n, j = c.begin()->first;
      if (s.leader_col[i] != -1 || partner_seen[j])
        return refuse("interdiction gates must be bijective");
      partner_seen[j] = 1;
      s.leader_col[i] = j;
      s.leader_weight[i] = weights[j];
    }
  }
  if (resource_count != 1 ||
      std::find(s.leader_col.begin(), s.leader_col.end(), -1) != s.leader_col.end())
    return refuse("missing resource or gate");
  s.valid = true;
  std::string reason;
  if (!validate_structure(s, settings, reason)) { s.valid = false; s.reason = reason; return s; }
  s.reason = "exact continuous zero-sum single-resource interdiction knapsack";
  return s;
}

BoundResult compute_bound(const Structure& s, double wall_cap,
                            const Settings& settings) {
  const auto start = Clock::now();
  BoundResult result;
  auto finish = [&](const std::string& why) {
    result.reason = why;
    result.seconds = std::chrono::duration<double>(Clock::now()-start).count();
    return result;
  };
  if (!safe_arithmetic()) return finish("unsafe floating-point arithmetic mode");
  std::string reason;
  if (!validate_structure(s, settings, reason)) return finish(reason);
  if (std::isnan(wall_cap) || !(wall_cap > 0.0)) return finish("no whole-problem bound wall budget");
  auto expired = [&]() { return std::chrono::duration<double>(Clock::now()-start).count() >= wall_cap; };
  const int n = (int)s.profit.size();
  // Group equal rounded centers by interval HULL, retaining every exact
  // p_i/a_i even if two nearby true breakpoints share a rounded center.
  std::map<long double, Interval> prices;
  prices.emplace(0.0L, point(0.0L));
  for (int i = 0; i < n; ++i) {
    const long double center = (long double)s.profit[i] / s.follower_weight[i];
    if (!std::isfinite(center) || center < 0.0L) return finish("unrepresentable critical price");
    Interval enclosure{std::max(0.0L, std::nextafter(center,-kInf)), std::nextafter(center,kInf)};
    if (!finite(enclosure)) return finish("unrepresentable critical price interval");
    auto where = prices.find(center);
    if (where == prices.end()) prices.emplace(center, enclosure);
    else { where->second.lo = std::min(where->second.lo, enclosure.lo);
           where->second.hi = std::max(where->second.hi, enclosure.hi); }
    if ((i & 63) == 0 && expired()) return finish("incomplete critical-price enumeration: wall budget");
  }
  long double lower = kInf;
  std::vector<long double> gain(n), ratio(n);
  std::vector<int> order;
  for (const auto& price : prices) {
    if (expired()) return finish("incomplete critical-price enumeration: wall budget");
    order.clear();
    for (int i = 0; i < n; ++i) {
      gain[i] = std::max(0.0L, (long double)s.profit[i] - price.first*s.follower_weight[i]);
      // Zero-cost positive-gain interdictions are free. They contribute zero
      // to min(g_i,mu*w_i) below and never enter the positive-cost ratio sort.
      if (s.leader_weight[i] > 0.0 && gain[i] > 0.0L) {
        ratio[i] = gain[i] / s.leader_weight[i];
        if (!std::isfinite(ratio[i])) return finish("unrepresentable leader dual price");
        order.push_back(i);
      }
    }
    std::stable_sort(order.begin(), order.end(), [&](int i, int j) {
      if (ratio[i] != ratio[j]) return ratio[i] > ratio[j];
      return i < j;
    });
    long double remaining = s.leader_capacity, mu = 0.0L;
    for (int i : order) {
      if (remaining <= (long double)s.leader_weight[i]) { mu = ratio[i]; break; }
      remaining -= s.leader_weight[i];
    }
    if (!std::isfinite(mu) || mu < 0.0L) return finish("invalid nonnegative leader dual price");
    // For ANY mu>=0 this is a lower bound on the leader LP at this price:
    // B*lambda - A*mu + sum min(max(0,p_i-lambda*a_i),mu*w_i).
    // Sorting only selects a useful dual; correctness never uses a greedy
    // primal objective as a lower bound. Intervals include true lambda.
    Interval value = minus(times(price.second, point(s.follower_capacity)),
                           times(point(mu), point(s.leader_capacity)));
    for (int i = 0; i < n; ++i) {
      const auto g = positive_part(minus(point(s.profit[i]),
                          times(price.second, point(s.follower_weight[i]))));
      const auto term = minimum(g, times(point(mu), point(s.leader_weight[i])));
      value = plus(value, term);
      ++result.scanned_items;
      if ((i & 63) == 0 && expired()) return finish("incomplete critical-price enumeration: wall budget");
    }
    if (!finite(value)) return finish("nonfinite interval bound arithmetic");
    lower = std::min(lower, value.lo);
    ++result.prices;
  }
  if (result.prices != (int)prices.size()) return finish("incomplete critical-price enumeration");
  if (!std::isfinite(lower)) return finish("nonfinite full-price minimum");
  // Nonnegative follower profits and y>=0 independently give zero.
  lower = std::max(0.0L, lower);
  result.linear_lower_bound = std::max(0.0, lower_double(lower));
  const auto total = plus(point(result.linear_lower_bound), point(s.objective_offset));
  if (!finite(total)) return finish("nonfinite objective offset addition");
  result.total_lower_bound = lower_double(total.lo);
  if (!finite_input(result.linear_lower_bound) || !finite_input(result.total_lower_bound))
    return finish("whole-problem bound outside native numeric range");
  result.valid = true;
  return finish("complete critical-price/leader-dual objective certificate");
}

Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                      double wall_cap, const Settings& settings) {
  Stats stats;
  stats.enabled = util::hbs_env_on("HBS_CRITICAL_PRICE_BOUND", false);
  if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto finish = [&](const std::string& why) {
    stats.reason = why;
    stats.seconds = std::chrono::duration<double>(Clock::now()-start).count();
    std::cout << "[critical-price-bound] matched=" << stats.matched
              << " prices=" << stats.prices << " scanned=" << stats.scanned_items
              << " added=" << stats.added << " linear_lb=" << stats.linear_lower_bound
              << " total_lb=" << stats.certified_lower_bound << " seconds=" << stats.seconds
              << " reason=" << stats.reason << '\n';
    return stats;
  };
  if (std::isnan(wall_cap) || !(wall_cap > 0.0)) return finish("no root wall budget");
  const auto s = detect(raw, settings);
  if (!s.valid) return finish(s.reason);
  stats.matched = true;
  if (target.getNumCol() < s.num_primal) return finish("target original-primal prefix missing");
  const double left = wall_cap - std::chrono::duration<double>(Clock::now()-start).count();
  const auto bound = compute_bound(s, left, settings);
  stats.prices = bound.prices;
  stats.scanned_items = bound.scanned_items;
  stats.linear_lower_bound = bound.linear_lower_bound;
  stats.certified_lower_bound = bound.total_lower_bound;
  if (!bound.valid) return finish(bound.reason);
  double threshold = 1e-9;
  target.getOptionValue("small_matrix_value", threshold);
  threshold = std::max(1e-9, threshold);
  std::vector<int> index;
  std::vector<double> value;
  Interval rhs = point(bound.linear_lower_bound);
  for (std::size_t i = 0; i < s.profit.size(); ++i) {
    if (s.profit[i] <= threshold) {
      // Genuine gates and x>=0 imply y_i<=1. Removing a positive term
      // from a >= row requires subtracting its maximum contribution.
      rhs = minus(rhs, point(s.profit[i]));
    } else { index.push_back(s.follower_col[i]); value.push_back(s.profit[i]); }
  }
  if (index.empty() || !(rhs.lo > 1e-8)) return finish("no nontrivial safely installed objective row");
  const double safe_rhs = lower_double(rhs.lo);
  util::hgs_add_constr(target, (int)index.size(), index, value,
                       util::hgs_greater_equal(), safe_rhs, "critical_price_objective_bound");
  util::hgs_update(target);
  stats.added = 1;
  return finish(bound.reason);
}
}  // namespace highs::bilevel::core::critical_price_bound
