#include <bilevel/core/packing_response_intersection.h>
#include <bilevel/data/aux_lp.h>

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <exception>
#include <limits>
#include <utility>

namespace highs::bilevel::core::packing_response_intersection {
namespace {
using Data = vector_price_bound::Data;
using Clock = std::chrono::steady_clock;
constexpr long double linf = std::numeric_limits<long double>::infinity();
constexpr double inf = std::numeric_limits<double>::infinity();
long double lo(long double x) { return std::nextafter(x, -linf); }
long double hi(long double x) { return std::nextafter(x, linf); }
double down(long double x) {
  return x == 0 ? 0. : std::nextafter(static_cast<double>(x), -inf);
}
double up(long double x) {
  return x == 0 ? 0. : std::nextafter(static_cast<double>(x), inf);
}
bool finite(double x) {
  return std::isfinite(x) && std::abs(x) < kLpInfiniteBound;
}
bool ieee() {
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::numeric_limits<double>::is_iec559 &&
         std::numeric_limits<long double>::is_iec559 &&
         std::numeric_limits<long double>::digits >=
             std::numeric_limits<double>::digits &&
         std::fegetround() == FE_TONEAREST;
#endif
}
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}
bool valid_settings(const Settings& s) {
  return s.max_items > 0 && s.max_items <= 2000 &&
         s.max_resources > 0 && s.max_resources <= 32 &&
         s.max_leader_budgets > 0 && s.max_leader_budgets <= 64 &&
         s.max_simplex_iterations > 0 &&
         finite(s.min_relative_improvement) && s.min_relative_improvement >= 0 &&
         finite(s.min_margin) && s.min_margin >= 0;
}
int leader_column(const Data& d, int item) {
  return d.leader_column.empty() ? item : d.leader_column[item];
}
bool valid_data(const Data& d, int nx, const std::vector<double>& point,
                const Settings& s) {
  const int n = d.item_count;
  if (!valid_settings(s) || n < 1 || n > s.max_items || nx < n ||
      nx > 2000 || point.size() < size_t(nx + n) ||
      d.p.size() != size_t(n) || d.b.empty() ||
      d.b.size() > size_t(s.max_resources) ||
      d.follower_rows.size() != d.b.size() ||
      (!d.leader_column.empty() && d.leader_column.size() != size_t(n)))
    return false;
  std::vector<char> used(nx, false);
  for (int i = 0; i < n; ++i) {
    const int col = leader_column(d, i);
    if (!finite(d.p[i]) || d.p[i] <= 0 || col < 0 || col >= nx ||
        used[col] || !finite(point[col]) || !finite(point[nx + i]))
      return false;
    used[col] = true;
  }
  for (size_t r = 0; r < d.b.size(); ++r) {
    if (!finite(d.b[r]) || d.b[r] <= 0) return false;
    int last = -1;
    for (const auto& e : d.follower_rows[r]) {
      if (e.column <= last || e.column >= n || !finite(e.value) || e.value < 0)
        return false;
      last = e.column;
    }
  }
  return true;
}
long double resource_upper(const vector_price_bound::Row& row,
                            const std::vector<double>& q) {
  long double upper = 0.;
  for (const auto& e : row)
    if (e.value != 0 && q[e.column] != 0)
      upper = hi(upper + hi((long double)e.value * q[e.column]));
  return upper;
}
double profit_lower(const Data& d, const std::vector<double>& q) {
  long double lower = 0.;
  for (int i = 0; i < d.item_count; ++i)
    if (q[i] != 0)
      lower = lo(lower + lo((long double)d.p[i] * q[i]));
  return down(lower);
}
double current_profit_upper(const Data& d, int nx,
                             const std::vector<double>& point) {
  long double upper = 0.;
  for (int i = 0; i < d.item_count; ++i)
    if (point[nx + i] != 0)
      upper = hi(upper + hi((long double)d.p[i] * point[nx + i]));
  return up(upper);
}
LpModel follower_model(const Data& d, int nx,
                        const std::vector<double>& point) {
  LpModel model;
  model.num_col = d.item_count;
  model.num_row = int(d.b.size());
  model.col_cost.resize(d.item_count);
  model.col_lower.assign(d.item_count, 0.);
  model.col_upper.resize(d.item_count);
  model.row_lower.assign(d.b.size(), -kLpInf);
  model.row_upper = d.b;
  std::vector<std::vector<std::pair<int, double>>> columns(d.item_count);
  for (int r = 0; r < int(d.b.size()); ++r)
    for (const auto& e : d.follower_rows[r])
      if (e.value != 0) columns[e.column].emplace_back(r, e.value);
  model.a_start.push_back(0);
  for (int i = 0; i < d.item_count; ++i) {
    model.col_cost[i] = -d.p[i];
    // Guidance only. The actual represented strategy and strict margin
    // are independently checked later; no LP-feasibility bit is trusted.
    model.col_upper[i] = std::clamp(
        down(lo(1.L - point[leader_column(d, i)])), 0., 1.);
    for (const auto& e : columns[i]) {
      model.a_index.push_back(e.first);
      model.a_value.push_back(e.second);
    }
    model.a_start.push_back(int(model.a_index.size()));
  }
  return model;
}
}  // namespace

Result certify_response(const Data& d, int nx,
                        const std::vector<double>& point,
                        const std::vector<double>& q,
                        const Settings& settings) {
  Result out;
  auto refuse = [&](const char* why) {
    out.valid = false;
    out.facets.clear();
    out.reason = why;
    return out;
  };
  if (!ieee() || !valid_data(d, nx, point, settings) ||
      q.size() != size_t(d.item_count))
    return refuse("raw packing response arithmetic, dimensions or settings refused");
  out.matched = true;
  for (double value : q)
    if (!finite(value) || value < 0 || value > 1)
      return refuse("raw packing response violates genuine unit boxes");
  out.response = q;
  for (size_t r = 0; r < d.b.size(); ++r) {
    const long double upper = resource_upper(d.follower_rows[r], q);
    if (!std::isfinite(upper) || upper > (long double)d.b[r])
      return refuse("raw packing response resource feasibility is not certified");
  }
  out.lower_profit = profit_lower(d, q);
  out.current_profit_upper = current_profit_upper(d, nx, point);
  if (!finite(out.lower_profit) || out.lower_profit <= 0 ||
      !finite(out.current_profit_upper))
    return refuse("raw packing response profit enclosure is not finite and positive");
  const long double profit_margin =
      lo((long double)out.lower_profit - out.current_profit_upper);
  const long double scale = std::max(
      {1.L, std::abs((long double)out.lower_profit),
       std::abs((long double)out.current_profit_upper)});
  if (!(profit_margin > settings.min_margin) ||
      !(profit_margin > hi((long double)settings.min_relative_improvement * scale)))
    return refuse("raw packing response has no independently strict profit improvement");
  for (int i = 0; i < d.item_count; ++i) {
    if (q[i] == 0) continue;
    const int col = leader_column(d, i);
    // DOWN shrinks the free region and cannot introduce a follower-optimal
    // interior point. Never drop a positive-support availability facet.
    const double threshold = down(lo(1.L - q[i]));
    const long double margin = lo((long double)threshold - point[col]);
    if (!finite(threshold) || !(margin > settings.min_margin))
      return refuse("raw packing response has no strict represented availability margin");
    Facet facet;
    facet.index.push_back(col);
    facet.value.push_back(1.);
    facet.upper = threshold;
    out.facets.push_back(std::move(facet));
  }
  Facet objective;
  objective.upper = out.lower_profit;
  for (int i = 0; i < d.item_count; ++i) {
    // ALL selected follower-profit terms, including q_i==0. Omitting a
    // positive term would enlarge this free set and could make it invalid.
    objective.index.push_back(nx + i);
    objective.value.push_back(d.p[i]);
  }
  out.facets.push_back(std::move(objective));
  out.valid = true;
  out.reason = "strict raw-feasible fixed-response free set certified for continuous followers";
  return out;
}

Result produce(const util::InstanceData& raw,
               const std::vector<double>& point, double wall,
               const Settings& settings) {
  const auto start = Clock::now();
  Result stats;
  auto finish = [&](const std::string& why) {
    stats.seconds = elapsed(start);
    stats.reason = why;
    return stats;
  };
  if (!ieee() || !valid_settings(settings) || std::isnan(wall) || wall <= 0 ||
      !finite(settings.time_limit) || settings.time_limit <= 0)
    return finish("raw packing response has no supported work allowance");
  const double limit = std::min({.25, wall, settings.time_limit});
  auto remaining = [&]() { return limit - elapsed(start); };
  try {
    vector_price_bound::Settings detect;
    detect.max_items = settings.max_items;
    detect.max_resources = settings.max_resources;
    detect.max_leader_budgets = settings.max_leader_budgets;
    Data data;
    std::string reason;
    if (!vector_price_bound::detect_density_packing(raw, data, reason, detect))
      return finish(reason);
    stats.matched = true;
    const int nx = raw.ul_num_primal_vars;
    if (!valid_data(data, nx, point, settings))
      return finish("raw packing response point/layout refused");
    if (!(remaining() > .001))
      return finish("raw packing response detection exhausted allowance");
    const LpModel model = follower_model(data, nx, point);
    auto lp_settings = util::aux_lp_settings(1, true, false);
    lp_settings.method = LpMethod::kDualSimplex;
    lp_settings.parallel = LpToggle::kOff;
    lp_settings.iteration_limit = settings.max_simplex_iterations;
    auto lp = util::make_aux_lp(LpBackendKind::kHiGHS, lp_settings);
    if (!lp || lp->loadModel(model) != LpReturn::kOk)
      return finish("raw packing response follower guidance model refused");
    const double reserve = std::min(.01, .1 * limit);
    const double allowance = remaining() - reserve;
    if (!(allowance > 0))
      return finish("raw packing response setup exhausted allowance");
    LpSolveRequest request;
    request.time_limit = allowance;
    request.iteration_limit = settings.max_simplex_iterations;
    request.method = LpMethod::kDualSimplex;
    request.presolve = LpToggle::kOff;
    LpSolveResult solved;
    ++stats.lp_solves;
    const auto status = lp->solve(request, solved);
    stats.lp_status = solved.native_status;
    stats.simplex_iterations = std::max<LpCount>(0, solved.simplex_iterations);
    stats.response_seconds = solved.seconds;
    if (status == LpReturn::kError ||
        lp->colValues().size() != size_t(data.item_count))
      return finish("raw packing response follower guidance unavailable");
    if (!(remaining() > 0))
      return finish("raw packing response solve exhausted allowance");
    std::vector<double> q = lp->colValues();
    for (int i = 0; i < data.item_count; ++i) {
      if (!finite(q[i])) return finish("raw packing response has nonfinite guidance");
      q[i] = std::clamp(q[i], 0., model.col_upper[i]);
    }
    double repair_scale = 1.;
    for (size_t r = 0; r < data.b.size(); ++r) {
      const long double load = resource_upper(data.follower_rows[r], q);
      if (!std::isfinite(load))
        return finish("raw packing response resource repair overflow");
      if (load > data.b[r])
        repair_scale = std::min(repair_scale,
            std::max(0., down(lo((long double)data.b[r] / load))));
    }
    if (repair_scale < 1.)
      for (double& value : q)
        if (value != 0) value = std::max(0., down(lo((long double)value * repair_scale)));
    const double lower = profit_lower(data, q);
    const double current = current_profit_upper(data, nx, point);
    if (!finite(lower) || !finite(current) || lower <= std::max(0., current))
      return finish("raw packing response guidance does not improve selected profit");
    // This ratio only guides a stricter strategy. It is not a proof: the
    // final represented q, all margins and its profit are rechecked below.
    const double shrink = std::clamp(
        .5 * (1. + std::max(0., current) / lower),
        .5, std::nextafter(1., 0.));
    for (double& value : q)
      if (value != 0) value = std::max(0., down(lo((long double)value * shrink)));
    if (!(remaining() > 0))
      return finish("raw packing response repair exhausted allowance");
    Result proof = certify_response(data, nx, point, q, settings);
    proof.matched = true;
    proof.lp_solves = stats.lp_solves;
    proof.lp_status = stats.lp_status;
    proof.simplex_iterations = stats.simplex_iterations;
    proof.response_seconds = stats.response_seconds;
    proof.seconds = elapsed(start);
    return proof;
  } catch (const std::exception& error) {
    return finish(error.what());
  }
}

}  // namespace highs::bilevel::core::packing_response_intersection
