#include <bilevel/core/radial_profit_cut.h>

#include <Highs.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <utility>

namespace highs::bilevel::core::radial_profit_cut {
namespace {
using Clock = std::chrono::steady_clock;
using Data = vector_price_bound::Data;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double ld_inf = std::numeric_limits<long double>::infinity();

long double lo(long double v) { return std::nextafter(v, -ld_inf); }
long double hi(long double v) { return std::nextafter(v, ld_inf); }
double down(long double v) { return std::nextafter(static_cast<double>(v), -inf); }
double up(long double v) { return std::nextafter(static_cast<double>(v), inf); }

bool validate(const Data& d, std::string& why) {
  if (d.item_count <= 0 || d.item_count > 2000 ||
      d.p.size() != std::size_t(d.item_count) || d.follower_rows.empty() ||
      d.follower_rows.size() != d.b.size() || d.follower_rows.size() > 64) {
    why = "profit cutoff requires bounded packing dimensions";
    return false;
  }
  for (double p : d.p) if (!std::isfinite(p) || p <= 0) {
    why = "profit cutoff requires finite positive profits";
    return false;
  }
  for (double b : d.b) if (!std::isfinite(b) || b <= 0) {
    why = "profit cutoff requires finite positive follower capacities";
    return false;
  }
  for (const auto& row : d.follower_rows) {
    if (row.empty()) {
      why = "profit cutoff refuses empty follower resources";
      return false;
    }
    int previous = -1;
    for (const auto& e : row) {
      if (e.column <= previous || e.column < 0 || e.column >= d.item_count ||
          !std::isfinite(e.value) || e.value <= 0) {
        why = "profit cutoff resource entries must be positive, finite and sorted";
        return false;
      }
      previous = e.column;
    }
  }
  return true;
}

// This selection is only a heuristic. Any finite nonnegative tau is safe
// because resource_upper recomputes a box-compensated certificate.
double choose_tau(const std::vector<double>& p, const std::vector<double>& g) {
  std::vector<int> positive;
  long double capacity = 0;
  for (int i = 0; i < int(g.size()); ++i) {
    if (g[i] < 0) capacity -= (long double)g[i];
    else if (g[i] > 0) positive.push_back(i);
  }
  std::sort(positive.begin(), positive.end(), [&](int a, int b) {
    const long double ra = (long double)p[a] / g[a];
    const long double rb = (long double)p[b] / g[b];
    return ra != rb ? ra > rb : a < b;
  });
  for (int i : positive) {
    if (capacity < (long double)g[i]) {
      const double tau = static_cast<double>((long double)p[i] / g[i]);
      return std::isfinite(tau) && tau >= 0 ? tau : 0.0;
    }
    capacity -= g[i];
  }
  return 0.0;
}

double resource_upper(const std::vector<double>& p,
                      const std::vector<double>& g, double tau) {
  long double sum = 0;
  for (int i = 0; i < int(p.size()); ++i) {
    const long double product_lo = lo((long double)tau * g[i]);
    const long double term_hi = hi((long double)p[i] - product_lo);
    if (!std::isfinite(term_hi)) return inf;
    if (term_hi > 0) sum = hi(sum + term_hi);
  }
  return up(sum);
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_RADIAL_PROFIT_CUT", false); }

CutResult compute_cut(const Data& data, double upper) {
  CutResult result;
  result.upper = upper;
  auto finish = [&](const std::string& why) {
    result.reason = why;
    return result;
  };
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return finish("profit cutoff requires IEEE floating-point semantics");
#endif
  if (std::fegetround() != FE_TONEAREST || !std::numeric_limits<double>::is_iec559 ||
      !std::numeric_limits<long double>::is_iec559)
    return finish("profit cutoff requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(upper) || upper < 0)
    return finish("profit cutoff requires a valid finite nonnegative objective upper bound");
  if (!validate(data, result.reason)) return finish(result.reason);
  const int n = data.item_count;
  long double total_lo = 0;
  for (double p : data.p) total_lo = lo(total_lo + p);
  if (!std::isfinite(total_lo)) return finish("nonfinite total profit lower bound");

  // The availability branch has p'a<=U. Every other branch gets its own
  // signed-knapsack upper bound; omitting any branch would be unsafe.
  double maximum = upper;
  result.terms = 1;
  for (std::size_t s = 0; s < data.follower_rows.size(); ++s) {
    std::vector<double> f(n, 0.0), g(n);
    for (const auto& e : data.follower_rows[s]) f[e.column] = e.value;
    for (int i = 0; i < n; ++i) {
      const long double bp_lo = lo((long double)data.b[s] * data.p[i]);
      const long double uf_hi = hi((long double)upper * f[i]);
      g[i] = down(lo(bp_lo - uf_hi));
      if (!std::isfinite(g[i])) return finish("nonfinite relaxed radial disjunct coefficient");
    }
    const double candidate = choose_tau(data.p, g);
    // tau=0 is an independently valid fallback if a candidate suffers
    // overflow or inaccurate ratio ordering. Only upper certificates count.
    double tau = 0.0;
    double bound = resource_upper(data.p, g, 0.0);
    if (candidate > 0) {
      const double trial = resource_upper(data.p, g, candidate);
      if (trial < bound) { bound = trial; tau = candidate; }
    }
    if (!std::isfinite(bound)) return finish("nonfinite signed-knapsack upper certificate");
    maximum = std::max(maximum, bound);
    result.tau.push_back(tau);
    ++result.terms;
  }
  const double total = down(total_lo);
  const double lower = down(lo((long double)total - maximum));
  if (!std::isfinite(total) || !std::isfinite(lower))
    return finish("nonfinite competitive leader-profit lower bound");
  result.availability_upper = maximum;
  result.profit_lower = std::max(0.0, lower);
  result.valid = true;
  return finish("all radial cutoff branches certified");
}

Stats add_root_cut(Highs& target, const util::InstanceData& raw, double wall_cap) {
  Stats stats;
  stats.enabled = enabled();
  if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto elapsed = [&]() { return std::chrono::duration<double>(Clock::now()-start).count(); };
  auto finish = [&](const std::string& why) {
    stats.reason = why;
    stats.seconds = elapsed();
    std::ostringstream values;
    values << std::setprecision(17) << " upper=" << stats.upper
           << " profit_lower=" << stats.profit_lower << " rhs=" << stats.rhs;
    std::cout << "[radial-profit-cut] matched=" << stats.matched
              << " added=" << stats.added << values.str()
              << " terms=" << stats.terms << " seed_lp_solves=" << stats.seed_lp_solves
              << " seconds=" << stats.seconds << " reason=" << why << '\n';
    return stats;
  };
  if (std::isnan(wall_cap) || wall_cap <= 0) return finish("no remaining root wall allowance");
  if (raw.ul_num_primal_vars <= 0 || target.getNumCol() < raw.num_primal_vars)
    return finish("target original primal prefix missing");
  const auto& types = target.getLp().integrality_;
  if (!types.empty()) {
    if (types.size() < std::size_t(raw.ul_num_primal_vars))
      return finish("target leader type layout is incomplete");
    for (int j = 0; j < raw.ul_num_primal_vars; ++j)
      if (types[j] != HighsVarType::kContinuous)
        return finish("requires continuous target leader variables for a valid upper seed");
  }
  if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
    return finish("profit cutoff currently supports the native HiGHS auxiliary backend only");
  Data data;
  std::string reason;
  if (!vector_price_bound::detect(raw, data, reason)) return finish(reason);
  stats.matched = true;
  const double remaining = wall_cap-elapsed();
  if (!(remaining > 0)) return finish("root wall allowance exhausted before upper seed");
  vector_price_bound::Settings seed_settings;
  seed_settings.time_limit = std::min(2.0, remaining);
  seed_settings.max_splits = 0;
  seed_settings.compact_relaxation = true;
  seed_settings.max_lp_solves = 100;
  seed_settings.max_simplex_iterations = 100000;
  const auto seed = vector_price_bound::compute_bound(data, seed_settings);
  stats.seed_lp_solves = seed.lp_solves;
  if (!seed.has_incumbent || !std::isfinite(seed.upper_bound) || seed.upper_bound < 0)
    return finish("no guarded feasible continuous-leader upper seed");
  if (!(wall_cap-elapsed() > 0)) return finish("root wall allowance exhausted after upper seed");
  static_cast<CutResult&>(stats) = compute_cut(data, seed.upper_bound);
  if (!stats.valid) return finish(stats.reason);
  if (!(wall_cap-elapsed() > 0)) return finish("root wall allowance exhausted before cut delivery");

  double threshold = 1e-9;
  target.getOptionValue("small_matrix_value", threshold);
  threshold = std::max(1e-9, threshold);
  long double rhs = stats.profit_lower;
  std::vector<std::pair<int, double>> entries;
  for (int i = 0; i < data.item_count; ++i) {
    if (data.p[i] <= threshold) rhs = lo(rhs - data.p[i]);
    else entries.push_back({data.leader_column.empty() ? i : data.leader_column[i], data.p[i]});
  }
  stats.rhs = down(rhs);
  if (entries.empty() || !(stats.rhs > 1e-8) || !std::isfinite(stats.rhs))
    return finish("competitive profit row is vacuous after coefficient compensation");
  std::sort(entries.begin(), entries.end());
  std::vector<int> index;
  std::vector<double> value;
  for (const auto& e : entries) { index.push_back(e.first); value.push_back(e.second); }
  util::hgs_add_constr(target, int(index.size()), index, value,
                     util::hgs_greater_equal(), stats.rhs, "radial_competitive_leader_profit");
  util::hgs_update(target);
  stats.added = 1;
  return finish(stats.reason);
}
}  // namespace highs::bilevel::core::radial_profit_cut
