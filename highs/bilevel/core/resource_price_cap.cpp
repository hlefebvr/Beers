#include <Highs.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/core/resource_price_cap.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "mip/HighsAuxiliarySolve.h"

namespace highs::bilevel::core::resource_price_cap {
namespace {
using Data = vector_price_bound::Data;
using Binding = packing_price_mixing_cuts::KktBinding;
using Clock = std::chrono::steady_clock;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double linf = std::numeric_limits<long double>::infinity();
long double lo(long double x) { return std::nextafter(x, -linf); }
long double hi(long double x) { return std::nextafter(x, linf); }
double up(long double x) {
  return x == 0 ? 0. : std::nextafter(static_cast<double>(x), inf);
}
bool finite(double x) { return std::isfinite(x) && std::abs(x) < kHighsInf; }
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
void check(HighsStatus status, const char* why) {
  if (status == HighsStatus::kError) throw std::runtime_error(why);
}
bool data_valid(const Data& d) {
  const int n = d.item_count;
  if (n <= 0 || n > 128 || d.p.size() != size_t(n) ||
      d.follower_rows.empty() || d.follower_rows.size() > 32 ||
      d.b.size() != d.follower_rows.size())
    return false;
  for (double p : d.p)
    if (!finite(p) || p <= 0) return false;
  for (size_t s = 0; s < d.b.size(); ++s) {
    if (!finite(d.b[s]) || d.b[s] <= 0) return false;
    int last = -1;
    for (const auto& e : d.follower_rows[s]) {
      if (e.column <= last || e.column >= n || !finite(e.value) || e.value < 0)
        return false;
      last = e.column;
    }
  }
  return true;
}
bool allowance(const Settings& s, double wall) {
  return ieee() && !std::isnan(wall) && wall > 0 &&
         std::isfinite(s.time_limit) && s.time_limit > 0;
}
Binding bind(const Highs& target, const util::InstanceData& raw,
             const util::InstanceData& built, int first, const Settings& s) {
  vector_price_bound::Settings detect;
  detect.max_items = std::min(128, s.max_items);
  detect.max_resources = std::min(32, s.max_resources);
  detect.max_leader_budgets = std::min(64, s.max_leader_budgets);
  auto result = packing_price_mixing_cuts::bind_original_kkt(
      target, raw, built, first, detect);
  if (!result.valid) return result;
  // Shared binding already checks zero lower bounds, actual stationarity,
  // full complementarity and nonnegative duals. Make the SD sign premise
  // explicit even for a contradictory negative built upper box.
  for (int j = raw.ul_num_primal_vars; j < raw.num_primal_vars; ++j)
    if (std::isnan(target.getLp().col_upper_[j]) ||
        target.getLp().col_upper_[j] < 0) {
      result.valid = false;
      result.reason = "resource price cap requires nonnegative follower upper bounds";
      return result;
    }
  return result;
}
Stats report(Stats stats, Clock::time_point start, const std::string& why,
             bool explicit_prices = false) {
  stats.seconds = elapsed(start);
  stats.reason = why;
  std::ostringstream out;
  out << std::setprecision(17)
      << (explicit_prices ? "[resource-price-cap-explicit]" : "[resource-price-cap]")
      << " matched=" << stats.matched << " added=" << stats.added
      << " mode=" << stats.mode << " lp_solves=" << stats.lp_solves
      << " simplex_iterations=" << stats.simplex_iterations
      << " lp_status=" << stats.lp_status << " upper=" << stats.upper
      << " omitted_tiny=" << stats.omitted_tiny
      << " unbounded_before=" << stats.unbounded_before
      << " finite_implied=" << stats.finite_implied
      << " seconds=" << stats.seconds << " source=" << stats.source
      << " reason=" << why << '\n';
  std::cout << out.str();
  return stats;
}
bool already_published(const Highs& target) {
  const auto& names = target.getLp().row_names_;
  return std::find(names.begin(), names.end(), "resource_price_cap") != names.end();
}
bool publish(Highs& target, const Binding& binding,
             const Certificate& certificate, Stats& stats) {
  if (!certificate.valid ||
      binding.resource_dual_columns.size() != binding.data.b.size())
    return false;
  double threshold = 0;
  check(target.getOptionValue("small_matrix_value", threshold),
        "resource price cap threshold");
  if (!finite(threshold) || threshold < 0) return false;
  threshold = std::nextafter(threshold, inf);
  std::map<int, double> entries;
  for (size_t s = 0; s < binding.data.b.size(); ++s) {
    const int col = binding.resource_dual_columns[s];
    if (target.getLp().col_upper_[col] >= kHighsInf) ++stats.unbounded_before;
    // Nonnegative lambda: dropping a positive tiny term weakens a <= row.
    // No finite-bound assumption or RHS compensation is needed.
    if (binding.data.b[s] <= threshold) {
      ++stats.omitted_tiny;
      continue;
    }
    entries[col] = binding.data.b[s];
  }
  if (entries.empty()) return false;
  std::vector<HighsInt> indices;
  for (const auto& e : entries) {
    indices.push_back(e.first);
    stats.original_columns.push_back(e.first);
    stats.coefficients.push_back(e.second);
  }
  const int row = target.getNumRow();
  check(target.addRow(-kHighsInf, certificate.upper, indices.size(),
                      indices.data(), stats.coefficients.data()),
        "resource price cap row");
  check(target.passRowName(row, "resource_price_cap"), "resource price cap name");
  if (target.getNumRow() != row + 1) return false;
  // Positive kept b_s and nonnegative other terms imply lambda_s<=U/b_s.
  // Only count caps representable strictly below the backend infinity.
  for (double b : stats.coefficients)
    if (finite(up(hi((long double)certificate.upper / b))))
      ++stats.finite_implied;
  stats.added = 1;
  stats.upper = certificate.upper;
  stats.certificate = certificate;
  return true;
}
bool lp_prices(const Data& d, double wall, const Settings& s,
               std::vector<double>& prices, Stats& stats) {
  const auto start = Clock::now();
  HighsLp lp;
  lp.num_col_ = d.item_count;
  lp.num_row_ = d.b.size();
  lp.col_lower_.assign(lp.num_col_, 0.);
  lp.col_upper_.assign(lp.num_col_, 1.);
  for (double p : d.p) lp.col_cost_.push_back(-p);
  lp.row_lower_.assign(lp.num_row_, -kHighsInf);
  lp.row_upper_ = d.b;
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_.push_back(0);
  for (const auto& row : d.follower_rows) {
    for (const auto& e : row) {
      lp.a_matrix_.index_.push_back(e.column);
      lp.a_matrix_.value_.push_back(e.value);
    }
    lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  }
  Highs solver;
  check(solver.setOptionValue("output_flag", false), "resource cap quiet LP");
  check(solver.setOptionValue("threads", 1), "resource cap one-thread LP");
  check(solver.setOptionValue("parallel", "off"), "resource cap serial LP");
  check(solver.setOptionValue("solver", "simplex"), "resource cap simplex LP");
  check(solver.setOptionValue("presolve", "off"), "resource cap LP presolve");
  check(solver.setOptionValue("simplex_iteration_limit",
                              std::min(200000, s.max_simplex_iterations)),
        "resource cap LP iteration allowance");
  check(solver.passModel(std::move(lp)), "resource cap packing model");
  const double remaining = std::min({1., s.lp_time_limit, wall}) - elapsed(start);
  if (!(remaining > 0)) return false;
  check(solver.setOptionValue("time_limit", remaining), "resource cap LP wall");
  ++stats.lp_solves;
  const auto status = solver.run();
  stats.simplex_iterations =
      std::max<HighsInt>(0, solver.getInfo().simplex_iteration_count);
  stats.lp_status = int(solver.getModelStatus());
  const auto& solution = solver.getSolution();
  if (status == HighsStatus::kError || !solution.dual_valid ||
      solution.row_dual.size() != d.b.size())
    return false;
  prices.resize(d.b.size());
  for (size_t r = 0; r < prices.size(); ++r) {
    if (!finite(solution.row_dual[r])) return false;
    prices[r] = std::max(0., -solution.row_dual[r]);
  }
  return true;
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_RESOURCE_PRICE_CAP_CUT", false); }
int guidance_mode() {
  const char* value = std::getenv("HBS_RESOURCE_PRICE_CAP_MODE");
  if (!value || !*value) return 1;
  char* end = nullptr;
  const long mode = std::strtol(value, &end, 10);
  return end && !*end && mode >= 0 && mode <= 1 ? int(mode) : 1;
}
Certificate certify_upper(const Data& d, const std::vector<double>& prices) {
  Certificate out;
  auto refuse = [&](const char* why) {
    out.reason = why;
    return out;
  };
  if (!ieee() || !data_valid(d) || prices.size() != d.b.size())
    return refuse("resource cap arithmetic/data/price dimensions refused");
  for (double p : prices)
    if (!finite(p) || p < 0)
      return refuse("resource cap requires finite nonnegative price guidance");
  out.prices = prices;
  std::vector<long double> load_lower(d.item_count, 0.);
  long double total_upper = 0.;
  for (size_t s = 0; s < d.b.size(); ++s) {
    if (prices[s] == 0) continue;
    total_upper = hi(total_upper + hi((long double)d.b[s] * prices[s]));
    for (const auto& e : d.follower_rows[s])
      if (e.value != 0)
        load_lower[e.column] =
            lo(load_lower[e.column] + lo((long double)e.value * prices[s]));
  }
  for (int j = 0; j < d.item_count; ++j) {
    const long double residual = hi((long double)d.p[j] - load_lower[j]);
    if (!std::isfinite(load_lower[j]) || !std::isfinite(residual))
      return refuse("resource cap nonfinite outward item residual");
    const double represented = residual > 0 ? up(residual) : 0.;
    if (!finite(represented))
      return refuse("resource cap residual cannot be represented");
    out.residual_upper.push_back(represented);
    if (represented != 0) total_upper = hi(total_upper + represented);
  }
  out.upper = up(total_upper);
  if (!finite(out.upper) || out.upper < 0)
    return refuse("resource cap upper cannot be represented");
  out.valid = true;
  out.reason = "full-box packing weak-dual upper independently enclosed upward";
  return out;
}
Stats add_price_cut(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first,
                    const std::vector<double>& prices, double wall,
                    const Settings& s) {
  Stats stats;
  stats.enabled = true;
  stats.mode = -1;
  stats.source = "explicit-prices";
  const auto start = Clock::now();
  auto finish = [&](const std::string& why) {
    return report(stats, start, why, true);
  };
  if (!allowance(s, wall)) return finish("no explicit resource cap allowance");
  const double cap = std::min({2., s.time_limit, wall});
  try {
    if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
      return finish("resource cap requires native HiGHS backend");
    const auto binding = bind(target, raw, built, first, s);
    if (!binding.valid) return finish(binding.reason);
    stats.matched = true;
    stats.data = binding.data;
    if (already_published(target)) return finish("resource cap already published");
    const auto proof = certify_upper(binding.data, prices);
    if (!proof.valid) return finish(proof.reason);
    if (!(cap - elapsed(start) > 0))
      return finish("explicit resource cap certificate exhausted allowance");
    publish(target, binding, proof, stats);
    return finish(stats.added ? "global resource cap published" :
                               "resource cap has no publishable resource terms");
  } catch (const std::exception& e) {
    return finish(e.what());
  }
}
Stats add_root_cut(Highs& target, const util::InstanceData& raw,
                   const util::InstanceData& built, int first, double wall,
                   const Settings& s) {
  Stats stats;
  stats.enabled = enabled();
  stats.mode = s.mode;
  if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto finish = [&](const std::string& why) { return report(stats, start, why); };
  if (!allowance(s, wall) || s.mode < 0 || s.mode > 1 ||
      (s.mode == 1 &&
       (s.max_simplex_iterations <= 0 || !std::isfinite(s.lp_time_limit) ||
        s.lp_time_limit <= 0)))
    return finish("no resource cap work allowance or unsupported mode");
  const double cap = std::min({2., s.time_limit, wall});
  auto remaining = [&]() { return cap - elapsed(start); };
  try {
    if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
      return finish("resource cap requires native HiGHS backend");
    if (s.mode == 1 && auxiliarySolveThreads() != 1)
      return finish("resource cap LP requires serial auxiliary scheduler");
    const auto binding = bind(target, raw, built, first, s);
    if (!binding.valid) return finish(binding.reason);
    stats.matched = true;
    stats.data = binding.data;
    if (already_published(target)) return finish("resource cap already published");
    auto proof = certify_upper(binding.data, std::vector<double>(binding.data.b.size(), 0.));
    if (!proof.valid) return finish(proof.reason);
    stats.source = s.mode == 0 ? "box" : "box-fallback";
    if (!(remaining() > 0)) return finish("resource cap binding exhausted allowance");
    if (s.mode == 1) {
      std::vector<double> prices;
      bool guidance = false;
      try {
        guidance = lp_prices(binding.data, remaining(), s, prices, stats);
      } catch (const std::exception&) {
        // The box certificate remains independently valid if LP setup fails.
      }
      if (!(remaining() > 0)) return finish("resource cap LP exhausted allowance");
      if (guidance) {
        auto candidate = certify_upper(binding.data, prices);
        if (candidate.valid && candidate.upper < proof.upper) {
          proof = std::move(candidate);
          stats.source = "packing-lp-prices";
        }
      }
    }
    if (!(remaining() > 0)) return finish("resource cap proof exhausted allowance");
    publish(target, binding, proof, stats);
    return finish(stats.added ? "global resource cap published" :
                               "resource cap has no publishable resource terms");
  } catch (const std::exception& e) {
    return finish(e.what());
  }
}
}  // namespace highs::bilevel::core::resource_price_cap
