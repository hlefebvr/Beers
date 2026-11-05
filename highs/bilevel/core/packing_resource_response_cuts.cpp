#include <Highs.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/core/packing_resource_response_cuts.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace highs::bilevel::core::packing_resource_response_cuts {
namespace {
using Data = vector_price_bound::Data;
using Clock = std::chrono::steady_clock;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double linf = std::numeric_limits<long double>::infinity();
long double lo(long double v) { return std::nextafter(v, -linf); }
long double hi(long double v) { return std::nextafter(v, linf); }
double up(long double v) {
  return v == 0 ? 0. : std::nextafter(static_cast<double>(v), inf);
}
bool finite(double v) { return std::isfinite(v) && std::abs(v) < kHighsInf; }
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
void check_status(HighsStatus status, const char* why) {
  if (status != HighsStatus::kOk) throw std::runtime_error(why);
}
std::string row_name(int item) {
  return "packing_resource_response_" + std::to_string(item);
}
double profit_upper(const Data& d, const std::vector<double>& prices) {
  if (prices.size() != d.b.size()) return inf;
  std::vector<long double> loads_lower(d.item_count, 0.);
  long double upper = 0.;
  for (size_t r = 0; r < d.b.size(); ++r) {
    if (!finite(prices[r]) || prices[r] < 0) return inf;
    if (prices[r] == 0) continue;
    upper = hi(upper + hi((long double)d.b[r] * prices[r]));
    for (const auto& e : d.follower_rows[r])
      if (e.value > 0)
        loads_lower[e.column] =
            lo(loads_lower[e.column] + lo((long double)e.value * prices[r]));
  }
  for (int i = 0; i < d.item_count; ++i) {
    const long double residual = hi((long double)d.p[i] - loads_lower[i]);
    if (!std::isfinite(loads_lower[i]) || !std::isfinite(residual)) return inf;
    if (residual > 0) upper = hi(upper + residual);
  }
  const double represented = up(upper);
  return finite(represented) && represented >= 0 ? represented : inf;
}
double support_upper(const std::vector<double>& coefficients,
                     const std::vector<double>& capacities,
                     const density_resource_price_bound::Certificate& density,
                     double profit_upper, double theta) {
  if (!finite(theta) || theta < 0) return inf;
  long double upper = theta == 0 ? 0. : hi((long double)theta * profit_upper);
  for (size_t r = 0; r < capacities.size(); ++r) {
    const double cap = density.resources[r].cap;
    // Zero item coefficients or zero caps contribute exactly zero. The
    // remaining residual requires a LOWER enclosure of theta*b_s.
    if (coefficients[r] == 0 || cap == 0) continue;
    const long double product_lower = theta == 0 ? 0. :
        std::max(0.L, lo((long double)theta * capacities[r]));
    const long double residual_upper = hi((long double)coefficients[r] - product_lower);
    if (!std::isfinite(product_lower) || !std::isfinite(residual_upper)) return inf;
    if (residual_upper > 0)
      upper = hi(upper + hi((long double)cap * residual_upper));
  }
  const double represented = up(upper);
  return finite(represented) && represented >= 0 ? represented : inf;
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_PACKING_RESOURCE_RESPONSE_CUTS", false); }

Certificate certify(const Data& d, int max_items) {
  Certificate out;
  if (!ieee()) {
    out.reason = "packing response rows require supported round-to-nearest arithmetic";
    return out;
  }
  out.density = density_resource_price_bound::certify(d, max_items);
  if (!out.density.valid) {
    out.reason = out.density.reason;
    return out;
  }
  // Strong duality with genuine zero lower bounds and nonnegative upper
  // terms gives b'lambda<=p'y. Unit availability gives p'y<=sum p_i.
  // This aggregate holds for ALL optimal KKT selections, without an
  // incumbent, leader-budget certificate, or objective cutoff.
  long double profit_sum_upper = 0.;
  for (double p : d.p) profit_sum_upper = hi(profit_sum_upper + p);
  out.profit_box_upper = up(profit_sum_upper);
  if (!finite(out.profit_box_upper) || out.profit_box_upper < 0) {
    out.reason = "packing response unit-box profit upper cannot be represented";
    return out;
  }
  out.profit_upper = out.profit_box_upper;
  out.profit_prices.assign(d.b.size(), 0.);
  auto try_prices = [&](const std::vector<double>& prices) {
    const double candidate = profit_upper(d, prices);
    if (candidate < out.profit_upper) {
      out.profit_upper = candidate;
      out.profit_prices = prices;
    }
  };
  // Arbitrary nonnegative prices are guidance only. Their independently
  // enclosed weak-dual upper, not any optimization status, proves Q.
  for (size_t r = 0; r < d.b.size(); ++r) {
    std::vector<double> prices(d.b.size(), 0.);
    prices[r] = out.density.resources[r].cap;
    try_prices(prices);
  }
  for (double scale : {.5, 1., 2.}) {
    std::vector<double> prices(d.b.size(), 0.);
    for (size_t r = 0; r < d.b.size(); ++r)
      prices[r] = static_cast<double>((long double)scale * out.density.resources[r].cap / d.b.size());
    try_prices(prices);
  }
  if (out.profit_upper < out.profit_box_upper &&
      profit_upper(d, out.profit_prices) > out.profit_upper) {
    out.reason = "packing response full-box profit recertification failed";
    return out;
  }
  std::vector<long double> upper(d.item_count, 0.);
  std::vector<std::vector<double>> coefficients(d.item_count,
                                               std::vector<double>(d.b.size(), 0.));
  for (size_t r = 0; r < d.b.size(); ++r) {
    const double cap = out.density.resources[r].cap;
    for (const auto& e : d.follower_rows[r]) {
      if (e.value == 0) continue;
      coefficients[e.column][r] = e.value;
      if (cap > 0)
        upper[e.column] = hi(upper[e.column] + hi((long double)e.value * cap));
    }
  }
  for (int i = 0; i < d.item_count; ++i) {
    ItemCertificate item;
    item.item = i;
    item.resource_box_upper = item.resource_upper = up(upper[i]);
    if (!finite(item.resource_box_upper) || item.resource_box_upper < 0) {
      out.reason = "packing response resource upper is not finitely representable";
      return out;
    }
    std::vector<double> candidates;
    for (size_t r = 0; r < d.b.size(); ++r) {
      if (coefficients[i][r] == 0) continue;
      const double theta = up(hi((long double)coefficients[i][r] / d.b[r]));
      if (finite(theta)) candidates.push_back(theta);
    }
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
    for (double theta : candidates) {
      const double candidate = support_upper(coefficients[i], d.b, out.density,
                                             out.profit_upper, theta);
      if (candidate < item.resource_upper) {
        item.resource_upper = candidate;
        item.support_price = theta;
      }
    }
    // The chosen represented guide is independently evaluated once more;
    // candidate ordering and rounded breakpoints never establish validity.
    if (item.support_price > 0 &&
        support_upper(coefficients[i], d.b, out.density, out.profit_upper,
                      item.support_price) > item.resource_upper) {
      out.reason = "packing response aggregate support recertification failed";
      return out;
    }
    if (item.resource_upper > d.p[i]) {
      item.response_coefficient = up(hi((long double)item.resource_upper - d.p[i]));
      item.rhs = std::max(item.resource_upper,
                         up(hi((long double)d.p[i] + item.response_coefficient)));
      if (!finite(item.response_coefficient) || item.response_coefficient <= 0 ||
          !finite(item.rhs)) {
        out.reason = "packing response chord cannot be finitely represented";
        return out;
      }
      // Independent branch checks: no floating subtraction equality is
      // used as proof. The positive-y branch uses y<=1 and S<=p.
      if (item.rhs < item.resource_upper ||
          !(hi((long double)d.p[i] + item.response_coefficient) <= item.rhs)) {
        out.reason = "packing response represented chord failed branch enclosure";
        return out;
      }
      item.active = true;
    } else {
      item.rhs = item.resource_upper;
    }
    out.items.push_back(item);
  }
  out.valid = true;
  out.reason = "all-resource item chords independently enclosed for every optimal KKT selection";
  return out;
}

Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first, double wall,
                    const Settings& settings) {
  Stats stats;
  stats.enabled = settings.enabled;
  if (!settings.enabled) return stats;
  const auto start = Clock::now();
  auto finish = [&](const std::string& why) {
    if (!stats.added) stats.rows.clear();
    stats.seconds = elapsed(start);
    stats.reason = why;
    return stats;
  };
  if (!ieee() || std::isnan(wall) || wall <= 0 ||
      !std::isfinite(settings.time_limit) || settings.time_limit <= 0)
    return finish("packing response rows have no supported preparation allowance");
  const double allowance = std::min({2., wall, settings.time_limit});
  auto remaining = [&]() { return allowance - elapsed(start); };
  try {
    if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
      return finish("packing response rows require native backend");
    vector_price_bound::Settings detect;
    detect.max_items = std::min(2000, settings.max_items);
    detect.max_resources = std::min(32, settings.max_resources);
    detect.max_leader_budgets = std::min(64, settings.max_leader_budgets);
    const auto binding = packing_price_mixing_cuts::bind_density_original_kkt(
        target, raw, built, first, detect);
    if (!binding.valid) return finish(binding.reason);
    stats.matched = true;
    stats.resource_columns = binding.resource_dual_columns;
    stats.certificate = certify(binding.data, detect.max_items);
    if (!stats.certificate.valid) return finish(stats.certificate.reason);
    if (!(remaining() > 0)) return finish("packing response certification exhausted allowance");
    double threshold = 0., infinite_bound = 0.;
    check_status(target.getOptionValue("small_matrix_value", threshold), "packing response matrix threshold");
    check_status(target.getOptionValue("infinite_bound", infinite_bound), "packing response infinity");
    if (!finite(threshold) || threshold < 0)
      return finish("packing response invalid matrix threshold");
    threshold = std::nextafter(threshold, inf);
    std::vector<std::map<int, double>> terms(binding.data.item_count);
    for (size_t r = 0; r < binding.data.b.size(); ++r)
      for (const auto& e : binding.data.follower_rows[r])
        if (e.value > 0)
          terms[e.column].emplace(binding.resource_dual_columns[r], e.value);
    const int follower_first = raw.ul_num_primal_vars;
    for (const auto& item : stats.certificate.items) {
      if (!item.active || !(item.rhs < infinite_bound)) continue;
      const auto& names = target.getLp().row_names_;
      if (std::find(names.begin(), names.end(), row_name(item.item)) != names.end()) continue;
      if (!(item.response_coefficient > threshold)) continue;
      PublishedRow row;
      row.item = item.item;
      row.follower_column = follower_first + item.item;
      row.rhs = item.rhs;
      terms[item.item].emplace(row.follower_column, item.response_coefficient);
      for (const auto& term : terms[item.item]) {
        // Every dropped variable is nonnegative, so omitting a positive
        // tiny coefficient weakens this <= row without RHS compensation.
        if (term.second <= threshold) { ++stats.omitted_tiny; continue; }
        row.columns.push_back(term.first);
        row.coefficients.push_back(term.second);
      }
      // A pure y<=constant row after omission is redundant here. Keep no
      // such row merely to claim that this producer fired.
      if (row.columns.size() < 2) continue;
      stats.rows.push_back(std::move(row));
    }
    if (stats.rows.empty()) return finish("packing response rows have no nonredundant publishable item");
    if (!(remaining() > 0)) return finish("packing response preparation exhausted allowance");
    Highs staged;
    check_status(staged.passOptions(target.getOptions()), "packing response staged options");
    check_status(staged.setOptionValue("output_flag", false), "packing response staged quiet");
    check_status(staged.passModel(target.getModel()), "packing response staged model");
    if (!(remaining() > 0)) return finish("packing response model copy exhausted allowance");
    const int first_row = staged.getNumRow();
    for (const auto& row : stats.rows) {
      if (!(remaining() > 0)) return finish("packing response staged append exhausted allowance");
      std::vector<HighsInt> indices(row.columns.begin(), row.columns.end());
      const int at = staged.getNumRow();
      check_status(staged.addRow(-kHighsInf, row.rhs, indices.size(), indices.data(), row.coefficients.data()),
                   "packing response staged row append");
      check_status(staged.passRowName(at, row_name(row.item)), "packing response staged row name");
    }
    auto lp = staged.getLp();
    lp.a_matrix_.ensureRowwise();
    if (lp.num_row_ != first_row + int(stats.rows.size()))
      return finish("packing response actual staged row count differs");
    for (size_t i = 0; i < stats.rows.size(); ++i) {
      const int row = first_row + i;
      const auto& expected = stats.rows[i];
      const auto k = lp.a_matrix_.start_[row];
      if (lp.row_lower_[row] != -kHighsInf || lp.row_upper_[row] != expected.rhs ||
          lp.a_matrix_.start_[row + 1] - k != int(expected.columns.size()))
        return finish("packing response actual staged row bounds or size differ");
      for (size_t j = 0; j < expected.columns.size(); ++j)
        if (lp.a_matrix_.index_[k + j] != expected.columns[j] ||
            lp.a_matrix_.value_[k + j] != expected.coefficients[j])
          return finish("packing response actual staged row coefficient differs");
    }
    if (!(remaining() > 0)) return finish("packing response delivery check exhausted allowance");
    check_status(target.passModel(staged.getModel()), "packing response staged batch adoption");
    stats.added = stats.rows.size();
    return finish("global all-resource follower response rows published without auxiliary solves");
  } catch (const std::exception& e) {
    return finish(e.what());
  }
}
}  // namespace highs::bilevel::core::packing_resource_response_cuts
