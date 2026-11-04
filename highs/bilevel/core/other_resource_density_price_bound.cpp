#include <Highs.h>
#include <bilevel/core/density_resource_price_bound.h>
#include <bilevel/core/other_resource_density_price_bound.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <utility>

#include "mip/HighsAuxiliarySolve.h"

namespace highs::bilevel::core::other_resource_density_price_bound {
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
bool valid_data(const Data& d, int max_items) {
  if (max_items < 1 || max_items > 2000 || d.item_count < 1 ||
      d.item_count > max_items || d.p.size() != size_t(d.item_count) ||
      d.b.empty() || d.b.size() > 32 || d.follower_rows.size() != d.b.size())
    return false;
  for (double p : d.p)
    if (!finite(p) || p <= 0) return false;
  for (size_t r = 0; r < d.b.size(); ++r) {
    if (!finite(d.b[r]) || d.b[r] <= 0) return false;
    int last = -1;
    for (const auto& e : d.follower_rows[r]) {
      if (e.column <= last || e.column >= d.item_count ||
          !finite(e.value) || e.value < 0)
        return false;
      last = e.column;
    }
  }
  return true;
}
std::vector<double> target_coefficients(const Data& d, int resource) {
  std::vector<double> f(d.item_count, 0.);
  for (const auto& e : d.follower_rows[resource]) f[e.column] = e.value;
  return f;
}
std::vector<char> high_items(const Data& d, const std::vector<double>& f,
                             double cap) {
  std::vector<char> high(d.item_count, 0);
  for (int i = 0; i < d.item_count; ++i) {
    // An ambiguous comparison retains the item. A zero target weight can
    // neither supply target consumption nor change the nonnegative residual.
    if (f[i] == 0) continue;
    const long double product_lower = cap == 0 ? 0. : lo((long double)cap * f[i]);
    if (!std::isfinite(product_lower)) return {};
    high[i] = (long double)d.p[i] > product_lower;
  }
  return high;
}
void check_status(HighsStatus status, const char* why) {
  if (status != HighsStatus::kOk) throw std::runtime_error(why);
}
bool guidance(const Data& d, int resource, double cap, double allowance,
               const Settings& settings, Stats& stats,
               std::vector<double>& prices) {
  const auto start = Clock::now();
  const auto f = target_coefficients(d, resource);
  const auto high = high_items(d, f, cap);
  if (high.size() != size_t(d.item_count)) return false;
  HighsLp lp;
  lp.num_col_ = d.item_count;
  lp.num_row_ = int(d.b.size()) - 1;
  const int expected_rows = lp.num_row_;
  lp.col_lower_.assign(d.item_count, 0.);
  for (int i = 0; i < d.item_count; ++i) {
    lp.col_upper_.push_back(high[i] ? 1. : 0.);
    lp.col_cost_.push_back(-f[i]);
  }
  lp.row_lower_.assign(lp.num_row_, -kHighsInf);
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_.assign(1, 0);
  for (int s = 0; s < int(d.b.size()); ++s) {
    if (s == resource) continue;
    lp.row_upper_.push_back(d.b[s]);
    for (const auto& e : d.follower_rows[s]) {
      lp.a_matrix_.index_.push_back(e.column);
      lp.a_matrix_.value_.push_back(e.value);
    }
    lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  }
  Highs solver;
  check_status(solver.setOptionValue("output_flag", false), "other-resource density quiet LP");
  check_status(solver.setOptionValue("threads", 1), "other-resource density serial LP");
  check_status(solver.setOptionValue("parallel", "off"), "other-resource density no parallel LP");
  check_status(solver.setOptionValue("solver", "simplex"), "other-resource density simplex LP");
  check_status(solver.setOptionValue("presolve", "off"), "other-resource density LP presolve");
  check_status(solver.setOptionValue("simplex_iteration_limit", settings.max_simplex_iterations),
          "other-resource density LP iterations");
  check_status(solver.passModel(std::move(lp)), "other-resource density guidance model");
  const double remaining = std::min(allowance, settings.lp_time_limit) - elapsed(start);
  if (!(remaining > 0)) return false;
  check_status(solver.setOptionValue("time_limit", remaining), "other-resource density LP deadline");
  ++stats.lp_solves;
  const auto status = solver.run();
  stats.simplex_iterations += std::max<HighsInt>(0, solver.getInfo().simplex_iteration_count);
  const auto& solution = solver.getSolution();
  if (status == HighsStatus::kError || !solution.dual_valid ||
      solution.row_dual.size() != size_t(expected_rows))
    return false;
  prices.assign(d.b.size(), 0.);
  int row = 0;
  for (int s = 0; s < int(d.b.size()); ++s) {
    if (s == resource) continue;
    const double value = solution.row_dual[row++];
    if (!finite(value)) return false;
    prices[s] = std::max(0., -value);
  }
  return true;
}
struct Search {
  std::vector<double> candidates;
  size_t begin = 0, end = 0;
  Certificate best;
};
std::string row_name(int row) {
  return "other_resource_density_price_bound_" + std::to_string(row);
}
bool publish(Highs& target, const packing_price_mixing_cuts::KktBinding& binding,
               const std::vector<Search>& searches, const std::vector<double>& old_caps,
               int max_items, Clock::time_point start, double allowance,
               Stats& stats) {
  // A staged model prevents an unexpected HiGHS warning/partial append from
  // leaving a malformed row in the live KKT model. Only unit coefficients
  // are published, and each actual stored row is checked before adoption.
  bool improvement = false;
  for (size_t r = 0; r < searches.size(); ++r)
    improvement |= searches[r].best.valid && searches[r].best.cap < old_caps[r];
  if (!improvement || !(elapsed(start) < allowance)) return false;
  Highs staged;
  check_status(staged.passOptions(target.getOptions()), "other-resource density staged options");
  check_status(staged.setOptionValue("output_flag", false), "other-resource density staged quiet");
  check_status(staged.passModel(target.getModel()), "other-resource density staged model");
  if (!(elapsed(start) < allowance)) return false;
  double threshold = 0., infinite_bound = 0.;
  check_status(target.getOptionValue("small_matrix_value", threshold), "other-resource density matrix threshold");
  check_status(target.getOptionValue("infinite_bound", infinite_bound), "other-resource density infinity");
  if (!finite(threshold) || threshold < 0 || !(threshold < 1.)) return false;
  const int first_row = staged.getNumRow();
  for (size_t r = 0; r < searches.size(); ++r) {
    const auto& saved = searches[r].best;
    if (!saved.valid || !(saved.cap < old_caps[r]) || !(saved.cap < infinite_bound)) continue;
    const auto proof = certify(binding.data, int(r), saved.cap, saved.prices, max_items);
    if (!proof.valid) return false;
    const int local_row = binding.data.follower_row[r];
    const auto& names = target.getLp().row_names_;
    if (std::find(names.begin(), names.end(), row_name(local_row)) != names.end()) continue;
    const HighsInt col = binding.resource_dual_columns[r];
    const double coefficient = 1.;
    const int row = staged.getNumRow();
    check_status(staged.addRow(-kHighsInf, proof.cap, 1, &col, &coefficient),
            "other-resource density staged cap append");
    check_status(staged.passRowName(row, row_name(local_row)), "other-resource density row name");
    stats.original_columns.push_back(col);
    stats.follower_rows.push_back(local_row);
    stats.old_caps.push_back(old_caps[r]);
    stats.caps.push_back(proof.cap);
    stats.certificates.push_back(proof);
  }
  if (stats.caps.empty()) return false;
  // Check the complete staged batch with one model copy, rather than one
  // full KKT copy per resource row.
  auto lp = staged.getLp();
  lp.a_matrix_.ensureRowwise();
  if (lp.num_row_ != first_row + int(stats.caps.size())) return false;
  for (size_t i = 0; i < stats.caps.size(); ++i) {
    const int row = first_row + i;
    const auto k = lp.a_matrix_.start_[row];
    if (lp.row_lower_[row] != -kHighsInf || lp.row_upper_[row] != stats.caps[i] ||
        lp.a_matrix_.start_[row + 1] != k + 1 ||
        lp.a_matrix_.index_[k] != stats.original_columns[i] ||
        lp.a_matrix_.value_[k] != 1.)
      return false;
  }
  if (!(elapsed(start) < allowance)) return false;
  check_status(target.passModel(staged.getModel()), "other-resource density cap adoption");
  stats.added = stats.caps.size();
  return true;
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND", false); }
double root_time_limit() {
  const char* value = std::getenv("HBS_OTHER_RESOURCE_DENSITY_SECONDS");
  if (!value || !*value) return 2.;
  char* end = nullptr;
  const double parsed = std::strtod(value, &end);
  return end && !*end && std::isfinite(parsed) && parsed >= 0 ? std::min(10., parsed) : 2.;
}
Certificate certify(const Data& d, int resource, double cap,
                    const std::vector<double>& prices, int max_items) {
  Certificate out;
  out.resource = resource;
  out.cap = cap;
  auto refuse = [&](const char* why) { out.reason = why; return out; };
  if (!ieee() || !valid_data(d, max_items) || resource < 0 ||
      resource >= int(d.b.size()) || !finite(cap) || cap < 0 ||
      prices.size() != d.b.size())
    return refuse("other-resource density arithmetic, dimensions or cap refused");
  for (double price : prices)
    if (!finite(price) || price < 0)
      return refuse("other-resource density requires finite nonnegative guidance");
  if (prices[resource] != 0)
    return refuse("target resource cannot enter its own consumption certificate");
  const auto f = target_coefficients(d, resource);
  const auto high = high_items(d, f, cap);
  if (high.size() != size_t(d.item_count))
    return refuse("other-resource density high-set product overflow");
  std::vector<long double> load_lower(d.item_count, 0.);
  long double upper = 0.;
  for (int s = 0; s < int(d.b.size()); ++s) {
    if (s == resource || prices[s] == 0) continue;
    upper = hi(upper + hi((long double)d.b[s] * prices[s]));
    for (const auto& e : d.follower_rows[s])
      if (e.value > 0 && high[e.column])
        load_lower[e.column] = lo(load_lower[e.column] + lo((long double)e.value * prices[s]));
  }
  for (int i = 0; i < d.item_count; ++i) {
    if (!high[i]) continue;
    ++out.possibly_high_items;
    const long double residual = hi((long double)f[i] - load_lower[i]);
    if (!std::isfinite(load_lower[i]) || !std::isfinite(residual))
      return refuse("other-resource density nonfinite consumption residual");
    if (residual > 0) upper = hi(upper + residual);
  }
  out.load_upper = up(upper);
  if (!finite(out.load_upper) || out.load_upper < 0 || !(out.load_upper < d.b[resource]))
    return refuse("other-resource high-set consumption upper is not strictly below capacity");
  out.prices = prices;
  out.valid = true;
  out.reason = "strict other-resource weak-dual support certificate for every optimal KKT selection";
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
    if (!stats.added) {
      stats.original_columns.clear();
      stats.follower_rows.clear();
      stats.old_caps.clear();
      stats.caps.clear();
      stats.certificates.clear();
    }
    stats.seconds = elapsed(start);
    stats.reason = why;
    return stats;
  };
  if (!ieee() || std::isnan(wall) || wall <= 0 ||
      !std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      !std::isfinite(settings.lp_time_limit) || settings.lp_time_limit <= 0 ||
      settings.max_lp_solves <= 0 || settings.max_simplex_iterations <= 0)
    return finish("other-resource density has no supported work allowance");
  const double cap = std::min({10., wall, settings.time_limit});
  auto remaining = [&]() { return cap - elapsed(start); };
  // Leave room for final independent proofs and staged model delivery.
  // Wall checks surround model copies/adoption; their noninterruptible
  // elapsed time remains included in Stats::seconds.
  const double publication_reserve = std::min(.1, cap * .1);
  try {
    if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS || auxiliarySolveThreads() != 1)
      return finish("other-resource density requires serial native LP backend");
    vector_price_bound::Settings detect;
    detect.max_items = std::min(2000, settings.max_items);
    detect.max_resources = std::min(32, settings.max_resources);
    detect.max_leader_budgets = std::min(64, settings.max_leader_budgets);
    const auto binding = packing_price_mixing_cuts::bind_density_original_kkt(
        target, raw, built, first, detect);
    if (!binding.valid) return finish(binding.reason);
    stats.matched = true;
    const auto base = density_resource_price_bound::certify(binding.data, detect.max_items);
    if (!base.valid) return finish(base.reason);
    std::vector<Search> searches(binding.data.b.size());
    std::vector<double> old_caps;
    for (size_t r = 0; r < searches.size(); ++r) {
      auto& search = searches[r];
      old_caps.push_back(base.resources[r].cap);
      search.candidates.push_back(0.);
      for (const auto& e : binding.data.follower_rows[r]) {
        if (e.value == 0) continue;
        const double candidate = up(hi((long double)binding.data.p[e.column] / e.value));
        if (finite(candidate) && candidate < old_caps.back()) search.candidates.push_back(candidate);
      }
      std::sort(search.candidates.begin(), search.candidates.end());
      search.candidates.erase(std::unique(search.candidates.begin(), search.candidates.end()), search.candidates.end());
      // end is a sentinel for the independently valid rowwise fallback.
      search.end = search.candidates.size();
    }
    bool active = true;
    while (active && remaining() > publication_reserve && stats.lp_solves < settings.max_lp_solves) {
      active = false;
      // Round-robin allocation gives every resource an initial trial before
      // any receives a second. Refused guidance only weakens the search.
      for (size_t r = 0; r < searches.size(); ++r) {
        auto& search = searches[r];
        if (search.begin >= search.end) continue;
        active = true;
        if (!(remaining() > publication_reserve) || stats.lp_solves >= settings.max_lp_solves) break;
        const size_t middle = search.begin + (search.end - search.begin) / 2;
        const double trial_cap = search.candidates[middle];
        std::vector<double> prices(binding.data.b.size(), 0.);
        auto proof = certify(binding.data, int(r), trial_cap, prices, detect.max_items);
        if (!proof.valid) {
          bool guided = false;
          try {
            guided = guidance(binding.data, int(r), trial_cap, remaining() - publication_reserve,
                              settings, stats, prices);
          } catch (const std::exception&) {
            // An LP error cannot invalidate an earlier independent proof.
          }
          if (guided) proof = certify(binding.data, int(r), trial_cap, prices, detect.max_items);
          else ++stats.refused_guidance;
        }
        if (proof.valid) {
          search.best = std::move(proof);
          search.end = middle;
        } else {
          search.begin = middle + 1;
        }
      }
    }
    // Completed certificates survive an exhausted guidance budget, but no
    // main-model mutation starts after the shared preparation deadline.
    if (!publish(target, binding, searches, old_caps, detect.max_items, start, cap, stats))
      return finish("other-resource density found no publishable improvement");
    return finish("strictly stronger all-optimal-selection resource caps published");
  } catch (const std::exception& e) {
    return finish(e.what());
  }
}
}  // namespace highs::bilevel::core::other_resource_density_price_bound
