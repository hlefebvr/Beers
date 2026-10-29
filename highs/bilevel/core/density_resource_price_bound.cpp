#include <Highs.h>
#include <bilevel/core/density_resource_price_bound.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>

#include <algorithm>
#include <cfenv>
#include <cctype>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace highs::bilevel::core::density_resource_price_bound {
namespace {
using Data = vector_price_bound::Data;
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
bool valid_data(const Data& d, int max_items) {
  if (max_items <= 0 || max_items > 2000 ||
      d.item_count <= 0 || d.item_count > max_items ||
      d.p.size() != size_t(d.item_count) || d.follower_rows.empty() ||
      d.follower_rows.size() > 32 || d.b.size() != d.follower_rows.size())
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
// Conservative membership is essential: an uncertain product includes the
// item. In particular, sorting rounded ratios never establishes exclusion.
bool certify_row(const Data& d, size_t r, double cap, RowCertificate& proof) {
  if (!finite(cap) || cap < 0) return false;
  long double load_upper = 0.;
  int high = 0;
  for (const auto& e : d.follower_rows[r]) {
    if (e.value == 0) continue;  // zero load cannot affect the certificate
    const long double product_lower = cap == 0 ? 0. :
        lo(static_cast<long double>(cap) * e.value);
    if (!std::isfinite(product_lower)) return false;
    if (static_cast<long double>(d.p[e.column]) > product_lower) {
      load_upper = hi(load_upper + e.value);
      ++high;
    }
  }
  const double represented_upper = up(load_upper);
  if (!finite(represented_upper) || !(represented_upper < d.b[r]))
    return false;
  proof.cap = cap;
  proof.high_load_upper = represented_upper;
  proof.possibly_high_items = high;
  return true;
}
std::string row_name(int local_row) {
  return "density_resource_price_bound_" + std::to_string(local_row);
}
void check(HighsStatus status, const char* reason) {
  if (status == HighsStatus::kError) throw std::runtime_error(reason);
}
}  // namespace

Activation activation() {
  const char* value = std::getenv("HBS_DENSITY_RESOURCE_PRICE_BOUND");
  if (!value || !*value) return Activation::kAutomatic;
  std::string word(value);
  std::transform(word.begin(), word.end(), word.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (word == "auto") return Activation::kAutomatic;
  return util::hbs_env_value_off("HBS_DENSITY_RESOURCE_PRICE_BOUND", value) ?
      Activation::kOff : Activation::kForce;
}
bool enabled() { return activation() != Activation::kOff; }
bool enabled_for(const util::InstanceData& raw, bool lp_lp) {
  const auto mode = activation();
  if (mode == Activation::kOff) return false;
  if (mode == Activation::kForce) return true;
  if (!lp_lp) return false;
  vector_price_bound::Settings settings;
  settings.max_items = 128;
  settings.max_resources = 32;
  settings.max_leader_budgets = 64;
  Data data;
  std::string why;
  return vector_price_bound::detect(raw, data, why, settings) && data.b.size() >= 3;
}

Certificate certify(const Data& d) { return certify(d, 128); }

Certificate certify(const Data& d, int max_items) {
  Certificate result;
  if (!ieee() || !valid_data(d, max_items)) {
    result.reason = "density cap requires supported arithmetic and positive-capacity nonnegative packing";
    return result;
  }
  for (size_t r = 0; r < d.b.size(); ++r) {
    std::vector<double> candidates{0.};
    for (const auto& e : d.follower_rows[r]) {
      if (e.value == 0) continue;
      const double candidate = up(hi(static_cast<long double>(d.p[e.column]) / e.value));
      if (finite(candidate)) candidates.push_back(candidate);
    }
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
    RowCertificate proof;
    bool valid = false;
    // Keep the legacy <=128-item scan byte-for-byte in its arithmetic.
    // For larger rows search the first passing candidate. With nonnegative
    // coefficients and fixed item order, rounded products are monotone;
    // conservative high membership and upward accumulated load can only
    // decrease. Strict ties and underflow retain uncertain items. The cap=0
    // special case also includes every positive-profit item. Product overflow
    // could turn a passing trial into refusal, so first establish finite
    // product-lowers at the largest candidate, otherwise use the old scan.
    bool monotone = d.item_count > 128;
    if (monotone)
      for (const auto& e : d.follower_rows[r])
        if (e.value > 0 && !std::isfinite(lo(
            static_cast<long double>(candidates.back()) * e.value)))
          monotone = false;
    if (monotone) {
      size_t begin = 0, end = candidates.size();
      while (begin < end) {
        const size_t middle = begin + (end - begin) / 2;
        RowCertificate trial;
        if (certify_row(d, r, candidates[middle], trial)) end = middle;
        else begin = middle + 1;
      }
      // Search/order never supplies the proof: recertify independently.
      valid = begin < candidates.size() &&
          certify_row(d, r, candidates[begin], proof);
    } else {
      for (double candidate : candidates)
        if (certify_row(d, r, candidate, proof)) {
          valid = true;
          break;
        }
    }
    if (!valid) {
      result.resources.clear();
      result.reason = "density cap has no finite represented strict high-load certificate";
      return result;
    }
    result.resources.push_back(proof);
  }
  result.valid = true;
  result.reason = "every resource has a strict outward-enclosed density certificate";
  return result;
}

Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first,
                    const Settings& settings) {
  Stats stats;
  stats.enabled = settings.enabled;
  if (!stats.enabled) return stats;
  try {
    if (!ieee() || util::aux_lp_backend(target) != LpBackendKind::kHiGHS) {
      stats.reason = "density cap requires supported arithmetic and native backend";
      return stats;
    }
    vector_price_bound::Settings detect;
    detect.max_items = std::min(2000, settings.max_items);
    detect.max_resources = std::min(32, settings.max_resources);
    detect.max_leader_budgets = std::min(64, settings.max_leader_budgets);
    const auto binding = packing_price_mixing_cuts::bind_density_original_kkt(
        target, raw, built, first, detect);
    if (!binding.valid) {
      stats.reason = binding.reason;
      return stats;
    }
    // This guard uses the actual binding, so a raw match alone cannot
    // silently activate automatic publication on a changed KKT model.
    if (settings.minimum_resources < 1 ||
        binding.data.b.size() < size_t(settings.minimum_resources)) {
      stats.reason = "density cap requires the selected minimum resource count";
      return stats;
    }
    stats.matched = true;
    const auto proof = certify(binding.data, detect.max_items);
    if (!proof.valid || proof.resources.size() != binding.resource_dual_columns.size()) {
      stats.reason = proof.reason;
      return stats;
    }
    const auto& names = target.getLp().row_names_;
    for (int local_row : binding.data.follower_row)
      if (std::find(names.begin(), names.end(), row_name(local_row)) != names.end()) {
        stats.reason = "density cap rows already published";
        return stats;
      }
    double threshold = 0.;
    check(target.getOptionValue("small_matrix_value", threshold), "density cap threshold read");
    if (!finite(threshold) || threshold < 0 || !(threshold < 1.)) {
      stats.reason = "density cap unit coefficient would be dropped";
      return stats;
    }
    double infinite_bound = 0.;
    check(target.getOptionValue("infinite_bound", infinite_bound), "density cap backend infinity read");
    for (const auto& resource : proof.resources)
      if (!(resource.cap < infinite_bound)) {
        stats.reason = "density cap RHS would become backend infinity";
        return stats;
      }
    stats.certificate = proof;
    for (size_t r = 0; r < proof.resources.size(); ++r) {
      const HighsInt column = binding.resource_dual_columns[r];
      const double coefficient = 1., cap = proof.resources[r].cap;
      const int row = target.getNumRow();
      if (target.getLp().col_upper_[column] >= kHighsInf) ++stats.unbounded_before;
      check(target.addRow(-kHighsInf, cap, 1, &column, &coefficient), "density cap row publication");
      ++stats.added;
      ++stats.finite_caps;
      stats.original_columns.push_back(column);
      stats.follower_rows.push_back(binding.data.follower_row[r]);
      stats.caps.push_back(cap);
      stats.capacities.push_back(binding.data.b[r]);
      check(target.passRowName(row, row_name(binding.data.follower_row[r])), "density cap row name");
    }
    stats.reason = "global all-optimal-selection density cap rows published";
  } catch (const std::exception& e) {
    stats.reason = e.what();
  }
  return stats;
}
}  // namespace highs::bilevel::core::density_resource_price_bound
