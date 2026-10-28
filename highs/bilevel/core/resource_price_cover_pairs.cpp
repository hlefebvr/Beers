#include <Highs.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/core/resource_price_cover_pairs.h>
#include <bilevel/data/aux_lp.h>

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

namespace highs::bilevel::core::resource_price_cover_pairs {
namespace {
using Data = vector_price_bound::Data;
using Density = density_resource_price_bound::Certificate;
using Matrix = std::vector<std::vector<double>>;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double linf = std::numeric_limits<long double>::infinity();
long double lo(long double v) { return std::nextafter(v, -linf); }
long double hi(long double v) { return std::nextafter(v, linf); }
double up(long double v) { return v == 0 ? 0. : std::nextafter(static_cast<double>(v), inf); }
double reciprocal_down(double v) {
  return std::nextafter(static_cast<double>(lo(1.L / v)), 0.);
}
bool finite(double v) { return std::isfinite(v) && std::abs(v) < kHighsInf; }
bool ieee() {
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::numeric_limits<double>::is_iec559 &&
         std::numeric_limits<long double>::is_iec559 &&
         std::numeric_limits<long double>::digits >= std::numeric_limits<double>::digits &&
         std::fegetround() == FE_TONEAREST;
#endif
}
Matrix dense(const Data& d) {
  Matrix f(d.b.size(), std::vector<double>(d.item_count, 0.));
  for (size_t r = 0; r < d.b.size(); ++r)
    for (const auto& e : d.follower_rows[r]) f[r][e.column] = e.value;
  return f;
}
bool row_map_valid(const Data& d) {
  if (d.follower_row.empty()) return true;
  if (d.follower_row.size() != d.b.size()) return false;
  std::set<int> seen;
  for (int row : d.follower_row)
    if (row < 0 || !seen.insert(row).second) return false;
  return true;
}
int original_row(const Data& d, int r) {
  return d.follower_row.empty() ? r : d.follower_row[r];
}
PairCertificate certify(const Data& d, const Matrix& f, const Density& density,
                        int r, int s, double threshold) {
  PairCertificate proof;
  proof.anchor = r;
  proof.other = s;
  auto refuse = [&](const char* why) { proof.reason = why; return proof; };
  if (!density.valid || r < 0 || s < 0 || r == s ||
      r >= int(d.b.size()) || s >= int(d.b.size()))
    return refuse("price-cover pair requires distinct valid resource indices");
  const double mr = density.resources[r].cap, ms = density.resources[s].cap;
  if (!(mr > 0) || !(ms > 0) || !finite(threshold) || threshold < ms)
    return refuse("price-cover pair requires positive density caps and finite Ts>=Ms");
  const double dr = reciprocal_down(mr), ds = reciprocal_down(threshold);
  if (!finite(dr) || !finite(ds) || !(dr > 0) || !(ds > 0) ||
      !(hi(static_cast<long double>(mr) * dr) <= 1.L) ||
      !(hi(static_cast<long double>(threshold) * ds) <= 1.L) ||
      !(hi(static_cast<long double>(ms) * ds) <= 1.L))
    return refuse("price-cover normalized coefficients or zero-anchor branch refused");
  // This is an independent represented-row certificate. Candidate threshold
  // ordering and rounded ratio comparisons cannot exclude an outside item.
  long double outside = 0.;
  int covered = 0;
  for (int i = 0; i < d.item_count; ++i) {
    const long double r_need = hi(static_cast<long double>(d.p[i]) * dr);
    const long double s_need = hi(static_cast<long double>(d.p[i]) * ds);
    const bool in_j = std::isfinite(r_need) && std::isfinite(s_need) &&
                      f[r][i] >= r_need && f[s][i] >= s_need;
    if (in_j) ++covered;
    else if (f[r][i] != 0) outside = hi(outside + f[r][i]);
  }
  const double outside_upper = up(outside);
  if (!finite(outside_upper) || !(outside_upper < d.b[r]))
    return refuse("price-cover outside load is not strictly below anchor capacity");
  proof.valid = true;
  proof.anchor_cap = mr;
  proof.other_cap = ms;
  proof.threshold = threshold;
  proof.anchor_coefficient = dr;
  proof.other_coefficient = ds;
  proof.outside_load_upper = outside_upper;
  proof.covered_items = covered;
  proof.reason = "represented positive price-cover row independently certified for every optimal KKT selection";
  return proof;
}
PairCertificate choose(const Data& d, const Matrix& f, const Density& density, int r, int s) {
  PairCertificate refused;
  refused.anchor = r;
  refused.other = s;
  refused.reason = "price-cover pair has no finite certified threshold";
  const double mr = density.resources[r].cap, ms = density.resources[s].cap;
  if (!(mr > 0) || !(ms > 0)) return refused;
  std::vector<double> candidates{ms};
  for (int i = 0; i < d.item_count; ++i) {
    // Only rigorously eligible anchor items generate other-resource ratios.
    // The final represented-row certificate below independently rechecks J.
    if (f[r][i] == 0 || f[s][i] == 0 ||
        !(lo(static_cast<long double>(f[r][i]) * mr) >= d.p[i])) continue;
    const double t = up(hi(static_cast<long double>(d.p[i]) / f[s][i]));
    if (finite(t)) candidates.push_back(std::max(ms, t));
  }
  std::sort(candidates.begin(), candidates.end());
  candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
  for (double t : candidates) {
    auto proof = certify(d, f, density, r, s, t);
    if (proof.valid) return proof;
  }
  return refused;
}
// Compare positive Ts/Ms without overflowing even when long double has the
// binary64 exponent range. This ranks guidance only; it carries no proof.
std::pair<int, long double> threshold_ratio(const PairCertificate& p) {
  int te = 0, me = 0, qe = 0;
  const double tm = std::frexp(p.threshold, &te), mm = std::frexp(p.other_cap, &me);
  const long double q = std::frexp(static_cast<long double>(tm) / mm, &qe);
  return {te - me + qe, q};
}
bool identical(const PairCertificate& a, const PairCertificate& b) {
  return (a.anchor == b.anchor && a.other == b.other &&
          a.anchor_coefficient == b.anchor_coefficient && a.other_coefficient == b.other_coefficient) ||
         (a.anchor == b.other && a.other == b.anchor &&
          a.anchor_coefficient == b.other_coefficient && a.other_coefficient == b.anchor_coefficient);
}
void check(HighsStatus status, const char* why) {
  if (status == HighsStatus::kError) throw std::runtime_error(why);
}
}  // namespace

PairCertificate certify_pair(const Data& d, int r, int s, double threshold) {
  const auto density = density_resource_price_bound::certify(d);
  if (!ieee() || !density.valid) {
    PairCertificate refused;
    refused.reason = density.reason;
    return refused;
  }
  return certify(d, dense(d), density, r, s, threshold);
}
Selection select(const Data& d, const Settings& settings) {
  Selection out;
  out.density = density_resource_price_bound::certify(d);
  if (!ieee() || !out.density.valid || !row_map_valid(d)) {
    out.reason = "price-cover data, density proof, arithmetic or original row map refused";
    return out;
  }
  out.valid = true;
  const int limit = std::min(15, std::max(0, settings.max_rows));
  if (!limit) { out.reason = "price-cover selection disabled by row limit"; return out; }
  const auto f = dense(d);
  std::vector<int> anchors;
  for (int r = 0; r < int(d.b.size()); ++r) anchors.push_back(r);
  std::sort(anchors.begin(), anchors.end(), [&](int a, int b) {
    return original_row(d, a) < original_row(d, b);
  });
  for (int r : anchors) {
    PairCertificate best;
    for (int s : anchors) {
      if (r == s) continue;
      auto p = choose(d, f, out.density, r, s);
      if (!p.valid) { ++out.refused_pairs; continue; }
      ++out.certified_pairs;
      if (!best.valid || threshold_ratio(p) < threshold_ratio(best) ||
          (threshold_ratio(p) == threshold_ratio(best) && original_row(d, s) < original_row(d, best.other)))
        best = std::move(p);
    }
    if (!best.valid) continue;
    bool duplicate = false;
    for (const auto& p : out.pairs) duplicate |= identical(best, p);
    if (duplicate) { ++out.deduplicated; continue; }
    if (int(out.pairs.size()) < limit) out.pairs.push_back(std::move(best));
  }
  out.reason = out.pairs.empty() ? "no price-cover pairs certified" :
                                 "strongest normalized partner per anchor selected and deduplicated";
  return out;
}
Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first, const Settings& settings) {
  Stats stats;
  stats.enabled = settings.enabled;
  if (!stats.enabled) return stats;
  try {
    if (!ieee() || util::aux_lp_backend(target) != LpBackendKind::kHiGHS) {
      stats.reason = "price-cover pairs require supported arithmetic and native backend";
      return stats;
    }
    if (settings.max_rows <= 0) { stats.reason = "price-cover row limit is zero"; return stats; }
    vector_price_bound::Settings detect;
    detect.max_items = std::min(128, settings.max_items);
    detect.max_resources = std::min(32, settings.max_resources);
    detect.max_leader_budgets = std::min(64, settings.max_leader_budgets);
    const auto binding = packing_price_mixing_cuts::bind_original_kkt(target, raw, built, first, detect);
    if (!binding.valid) { stats.reason = binding.reason; return stats; }
    stats.matched = true;
    stats.selection = select(binding.data, settings);
    if (!stats.selection.valid) { stats.reason = stats.selection.reason; return stats; }
    for (const auto& name : target.getLp().row_names_)
      if (name.find("resource_price_cover_pair_") == 0) {
        stats.reason = "price-cover rows already published";
        return stats;
      }
    double small = 0., large = 0., infinity = 0.;
    check(target.getOptionValue("small_matrix_value", small), "price-cover small threshold read");
    check(target.getOptionValue("large_matrix_value", large), "price-cover large threshold read");
    check(target.getOptionValue("infinite_bound", infinity), "price-cover backend infinity read");
    if (!finite(small) || small < 0 || !(large > 0) || !(infinity > 1.)) {
      stats.reason = "price-cover backend thresholds refused";
      return stats;
    }
    // Nonnegative lambdas make dropping a positive coefficient a weakening.
    small = std::nextafter(small, inf);
    for (const auto& proof : stats.selection.pairs) {
      const int r = proof.anchor, s = proof.other;
      PublishedRow published;
      published.anchor = r;
      published.other = s;
      const std::map<int, double> entries{
          {binding.resource_dual_columns[r], proof.anchor_coefficient},
          {binding.resource_dual_columns[s], proof.other_coefficient}};
      std::vector<HighsInt> indices;
      bool bad = false;
      for (const auto& e : entries) {
        if (e.second <= small) { ++stats.omitted_tiny; continue; }
        if (!(e.second < large)) { bad = true; break; }
        indices.push_back(e.first);
        published.columns.push_back(e.first);
        published.coefficients.push_back(e.second);
      }
      if (bad || indices.empty()) { ++stats.refused_backend; continue; }
      bool duplicate = false;
      for (const auto& previous : stats.rows)
        duplicate |= previous.columns == published.columns && previous.coefficients == published.coefficients;
      if (duplicate) { ++stats.selection.deduplicated; continue; }
      const int row = target.getNumRow();
      check(target.addRow(-kHighsInf, 1., indices.size(), indices.data(), published.coefficients.data()),
            "price-cover row publication");
      ++stats.added;
      stats.rows.push_back(std::move(published));
      check(target.passRowName(row, "resource_price_cover_pair_" + std::to_string(binding.data.follower_row[r]) +
                                    "_" + std::to_string(binding.data.follower_row[s])), "price-cover row name");
    }
    stats.reason = stats.added ? "global all-optimal-selection price-cover rows published" :
                               "no publishable price-cover rows";
  } catch (const std::exception& e) { stats.reason = e.what(); }
  return stats;
}
}  // namespace highs::bilevel::core::resource_price_cover_pairs
