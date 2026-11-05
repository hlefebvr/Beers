#include "mip/HighsPackingResponseIntersectionCuts.h"

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <utility>

#include "mip/HighsLpRelaxation.h"

namespace highs_packing_response_ic {
namespace {
using Clock = std::chrono::steady_clock;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double linf = std::numeric_limits<long double>::infinity();
long double down(long double x) { return std::nextafter(x, -linf); }
long double up(long double x) { return std::nextafter(x, linf); }
double upper_double(long double x) {
  return x == 0 ? 0. : std::nextafter(static_cast<double>(x), inf);
}
double lower_double(long double x) {
  return x == 0 ? 0. : std::nextafter(static_cast<double>(x), -inf);
}
bool finite(double x) { return std::isfinite(x) && std::abs(x) < kHighsInf; }
bool arithmetic() {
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
struct Interval {
  long double lower, upper;
  Interval(long double lo = 0., long double hi = 0.) : lower(lo), upper(hi) {}
};
Interval exact(double x) { return {(long double)x, (long double)x}; }
bool zero(Interval x) { return x.lower == 0 && x.upper == 0; }
Interval add(Interval a, Interval b) {
  if (zero(a)) return b;
  if (zero(b)) return a;
  if (a.lower == a.upper && b.lower == b.upper && a.lower == -b.lower)
    return {};  // exact cancellation of represented values
  return {down(a.lower + b.lower), up(a.upper + b.upper)};
}
Interval negative(Interval a) { return {-a.upper, -a.lower}; }
Interval subtract(Interval a, Interval b) { return add(a, negative(b)); }
Interval product(double a, double b) {
  if (a == 0 || b == 0) return {};
  if (a == 1) return exact(b);
  if (b == 1) return exact(a);
  if (a == -1) return exact(-b);
  if (b == -1) return exact(-a);
  const long double v = (long double)a * b;
  return {down(v), up(v)};
}
Interval scale(Interval a, int exponent) {
  if (zero(a)) return a;
  const long double lower = std::ldexp(a.lower, exponent);
  const long double upper = std::ldexp(a.upper, exponent);
  // Scaling representable endpoints by a power of two is exact whenever
  // the finite round trip succeeds. Otherwise keep outward enclosures.
  return {std::isfinite(lower) && std::ldexp(lower, -exponent) == a.lower ? lower : down(lower),
          std::isfinite(upper) && std::ldexp(upper, -exponent) == a.upper ? upper : up(upper)};
}
struct Bounds {
  long double lower, upper;
  Bounds(long double lo = -linf, long double hi = linf) : lower(lo), upper(hi) {}
};
long double bound_lower(double x) { return x <= -kHighsInf ? -linf : (long double)x; }
long double bound_upper(double x) { return x >= kHighsInf ? linf : (long double)x; }
bool bounds(double lower, double upper, Bounds& out) {
  if (std::isnan(lower) || std::isnan(upper) || lower >= kHighsInf ||
      upper <= -kHighsInf || lower > upper)
    return false;
  out = {bound_lower(lower), bound_upper(upper)};
  return true;
}
long double multiply_upper(long double coefficient, long double value) {
  if (coefficient == 0 || value == 0) return 0.;
  if (!std::isfinite(value))
    return std::signbit(coefficient) != std::signbit(value) ? -linf : linf;
  return up(coefficient * value);
}
long double maximum_product(Interval coefficient, Bounds box) {
  if (zero(coefficient)) return 0.;
  return std::max({multiply_upper(coefficient.lower, box.lower),
                   multiply_upper(coefficient.lower, box.upper),
                   multiply_upper(coefficient.upper, box.lower),
                   multiply_upper(coefficient.upper, box.upper)});
}
long double minimum_product(Interval coefficient, Bounds box) {
  return -maximum_product(negative(coefficient), box);
}
long double sum_upper(long double a, long double b) {
  if (b == 0) return a;
  if (a == 0) return b;
  return up(a + b);
}
struct Nonbasic {
  HighsInt index = -1;
  double anchor = 0.;
  int sign = 0;  // zero: fixed, otherwise t=sign*(v-anchor)>=0
};
bool settings_valid(const Settings& s) {
  return arithmetic() && std::isfinite(s.time_limit) && s.time_limit > 0 &&
         std::isfinite(s.min_margin) && s.min_margin >= 0 &&
         std::isfinite(s.min_violation) && s.min_violation >= 0 &&
         std::isfinite(s.small_matrix_value) && s.small_matrix_value >= 0 &&
         s.small_matrix_value < .1 && std::isfinite(s.max_dynamism) &&
         s.max_dynamism >= 1 && s.max_facets > 0 && s.max_inverse_rows > 0;
}
bool valid_facets(HighsInt n, const std::vector<Facet>& facets) {
  for (const auto& facet : facets) {
    if (!finite(facet.upper) || facet.index.size() != facet.value.size()) return false;
    HighsInt last = -1;
    for (size_t k = 0; k < facet.index.size(); ++k) {
      if (facet.index[k] <= last || facet.index[k] >= n || !finite(facet.value[k])) return false;
      last = facet.index[k];
    }
  }
  return true;
}
}  // namespace

Cut certify_cut(const HighsLp& input,
                const std::vector<LpBasisStatus>& column_status,
                const std::vector<LpBasisStatus>& row_status,
                const std::vector<Facet>& facets,
                const std::vector<std::vector<double>>& guides,
                const Settings& settings) {
  const auto start = Clock::now();
  Cut cut;
  auto finish = [&](const std::string& reason) {
    cut.seconds = elapsed(start);
    cut.reason = reason;
    return cut;
  };
  const HighsInt n = input.num_col_, m = input.num_row_;
  if (!settings_valid(settings) || n <= 0 || m < 0 || facets.empty() ||
      facets.size() > size_t(settings.max_facets) ||
      column_status.size() != size_t(n) || row_status.size() != size_t(m) ||
      guides.size() != facets.size() || !valid_facets(n, facets) ||
      input.col_lower_.size() != size_t(n) || input.col_upper_.size() != size_t(n) ||
      input.row_lower_.size() != size_t(m) || input.row_upper_.size() != size_t(m) ||
      size_t(n) + size_t(m) > settings.max_certificate_cells / facets.size())
    return finish("response IC dimensions, arithmetic, facets or work allowance refused");
  HighsLp lp = input;
  lp.a_matrix_.ensureRowwise();
  if (lp.a_matrix_.start_.size() != size_t(m) + 1 || lp.a_matrix_.start_.front() != 0 ||
      lp.a_matrix_.index_.size() != lp.a_matrix_.value_.size() ||
      lp.a_matrix_.start_.back() != HighsInt(lp.a_matrix_.value_.size()))
    return finish("response IC malformed LP matrix");
  std::vector<Bounds> box(size_t(n) + size_t(m));
  for (HighsInt j = 0; j < n; ++j)
    if (!bounds(lp.col_lower_[j], lp.col_upper_[j], box[j]))
      return finish("response IC invalid global column box");
  for (HighsInt r = 0; r < m; ++r) {
    if (!bounds(lp.row_lower_[r], lp.row_upper_[r], box[n + r]))
      return finish("response IC invalid global row box");
    Bounds activity{0., 0.};
    HighsInt last = -1;
    if (lp.a_matrix_.start_[r] > lp.a_matrix_.start_[r + 1])
      return finish("response IC unordered LP row starts");
    for (auto k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r + 1]; ++k) {
      const HighsInt j = lp.a_matrix_.index_[k];
      const double a = lp.a_matrix_.value_[k];
      if (j <= last || j >= n || !finite(a))
        return finish("response IC noncanonical or nonfinite LP row");
      last = j;
      if (a == 0) continue;
      const auto coefficient = exact(a);
      activity.lower = -sum_upper(-activity.lower, -minimum_product(coefficient, box[j]));
      activity.upper = sum_upper(activity.upper, maximum_product(coefficient, box[j]));
    }
    box[n + r].lower = std::max(box[n + r].lower, activity.lower);
    box[n + r].upper = std::min(box[n + r].upper, activity.upper);
    if (box[n + r].lower > box[n + r].upper)
      return finish("response IC global row activity box is empty");
  }
  std::vector<char> basic(size_t(n) + size_t(m), 0);
  std::vector<Nonbasic> nonbasic;
  HighsInt basics = 0;
  for (HighsInt j = 0; j < n + m; ++j) {
    const auto status = j < n ? column_status[j] : row_status[j - n];
    if (status == LpBasisStatus::kBasic) { basic[j] = 1; ++basics; continue; }
    const double lower = j < n ? lp.col_lower_[j] : lp.row_lower_[j - n];
    const double upper = j < n ? lp.col_upper_[j] : lp.row_upper_[j - n];
    Nonbasic coordinate;
    coordinate.index = j;
    if (lower == upper && finite(lower)) {
      coordinate.anchor = lower;
    } else if (status == LpBasisStatus::kLower && finite(lower)) {
      coordinate.anchor = lower;
      coordinate.sign = 1;
    } else if (status == LpBasisStatus::kUpper && finite(upper)) {
      coordinate.anchor = upper;
      coordinate.sign = -1;
    } else {
      return finish("response IC free or unanchored nonbasic coordinate refused");
    }
    nonbasic.push_back(coordinate);
    if (coordinate.sign) cut.nonbasic_index.push_back(j);
  }
  if (basics != m) return finish("response IC basis status count differs from row count");
  cut.alpha.assign(cut.nonbasic_index.size(), 0.);
  cut.min_branch_margin = inf;
  for (size_t f = 0; f < facets.size(); ++f) {
    if (!(elapsed(start) < settings.time_limit)) return finish("response IC certificate deadline");
    if (guides[f].size() != size_t(m)) return finish("response IC equality guide width differs");
    std::vector<Interval> residual(size_t(n) + size_t(m));
    for (size_t k = 0; k < facets[f].index.size(); ++k)
      residual[facets[f].index[k]] = exact(facets[f].value[k]);
    for (HighsInt r = 0; r < m; ++r) {
      const double w = guides[f][r];
      if (!finite(w)) return finish("response IC nonfinite equality guide");
      if (w == 0) continue;
      residual[n + r] = exact(w);  // g_row - w*(-I) is exactly w.
      for (auto k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r + 1]; ++k)
        residual[lp.a_matrix_.index_[k]] =
            subtract(residual[lp.a_matrix_.index_[k]], product(w, lp.a_matrix_.value_[k]));
    }
    long double basic_upper = 0., anchor_upper = 0.;
    BranchCertificate proof;
    for (HighsInt j = 0; j < n + m; ++j) {
      if (!std::isfinite(residual[j].lower) || !std::isfinite(residual[j].upper))
        return finish("response IC residual arithmetic overflow");
      if (!basic[j]) continue;
      basic_upper = sum_upper(basic_upper, maximum_product(residual[j], box[j]));
      proof.max_basic_residual = std::max(proof.max_basic_residual,
          upper_double(std::max(std::abs(residual[j].lower), std::abs(residual[j].upper))));
    }
    for (const auto& coordinate : nonbasic)
      anchor_upper = sum_upper(anchor_upper,
          maximum_product(residual[coordinate.index],
                          {(long double)coordinate.anchor, (long double)coordinate.anchor}));
    if (!std::isfinite(basic_upper) || !std::isfinite(anchor_upper))
      return finish("response IC unsafe unbounded basic residual or anchor");
    proof.basic_upper = upper_double(basic_upper);
    proof.anchor_upper = upper_double(anchor_upper);
    if (!finite(proof.basic_upper) || !finite(proof.anchor_upper))
      return finish("response IC branch constants cannot be represented");
    proof.lower_rhs = lower_double(down(down((long double)facets[f].upper - proof.basic_upper) - proof.anchor_upper));
    if (!finite(proof.lower_rhs) || !(proof.lower_rhs > settings.min_margin))
      return finish("response IC repaired branch margin is not strictly positive");
    cut.min_branch_margin = std::min(cut.min_branch_margin, proof.lower_rhs);
    size_t ray = 0;
    for (const auto& coordinate : nonbasic) {
      if (!coordinate.sign) continue;
      const auto r = residual[coordinate.index];
      const double kappa = upper_double(coordinate.sign > 0 ? r.upper : -r.lower);
      if (!finite(kappa)) return finish("response IC nonbasic branch coefficient overflow");
      if (settings.retain_certificate) proof.nonbasic_upper.push_back(kappa);
      if (kappa > 0) {
        const double alpha = upper_double(up((long double)kappa / proof.lower_rhs));
        if (!finite(alpha)) return finish("response IC normalized branch coefficient overflow");
        cut.alpha[ray] = std::max(cut.alpha[ray], alpha);
      }
      ++ray;
    }
    cut.branches.push_back(std::move(proof));
  }
  std::vector<Interval> coefficients(n);
  Interval anchor_sum;
  size_t ray = 0;
  for (const auto& coordinate : nonbasic) {
    if (!coordinate.sign) continue;
    const double coefficient = coordinate.sign * cut.alpha[ray++];
    if (coefficient == 0) continue;
    anchor_sum = add(anchor_sum, product(coefficient, coordinate.anchor));
    if (coordinate.index < n) {
      coefficients[coordinate.index] = add(coefficients[coordinate.index], exact(coefficient));
    } else {
      const HighsInt r = coordinate.index - n;
      for (auto k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r + 1]; ++k)
        coefficients[lp.a_matrix_.index_[k]] =
            add(coefficients[lp.a_matrix_.index_[k]], product(coefficient, lp.a_matrix_.value_[k]));
    }
  }
  Interval rhs = add(exact(1.), anchor_sum);
  long double max_coefficient = 0.;
  for (const auto& coefficient : coefficients)
    max_coefficient = std::max({max_coefficient, std::abs(coefficient.lower), std::abs(coefficient.upper)});
  if (!(max_coefficient > 0) || !std::isfinite(max_coefficient))
    return finish("response IC has no finite structural expansion");
  int exponent = 0;
  std::frexp(max_coefficient, &exponent);
  rhs = scale(rhs, -exponent);
  long double delivered_rhs = rhs.lower;
  double min_abs = inf, max_abs = 0.;
  for (HighsInt j = 0; j < n; ++j) {
    const auto coefficient = scale(coefficients[j], -exponent);
    double represented = static_cast<double>(coefficient.lower + (coefficient.upper - coefficient.lower) / 2.);
    if (!finite(represented)) return finish("response IC structural coefficient is not representable");
    if (std::abs(represented) <= settings.small_matrix_value) represented = 0.;
    const auto error = subtract(exact(represented), coefficient);
    const long double correction = minimum_product(error, box[j]);
    if (!std::isfinite(correction))
      return finish("response IC unsafe unbounded structural expansion error");
    if (correction != 0) delivered_rhs = down(delivered_rhs + correction);
    if (represented != 0) {
      cut.index.push_back(j);
      cut.value.push_back(represented);
      min_abs = std::min(min_abs, std::abs(represented));
      max_abs = std::max(max_abs, std::abs(represented));
    }
  }
  cut.rhs = lower_double(delivered_rhs);
  if (cut.index.empty() || !finite(cut.rhs) || max_abs > settings.max_dynamism * min_abs)
    return finish("response IC expansion is empty, nonfinite or ill-conditioned");
  // The LP interface fixes its native infinity threshold independently of
  // IEEE infinity. A finite certified row can cross that threshold after
  // coefficient normalization, and must not be pooled for later delivery.
  if (!(std::abs(cut.rhs) < kLpInfiniteBound))
    return finish("response IC structural RHS reaches native infinity threshold");
  if (!(elapsed(start) < settings.time_limit)) return finish("response IC expansion deadline");
  cut.valid = true;
  return finish("outside-free-set branches independently repaired over global LP boxes");
}

Cut generate_cut(HighsLpRelaxation& relaxation, const std::vector<Facet>& facets,
                 const Settings& settings) {
  const auto start = Clock::now();
  Cut failed;
  auto fail = [&](const std::string& reason) {
    failed.reason = reason;
    failed.seconds = elapsed(start);
    return failed;
  };
  if (!settings_valid(settings) || !relaxation.basisValid() || !relaxation.hasFactorization())
    return fail("response IC needs a current factorized basis and supported allowance");
  const HighsInt n = relaxation.numCols(), m = relaxation.numRows();
  if (facets.empty() || facets.size() > size_t(settings.max_facets) || !valid_facets(n, facets) ||
      size_t(n) + size_t(m) > settings.max_certificate_cells / facets.size())
    return fail("response IC native facets or work dimensions refused");
  const auto solution = relaxation.getSolution();
  if (!solution.value_valid || solution.col_value.size() != size_t(n))
    return fail("response IC current LP point is unavailable");
  const HighsInt* header = relaxation.basicHeader();
  if (!header && m) return fail("response IC basic header is unavailable");
  std::vector<HighsInt> basis_row(n, -1);
  for (HighsInt r = 0; r < m; ++r) {
    if (header[r] < 0 || header[r] >= n + m) return fail("response IC basic header index invalid");
    if (header[r] < n) basis_row[header[r]] = r;
  }
  std::map<HighsInt, std::vector<double>> inverse;
  std::vector<std::vector<double>> guides(facets.size(), std::vector<double>(m, 0.));
  for (size_t f = 0; f < facets.size(); ++f) {
    for (size_t k = 0; k < facets[f].index.size(); ++k) {
      if (!(elapsed(start) < settings.time_limit)) return fail("response IC basis guidance deadline");
      const HighsInt row = basis_row[facets[f].index[k]];
      const double weight = facets[f].value[k];
      if (row < 0 || weight == 0) continue;
      auto found = inverse.find(row);
      if (found == inverse.end()) {
        if (inverse.size() >= size_t(settings.max_inverse_rows))
          return fail("response IC inverse-row work limit");
        std::vector<double> values(m);
        if (relaxation.basisInverseRowDense(row, values.data()) != LpReturn::kOk)
          return fail("response IC basis inverse guidance unavailable");
        found = inverse.emplace(row, std::move(values)).first;
      }
      for (HighsInt r = 0; r < m; ++r) {
        // This is deliberately only guidance: all rounding is repaired
        // independently by certify_cut, including a badly perturbed inverse.
        guides[f][r] += weight * found->second[r];
        if (!finite(guides[f][r])) return fail("response IC nonfinite basis guidance");
      }
    }
  }
  HighsLp model;
  relaxation.exportLp(model);
  std::vector<LpBasisStatus> column_status, row_status;
  relaxation.getBasisStatuses(column_status, row_status);
  Settings remaining = settings;
  remaining.time_limit -= elapsed(start);
  if (!(remaining.time_limit > 0)) return fail("response IC basis guidance exhausted allowance");
  Cut cut = certify_cut(model, column_status, row_status, facets, guides, remaining);
  cut.inverse_rows = inverse.size();
  cut.seconds = elapsed(start);
  if (!cut.valid) return cut;
  long double activity_upper = 0.;
  for (size_t k = 0; k < cut.index.size(); ++k) {
    const double point = solution.col_value[cut.index[k]];
    if (!finite(point)) return fail("response IC nonfinite current LP value");
    activity_upper = sum_upper(activity_upper, product(cut.value[k], point).upper);
  }
  cut.violation = lower_double(down((long double)cut.rhs - activity_upper));
  if (!(cut.violation > settings.min_violation)) {
    cut.valid = false;
    cut.reason = "response IC repaired cut does not separate current LP point";
  }
  cut.seconds = elapsed(start);
  return cut;
}
}  // namespace highs_packing_response_ic
