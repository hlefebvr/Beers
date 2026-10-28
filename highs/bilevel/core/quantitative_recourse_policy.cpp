#include <Highs.h>
#include <bilevel/core/quantitative_recourse_policy.h>

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "mip/HighsAuxiliarySolve.h"

namespace highs::bilevel::core::quantitative_recourse_policy {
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
bool finite(double x) { return std::isfinite(x) && std::abs(x) < kHighsInf; }
bool ieee() {
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::numeric_limits<double>::is_iec559 &&
         std::numeric_limits<long double>::is_iec559 &&
         std::fegetround() == FE_TONEAREST;
#endif
}
struct Interval {
  long double low, high;
};
Interval exact(double x) { return {x, x}; }
bool zero(Interval x) { return x.low == 0 && x.high == 0; }
Interval add(Interval x, Interval y) {
  if (zero(x)) return y;
  if (zero(y)) return x;
  return {lo(x.low + y.low), hi(x.high + y.high)};
}
Interval sub(Interval x, Interval y) { return add(x, {-y.high, -y.low}); }
Interval mul(Interval x, Interval y) {
  if (zero(x) || zero(y)) return {0, 0};
  const long double a = x.low * y.low, b = x.low * y.high, c = x.high * y.low,
                    d = x.high * y.high;
  return {lo(std::min({a, b, c, d})), hi(std::max({a, b, c, d}))};
}
Interval divide_positive(Interval x, double denominator) {
  return {lo(x.low / denominator), hi(x.high / denominator)};
}
double lower(Interval x) {
  if (!std::isfinite(x.low) || !std::isfinite(x.high) || x.low > x.high)
    throw std::runtime_error("recourse interval overflow or unordered bound");
  const double value = down(x.low);
  if (!finite(value))
    throw std::runtime_error("recourse lower enclosure cannot be represented");
  return value;
}
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}
void check(HighsStatus status, const char* why) {
  if (status == HighsStatus::kError) throw std::runtime_error(why);
}
struct Branch {
  int resource = -1;
  double constant = 0.;
  std::vector<double> diagonal, offset;
};
struct Domain {
  Data data;
  std::vector<double> leader_scale, resource_scale, c;
  std::vector<Branch> branches;
};
bool normalize(vector_price_bound::Row& row, double& rhs, double& scale) {
  double size = std::max(1., std::abs(rhs));
  for (const auto& e : row) size = std::max(size, e.value);
  scale = 1.;
  while (scale < size) scale *= 2.;
  auto divide = [&](double& value) {
    const double scaled = value / scale;
    if (!std::isfinite(scaled) ||
        (value != 0 && (scaled == 0 || scaled * scale != value)))
      return false;
    value = scaled;
    return true;
  };
  for (auto& e : row)
    if (!divide(e.value)) return false;
  return divide(rhs);
}
bool build(const Data& input, int receiver, const std::vector<double>& a,
           const std::vector<double>& y, const Settings& o, Domain& domain,
           std::string& why) {
  auto refuse = [&](const char* reason) {
    why = reason;
    return false;
  };
  if (!ieee())
    return refuse("recourse requires round-to-nearest IEEE arithmetic");
  const int n = input.item_count, k = int(input.follower_rows.size()),
            m = int(input.leader_rows.size());
  if (n <= 0 || n > std::min(128, o.max_items) || k <= 0 ||
      k > std::min(32, o.max_resources) ||
      m > std::min(64, o.max_leader_budgets) || receiver < 0 || receiver >= n ||
      input.p.size() != size_t(n) || input.b.size() != size_t(k) ||
      input.d.size() != size_t(m) || a.size() != size_t(n) ||
      y.size() != size_t(n) || o.max_terms < 1 || o.max_terms > 33)
    return refuse("recourse dimensions or structural allowance refused");
  for (int j = 0; j < n; ++j)
    if (!finite(input.p[j]) || input.p[j] <= 0 || !finite(a[j]) || a[j] < 0 ||
        a[j] > 1 || !finite(y[j]) || y[j] < 0 || y[j] > 1)
      return refuse(
          "recourse requires positive profits and finite boxed guidance");
  if (!input.leader_column.empty()) {
    if (input.leader_column.size() != size_t(n))
      return refuse("recourse leader mapping dimension differs");
    std::vector<bool> seen(n, false);
    for (int j : input.leader_column) {
      if (j < 0 || j >= n || seen[j])
        return refuse("recourse leader mapping is not bijective");
      seen[j] = true;
    }
  }
  if (!input.follower_row.empty() || !input.cap_row.empty()) {
    if (input.follower_row.size() != size_t(k) ||
        input.cap_row.size() != size_t(n))
      return refuse("recourse follower row maps are incomplete");
    std::vector<bool> seen(n + k, false);
    for (const auto* map : {&input.follower_row, &input.cap_row})
      for (int r : *map) {
        if (r < 0 || r >= n + k || seen[r])
          return refuse("recourse follower row maps overlap or repeat");
        seen[r] = true;
      }
  }
  for (int side = 0; side < 2; ++side) {
    const auto& rows = side ? input.follower_rows : input.leader_rows;
    const auto& bounds = side ? input.b : input.d;
    for (size_t r = 0; r < rows.size(); ++r) {
      if (!finite(bounds[r]) || bounds[r] < 0 || (side && bounds[r] == 0) ||
          (side && rows[r].empty()))
        return refuse("recourse packing row capacity refused");
      int previous = -1;
      for (const auto& e : rows[r]) {
        if (e.column <= previous || e.column >= n || !finite(e.value) ||
            e.value < 0)
          return refuse(
              "recourse rows must have sorted unique nonnegative coordinates");
        previous = e.column;
      }
    }
  }
  domain.data = input;
  domain.leader_scale.resize(m);
  domain.resource_scale.resize(k);
  for (int r = 0; r < m; ++r)
    if (!normalize(domain.data.leader_rows[r], domain.data.d[r],
                   domain.leader_scale[r]))
      return refuse("recourse exact leader normalization underflow");
  for (int s = 0; s < k; ++s)
    if (!normalize(domain.data.follower_rows[s], domain.data.b[s],
                   domain.resource_scale[s]))
      return refuse("recourse exact resource normalization underflow");
  try {
    for (int r = 0; r < m; ++r) {
      Interval sum = exact(0.);
      for (const auto& e : domain.data.leader_rows[r])
        sum = add(sum, exact(e.value));
      domain.c.push_back(lower(sub(sum, exact(domain.data.d[r]))));
    }
    // With q_i=0 and d=e_i, receiver completion is the minimum of its
    // availability cap and EVERY positive receiver-resource cap. Each branch
    // is C+h'a; lower enclosures of C,h weaken it because a>=0 and q>=0.
    // A zero receiver coefficient is the only resource that may be omitted.
    Branch cap;
    cap.diagonal = input.p;
    cap.offset.assign(n, 0.);
    cap.offset[receiver] = input.p[receiver];
    cap.diagonal[receiver] = 0.;
    domain.branches.push_back(cap);
    for (int s = 0; s < k; ++s) {
      double rate_denominator = 0.;
      for (const auto& e : domain.data.follower_rows[s])
        if (e.column == receiver) rate_denominator = e.value;
      if (rate_denominator == 0)
        continue;  // exactly nonincreasing; all positive rows retained
      const auto rate =
          divide_positive(exact(input.p[receiver]), rate_denominator);
      Branch resource;
      resource.resource = s;
      resource.offset.assign(n, 0.);
      resource.diagonal = input.p;
      resource.constant = lower(mul(rate, exact(domain.data.b[s])));
      for (const auto& e : domain.data.follower_rows[s])
        resource.diagonal[e.column] =
            lower(sub(exact(input.p[e.column]), mul(rate, exact(e.value))));
      resource.diagonal[receiver] =
          0.;  // q_receiver=0 WLOG, exact cancellation
      domain.branches.push_back(std::move(resource));
    }
  } catch (const std::exception& e) {
    why = e.what();
    return false;
  }
  if (domain.branches.size() > size_t(o.max_terms))
    return refuse("recourse all-term allowance refused");
  return true;
}

bool resource_feasible(const Data& d, const std::vector<double>& q,
                       long double& factor) {
  factor = 1.;
  bool feasible = true;
  for (size_t s = 0; s < d.follower_rows.size(); ++s) {
    Interval load = exact(0.);
    for (const auto& e : d.follower_rows[s])
      load = add(load, mul(exact(e.value), exact(q[e.column])));
    if (!std::isfinite(load.high))
      throw std::runtime_error("recourse q resource load overflow");
    if (load.high > d.b[s]) {
      feasible = false;
      factor = std::max(factor, hi(load.high / d.b[s]));
    }
  }
  return feasible;
}
Result prove(const Domain& domain, int receiver,
             const std::vector<double>& hint_q,
             const std::vector<double>& hint_v,
             const std::vector<std::vector<double>>& hint_lambda,
             const std::vector<double>& a, const std::vector<double>& y,
             const Settings& o) {
  Result out;
  out.receiver = receiver;
  out.expected_terms = int(domain.branches.size());
  const auto& d = domain.data;
  const int n = d.item_count, m = int(d.leader_rows.size());
  auto refuse = [&](const char* why) {
    out.reason = why;
    return out;
  };
  if (hint_q.size() != size_t(n) || hint_v.size() != size_t(n) ||
      hint_lambda.size() != domain.branches.size())
    return refuse("recourse q/v or all-term multiplier dimensions differ");
  out.q.resize(n);
  out.v.resize(n);
  for (int j = 0; j < n; ++j) {
    if (!finite(hint_q[j]) || !finite(hint_v[j]))
      return refuse("recourse q/v guidance is nonfinite");
    out.q[j] = std::clamp(hint_q[j], 0., 1.);
    out.v[j] = o.floor_only ? 0. : std::clamp(hint_v[j], 0., d.p[j]);
  }
  out.q[receiver] = 0.;
  try {
    bool feasible = false;
    for (int pass = 0; pass < 8; ++pass) {
      long double factor = 1.;
      if (resource_feasible(d, out.q, factor)) {
        feasible = true;
        break;
      }
      if (!std::isfinite(factor) || factor < 1)
        return refuse("recourse q scaling overflow");
      for (double& value : out.q)
        if (value > 0)
          value = std::max(0., down(lo((long double)value / factor)));
    }
    if (!feasible)
      return refuse(
          "recourse represented q could not certify resource feasibility");
    out.certificate.normalized_data = d;
    out.certificate.leader_scale = domain.leader_scale;
    out.certificate.resource_scale = domain.resource_scale;
    out.certificate.leader_rhs_lower = domain.c;
    // For any represented nonnegative lambda, boxed weak duality gives
    // C+c'lambda+sum_j min(0,h_j-v_j-(W'lambda)_j). Never use the selector
    // objective, mu values, or approximate dual-link equations as proof.
    double beta = inf;
    for (size_t t = 0; t < domain.branches.size(); ++t) {
      if (hint_lambda[t].size() != size_t(m))
        return refuse("recourse leader multiplier dimensions differ");
      const auto& branch = domain.branches[t];
      TermProof proof;
      proof.resource = branch.resource;
      proof.constant_lower = branch.constant;
      proof.lambda.resize(m);
      proof.h_lower.resize(n);
      Interval bound = exact(branch.constant);
      std::vector<Interval> residual(n, exact(0.));
      for (int j = 0; j < n; ++j) {
        proof.h_lower[j] =
            lower(add(exact(branch.offset[j]),
                      mul(exact(branch.diagonal[j]), exact(out.q[j]))));
        residual[j] = sub(exact(proof.h_lower[j]), exact(out.v[j]));
      }
      for (int r = 0; r < m; ++r) {
        if (!finite(hint_lambda[t][r]))
          return refuse("recourse multiplier guidance is nonfinite");
        const double weight = std::max(0., hint_lambda[t][r]);
        proof.lambda[r] = weight;
        bound = add(bound, mul(exact(domain.c[r]), exact(weight)));
        if (weight != 0)
          for (const auto& e : d.leader_rows[r])
            residual[e.column] =
                sub(residual[e.column], mul(exact(e.value), exact(weight)));
      }
      for (auto r : residual)
        bound = add(bound, {std::min(0.L, r.low), std::min(0.L, r.high)});
      proof.bound_lower = lower(bound);
      beta = std::min(beta, proof.bound_lower);
      out.certificate.terms.push_back(std::move(proof));
      ++out.terms;
    }
    out.beta = beta;
    Interval violation = exact(beta);
    for (int j = 0; j < n; ++j)
      violation = add(violation, sub(mul(exact(out.v[j]), exact(a[j])),
                                     mul(exact(d.p[j]), exact(y[j]))));
    out.violation = lower(violation);
    out.valid = true;
    out.reason =
        "all-term quantitative recourse minorant certified with outward bounds";
  } catch (const std::exception& e) {
    out.reason = e.what();
  }
  return out;
}
}  // namespace

Result certify(const Data& data, int receiver, const std::vector<double>& q,
               const std::vector<double>& v,
               const std::vector<std::vector<double>>& lambda,
               const std::vector<double>& a, const std::vector<double>& y,
               const Settings& settings) {
  const auto start = Clock::now();
  Result out;
  Domain domain;
  if (build(data, receiver, a, y, settings, domain, out.reason))
    out = prove(domain, receiver, q, v, lambda, a, y, settings);
  out.seconds = elapsed(start);
  return out;
}

Result separate(const Data& data, int receiver, const std::vector<double>& a,
                const std::vector<double>& y, double wall_cap,
                const Settings& settings) {
  const auto start = Clock::now();
  Result out;
  auto finish = [&](const std::string& why) {
    out.reason = why;
    out.seconds = elapsed(start);
    return out;
  };
  if (std::isnan(wall_cap) || wall_cap <= 0 ||
      !std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      settings.max_simplex_iterations <= 0)
    return finish("no quantitative recourse work allowance");
  if (auxiliarySolveThreads() != 1)
    return finish("quantitative recourse requires a one-thread scheduler");
  const double allowance = std::min({1., settings.time_limit, wall_cap});
  auto remaining = [&]() { return allowance - elapsed(start); };
  Domain domain;
  if (!build(data, receiver, a, y, settings, domain, out.reason))
    return finish(out.reason);
  const auto& d = domain.data;
  const int n = d.item_count, m = int(d.leader_rows.size()),
            k = int(d.follower_rows.size());
  const int T = int(domain.branches.size()), first = 2 * n + 1,
            columns = first + T * (m + n), rows = k + T * (n + 1);
  out.expected_terms = T;
  if (!(remaining() > 0))
    return finish("quantitative recourse preparation exhausted allowance");
  try {
    std::vector<std::vector<std::pair<int, double>>> matrix(rows);
    HighsLp lp;
    lp.num_col_ = columns;
    lp.num_row_ = rows;
    lp.col_cost_.assign(columns, 0.);
    lp.col_lower_.assign(columns, 0.);
    lp.col_upper_.assign(columns, kHighsInf);
    for (int j = 0; j < n; ++j) {
      lp.col_upper_[j] = j == receiver ? 0. : 1.;
      lp.col_upper_[n + 1 + j] = settings.floor_only ? 0. : d.p[j];
      lp.col_cost_[n + 1 + j] = -a[j];
    }
    lp.col_lower_[n] = -kHighsInf;
    lp.col_cost_[n] = -1.;
    lp.row_lower_.assign(rows, -kHighsInf);
    lp.row_upper_.assign(rows, 0.);
    for (int s = 0; s < k; ++s) {
      for (const auto& e : d.follower_rows[s])
        if (e.value != 0) matrix[s].push_back({e.column, e.value});
      lp.row_upper_[s] = d.b[s];
    }
    for (int t = 0; t < T; ++t) {
      const int base = first + t * (m + n), r = k + t * (n + 1);
      const auto& branch = domain.branches[t];
      for (int j = 0; j < n; ++j) {
        if (branch.diagonal[j] != 0)
          matrix[r + j].push_back({j, -branch.diagonal[j]});
        matrix[r + j].push_back({n + 1 + j, 1.});
        matrix[r + j].push_back({base + m + j, -1.});
        lp.row_upper_[r + j] = branch.offset[j];
      }
      for (int l = 0; l < m; ++l) {
        for (const auto& e : d.leader_rows[l])
          if (e.value != 0) matrix[r + e.column].push_back({base + l, e.value});
        if (domain.c[l] != 0) matrix[r + n].push_back({base + l, -domain.c[l]});
      }
      matrix[r + n].push_back({n, 1.});
      for (int j = 0; j < n; ++j) matrix[r + n].push_back({base + m + j, 1.});
      lp.row_upper_[r + n] = branch.constant;
    }
    lp.a_matrix_.format_ = MatrixFormat::kRowwise;
    lp.a_matrix_.start_.assign(1, 0);
    for (auto& row : matrix) {
      std::sort(row.begin(), row.end());
      for (const auto& e : row) {
        lp.a_matrix_.index_.push_back(e.first);
        lp.a_matrix_.value_.push_back(e.second);
      }
      lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
    }
    Highs selector;
    check(selector.setOptionValue("output_flag", false), "recourse quiet LP");
    check(selector.setOptionValue("solver", "simplex"), "recourse simplex LP");
    check(selector.setOptionValue("parallel", "off"), "recourse serial LP");
    check(selector.setOptionValue("threads", 1), "recourse one-thread LP");
    check(selector.setOptionValue("presolve", "off"), "recourse LP presolve");
    check(selector.setOptionValue("small_matrix_value", 1e-12),
          "recourse guidance threshold");
    check(selector.passModel(std::move(lp)), "recourse LP model");
    if (!(remaining() > 0))
      return finish("quantitative recourse setup exhausted allowance");
    check(selector.setOptionValue("time_limit", remaining()),
          "recourse LP wall allowance");
    check(selector.setOptionValue(
              "simplex_iteration_limit",
              std::min(200000, settings.max_simplex_iterations)),
          "recourse LP iteration allowance");
    ++out.lp_solves;
    const auto status = selector.run();
    out.simplex_iterations =
        std::max<HighsInt>(0, selector.getInfo().simplex_iteration_count);
    if (!(remaining() > 0))
      return finish(
          "quantitative recourse LP exhausted allowance before proof");
    const auto& solution = selector.getSolution();
    if (status == HighsStatus::kError || !solution.value_valid ||
        solution.col_value.size() != size_t(columns))
      return finish("no finite quantitative recourse LP guidance");
    std::vector<double> q(n), v(n);
    std::vector<std::vector<double>> lambda(T, std::vector<double>(m));
    for (int j = 0; j < n; ++j) {
      q[j] = solution.col_value[j];
      v[j] = solution.col_value[n + 1 + j];
    }
    for (int t = 0; t < T; ++t)
      for (int l = 0; l < m; ++l)
        lambda[t][l] = solution.col_value[first + t * (m + n) + l];
    auto certified = prove(domain, receiver, q, v, lambda, a, y, settings);
    certified.lp_solves = out.lp_solves;
    certified.simplex_iterations = out.simplex_iterations;
    out = std::move(certified);
    if (!(remaining() > 0)) {
      out.valid = false;
      out.certificate = Certificate();
      return finish("quantitative recourse proof exhausted allowance");
    }
    return finish(out.reason);
  } catch (const std::exception& e) {
    return finish(e.what());
  }
}
}  // namespace highs::bilevel::core::quantitative_recourse_policy
