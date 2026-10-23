#include <bilevel/core/response_cuts.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <utility>

#include <Highs.h>
#include <bilevel/core/det_effort.hpp>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/ll_row_view.hpp>
#include "lp_iface/LpSolverInterface.h"

namespace highs { namespace bilevel { namespace core { namespace response_cuts {
namespace {
using Clock = std::chrono::steady_clock;
struct Row {
  std::vector<int> index;
  std::vector<double> value;
  double rhs = 0.0;
};
struct Domain {
  int n = 0;
  int nx = 0;
  std::vector<Row> rows;
  std::vector<double> lower, upper, objective;
};

bool finite_bound(double v) {
  return std::isfinite(v) && std::abs(v) < kLpInfiniteBound;
}

double activity(const Row& row, const std::vector<double>& z) {
  long double value = 0.0;
  for (std::size_t p = 0; p < row.index.size(); ++p)
    value += (long double)row.value[p] * z[row.index[p]];
  return (double)value;
}

// A blocker support is a proof object. A rounded zero/negative dot product
// cannot silently stand for an uncertain genuinely positive blocker.
bool checked_direction_dot(const Row& row, const std::vector<double>& ray,
                            double& value) {
  long double sum = 0.0L, magnitude = 0.0L;
  bool any = false, exact_products = true;
  std::map<double, int> unmatched;
  for (std::size_t p = 0; p < row.index.size(); ++p) {
    const double a = row.value[p], b = ray[row.index[p]];
    if (a == 0.0 || b == 0.0) continue;
    any = true;
    const long double term = (long double)a * b;
    sum += term;
    magnitude += std::abs(term);
    const double product = a*b;
    if (!std::isfinite(product) || std::abs(product) < std::numeric_limits<double>::min() ||
        // A double FMA residual can round a half-subnormal error to zero.
        // Extended exponent range retains every product residual of double
        // operands. Without that range, refuse the exact-cancellation shortcut.
        std::numeric_limits<long double>::min_exponent >
            2 * (std::numeric_limits<double>::min_exponent -
                 std::numeric_limits<double>::digits) ||
        std::fma((long double)a, (long double)b,
                 -(long double)product) != 0.0L) exact_products = false;
    else {
      auto opposite = unmatched.find(-product);
      if (opposite != unmatched.end()) {
        if (--opposite->second == 0) unmatched.erase(opposite);
      } else ++unmatched[product];
    }
  }
  if (!any || (exact_products && unmatched.empty())) { value = 0.0; return true; }
  const long double uncertainty = 8.0L * std::numeric_limits<long double>::epsilon() *
                                  std::max(1.0L, magnitude) * (1.0L+row.index.size());
  if (std::abs(sum) <= uncertainty) return false;
  value = (double)sum;
  return std::isfinite(value) && value != 0.0;
}

bool build_domain(const util::InstanceData& data, Domain& domain,
                  std::string& reason) {
  domain.n = data.num_primal_vars;
  domain.nx = data.ul_num_primal_vars;
  if (domain.n <= domain.nx || domain.nx < 0 ||
      domain.n != domain.nx + data.ll_num_primal_vars ||
      data.primal_vars.size() != domain.n || data.Hl.num_nonzeros() ||
      data.Gl.num_nonzeros()) {
    reason = "unsupported follower dimensions/quadratic objective";
    return false;
  }
  domain.lower = data.primal_vars.lbs();
  domain.upper = data.primal_vars.ubs();
  domain.objective.assign(domain.n, 0.0);
  double objective_scale = 0.0;
  for (int p = 0; p < data.dl.num_nonzeros(); ++p) {
    const int j = data.dl.index(p);
    if (j >= domain.nx && j < domain.n) {
      domain.objective[j] += data.dl.value(p);
      objective_scale = std::max(objective_scale, std::abs(domain.objective[j]));
    }
  }
  if (!std::isfinite(objective_scale) || objective_scale == 0.0) {
    reason = "zero/nonfinite follower objective";
    return false;
  }
  for (double& value : domain.objective) value /= objective_scale;
  const util::LLRowView view = util::build_ll_row_view(data);
  for (int i = 0; i < data.ll_num_primal_constraints; ++i) {
    const int original_row = data.ul_num_primal_constraints + i;
    if (original_row < 0 || original_row >= (int)data.constraint_sense.size()) {
      reason = "invalid follower row sense index";
      return false;
    }
    const char sense = data.constraint_sense[original_row];
    if (sense != '<' && sense != '=') {
      reason = "follower rows must be normalized <= or equality";
      return false;
    }
    std::map<int, double> coefficients;
    double scale = 0.0;
    for (const auto& e : view.D[i]) coefficients[e.first] += e.second;
    for (const auto& e : view.C[i]) coefficients[e.first] += e.second;
    for (const auto& e : coefficients)
      if (e.first >= domain.nx) scale = std::max(scale, std::abs(e.second));
    if (scale == 0.0)
      for (const auto& e : coefficients) scale = std::max(scale, std::abs(e.second));
    if (scale == 0.0) scale = std::max(1.0, std::abs(view.rhs[i]));
    Row row;
    row.rhs = view.rhs[i] / scale;
    for (const auto& e : coefficients) {
      if (e.first < 0 || e.first >= domain.n || !std::isfinite(e.second)) {
        reason = "invalid follower column/coefficient";
        return false;
      }
      if (e.second != 0.0) {
        row.index.push_back(e.first);
        row.value.push_back(e.second / scale);
      }
    }
    if (!std::isfinite(row.rhs)) { reason = "nonfinite follower RHS"; return false; }
    domain.rows.push_back(row);
    if (sense == '=') {
      for (double& value : row.value) value = -value;
      row.rhs = -row.rhs;
      domain.rows.push_back(std::move(row));
    }
  }
  for (int j = 0; j < domain.n; ++j) {
    if (std::isnan(domain.lower[j]) || std::isnan(domain.upper[j]) ||
        domain.lower[j] > domain.upper[j]) {
      reason = "invalid original variable box";
      return false;
    }
    if (finite_bound(domain.lower[j]))
      domain.rows.push_back(Row{{j}, {-1.0}, -domain.lower[j]});
    if (finite_bound(domain.upper[j]))
      domain.rows.push_back(Row{{j}, {1.0}, domain.upper[j]});
  }
  return true;
}

LpModel make_model(int n, const std::vector<Row>& rows,
                   const std::vector<double>& costs,
                   const std::vector<double>& lower,
                   const std::vector<double>& upper,
                   int equality_rows = 0) {
  LpModel model;
  model.num_col = n;
  model.num_row = (int)rows.size();
  model.col_cost = costs;
  model.col_lower = lower;
  model.col_upper = upper;
  model.row_lower.assign(rows.size(), -kLpInf);
  model.row_upper.resize(rows.size());
  std::vector<std::vector<std::pair<int, double>>> columns(n);
  for (int i = 0; i < (int)rows.size(); ++i) {
    model.row_upper[i] = rows[i].rhs;
    if (i < equality_rows) model.row_lower[i] = rows[i].rhs;
    for (std::size_t p = 0; p < rows[i].index.size(); ++p)
      if (rows[i].value[p] != 0.0)
        columns[rows[i].index[p]].push_back({i, rows[i].value[p]});
  }
  model.a_start.push_back(0);
  for (const auto& column : columns) {
    for (const auto& e : column) {
      model.a_index.push_back(e.first);
      model.a_value.push_back(e.second);
    }
    model.a_start.push_back((int)model.a_index.size());
  }
  return model;
}

std::unique_ptr<LpSolverInterface> make_lp(LpBackendKind backend, int threads) {
  LpSettings settings = util::aux_lp_settings(threads, true);
  settings.primal_feasibility_tolerance = 1e-9;
  settings.dual_feasibility_tolerance = 1e-9;
  return util::make_aux_lp(backend, settings);
}

struct Budget {
  Stats& stats;
  double work_start, allowance, wall_limit;
  Clock::time_point started = Clock::now();
  Budget(Stats& s, double work, double wall)
      : stats(s), work_start(s.work), allowance(work), wall_limit(wall) {}
  double wall_left() const {
    return wall_limit - std::chrono::duration<double>(Clock::now() - started).count();
  }
  double work_left() const { return allowance - (stats.work - work_start); }
  bool solve(LpSolverInterface& lp) {
    if (!(wall_left() > 0.0) || !(work_left() > 0.0)) return false;
    LpSolveRequest request;
    request.time_limit = wall_left();
    request.work_limit = work_left();
    request.iteration_limit = 100000;
    LpSolveResult result;
    lp.solve(request, result);
    stats.work += result.work;
    return result.status == LpStatus::kOptimal && lp.primalValuesValid();
  }
};

bool primal_feasible(const Domain& domain, const std::vector<double>& point) {
  if ((int)point.size() != domain.n) return false;
  for (double v : point) if (!std::isfinite(v)) return false;
  for (const Row& row : domain.rows)
    if (activity(row, point) > row.rhs + 1e-8 * (1.0 + std::abs(row.rhs))) return false;
  return true;
}
}  // namespace

Cut separate_direction(const util::InstanceData& data,
                       const std::vector<double>& point,
                       const std::vector<double>& direction,
                       LpBackendKind backend, const Settings& settings,
                       double work_limit, double wall_limit, Stats* output_stats) {
  Stats temporary;
  Stats& stats = output_stats ? *output_stats : temporary;
  ++stats.attempts;
  Cut cut;
  auto refuse = [&](const std::string& reason) {
    cut.reason = reason;
    stats.last_refusal = reason;
    ++stats.rejected;
    return cut;
  };
  Domain domain;
  std::string reason;
  if (!build_domain(data, domain, reason)) return refuse(reason);
  if (!primal_feasible(domain, point) || (int)direction.size() != domain.n - domain.nx)
    return refuse("candidate/direction dimensions or primal feasibility");
  std::vector<double> ray(domain.n, 0.0);
  double scale = 0.0;
  for (double v : direction) {
    if (!std::isfinite(v)) return refuse("nonfinite direction");
    scale = std::max(scale, std::abs(v));
  }
  if (scale == 0.0) return refuse("zero direction");
  double improvement = 0.0;
  for (int j = domain.nx; j < domain.n; ++j) {
    ray[j] = direction[j - domain.nx] / scale;
    improvement += domain.objective[j] * ray[j];
  }
  if (!(improvement > 1e-8)) return refuse("direction does not improve normalized follower cost");
  std::vector<double> normalizers;
  for (int i = 0; i < (int)domain.rows.size(); ++i) {
    double k = 0.0;
    if (!checked_direction_dot(domain.rows[i], ray, k))
      return refuse("uncertain blocker sign under extreme cancellation");
    if (k > 0.0) {
      if (k < 1e-8) return refuse("near-tangent blocker; support is not truncated");
      cut.blockers.push_back(i);
      normalizers.push_back(k);
    }
  }
  const int n = domain.n, q = (int)domain.rows.size(), k = (int)cut.blockers.size();
  if (k == 0 || k > settings.max_blockers) return refuse("blocker support outside configured subset");
  const int lstart = n + 1;
  const long long size64 = (long long)lstart + (long long)k * q;
  if (size64 > settings.max_certificate_variables) return refuse("certificate size limit");
  const int size = (int)size64;
  std::vector<Row> rows(k * n + k);
  for (int i = 0; i < k; ++i) {
    const Row& blocker = domain.rows[cut.blockers[i]];
    for (int j = 0; j < n; ++j) {
      rows[i*n+j].index.push_back(j);
      rows[i*n+j].value.push_back(-normalizers[i]);
    }
    for (std::size_t p = 0; p < blocker.index.size(); ++p)
      rows[i*n+blocker.index[p]].rhs = blocker.value[p];
    Row& upper = rows[k*n+i];
    upper.index.push_back(n);
    upper.value.push_back(normalizers[i]);
    upper.rhs = blocker.rhs;
    for (int t = 0; t < q; ++t) {
      const int col = lstart + i*q+t;
      const Row& source = domain.rows[t];
      for (std::size_t p = 0; p < source.index.size(); ++p) {
        rows[i*n+source.index[p]].index.push_back(col);
        rows[i*n+source.index[p]].value.push_back(source.value[p]);
      }
      if (source.rhs != 0.0) {
        upper.index.push_back(col);
        upper.value.push_back(source.rhs);
      }
    }
  }
  std::vector<double> lower(size, 0.0), upper(size, kLpInf), cost(size, 0.0);
  for (int j = 0; j <= n; ++j) lower[j] = -kLpInf;
  for (int j = 0; j < n; ++j) cost[j] = -point[j];
  cost[n] = -1.0;
  auto lp = make_lp(backend, 1);
  if (!lp || lp->loadModel(make_model(size, rows, cost, lower, upper, k*n)) == LpReturn::kError)
    return refuse("certificate LP could not be constructed");
  Budget budget(stats, work_limit, wall_limit);
  ++stats.certificate_solves;
  if (!budget.solve(*lp)) return refuse("certificate LP not optimal within budget");
  const std::vector<double> solution = lp->colValues();
  if ((int)solution.size() != size) return refuse("certificate solution dimension mismatch");
  std::vector<double> a(solution.begin(), solution.begin()+n);
  long double beta = solution[n];
  for (double v : a) if (!std::isfinite(v)) return refuse("nonfinite cut coefficient");
  if (!std::isfinite((double)beta)) return refuse("nonfinite affine intercept");
  // Recheck/clamp every multiplier, then compensate coefficient residuals
  // against the original GLOBAL boxes. This is validity repair, never
  // truncation. A residual needing an infinite bound causes refusal.
  for (int i = 0; i < k; ++i) {
    std::vector<long double> error(n, 0.0L);
    std::vector<long double> identity_magnitude(n, 0.0L);
    long double lambda_h = 0.0L, arithmetic = 1.0L;
    for (int j = 0; j < n; ++j) {
      error[j] = -(long double)normalizers[i] * a[j];
      identity_magnitude[j] = std::abs(error[j]);
    }
    const Row& blocker = domain.rows[cut.blockers[i]];
    for (std::size_t p = 0; p < blocker.index.size(); ++p) {
      error[blocker.index[p]] -= blocker.value[p];
      identity_magnitude[blocker.index[p]] += std::abs((long double)blocker.value[p]);
    }
    for (int t = 0; t < q; ++t) {
      const double raw = solution[lstart+i*q+t];
      if (!std::isfinite(raw) || raw < -1e-9) return refuse("negative/nonfinite Farkas multiplier");
      const long double multiplier = std::max(0.0, raw);
      const Row& source = domain.rows[t];
      lambda_h += multiplier * source.rhs;
      arithmetic += std::abs(multiplier * source.rhs);
      for (std::size_t p = 0; p < source.index.size(); ++p) {
        error[source.index[p]] += multiplier * source.value[p];
        identity_magnitude[source.index[p]] += std::abs(multiplier * source.value[p]);
      }
    }
    long double minimum_error = 0.0L;
    for (int j = 0; j < n; ++j) {
      if (identity_magnitude[j] != 0.0L) {
        if (!finite_bound(domain.lower[j]) || !finite_bound(domain.upper[j]))
          return refuse("identity arithmetic uncertainty needs a finite original box");
        arithmetic += identity_magnitude[j] *
                      std::max(std::abs((long double)domain.lower[j]),
                               std::abs((long double)domain.upper[j]));
      }
      cut.certificate_residual = std::max(cut.certificate_residual,
                                         (double)(std::abs(error[j])/normalizers[i]));
      if (error[j] == 0.0L) continue;
      const double bound = error[j] > 0.0L ? domain.lower[j] : domain.upper[j];
      if (!finite_bound(bound)) return refuse("certificate residual requires an infinite box bound");
      minimum_error += error[j] * bound;
      arithmetic += std::abs(error[j] * bound);
    }
    const long double padding = 128.0L * std::numeric_limits<double>::epsilon() *
                                (arithmetic + std::abs((long double)blocker.rhs));
    beta = std::min(beta, ((long double)blocker.rhs-lambda_h+minimum_error-padding)/normalizers[i]);
  }
  // Round intercept downward, so converting long double cannot strengthen q.
  const double safe_beta = std::nextafter((double)beta, -kLpInf);
  long double violation = safe_beta;
  for (int j = 0; j < n; ++j) violation += (long double)a[j] * point[j];
  if (!std::isfinite((double)violation) || violation <= settings.min_violation)
    return refuse("no separating affine step minorant after certificate repair");
  double cut_scale = std::abs(safe_beta);
  for (double value : a) cut_scale = std::max(cut_scale, std::abs(value));
  if (!(cut_scale > 0.0)) return refuse("zero affine minorant");
  // Leave coefficients unscaled: another division would require another
  // residual compensation, and the native sink owns safe row normalization.
  for (int j = 0; j < n; ++j) if (a[j] != 0.0) {
    cut.indices.push_back(j);
    cut.values.push_back(a[j]);
  }
  cut.rhs = -safe_beta;
  cut.violation = (double)violation;
  cut.valid = true;
  return cut;
}

Stats add_root_cuts(Highs& target, Highs& hpr,
                    const util::InstanceData& data, double time_cap,
                    int threads, double wall_cap, const Settings& settings) {
  Stats stats;
  stats.enabled = util::hbs_env_on("HBS_RESPONSE_CUTS", false);
  if (!stats.enabled) return stats;
  const auto started = Clock::now();
  const double work_allowance = det_effort() ? time_cap * det_ticks_per_sec() : kLpInf;
  const double wall_allowance = det_effort() ? wall_cap : std::min(time_cap, wall_cap);
  Budget budget(stats, work_allowance, wall_allowance);
  Domain domain;
  std::string reason;
  const LpBackendKind backend = util::aux_lp_backend(target);
  auto finish = [&]() {
    stats.seconds = std::chrono::duration<double>(Clock::now()-started).count();
    std::cout << "[response-cuts] rounds=" << stats.rounds
              << " attempts=" << stats.attempts << " added=" << stats.added
              << " rejected=" << stats.rejected << " follower_solves=" << stats.follower_solves
              << " certificate_solves=" << stats.certificate_solves
              << " bound=" << stats.bound_before << " -> " << stats.bound_after
              << " work=" << stats.work << " seconds=" << stats.seconds;
    if (!stats.last_refusal.empty()) std::cout << " last_refusal=" << stats.last_refusal;
    std::cout << '\n';
    return stats;
  };
  if (!build_domain(data, domain, reason) || util::hgs_num_qnzs(target) > 0 ||
      hpr.getNumCol() != domain.n || target.getNumCol() < domain.n) {
    stats.last_refusal = reason.empty() ? "unsupported root model layout/objective" : reason;
    return finish();
  }
  auto closure = make_lp(backend, threads);
  auto follower = make_lp(backend, 1);
  HighsLp candidate_model = target.getLp();
  candidate_model.integrality_.clear();
  // A continuous KKT copy must also lose native complementarity/MIP routing.
  candidate_model.bilevel_.clear();
  if (!closure || !follower || util::aux_lp_load(*closure, std::move(candidate_model)) == LpReturn::kError) {
    stats.last_refusal = "root auxiliary LP could not be constructed";
    return finish();
  }
  std::vector<double> follower_cost = domain.objective;
  for (double& v : follower_cost) v = -v;
  if (follower->loadModel(make_model(domain.n, domain.rows, follower_cost,
                                    std::vector<double>(domain.n, -kLpInf),
                                    std::vector<double>(domain.n, kLpInf))) == LpReturn::kError) {
    stats.last_refusal = "genuine follower LP could not be constructed";
    return finish();
  }
  for (int iteration = 0; iteration <= settings.max_rounds; ++iteration) {
    if (!budget.solve(*closure)) { stats.last_refusal = "root closure LP budget/status"; break; }
    stats.bound_after = closure->objectiveValue();
    if (iteration == 0) stats.bound_before = stats.bound_after;
    if (iteration == settings.max_rounds) break;
    const std::vector<double>& full_point = closure->colValues();
    if ((int)full_point.size() < domain.n) { stats.last_refusal = "KKT candidate prefix missing"; break; }
    const std::vector<double> point(full_point.begin(), full_point.begin()+domain.n);
    if (!primal_feasible(domain, point)) { stats.last_refusal = "HPR point fails follower/domain rows"; break; }
    ++stats.rounds;
    if (domain.nx > 0 && follower->changeColBoundsRange(0, domain.nx-1,
                          point.data(), point.data()) == LpReturn::kError) {
      stats.last_refusal = "fixed leader bounds refused"; break;
    }
    ++stats.follower_solves;
    if (!budget.solve(*follower)) { stats.last_refusal = "genuine follower LP budget/status"; break; }
    const std::vector<double> response = follower->colValues();
    if (!primal_feasible(domain, response)) { stats.last_refusal = "follower response residual"; break; }
    std::vector<double> direction(domain.n-domain.nx);
    for (int j = domain.nx; j < domain.n; ++j) direction[j-domain.nx] = response[j]-point[j];
    Cut cut = separate_direction(data, point, direction, backend, settings,
                                 budget.work_left(), budget.wall_left(), &stats);
    // A full follower response can touch too many blocking rows. Try a
    // bounded deterministic menu of sparse improving rays; feasibility at
    // the candidate is NOT assumed, but is certified by the same minorant
    // LP. Zero-step/nonseparating sparse rays are harmless refusals.
    if (!cut.valid && settings.max_direction_trials > 1) {
      std::vector<int> order;
      for (int j = domain.nx; j < domain.n; ++j)
        if (direction[j-domain.nx] != 0.0) order.push_back(j-domain.nx);
      std::stable_sort(order.begin(), order.end(), [&](int j, int t) {
        const double sj = domain.objective[domain.nx+j]*direction[j];
        const double st = domain.objective[domain.nx+t]*direction[t];
        if (sj != st) return sj > st;
        return std::abs(direction[j]) > std::abs(direction[t]);
      });
      int trials = 1;
      const int single_allowance = std::max(1, (settings.max_direction_trials-1)/2);
      int single_trials = 0;
      for (int j : order) {
        if (trials >= settings.max_direction_trials || !(budget.work_left()>0.0) ||
            !(budget.wall_left()>0.0) || single_trials >= single_allowance) break;
        if (domain.objective[domain.nx+j]*direction[j] <= 0.0) continue;
        std::vector<double> sparse(direction.size(), 0.0);
        sparse[j] = direction[j];
        ++trials;
        ++single_trials;
        cut = separate_direction(data, point, sparse, backend, settings,
                                  budget.work_left(), budget.wall_left(), &stats);
        if (cut.valid) break;
      }
      std::vector<int> positive, negative, zero;
      for (int j : order) {
        const double contribution = domain.objective[domain.nx+j]*direction[j];
        if (contribution > 0.0 && positive.size() < 4) positive.push_back(j);
        if (contribution == 0.0 && zero.size() < 4) zero.push_back(j);
      }
      for (auto it = order.rbegin(); it != order.rend() && negative.size() < 4; ++it)
        if (domain.objective[domain.nx+*it]*direction[*it] < 0.0) negative.push_back(*it);
      std::vector<std::pair<int,int>> pairs;
      // Reserve trials for coordinated exchanges, including the follower
      // response's cost-worsening moves. Diagonal cycling samples several
      // positive and negative coordinates before revisiting one of them.
      for (const auto& partners : {negative, zero}) {
        if (positive.empty() || partners.empty()) continue;
        const int rounds = std::max((int)positive.size(), (int)partners.size());
        for (int offset = 0; offset < rounds; ++offset)
          for (int p = 0; p < (int)positive.size(); ++p) {
            const int j = positive[p], t = partners[(p+offset)%partners.size()];
            if (domain.objective[domain.nx+j]*direction[j] +
                domain.objective[domain.nx+t]*direction[t] > 0.0)
              pairs.push_back({j,t});
          }
      }
      for (int j = 0; j < (int)positive.size(); ++j)
        for (int t = j+1; t < (int)positive.size(); ++t)
          pairs.push_back({positive[j],positive[t]});
      for (const auto& pair : pairs) {
        if (cut.valid || trials >= settings.max_direction_trials ||
            !(budget.work_left()>0.0) || !(budget.wall_left()>0.0)) break;
        std::vector<double> sparse(direction.size(), 0.0);
        sparse[pair.first] = direction[pair.first];
        sparse[pair.second] = direction[pair.second];
        ++trials;
        cut = separate_direction(data, point, sparse, backend, settings,
                                  budget.work_left(), budget.wall_left(), &stats);
      }
    }
    if (!cut.valid) break;
    // Highs::addRow and the closure backend may remove tiny coefficients.
    // Remove them explicitly only with a weakening over RAW global bounds.
    double target_tiny = 1e-9;
    target.getOptionValue("small_matrix_value", target_tiny);
    const double tiny = std::max(1e-9, target_tiny);
    long double safe_rhs = cut.rhs;
    std::vector<int> clean_index;
    std::vector<double> clean_value;
    bool safe_install = true;
    for (std::size_t p = 0; p < cut.indices.size(); ++p) {
      const int j = cut.indices[p];
      const double coefficient = cut.values[p];
      if (std::abs(coefficient) <= tiny) {
        const double bound = coefficient > 0.0 ? domain.lower[j] : domain.upper[j];
        if (!finite_bound(bound)) { safe_install = false; break; }
        safe_rhs -= (long double)coefficient * bound;
      } else {
        clean_index.push_back(j);
        clean_value.push_back(coefficient);
      }
    }
    cut.indices = std::move(clean_index);
    cut.values = std::move(clean_value);
    cut.rhs = std::nextafter((double)safe_rhs, kLpInf);
    long double installed_violation = -cut.rhs;
    for (std::size_t p = 0; p < cut.indices.size(); ++p)
      installed_violation += (long double)cut.values[p] * point[cut.indices[p]];
    if (!safe_install || !std::isfinite(cut.rhs) || installed_violation <= settings.min_violation) {
      ++stats.rejected;
      stats.last_refusal = "safe cut-coefficient cleanup removed separation";
      break;
    }
    util::aux_lp_add_constr(*closure, (int)cut.indices.size(), cut.indices.data(),
                            cut.values.data(), util::hgs_less_equal(), cut.rhs);
    util::hgs_add_constr(target, (int)cut.indices.size(), cut.indices, cut.values,
                         util::hgs_less_equal(), cut.rhs,
                         "response_cut_"+std::to_string(stats.added));
    ++stats.added;
  }
  if (stats.added) util::hgs_update(target);
  return finish();
}

}}}}  // namespace highs::bilevel::core::response_cuts
