#include <bilevel/core/optimized_radial_bound.h>

#include <Highs.h>
#include <bilevel/core/radial_policy_bound.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include "mip/HighsAuxiliarySolve.h"

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace highs::bilevel::core::optimized_radial_bound {
namespace {
using Clock = std::chrono::steady_clock;
using Data = vector_price_bound::Data;
using Row = vector_price_bound::Row;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double ld_inf = std::numeric_limits<long double>::infinity();
long double lo(long double v) { return std::nextafter(v, -ld_inf); }
long double hi(long double v) { return std::nextafter(v, ld_inf); }
double down(long double v) { return std::nextafter(static_cast<double>(v), -inf); }
double up(long double v) { return std::nextafter(static_cast<double>(v), inf); }
void check(HighsStatus status, const char* action) {
  if (status == HighsStatus::kError)
    throw std::runtime_error(std::string("HiGHS rejected ") + action);
}

bool validate(const Data& d, const Settings& o, std::string& reason) {
  if (d.item_count <= 0 || d.item_count > o.max_items ||
      d.p.size() != std::size_t(d.item_count) || d.follower_rows.empty() ||
      d.follower_rows.size() != d.b.size() || d.leader_rows.size() != d.d.size() ||
      d.follower_rows.size() > std::size_t(std::max(0, o.max_resources)) ||
      d.leader_rows.size() > std::size_t(std::max(0, o.max_leader_budgets))) {
    reason = "optimized radial size or dimension allowance refused";
    return false;
  }
  for (const auto* values : {&d.p, &d.b, &d.d})
    for (double v : *values) if (!std::isfinite(v) || v <= 0) {
      reason = "optimized radial requires finite positive profits and capacities";
      return false;
    }
  for (const auto* rows : {&d.leader_rows, &d.follower_rows})
    for (const Row& row : *rows) {
      int previous = -1;
      for (const auto& e : row) {
        if (e.column <= previous || e.column < 0 || e.column >= d.item_count ||
            !std::isfinite(e.value) || e.value <= 0) {
          reason = "optimized radial entries must be positive finite and sorted";
          return false;
        }
        previous = e.column;
      }
    }
  for (const Row& row : d.follower_rows)
    if (row.size() != std::size_t(d.item_count)) {
      reason = "optimized radial requires dense positive follower resources";
      return false;
    }
  return true;
}

void add_row(HighsLp& lp, const Row& row, double upper) {
  for (const auto& e : row) {
    if (!std::isfinite(e.value))
      throw std::runtime_error("nonfinite optimized radial LP coefficient");
    lp.a_matrix_.index_.push_back(e.column);
    lp.a_matrix_.value_.push_back(e.value);
  }
  lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  lp.row_lower_.push_back(-kHighsInf);
  lp.row_upper_.push_back(upper);
  ++lp.num_row_;
}

HighsLp trial_model(const Data& d, const std::vector<double>& c,
                    const std::vector<Row>& w_columns, double value) {
  const int n = d.item_count, m = int(c.size());
  const int terms = 1 + int(d.follower_rows.size()), block = m + n;
  HighsLp lp;
  lp.num_col_ = n + terms * block;
  lp.col_cost_.assign(lp.num_col_, 0.0);
  lp.col_lower_.assign(lp.num_col_, 0.0);
  lp.col_upper_.assign(lp.num_col_, kHighsInf);
  std::fill_n(lp.col_upper_.begin(), n, 1.0);
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_.assign(1, 0);
  for (int term = 0; term < terms; ++term) {
    const int start = n + term * block;
    for (int i = 0; i < n; ++i) {
      // Normalized resource rows improve conditioning. These floating
      // coefficients select candidates only; the original unscaled data
      // enter the independent outward residual certificate below.
      const double coefficient = term == 0 ? d.p[i] :
          d.p[i] - (value / d.b[term - 1]) * d.follower_rows[term - 1][i].value;
      Row row{{i, -coefficient}};
      for (const auto& e : w_columns[i]) row.push_back({start + e.column, e.value});
      row.push_back({start + m + i, -1.0});
      add_row(lp, row, 0.0);
    }
    Row row;
    for (int j = 0; j < m; ++j) row.push_back({start + j, -c[j]});
    for (int i = 0; i < n; ++i) row.push_back({start + m + i, 1.0});
    add_row(lp, row, term == 0 ? -value : 0.0);
  }
  return lp;
}

struct Certificate {
  bool valid = false;
  double lower = 0.0;
  double availability = 0.0;
  std::vector<double> theta;
};

// The LP supplies only arbitrary theta and nonnegative multipliers.
// For D={a in [0,1]: Wa>=c}, any mu>=0 gives
// min_D d'a >= c'mu + sum_i min(0,d_i-(W'mu)_i).
// All sums/products are enclosed before taking a minimum. In particular,
// no claimed LP primal feasibility, dual feasibility or objective is used.
Certificate certify(const Data& d, const std::vector<double>& c,
                    double trial, const HighsSolution& solution) {
  Certificate out;
  const int n = d.item_count, m = int(c.size());
  const int terms = 1 + int(d.follower_rows.size()), block = m + n;
  if (!solution.value_valid || solution.col_value.size() != std::size_t(n + terms * block))
    return out;
  out.theta.resize(n);
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(solution.col_value[i])) return out;
    out.theta[i] = std::clamp(solution.col_value[i], 0.0, 1.0);
  }
  auto residual_lower = [&](int term) {
    std::vector<long double> weighted_hi(n, 0.0L);
    long double constant_lo = 0.0L;
    for (int j = 0; j < m; ++j) {
      double mu = solution.col_value[n + term * block + j];
      if (!std::isfinite(mu)) return -ld_inf;
      mu = std::max(0.0, mu);
      // Scaling a chosen multiplier merely chooses another arbitrary
      // multiplier. Rounding here needs no feasibility assumption.
      if (term != 0) mu *= d.b[term - 1];
      if (!std::isfinite(mu)) return -ld_inf;
      constant_lo = lo(constant_lo + lo((long double)c[j] * mu));
      for (const auto& e : d.leader_rows[j])
        weighted_hi[e.column] = hi(weighted_hi[e.column] + hi((long double)e.value * mu));
    }
    long double bound_lo = constant_lo;
    for (int i = 0; i < n; ++i) {
      long double coefficient_lo = d.p[i];
      if (term != 0) {
        coefficient_lo = lo(lo((long double)d.b[term - 1] * d.p[i]) -
            hi((long double)trial * d.follower_rows[term - 1][i].value));
      }
      const long double cost_lo = lo(coefficient_lo * out.theta[i]);
      const long double residual_lo = lo(cost_lo - weighted_hi[i]);
      bound_lo = lo(bound_lo + std::min(0.0L, residual_lo));
    }
    return bound_lo;
  };
  const long double l0_lo = residual_lower(0);
  out.availability = down(l0_lo);
  if (!std::isfinite(out.availability) || !(out.availability > 0)) return out;
  double lower = out.availability;
  // Every resource is mandatory, including resources whose feasibility LP
  // rows were numerically redundant or dropped by the auxiliary solver.
  for (int s = 0; s < terms - 1; ++s) {
    const long double bs_lo = residual_lower(s + 1);
    long double ratio_lo = ld_inf;
    for (int i = 0; i < n; ++i)
      ratio_lo = std::min(ratio_lo, lo((long double)d.follower_rows[s][i].value / d.p[i]));
    // F_s(theta*a) >= min_i(F_si/p_i)*p'(theta*a)
    //                 >= ratio_lo*L0 > 0 on the entire leader domain.
    const long double denominator_lo = lo(ratio_lo * out.availability);
    if (!std::isfinite(bs_lo) || !std::isfinite(denominator_lo) || !(denominator_lo > 0))
      return out;
    const long double correction_lo = lo(std::min(0.0L, bs_lo) / denominator_lo);
    const double resource_lower = down(lo((long double)trial + correction_lo));
    if (!std::isfinite(resource_lower)) return out;
    lower = std::min(lower, resource_lower);
  }
  out.lower = std::max(0.0, lower);
  out.valid = true;
  return out;
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_OPTIMIZED_RADIAL_BOUND", false); }

Result compute_bound(const Data& data, double wall_cap, const Settings& settings) {
  Result result;
  const auto start = Clock::now();
  auto elapsed = [&]() { return std::chrono::duration<double>(Clock::now() - start).count(); };
  auto finish = [&](const std::string& reason) {
    result.reason = reason;
    result.seconds = elapsed();
    return result;
  };
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return finish("optimized radial certificate requires IEEE floating-point semantics");
#endif
  if (std::fegetround() != FE_TONEAREST || !std::numeric_limits<double>::is_iec559 ||
      !std::numeric_limits<long double>::is_iec559)
    return finish("optimized radial requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0 || settings.max_trials < 0 ||
      settings.max_lp_solves <= 0 || settings.max_simplex_iterations <= 0)
    return finish("no valid optimized radial work allowance");
  if (!validate(data, settings, result.reason)) return finish(result.reason);
  const double allowance = std::min(settings.time_limit, wall_cap);
  const int n = data.item_count, m = int(data.leader_rows.size());
  const int terms = 1 + int(data.follower_rows.size());
  result.expected_branches = terms;
  // Nonnegative follower packing always gives the safe zero fallback.
  result.valid = true;
  try {
    std::vector<double> c(m);
    std::vector<Row> w_columns(n);
    long long w_entries = 0;
    for (int j = 0; j < m; ++j) {
      long double sum_lo = 0.0L;
      for (const auto& e : data.leader_rows[j]) {
        sum_lo = lo(sum_lo + e.value);
        w_columns[e.column].push_back({j, e.value});
        ++w_entries;
      }
      c[j] = down(lo(sum_lo - data.d[j]));
      if (!std::isfinite(c[j])) return finish("nonfinite optimized radial availability budget");
    }
    // The uniform policy is independently certified by its complete branch
    // method. Its solves, iterations and time count toward this same call.
    radial_policy_bound::Settings uniform;
    uniform.time_limit = std::min(1.0, allowance * 0.2);
    uniform.max_items = settings.max_items;
    uniform.max_resources = settings.max_resources;
    uniform.max_leader_budgets = settings.max_leader_budgets;
    uniform.max_lp_solves = settings.max_lp_solves;
    uniform.max_simplex_iterations = settings.max_simplex_iterations;
    radial_policy_bound::BoundResult baseline;
    const long long uniform_nonzeros = 3LL * n + w_entries + m;
    if (n + 1 <= settings.max_lp_columns && m + n + 1 <= settings.max_lp_rows &&
        uniform_nonzeros <= settings.max_lp_nonzeros)
      baseline = radial_policy_bound::compute_bound(data, allowance - elapsed(), uniform);
    result.lp_solves += baseline.lp_solves;
    result.simplex_iterations += baseline.simplex_iterations;
    if (baseline.valid) {
      result.uniform_valid = true;
      result.uniform_lower_bound = baseline.lower_bound;
      result.lower_bound = baseline.lower_bound;
      result.availability_lower_bound = baseline.linear_lower_bound;
      result.branches = baseline.branches;
      result.theta.assign(n, 1.0);
    }
    const long long columns = n + (long long)terms * (m + n);
    const long long rows = (long long)terms * (n + 1);
    const long long nonzeros = (long long)terms * (3LL * n + m + w_entries);
    if (columns > settings.max_lp_columns || rows > settings.max_lp_rows ||
        nonzeros > settings.max_lp_nonzeros || columns > std::numeric_limits<int>::max() ||
        rows > std::numeric_limits<int>::max())
      return finish("optimized radial feasibility model allowance refused; retained fallback");
    long double total_hi = 0;
    for (double p : data.p) total_hi = hi(total_hi + p);
    double high = up(total_hi), low = result.lower_bound;
    if (std::isfinite(settings.search_upper_bound) && settings.search_upper_bound > 0)
      high = std::min(high, settings.search_upper_bound);
    result.search_upper_bound = high;
    if (!std::isfinite(high)) return finish("no finite optimized radial search ceiling; retained fallback");

    Highs lp;
    check(lp.setOptionValue("output_flag", false), "optimized radial output option");
    check(lp.setOptionValue("solver", "simplex"), "optimized radial simplex option");
    check(lp.setOptionValue("parallel", "off"), "optimized radial serial mode");
    check(lp.setOptionValue("primal_feasibility_tolerance", 1e-8), "optimized radial primal tolerance");
    check(lp.setOptionValue("dual_feasibility_tolerance", 1e-8), "optimized radial dual tolerance");
    check(lp.setOptionValue("small_matrix_value", 1e-12), "optimized radial matrix threshold");
    HighsBasis previous_basis;
    std::string stop = "optimized radial trial limit reached; retained certified best policy";
    while (result.trials < settings.max_trials && high > low + std::max(1e-8, std::abs(high) * 1e-8)) {
      if (elapsed() >= allowance || result.lp_solves >= settings.max_lp_solves ||
          result.simplex_iterations >= settings.max_simplex_iterations) {
        stop = "optimized radial shared work allowance reached; retained certified best policy";
        break;
      }
      const double trial = low + (high - low) * 0.5;
      const HighsLp model = trial_model(data, c, w_columns, trial);
      if (elapsed() >= allowance) {
        stop = "optimized radial shared wall allowance reached during model construction";
        break;
      }
      check(lp.passModel(model), "optimized radial trial model");
      if (settings.warm_start && previous_basis.valid) {
        if (lp.setBasis(previous_basis) == HighsStatus::kError) {
          previous_basis = HighsBasis();
          check(lp.setBasis(), "optimized radial cold fallback basis");
        }
      }
      check(lp.setOptionValue("threads", auxiliarySolveThreads()), "optimized radial auxiliary threads");
      check(lp.setOptionValue("time_limit", lp.getRunTime() + std::min(1.0, std::max(0.0, allowance - elapsed()))),
            "optimized radial shared time limit");
      check(lp.setOptionValue("simplex_iteration_limit", (HighsInt)std::min<long long>(
          std::numeric_limits<HighsInt>::max(), settings.max_simplex_iterations - result.simplex_iterations)),
            "optimized radial iteration limit");
      const HighsStatus status = lp.run();
      ++result.trials;
      ++result.lp_solves;
      result.simplex_iterations += std::max<HighsInt>(0, lp.getInfo().simplex_iteration_count);
      if (settings.warm_start && status != HighsStatus::kError &&
          lp.getModelStatus() == HighsModelStatus::kOptimal && lp.getBasis().valid)
        previous_basis = lp.getBasis();
      Certificate candidate;
      if (status != HighsStatus::kError) candidate = certify(data, c, trial, lp.getSolution());
      if (candidate.valid) {
        ++result.certified_trials;
        if (candidate.lower > result.lower_bound) {
          result.lower_bound = candidate.lower;
          result.availability_lower_bound = candidate.availability;
          result.theta = std::move(candidate.theta);
          result.branches = terms;
        }
        low = std::max(low, std::min(trial, candidate.lower));
      }
      // Failure, time limit and an underperforming certificate only guide
      // the next search trial. None establishes an upper bound on OPT or
      // proves that a weighted policy with a larger guarantee is impossible.
      if (!candidate.valid || candidate.lower < trial - std::max(1e-8, std::abs(trial) * 1e-8))
        high = trial;
    }
    return finish(stop);
  } catch (const std::exception& error) {
    return finish(std::string(error.what()) + "; retained certified fallback");
  }
}

Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                     double wall_cap, const Settings& settings) {
  Stats stats;
  stats.enabled = enabled();
  if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto elapsed = [&]() { return std::chrono::duration<double>(Clock::now() - start).count(); };
  auto finish = [&](const std::string& reason) {
    stats.reason = reason;
    stats.seconds = elapsed();
    std::ostringstream values;
    values << std::setprecision(17) << " uniform=" << stats.uniform_lower_bound
           << " best=" << stats.lower_bound << " search_upper=" << stats.search_upper_bound;
    std::cout << "[optimized-radial-bound] matched=" << stats.matched
              << " added=" << stats.added << values.str()
              << " trials=" << stats.trials << " certified_trials=" << stats.certified_trials
              << " branches=" << stats.branches << '/' << stats.expected_branches
              << " lp_solves=" << stats.lp_solves << " seed_lp_solves=" << stats.seed_lp_solves
              << " iterations=" << stats.simplex_iterations << " seconds=" << stats.seconds
              << " reason=" << reason << '\n';
    return stats;
  };
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0 || settings.max_trials < 0 ||
      settings.max_lp_solves <= 0 || settings.max_simplex_iterations <= 0)
    return finish("no valid optimized radial root wall allowance");
  const double allowance = std::min(settings.time_limit, wall_cap);
  if (target.getNumCol() < raw.num_primal_vars)
    return finish("target original primal prefix missing");
  if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
    return finish("optimized radial currently supports the native HiGHS auxiliary backend only");
  vector_price_bound::Settings detector;
  detector.max_items = settings.max_items;
  detector.max_resources = settings.max_resources;
  detector.max_leader_budgets = settings.max_leader_budgets;
  Data data;
  std::string reason;
  if (!vector_price_bound::detect(raw, data, reason, detector)) return finish(reason);
  stats.matched = true;
  Settings work = settings;
  // A fractional leader seed is not a MIP-LP incumbent. Integral leaders
  // therefore skip this heuristic ceiling, while retaining the same global
  // lower-bound method over the continuous relaxation.
  bool continuous = true;
  const auto& types = target.getLp().integrality_;
  if (!types.empty()) {
    continuous = types.size() >= std::size_t(raw.ul_num_primal_vars);
    for (int j = 0; continuous && j < raw.ul_num_primal_vars; ++j)
      continuous = types[j] == HighsVarType::kContinuous;
  }
  if (continuous && settings.max_lp_solves > 1 && allowance - elapsed() > 0) {
    vector_price_bound::Settings seed_settings;
    seed_settings.time_limit = std::min(0.75, (allowance - elapsed()) * 0.15);
    seed_settings.max_splits = 0;
    seed_settings.compact_relaxation = true;
    seed_settings.max_items = settings.max_items;
    seed_settings.max_resources = settings.max_resources;
    seed_settings.max_leader_budgets = settings.max_leader_budgets;
    seed_settings.max_lp_solves = std::min(20, settings.max_lp_solves - 1);
    seed_settings.max_simplex_iterations = std::min<long long>(50000, settings.max_simplex_iterations);
    const auto seed = vector_price_bound::compute_bound(data, seed_settings);
    stats.seed_lp_solves = seed.lp_solves;
    work.max_lp_solves -= seed.lp_solves;
    work.max_simplex_iterations -= seed.simplex_iterations;
    if (seed.has_incumbent && std::isfinite(seed.upper_bound) && seed.upper_bound >= 0)
      work.search_upper_bound = std::min(work.search_upper_bound, seed.upper_bound);
    // Seed effort is also included in the root's total diagnostics below.
    stats.simplex_iterations = seed.simplex_iterations;
  }
  const long long seed_iterations = stats.simplex_iterations;
  // Leave a small delivery allowance so an interrupted search can still
  // install its independently certified fallback objective row.
  const Result bound = compute_bound(data, allowance - elapsed() - 0.002, work);
  static_cast<Result&>(stats) = bound;
  stats.lp_solves += stats.seed_lp_solves;
  stats.simplex_iterations += seed_iterations;
  if (!stats.valid || allowance - elapsed() <= 0) return finish(stats.reason);
  double threshold = 1e-9;
  target.getOptionValue("small_matrix_value", threshold);
  threshold = std::max(1e-9, threshold);
  long double rhs_lo = stats.lower_bound;
  std::vector<int> index;
  std::vector<double> value;
  for (int i = 0; i < data.item_count; ++i) {
    // If HiGHS would drop a positive profit, its omitted contribution is
    // at most p_i because the detector establishes the original y_i<=1.
    if (data.p[i] <= threshold) rhs_lo = lo(rhs_lo - data.p[i]);
    else {
      index.push_back(raw.ul_num_primal_vars + i);
      value.push_back(data.p[i]);
    }
  }
  const double rhs = down(rhs_lo);
  if (index.empty() || !(rhs > 1e-8) || !std::isfinite(rhs)) return finish(stats.reason);
  util::hgs_add_constr(target, int(index.size()), index, value,
                     util::hgs_greater_equal(), rhs, "optimized_radial_objective_bound");
  util::hgs_update(target);
  stats.added = 1;
  return finish(stats.reason);
}
}  // namespace highs::bilevel::core::optimized_radial_bound
