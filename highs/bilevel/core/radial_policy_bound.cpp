#include <bilevel/core/radial_policy_bound.h>
#include <bilevel/core/packing_cut_policy.h>

#include <Highs.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include "mip/HighsAuxiliarySolve.h"

#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace highs::bilevel::core::radial_policy_bound {
namespace {
using Clock = std::chrono::steady_clock;
using Data = vector_price_bound::Data;
using Row = vector_price_bound::Row;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double ld_inf = std::numeric_limits<long double>::infinity();

double down(long double v) {
  return std::nextafter(static_cast<double>(v), -inf);
}
double up(long double v) {
  return std::nextafter(static_cast<double>(v), inf);
}
long double lo(long double v) { return std::nextafter(v, -ld_inf); }
long double hi(long double v) { return std::nextafter(v, ld_inf); }
void check(HighsStatus status, const char* action) {
  if (status == HighsStatus::kError)
    throw std::runtime_error(std::string("HiGHS rejected ") + action);
}

HighsLp model(int columns, double upper) {
  HighsLp lp;
  lp.num_col_ = columns;
  lp.col_cost_.assign(columns, 0);
  lp.col_lower_.assign(columns, 0);
  lp.col_upper_.assign(columns, upper);
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_.assign(1, 0);
  return lp;
}
void add_row(HighsLp& lp, const Row& row, double lower, double upper) {
  for (const auto& e : row) {
    lp.a_matrix_.index_.push_back(e.column);
    lp.a_matrix_.value_.push_back(e.value);
  }
  lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  lp.row_lower_.push_back(lower);
  lp.row_upper_.push_back(upper);
  ++lp.num_row_;
}

bool validate(const Data& d, const Settings& o, std::string& why) {
  if (d.item_count <= 0 || d.item_count > o.max_items ||
      d.p.size() != std::size_t(d.item_count) || d.follower_rows.empty() ||
      d.follower_rows.size() != d.b.size() || d.leader_rows.size() != d.d.size() ||
      d.follower_rows.size() > std::size_t(std::max(0, o.max_resources)) ||
      d.leader_rows.size() > std::size_t(std::max(0, o.max_leader_budgets))) {
    why = "radial policy size or dimension allowance refused";
    return false;
  }
  for (const auto* v : {&d.p, &d.b, &d.d})
    for (double x : *v) if (!std::isfinite(x) || x <= 0) {
      why = "radial policy requires finite positive profits and capacities";
      return false;
    }
  for (const auto* rows : {&d.leader_rows, &d.follower_rows})
    for (const auto& row : *rows) {
      int previous = -1;
      for (const auto& e : row) {
        if (e.column <= previous || e.column < 0 || e.column >= d.item_count ||
            !std::isfinite(e.value) || e.value <= 0) {
          why = "radial resource entries must be positive, finite and sorted";
          return false;
        }
        previous = e.column;
      }
    }
  for (const auto& row : d.follower_rows)
    if (row.size() != std::size_t(d.item_count)) {
      why = "radial finite-box certificate requires dense positive follower resources";
      return false;
    }
  return true;
}

// Same finite-column outward residual certificate as vector_price_bound.
// Use the intended full matrix, before HiGHS drops any tiny coefficients.
// Arbitrary sign-compatible row multipliers suffice: no LP objective or
// claimed dual feasibility enters this certificate.
double repaired_lower(const HighsLp& lp, const HighsSolution& solution) {
  if (solution.row_dual.size() != std::size_t(lp.num_row_))
    throw std::runtime_error("radial LP row dual dimensions differ");
  std::vector<long double> reduced_lo(lp.col_cost_.begin(), lp.col_cost_.end());
  std::vector<long double> reduced_hi = reduced_lo;
  long double bound_lo = 0;
  for (int i = 0; i < lp.num_row_; ++i) {
    double z = solution.row_dual[i];
    if (!std::isfinite(z)) throw std::runtime_error("nonfinite radial LP row dual");
    if ((z > 0 && lp.row_lower_[i] <= -kHighsInf) ||
        (z < 0 && lp.row_upper_[i] >= kHighsInf)) z = 0;
    if (z != 0) {
      const long double rhs = z > 0 ? lp.row_lower_[i] : lp.row_upper_[i];
      bound_lo = lo(bound_lo + lo((long double)z * rhs));
    }
    for (HighsInt q = lp.a_matrix_.start_[i]; q < lp.a_matrix_.start_[i + 1]; ++q) {
      if (z == 0 || lp.a_matrix_.value_[q] == 0) continue;
      const int j = lp.a_matrix_.index_[q];
      const long double product = (long double)z * lp.a_matrix_.value_[q];
      reduced_lo[j] = lo(reduced_lo[j] - hi(product));
      reduced_hi[j] = hi(reduced_hi[j] - lo(product));
    }
  }
  for (int j = 0; j < lp.num_col_; ++j) {
    if (!std::isfinite(reduced_lo[j]) || !std::isfinite(reduced_hi[j]) ||
        !std::isfinite(lp.col_lower_[j]) || !std::isfinite(lp.col_upper_[j]))
      throw std::runtime_error("nonfinite radial repaired LP interval");
    const long double term = std::min({
        lo(reduced_lo[j] * lp.col_lower_[j]), lo(reduced_lo[j] * lp.col_upper_[j]),
        lo(reduced_hi[j] * lp.col_lower_[j]), lo(reduced_hi[j] * lp.col_upper_[j])});
    bound_lo = lo(bound_lo + term);
  }
  if (!std::isfinite(bound_lo) || !std::isfinite(down(bound_lo)))
    throw std::runtime_error("nonfinite radial repaired lower bound");
  return std::max(0.0, down(bound_lo));
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_RADIAL_POLICY_BOUND", false); }

bool enabled_for(const util::InstanceData& raw, bool lp_lp) {
  return enabled_for(raw, lp_lp, false);
}

bool enabled_for(const util::InstanceData& raw, bool lp_lp, bool automatic_companion) {
  if (std::getenv("HBS_RADIAL_POLICY_BOUND")) return enabled();
  if (!lp_lp) return false;
  if (automatic_companion) {
    const int n = raw.ll_num_primal_vars;
    if (n <= 0 || n > 128 || raw.ll_num_primal_constraints < n ||
        !packing_cut_policy::conic_automatic_class(n,
            raw.ll_num_primal_constraints-n, raw.ul_num_primal_constraints)) return false;
    vector_price_bound::Settings detection;
    detection.max_items = 128; detection.max_resources = 32;
    detection.max_leader_budgets = 64;
    Data data; std::string why;
    return vector_price_bound::detect(raw, data, why, detection) &&
        packing_cut_policy::conic_automatic_class(data.item_count,
            int(data.follower_rows.size()), int(data.leader_rows.size()));
  }
  Data data; std::string why;
  return vector_price_bound::detect(raw, data, why) &&
      data.leader_rows.size() == 1 && data.follower_rows.size() > 5;
}

BoundResult compute_bound(const Data& data, double wall_cap, const Settings& settings) {
  BoundResult result;
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    result.reason = reason;
    result.seconds = std::chrono::duration<double>(Clock::now() - start).count();
    return result;
  };
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return finish("radial policy certificate requires IEEE floating-point semantics");
#endif
  if (std::fegetround() != FE_TONEAREST || !std::numeric_limits<double>::is_iec559 ||
      !std::numeric_limits<long double>::is_iec559)
    return finish("radial policy requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0 || settings.max_lp_solves <= 0 ||
      settings.max_simplex_iterations <= 0)
    return finish("no valid radial policy work allowance");
  if (!validate(data, settings, result.reason)) return finish(result.reason);
  const int n = data.item_count;
  result.expected_branches = 1 + int(data.follower_rows.size());
  const double allowance = std::min(settings.time_limit, wall_cap);
  try {
    // cL <= W*1-A enlarges availability domains. The same cL is used in
    // the LPs and in every finite t cap, so cap validity is preserved.
    std::vector<double> c(data.leader_rows.size());
    bool positive_budget = false;
    for (std::size_t j = 0; j < c.size(); ++j) {
      long double sum = 0;
      for (const auto& e : data.leader_rows[j]) sum = lo(sum + e.value);
      c[j] = down(lo(sum - data.d[j]));
      if (!std::isfinite(c[j])) return finish("nonfinite radial availability budget");
      positive_budget = positive_budget || c[j] > 0;
    }
    if (!positive_budget) return finish("no positive availability budget for finite radial boxes");
    Highs lp;
    check(lp.setOptionValue("output_flag", false), "radial output option");
    check(lp.setOptionValue("solver", "simplex"), "radial simplex option");
    check(lp.setOptionValue("parallel", "off"), "radial serial mode");
    check(lp.setOptionValue("primal_feasibility_tolerance", 1e-8), "radial primal tolerance");
    check(lp.setOptionValue("dual_feasibility_tolerance", 1e-8), "radial dual tolerance");
    check(lp.setOptionValue("small_matrix_value", 1e-12), "radial matrix threshold");
    auto solve = [&](const HighsLp& branch) {
      const double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
      if (elapsed >= allowance || result.lp_solves >= settings.max_lp_solves ||
          result.simplex_iterations >= settings.max_simplex_iterations)
        throw std::runtime_error("radial policy shared work allowance reached before all branches");
      check(lp.passModel(branch), "radial branch model");
      check(lp.setOptionValue("threads", auxiliarySolveThreads()), "radial auxiliary threads");
      check(lp.setOptionValue("time_limit", lp.getRunTime() + std::max(0.0, allowance -
          std::chrono::duration<double>(Clock::now() - start).count())), "radial shared time limit");
      check(lp.setOptionValue("simplex_iteration_limit", (HighsInt)std::min<long long>(
          std::numeric_limits<HighsInt>::max(),
          settings.max_simplex_iterations - result.simplex_iterations)), "radial iteration limit");
      const HighsStatus status = lp.run();
      ++result.lp_solves;
      result.simplex_iterations += std::max<HighsInt>(0, lp.getInfo().simplex_iteration_count);
      check(status, "radial LP solve");
      if (lp.getModelStatus() != HighsModelStatus::kOptimal || !lp.getSolution().dual_valid)
        throw std::runtime_error("radial branch did not supply multipliers for every branch");
      const double lower = repaired_lower(branch, lp.getSolution());
      ++result.branches;
      return lower;
    };

    HighsLp availability = model(n, 1);
    availability.col_cost_ = data.p;
    for (std::size_t j = 0; j < c.size(); ++j)
      add_row(availability, data.leader_rows[j], c[j], kHighsInf);
    result.linear_lower_bound = solve(availability);
    double lower = result.linear_lower_bound;
    for (std::size_t s = 0; s < data.follower_rows.size(); ++s) {
      const Row& resource = data.follower_rows[s];
      double cap = inf;
      for (std::size_t j = 0; j < c.size(); ++j) if (c[j] > 0) {
        double ratio = 0;
        for (const auto& e : data.leader_rows[j])
          ratio = std::max(ratio, up((long double)e.value / resource[e.column].value));
        const double candidate = up(hi(hi((long double)data.b[s] * ratio) / c[j]));
        if (std::isfinite(candidate) && candidate > 0 && candidate < kHighsInf / 10)
          cap = std::min(cap, candidate);
      }
      if (!std::isfinite(cap)) return finish("no numerically finite radial price scale cap");
      HighsLp fractional = model(n + 1, cap);
      for (int i = 0; i < n; ++i) fractional.col_cost_[i] = data.p[i];
      add_row(fractional, resource, data.b[s], data.b[s]);
      for (std::size_t j = 0; j < c.size(); ++j) {
        Row row = data.leader_rows[j];
        row.push_back({n, -c[j]});
        add_row(fractional, row, 0, kHighsInf);
      }
      for (int i = 0; i < n; ++i)
        add_row(fractional, Row{{i, 1}, {n, -1}}, -kHighsInf, 0);
      lower = std::min(lower, solve(fractional));
    }
    if (result.branches != result.expected_branches)
      return finish("incomplete radial policy branch coverage");
    result.valid = true;
    result.lower_bound = lower;
    return finish("all radial policy branches certified");
  } catch (const std::exception& error) {
    return finish(error.what());
  }
}

Stats add_root_bound(Highs& target, const util::InstanceData& raw,
                     double wall_cap, const Settings& settings) {
  Stats stats;
  stats.enabled = settings.activation_override ? settings.activate :
      (enabled() || settings.automatic_exact);
  stats.automatic_exact = settings.automatic_exact;
  stats.automatic_companion = settings.automatic_companion;
  stats.deferred_delivery = settings.deferred_delivery;
  if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    stats.reason = reason;
    stats.seconds = std::chrono::duration<double>(Clock::now() - start).count();
    if (!settings.quiet) std::cout << "[radial-policy-bound] matched=" << stats.matched
              << " branches=" << stats.branches << '/' << stats.expected_branches
              << " added=" << stats.added << " queued=" << stats.queued
              << " delivery=" << (stats.deferred_delivery ? "late" : "early")
              << " automatic_exact=" << stats.automatic_exact
              << " automatic_companion=" << stats.automatic_companion
              << " upper=" << stats.search_upper_bound
              << " lower=" << stats.lower_bound
              << " lp_solves=" << stats.lp_solves << " iterations=" << stats.simplex_iterations
              << " seconds=" << stats.seconds << " reason=" << reason << '\n';
    return stats;
  };
  if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
    return finish("radial policy currently supports the native HiGHS auxiliary backend only");
  if (settings.automatic_companion && settings.automatic_exact)
    return finish("radial automatic exact and companion modes are mutually exclusive");
  if (settings.automatic_companion) {
    const int n = raw.ll_num_primal_vars;
    if (n <= 0 || n > 128 || raw.ll_num_primal_constraints < n ||
        !packing_cut_policy::conic_automatic_class(n,
            raw.ll_num_primal_constraints-n, raw.ul_num_primal_constraints))
      return finish("automatic radial companion requires the strict conic size class");
    const auto& types = target.getLp().integrality_;
    if (raw.primal_vars.size() != raw.num_primal_vars ||
        target.getNumCol() < raw.num_primal_vars ||
        (!types.empty() && types.size() < std::size_t(raw.num_primal_vars)))
      return finish("automatic radial companion original primal prefix missing");
    for (int j = 0; j < raw.num_primal_vars; ++j) {
      if (!types.empty() && types[j] != HighsVarType::kContinuous)
        return finish("automatic radial companion requires continuous target primal columns");
      if (target.getLp().col_names_.size() <= std::size_t(j) ||
          target.getLp().col_names_[j] != raw.primal_vars.name(j))
        return finish("automatic radial companion original primal name/index guard failed");
    }
  }
  vector_price_bound::Settings detector;
  detector.max_items = settings.automatic_companion ? std::min(128, settings.max_items) : settings.max_items;
  detector.max_resources = settings.automatic_companion ? std::min(32, settings.max_resources) : settings.max_resources;
  detector.max_leader_budgets = settings.automatic_companion ? std::min(64, settings.max_leader_budgets) : settings.max_leader_budgets;
  Data data;
  std::string reason;
  if (!vector_price_bound::detect(raw, data, reason, detector)) return finish(reason);
  if (settings.automatic_companion && !packing_cut_policy::conic_automatic_class(
      data.item_count, int(data.follower_rows.size()), int(data.leader_rows.size())))
    return finish("automatic radial companion detected class refused");
  stats.matched = true;
  if (target.getNumCol() < raw.num_primal_vars) return finish("target original primal prefix missing");
  const double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
  static_cast<BoundResult&>(stats) = compute_bound(data, wall_cap - elapsed, settings);
  if (!stats.valid) return finish(stats.reason);
  if (settings.automatic_exact) {
    const auto& types = target.getLp().integrality_;
    for (int j = 0; j < raw.ul_num_primal_vars; ++j)
      if (!types.empty() && (types.size() <= std::size_t(j) || types[j] != HighsVarType::kContinuous))
        return finish("automatic exact radial policy requires continuous target leaders");
    const double remaining = std::min(settings.time_limit, wall_cap) -
        std::chrono::duration<double>(Clock::now() - start).count();
    if (!(remaining > 0)) return finish("automatic exact radial deadline before upper seed");
    vector_price_bound::Settings seed;
    seed.compact_relaxation = true; seed.max_splits = 0;
    seed.time_limit = std::min(1.0, remaining); seed.max_lp_solves = 100;
    seed.max_simplex_iterations = int(std::max<long long>(0,
        settings.max_simplex_iterations - stats.simplex_iterations));
    if (!seed.max_simplex_iterations) return finish("automatic exact radial iteration allowance exhausted");
    const auto upper = vector_price_bound::compute_bound(data, seed);
    stats.lp_solves += upper.lp_solves; stats.simplex_iterations += upper.simplex_iterations;
    stats.search_upper_bound = upper.upper_bound;
    if (!upper.has_incumbent || !std::isfinite(upper.upper_bound) ||
        upper.upper_bound < stats.lower_bound ||
        upper.upper_bound - stats.lower_bound > 1e-4 * std::max(1.0, std::abs(upper.upper_bound)))
      return finish("automatic radial certificate does not close guarded continuous-leader gap");
    if (!(std::min(settings.time_limit, wall_cap) -
        std::chrono::duration<double>(Clock::now() - start).count() > 0))
      return finish("automatic exact radial deadline before delivery");
  }
  if (settings.deferred_delivery) {
    const auto& lp = target.getLp();
    std::vector<double> expected(lp.num_col_, 0.0);
    for (int i = 0; i < data.item_count; ++i)
      expected[raw.ul_num_primal_vars + i] = data.p[i];
    if (lp.sense_ != ObjSense::kMinimize || lp.col_cost_ != expected ||
        !std::isfinite(lp.offset_))
      return finish("deferred floor refused: target objective differs from detected profit");
    // The policy certificate bounds p'y; registration uses the FULL current
    // objective including its original offset. No early row or bound changes.
    const double full_floor = down(lo((long double)stats.lower_bound + lp.offset_));
    if (!std::isfinite(full_floor) ||
        target.setDeferredObjectiveFloor(full_floor) != HighsStatus::kOk)
      return finish("deferred floor refused by original objective/scaling guard");
    stats.queued = 1;
    return finish("certified floor queued for end of ordinary root processing");
  }
  double threshold = 1e-9;
  target.getOptionValue("small_matrix_value", threshold);
  threshold = std::max(1e-9, threshold);
  long double rhs = stats.lower_bound;
  std::vector<int> index;
  std::vector<double> value;
  for (int i = 0; i < data.item_count; ++i) {
    if (data.p[i] <= threshold) rhs = lo(rhs - data.p[i]);
    else {
      index.push_back(raw.ul_num_primal_vars + i);
      value.push_back(data.p[i]);
    }
  }
  if (index.empty() || !(rhs > 1e-8) || !std::isfinite(rhs)) return finish(stats.reason);
  util::hgs_add_constr(target, int(index.size()), index, value,
                     util::hgs_greater_equal(), down(rhs), "radial_policy_objective_bound");
  util::hgs_update(target);
  stats.added = 1;
  return finish(stats.reason);
}
}  // namespace highs::bilevel::core::radial_policy_bound
