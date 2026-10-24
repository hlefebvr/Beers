#include <bilevel/core/radial_cglp_cuts.h>

#include <Highs.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include "mip/HighsAuxiliarySolve.h"
#include "mip/HighsMipHeuristicHook.h"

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

namespace highs::bilevel::core::radial_cglp_cuts {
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
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}
bool ieee() {
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::fegetround() == FE_TONEAREST &&
      std::numeric_limits<double>::is_iec559 &&
      std::numeric_limits<long double>::is_iec559;
#endif
}
bool validate(const Data& d, const Settings& o, std::string& why) {
  if (d.item_count <= 0 || d.item_count > std::min(250, o.max_items) ||
      d.p.size() != std::size_t(d.item_count) || d.follower_rows.empty() ||
      d.follower_rows.size() != d.b.size() || d.leader_rows.size() != d.d.size() ||
      d.follower_rows.size() > std::size_t(std::max(0, std::min(32, o.max_resources))) ||
      d.leader_rows.size() > std::size_t(std::max(0, std::min(64, o.max_leader_budgets)))) {
    why = "radial CGLP size or dimension allowance refused";
    return false;
  }
  for (const auto* v : {&d.p, &d.b, &d.d})
    for (double x : *v) if (!std::isfinite(x) || x <= 0) {
      why = "radial CGLP requires positive finite packing data";
      return false;
    }
  for (const auto* rows : {&d.leader_rows, &d.follower_rows})
    for (const auto& row : *rows) {
      int previous = -1;
      for (const auto& e : row) {
        if (e.column <= previous || e.column < 0 || e.column >= d.item_count ||
            !std::isfinite(e.value) || e.value <= 0) {
          why = "radial CGLP packing entries must be positive, finite and sorted";
          return false;
        }
        previous = e.column;
      }
    }
  if (!o.policy_weights.empty()) {
    if (o.policy_weights.size() != std::size_t(d.item_count)) {
      why = "radial CGLP policy weight dimension differs";
      return false;
    }
    for (double theta : o.policy_weights)
      if (!std::isfinite(theta) || theta < 0 || theta > 1) {
        why = "radial CGLP policy weights must be finite and in the unit interval";
        return false;
      }
  }
  if (!d.leader_column.empty()) {
    if (d.leader_column.size() != std::size_t(d.item_count)) {
      why = "incomplete original leader column map";
      return false;
    }
    auto columns = d.leader_column;
    std::sort(columns.begin(), columns.end());
    if (columns.front() < 0 || std::adjacent_find(columns.begin(), columns.end()) != columns.end()) {
      why = "invalid original leader column map";
      return false;
    }
  }
  return true;
}
struct Term { std::vector<double> g; double h = 0.0; };

// The downward branch coefficients enlarge every disjunct on a>=0.
// The domain Wa>=c is also enlarged by rounding c downward. These are the
// exact floating coefficients subsequently used by every certificate.
bool make_terms(const Data& d, double upper, const std::vector<double>& weights,
                std::vector<double>& c,
                std::vector<Term>& terms) {
  for (std::size_t j = 0; j < d.leader_rows.size(); ++j) {
    long double total = 0;
    for (const auto& e : d.leader_rows[j]) total = lo(total + e.value);
    c.push_back(down(lo(total - d.d[j])));
    if (!std::isfinite(c.back())) return false;
  }
  for (int s = -1; s < int(d.follower_rows.size()); ++s) {
    Term t;
    t.g = d.p;
    t.h = s < 0 ? upper : 0.0;
    if (s < 0 && !weights.empty())
      for (int i = 0; i < d.item_count; ++i)
        t.g[i] = down(lo((long double)d.p[i] * weights[i]));
    if (s >= 0) {
      std::vector<double> f(d.item_count, 0);
      for (const auto& e : d.follower_rows[s]) f[e.column] = e.value;
      for (int i = 0; i < d.item_count; ++i) {
        const long double coefficient_lo = lo(lo((long double)d.b[s] * d.p[i]) -
                                                  hi((long double)upper * f[i]));
        // Apply theta to the original radial coefficient directly. No
        // weighted Data reconstruction, positivity assumption or division
        // by theta is needed, including for zero policy weights.
        t.g[i] = down(weights.empty() ? coefficient_lo :
                      lo(coefficient_lo * weights[i]));
      }
    }
    double scale = std::max(1.0, std::abs(t.h));
    for (double g : t.g) {
      if (!std::isfinite(g)) return false;
      scale = std::max(scale, std::abs(g));
    }
    for (double& g : t.g) g = down(lo((long double)g / scale));
    if (t.h != 0) t.h = up(hi((long double)t.h / scale));
    if (!std::isfinite(t.h)) return false;
    for (double g : t.g) if (!std::isfinite(g)) return false;
    terms.push_back(std::move(t));
  }
  return true;
}
void row(HighsLp& lp, const Row& entries, double lower, double upper) {
  for (const auto& e : entries) if (e.value != 0) {
    lp.a_matrix_.index_.push_back(e.column);
    lp.a_matrix_.value_.push_back(e.value);
  }
  lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  lp.row_lower_.push_back(lower);
  lp.row_upper_.push_back(upper);
  ++lp.num_row_;
}

// Any finite gamma and nonnegative term multipliers give a valid row after
// finite-box residual repair. In particular, no equality feasibility, LP
// objective, solver dual or normalization claim is trusted here.
double certify_term(const Data& d, const std::vector<double>& c,
                    const Term& t, const std::vector<double>& gamma,
                    const std::vector<double>& candidate, int base) {
  const int n = d.item_count, m = int(d.leader_rows.size());
  std::vector<double> mu(m), upper(n), lower(n);
  auto multiplier = [&](int column) {
    const double value = candidate[column];
    if (!std::isfinite(value)) throw std::runtime_error("nonfinite CGLP multiplier");
    return std::max(0.0, value);
  };
  for (int j = 0; j < m; ++j) mu[j] = multiplier(base+j);
  for (int i = 0; i < n; ++i) {
    upper[i] = multiplier(base+m+i);
    lower[i] = multiplier(base+m+n+i);
  }
  const double tau = multiplier(base+m+2*n);
  long double bound = 0;
  std::vector<long double> residual(gamma.begin(), gamma.end());
  for (int j = 0; j < m; ++j) {
    bound = lo(bound + lo((long double)c[j] * mu[j]));
    for (const auto& e : d.leader_rows[j])
      residual[e.column] = lo(residual[e.column] - hi((long double)e.value * mu[j]));
  }
  bound = lo(bound - hi((long double)t.h * tau));
  for (int i = 0; i < n; ++i) {
    bound = lo(bound - upper[i]);
    residual[i] = lo(residual[i] + upper[i]);
    residual[i] = lo(residual[i] - lower[i]);
    residual[i] = lo(residual[i] + lo((long double)t.g[i] * tau));
    if (!std::isfinite(residual[i]))
      throw std::runtime_error("nonfinite CGLP residual interval");
    bound = lo(bound + std::min((long double)0, residual[i]));
  }
  const double result = down(bound);
  if (!std::isfinite(bound) || !std::isfinite(result))
    throw std::runtime_error("nonfinite CGLP term certificate");
  return result;
}

struct RootObserver : HighsMipHeuristicHook {
  std::vector<double> point;
  void runHeuristics(HighsMipHeuristicCallPoint call,
                     const HighsCallbackOutput& out, HighsCallbackInput&) override {
    if (call == HighsMipHeuristicCallPoint::kFirstRootLp && point.empty())
      point = out.mip_solution;
  }
};

// Probes select a point only. Their objective/status are never used to
// certify the cut or U. Annotated probes preserve the SD root machinery.
bool get_point(Highs& target, const Data& d, bool annotated, double cap,
               int iteration_limit, std::vector<double>& availability) {
  if (!(cap > 0)) return false;
  RootObserver observer;
  Highs probe;
  check(probe.passOptions(target.getOptions()), "radial probe options");
  check(probe.setOptionValue("output_flag", false), "radial probe quiet flag");
  check(probe.setOptionValue("parallel", "off"), "radial probe serial mode");
  check(probe.setOptionValue("threads", auxiliarySolveThreads()), "radial probe threads");
  check(probe.setOptionValue("time_limit", cap), "radial probe wall limit");
  check(probe.setOptionValue("simplex_iteration_limit", iteration_limit), "radial probe simplex limit");
  HighsLp model = target.getLp();
  if (annotated) {
    check(probe.setOptionValue("solver", "choose"), "annotated probe solver");
    check(probe.setOptionValue("mip_max_nodes", HighsInt(1)), "annotated probe node limit");
    check(probe.setOptionValue("mip_bilevel_root_heuristics", false), "annotated probe bilevel heuristics");
    check(probe.setOptionValue("mip_heuristic_effort", 0.0), "annotated probe heuristic effort");
    for (const char* option : {"mip_heuristic_run_feasibility_jump", "mip_heuristic_run_rins",
                              "mip_heuristic_run_rens", "mip_heuristic_run_root_reduced_cost",
                              "mip_heuristic_run_zi_round", "mip_heuristic_run_shifting"})
      check(probe.setOptionValue(option, false), "annotated probe native heuristic switch");
    check(probe.setMipHeuristicHook(&observer), "annotated root observer");
  } else {
    model.integrality_.clear();
    model.bilevel_.clear();
    check(probe.setOptionValue("solver", "simplex"), "radial LP probe solver");
  }
  check(probe.passModel(std::move(model)), "radial probe model");
  const HighsStatus status = probe.run();
  if (annotated) check(probe.setMipHeuristicHook(nullptr), "clear annotated root observer");
  if (status == HighsStatus::kError) return false;
  if (!annotated && !probe.getSolution().value_valid) return false;
  const auto& point = annotated ? observer.point : probe.getSolution().col_value;
  if (point.size() < std::size_t(target.getNumCol())) return false;
  availability.resize(d.item_count);
  for (int i = 0; i < d.item_count; ++i) {
    const int original = d.leader_column.empty() ? i : d.leader_column[i];
    const double value = point[original];
    if (!std::isfinite(value) || value < -1e-5 || value > 1+1e-5) return false;
    availability[i] = 1-std::max(0.0, std::min(1.0, value));
  }
  return true;
}

bool append(Highs& target, const Data& d, const CutResult& cut, int round) {
  double threshold = 1e-9;
  check(target.getOptionValue("small_matrix_value", threshold), "small matrix threshold");
  threshold = std::max(1e-9, threshold);
  // gamma'a>=delta becomes -gamma'x>=delta-sum(gamma).
  long double total_hi = 0;
  for (double gamma : cut.gamma) total_hi = hi(total_hi + gamma);
  long double rhs = lo((long double)cut.delta - total_hi);
  std::vector<std::pair<int, double>> entries;
  for (int i = 0; i < d.item_count; ++i) {
    const double coefficient = -cut.gamma[i];
    if (std::abs(coefficient) <= threshold)
      rhs = lo(rhs - std::max(0.0, coefficient));
    else entries.push_back({d.leader_column.empty() ? i : d.leader_column[i], coefficient});
  }
  const double delivered_rhs = down(rhs);
  if (entries.empty() || !std::isfinite(delivered_rhs) || std::abs(delivered_rhs) >= kHighsInf)
    return false;
  std::sort(entries.begin(), entries.end());
  std::vector<int> indices;
  std::vector<double> values;
  for (const auto& e : entries) { indices.push_back(e.first); values.push_back(e.second); }
  util::hgs_add_constr(target, int(indices.size()), indices, values,
      util::hgs_greater_equal(), delivered_rhs, "radial_cutoff_cglp_"+std::to_string(round));
  util::hgs_update(target);
  return true;
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_RADIAL_CGLP_CUTS", false); }
bool local_policy_enabled() {
  return (enabled() || util::hbs_env_on("HBS_RADIAL_VALUE_CGLP", false)) &&
      util::hbs_env_on("HBS_RADIAL_LOCAL_POLICY", false);
}

LocalPolicyResult select_local_policy(const Data& data,
                   const std::vector<double>& availability, double wall_cap,
                   const Settings& settings, LpBackendKind backend) {
  LocalPolicyResult result;
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    result.reason = reason;
    result.seconds = elapsed(start);
    return result;
  };
  if (!ieee()) return finish("local radial policy requires round-to-nearest IEEE arithmetic");
  if (std::isnan(wall_cap) || wall_cap <= 0 ||
      !std::isfinite(settings.local_policy_time_limit) || settings.local_policy_time_limit <= 0 ||
      settings.local_policy_max_simplex_iterations <= 0)
    return finish("no local radial policy work allowance");
  Settings validation = settings;
  validation.policy_weights.clear();
  if (!validate(data, validation, result.reason)) return finish(result.reason);
  if (availability.size() != std::size_t(data.item_count))
    return finish("local radial policy availability dimension differs");
  for (double a : availability)
    if (!std::isfinite(a) || a < 0 || a > 1)
      return finish("local radial policy availability outside unit box");
  const double allowance = std::min({0.25, settings.local_policy_time_limit, wall_cap});
  try {
    HighsLp model;
    model.num_col_ = data.item_count;
    model.sense_ = ObjSense::kMaximize;
    model.col_cost_ = data.p;
    model.col_lower_.assign(data.item_count, 0);
    model.col_upper_ = availability;
    model.a_matrix_.format_ = MatrixFormat::kRowwise;
    model.a_matrix_.start_.assign(1, 0);
    for (std::size_t s = 0; s < data.follower_rows.size(); ++s)
      row(model, data.follower_rows[s], -kHighsInf, data.b[s]);
    auto options = util::aux_lp_settings(1, false, false);
    options.method = LpMethod::kDualSimplex;
    auto follower = util::make_aux_lp(backend, options);
    if (!follower) return finish("local radial policy auxiliary backend unavailable");
    if (util::aux_lp_load(*follower, std::move(model)) == LpReturn::kError)
      return finish("local radial policy follower model refused");
    LpSolveRequest request;
    request.method = LpMethod::kDualSimplex;
    request.time_limit = allowance-elapsed(start);
    request.iteration_limit = std::min(20000, settings.local_policy_max_simplex_iterations);
    if (!(request.time_limit > 0))
      return finish("local radial policy allowance exhausted before solve");
    LpSolveResult solved;
    ++result.lp_solves;
    const auto status = follower->solve(request, solved);
    result.simplex_iterations = std::max<LpCount>(0, solved.simplex_iterations);
    if (status == LpReturn::kError || !follower->primalValuesValid() ||
        follower->colValues().size() != std::size_t(data.item_count))
      return finish("no finite local follower primal guidance");
    result.theta.resize(data.item_count);
    for (int i = 0; i < data.item_count; ++i) {
      const double y = follower->colValues()[i], a = availability[i];
      if (!std::isfinite(y)) {
        result.theta.clear();
        return finish("nonfinite local follower primal guidance");
      }
      // Clip before division, avoiding overflow for tiny a. Any resulting
      // boxed theta gives a globally feasible radial policy, even if this
      // LP stopped early or its reported primal point is inaccurate.
      result.theta[i] = a <= 0 || y <= 0 ? 0.0 : y >= a ? 1.0 : y/a;
    }
    result.valid = true;
    return finish("boxed local radial policy selected; follower objective untrusted");
  } catch (const std::exception& error) { return finish(error.what()); }
}

CutResult separate(const Data& d, double upper, const std::vector<double>& availability,
                   double wall_cap, const Settings& settings) {
  CutResult result;
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    result.reason = reason;
    result.seconds = elapsed(start);
    return result;
  };
  if (!ieee()) return finish("radial CGLP requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0 || settings.max_simplex_iterations <= 0)
    return finish("no valid radial CGLP work allowance");
  if (!std::isfinite(upper) || upper < 0)
    return finish("radial CGLP requires a valid finite nonnegative objective upper bound");
  if (!validate(d, settings, result.reason)) return finish(result.reason);
  const int n = d.item_count, m = int(d.leader_rows.size());
  if (availability.size() != std::size_t(n)) return finish("availability point dimension differs");
  for (double a : availability)
    if (!std::isfinite(a) || a < 0 || a > 1) return finish("availability point outside unit box");
  const double allowance = std::min({10.0, wall_cap, settings.time_limit});
  try {
    std::vector<double> c;
    std::vector<Term> terms;
    if (!make_terms(d, upper, settings.policy_weights, c, terms))
      return finish("nonfinite outward radial disjunct");
    result.expected_terms = int(terms.size());
    const int block = m+2*n+1, columns = 2*n+1+int(terms.size())*block;
    if (columns > 20000) return finish("radial CGLP column allowance refused");
    HighsLp model;
    model.num_col_ = columns;
    model.col_cost_.assign(columns, 0);
    model.col_lower_.assign(columns, 0);
    model.col_upper_.assign(columns, kHighsInf);
    const int delta = 2*n;
    model.col_lower_[delta] = -kHighsInf;
    model.col_cost_[delta] = -1;
    for (int i = 0; i < n; ++i) {
      model.col_cost_[i] = availability[i];
      model.col_cost_[n+i] = -availability[i];
    }
    model.a_matrix_.format_ = MatrixFormat::kRowwise;
    model.a_matrix_.start_.assign(1, 0);
    for (int s = 0; s < int(terms.size()); ++s) {
      const int base = 2*n+1+s*block;
      std::vector<Row> equalities(n);
      for (int i = 0; i < n; ++i)
        equalities[i] = {{i, 1}, {n+i, -1}, {base+m+i, 1},
                         {base+m+n+i, -1}, {base+block-1, terms[s].g[i]}};
      for (int j = 0; j < m; ++j)
        for (const auto& e : d.leader_rows[j]) equalities[e.column].push_back({base+j, -e.value});
      for (const auto& entries : equalities) row(model, entries, 0, 0);
      Row inequality{{delta, 1}, {base+block-1, terms[s].h}};
      for (int j = 0; j < m; ++j) inequality.push_back({base+j, -c[j]});
      for (int i = 0; i < n; ++i) inequality.push_back({base+m+i, 1});
      row(model, inequality, -kHighsInf, 0);
    }
    Row normalization;
    for (int i = 0; i < 2*n; ++i) normalization.push_back({i, 1});
    row(model, normalization, -kHighsInf, 1);
    const double remaining = allowance-elapsed(start);
    if (!(remaining > 0)) return finish("radial CGLP wall allowance exhausted before solve");
    Highs solver;
    util::hgs_init(solver);
    check(solver.setOptionValue("output_flag", false), "CGLP quiet flag");
    check(solver.setOptionValue("solver", "simplex"), "CGLP simplex");
    check(solver.setOptionValue("parallel", "off"), "CGLP serial mode");
    check(solver.setOptionValue("threads", auxiliarySolveThreads()), "CGLP threads");
    check(solver.setOptionValue("time_limit", remaining), "CGLP wall allowance");
    check(solver.setOptionValue("simplex_iteration_limit", settings.max_simplex_iterations), "CGLP simplex allowance");
    check(solver.passModel(std::move(model)), "CGLP model");
    ++result.lp_solves;
    check(solver.run(), "CGLP solve");
    result.simplex_iterations = solver.getInfo().simplex_iteration_count;
    const auto& point = solver.getSolution().col_value;
    if (!solver.getSolution().value_valid || point.size() != std::size_t(columns))
      return finish("no finite CGLP primal multiplier candidate");
    result.gamma.resize(n);
    for (int i = 0; i < n; ++i) {
      result.gamma[i] = point[i]-point[n+i];
      if (!std::isfinite(result.gamma[i])) return finish("nonfinite common CGLP coefficient");
    }
    double delta_lower = inf;
    for (int s = 0; s < int(terms.size()); ++s) {
      if (!(allowance-elapsed(start) > 0)) return finish("incomplete radial CGLP certificate allowance");
      delta_lower = std::min(delta_lower,
          certify_term(d, c, terms[s], result.gamma, point, 2*n+1+s*block));
      ++result.terms;
    }
    if (result.terms != result.expected_terms)
      return finish("incomplete radial CGLP term coverage");
    long double activity_hi = 0;
    for (int i = 0; i < n; ++i)
      activity_hi = hi(activity_hi + hi((long double)result.gamma[i] * availability[i]));
    result.delta = delta_lower;
    result.violation = down(lo((long double)delta_lower-activity_hi));
    if (!std::isfinite(result.violation)) return finish("nonfinite repaired CGLP violation");
    result.valid = true;
    return finish("all radial cutoff terms certified");
  } catch (const std::exception& error) { return finish(error.what()); }
}

Stats add_root_cuts(Highs& target, const util::InstanceData& raw, double wall_cap,
                    const Settings& settings) {
  Stats stats;
  stats.enabled = enabled();
  if (!stats.enabled) return stats;
  stats.local_policy = settings.local_policy || local_policy_enabled();
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    stats.reason = reason;
    stats.seconds = elapsed(start);
    std::ostringstream values;
    values << std::setprecision(17) << " upper=" << stats.upper
           << " violation=" << stats.last_violation;
    std::cout << "[radial-cglp-cuts] matched=" << stats.matched << " added=" << stats.added
              << " rounds=" << stats.rounds << " source=" << stats.source << values.str()
              << " seed_lp_solves=" << stats.seed_lp_solves << " cglp_solves=" << stats.cglp_solves
              << " uniform_solves=" << stats.uniform_cglp_solves
              << " weighted_solves=" << stats.weighted_cglp_solves
              << " local_policy=" << stats.local_policy
              << " local_lp_solves=" << stats.local_lp_solves
              << " local_candidates=" << stats.local_candidates
              << " local_cglp_solves=" << stats.local_cglp_solves
              << " local_selected=" << stats.local_selected
              << " local_iterations=" << stats.local_simplex_iterations
              << " chosen_policy=" << stats.chosen_policy
              << " probes=" << stats.probes << " probe_captures=" << stats.probe_captures
              << " seconds=" << stats.seconds << " reason=" << reason << '\n';
    return stats;
  };
  if (!ieee()) return finish("radial CGLP requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      !std::isfinite(settings.seed_time_limit) || settings.seed_time_limit <= 0 ||
      !std::isfinite(settings.probe_time_limit) || settings.probe_time_limit <= 0 ||
      settings.max_rounds <= 0 || settings.max_rounds > 3 ||
      settings.max_simplex_iterations <= 0 || std::isnan(wall_cap) || wall_cap <= 0)
    return finish("no valid radial CGLP root allowance");
  if (raw.ul_num_primal_vars <= 0 || target.getNumCol() < raw.num_primal_vars)
    return finish("target original primal prefix missing");
  const auto& types = target.getLp().integrality_;
  if (!types.empty()) {
    if (types.size() < std::size_t(raw.ul_num_primal_vars))
      return finish("target leader type layout is incomplete");
    for (int j = 0; j < raw.ul_num_primal_vars; ++j)
      if (types[j] != HighsVarType::kContinuous)
        return finish("requires continuous target leaders for a valid objective upper seed");
  }
  if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
    return finish("radial CGLP currently supports the native HiGHS auxiliary backend only");
  const double allowance = std::min({10.0, wall_cap, settings.time_limit});
  auto remaining = [&]() { return allowance-elapsed(start); };
  try {
    Data data;
    vector_price_bound::Settings detection;
    detection.max_items = settings.max_items;
    detection.max_resources = settings.max_resources;
    detection.max_leader_budgets = settings.max_leader_budgets;
    std::string reason;
    if (!vector_price_bound::detect(raw, data, reason, detection)) return finish(reason);
    if (!validate(data, settings, reason)) return finish(reason);
    for (int i = 0; i < data.item_count; ++i) {
      const int j = data.leader_column.empty() ? i : data.leader_column[i];
      if (j >= raw.ul_num_primal_vars || !std::isfinite(target.getLp().col_lower_[j]) ||
          !std::isfinite(target.getLp().col_upper_[j]) || target.getLp().col_lower_[j] < 0 ||
          target.getLp().col_upper_[j] > 1)
        return finish("target mapped leader lacks the required genuine unit box");
    }
    stats.matched = true;
    if (!(remaining() > 0)) return finish("radial CGLP allowance exhausted before seed");
    vector_price_bound::Settings seed_settings = detection;
    seed_settings.time_limit = std::min({2.0, settings.seed_time_limit, remaining()});
    seed_settings.max_splits = 0;
    seed_settings.compact_relaxation = true;
    seed_settings.max_lp_solves = 100;
    seed_settings.max_simplex_iterations = 100000;
    const auto seed = vector_price_bound::compute_bound(data, seed_settings);
    stats.seed_lp_solves = seed.lp_solves;
    if (!seed.has_incumbent || !std::isfinite(seed.upper_bound) || seed.upper_bound < 0)
      return finish("no guarded feasible continuous-leader upper seed");
    stats.upper = seed.upper_bound;
    for (int round = 0; round < settings.max_rounds; ++round) {
      if (!(remaining() > 0)) return finish("radial CGLP root allowance exhausted");
      std::vector<double> point, actual;
      bool found = get_point(target, data, false, std::min(0.25, remaining()),
                             settings.max_simplex_iterations, point);
      stats.source = found ? "lp-clone" : "none";
      // A one-thread annotated probe preserves the actual SD root route.
      // user_interrupt is deliberately unused: the hook does not stop root
      // processing, hence the independent <=.25s wall and max-node caps.
      if (settings.annotated_probe && auxiliarySolveThreads() == 1 && remaining() > 0) {
        ++stats.probes;
        if (get_point(target, data, true,
                      std::min({0.25, settings.probe_time_limit, remaining()}),
                      settings.max_simplex_iterations, actual)) {
          ++stats.probe_captures;
          point = std::move(actual);
          found = true;
          stats.source = "annotated-root-probe";
        }
      }
      if (!found) return finish("no valid root availability point captured");
      LocalPolicyResult local;
      if (stats.local_policy && remaining() > 0) {
        local = select_local_policy(data, point, remaining(), settings,
                                    util::aux_lp_backend(target));
        stats.local_lp_solves += local.lp_solves;
        stats.local_simplex_iterations += local.simplex_iterations;
        if (local.valid) ++stats.local_candidates;
      }
      Settings uniform_settings = settings;
      uniform_settings.policy_weights.clear();
      // Reserve a fair part of the remaining allowance for every supplied
      // policy; all candidates still share one absolute root deadline.
      const bool weighted = !settings.policy_weights.empty();
      int pending = 1+int(weighted)+int(local.valid);
      auto cut = separate(data, stats.upper, point, remaining()/pending, uniform_settings);
      --pending;
      stats.uniform_cglp_solves += cut.lp_solves;
      stats.cglp_solves += cut.lp_solves;
      stats.chosen_policy = "uniform";
      if (weighted && remaining() > 0) {
        const auto weighted_cut = separate(data, stats.upper, point, remaining()/pending, settings);
        --pending;
        stats.weighted_cglp_solves += weighted_cut.lp_solves;
        stats.cglp_solves += weighted_cut.lp_solves;
        if (weighted_cut.valid && (!cut.valid || weighted_cut.violation > cut.violation)) {
          cut = weighted_cut;
          stats.chosen_policy = "weighted";
        }
      }
      if (local.valid && remaining() > 0) {
        Settings local_settings = settings;
        local_settings.policy_weights = std::move(local.theta);
        const auto local_cut = separate(data, stats.upper, point, remaining(), local_settings);
        stats.local_cglp_solves += local_cut.lp_solves;
        stats.cglp_solves += local_cut.lp_solves;
        if (local_cut.valid && (!cut.valid || local_cut.violation > cut.violation)) {
          cut = local_cut;
          stats.chosen_policy = "local";
        }
      }
      ++stats.rounds;
      stats.last_violation = cut.violation;
      if (!cut.valid) return finish(cut.reason);
      if (!(cut.violation > 1e-7))
        return finish("no supplied policy produced a repaired separating radial CGLP row");
      if (!(remaining() > 0)) return finish("radial CGLP allowance exhausted before cut delivery");
      if (!append(target, data, cut, round)) return finish("CGLP row vacuous after coefficient compensation");
      ++stats.added;
      if (stats.chosen_policy == "local") ++stats.local_selected;
    }
    return finish("bounded radial CGLP rounds completed");
  } catch (const std::exception& error) { return finish(error.what()); }
}
}  // namespace highs::bilevel::core::radial_cglp_cuts
