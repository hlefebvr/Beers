#include <bilevel/core/radial_value_cglp.h>

#include <Highs.h>
#include <bilevel/core/radial_cglp_cuts.h>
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

namespace highs::bilevel::core::radial_value_cglp {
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
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}
void check(HighsStatus status, const char* action) {
  if (status == HighsStatus::kError)
    throw std::runtime_error(std::string("HiGHS rejected ") + action);
}
bool ieee() {
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::fegetround() == FE_TONEAREST && std::numeric_limits<double>::is_iec559 &&
      std::numeric_limits<long double>::is_iec559;
#endif
}
bool validate(const Data& d, const Settings& o, std::string& reason) {
  if (d.item_count <= 0 || d.item_count > std::min(250, o.max_items) ||
      d.p.size() != std::size_t(d.item_count) || d.follower_rows.empty() ||
      d.follower_rows.size() != d.b.size() || d.leader_rows.size() != d.d.size() ||
      d.follower_rows.size() > std::size_t(std::max(0, std::min(32, o.max_resources))) ||
      d.leader_rows.size() > std::size_t(std::max(0, std::min(64, o.max_leader_budgets)))) {
    reason = "radial value CGLP size or dimension allowance refused";
    return false;
  }
  for (const auto* values : {&d.p, &d.b, &d.d})
    for (double v : *values) if (!std::isfinite(v) || v <= 0) {
      reason = "radial value CGLP requires finite positive packing data";
      return false;
    }
  for (const auto* rows : {&d.leader_rows, &d.follower_rows})
    for (const auto& row : *rows) {
      int previous = -1;
      for (const auto& e : row) {
        if (e.column <= previous || e.column < 0 || e.column >= d.item_count ||
            !std::isfinite(e.value) || e.value <= 0) {
          reason = "radial value CGLP requires sorted positive finite packing entries";
          return false;
        }
        previous = e.column;
      }
    }
  // Dense resources allow the positive F/p denominator certificate. The
  // zero-Dlo proof would permit sparse rows, but is not the current contract.
  for (const auto& row : d.follower_rows)
    if (row.size() != std::size_t(d.item_count)) {
      reason = "radial value CGLP currently requires dense positive follower resources";
      return false;
    }
  if (!o.policy_weights.empty()) {
    if (o.policy_weights.size() != std::size_t(d.item_count)) {
      reason = "radial value CGLP policy dimension differs";
      return false;
    }
    for (double theta : o.policy_weights)
      if (!std::isfinite(theta) || theta < 0 || theta > 1) {
        reason = "radial value CGLP policy must be boxed and finite";
        return false;
      }
  }
  if (!d.leader_column.empty()) {
    auto columns = d.leader_column;
    std::sort(columns.begin(), columns.end());
    if (columns.size() != std::size_t(d.item_count) || columns.front() < 0 ||
        std::adjacent_find(columns.begin(), columns.end()) != columns.end()) {
      reason = "invalid original leader column map";
      return false;
    }
  }
  return true;
}

struct Halfspace { std::vector<double> g; double h = 0.0; };
using Term = std::vector<Halfspace>;
struct System {
  std::vector<double> c, lower, upper;
  std::vector<Term> terms;
  double scale = 1.0;
  double availability_lower = 0.0;
};

// A cheap covering-knapsack multiplier for each individual leader budget.
// Sorting and rounded ratios choose arbitrary nonnegative mu only. Each
// resulting min_D Q certificate is independently repaired against original
// p*theta and W. This bound is theta-specific, never the supplied global L.
double availability_bound(const Data& d, const std::vector<double>& theta,
                          const std::vector<double>& c) {
  double best = 0.0;
  for (std::size_t j = 0; j < c.size(); ++j) if (c[j] > 0) {
    std::vector<std::pair<double, double>> choices;
    for (const auto& e : d.leader_rows[j]) {
      const double ratio = (d.p[e.column] * theta[e.column]) / e.value;
      if (!std::isfinite(ratio)) { choices.clear(); break; }
      choices.push_back({ratio, e.value});
    }
    if (choices.empty()) continue;
    std::sort(choices.begin(), choices.end());
    long double covered = 0;
    double mu = 0;
    for (const auto& choice : choices) {
      covered += choice.second;
      mu = choice.first;
      if (covered >= c[j]) break;
    }
    if (!(mu >= 0) || !std::isfinite(mu)) continue;
    long double bound = lo((long double)c[j] * mu);
    std::vector<long double> weighted_hi(d.item_count, 0.0L);
    for (const auto& e : d.leader_rows[j])
      weighted_hi[e.column] = hi((long double)e.value * mu);
    for (int i = 0; i < d.item_count; ++i) {
      const long double q_lo = lo((long double)d.p[i] * theta[i]);
      bound = lo(bound + std::min(0.0L, lo(q_lo - weighted_hi[i])));
    }
    const double candidate = down(bound);
    if (std::isfinite(candidate)) best = std::max(best, candidate);
  }
  return best;
}

Halfspace normalize(std::vector<double> g, double h) {
  double scale = std::max(1.0, std::abs(h));
  for (double v : g) {
    if (!std::isfinite(v)) throw std::runtime_error("nonfinite radial value disjunct coefficient");
    scale = std::max(scale, std::abs(v));
  }
  if (!std::isfinite(h)) throw std::runtime_error("nonfinite radial value disjunct RHS");
  for (double& v : g) v = down(lo((long double)v / scale));
  if (h != 0) h = up(hi((long double)h / scale));
  for (double v : g) if (!std::isfinite(v))
    throw std::runtime_error("nonfinite normalized radial value coefficient");
  if (!std::isfinite(h)) throw std::runtime_error("nonfinite normalized radial value RHS");
  return {std::move(g), h};
}

System make_system(const Data& d, double upper, const Settings& o) {
  System s;
  const int n = d.item_count;
  const std::vector<double> theta = o.policy_weights.empty() ? std::vector<double>(n, 1) : o.policy_weights;
  long double total_hi = 0;
  for (double p : d.p) total_hi = hi(total_hi + p);
  while (s.scale < total_hi) {
    s.scale *= 2;
    if (!std::isfinite(s.scale) || s.scale >= kHighsInf / 10)
      throw std::runtime_error("no finite radial value power-of-two objective scale");
  }
  const double tlo = std::max(0.0, down(lo((long double)o.global_lower_bound / s.scale)));
  const double thi = std::min(1.0, up(hi((long double)upper / s.scale)));
  if (!(tlo <= thi)) throw std::runtime_error("radial value objective box is empty");
  s.lower.assign(n + 1, 0);
  s.upper.assign(n + 1, 1);
  s.lower[n] = tlo;
  s.upper[n] = thi;
  for (std::size_t j = 0; j < d.leader_rows.size(); ++j) {
    long double sum = 0;
    for (const auto& e : d.leader_rows[j]) sum = lo(sum + e.value);
    const double value = down(lo(sum - d.d[j]));
    if (!std::isfinite(value)) throw std::runtime_error("nonfinite radial value availability budget");
    s.c.push_back(value);
  }
  s.availability_lower = availability_bound(d, theta, s.c);
  std::vector<double> availability(n + 1);
  for (int i = 0; i < n; ++i) availability[i] = down(lo((long double)d.p[i] * theta[i]));
  availability[n] = -s.scale;
  s.terms.push_back({normalize(std::move(availability), 0)});
  for (std::size_t r = 0; r < d.follower_rows.size(); ++r) {
    long double ratio_lo = ld_inf, total_resource_hi = 0;
    for (int i = 0; i < n; ++i) {
      const double f = d.follower_rows[r][i].value;
      ratio_lo = std::min(ratio_lo, lo((long double)f / d.p[i]));
      total_resource_hi = hi(total_resource_hi + hi((long double)f * theta[i]));
    }
    const double dlo = std::max(0.0, down(lo(ratio_lo * s.availability_lower)));
    const double dhi = up(total_resource_hi);
    if (!std::isfinite(dlo) || !std::isfinite(dhi) || dlo > dhi)
      throw std::runtime_error("nonfinite radial value denominator box");
    Term term;
    for (int plane = 0; plane < 2; ++plane) {
      const double endpoint = plane == 0 ? thi : tlo;
      const double denominator = plane == 0 ? dlo : dhi;
      std::vector<double> g(n + 1);
      for (int i = 0; i < n; ++i) {
        const long double bp_lo = lo((long double)d.b[r] * d.p[i]);
        const long double zf_hi = hi(hi((long double)s.scale * endpoint) * d.follower_rows[r][i].value);
        g[i] = down(lo(lo(bp_lo - zf_hi) * theta[i]));
      }
      // Negative coefficient needs the negative of an UPPER product.
      g[n] = down(lo(-hi((long double)s.scale * denominator)));
      // Negative RHS needs the negative of a LOWER product, enlarging <=.
      const long double product_lo = lo(lo((long double)s.scale * endpoint) * denominator);
      const double h = up(hi(-product_lo));
      term.push_back(normalize(std::move(g), h));
    }
    s.terms.push_back(std::move(term));
  }
  return s;
}

void add_row(HighsLp& lp, const Row& entries, double lower, double upper) {
  for (const auto& e : entries) if (e.value != 0) {
    lp.a_matrix_.index_.push_back(e.column);
    lp.a_matrix_.value_.push_back(e.value);
  }
  lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  lp.row_lower_.push_back(lower);
  lp.row_upper_.push_back(upper);
  ++lp.num_row_;
}

double certify_term(const Data& d, const System& s, const Term& term,
                    const std::vector<double>& gamma,
                    const std::vector<double>& candidate, int base) {
  const int n = d.item_count, dimension = n + 1, m = int(s.c.size());
  auto multiplier = [&](int column) {
    if (!std::isfinite(candidate[column])) throw std::runtime_error("nonfinite radial value multiplier");
    return std::max(0.0, candidate[column]);
  };
  std::vector<long double> residual(gamma.begin(), gamma.end());
  long double bound = 0;
  for (int j = 0; j < m; ++j) {
    const double mu = multiplier(base + j);
    bound = lo(bound + lo((long double)s.c[j] * mu));
    for (const auto& e : d.leader_rows[j])
      residual[e.column] = lo(residual[e.column] - hi((long double)e.value * mu));
  }
  for (int i = 0; i < dimension; ++i) {
    const double upper = multiplier(base + m + i);
    const double lower = multiplier(base + m + dimension + i);
    bound = lo(bound - hi((long double)s.upper[i] * upper));
    bound = lo(bound + lo((long double)s.lower[i] * lower));
    residual[i] = lo(lo(residual[i] + upper) - lower);
  }
  for (int r = 0; r < int(term.size()); ++r) {
    const double tau = multiplier(base + m + 2 * dimension + r);
    bound = lo(bound - hi((long double)term[r].h * tau));
    for (int i = 0; i < dimension; ++i)
      residual[i] = lo(residual[i] + lo((long double)term[r].g[i] * tau));
  }
  // All variable bounds are nonnegative. A residual LOWER enclosure
  // therefore suffices; t's positive lower endpoint must be retained.
  for (int i = 0; i < dimension; ++i) {
    if (!std::isfinite(residual[i])) throw std::runtime_error("nonfinite radial value residual");
    const long double term_lo = std::min(lo(residual[i] * s.lower[i]), lo(residual[i] * s.upper[i]));
    bound = lo(bound + term_lo);
  }
  const double result = down(bound);
  if (!std::isfinite(bound) || !std::isfinite(result))
    throw std::runtime_error("nonfinite radial value term certificate");
  return result;
}

struct RootObserver : HighsMipHeuristicHook {
  std::vector<double> point;
  void runHeuristics(HighsMipHeuristicCallPoint call, const HighsCallbackOutput& out,
                     HighsCallbackInput&) override {
    if (call == HighsMipHeuristicCallPoint::kFirstRootLp && point.empty()) point = out.mip_solution;
  }
};

bool probe_point(Highs& target, const Data& d, int follower_offset, bool annotated,
                 double cap, int iterations, std::vector<double>& availability,
                 double& objective, long long& used_iterations) {
  if (!(cap > 0) || iterations <= 0) return false;
  const auto start = Clock::now();
  RootObserver observer;
  Highs probe;
  check(probe.passOptions(target.getOptions()), "radial value probe options");
  check(probe.setOptionValue("output_flag", false), "radial value probe quiet flag");
  check(probe.setOptionValue("parallel", "off"), "radial value probe serial mode");
  check(probe.setOptionValue("threads", auxiliarySolveThreads()), "radial value probe threads");
  check(probe.setOptionValue("time_limit", cap), "radial value probe time limit");
  check(probe.setOptionValue("simplex_iteration_limit", iterations), "radial value probe iteration limit");
  HighsLp model = target.getLp();
  if (annotated) {
    check(probe.setOptionValue("solver", "choose"), "radial value annotated probe solver");
    check(probe.setOptionValue("mip_max_nodes", HighsInt(1)), "radial value probe node limit");
    check(probe.setOptionValue("mip_bilevel_root_heuristics", false), "radial value probe bilevel heuristics");
    check(probe.setOptionValue("mip_heuristic_effort", 0.0), "radial value probe heuristic effort");
    for (const char* option : {"mip_heuristic_run_feasibility_jump", "mip_heuristic_run_rins",
                              "mip_heuristic_run_rens", "mip_heuristic_run_root_reduced_cost",
                              "mip_heuristic_run_zi_round", "mip_heuristic_run_shifting"})
      check(probe.setOptionValue(option, false), "radial value probe native heuristic switch");
    check(probe.setMipHeuristicHook(&observer), "radial value root observer");
  } else {
    model.integrality_.clear();
    model.bilevel_.clear();
    check(probe.setOptionValue("solver", "simplex"), "radial value LP clone solver");
  }
  check(probe.passModel(std::move(model)), "radial value probe model");
  if (!(cap - elapsed(start) > 0)) return false;
  check(probe.setOptionValue("time_limit", cap - elapsed(start)), "radial value probe remaining deadline");
  const auto status = probe.run();
  used_iterations += std::max<HighsInt>(0, probe.getInfo().simplex_iteration_count);
  if (annotated) check(probe.setMipHeuristicHook(nullptr), "clear radial value observer");
  if (status == HighsStatus::kError || (!annotated && !probe.getSolution().value_valid)) return false;
  const auto& point = annotated ? observer.point : probe.getSolution().col_value;
  if (point.size() < std::size_t(target.getNumCol())) return false;
  availability.resize(d.item_count);
  long double value = 0;
  for (int i = 0; i < d.item_count; ++i) {
    const int original = d.leader_column.empty() ? i : d.leader_column[i];
    const double x = point[original], y = point[follower_offset + i];
    if (!std::isfinite(x) || x < -1e-5 || x > 1 + 1e-5 || !std::isfinite(y)) return false;
    availability[i] = 1 - std::clamp(x, 0.0, 1.0);
    value += (long double)d.p[i] * y;
  }
  objective = static_cast<double>(value);
  return std::isfinite(objective) && objective >= 0;
}

bool append(Highs& target, const Data& d, int follower_offset,
             const CutResult& cut, int round, bool& objective_row) {
  objective_row = false;
  double threshold = 1e-9;
  check(target.getOptionValue("small_matrix_value", threshold), "radial value matrix threshold");
  threshold = std::max(1e-9, threshold);
  long double sum_hi = 0;
  for (double gamma : cut.gamma) sum_hi = hi(sum_hi + gamma);
  long double rhs_lo = lo((long double)cut.delta - sum_hi);
  std::vector<std::pair<int, double>> entries;
  auto add = [&](int column, double coefficient) {
    if (!std::isfinite(coefficient) || std::abs(coefficient) >= kHighsInf)
      throw std::runtime_error("nonfinite radial value delivery coefficient");
    if (std::abs(coefficient) <= threshold)
      rhs_lo = lo(rhs_lo - std::max(0.0, coefficient));
    else entries.push_back({column, coefficient});
  };
  for (int i = 0; i < d.item_count; ++i) {
    add(d.leader_column.empty() ? i : d.leader_column[i], -cut.gamma[i]);
    // Increasing a coefficient on original nonnegative y weakens >=.
    const double coefficient = up(hi(hi((long double)cut.beta * d.p[i]) / cut.scale));
    add(follower_offset + i, coefficient);
    if (cut.beta != 0 && std::abs(coefficient) > threshold) objective_row = true;
  }
  const double rhs = down(rhs_lo);
  if (entries.empty() || !std::isfinite(rhs) || std::abs(rhs) >= kHighsInf) return false;
  std::sort(entries.begin(), entries.end());
  std::vector<int> index;
  std::vector<double> value;
  for (const auto& e : entries) { index.push_back(e.first); value.push_back(e.second); }
  util::hgs_add_constr(target, int(index.size()), index, value, util::hgs_greater_equal(), rhs,
                     "radial_value_cglp_" + std::to_string(round));
  util::hgs_update(target);
  return true;
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_RADIAL_VALUE_CGLP", false); }

CutResult separate(const Data& data, double upper, const std::vector<double>& availability,
                   double objective, double wall_cap, const Settings& settings) {
  CutResult result;
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    result.reason = reason;
    result.seconds = elapsed(start);
    return result;
  };
  if (!ieee()) return finish("radial value CGLP requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0 || settings.max_simplex_iterations <= 0)
    return finish("no radial value CGLP work allowance");
  if (!std::isfinite(upper) || upper < 0 || !std::isfinite(settings.global_lower_bound) ||
      settings.global_lower_bound < 0 || settings.global_lower_bound > upper)
    return finish("radial value CGLP requires certified finite compatible objective bounds");
  if (!validate(data, settings, result.reason)) return finish(result.reason);
  const int n = data.item_count, dimension = n + 1, m = int(data.leader_rows.size());
  if (availability.size() != std::size_t(n) || !std::isfinite(objective) || objective < 0)
    return finish("invalid radial value target point");
  for (double a : availability)
    if (!std::isfinite(a) || a < 0 || a > 1) return finish("radial value target availability outside unit box");
  const double allowance = std::min({10.0, settings.time_limit, wall_cap});
  try {
    const System system = make_system(data, upper, settings);
    result.scale = system.scale;
    result.t_lower = system.lower[n];
    result.t_upper = system.upper[n];
    result.availability_lower_bound = system.availability_lower;
    result.expected_terms = int(system.terms.size());
    const double width = result.t_upper - result.t_lower;
    result.objective_normalization_weight = settings.box_width_normalization ?
        std::max(1e-6, std::min(1.0, width)) : 1.0;
    std::vector<int> offsets;
    const int delta = 2 * dimension;
    int columns = delta + 1;
    for (const auto& term : system.terms) {
      offsets.push_back(columns);
      columns += m + 2 * dimension + int(term.size());
    }
    if (columns > 20000) return finish("radial value CGLP column allowance refused");
    HighsLp model;
    model.num_col_ = columns;
    model.col_cost_.assign(columns, 0);
    model.col_lower_.assign(columns, 0);
    model.col_upper_.assign(columns, kHighsInf);
    model.col_lower_[delta] = -kHighsInf;
    model.col_cost_[delta] = -1;
    for (int i = 0; i < n; ++i) {
      model.col_cost_[i] = availability[i];
      model.col_cost_[dimension + i] = -availability[i];
    }
    const double t = objective / system.scale;
    if (!std::isfinite(t)) return finish("nonfinite radial value objective coordinate");
    model.col_cost_[n] = t;
    model.col_cost_[dimension + n] = -t;
    model.a_matrix_.format_ = MatrixFormat::kRowwise;
    model.a_matrix_.start_.assign(1, 0);
    for (int s = 0; s < int(system.terms.size()); ++s) {
      const auto& term = system.terms[s];
      const int base = offsets[s], tau = base + m + 2 * dimension;
      std::vector<Row> equations(dimension);
      for (int i = 0; i < dimension; ++i) {
        equations[i] = {{i, 1}, {dimension + i, -1}, {base + m + i, 1},
                        {base + m + dimension + i, -1}};
        for (int r = 0; r < int(term.size()); ++r) equations[i].push_back({tau + r, term[r].g[i]});
      }
      for (int j = 0; j < m; ++j)
        for (const auto& e : data.leader_rows[j]) equations[e.column].push_back({base + j, -e.value});
      for (const auto& equation : equations) add_row(model, equation, 0, 0);
      Row row{{delta, 1}};
      for (int j = 0; j < m; ++j) row.push_back({base + j, -system.c[j]});
      for (int i = 0; i < dimension; ++i) {
        row.push_back({base + m + i, system.upper[i]});
        row.push_back({base + m + dimension + i, -system.lower[i]});
      }
      for (int r = 0; r < int(term.size()); ++r) row.push_back({tau + r, term[r].h});
      add_row(model, row, -kHighsInf, 0);
    }
    Row norm;
    for (int i = 0; i < 2 * dimension; ++i)
      norm.push_back({i, i % dimension == n ? result.objective_normalization_weight : 1.0});
    add_row(model, norm, -kHighsInf, 1);
    const double remaining = allowance - elapsed(start);
    if (!(remaining > 0)) return finish("radial value allowance exhausted before CGLP");
    Highs solver;
    util::hgs_init(solver);
    check(solver.setOptionValue("output_flag", false), "radial value quiet flag");
    check(solver.setOptionValue("solver", "simplex"), "radial value simplex solver");
    check(solver.setOptionValue("parallel", "off"), "radial value serial solver");
    check(solver.setOptionValue("threads", auxiliarySolveThreads()), "radial value auxiliary threads");
    check(solver.passModel(std::move(model)), "radial value CGLP model");
    check(solver.setOptionValue("time_limit", std::max(0.0, allowance - elapsed(start))), "radial value solve deadline");
    check(solver.setOptionValue("simplex_iteration_limit", settings.max_simplex_iterations), "radial value iteration cap");
    ++result.lp_solves;
    check(solver.run(), "radial value CGLP solve");
    result.simplex_iterations = std::max<HighsInt>(0, solver.getInfo().simplex_iteration_count);
    const auto& candidate = solver.getSolution().col_value;
    if (!solver.getSolution().value_valid || candidate.size() != std::size_t(columns))
      return finish("no finite radial value multiplier candidate");
    std::vector<double> gamma(dimension);
    for (int i = 0; i < dimension; ++i) {
      gamma[i] = candidate[i] - candidate[dimension + i];
      if (!std::isfinite(gamma[i])) return finish("nonfinite radial value common coefficient");
    }
    double lower = inf;
    for (int s = 0; s < int(system.terms.size()); ++s) {
      if (!(allowance - elapsed(start) > 0)) return finish("incomplete radial value term allowance");
      lower = std::min(lower, certify_term(data, system, system.terms[s], gamma, candidate, offsets[s]));
      ++result.terms;
    }
    if (result.terms != result.expected_terms) return finish("incomplete radial value disjunction");
    long double activity_hi = 0;
    for (int i = 0; i < n; ++i) activity_hi = hi(activity_hi + hi((long double)gamma[i] * availability[i]));
    const long double target_t = gamma[n] >= 0 ? hi((long double)objective / system.scale) :
                                                               lo((long double)objective / system.scale);
    activity_hi = hi(activity_hi + hi((long double)gamma[n] * target_t));
    result.gamma.assign(gamma.begin(), gamma.begin() + n);
    result.beta = gamma[n];
    result.delta = lower;
    result.violation = down(lo((long double)lower - activity_hi));
    if (!std::isfinite(result.violation)) return finish("nonfinite radial value repaired violation");
    result.valid = true;
    return finish("all multi-row radial value terms certified");
  } catch (const std::exception& error) { return finish(error.what()); }
}

Stats add_root_cuts(Highs& target, const util::InstanceData& raw, double wall_cap,
                    const Settings& settings) {
  Stats stats;
  stats.enabled = enabled();
  if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    stats.reason = reason;
    stats.seconds = elapsed(start);
    std::ostringstream values;
    values << std::setprecision(17) << " lower=" << stats.lower << " upper=" << stats.upper
           << " beta=" << stats.last_beta << " violation=" << stats.last_violation
           << " objective_weight=" << stats.objective_normalization_weight
           << " sampled_z=" << stats.sampled_z << " below_floor=" << stats.below_floor
           << " above_upper=" << stats.above_upper
           << " required_z_diagnostic=" << stats.required_z;
    std::cout << "[radial-value-cglp] matched=" << stats.matched << " added=" << stats.added
              << " objective_rows=" << stats.objective_rows << values.str()
              << " above_floor_rows=" << stats.above_floor_rows
              << " rounds=" << stats.rounds << " source=" << stats.source
              << " policy=" << stats.chosen_policy << " seed_lp_solves=" << stats.seed_lp_solves
              << " cglp_solves=" << stats.cglp_solves << " probes=" << stats.probes
              << " captures=" << stats.probe_captures << " local_lp_solves=" << stats.local_lp_solves
              << " local_candidates=" << stats.local_candidates << " iterations=" << stats.simplex_iterations
              << " seconds=" << stats.seconds << " reason=" << reason << '\n';
    return stats;
  };
  if (!ieee()) return finish("radial value CGLP requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      !std::isfinite(settings.seed_time_limit) || settings.seed_time_limit <= 0 ||
      !std::isfinite(settings.probe_time_limit) || settings.probe_time_limit <= 0 ||
      settings.max_rounds <= 0 || settings.max_rounds > 3 || settings.max_simplex_iterations <= 0 ||
      !std::isfinite(settings.global_lower_bound) || settings.global_lower_bound < 0 ||
      std::isnan(wall_cap) || wall_cap <= 0)
    return finish("no valid radial value root allowance");
  if (raw.ul_num_primal_vars <= 0 || target.getNumCol() < raw.num_primal_vars)
    return finish("radial value target original primal prefix missing");
  const auto& types = target.getLp().integrality_;
  if (!types.empty()) {
    if (types.size() < std::size_t(raw.ul_num_primal_vars)) return finish("incomplete radial value target type prefix");
    for (int j = 0; j < raw.ul_num_primal_vars; ++j)
      if (types[j] != HighsVarType::kContinuous)
        return finish("requires continuous target leaders for a valid radial value upper seed");
  }
  if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
    return finish("radial value CGLP currently supports the native HiGHS auxiliary backend only");
  const double allowance = std::min({10.0, settings.time_limit, wall_cap});
  auto remaining = [&]() { return allowance - elapsed(start); };
  auto iterations = [&]() { return std::max<long long>(0, settings.max_simplex_iterations - stats.simplex_iterations); };
  try {
    Data data;
    vector_price_bound::Settings detection;
    detection.max_items = settings.max_items;
    detection.max_resources = settings.max_resources;
    detection.max_leader_budgets = settings.max_leader_budgets;
    std::string why;
    if (!vector_price_bound::detect(raw, data, why, detection) || !validate(data, settings, why)) return finish(why);
    for (int i = 0; i < data.item_count; ++i) {
      const int x = data.leader_column.empty() ? i : data.leader_column[i];
      const int y = raw.ul_num_primal_vars + i;
      if (x >= raw.ul_num_primal_vars || y >= target.getNumCol() ||
          target.getLp().col_lower_[x] < 0 || target.getLp().col_upper_[x] > 1 ||
          !std::isfinite(target.getLp().col_lower_[x]) || !std::isfinite(target.getLp().col_upper_[x]) ||
          !std::isfinite(target.getLp().col_lower_[y]) || target.getLp().col_lower_[y] < 0)
        return finish("radial value target original unit/nonnegative boxes missing");
    }
    stats.matched = true;
    stats.lower = settings.global_lower_bound;
    if (!(remaining() > 0)) return finish("radial value allowance exhausted before upper seed");
    vector_price_bound::Settings seed = detection;
    seed.time_limit = std::min({2.0, settings.seed_time_limit, remaining()});
    seed.max_splits = 0;
    seed.compact_relaxation = true;
    seed.max_lp_solves = 100;
    seed.max_simplex_iterations = std::min<long long>(100000, iterations());
    const auto upper = vector_price_bound::compute_bound(data, seed);
    stats.seed_lp_solves = upper.lp_solves;
    stats.simplex_iterations += upper.simplex_iterations;
    if (!upper.has_incumbent || !std::isfinite(upper.upper_bound) || upper.upper_bound < stats.lower)
      return finish("no guarded feasible compatible radial value upper seed");
    stats.upper = upper.upper_bound;
    for (int round = 0; round < settings.max_rounds; ++round) {
      if (!(remaining() > 0) || iterations() <= 0) return finish("radial value shared root allowance exhausted");
      std::vector<double> point, actual;
      double objective = 0, actual_objective = 0;
      ++stats.probes;
      bool found = probe_point(target, data, raw.ul_num_primal_vars, false,
          std::min(0.25, remaining()), int(iterations()), point, objective, stats.simplex_iterations);
      stats.source = found ? "lp-clone-primal-objective" : "none";
      if (settings.annotated_probe && auxiliarySolveThreads() == 1 && remaining() > 0 && iterations() > 0) {
        ++stats.probes;
        if (probe_point(target, data, raw.ul_num_primal_vars, true,
            std::min({0.25, settings.probe_time_limit, remaining()}), int(iterations()),
            actual, actual_objective, stats.simplex_iterations)) {
          point = std::move(actual);
          objective = actual_objective;
          found = true;
          ++stats.probe_captures;
          stats.source = "annotated-root-primal-objective";
        }
      }
      if (!found) return finish("no finite radial value root primal point captured");
      stats.sampled_z = objective;
      stats.below_floor = objective < stats.lower;
      stats.above_upper = objective > stats.upper;
      std::vector<std::pair<std::string, std::vector<double>>> policies{{"uniform", {}}};
      if (!settings.policy_weights.empty()) policies.push_back({"weighted", settings.policy_weights});
      if (settings.local_policy && remaining() > 0 && iterations() > 0) {
        radial_cglp_cuts::Settings local_settings;
        local_settings.max_items = settings.max_items;
        local_settings.max_resources = settings.max_resources;
        local_settings.max_leader_budgets = settings.max_leader_budgets;
        local_settings.local_policy_max_simplex_iterations = int(std::min<long long>(20000, iterations()));
        const auto local = radial_cglp_cuts::select_local_policy(data, point, remaining(), local_settings);
        stats.local_lp_solves += local.lp_solves;
        stats.simplex_iterations += local.simplex_iterations;
        if (local.valid) {
          ++stats.local_candidates;
          policies.push_back({"local", local.theta});
        }
      }
      CutResult best;
      for (int candidate = 0; candidate < int(policies.size()); ++candidate) {
        if (!(remaining() > 0) || iterations() <= 0) break;
        const int pending = int(policies.size()) - candidate;
        Settings work = settings;
        work.policy_weights = policies[candidate].second;
        work.max_simplex_iterations = int(std::max<long long>(1, iterations() / pending));
        const auto cut = separate(data, stats.upper, point, objective, remaining() / pending, work);
        stats.cglp_solves += cut.lp_solves;
        stats.simplex_iterations += cut.simplex_iterations;
        if (cut.valid && (!best.valid || cut.violation > best.violation)) {
          best = cut;
          stats.chosen_policy = policies[candidate].first;
        }
      }
      ++stats.rounds;
      stats.last_beta = best.beta;
      stats.last_violation = best.violation;
      stats.objective_normalization_weight = best.objective_normalization_weight;
      stats.required_z = std::numeric_limits<double>::quiet_NaN();
      if (best.valid && best.beta > 0) {
        long double activity = 0;
        for (int i = 0; i < data.item_count; ++i)
          activity += (long double)best.gamma[i] * point[i];
        const double required = static_cast<double>(
            ((long double)best.scale * ((long double)best.delta - activity)) / best.beta);
        if (std::isfinite(required)) stats.required_z = required;
      }
      if (!best.valid) return finish("no complete certified radial value candidate");
      if (!(best.violation > 1e-7)) return finish("no supplied radial value policy separates captured primal point");
      if (!(remaining() > 0)) return finish("radial value allowance exhausted before delivery");
      bool objective_row = false;
      if (!append(target, data, raw.ul_num_primal_vars, best, round, objective_row))
        return finish("radial value row vacuous after coefficient compensation");
      ++stats.added;
      stats.objective_rows += int(objective_row);
      if (objective_row && std::isfinite(stats.required_z) &&
          stats.required_z > stats.lower + 1e-6 * std::max(1.0, std::abs(stats.lower)))
        ++stats.above_floor_rows;
    }
    return finish("bounded radial value root rounds completed");
  } catch (const std::exception& error) { return finish(error.what()); }
}
}  // namespace highs::bilevel::core::radial_value_cglp
