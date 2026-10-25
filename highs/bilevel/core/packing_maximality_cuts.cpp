#include <bilevel/core/packing_maximality_cuts.h>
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
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace highs::bilevel::core::packing_maximality_cuts {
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
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::fegetround() == FE_TONEAREST && std::numeric_limits<double>::is_iec559 &&
         std::numeric_limits<long double>::is_iec559;
#endif
}
bool validate(const Data& d, const Settings& o, std::string& why) {
  if (d.item_count <= 0 || d.item_count > std::min(128, o.max_items) ||
      d.p.size() != std::size_t(d.item_count) || d.follower_rows.empty() ||
      d.leader_rows.empty() || d.follower_rows.size() != d.b.size() ||
      d.leader_rows.size() != d.d.size() ||
      d.follower_rows.size() > std::size_t(std::max(0, std::min(32, o.max_resources))) ||
      d.leader_rows.size() > std::size_t(std::max(0, std::min(64, o.max_leader_budgets)))) {
    why = "packing maximality size or dimension allowance refused"; return false;
  }
  for (const auto* values : {&d.p, &d.b})
    for (double v : *values) if (!std::isfinite(v) || v <= 0) {
      why = "packing maximality requires finite positive profits and capacities"; return false;
    }
  for (double v : d.d) if (!std::isfinite(v) || v < 0) {
    why = "packing maximality requires finite nonnegative leader capacities"; return false;
  }
  for (const auto* rows : {&d.leader_rows, &d.follower_rows})
    for (const auto& row : *rows) {
      int previous = -1;
      for (const auto& e : row) {
        if (e.column <= previous || e.column < 0 || e.column >= d.item_count ||
            !std::isfinite(e.value) || e.value <= 0) {
          why = "packing maximality requires sorted finite positive row entries"; return false;
        }
        previous = e.column;
      }
    }
  if (!d.leader_column.empty()) {
    auto columns = d.leader_column;
    std::sort(columns.begin(), columns.end());
    if (columns.size() != std::size_t(d.item_count) || columns.front() < 0 ||
        std::adjacent_find(columns.begin(), columns.end()) != columns.end()) {
      why = "packing maximality original leader map refused"; return false;
    }
  }
  return true;
}
struct Halfspace { Row entries; double rhs = 0; };
struct System { std::vector<Halfspace> common, terms; };
// Every coordinate is nonnegative, so downward coefficients/upward RHS
// enlarge the source halfspace. The power-of-two scale is guidance only;
// the certificate uses these represented, relaxed rows, never raw LP duals.
Halfspace normalized(Row row, double rhs) {
  double size = std::max(1.0, std::abs(rhs)), scale = 1;
  if (!std::isfinite(rhs)) throw std::runtime_error("nonfinite maximality RHS");
  for (const auto& e : row) {
    if (!std::isfinite(e.value)) throw std::runtime_error("nonfinite maximality coefficient");
    size = std::max(size, std::abs(e.value));
  }
  while (scale < size) {
    scale *= 2;
    if (!std::isfinite(scale)) throw std::runtime_error("no finite maximality row scale");
  }
  for (auto& e : row) if (e.value != 0) e.value = down(lo((long double)e.value / scale));
  const double bound = rhs == 0 ? 0 : up(hi((long double)rhs / scale));
  if (!std::isfinite(bound)) throw std::runtime_error("nonfinite normalized maximality RHS");
  for (const auto& e : row) if (!std::isfinite(e.value))
    throw std::runtime_error("nonfinite normalized maximality coefficient");
  return {std::move(row), bound};
}
System make_system(const Data& d) {
  System s; const int n = d.item_count, dimension = 2*n;
  for (int j = 0; j < int(d.leader_rows.size()); ++j) {
    Row row; long double sum_lo = 0;
    for (const auto& e : d.leader_rows[j]) {
      sum_lo = lo(sum_lo + e.value); row.push_back({e.column, -e.value});
    }
    s.common.push_back(normalized(std::move(row), up(hi((long double)d.d[j] - sum_lo))));
  }
  for (int r = 0; r < int(d.follower_rows.size()); ++r) {
    Row row, tight;
    for (const auto& e : d.follower_rows[r]) {
      row.push_back({n + e.column, e.value});
      tight.push_back({n + e.column, -e.value});
    }
    s.common.push_back(normalized(std::move(row), d.b[r]));
    s.terms.push_back(normalized(std::move(tight), -d.b[r]));
  }
  for (int i = 0; i < n; ++i)
    s.common.push_back({{{i, -1}, {n+i, 1}}, 0});
  for (int i = 0; i < dimension; ++i) {
    s.common.push_back({{{i, -1}}, 0});
    s.common.push_back({{{i, 1}}, 1});
  }
  Row gates;
  for (int i = 0; i < n; ++i) gates.push_back({i, d.p[i]});
  for (int i = 0; i < n; ++i) gates.push_back({n+i, -d.p[i]});
  s.terms.insert(s.terms.begin(), normalized(std::move(gates), 0));
  return s;
}
void add_row(HighsLp& lp, const Row& row, double lower, double upper) {
  lp.row_lower_.push_back(lower); lp.row_upper_.push_back(upper);
  for (const auto& e : row) if (e.value != 0) {
    lp.a_matrix_.index_.push_back(e.column); lp.a_matrix_.value_.push_back(e.value);
  }
  lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size()); ++lp.num_row_;
}
double certify(const System& system, int term, const std::vector<double>& gamma,
               const std::vector<double>& candidate, int base) {
  std::vector<long double> residual(gamma.begin(), gamma.end());
  long double bound = 0;
  const int count = int(system.common.size());
  for (int r = 0; r <= count; ++r) {
    const auto& row = r == count ? system.terms[term] : system.common[r];
    const double raw = candidate[base+r];
    if (!std::isfinite(raw)) throw std::runtime_error("nonfinite maximality multiplier");
    const double mu = std::max(0.0, raw);
    if (mu == 0) continue;
    bound = lo(bound - hi((long double)row.rhs * mu));
    for (const auto& e : row.entries)
      residual[e.column] = lo(residual[e.column] + lo((long double)e.value * mu));
  }
  for (long double v : residual) {
    if (!std::isfinite(v)) throw std::runtime_error("nonfinite maximality residual");
    bound = lo(bound + std::min(0.0L, v));
  }
  const double result = down(bound);
  if (!std::isfinite(result)) throw std::runtime_error("nonfinite maximality certificate");
  return result;
}
struct RootObserver : HighsMipHeuristicHook {
  std::vector<double> point;
  void runHeuristics(HighsMipHeuristicCallPoint call, const HighsCallbackOutput& out,
                     HighsCallbackInput&) override {
    if (call == HighsMipHeuristicCallPoint::kFirstRootLp && point.empty()) point = out.mip_solution;
  }
};
bool probe_point(Highs& target, const Data& data, int follower_offset, bool annotated,
                 double cap, int iterations, std::vector<double>& availability,
                 std::vector<double>& follower, long long& used) {
  if (!(cap > 0) || iterations <= 0) return false;
  const auto start = Clock::now(); RootObserver observer; Highs probe;
  check(probe.passOptions(target.getOptions()), "maximality probe options");
  check(probe.setOptionValue("output_flag", false), "maximality probe quiet flag");
  check(probe.setOptionValue("parallel", "off"), "maximality probe serial mode");
  check(probe.setOptionValue("threads", auxiliarySolveThreads()), "maximality probe threads");
  check(probe.setOptionValue("simplex_iteration_limit", iterations), "maximality probe iteration limit");
  HighsLp model = target.getLp();
  if (annotated) {
    check(probe.setOptionValue("solver", "choose"), "maximality annotated probe solver");
    check(probe.setOptionValue("mip_max_nodes", HighsInt(1)), "maximality probe node cap");
    check(probe.setOptionValue("mip_bilevel_root_heuristics", false), "maximality probe bilevel heuristics");
    check(probe.setOptionValue("mip_heuristic_effort", 0.0), "maximality probe heuristic effort");
    for (const char* option : {"mip_heuristic_run_feasibility_jump", "mip_heuristic_run_rins",
                              "mip_heuristic_run_rens", "mip_heuristic_run_root_reduced_cost",
                              "mip_heuristic_run_zi_round", "mip_heuristic_run_shifting"})
      check(probe.setOptionValue(option, false), "maximality probe native heuristic switch");
    check(probe.setMipHeuristicHook(&observer), "maximality root observer");
  } else {
    model.integrality_.clear(); model.bilevel_.clear();
    check(probe.setOptionValue("solver", "simplex"), "maximality LP clone solver");
  }
  check(probe.passModel(std::move(model)), "maximality probe model");
  if (!(cap - elapsed(start) > 0)) return false;
  check(probe.setOptionValue("time_limit", cap - elapsed(start)), "maximality probe remaining deadline");
  const auto status = probe.run();
  used += std::max<HighsInt>(0, probe.getInfo().simplex_iteration_count);
  if (annotated) check(probe.setMipHeuristicHook(nullptr), "clear maximality observer");
  if (status == HighsStatus::kError || (!annotated && !probe.getSolution().value_valid)) return false;
  const auto& point = annotated ? observer.point : probe.getSolution().col_value;
  if (point.size() != std::size_t(target.getNumCol())) return false;
  availability.resize(data.item_count); follower.resize(data.item_count);
  for (int i = 0; i < data.item_count; ++i) {
    const int xcol = data.leader_column.empty() ? i : data.leader_column[i];
    const double x = point[xcol], y = point[follower_offset+i];
    if (!std::isfinite(x) || !std::isfinite(y) || x < -1e-5 || x > 1+1e-5 || y < -1e-5 || y > 1+1e-5)
      return false;
    availability[i] = 1-std::clamp(x, 0.0, 1.0);
    follower[i] = std::clamp(y, 0.0, 1.0);
  }
  return true;
}
bool append(Highs& target, const Data& data, int follower_offset,
             const CutResult& cut, int round) {
  double threshold = 1e-9;
  check(target.getOptionValue("small_matrix_value", threshold), "maximality matrix threshold");
  threshold = std::max(1e-9, threshold);
  const int n = data.item_count;
  long double rhs = cut.delta;
  for (int i = 0; i < n; ++i) rhs = lo(rhs - cut.gamma[i]);
  std::vector<std::pair<int, double>> entries;
  auto add = [&](int column, double value) {
    if (!std::isfinite(value) || std::abs(value) >= kHighsInf)
      throw std::runtime_error("nonfinite maximality delivery coefficient");
    if (std::abs(value) <= threshold) rhs = lo(rhs-std::max(0.0, value));
    else entries.push_back({column, value});
  };
  for (int i = 0; i < n; ++i) {
    add(data.leader_column.empty() ? i : data.leader_column[i], -cut.gamma[i]);
    add(follower_offset+i, cut.gamma[n+i]);
  }
  const double lower = down(rhs);
  if (entries.empty() || !std::isfinite(lower) || std::abs(lower) >= kHighsInf) return false;
  std::sort(entries.begin(), entries.end());
  std::vector<int> index; std::vector<double> value;
  for (const auto& e : entries) { index.push_back(e.first); value.push_back(e.second); }
  util::hgs_add_constr(target, int(index.size()), index, value, util::hgs_greater_equal(),
                     lower, "packing_maximality_"+std::to_string(round));
  util::hgs_update(target); return true;
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_PACKING_MAXIMALITY_CUTS", false); }
double root_time_limit() {
  const char* text = std::getenv("HBS_PACKING_MAXIMALITY_SECONDS");
  if (!text || !*text) return 10.;
  char* end = nullptr; const double value = std::strtod(text, &end);
  return end && *end == '\0' && std::isfinite(value) && value >= 0 ? std::min(10., value) : 10.;
}
int root_round_limit() {
  const char* text = std::getenv("HBS_PACKING_MAXIMALITY_ROUNDS");
  if (!text || !*text) return 3;
  char* end = nullptr; const long value = std::strtol(text, &end, 10);
  return end && *end == '\0' && value >= 0 && value <= 3 ? int(value) : 3;
}

CutResult separate(const Data& data, const std::vector<double>& availability,
                   const std::vector<double>& follower, double wall_cap,
                   const Settings& settings) {
  CutResult result; const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    result.reason = reason; result.seconds = elapsed(start); return result;
  };
  if (!ieee()) return finish("packing maximality requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0 || settings.max_simplex_iterations <= 0)
    return finish("no packing maximality CGLP allowance");
  if (!validate(data, settings, result.reason)) return finish(result.reason);
  const int n = data.item_count, dimension = 2*n;
  if (availability.size() != std::size_t(n) || follower.size() != std::size_t(n))
    return finish("packing maximality point dimensions differ");
  std::vector<double> point = availability; point.insert(point.end(), follower.begin(), follower.end());
  for (double v : point) if (!std::isfinite(v) || v < 0 || v > 1)
    return finish("packing maximality guidance outside finite unit box");
  const double allowance = std::min({10.0, settings.time_limit, wall_cap});
  try {
    const System system = make_system(data);
    const int count = int(system.common.size()), terms = int(system.terms.size());
    result.expected_terms = terms;
    const int block = count+1, delta = 2*dimension, columns = delta+1+terms*block;
    if (columns > 20000) return finish("packing maximality CGLP column allowance refused");
    HighsLp model; model.num_col_ = columns;
    model.col_cost_.assign(columns, 0); model.col_lower_.assign(columns, 0);
    model.col_upper_.assign(columns, kHighsInf); model.col_lower_[delta] = -kHighsInf;
    model.col_cost_[delta] = -1;
    for (int i = 0; i < dimension; ++i) {
      model.col_cost_[i] = point[i]; model.col_cost_[dimension+i] = -point[i];
    }
    model.a_matrix_.format_ = MatrixFormat::kRowwise; model.a_matrix_.start_.assign(1, 0);
    for (int s = 0; s < terms; ++s) {
      const int base = delta+1+s*block;
      std::vector<Row> equations(dimension);
      for (int i = 0; i < dimension; ++i) equations[i] = {{i, 1}, {dimension+i, -1}};
      Row bound{{delta, 1}};
      for (int r = 0; r <= count; ++r) {
        const auto& row = r == count ? system.terms[s] : system.common[r];
        for (const auto& e : row.entries) equations[e.column].push_back({base+r, e.value});
        if (row.rhs != 0) bound.push_back({base+r, row.rhs});
      }
      for (const auto& row : equations) add_row(model, row, 0, 0);
      add_row(model, bound, -kHighsInf, 0);
    }
    Row norm; for (int i = 0; i < 2*dimension; ++i) norm.push_back({i, 1});
    add_row(model, norm, -kHighsInf, 1);
    if (!(allowance-elapsed(start) > 0)) return finish("packing maximality allowance exhausted before CGLP");
    Highs solver; util::hgs_init(solver);
    check(solver.setOptionValue("output_flag", false), "maximality CGLP quiet flag");
    check(solver.setOptionValue("solver", "simplex"), "maximality CGLP simplex");
    check(solver.setOptionValue("parallel", "off"), "maximality CGLP serial mode");
    check(solver.setOptionValue("threads", auxiliarySolveThreads()), "maximality CGLP threads");
    check(solver.passModel(std::move(model)), "maximality CGLP model");
    check(solver.setOptionValue("time_limit", std::max(0., allowance-elapsed(start))), "maximality CGLP deadline");
    check(solver.setOptionValue("simplex_iteration_limit", settings.max_simplex_iterations), "maximality CGLP iterations");
    ++result.lp_solves; check(solver.run(), "maximality CGLP solve");
    result.simplex_iterations = std::max<HighsInt>(0, solver.getInfo().simplex_iteration_count);
    const auto& candidate = solver.getSolution().col_value;
    if (!solver.getSolution().value_valid || candidate.size() != std::size_t(columns))
      return finish("no finite packing maximality multiplier candidate");
    std::vector<double> gamma(dimension);
    for (int i = 0; i < dimension; ++i) {
      gamma[i] = candidate[i]-candidate[dimension+i];
      if (!std::isfinite(gamma[i])) return finish("nonfinite packing maximality common coefficient");
    }
    double lower = inf;
    for (int s = 0; s < terms; ++s) {
      if (!(allowance-elapsed(start) > 0)) return finish("incomplete packing maximality term allowance");
      lower = std::min(lower, certify(system, s, gamma, candidate, delta+1+s*block));
      ++result.terms;
    }
    if (result.terms != result.expected_terms) return finish("incomplete packing maximality disjunction");
    long double activity_hi = 0;
    for (int i = 0; i < dimension; ++i) activity_hi = hi(activity_hi+hi((long double)gamma[i]*point[i]));
    result.gamma = std::move(gamma); result.delta = lower;
    result.violation = down(lo((long double)lower-activity_hi));
    if (!std::isfinite(result.violation)) return finish("nonfinite repaired maximality violation");
    result.valid = true; return finish("all packing maximality terms certified");
  } catch (const std::exception& e) { return finish(e.what()); }
}

Stats add_root_cuts(Highs& target, const util::InstanceData& raw, double wall_cap,
                    const Settings& settings) {
  Stats stats; stats.enabled = enabled(); if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto finish = [&](const std::string& reason) {
    stats.reason = reason; stats.seconds = elapsed(start);
    std::ostringstream detail; detail << std::setprecision(17) << " violation=" << stats.last_violation;
    std::cout << "[packing-maximality-cuts] matched=" << stats.matched << " added=" << stats.added
              << " rounds=" << stats.rounds << " probes=" << stats.probes << " captures=" << stats.captures
              << " cglp_solves=" << stats.cglp_solves << " terms=" << stats.certified_terms
              << "/" << stats.expected_terms << " iterations=" << stats.simplex_iterations
              << detail.str() << " source=" << stats.source << " seconds=" << stats.seconds
              << " reason=" << reason << '\n'; return stats;
  };
  if (!ieee()) return finish("packing maximality requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      !std::isfinite(settings.probe_time_limit) || settings.probe_time_limit <= 0 ||
      settings.max_rounds <= 0 || settings.max_rounds > 3 || settings.max_simplex_iterations <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0)
    return finish("no valid packing maximality root allowance");
  if (raw.ul_num_primal_vars <= 0 || target.getNumCol() < raw.num_primal_vars)
    return finish("packing maximality target original primal prefix missing");
  const auto& types = target.getLp().integrality_;
  if (!types.empty()) {
    if (types.size() < std::size_t(raw.ul_num_primal_vars)) return finish("incomplete maximality target type prefix");
    for (int i = 0; i < raw.ul_num_primal_vars; ++i) if (types[i] != HighsVarType::kContinuous)
      return finish("packing maximality root currently requires continuous target leaders");
  }
  if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
    return finish("packing maximality supports native HiGHS auxiliary backend only");
  const double allowance = std::min({10.0, settings.time_limit, wall_cap});
  auto remaining = [&]() { return allowance-elapsed(start); };
  auto iterations = [&]() { return std::max<long long>(0, settings.max_simplex_iterations-stats.simplex_iterations); };
  try {
    Data data; vector_price_bound::Settings detection;
    detection.max_items = settings.max_items; detection.max_resources = settings.max_resources;
    detection.max_leader_budgets = settings.max_leader_budgets; std::string why;
    if (!vector_price_bound::detect(raw, data, why, detection) || !validate(data, settings, why)) return finish(why);
    const auto& lp = target.getLp();
    for (int i = 0; i < raw.num_primal_vars; ++i)
      if (lp.col_names_.size() <= std::size_t(i) || lp.col_names_[i] != raw.primal_vars.name(i))
        return finish("packing maximality original primal name/index guard failed");
    for (int i = 0; i < data.item_count; ++i) {
      const int x = data.leader_column.empty() ? i : data.leader_column[i];
      const int y = raw.ul_num_primal_vars+i;
      // Delivery's unit-box omission compensation is valid for y because
      // the exact raw unit gate implies y<=1, even when its stored UB is inf.
      if (x < 0 || x >= raw.ul_num_primal_vars || y >= target.getNumCol() ||
          !std::isfinite(lp.col_lower_[x]) || !std::isfinite(lp.col_upper_[x]) ||
          lp.col_lower_[x] < 0 || lp.col_upper_[x] > 1 ||
          !std::isfinite(lp.col_lower_[y]) || lp.col_lower_[y] < 0)
        return finish("packing maximality original unit/nonnegative boxes missing");
    }
    stats.matched = true;
    for (int round = 0; round < settings.max_rounds; ++round) {
      if (!(remaining() > 0) || iterations() <= 0) return finish("packing maximality shared root allowance exhausted");
      std::vector<double> a, y, actual_a, actual_y;
      ++stats.probes;
      bool found = probe_point(target, data, raw.ul_num_primal_vars, false,
          std::min(.25, remaining()), int(iterations()), a, y, stats.simplex_iterations);
      stats.source = found ? "lp-clone-joint-primal" : "none";
      if (settings.annotated_probe && auxiliarySolveThreads() == 1 && remaining() > 0 && iterations() > 0) {
        ++stats.probes;
        if (probe_point(target, data, raw.ul_num_primal_vars, true,
            std::min({.25, settings.probe_time_limit, remaining()}), int(iterations()),
            actual_a, actual_y, stats.simplex_iterations)) {
          a = std::move(actual_a); y = std::move(actual_y); found = true;
          ++stats.captures; stats.source = "annotated-root-joint-primal";
        }
      }
      if (!found) return finish("no finite packing maximality joint point captured");
      Settings work = settings; work.max_simplex_iterations = int(iterations());
      const auto cut = separate(data, a, y, remaining(), work);
      stats.cglp_solves += cut.lp_solves; stats.simplex_iterations += cut.simplex_iterations;
      stats.certified_terms += cut.terms; stats.expected_terms += cut.expected_terms;
      ++stats.rounds; stats.last_violation = cut.violation;
      if (!cut.valid) return finish("no complete certified packing maximality candidate: "+cut.reason);
      if (!(cut.violation > 1e-7)) return finish("no packing maximality separation at captured joint point");
      if (!(remaining() > 0)) return finish("packing maximality allowance exhausted before delivery");
      if (!append(target, data, raw.ul_num_primal_vars, cut, round))
        return finish("packing maximality row vacuous after coefficient compensation");
      ++stats.added;
    }
    return finish("bounded packing maximality root rounds completed");
  } catch (const std::exception& e) { return finish(e.what()); }
}
}  // namespace highs::bilevel::core::packing_maximality_cuts
