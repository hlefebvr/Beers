#include <bilevel/core/conic_exchange_cuts.h>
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
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>

namespace highs::bilevel::core::conic_exchange_cuts {
namespace {
using Clock = std::chrono::steady_clock;
using Data = vector_price_bound::Data;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double ld_inf = std::numeric_limits<long double>::infinity();
long double lo(long double v) { return std::nextafter(v, -ld_inf); }
long double hi(long double v) { return std::nextafter(v, ld_inf); }
double down(long double v) { return std::nextafter(static_cast<double>(v), -inf); }
double up(long double v) { return std::nextafter(static_cast<double>(v), inf); }
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now()-start).count();
}
void check(HighsStatus status, const char* action) {
  if (status == HighsStatus::kError)
    throw std::runtime_error(std::string("HiGHS rejected ")+action);
}
bool ieee() {
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::fegetround() == FE_TONEAREST && std::numeric_limits<double>::is_iec559 &&
         std::numeric_limits<long double>::is_iec559;
#endif
}
bool validate(const Data& d, int max_items, int max_resources, std::string& why) {
  if (d.item_count <= 0 || d.item_count > std::min(128, max_items) ||
      d.p.size() != std::size_t(d.item_count) || d.follower_rows.empty() ||
      d.follower_rows.size() > std::size_t(std::max(0, std::min(32, max_resources)))) {
    why = "conic exchange follower dimensions or size allowance refused"; return false;
  }
  for (double p : d.p) if (!std::isfinite(p) || p <= 0) {
    why = "conic exchange requires finite positive follower profits"; return false;
  }
  for (const auto& row : d.follower_rows) {
    int previous = -1;
    for (const auto& e : row) {
      if (e.column <= previous || e.column < 0 || e.column >= d.item_count ||
          !std::isfinite(e.value) || e.value < 0) {
        why = "conic exchange requires sorted finite nonnegative follower resources"; return false;
      }
      previous = e.column;
    }
  }
  return true;
}
std::vector<std::vector<double>> resources(const Data& data) {
  std::vector<std::vector<double>> F(data.follower_rows.size(),
                                     std::vector<double>(data.item_count, 0));
  for (int s = 0; s < int(F.size()); ++s)
    for (const auto& e : data.follower_rows[s]) F[s][e.column] = e.value;
  return F;
}
// Every exact zero product is skipped: nextafter(0,-inf) would invent an
// error for an exact structural zero. Nonnegative lower bounds may be zero.
long double activity_lower(const std::vector<double>& row,
                           const Certificate& cert) {
  long double result = 0;
  for (int k = 0; k < int(cert.donors.size()); ++k) {
    const double f = row[cert.donors[k]], a = cert.weights[k];
    if (f == 0 || a == 0) continue;
    const long double product = std::max(0.0L, lo((long double)f*a));
    if (product != 0) result = std::max(0.0L, lo(result+product));
  }
  return result;
}
double violation(const Certificate& cert, const std::vector<double>& a,
                 const std::vector<double>& y) {
  long double value = lo((long double)a[cert.receiver]-y[cert.receiver]);
  for (int j : cert.donors) value = lo(value+y[j]);
  return down(lo(value-cert.donors.size()));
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
  check(probe.passOptions(target.getOptions()), "conic exchange probe options");
  check(probe.setOptionValue("output_flag", false), "conic exchange probe quiet flag");
  check(probe.setOptionValue("parallel", "off"), "conic exchange probe serial mode");
  check(probe.setOptionValue("threads", auxiliarySolveThreads()), "conic exchange probe threads");
  check(probe.setOptionValue("simplex_iteration_limit", iterations), "conic exchange probe iteration limit");
  HighsLp model = target.getLp();
  if (annotated) {
    check(probe.setOptionValue("solver", "choose"), "conic exchange annotated probe solver");
    check(probe.setOptionValue("mip_max_nodes", HighsInt(1)), "conic exchange probe node cap");
    check(probe.setOptionValue("mip_bilevel_root_heuristics", false), "conic exchange probe bilevel heuristics");
    check(probe.setOptionValue("mip_heuristic_effort", 0.0), "conic exchange probe heuristic effort");
    for (const char* option : {"mip_heuristic_run_feasibility_jump", "mip_heuristic_run_rins",
                              "mip_heuristic_run_rens", "mip_heuristic_run_root_reduced_cost",
                              "mip_heuristic_run_zi_round", "mip_heuristic_run_shifting"})
      check(probe.setOptionValue(option, false), "conic exchange probe native heuristic switch");
    check(probe.setMipHeuristicHook(&observer), "conic exchange root observer");
  } else {
    model.integrality_.clear(); model.bilevel_.clear();
    check(probe.setOptionValue("solver", "simplex"), "conic exchange LP clone solver");
  }
  check(probe.passModel(std::move(model)), "conic exchange probe model");
  if (!(cap - elapsed(start) > 0)) return false;
  check(probe.setOptionValue("time_limit", cap - elapsed(start)), "conic exchange probe remaining deadline");
  const auto status = probe.run();
  used += std::max<HighsInt>(0, probe.getInfo().simplex_iteration_count);
  if (annotated) check(probe.setMipHeuristicHook(nullptr), "clear conic exchange observer");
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
            const Certificate& cert, int serial) {
  double threshold = 0;
  check(target.getOptionValue("small_matrix_value", threshold), "conic exchange matrix threshold");
  if (!std::isfinite(threshold) || threshold >= 1) return false;
  const int x = data.leader_column.empty() ? cert.receiver : data.leader_column[cert.receiver];
  std::vector<std::pair<int, double>> row{{x, 1}, {follower_offset+cert.receiver, 1}};
  for (int donor : cert.donors) row.push_back({follower_offset+donor, -1});
  std::sort(row.begin(), row.end());
  std::vector<int> index; std::vector<double> value;
  for (const auto& e : row) { index.push_back(e.first); value.push_back(e.second); }
  util::hgs_add_constr(target, int(index.size()), index, value, util::hgs_greater_equal(),
                     1-int(cert.donors.size()), "conic_exchange_"+std::to_string(serial));
  util::hgs_update(target); return true;
}
bool append_rank(Highs& target, const Data& data, int follower_offset,
                 const RankCut& cut, int serial) {
  double threshold = 0;
  check(target.getOptionValue("small_matrix_value", threshold), "conic rank matrix threshold");
  if (!std::isfinite(threshold) || threshold >= 1) return false;
  std::map<int, int> row;
  for (int receiver : cut.receivers) {
    ++row[data.leader_column.empty() ? receiver : data.leader_column[receiver]];
    ++row[follower_offset+receiver];
  }
  for (int donor : cut.donors) --row[follower_offset+donor];
  std::vector<int> index; std::vector<double> value;
  for (const auto& e : row) if (e.second != 0) {
    index.push_back(e.first); value.push_back(e.second);
  }
  if (index.empty()) return false;
  util::hgs_add_constr(target, int(index.size()), index, value, util::hgs_greater_equal(),
                     2-int(cut.donors.size()), "conic_exchange_rank_three_"+std::to_string(serial));
  util::hgs_update(target); return true;
}
bool intersects(const std::vector<int>& a, const std::vector<int>& b) {
  int i = 0, j = 0;
  while (i < int(a.size()) && j < int(b.size())) {
    if (a[i] == b[j]) return true;
    if (a[i] < b[j]) ++i; else ++j;
  }
  return false;
}
std::vector<int> edge(const Certificate& cert) {
  std::vector<int> result{2*cert.receiver};
  for (int donor : cert.donors) result.push_back(2*donor+1);
  std::sort(result.begin(), result.end()); return result;
}
// Cancellation makes different typed unions represent the same original
// primal row. Deduplicate by its integer coefficients and integer RHS.
std::vector<int> rank_signature(const RankCut& cut, int n) {
  std::vector<int> signature(2*n+1, 0);
  for (int i : cut.receivers) { ++signature[i]; ++signature[n+i]; }
  for (int j : cut.donors) --signature[n+j];
  signature.back() = 2-int(cut.donors.size()); return signature;
}
int env_integer(const char* name, int fallback, int maximum) {
  const char* text = std::getenv(name);
  if (!text || !*text) return fallback;
  char* end = nullptr; const long value = std::strtol(text, &end, 10);
  return end && *end == '\0' && value >= 0 && value <= maximum ? int(value) : fallback;
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_CONIC_EXCHANGE_CUTS", false); }
bool rank_three_enabled() { return util::hbs_env_on("HBS_CONIC_EXCHANGE_RANK_THREE_CUTS", false); }
double root_time_limit() {
  const char* text = std::getenv("HBS_CONIC_EXCHANGE_SECONDS");
  if (!text || !*text) return 5.;
  char* end = nullptr; const double value = std::strtod(text, &end);
  return end && *end == '\0' && std::isfinite(value) && value >= 0 ? std::min(5., value) : 5.;
}
int root_round_limit() { return env_integer("HBS_CONIC_EXCHANGE_ROUNDS", 3, 3); }
int root_cut_limit() { return env_integer("HBS_CONIC_EXCHANGE_MAXCUTS", 20, 20); }

Certificate certify(const Data& data, int receiver, const std::vector<int>& donors,
                    const std::vector<double>& candidate_weights) {
  Certificate cert; cert.receiver = receiver;
  auto refuse = [&](const std::string& why) { cert.reason = why; return cert; };
  if (!ieee()) return refuse("conic exchange requires round-to-nearest IEEE arithmetic");
  if (!validate(data, 128, 32, cert.reason)) return cert;
  if (receiver < 0 || receiver >= data.item_count || donors.empty() ||
      donors.size() != candidate_weights.size()) return refuse("invalid conic exchange direction dimensions");
  std::vector<std::pair<int, double>> support;
  std::set<int> seen;
  for (int k = 0; k < int(donors.size()); ++k) {
    const int j = donors[k]; const double alpha = candidate_weights[k];
    if (j < 0 || j >= data.item_count || j == receiver || !seen.insert(j).second ||
        !std::isfinite(alpha) || alpha < 0) return refuse("invalid conic exchange donor or weight");
    if (alpha > 1e-10) support.push_back({j, alpha});
  }
  std::sort(support.begin(), support.end());
  for (const auto& e : support) { cert.donors.push_back(e.first); cert.weights.push_back(e.second); }
  if (support.empty()) return refuse("empty conic exchange support after filtering");
  const auto F = resources(data);
  long double scale = 1;
  for (const auto& row : F) {
    const long double cover = activity_lower(row, cert);
    if (!std::isfinite(cover)) return refuse("nonfinite conic exchange donor activity");
    if (row[receiver] > 0) {
      if (!(cover > 0)) return refuse("uncovered positive conic exchange receiver resource");
      scale = std::max(scale, hi((long double)row[receiver]/cover));
    }
  }
  // Leave room for outward resource residuals on tight selector faces. This
  // is only a repair proposal; the explicit recheck below is the proof.
  scale = hi(scale*(1+64*(long double)std::numeric_limits<double>::epsilon()));
  if (!std::isfinite(scale)) return refuse("nonfinite conic exchange repair scale");
  for (double& alpha : cert.weights) {
    alpha = up(hi((long double)alpha*scale));
    if (!std::isfinite(alpha) || alpha <= 0) return refuse("nonfinite conic exchange repaired weight");
  }
  for (const auto& row : F) {
    const long double cover = activity_lower(row, cert);
    if (!std::isfinite(cover)) return refuse("nonfinite conic exchange repaired activity");
    // An all-zero resource has exactly zero residual, with no rounding.
    const double residual = row[receiver] == 0 && cover == 0 ? 0 :
                            up(hi((long double)row[receiver]-cover));
    cert.resource_residual_upper.push_back(residual);
    if (!std::isfinite(residual) || residual > 0)
      return refuse("conic exchange resource residual not certified nonpositive");
  }
  long double cost_upper = 0;
  for (int k = 0; k < int(cert.donors.size()); ++k)
    cost_upper = hi(cost_upper+hi((long double)data.p[cert.donors[k]]*cert.weights[k]));
  cert.profit_gain_lower = down(lo((long double)data.p[receiver]-cost_upper));
  if (!std::isfinite(cert.profit_gain_lower) || !(cert.profit_gain_lower > 0))
    return refuse("conic exchange strict profit gain not certified");
  cert.valid = true; cert.reason = "all follower resources and strict profit gain certified";
  return cert;
}

Result separate(const Data& data, const std::vector<double>& availability,
                const std::vector<double>& follower, double wall_cap, const Settings& settings) {
  Result result; const auto start = Clock::now();
  auto finish = [&](const std::string& why) {
    result.reason = why; result.seconds = elapsed(start); return result;
  };
  if (!ieee()) return finish("conic exchange requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0 || settings.max_selectors <= 0 ||
      settings.max_cuts <= 0 || settings.max_simplex_iterations <= 0)
    return finish("no conic exchange selector allowance");
  if (!validate(data, settings.max_items, settings.max_resources, result.reason)) return finish(result.reason);
  const int n = data.item_count;
  if (availability.size() != std::size_t(n) || follower.size() != std::size_t(n))
    return finish("conic exchange point dimensions differ");
  for (int j = 0; j < n; ++j)
    if (!std::isfinite(availability[j]) || !std::isfinite(follower[j]) ||
        availability[j] < 0 || availability[j] > 1 || follower[j] < 0 || follower[j] > 1)
      return finish("conic exchange guidance outside finite unit box");
  const double allowance = std::min({5.0, settings.time_limit, wall_cap});
  auto remaining = [&]() { return allowance-elapsed(start); };
  try {
    const auto F = resources(data);
    // Full donors and full receiver slack are the cheap first screen.
    // A wider pool is tried only if it yields an actually violated unit cut.
    for (int mode = 0; mode < 2; ++mode) {
      if (mode == 1 && !result.cuts.empty()) break;
      std::vector<int> donors, receivers;
      for (int j = 0; j < n; ++j) {
        if (mode == 0 ? follower[j] >= 1-1e-6 : follower[j] > .5) donors.push_back(j);
        const double slack = availability[j]-follower[j];
        if (mode == 0 ? slack >= 1-1e-6 : slack > 1e-6) receivers.push_back(j);
      }
      for (int receiver : receivers) {
        if (!(remaining() > 0) || result.selector_solves >= std::min(100, settings.max_selectors) ||
            result.simplex_iterations >= settings.max_simplex_iterations)
          return finish("conic exchange shared selector allowance exhausted");
        if (int(result.cuts.size()) >= std::min(20, settings.max_cuts))
          return finish("conic exchange cut allowance reached");
        std::vector<int> pool;
        for (int j : donors) if (j != receiver) pool.push_back(j);
        if (pool.empty()) continue;
        HighsLp model; model.num_col_ = int(pool.size());
        model.col_lower_.assign(pool.size(), 0); model.col_upper_.assign(pool.size(), kHighsInf);
        for (int j : pool) model.col_cost_.push_back(data.p[j]);
        model.a_matrix_.format_ = MatrixFormat::kRowwise; model.a_matrix_.start_.assign(1, 0);
        for (const auto& row : F) {
          model.row_lower_.push_back(row[receiver]); model.row_upper_.push_back(kHighsInf);
          for (int k = 0; k < int(pool.size()); ++k) if (row[pool[k]] != 0) {
            model.a_matrix_.index_.push_back(k); model.a_matrix_.value_.push_back(row[pool[k]]);
          }
          model.a_matrix_.start_.push_back(model.a_matrix_.index_.size()); ++model.num_row_;
        }
        Highs selector; util::hgs_init(selector);
        check(selector.setOptionValue("output_flag", false), "conic exchange selector quiet flag");
        check(selector.setOptionValue("solver", "simplex"), "conic exchange selector simplex");
        check(selector.setOptionValue("parallel", "off"), "conic exchange selector serial mode");
        check(selector.setOptionValue("threads", auxiliarySolveThreads()), "conic exchange selector threads");
        check(selector.setOptionValue("primal_feasibility_tolerance", 1e-9), "conic exchange selector tolerance");
        check(selector.setOptionValue("dual_feasibility_tolerance", 1e-9), "conic exchange selector dual tolerance");
        check(selector.setOptionValue("small_matrix_value", 1e-12), "conic exchange selector matrix threshold");
        check(selector.passModel(std::move(model)), "conic exchange selector model");
        if (!(remaining() > 0)) return finish("conic exchange allowance exhausted before selector");
        check(selector.setOptionValue("time_limit", remaining()), "conic exchange selector deadline");
        check(selector.setOptionValue("simplex_iteration_limit", int(settings.max_simplex_iterations-result.simplex_iterations)),
              "conic exchange selector iteration allowance");
        ++result.selector_solves;
        const auto status = selector.run();
        result.simplex_iterations += std::max<HighsInt>(0, selector.getInfo().simplex_iteration_count);
        if (!(remaining() > 0)) return finish("conic exchange allowance exhausted before certification");
        const auto& solution = selector.getSolution();
        if (status == HighsStatus::kError || !solution.value_valid || solution.col_value.size() != pool.size()) continue;
        auto cert = certify(data, receiver, pool, solution.col_value);
        if (!cert.valid) continue;
        ++result.certified;
        cert.violation = violation(cert, availability, follower);
        if (cert.violation > 1e-7) result.cuts.push_back(std::move(cert));
      }
    }
    return finish(result.cuts.empty() ? "no certified violated conic exchange conflict" : "certified violated conic exchange conflicts");
  } catch (const std::exception& e) { return finish(e.what()); }
}

RankResult separate_rank_three(const Data& data, const std::vector<Certificate>& certificates,
                              const std::vector<double>& availability,
                              const std::vector<double>& follower, double wall_cap,
                              int max_cuts) {
  RankResult result; const auto start = Clock::now();
  auto finish = [&](const std::string& why) {
    result.reason = why; result.seconds = elapsed(start); return result;
  };
  if (!ieee()) return finish("conic rank requires round-to-nearest IEEE arithmetic");
  if (std::isnan(wall_cap) || wall_cap <= 0 || max_cuts <= 0)
    return finish("no conic rank allowance");
  if (!validate(data, 128, 32, result.reason)) return finish(result.reason);
  if (certificates.size() > 20 || availability.size() != std::size_t(data.item_count) ||
      follower.size() != std::size_t(data.item_count))
    return finish("conic rank source pool or point dimensions refused");
  for (int i = 0; i < data.item_count; ++i)
    if (!std::isfinite(availability[i]) || !std::isfinite(follower[i]) ||
        availability[i] < 0 || availability[i] > 1 || follower[i] < 0 || follower[i] > availability[i])
      return finish("conic rank guidance outside feasible unit gates");
  const double allowance = std::min(5.0, wall_cap);
  auto remaining = [&]() { return allowance-elapsed(start); };
  // Recheck numerical source directions once per call; neither valid=true
  // nor cached residual/profit fields are accepted as a public proof.
  std::set<std::vector<int>> unique_edges;
  for (const auto& source : certificates) {
    if (!(remaining() > 0)) return finish("conic rank allowance exhausted during source validation");
    const auto cert = certify(data, source.receiver, source.donors, source.weights);
    if (!cert.valid) return finish("conic rank source direction failed independent certification");
    unique_edges.insert(edge(cert));
  }
  const std::vector<std::vector<int>> edges(unique_edges.begin(), unique_edges.end());
  std::set<std::vector<int>> emitted;
  for (int i = 0; i < int(edges.size()); ++i)
    for (int j = i+1; j < int(edges.size()); ++j)
      for (int k = j+1; k < int(edges.size()); ++k) {
        if (!(remaining() > 0)) return finish("conic rank shared allowance exhausted");
        ++result.candidates;
        if (!intersects(edges[i], edges[j]) || !intersects(edges[i], edges[k]) ||
            !intersects(edges[j], edges[k])) continue;
        bool triple_intersection = false;
        for (int token : edges[i])
          if (std::binary_search(edges[j].begin(), edges[j].end(), token) &&
              std::binary_search(edges[k].begin(), edges[k].end(), token)) {
            triple_intersection = true; break;
          }
        if (triple_intersection) continue;
        // Each zero-blocker set hits all three clauses. Empty triple
        // intersection forbids a one-element hitting set. Pair intersections
        // make two sufficient; hence this union has exact zero rank two.
        std::set<int> union_tokens;
        for (int t : {i,j,k}) union_tokens.insert(edges[t].begin(), edges[t].end());
        RankCut cut;
        for (int token : union_tokens)
          if (token%2 == 0) cut.receivers.push_back(token/2);
          else cut.donors.push_back(token/2);
        const auto signature = rank_signature(cut, data.item_count);
        if (!emitted.insert(signature).second) continue;
        ++result.certified;
        long double activity = 0;
        for (int receiver : cut.receivers)
          activity = lo(activity+lo((long double)availability[receiver]-follower[receiver]));
        for (int donor : cut.donors) activity = lo(activity+follower[donor]);
        cut.violation = down(lo(activity-int(union_tokens.size())+2));
        if (!(cut.violation > 1e-7)) continue;
        result.cuts.push_back(std::move(cut));
        if (int(result.cuts.size()) >= std::min(3, max_cuts))
          return finish("conic rank cut allowance reached");
      }
  return finish(result.cuts.empty() ? "no violated conic rank-three union" : "certified violated conic rank-three unions");
}

Stats add_root_cuts(Highs& target, const util::InstanceData& raw, double wall_cap,
                    const Settings& settings) {
  Stats stats; stats.enabled = enabled(); if (!stats.enabled) return stats;
  const auto start = Clock::now();
  auto finish = [&](const std::string& why) {
    stats.reason = why; stats.seconds = elapsed(start);
    std::cout << "[conic-exchange-cuts] matched=" << stats.matched << " added=" << stats.added
              << " unit_added=" << stats.unit_added << " rank_added=" << stats.rank_added
              << " rank_candidates=" << stats.rank_candidates << " rank_certified=" << stats.rank_certified
              << " rounds=" << stats.rounds << " probes=" << stats.probes << " captures=" << stats.captures
              << " selector_solves=" << stats.selector_solves << " certified=" << stats.certified
              << " iterations=" << stats.simplex_iterations << " violation=" << stats.last_violation
              << " source=" << stats.source << " seconds=" << stats.seconds << " reason=" << why << '\n';
    return stats;
  };
  if (!ieee()) return finish("conic exchange requires round-to-nearest IEEE arithmetic");
  if (!std::isfinite(settings.time_limit) || settings.time_limit <= 0 ||
      !std::isfinite(settings.probe_time_limit) || settings.probe_time_limit <= 0 ||
      settings.max_rounds <= 0 || settings.max_rounds > 3 || settings.max_cuts <= 0 ||
      settings.max_selectors <= 0 || settings.max_simplex_iterations <= 0 ||
      std::isnan(wall_cap) || wall_cap <= 0)
    return finish("no valid conic exchange root allowance");
  if (raw.ul_num_primal_vars <= 0 || target.getNumCol() < raw.num_primal_vars)
    return finish("conic exchange target original primal prefix missing");
  const auto& types = target.getLp().integrality_;
  if (!types.empty()) {
    if (types.size() < std::size_t(raw.num_primal_vars)) return finish("incomplete conic exchange target type prefix");
    for (int j = 0; j < raw.num_primal_vars; ++j) if (types[j] != HighsVarType::kContinuous)
      return finish("conic exchange root currently requires continuous target primal columns");
  }
  if (util::aux_lp_backend(target) != LpBackendKind::kHiGHS)
    return finish("conic exchange supports native HiGHS auxiliary backend only");
  const double allowance = std::min({5.0, settings.time_limit, wall_cap});
  auto remaining = [&]() { return allowance-elapsed(start); };
  auto iterations = [&]() { return std::max<long long>(0, settings.max_simplex_iterations-stats.simplex_iterations); };
  try {
    Data data; vector_price_bound::Settings detection;
    detection.max_items = std::min(128, settings.max_items);
    detection.max_resources = std::min(32, settings.max_resources);
    detection.max_leader_budgets = std::min(64, settings.max_leader_budgets);
    std::string why;
    if (!vector_price_bound::detect(raw, data, why, detection) ||
        !validate(data, settings.max_items, settings.max_resources, why)) return finish(why);
    const auto& lp = target.getLp();
    for (int j = 0; j < raw.num_primal_vars; ++j)
      if (lp.col_names_.size() <= std::size_t(j) || lp.col_names_[j] != raw.primal_vars.name(j))
        return finish("conic exchange original primal name/index guard failed");
    for (int j = 0; j < data.item_count; ++j) {
      const int x = data.leader_column[j], y = raw.ul_num_primal_vars+j;
      // The detector has proved the original exact x_partner+y<=1 gate.
      // Together with x>=0 this gives y<=1 even when its stored UB is inf.
      if (x < 0 || x >= raw.ul_num_primal_vars || y >= target.getNumCol() ||
          !std::isfinite(lp.col_lower_[x]) || !std::isfinite(lp.col_upper_[x]) ||
          lp.col_lower_[x] < 0 || lp.col_upper_[x] > 1 || lp.col_lower_[x] > lp.col_upper_[x] ||
          !std::isfinite(lp.col_lower_[y]) || lp.col_lower_[y] < 0)
        return finish("conic exchange original unit/nonnegative boxes missing");
    }
    double threshold = 0;
    check(target.getOptionValue("small_matrix_value", threshold), "conic exchange root matrix threshold");
    if (!std::isfinite(threshold) || threshold >= 1)
      return finish("conic exchange unit coefficients would be omitted by target threshold");
    stats.matched = true;
    std::set<std::vector<int>> delivered;
    std::vector<Certificate> unit_pool;
    std::set<std::vector<int>> delivered_rank;
    const int total_limit = std::min(20, settings.max_cuts);
    const int rank_limit = settings.rank_three ? std::max(0, std::min(3, settings.max_rank_cuts)) : 0;
    // Preserve room for rank rows while retaining at least three unit
    // source clauses whenever the aggregate cap permits a rank experiment.
    const int reserve = std::min(rank_limit, std::max(0, total_limit-3));
    const int unit_limit = total_limit-reserve;
    for (int round = 0; round < settings.max_rounds; ++round) {
      if (!(remaining() > 0) || iterations() <= 0 || stats.selector_solves >= std::min(100, settings.max_selectors))
        return finish("conic exchange shared root allowance exhausted");
      if (stats.added >= std::min(20, settings.max_cuts)) return finish("conic exchange root cut allowance reached");
      std::vector<double> a, y; bool found = false;
      // The annotated first root point is materially different from the
      // unannotated LP clone, which often has y=0 and no useful donors.
      if (settings.annotated_probe && auxiliarySolveThreads() == 1) {
        ++stats.probes;
        found = probe_point(target, data, raw.ul_num_primal_vars, true,
            std::min(settings.probe_time_limit, remaining()), int(iterations()), a, y, stats.simplex_iterations);
        if (found) { ++stats.captures; stats.source = "annotated-root-joint-primal"; }
      }
      if (!found && remaining() > 0 && iterations() > 0) {
        ++stats.probes;
        found = probe_point(target, data, raw.ul_num_primal_vars, false,
            std::min(.25, remaining()), int(iterations()), a, y, stats.simplex_iterations);
        stats.source = found ? "lp-clone-joint-primal" : "none";
      }
      if (!found) return finish("no finite conic exchange joint point captured");
      if (!(remaining() > 0)) return finish("conic exchange allowance exhausted before separation");
      Settings work = settings;
      work.max_simplex_iterations = int(iterations());
      work.max_selectors = std::min(100, settings.max_selectors)-stats.selector_solves;
      work.max_cuts = unit_limit-stats.unit_added;
      Result result;
      if (work.max_cuts > 0) result = separate(data, a, y, remaining(), work);
      else result.reason = "conic exchange unit allowance reached";
      stats.selector_solves += result.selector_solves;
      stats.simplex_iterations += result.simplex_iterations;
      stats.certified += result.certified; ++stats.rounds;
      if (result.cuts.empty() && !settings.rank_three) return finish(result.reason);
      int added = 0;
      for (const auto& cert : result.cuts) {
        if (!(remaining() > 0)) return finish("conic exchange allowance exhausted before delivery");
        std::vector<int> signature{cert.receiver};
        signature.insert(signature.end(), cert.donors.begin(), cert.donors.end());
        if (!delivered.insert(signature).second) continue;
        if (!append(target, data, raw.ul_num_primal_vars, cert, stats.added))
          return finish("conic exchange exact unit row delivery refused");
        stats.last_violation = cert.violation; ++stats.added; ++stats.unit_added; ++added;
        if (settings.rank_three && unit_pool.size() < 20) unit_pool.push_back(cert);
      }
      if (settings.rank_three && stats.rank_added < rank_limit && unit_pool.size() >= 3 &&
          stats.added < total_limit) {
        const auto ranked = separate_rank_three(data, unit_pool, a, y, remaining(),
            std::min(rank_limit-stats.rank_added, total_limit-stats.added));
        stats.rank_candidates += ranked.candidates; stats.rank_certified += ranked.certified;
        for (const auto& cut : ranked.cuts) {
          if (!(remaining() > 0)) return finish("conic rank allowance exhausted before delivery");
          if (!delivered_rank.insert(rank_signature(cut, data.item_count)).second) continue;
          if (!append_rank(target, data, raw.ul_num_primal_vars, cut, stats.rank_added))
            return finish("conic rank exact integer row delivery refused");
          stats.last_violation = cut.violation; ++stats.rank_added; ++stats.added; ++added;
        }
      }
      if (!added) return finish(result.cuts.empty() ? result.reason : "conic exchange supports already delivered");
    }
    return finish("bounded conic exchange root rounds completed");
  } catch (const std::exception& e) { return finish(e.what()); }
}
}  // namespace highs::bilevel::core::conic_exchange_cuts
