#include <bilevel/core/conic_exchange_cuts.h>
#include <bilevel/core/radial_policy_bound.h>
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
std::vector<int> slack_signature(const SlackCertificate& cut) {
  std::vector<int> signature{cut.receiver,cut.resource};
  signature.insert(signature.end(),cut.donors.begin(),cut.donors.end()); return signature;
}
double slack_violation(const SlackCertificate& cut, const std::vector<double>& a,
                       const std::vector<double>& y) {
  long double activity = 0;
  const long double x = hi(1-(long double)a[cut.receiver]);
  activity = hi((long double)cut.leader_coefficient*x);
  for (int j = 0; j < int(y.size()); ++j) if (cut.follower_coefficients[j] != 0 && y[j] != 0)
    activity = hi(activity+hi((long double)cut.follower_coefficients[j]*y[j]));
  return down(lo((long double)cut.rhs-activity));
}
bool append_slack(Highs& target, const Data& data, int follower_offset,
                  const SlackCertificate& cut, int serial,
                  const std::vector<double>& a, const std::vector<double>& y,
                  double& actual_violation) {
  double threshold = 0;
  check(target.getOptionValue("small_matrix_value",threshold),"conic slack matrix threshold");
  if (!std::isfinite(threshold) || threshold >= 1) return false;
  SlackCertificate represented = cut;
  long double rhs = cut.rhs;
  auto omit = [&](double& coefficient) {
    if (coefficient != 0 && std::abs(coefficient) <= threshold) {
      // Every original variable has a genuine unit UB from its raw gate.
      // Dropping a positive coefficient in a >= row needs compensation.
      if (coefficient > 0) rhs = lo(rhs-coefficient);
      coefficient = 0;
    }
  };
  omit(represented.leader_coefficient);
  for (double& value : represented.follower_coefficients) omit(value);
  represented.rhs = rhs == cut.rhs ? cut.rhs : down(rhs);
  actual_violation = slack_violation(represented,a,y);
  if (!(actual_violation > 1e-7)) return false;
  std::vector<std::pair<int,double>> entries;
  if (represented.leader_coefficient != 0)
    entries.push_back({data.leader_column.empty() ? cut.receiver : data.leader_column[cut.receiver],
                       represented.leader_coefficient});
  for (int j = 0; j < data.item_count; ++j) if (represented.follower_coefficients[j] != 0)
    entries.push_back({follower_offset+j,represented.follower_coefficients[j]});
  std::sort(entries.begin(),entries.end());
  std::vector<int> index; std::vector<double> value;
  for (const auto& e : entries) { index.push_back(e.first); value.push_back(e.second); }
  if (index.empty() || !std::isfinite(represented.rhs) || std::abs(represented.rhs) >= kHighsInf) return false;
  util::hgs_add_constr(target,int(index.size()),index,value,util::hgs_greater_equal(),
                     represented.rhs,"conic_exchange_slack_"+std::to_string(serial));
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
bool slack_rank_three_enabled() { return util::hbs_env_on("HBS_CONIC_EXCHANGE_SLACK_RANK_THREE_CUTS",false); }
bool private_rank_enabled() { return util::hbs_env_on("HBS_CONIC_EXCHANGE_PRIVATE_RANK",false); }
bool slack_floor_cap_enabled() { return util::hbs_env_on("HBS_CONIC_EXCHANGE_SLACK_FLOOR_CAP",false); }
bool slack_assisted_enabled() { return util::hbs_env_on("HBS_CONIC_EXCHANGE_SLACK_CUTS", false); }
bool global_menu_enabled() { return util::hbs_env_on("HBS_CONIC_EXCHANGE_GLOBAL_MENU", false); }
double root_time_limit() {
  const char* text = std::getenv("HBS_CONIC_EXCHANGE_SECONDS");
  if (!text || !*text) return 5.;
  char* end = nullptr; const double value = std::strtod(text, &end);
  return end && *end == '\0' && std::isfinite(value) && value >= 0 ? std::min(5., value) : 5.;
}
int root_round_limit() { return env_integer("HBS_CONIC_EXCHANGE_ROUNDS", 3, 3); }
int root_cut_limit() { return env_integer("HBS_CONIC_EXCHANGE_MAXCUTS", 20, 20); }

namespace {
Certificate certify_direction(const Data& data, int receiver, const std::vector<int>& donors,
                              const std::vector<double>& candidate_weights, int omitted = -1) {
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
  long double scale = omitted < 0 ? 1 : 0;
  for (int r = 0; r < int(F.size()); ++r) {
    if (r == omitted) continue;
    const auto& row = F[r];
    const long double cover = activity_lower(row, cert);
    if (!std::isfinite(cover)) return refuse("nonfinite conic exchange donor activity");
    if (row[receiver] > 0) {
      if (!(cover > 0)) return refuse("uncovered positive conic exchange receiver resource");
      scale = std::max(scale, hi((long double)row[receiver]/cover));
    }
  }
  if (!(scale > 0)) return refuse("no positive conic exchange common repair scale");
  // Leave room for outward resource residuals on tight selector faces. This
  // is only a repair proposal; the explicit recheck below is the proof.
  scale = hi(scale*(1+64*(long double)std::numeric_limits<double>::epsilon()));
  if (!std::isfinite(scale)) return refuse("nonfinite conic exchange repair scale");
  for (double& alpha : cert.weights) {
    alpha = up(hi((long double)alpha*scale));
    if (!std::isfinite(alpha) || alpha <= 0) return refuse("nonfinite conic exchange repaired weight");
  }
  for (int r = 0; r < int(F.size()); ++r) {
    const auto& row = F[r];
    const long double cover = activity_lower(row, cert);
    if (!std::isfinite(cover)) return refuse("nonfinite conic exchange repaired activity");
    // An all-zero resource has exactly zero residual, with no rounding.
    const double residual = row[receiver] == 0 && cover == 0 ? 0 :
                            up(hi((long double)row[receiver]-cover));
    cert.resource_residual_upper.push_back(residual);
    if (!std::isfinite(residual) || (r != omitted && residual > 0))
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

}  // namespace
Certificate certify(const Data& data, int receiver, const std::vector<int>& donors,
                    const std::vector<double>& candidate_weights) {
  return certify_direction(data, receiver, donors, candidate_weights);
}

SlackCertificate certify_slack(const Data& data, int receiver, const std::vector<int>& donors,
                               const std::vector<double>& candidate_weights, int resource) {
  SlackCertificate result; result.receiver = receiver; result.resource = resource;
  if (resource < 0 || resource >= int(data.follower_rows.size()) ||
      data.b.size() != data.follower_rows.size()) {
    result.reason = "invalid conic slack resource or capacity dimensions"; return result;
  }
  for (double b : data.b) if (!std::isfinite(b) || b <= 0) {
    result.reason = "conic slack requires finite positive follower capacities"; return result;
  }
  const auto cert = certify_direction(data, receiver, donors, candidate_weights, resource);
  result.donors = cert.donors; result.weights = cert.weights;
  result.resource_residual_upper = cert.resource_residual_upper;
  result.profit_gain_lower = cert.profit_gain_lower;
  if (!cert.valid) { result.reason = cert.reason; return result; }
  const auto F = resources(data); const auto& row = F[resource];
  long double cover_upper = 0;
  for (int k = 0; k < int(cert.donors.size()); ++k) {
    const double f = row[cert.donors[k]];
    if (f != 0) cover_upper = hi(cover_upper+hi((long double)f*cert.weights[k]));
  }
  result.omitted_change_lower = down(lo((long double)row[receiver]-cover_upper));
  if (!std::isfinite(result.omitted_change_lower) || !(result.omitted_change_lower > 0)) {
    result.reason = "conic slack omitted resource increase not certified positive"; return result;
  }
  const double b = data.b[resource]; result.residual_cap = b; result.leader_coefficient = b;
  result.follower_coefficients = row;
  // Small integer rows are represented exactly. For arbitrary binary64
  // inputs, all >= coefficients round upward and the RHS rounds downward.
  // This weakens the row because every original primal variable is >=0.
  bool exact = std::floor(b) == b && b <= 0x1p40;
  for (double f : row) exact &= std::floor(f) == f && f <= 0x1p40;
  auto sum_up = [&](double left, double right) {
    if (left == -right) return 0.0;
    if (right == 0) return left;
    if (left == 0) return right;
    return exact ? left+right : up(hi((long double)left+right));
  };
  result.follower_coefficients[receiver] = sum_up(row[receiver], b);
  for (int donor : cert.donors) result.follower_coefficients[donor] = sum_up(row[donor], -b);
  const int factor = 1-int(cert.donors.size());
  result.rhs = factor == 0 ? 0 : exact ? b*factor : down(lo((long double)b*factor));
  for (double value : result.follower_coefficients) if (!std::isfinite(value) || std::abs(value) >= kHighsInf) {
    result.reason = "nonfinite conic slack represented coefficient"; return result;
  }
  if (!std::isfinite(result.rhs) || std::abs(result.rhs) >= kHighsInf || b >= kHighsInf) {
    result.reason = "nonfinite conic slack represented RHS"; return result;
  }
  result.valid = true; result.reason = "all retained resources strict profit and omitted increase certified";
  return result;
}

SlackFloorCaps certify_slack_floor_caps(const Data& data, double floor) {
  SlackFloorCaps result; result.profit_floor=floor;
  auto refuse=[&](const std::string& why) { result.reason=why; return result; };
  if (!ieee()) return refuse("floor caps require round-to-nearest IEEE arithmetic");
  if (!validate(data,128,32,result.reason) || data.b.size()!=data.follower_rows.size())
    return refuse(result.reason.empty() ? "floor cap capacity dimensions differ" : result.reason);
  if (!std::isfinite(floor) || floor<0) return refuse("floor cap requires a finite nonnegative owner-certified profit floor");
  long double total=0;
  for (double p:data.p) total=hi(total+p);
  if (!std::isfinite(total) || (long double)floor>total)
    return refuse("floor cap premise exceeds the full unit-box profit");
  const auto F=resources(data);
  result.resource_minimum_lower.assign(F.size(),0.);
  result.residual_upper=data.b;
  for (int r=0;r<int(F.size());++r) {
    const double b=data.b[r];
    if (!std::isfinite(b) || b<=0) return refuse("floor caps require finite positive capacities");
    if (floor==0) continue;
    std::vector<int> order(data.item_count);
    for (int j=0;j<data.item_count;++j) order[j]=j;
    std::sort(order.begin(),order.end(),[&](int i,int j) {
      const long double left=(long double)F[r][i]/data.p[i], right=(long double)F[r][j]/data.p[j];
      return left==right ? i<j : left<right;
    });
    // Sorting and the remaining-profit arithmetic select a multiplier only.
    // ANY finite nonnegative theta gives the independent certificate below.
    long double remaining=floor; double theta=0;
    for (int j:order) {
      const double candidate=F[r][j]/data.p[j];
      if (!std::isfinite(candidate) || candidate<0) return refuse("floor cap multiplier is not finite nonnegative");
      theta=candidate;
      if (remaining<=data.p[j]) break;
      remaining-=data.p[j];
    }
    long double minimum=theta==0 ? 0 : lo((long double)theta*floor);
    long double penalty=0;
    for (int j=0;j<data.item_count;++j) {
      const long double product=theta==0 ? 0 : hi((long double)theta*data.p[j]);
      const long double term=std::max(0.L,hi(product-F[r][j]));
      if (!std::isfinite(product) || !std::isfinite(term)) return refuse("nonfinite floor cap residual interval");
      if (term>0) penalty=hi(penalty+term);
    }
    minimum=lo(minimum-penalty);
    if (!std::isfinite(minimum)) return refuse("nonfinite floor cap min-cover certificate");
    const double lower=minimum>0 ? std::max(0.,down(minimum)) : 0.;
    const double cap=std::min(b,up(hi((long double)b-lower)));
    if (!std::isfinite(lower) || !std::isfinite(cap) || !(cap>0))
      return refuse("floor cap needs a positive finite resource residual bound");
    result.resource_minimum_lower[r]=lower; result.residual_upper[r]=cap;
    if (cap<b) ++result.tightened;
  }
  result.valid=true; result.reason="all floor-based min-cover residual caps certified without LPs"; return result;
}
namespace {
SlackCertificate apply_floor_cap(const Data& data, SlackCertificate result, double cap) {
  if (!result.valid || !std::isfinite(cap) || cap<=0 || cap>data.b[result.resource]) {
    result.valid=false; result.reason="invalid certified conic residual cap"; return result;
  }
  const double b=data.b[result.resource];
  if (!(cap<b)) return result;
  const auto F=resources(data); const auto& row=F[result.resource];
  result.leader_coefficient=cap; result.residual_cap=cap; result.floor_capped=true;
  result.follower_coefficients=row;
  auto sum_up=[](double left,double right) {
    if (left==-right) return 0.;
    if (right==0) return left;
    if (left==0) return right;
    return up(hi((long double)left+right));
  };
  result.follower_coefficients[result.receiver]=sum_up(row[result.receiver],cap);
  for (int donor:result.donors) result.follower_coefficients[donor]=sum_up(row[donor],-cap);
  result.rhs=down(lo((long double)b-hi((long double)cap*result.donors.size())));
  for (double value:result.follower_coefficients)
    if (!std::isfinite(value) || std::abs(value)>=kHighsInf) {
      result.valid=false; result.reason="nonfinite floor-capped slack coefficient"; return result;
    }
  if (!std::isfinite(result.rhs) || std::abs(result.rhs)>=kHighsInf) {
    result.valid=false; result.reason="nonfinite floor-capped slack RHS"; return result;
  }
  result.reason="independent exchange direction and floor-capped resource residual certified";
  return result;
}
}
SlackCertificate certify_floor_capped_slack(const Data& data, int receiver,
                          const std::vector<int>& donors,const std::vector<double>& weights,
                          int resource,double floor) {
  auto result=certify_slack(data,receiver,donors,weights,resource);
  if (!result.valid) return result;
  const auto caps=certify_slack_floor_caps(data,floor);
  if (!caps.valid) { result.valid=false; result.reason=caps.reason; return result; }
  return apply_floor_cap(data,std::move(result),caps.residual_upper[resource]);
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
        if (settings.slack_assisted && result.candidate_directions.size() < 100) {
          Certificate guidance; guidance.receiver = receiver; guidance.donors = pool;
          guidance.weights = solution.col_value;
          result.candidate_directions.push_back(std::move(guidance));
        }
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
        availability[i] < 0 || availability[i] > 1 || follower[i] < 0 || follower[i] > 1)
      return finish("conic rank guidance outside finite unit box");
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

namespace {
SlackResult separate_slack_impl(const Data& data, const std::vector<Certificate>& sources,
                           const std::vector<double>& a, const std::vector<double>& y,
                           double wall_cap, int max_cuts, int max_candidates,
                           const std::vector<double>& caps, bool collect = false, int max_clauses = 100, bool collection_only = false) {
  SlackResult result; const auto start = Clock::now();
  auto finish = [&](const std::string& why) { result.reason=why; result.seconds=elapsed(start); return result; };
  if (!ieee() || std::isnan(wall_cap) || wall_cap <= 0 || max_cuts <= 0 || max_candidates <= 0)
    return finish("no valid conic slack allowance");
  if (!validate(data,128,32,result.reason)) return finish(result.reason);
  if (sources.size() > 100 || a.size() != std::size_t(data.item_count) || y.size() != a.size())
    return finish("conic slack source pool or point dimensions refused");
  for (int j=0;j<data.item_count;++j)
    if (!std::isfinite(a[j]) || !std::isfinite(y[j]) || a[j]<0 || a[j]>1 || y[j]<0 || y[j]>1)
      return finish("conic slack guidance outside finite unit box");
  const double allowance=std::min(5.0,wall_cap);
  auto remaining=[&]() { return allowance-elapsed(start); };
  std::set<std::vector<int>> emitted;
  const auto F=resources(data);
  for (const auto& source : sources) {
    if (!(remaining()>0)) return finish("conic slack allowance exhausted during source filtering");
    if (source.receiver<0 || source.receiver>=data.item_count || source.donors.size()!=source.weights.size()) continue;
    std::map<int,double> positive; bool malformed=false;
    for (int k=0;k<int(source.donors.size());++k) {
      const int j=source.donors[k]; const double weight=source.weights[k];
      if (j<0 || j>=data.item_count || j==source.receiver || !std::isfinite(weight) || weight<0 || positive.count(j)) {
        malformed=true; break;
      }
      if (weight>1e-10) positive.emplace(j,weight);
    }
    if (malformed || positive.empty()) continue;
    std::vector<std::vector<std::pair<int,double>>> bases;
    for (const auto& e : positive) bases.push_back({{e.first,1}});
    if (positive.size()>1) {
      bases.emplace_back(positive.begin(),positive.end());
      for (const auto& dropped : positive) {
        std::vector<std::pair<int,double>> base;
        for (const auto& e : positive) if (e.first!=dropped.first) base.push_back(e);
        bases.push_back(std::move(base));
      }
    }
    for (const auto& base : bases) {
      if (!(remaining()>0) || result.candidates>=std::min(10000,max_candidates)) return finish("conic slack shared mining allowance exhausted");
      // Only the unique largest coverage ratio can leave one positive
      // resource change at the minimal common scale. This cheap choice is
      // GUIDANCE: all retained resources and omitted positivity are rechecked.
      int resource=-1; long double largest=-1,second=-1;
      for (int r=0;r<int(F.size());++r) {
        long double cover=0;
        for (const auto& e : base) cover+=(long double)F[r][e.first]*e.second;
        const long double ratio=cover>0 ? (long double)F[r][source.receiver]/cover :
            F[r][source.receiver]>0 ? ld_inf : 0;
        if (std::isnan(ratio)) { resource=-1; break; }
        if (ratio>largest) { second=largest; largest=ratio; resource=r; }
        else second=std::max(second,ratio);
      }
      if (resource<0 || !(largest>second)) continue;
      std::vector<int> donors; std::vector<double> weights;
      for (const auto& e : base) { donors.push_back(e.first); weights.push_back(e.second); }
      ++result.candidates;
      auto cut=certify_slack(data,source.receiver,donors,weights,resource);
      if (!cut.valid || !emitted.insert(slack_signature(cut)).second) continue;
      if (!caps.empty()) cut=apply_floor_cap(data,std::move(cut),caps[resource]);
      if (!cut.valid) continue;
      ++result.certified;
      cut.violation=slack_violation(cut,a,y);
      if (collect && result.candidate_clauses.size()<size_t(std::min(100,max_clauses))) result.candidate_clauses.push_back(cut);
      if (cut.violation>1e-7 && int(result.cuts.size())<std::min(10,max_cuts))
        result.cuts.push_back(std::move(cut));
      if (collect && collection_only && result.candidate_clauses.size()>=size_t(std::min(100,max_clauses)))
        return finish("conic slack guidance collection allowance reached");
      // Preserve the first ordinary rows; rank collection only continues
      // bounded algebraic mining and starts no selector LPs.
      if (int(result.cuts.size())>=std::min(10,max_cuts) &&
          (!collect || result.candidate_clauses.size()>=100))
        return finish("conic slack row and guidance allowance reached");
    }
  }
  return finish(result.cuts.empty() ? "no certified violated conic slack conflict" : "certified violated conic slack conflicts");
}

}  // namespace
SlackResult collect_slack_clauses(const Data& data,const std::vector<Certificate>& sources,
    const std::vector<double>& a,const std::vector<double>& y,double wall_cap,int max_clauses,int max_candidates) {
  if(max_clauses<=0) { SlackResult result; result.reason="no conic slack guidance collection allowance"; return result; }
  return separate_slack_impl(data,sources,a,y,wall_cap,10,max_candidates,{},true,std::min(100,max_clauses),true);
}
SlackResult separate_slack(const Data& data,const std::vector<Certificate>& sources,
                           const std::vector<double>& a,const std::vector<double>& y,
                           double wall_cap,int max_cuts,int max_candidates) {
  return separate_slack_impl(data,sources,a,y,wall_cap,max_cuts,max_candidates,{});
}

namespace {
double common_rank_violation(const SlackRankResult& cut,const std::vector<double>& a,
                             const std::vector<double>& y) {
  long double activity=0;
  for(int i:cut.receivers)
    activity=hi(activity+hi((long double)cut.leader_coefficient*hi(1-(long double)a[i])));
  for(int j=0;j<int(y.size());++j) if(cut.follower_coefficients[j]!=0 && y[j]!=0)
    activity=hi(activity+hi((long double)cut.follower_coefficients[j]*y[j]));
  return down(lo((long double)cut.rhs-activity));
}
SlackRankResult common_rank_impl(const Data& data,const std::vector<SlackCertificate>& sources,
                    const std::vector<double>& a,const std::vector<double>& y,double wall_cap,
                    const std::vector<double>& caps,int max_candidates) {
  SlackRankResult result; const auto start=Clock::now();
  auto finish=[&](const std::string& why) { result.reason=why; return result; };
  if(!ieee() || std::isnan(wall_cap) || wall_cap<=0 || max_candidates<=0)
    return finish("no common slack rank allowance");
  if(!validate(data,128,32,result.reason) || data.b.size()!=data.follower_rows.size() ||
     sources.size()>100 || a.size()!=std::size_t(data.item_count) || y.size()!=a.size() ||
     (!caps.empty() && caps.size()!=data.b.size())) return finish("common slack rank dimensions refused");
  for(int i=0;i<data.item_count;++i)
    if(!std::isfinite(a[i]) || !std::isfinite(y[i]) || a[i]<0 || a[i]>1 || y[i]<0 || y[i]>1)
      return finish("common slack rank guidance outside unit box");
  std::map<int,std::set<std::vector<int>>> groups;
  for(const auto& source:sources) {
    if(elapsed(start)>=std::min(5.,wall_cap)) return finish("common slack rank allowance during recertification");
    const auto cert=certify_slack(data,source.receiver,source.donors,source.weights,source.resource);
    if(!cert.valid) continue; // Public cached valid flags and residuals are never proof.
    std::vector<int> tokens{2*cert.receiver};
    for(int j:cert.donors) tokens.push_back(2*j+1);
    std::sort(tokens.begin(),tokens.end()); groups[cert.resource].insert(std::move(tokens));
    ++result.source_certified;
  }
  const auto F=resources(data);
  for(const auto& group:groups) {
    const int r=group.first; const double b=data.b[r], M=caps.empty() ? b : caps[r];
    if(!std::isfinite(b) || b<=0 || !std::isfinite(M) || M<=0 || M>b)
      return finish("common slack rank residual cap refused");
    const std::vector<std::vector<int>> edges(group.second.begin(),group.second.end());
    for(int i=0;i<int(edges.size());++i) for(int j=i+1;j<int(edges.size());++j)
      for(int k=j+1;k<int(edges.size());++k) {
        if(elapsed(start)>=std::min(5.,wall_cap) || result.candidates>=std::min(10000,max_candidates))
          return finish("common slack rank shared triple allowance reached");
        ++result.candidates;
        if(!intersects(edges[i],edges[j]) || !intersects(edges[i],edges[k]) || !intersects(edges[j],edges[k])) continue;
        bool common=false;
        for(int token:edges[i]) if(std::binary_search(edges[j].begin(),edges[j].end(),token) &&
            std::binary_search(edges[k].begin(),edges[k].end(),token)) { common=true; break; }
        if(common) continue;
        ++result.certified;
        std::set<int> tokens;
        for(int E:{i,j,k}) tokens.insert(edges[E].begin(),edges[E].end());
        SlackRankResult cut; cut.resource=r; cut.leader_coefficient=M;
        for(int token:tokens) (token%2 ? cut.donors : cut.receivers).push_back(token/2);
        bool exact=std::floor(b)==b && b<=0x1p40 && std::floor(M)==M && M<=0x1p40;
        for(double f:F[r]) exact &= std::floor(f)==f && f<=0x1p40;
        cut.follower_coefficients.resize(data.item_count);
        for(int q=0;q<data.item_count;++q) {
          const int role=int(std::binary_search(cut.receivers.begin(),cut.receivers.end(),q))-
                         int(std::binary_search(cut.donors.begin(),cut.donors.end(),q));
          if(exact) cut.follower_coefficients[q]=2*F[r][q]+role*M;
          else {
            long double value=F[r][q]==0 ? 0 : hi(2.L*F[r][q]);
            if(role!=0) value=hi(value+(long double)role*M);
            cut.follower_coefficients[q]=value==0 ? 0 : up(value);
          }
        }
        cut.rhs=exact ? 2*b-M*cut.donors.size() :
            down(lo(lo(2.L*b)-hi((long double)M*cut.donors.size())));
        bool finite=std::isfinite(cut.rhs) && std::abs(cut.rhs)<kHighsInf;
        for(double value:cut.follower_coefficients) finite &= std::isfinite(value) && std::abs(value)<kHighsInf;
        if(!finite) continue;
        cut.violation=common_rank_violation(cut,a,y);
        if(!(cut.violation>1e-7)) continue;
        cut.valid=true; cut.candidates=result.candidates; cut.certified=result.certified; cut.source_certified=result.source_certified;
        cut.reason="three common-resource clauses independently certified with zero rank2"; return cut;
      }
  }
  return finish("no violated common-resource slack rank triangle");
}
bool append_common_rank(Highs& target,const Data& data,int offset,const SlackRankResult& cut,
                        const std::vector<double>& a,const std::vector<double>& y) {
  double tiny=0; check(target.getOptionValue("small_matrix_value",tiny),"common slack rank coefficient threshold");
  if(!std::isfinite(tiny) || tiny>=1) return false;
  std::map<int,double> row;
  for(int i:cut.receivers) row[data.leader_column.empty() ? i : data.leader_column[i]]=cut.leader_coefficient;
  for(int i=0;i<data.item_count;++i) if(cut.follower_coefficients[i]!=0) row[offset+i]=cut.follower_coefficients[i];
  long double rhs=cut.rhs;
  for(auto& entry:row) if(entry.second!=0 && std::abs(entry.second)<=tiny) {
    if(entry.second>0) rhs=lo(rhs-entry.second); // Original primal columns have genuine unit caps.
    entry.second=0;
  }
  long double activity=0; std::vector<int> index; std::vector<double> value;
  for(const auto& entry:row) if(entry.second!=0) {
    index.push_back(entry.first); value.push_back(entry.second);
    if(entry.first>=offset) activity=hi(activity+hi((long double)entry.second*y[entry.first-offset]));
    else {
      int item=entry.first;
      if(!data.leader_column.empty()) {
        const auto it=std::find(data.leader_column.begin(),data.leader_column.end(),entry.first);
        if(it==data.leader_column.end()) return false;
        item=int(it-data.leader_column.begin());
      }
      if(item<0 || item>=data.item_count) return false;
      activity=hi(activity+hi((long double)entry.second*hi(1-(long double)a[item])));
    }
  }
  const double lower=rhs==cut.rhs ? cut.rhs : down(rhs);
  if(index.empty() || !std::isfinite(lower) || !((long double)lower-activity>1e-7)) return false;
  util::hgs_add_constr(target,int(index.size()),index,value,util::hgs_greater_equal(),lower,"conic_exchange_common_slack_rank");
  util::hgs_update(target); return true;
}
}
SlackRankResult separate_common_slack_rank(const Data& data,const std::vector<SlackCertificate>& sources,
                         const std::vector<double>& a,const std::vector<double>& y,double wall_cap,
                         double floor,int max_candidates) {
  if(std::isnan(wall_cap) || wall_cap<=0 || max_candidates<=0) {
    SlackRankResult out; out.reason="no common slack rank allowance"; return out;
  }
  if(floor==0) return common_rank_impl(data,sources,a,y,wall_cap,{},max_candidates);
  const auto start=Clock::now(); const auto caps=certify_slack_floor_caps(data,floor);
  if(!caps.valid) { SlackRankResult out; out.reason=caps.reason; return out; }
  return common_rank_impl(data,sources,a,y,wall_cap-elapsed(start),caps.residual_upper,max_candidates);
}

Stats add_root_cuts(Highs& target, const util::InstanceData& raw, double wall_cap,
                    const Settings& settings) {
  Stats stats;
  stats.enabled = settings.activation_override ? settings.activate : enabled();
  if (!stats.enabled) return stats;
  stats.slack_floor_cap=settings.slack_assisted && settings.slack_floor_cap;
  stats.certified_profit_floor=stats.slack_floor_cap ? settings.certified_profit_floor : 0.;
  stats.slack_rank_three=settings.slack_assisted && settings.slack_rank_three;
  stats.slack_rank_reserved=stats.slack_rank_three ? 1 : 0;
  const int nominal_cut_limit=std::max(0,std::min(20,settings.max_cuts));
  stats.base_cut_limit=std::max(0,nominal_cut_limit-stats.slack_rank_reserved);
  const auto start = Clock::now();
  Data data; std::vector<double> residual_caps;
  std::vector<SlackCertificate> rank_sources; std::set<std::vector<int>> rank_signatures;
  std::vector<std::vector<double>> rank_a,rank_y;
  double allowance=0; bool rank_ready=false,rank_finalized=false;
  auto finish = [&](const std::string& why) {
    stats.reason = why;
    if(stats.slack_rank_three && rank_ready && !rank_finalized) {
      rank_finalized=true; stats.slack_rank_clauses=int(rank_sources.size());
      // Rank insertion happens only AFTER base preparation. It cannot
      // alter the ordinary LP probes/selectors or their first delivered rows.
      for(int p=0;p<int(rank_a.size()) && stats.slack_rank_added==0;++p) {
        const double left=allowance-elapsed(start);
        if(!(left>0) || stats.slack_rank_candidates>=10000 || stats.added>=std::min(20,settings.max_cuts)) break;
        const auto ranked=common_rank_impl(data,rank_sources,rank_a[p],rank_y[p],left,residual_caps,
                                          10000-stats.slack_rank_candidates);
        stats.slack_rank_candidates+=ranked.candidates; stats.slack_rank_certified+=ranked.certified;
        if(ranked.valid && allowance-elapsed(start)>0 &&
            append_common_rank(target,data,raw.ul_num_primal_vars,ranked,rank_a[p],rank_y[p])) {
          ++stats.slack_rank_added; ++stats.added; stats.last_violation=ranked.violation;
        }
      }
    }
    stats.seconds = elapsed(start);
    if (!settings.quiet) std::cout << "[conic-exchange-cuts] matched=" << stats.matched << " added=" << stats.added
              << " unit_added=" << stats.unit_added << " rank_added=" << stats.rank_added
              << " rank_candidates=" << stats.rank_candidates << " rank_certified=" << stats.rank_certified
              << " slack_added=" << stats.slack_added << " slack_candidates=" << stats.slack_candidates
              << " slack_certified=" << stats.slack_certified
              << " floor_cap=" << stats.slack_floor_cap << " profit_floor=" << stats.certified_profit_floor
              << " floor_cap_resources=" << stats.floor_cap_resources << " floor_cap_added=" << stats.floor_cap_added
              << " floor_cap_fallback=" << stats.floor_cap_fallback
              << " common_slack_rank=" << stats.slack_rank_three << " base_cut_limit=" << stats.base_cut_limit
              << " rank_reserved=" << stats.slack_rank_reserved << " slack_rank_pool=" << stats.slack_rank_clauses
              << " slack_rank_candidates=" << stats.slack_rank_candidates
              << " slack_rank_certified=" << stats.slack_rank_certified << " slack_rank_added=" << stats.slack_rank_added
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
  allowance = std::min({5.0, settings.time_limit, wall_cap});
  auto remaining = [&]() { return allowance-elapsed(start); };
  auto iterations = [&]() { return std::max<long long>(0, settings.max_simplex_iterations-stats.simplex_iterations); };
  try {
    vector_price_bound::Settings detection;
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
    rank_ready=stats.slack_rank_three;
    if (stats.slack_floor_cap) {
      // Owner-certified p'y floor, never guessed from target rows, an
      // incumbent, or a probe objective. Missing/invalid premise falls back
      // to the established plain slack rows and activates no other feature.
      if (settings.certified_profit_floor>0 && remaining()>0) {
        const auto caps=certify_slack_floor_caps(data,settings.certified_profit_floor);
        if (caps.valid) {
          residual_caps=caps.residual_upper; stats.floor_cap_resources=caps.tightened;
        } else stats.floor_cap_fallback=true;
      } else stats.floor_cap_fallback=true;
    }
    std::set<std::vector<int>> delivered;
    std::vector<Certificate> unit_pool;
    std::vector<Certificate> slack_sources;
    std::set<std::vector<int>> delivered_slack;
    std::set<std::vector<int>> delivered_rank;
    const int total_limit = stats.base_cut_limit;
    const int rank_limit = settings.rank_three ? std::max(0, std::min(3, settings.max_rank_cuts)) : 0;
    // Reserve child row slots; rank needs three unit source clauses,
    // while slack can reuse failed selector guidance without a unit row.
    const int slack_limit = settings.slack_assisted ? std::max(0,std::min(10,settings.max_slack_cuts)) : 0;
    const int reserve = std::min(rank_limit+slack_limit, std::max(0,total_limit-(rank_limit>0 ? 3 : 1)));
    const int unit_limit = total_limit-reserve;
    for (int round = 0; round < settings.max_rounds; ++round) {
      if (!(remaining() > 0) || iterations() <= 0 || stats.selector_solves >= std::min(100, settings.max_selectors))
        return finish("conic exchange shared root allowance exhausted");
      if (stats.added >= total_limit) return finish("conic exchange base root cut allowance reached");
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
      if(stats.slack_rank_three && rank_a.size()<3) { rank_a.push_back(a); rank_y.push_back(y); }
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
      if (settings.slack_assisted)
        for (const auto& source : result.candidate_directions)
          if (slack_sources.size()<100) slack_sources.push_back(source);
      if (result.cuts.empty() && !settings.rank_three && !settings.slack_assisted) return finish(result.reason);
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
      if (settings.slack_assisted && stats.slack_added<slack_limit && stats.added<total_limit &&
          stats.slack_candidates<10000 && !slack_sources.empty()) {
        const auto mined=separate_slack_impl(data,slack_sources,a,y,remaining(),
            std::min(slack_limit-stats.slack_added,total_limit-stats.added),10000-stats.slack_candidates,residual_caps,stats.slack_rank_three);
        stats.slack_candidates+=mined.candidates; stats.slack_certified+=mined.certified;
        if(stats.slack_rank_three) for(const auto& clause:mined.candidate_clauses)
          if(rank_sources.size()<100 && rank_signatures.insert(slack_signature(clause)).second)
            rank_sources.push_back(clause);
        for (const auto& cut : mined.cuts) {
          if (!(remaining()>0)) return finish("conic slack allowance exhausted before delivery");
          if (!delivered_slack.insert(slack_signature(cut)).second) continue;
          double actual_violation=0;
          if (!append_slack(target,data,raw.ul_num_primal_vars,cut,stats.slack_added,a,y,actual_violation)) continue;
          stats.last_violation=actual_violation; ++stats.slack_added; ++stats.added; ++added;
          if (cut.floor_capped) ++stats.floor_cap_added;
        }
      }
      if (!added) return finish(result.cuts.empty() ? result.reason : "conic exchange supports already delivered");
    }
    return finish("bounded conic exchange root rounds completed");
  } catch (const std::exception& e) {
    // A failed base probe or delivery cannot trigger another target mutation.
    // The same rule covers a failure inside the one-shot rank finalizer.
    rank_ready=false;
    return finish(e.what());
  }
}

Stats prepare_global_menu(Highs& target, const util::InstanceData& raw, double wall_cap,
                          const Settings& settings) {
  Stats result;
  result.enabled=(settings.activation_override ? settings.activate : enabled()) && global_menu_enabled();
  if (!result.enabled) return result;
  const auto start=Clock::now();
  auto finish=[&](const std::string& reason) {
    result.reason=reason; result.seconds=elapsed(start);
    if (!settings.quiet)
      std::cout << "[conic-global-menu-prepare] matched=" << result.matched << " prepared=" << result.prepared
                << " registered=" << result.registered << " main_added=0 unit_prepared=" << result.unit_added
                << " rank_prepared=" << result.rank_added << " slack_prepared=" << result.slack_added
                << " floor_cap=" << result.slack_floor_cap << " profit_floor=" << result.certified_profit_floor
                << " floor_cap_resources=" << result.floor_cap_resources << " floor_cap_prepared=" << result.floor_cap_added
                << " floor_cap_fallback=" << result.floor_cap_fallback
                << " common_slack_rank=" << result.slack_rank_three << " base_cut_limit=" << result.base_cut_limit
                << " rank_reserved=" << result.slack_rank_reserved << " slack_rank_pool=" << result.slack_rank_clauses
                << " slack_rank_candidates=" << result.slack_rank_candidates << " slack_rank_added=" << result.slack_rank_added
                << " selectors=" << result.selector_solves << " probes=" << result.probes
                << " seconds=" << result.seconds << " reason=" << reason << '\n';
    return result;
  };
  if (!std::isfinite(settings.time_limit) || settings.time_limit<=0 || std::isnan(wall_cap) || wall_cap<=0 ||
      settings.max_rounds<=0 || settings.max_rounds>3 || settings.max_cuts<=0 || settings.max_selectors<=0 ||
      settings.max_simplex_iterations<=0 || !std::isfinite(settings.probe_time_limit) || settings.probe_time_limit<=0)
    return finish("no global menu clone allowance");
  if (target.getOptions().threads!=1) return finish("global menu first implementation requires threads=1");
  const double allowance=std::min({5.0,settings.time_limit,wall_cap});
  auto remaining=[&]() { return allowance-elapsed(start); };
  try {
    Highs worker;
    check(worker.passOptions(target.getOptions()),"global menu clone options");
    check(worker.setOptionValue("output_flag",false),"global menu clone quiet flag");
    // passModel never carries the separate Highs-owned menu registration.
    check(worker.passModel(target.getModel()),"global menu private worker model");
    const int initial_rows=worker.getNumRow(), initial_columns=worker.getNumCol();
    if (!(remaining()>0)) return finish("global menu deadline exhausted before preparation");
    Settings work=settings; work.quiet=true;
    const auto prepared=add_root_cuts(worker,raw,remaining(),work);
    result=prepared; result.added=0; result.prepared=prepared.added; result.registered=0;
    if (!prepared.matched || prepared.added==0) return finish(prepared.reason);
    if (worker.getNumCol()!=initial_columns || worker.getNumRow()!=initial_rows+prepared.added)
      return finish("global menu worker original column or appended row count changed");
    HighsLp lp=worker.getLp(); lp.a_matrix_.ensureRowwise();
    std::vector<HighsGlobalCutMenuRow> rows;
    for (int r=initial_rows;r<lp.num_row_;++r) {
      if (!(remaining()>0)) return finish("global menu deadline exhausted during extraction");
      if (!std::isfinite(lp.row_lower_[r]) || lp.row_upper_[r]<kHighsInf)
        return finish("global menu worker row is not a finite >= certificate");
      HighsGlobalCutMenuRow row; row.lower=lp.row_lower_[r];
      for (HighsInt k=lp.a_matrix_.start_[r];k<lp.a_matrix_.start_[r+1];++k) {
        // Every conic unit/rank/slack row uses original primal columns.
        if (lp.a_matrix_.index_[k]<0 || lp.a_matrix_.index_[k]>=raw.num_primal_vars)
          return finish("global menu worker row left original primal prefix");
        row.index.push_back(lp.a_matrix_.index_[k]); row.value.push_back(lp.a_matrix_.value_[k]);
      }
      rows.push_back(std::move(row));
    }
    if (!(remaining()>0)) return finish("global menu deadline exhausted before registration");
    check(target.setGlobalCutMenu(rows),"immutable original global menu registration");
    result.registered=int(rows.size());
    return finish("clone-certified menu registered without main model rows");
  } catch (const std::exception& e) { return finish(e.what()); }
}


bool publish_final_private_rank(Highs& target, const Highs& worker,
                               const util::InstanceData& raw,
                               int first, const Stats& prepared,
                               bool passive, std::string& reason,double wall_cap) {
  auto refuse=[&](const std::string& why) { reason=why; return false; };
  const auto start=Clock::now();
  if (!ieee() || std::isnan(wall_cap) || wall_cap<=0)
    return refuse("private rank publication has no valid time allowance");
  if (!prepared.matched || prepared.slack_rank_added!=1 || prepared.added<1 ||
      prepared.added>20 || first<target.getNumRow() ||
      first>worker.getNumRow() || worker.getNumRow()-first!=prepared.added ||
      worker.getNumCol()!=target.getNumCol())
    return refuse("private rank final-row provenance refused");
  if (raw.num_primal_vars<=0 || raw.num_primal_vars>target.getNumCol() ||
      raw.primal_vars.size()!=raw.num_primal_vars)
    return refuse("private rank original primal prefix missing");
  const auto& target_lp=target.getLp();
  if (!target_lp.integrality_.empty()) {
    if (target_lp.integrality_.size()!=std::size_t(target.getNumCol()))
      return refuse("private rank target type vector incomplete");
    for (auto type:target_lp.integrality_) if (type!=HighsVarType::kContinuous)
      return refuse("private rank target requires continuous columns");
  }
  for (int j=0;j<raw.num_primal_vars;++j)
    if (target_lp.col_names_.size()<=std::size_t(j) ||
        target_lp.col_names_[j]!=raw.primal_vars.name(j))
      return refuse("private rank original primal name/index guard failed");
  // The immutable publication domain is MAIN. Worker-only RP and base rows
  // are guidance, never premises copied into a registration snapshot.
  HighsGlobalCutMenuRegistration domain;
  domain.snapshot=target_lp; domain.snapshot.a_matrix_.ensureRowwise();
  if (!highsGlobalCutMenuSnapshotMatches(domain,worker.getLp(),reason)) return false;
  double tiny=0;
  if (target.getOptionValue("small_matrix_value",tiny)!=HighsStatus::kOk ||
      !std::isfinite(tiny) || tiny<0 || tiny>=1)
    return refuse("private rank target coefficient threshold refused");
  HighsLp lp=worker.getLp(); lp.a_matrix_.ensureRowwise();
  const int r=lp.num_row_-1;
  if (!std::isfinite(lp.row_lower_[r]) || lp.row_upper_[r]!=kHighsInf)
    return refuse("private rank final certificate is not finite >=");
  HighsGlobalCutMenuRow row; row.lower=lp.row_lower_[r]; row.family=1;
  int previous=-1;
  for (HighsInt k=lp.a_matrix_.start_[r];k<lp.a_matrix_.start_[r+1];++k) {
    const HighsInt j=lp.a_matrix_.index_[k]; const double v=lp.a_matrix_.value_[k];
    if (j<=previous || j<0 || j>=raw.num_primal_vars || !std::isfinite(v) ||
        std::abs(v)<=tiny)
      return refuse("private rank final support or target omission refused");
    previous=int(j); row.index.push_back(j); row.value.push_back(v);
  }
  if (row.index.empty()) return refuse("private rank final row is empty");
  if (!(wall_cap-elapsed(start)>0))
    return refuse("private rank deadline during final extraction");
  if (passive) {
    if (target.getGlobalCutMenuRegistration())
      return refuse("private rank refuses to replace an existing owner menu");
    if (target.setGlobalCutMenu({row})!=HighsStatus::kOk)
      return refuse("private rank main-domain menu registration refused");
  } else if (target.addRow(row.lower,kHighsInf,HighsInt(row.index.size()),
                           row.index.data(),row.value.data())!=HighsStatus::kOk)
    return refuse("private rank static row delivery refused");
  reason=passive ? "one final private rank row registered on main domain" :
                   "one final private rank row added to main model";
  return true;
}

PrivateRankStats prepare_private_rank(Highs& target,const util::InstanceData& raw,
                                     double wall_cap,const Settings& settings) {
  PrivateRankStats result;
  result.enabled=settings.private_rank &&
      (settings.activation_override ? settings.activate : enabled());
  if (!result.enabled) return result;
  const auto start=Clock::now(); result.passive=global_menu_enabled();
  auto finish=[&](const std::string& why) {
    result.reason=why; result.seconds=elapsed(start);
    if (!settings.quiet)
      std::cout << "[conic-private-rank] matched=" << result.matched
                << " delivery=" << (result.passive ? "passive" : "static")
                << " worker_radial_added=" << result.worker_radial_added
                << " radial_solves=" << result.worker_radial_solves
                << " radial_iterations=" << result.worker_radial_iterations
                << " radial_seconds=" << result.radial_seconds
                << " profit_floor=" << result.profit_floor
                << " worker_prepared=" << result.worker_prepared
                << " worker_base=" << result.worker_base << " worker_rank=" << result.worker_rank
                << " rank_found=" << result.rank_found << " payload_rows=" << result.payload_rows
                << " main_added=" << result.added << " registered=" << result.registered
                << " selectors=" << result.selectors << " probes=" << result.probes
                << " conic_iterations=" << result.worker_conic_iterations
                << " seconds=" << result.seconds << " reason=" << why << '\n';
    return result;
  };
  if (!settings.slack_assisted || !settings.slack_rank_three)
    return finish("private rank requires active slack and common-resource rank children");
  if (std::getenv("HBS_RADIAL_POLICY_BOUND") && !radial_policy_bound::enabled())
    return finish("private radial companion explicitly disabled");
  if (!ieee() || !std::isfinite(settings.time_limit) || settings.time_limit<=0 ||
      !std::isfinite(settings.probe_time_limit) || settings.probe_time_limit<=0 ||
      std::isnan(wall_cap) || wall_cap<=0 || settings.max_rounds<=0 || settings.max_rounds>3 ||
      settings.max_cuts<=1 || settings.max_selectors<=0 || settings.max_simplex_iterations<=0)
    return finish("no valid private rank shared allowance");
  if (target.getOptions().threads!=1 || target.getOptions().user_objective_scale!=0 ||
      target.getOptions().user_bound_scale!=0)
    return finish("private rank requires threads=1 and unscaled main model");
  const double allowance=std::min({5.,settings.time_limit,wall_cap});
  auto remaining=[&]() { return allowance-elapsed(start); };
  if (!radial_policy_bound::enabled_for(raw,true,true))
    return finish("private rank requires strict high-resource multi-budget packing");
  if (!(remaining()>0)) return finish("private rank deadline before clone");
  try {
    Highs worker;
    check(worker.passOptions(target.getOptions()),"private rank clone options");
    check(worker.setOptionValue("output_flag",false),"private rank clone quiet option");
    check(worker.passModel(target.getModel()),"private rank worker model");
    if (worker.getGlobalCutMenuRegistration())
      return finish("private rank clone unexpectedly inherited an owner menu");
    const int original_rows=worker.getNumRow(), original_columns=worker.getNumCol();
    if (!(remaining()>0)) return finish("private rank deadline before radial proof");
    radial_policy_bound::Settings radial;
    radial.activation_override=radial.activate=true;
    radial.automatic_companion=true; radial.automatic_exact=false;
    radial.deferred_delivery=false; radial.quiet=true;
    radial.time_limit=remaining();
    const auto proof=radial_policy_bound::add_root_bound(worker,raw,remaining(),radial);
    result.worker_radial_added=proof.added; result.worker_radial_solves=proof.lp_solves;
    result.worker_radial_iterations=proof.simplex_iterations; result.radial_seconds=proof.seconds;
    result.profit_floor=proof.lower_bound;
    if (!proof.valid || !std::isfinite(proof.lower_bound) || !(proof.lower_bound>0))
      return finish("private rank radial proof refused: "+proof.reason);
    result.matched=true;
    if (worker.getNumCol()!=original_columns || worker.getNumRow()!=original_rows+proof.added || proof.queued)
      return finish("private rank worker radial row/prefix provenance refused");
    const int first=worker.getNumRow();
    if (!(remaining()>0)) return finish("private rank deadline before conic preparation");
    Settings work=settings; work.private_rank=false; work.quiet=true;
    work.activation_override=work.activate=true;
    work.certified_profit_floor=proof.lower_bound;
    work.time_limit=remaining();
    const auto prepared=add_root_cuts(worker,raw,remaining(),work);
    result.worker_prepared=prepared.added; result.worker_rank=prepared.slack_rank_added;
    result.worker_base=prepared.added-prepared.slack_rank_added;
    result.selectors=prepared.selector_solves; result.probes=prepared.probes;
    result.worker_conic_iterations=prepared.simplex_iterations;
    if (!prepared.matched || prepared.slack_rank_added!=1)
      return finish("private rank found no publishable final rank: "+prepared.reason);
    result.rank_found=true;
    if (!(remaining()>0)) return finish("private rank deadline before final publication");
    std::string reason;
    if (!publish_final_private_rank(target,worker,raw,first,prepared,result.passive,reason,remaining()))
      return finish(reason);
    result.payload_rows=1;
    if (result.passive) result.registered=1; else result.added=1;
    return finish(reason);
  } catch (const std::exception& e) { return finish(e.what()); }
}

}  // namespace highs::bilevel::core::conic_exchange_cuts
