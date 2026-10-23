#include <bilevel/core/packing_strategy_cuts.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <set>

#include <bilevel/core/det_effort.hpp>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/ll_row_view.hpp>

namespace highs::bilevel::core::packing_strategy_cuts {
namespace {
bool finite_bound(double value) {
  return std::isfinite(value) && std::abs(value) < kLpInfiniteBound;
}

double quotient_down(double numerator, double denominator) {
  double q = numerator / denominator;
  if (!finite_bound(q)) return -1.;
  while ((long double)q * denominator > numerator)
    q = std::nextafter(q, 0.);
  return q;
}

double quotient_up(double numerator, double denominator) {
  double q = numerator / denominator;
  if (!finite_bound(q)) return -1.;
  while ((long double)q * denominator < numerator)
    q = std::nextafter(q, std::numeric_limits<double>::infinity());
  return q;
}

PackingCut rounded_cut(const PackingStructure& s,
                       const std::map<int, long double>& coefficient,
                       long double rhs) {
  PackingCut cut;
  long double error = 0., scale = std::max(1.L, std::abs(rhs));
  for (const auto& entry : coefficient) {
    const int col = entry.first;
    const double value = (double)entry.second;
    if (!std::isfinite(value)) return cut;
    double upper = 1.;
    auto found = std::find(s.follower_col.begin(), s.follower_col.end(), col);
    if (found != s.follower_col.end())
      upper = s.selected_upper[found - s.follower_col.begin()];
    // Every used leader is a checked [0,1] gate partner; every follower
    // is nonnegative with a finite genuine bound or a genuine gate cap.
    const long double radius = std::max(1., upper);
    error += std::abs((long double)value - entry.second) * radius;
    scale += std::abs(entry.second) * radius;
    if (value != 0.) {
      cut.index.push_back(col);
      cut.value.push_back(value);
    }
  }
  // Weaken a >= row. Long-double accumulation plus an outward numerical
  // allowance avoids strengthening a valid policy through coefficient casts.
  cut.rhs = std::nextafter((double)(rhs - error - 1e-10L * scale),
                          -std::numeric_limits<double>::infinity());
  cut.valid = std::isfinite(cut.rhs) && !cut.index.empty();
  return cut;
}

void remove_small_coefficients(const PackingStructure& s, PackingCut& cut,
                               double threshold) {
  std::vector<int> index;
  std::vector<double> value;
  long double compensation = 0.;
  for (std::size_t p = 0; p < cut.index.size(); ++p) {
    if (std::abs(cut.value[p]) > threshold) {
      index.push_back(cut.index[p]); value.push_back(cut.value[p]);
      continue;
    }
    // All used columns are nonnegative. Dropping c*z from a >= row costs
    // max(c*z): c*upper for c>0 and zero for c<0.
    if (cut.value[p] > 0.) {
      double upper = 1.;
      auto found = std::find(s.follower_col.begin(), s.follower_col.end(), cut.index[p]);
      if (found != s.follower_col.end())
        upper = s.selected_upper[found - s.follower_col.begin()];
      compensation += (long double)cut.value[p] * upper;
    }
  }
  cut.index.swap(index); cut.value.swap(value);
  cut.rhs = std::nextafter((double)((long double)cut.rhs - compensation),
                          -std::numeric_limits<double>::infinity());
  cut.valid = cut.valid && !cut.index.empty() && std::isfinite(cut.rhs);
}

LpModel policy_model(const PackingStructure& s) {
  const int n = (int)s.follower_col.size();
  LpModel model;
  model.num_col = n;
  model.num_row = (int)s.resources.size();
  model.col_cost.assign(n, 0.);
  model.col_lower.assign(n, 0.);
  model.col_upper = s.policy_upper;
  model.row_lower.assign(model.num_row, -kLpInf);
  model.row_upper.resize(model.num_row);
  std::vector<std::vector<std::pair<int, double>>> columns(n);
  for (int r = 0; r < model.num_row; ++r) {
    double scale = 0.;
    for (const auto& e : s.resources[r].entries) scale = std::max(scale, e.second);
    if (!(scale > 0.)) scale = 1.;
    model.row_upper[r] = s.resources[r].rhs / scale;
    for (const auto& e : s.resources[r].entries)
      columns[e.first].push_back({r, e.second / scale});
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

using ResourceWeights = std::vector<std::vector<double>>;

ResourceWeights resource_weights(const PackingStructure& s) {
  ResourceWeights w(s.resources.size(),
                    std::vector<double>(s.follower_col.size(), 0.));
  for (std::size_t r = 0; r < s.resources.size(); ++r)
    for (const auto& e : s.resources[r].entries) w[r][e.first] = e.second;
  return w;
}

// Keep the same conservative admission used by individual precedence cuts.
// The proposed exchange is step*e_i-e_j; every genuine resource must accept it.
bool strict_exchange(const PackingStructure& s, const ResourceWeights& w,
                     int i, int j) {
  long double rho = std::numeric_limits<long double>::infinity();
  for (std::size_t r = 0; r < w.size(); ++r)
    if (w[r][i] > 0.) rho = std::min(rho, (long double)w[r][j] / w[r][i]);
  if (!std::isfinite(rho)) rho = 1. + (long double)s.profit[j] / s.profit[i];
  const double step = std::nextafter((double)rho, 0.);
  if (!(step > 0.) || !std::isfinite(step)) return false;
  bool resource_safe = true;
  for (std::size_t r = 0; r < w.size(); ++r)
    resource_safe = resource_safe && (long double)w[r][i] * step <= w[r][j];
  const long double improvement = (long double)s.profit[i] * step - s.profit[j];
  return resource_safe && improvement > 1e-10L *
      std::max({1.L, std::abs((long double)s.profit[i] * step),
                     std::abs((long double)s.profit[j])});
}

std::vector<std::vector<int>> strict_donor_sets(const PackingStructure& s) {
  const int n = (int)s.follower_col.size();
  const auto w = resource_weights(s);
  std::vector<std::vector<int>> donors(n);
  long long scanned = 0;
  for (int i = 0; i < n && scanned < 2000000; ++i) {
    if (!s.precedence_cap[i] || !(s.profit[i] > 0.)) continue;
    for (int j = 0; j < n && scanned < 2000000; ++j) {
      if (i == j) continue;
      ++scanned;
      if (strict_exchange(s, w, i, j)) donors[i].push_back(j);
    }
  }
  return donors;
}

std::vector<PackingCut> aggregate_from_donors(
    const PackingStructure& s, const std::vector<std::vector<int>>& donors,
    const std::vector<double>& point, int max_cuts,
    const std::set<std::pair<int, int>>* excluded) {
  const int n = (int)s.follower_col.size();
  std::vector<PackingCut> cuts;
  for (int i = 0; i < n; ++i) {
    if (donors[i].empty()) continue;
    std::vector<char> is_donor(n, 0);
    for (int j : donors[i]) is_donor[j] = 1;
    for (int r = 0; r < (int)s.resources.size(); ++r) {
      if (excluded && excluded->count({i, r})) continue;
      const auto& row = s.resources[r];
      long double receiver_weight = 0., donor_activity = 0.;
      bool has_weight = false;
      for (const auto& e : row.entries) {
        if (e.first == i) receiver_weight = e.second;
        if (is_donor[e.first] && e.second > 0.) {
          donor_activity += (long double)e.second * point[s.follower_col[e.first]];
          has_weight = true;
        }
      }
      if (!has_weight) continue;
      // Let t_i=x_g+a_i*y_i/b_i. The common disjunction is t_i=1
      // or every certified donor is zero. The clamped resource coefficient
      // gives D+min(W_ri,b_r/u_i)*y_i <= b_r*t_i, hence this >= row.
      const long double receiver = std::max(0.L,
          (long double)row.rhs * s.cap_follower[i] / s.cap_rhs[i] - receiver_weight);
      long double scale = std::max((long double)row.rhs, receiver);
      for (const auto& e : row.entries)
        if (is_donor[e.first]) scale = std::max(scale, (long double)e.second);
      if (!(scale > 0.) || !std::isfinite(scale)) continue;
      const long double partner = s.partner_col[i] < 0 ? 0. : point[s.partner_col[i]];
      const long double violation = donor_activity - (long double)row.rhs * partner
          - receiver * point[s.follower_col[i]];
      if (violation / scale <= 1e-7L) continue;
      std::map<int, long double> coefficient;
      if (s.partner_col[i] >= 0) coefficient[s.partner_col[i]] += row.rhs / scale;
      coefficient[s.follower_col[i]] += receiver / scale;
      for (const auto& e : row.entries)
        if (is_donor[e.first]) coefficient[s.follower_col[e.first]] -= e.second / scale;
      auto cut = rounded_cut(s, coefficient, 0.);
      cut.first = i;
      cut.resource = r;
      if (cut.valid && cut.violation(point) > 1e-7) cuts.push_back(std::move(cut));
    }
  }
  std::stable_sort(cuts.begin(), cuts.end(), [&](const PackingCut& a, const PackingCut& b) {
    return a.violation(point) > b.violation(point);
  });
  if ((int)cuts.size() > max_cuts) cuts.resize(max_cuts);
  return cuts;
}
}  // namespace

double PackingCut::violation(const std::vector<double>& point) const {
  long double activity = 0.;
  for (std::size_t p = 0; p < index.size(); ++p) {
    if (index[p] < 0 || index[p] >= (int)point.size()) return -kHighsInf;
    activity += (long double)value[p] * point[index[p]];
  }
  return (double)((long double)rhs - activity);
}

PackingStructure detect(const util::InstanceData& raw) {
  PackingStructure s;
  auto refuse = [&](const char* reason) { s.reason = reason; return s; };
  const int nx = raw.ul_num_primal_vars, n = raw.ll_num_primal_vars;
  s.num_primal = raw.num_primal_vars;
  if (nx < 0 || n <= 0 || nx + n != raw.num_primal_vars ||
      raw.primal_vars.size() != raw.num_primal_vars ||
      raw.Hl.num_nonzeros() || raw.Gl.num_nonzeros())
    return refuse("unsupported dimensions/quadratic follower");
  s.profit.assign(n, 0.);
  s.partner_col.assign(n, -1);
  s.cap_follower.assign(n, 1.);
  s.cap_rhs.assign(n, 0.);
  s.precedence_cap.assign(n, 1);
  for (int i = 0; i < n; ++i) {
    const int col = nx + i;
    s.follower_col.push_back(col);
    const double ub = raw.primal_vars.ub(col);
    if (raw.primal_vars.lb(col) != 0. || !(ub > 0.))
      return refuse("follower needs genuine zero lower and positive upper bounds");
    s.policy_upper.push_back(ub);
    s.selected_upper.push_back(ub);
    s.cap_rhs[i] = ub;
  }
  for (int p = 0; p < raw.dl.num_nonzeros(); ++p) {
    const int col = raw.dl.index(p);
    if (col < nx || col >= nx + n || !std::isfinite(raw.dl.value(p)))
      return refuse("invalid follower objective index/coefficient");
    s.profit[col - nx] += raw.dl.value(p);
  }
  bool positive = false;
  for (double p : s.profit) {
    if (!std::isfinite(p) || p < 0.) return refuse("requires nonnegative packing profits");
    positive = positive || p > 0.;
  }
  if (!positive) return refuse("zero packing objective");
  const auto view = util::build_ll_row_view(raw);
  int gates = 0;
  for (int r = 0; r < raw.ll_num_primal_constraints; ++r) {
    const int global_row = raw.ul_num_primal_constraints + r;
    if (global_row < 0 || global_row >= (int)raw.constraint_sense.size() ||
        raw.constraint_sense[global_row] != '<')
      return refuse("packing detector refuses follower equalities/other senses");
    std::map<int, double> c, d;
    for (const auto& e : view.C[r]) c[e.first] += e.second;
    for (const auto& e : view.D[r]) d[e.first] += e.second;
    for (auto it = c.begin(); it != c.end();) {
      if (it->second == 0.) it = c.erase(it); else ++it;
    }
    for (auto it = d.begin(); it != d.end();) {
      if (it->second == 0.) it = d.erase(it); else ++it;
    }
    const double rhs = view.rhs[r];
    if (!std::isfinite(rhs)) return refuse("nonfinite packing RHS");
    for (const auto& e : d)
      if (e.first < nx || e.first >= nx + n || !std::isfinite(e.second))
        return refuse("invalid packing follower column");
    if (!c.empty()) {
      if (c.size() != 1 || d.size() != 1 || c.begin()->first < 0 ||
          c.begin()->first >= nx || !(d.begin()->second > 0.) ||
          !(rhs > 0.) || c.begin()->second != rhs)
        return refuse("coupling row is not an exact single-item interdiction gate");
      const int i = d.begin()->first - nx, partner = c.begin()->first;
      if (s.partner_col[i] != -1 || raw.primal_vars.lb(partner) < 0. ||
          raw.primal_vars.ub(partner) > 1. ||
          !std::isfinite(raw.primal_vars.lb(partner)) ||
          !std::isfinite(raw.primal_vars.ub(partner)))
        return refuse("duplicate gate or partner outside genuine [0,1] box");
      const double a = d.begin()->second;
      const double down = quotient_down(rhs, a), up = quotient_up(rhs, a);
      if (!(down > 0.) || !(up > 0.)) return refuse("gate capacity quotient unsupported");
      s.partner_col[i] = partner;
      s.cap_follower[i] = a;
      s.cap_rhs[i] = rhs;
      s.precedence_cap[i] = (long double)raw.primal_vars.ub(nx + i) * a >= rhs;
      s.policy_upper[i] = std::min(s.policy_upper[i], down);
      s.selected_upper[i] = std::min(s.selected_upper[i], up);
      ++gates;
      continue;
    }
    bool nonnegative = true, nonpositive = true;
    for (const auto& e : d) {
      nonnegative = nonnegative && e.second >= 0.;
      nonpositive = nonpositive && e.second <= 0.;
    }
    if (rhs >= 0. && nonpositive) continue;  // redundant under y >= 0
    if (rhs < 0. || !nonnegative)
      return refuse("follower row is not downward-monotone nonnegative packing");
    PackingRow row;
    row.rhs = rhs;
    for (const auto& e : d) row.entries.push_back({e.first - nx, e.second});
    s.resources.push_back(std::move(row));
  }
  if (!gates) return refuse("no genuine interdiction gates");
  for (int i = 0; i < n; ++i)
    if (!finite_bound(s.policy_upper[i]) || !finite_bound(s.selected_upper[i]) ||
        !(s.policy_upper[i] > 0.))
      return refuse("missing finite original packing capacity");
  s.ok = true;
  s.reason = "gated nonnegative packing follower";
  return s;
}

bool repair_policy(const PackingStructure& s, std::vector<double>& q) {
  if (!s.ok || q.size() != s.follower_col.size()) return false;
  for (std::size_t i = 0; i < q.size(); ++i) {
    if (!std::isfinite(q[i])) return false;
    q[i] = std::max(0., std::min(q[i], s.policy_upper[i]));
  }
  for (const auto& row : s.resources)
    if (row.rhs == 0.)
      for (const auto& e : row.entries) if (e.second > 0.) q[e.first] = 0.;
  long double factor = 1.;
  for (const auto& row : s.resources) {
    long double activity = 0.;
    for (const auto& e : row.entries) activity += (long double)e.second * q[e.first];
    if (activity > 0.) factor = std::min(factor, (long double)row.rhs / activity);
  }
  // A small uniform downward adjustment preserves all packing and cap rows.
  const double down = std::nextafter((double)std::min(1.L, factor) * (1. - 1e-12), 0.);
  for (double& value : q) value *= down;
  for (const auto& row : s.resources) {
    long double activity = 0.;
    for (const auto& e : row.entries) activity += (long double)e.second * q[e.first];
    if (activity > row.rhs) return false;
  }
  for (std::size_t i = 0; i < q.size(); ++i)
    if (q[i] < 0. || q[i] > s.policy_upper[i]) return false;
  return true;
}

PackingCut policy_cut(const PackingStructure& s, const std::vector<double>& input) {
  std::vector<double> q = input;
  if (!repair_policy(s, q)) return {};
  std::map<int, long double> coefficient;
  long double rhs = 0.;
  for (std::size_t i = 0; i < q.size(); ++i) {
    coefficient[s.follower_col[i]] += s.profit[i];
    const long double weight = (long double)s.profit[i] * q[i];
    rhs += weight;
    if (s.partner_col[i] >= 0) coefficient[s.partner_col[i]] += weight;
  }
  return rounded_cut(s, coefficient, rhs);
}

std::vector<PackingCut> precedence_cuts(const PackingStructure& s,
                                      const std::vector<double>& point,
                                      int max_cuts,
                                      const std::set<std::pair<int, int>>* excluded) {
  if (!s.ok || (int)point.size() < s.num_primal || max_cuts <= 0) return {};
  const int n = (int)s.follower_col.size();
  const auto w = resource_weights(s);
  std::vector<PackingCut> cuts;
  // Bound the diagnostic prototype's pair scan independently of model size.
  long long scanned = 0;
  for (int i = 0; i < n && scanned < 2000000; ++i) {
    if (!s.precedence_cap[i] || !(s.profit[i] > 0.)) continue;
    for (int j = 0; j < n && scanned < 2000000; ++j) {
      if (i == j || (excluded && excluded->count({i, j}))) continue;
      ++scanned;
      const long double partner = s.partner_col[i] < 0 ? 0. : point[s.partner_col[i]];
      const long double deficit = (long double)point[s.follower_col[j]] / s.selected_upper[j]
          - partner - (long double)s.cap_follower[i] * point[s.follower_col[i]] / s.cap_rhs[i];
      if (deficit <= 1e-7) continue;
      if (!strict_exchange(s, w, i, j)) continue;
      std::map<int, long double> coefficient;
      coefficient[s.follower_col[i]] += (long double)s.cap_follower[i] / s.cap_rhs[i];
      coefficient[s.follower_col[j]] -= 1.L / s.selected_upper[j];
      if (s.partner_col[i] >= 0) coefficient[s.partner_col[i]] += 1.;
      auto cut = rounded_cut(s, coefficient, 0.);
      cut.first = i; cut.second = j;
      if (cut.valid && cut.violation(point) > 1e-7) cuts.push_back(std::move(cut));
    }
  }
  std::stable_sort(cuts.begin(), cuts.end(), [&](const PackingCut& a, const PackingCut& b) {
    return a.violation(point) > b.violation(point);
  });
  if ((int)cuts.size() > max_cuts) cuts.resize(max_cuts);
  return cuts;
}

std::vector<PackingCut> aggregate_cuts(const PackingStructure& s,
                                     const std::vector<double>& point,
                                     int max_cuts,
                                     const std::set<std::pair<int, int>>* excluded) {
  if (!s.ok || (int)point.size() < s.num_primal || max_cuts <= 0) return {};
  return aggregate_from_donors(s, strict_donor_sets(s), point, max_cuts, excluded);
}

int add_root_cuts(Highs& target, Highs& hpr, const util::InstanceData& raw,
                  double time_cap, int threads, double wall_cap) {
  const bool policies = util::hbs_env_on("HBS_PACKING_STRATEGY_CUTS", false);
  const bool precedence = util::hbs_env_on("HBS_PACKING_PRECEDENCE", false);
  const bool aggregate = util::hbs_env_on("HBS_PACKING_AGGREGATE", false);
  if (!policies && !precedence && !aggregate) return 0;
  const auto started = std::chrono::steady_clock::now();
  const bool verbose = util::hbs_verbose();
  auto s = detect(raw);
  auto refuse = [&](const std::string& reason) {
    if (verbose) std::cout << "[packing-cuts] refused: " << reason << "\n";
    return 0;
  };
  if (!s.ok) return refuse(s.reason);
  if (hpr.getLp().num_col_ != raw.num_primal_vars ||
      target.getLp().num_col_ < raw.num_primal_vars || util::hgs_num_qnzs(hpr))
    return refuse("unsupported target/HPR layout or quadratic objective");
  if (!(time_cap > 0.) || !(wall_cap > 0.)) return refuse("no root cut budget");
  auto settings = util::aux_lp_settings(threads, true);
  settings.primal_feasibility_tolerance = 1e-9;
  settings.dual_feasibility_tolerance = 1e-9;
  const auto backend = util::aux_lp_backend(target);
  auto kel = util::make_aux_lp(backend, settings);
  auto sep = policies ? util::make_aux_lp(backend, settings) : nullptr;
  HighsLp closure = target.getLp();
  closure.integrality_.clear();
  // A continuous KKT copy must also lose native complementarity/MIP routing.
  closure.bilevel_.clear();
  if (!kel || util::aux_lp_load(*kel, std::move(closure)) != LpReturn::kOk ||
      (policies && (!sep || sep->loadModel(policy_model(s)) != LpReturn::kOk)))
    return refuse("auxiliary LP construction failed");
  const int n = (int)s.follower_col.size();
  const auto aggregate_donors = aggregate ? strict_donor_sets(s) :
      std::vector<std::vector<int>>();
  int added = 0, policy_added = 0, pair_added = 0, aggregate_added = 0;
  int attempts = 0, rejected = 0;
  double first_bound = 0., last_bound = 0., work = 0.;
  bool have_bound = false;
  std::string stop = "round limit";
  const bool deterministic = det_effort();
  const double work_cap = time_cap * det_ticks_per_sec();
  auto elapsed = [&]() { return std::chrono::duration<double>(
      std::chrono::steady_clock::now() - started).count(); };
  auto solve = [&](LpSolverInterface& lp, const char* site) {
    const double left = std::min(wall_cap - elapsed(), deterministic ? wall_cap : time_cap - elapsed());
    if (!(left > 0.) || (deterministic && work >= work_cap)) { stop = "budget"; return false; }
    LpSolveRequest request;
    request.time_limit = left;
    if (deterministic) request.work_limit = std::max(0., work_cap - work);
    LpSolveResult result;
    lp.solve(request, result);
    work += result.work;
    if (util::aux_lp_exit_code(lp, result, site) != MIPSolverExitCode::OPTIMAL) {
      stop = "auxiliary LP not optimal";
      return false;
    }
    return true;
  };
  double small_matrix_value = 1e-9;
  target.getOptionValue("small_matrix_value", small_matrix_value);
  small_matrix_value = std::max(1e-9, small_matrix_value) * (1. + 1e-12);
  std::set<std::pair<int, int>> used_pairs;
  std::set<std::pair<int, int>> used_aggregates;
  for (int round = 0; round < 32; ++round) {
    if (!solve(*kel, "packing-cuts closure")) break;
    last_bound = kel->objectiveValue();
    if (!have_bound) { first_bound = last_bound; have_bound = true; }
    std::vector<double> point(raw.num_primal_vars);
    for (int j = 0; j < raw.num_primal_vars; ++j) point[j] = util::aux_lp_x(*kel, j);
    std::vector<PackingCut> proposed;
    if (policies) {
      std::vector<double> costs(n);
      double profit_scale = *std::max_element(s.profit.begin(), s.profit.end());
      for (int i = 0; i < n; ++i) {
        const double x = s.partner_col[i] < 0 ? 0. :
            std::max(0., std::min(1., point[s.partner_col[i]]));
        costs[i] = -s.profit[i] / profit_scale * (1. - x);
      }
      util::aux_lp_set_costs(*sep, costs);
      ++attempts;
      if (!solve(*sep, "packing-cuts policy")) break;
      std::vector<double> q(n);
      for (int i = 0; i < n; ++i) q[i] = util::aux_lp_x(*sep, i);
      auto cut = policy_cut(s, q);
      if (cut.valid) proposed.push_back(std::move(cut)); else ++rejected;
    }
    if (precedence) {
      auto pairs = precedence_cuts(s, point, 32, &used_pairs);
      for (auto& cut : pairs) proposed.push_back(std::move(cut));
    }
    if (aggregate) {
      auto aggregates = aggregate_from_donors(s, aggregate_donors, point, 32,
                                             &used_aggregates);
      for (auto& cut : aggregates) proposed.push_back(std::move(cut));
    }
    bool any = false;
    for (auto& cut : proposed) {
      remove_small_coefficients(s, cut, small_matrix_value);
      double scale = std::max(1., std::abs(cut.rhs));
      for (double v : cut.value) scale = std::max(scale, std::abs(v));
      if (!cut.valid || cut.violation(point) <= 1e-7 * scale) continue;
      util::aux_lp_add_constr(*kel, (int)cut.index.size(), cut.index.data(), cut.value.data(),
                              util::hgs_greater_equal(), cut.rhs);
      util::hgs_add_constr(target, (int)cut.index.size(), cut.index, cut.value,
                           util::hgs_greater_equal(), cut.rhs,
                           "packing_cut_" + std::to_string(added));
      ++added;
      if (cut.resource >= 0) {
        ++aggregate_added;
        used_aggregates.insert({cut.first, cut.resource});
      }
      else if (cut.first < 0) ++policy_added;
      else {
        ++pair_added;
        used_pairs.insert({cut.first, cut.second});
      }
      any = true;
    }
    if (!any) { stop = "no violated policy/precedence/aggregate cut"; break; }
  }
  if (added) util::hgs_update(target);
  std::cout << "[packing-cuts] items=" << n << " resources=" << s.resources.size()
              << " attempts=" << attempts << " added=" << added
              << " policies=" << policy_added << " precedence=" << pair_added
              << " aggregate=" << aggregate_added
              << " rejected=" << rejected << " bound=" << first_bound << "->" << last_bound
              << " work=" << work << " seconds=" << elapsed() << " stop=" << stop << "\n";
  return added;
}
}  // namespace highs::bilevel::core::packing_strategy_cuts
