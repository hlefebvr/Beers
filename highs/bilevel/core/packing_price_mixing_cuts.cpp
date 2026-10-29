#include <bilevel/core/packing_price_mixing_cuts.h>

#include <Highs.h>
#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include "mip/HighsAuxiliarySolve.h"
#include "mip/HighsMipHeuristicHook.h"

namespace highs::bilevel::core::packing_price_mixing_cuts {
namespace {
using Data = vector_price_bound::Data;
using Clock = std::chrono::steady_clock;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double ldinf = std::numeric_limits<long double>::infinity();
long double lo(long double x) { return std::nextafter(x, -ldinf); }
long double hi(long double x) { return std::nextafter(x, ldinf); }
double down(long double x) { return std::nextafter(static_cast<double>(x), -inf); }
bool finite(double x) { return std::isfinite(x) && std::abs(x) < kHighsInf; }
bool ieee() {
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::numeric_limits<double>::is_iec559 &&
      std::numeric_limits<long double>::is_iec559 && std::fegetround() == FE_TONEAREST;
#endif
}
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now()-start).count();
}
void check(HighsStatus status, const char* site) {
  if (status == HighsStatus::kError) throw std::runtime_error(site);
}
bool validate(const Data& data, const Settings& o, std::string& why) {
  const int n = data.item_count;
  if (n <= 0 || n > o.max_items || data.p.size() != size_t(n) ||
      data.follower_rows.empty() || data.follower_rows.size() != data.b.size() ||
      data.follower_rows.size() > size_t(std::max(0,o.max_resources))) {
    why = "price mixing data size/dimension allowance refused"; return false;
  }
  for (double p : data.p) if (!finite(p) || p <= 0) {
    why = "price mixing requires finite positive profits"; return false;
  }
  for (size_t s = 0; s < data.follower_rows.size(); ++s) {
    if (!finite(data.b[s]) || data.b[s] <= 0) {
      why = "price mixing requires finite positive capacities"; return false;
    }
    int previous = -1;
    for (const auto& e : data.follower_rows[s]) {
      if (e.column <= previous || e.column >= n || !finite(e.value) || e.value < 0) {
        why = "price mixing resource coordinates/signs refused"; return false;
      }
      previous = e.column;
    }
  }
  return true;
}
bool same(const util::SparseVector& a, const util::SparseVector& b) {
  std::vector<std::pair<int,double>> aa, bb;
  for (int k = 0; k < a.num_nonzeros(); ++k) aa.emplace_back(a.index(k),a.value(k));
  for (int k = 0; k < b.num_nonzeros(); ++k) bb.emplace_back(b.index(k),b.value(k));
  std::sort(aa.begin(),aa.end()); std::sort(bb.begin(),bb.end()); return aa == bb;
}
bool same(const util::SparseMatrix& a, const util::SparseMatrix& b) {
  std::vector<std::tuple<int,int,double>> aa, bb;
  for (int k = 0; k < a.num_nonzeros(); ++k) aa.emplace_back(a.row(k),a.col(k),a.value(k));
  for (int k = 0; k < b.num_nonzeros(); ++k) bb.emplace_back(b.row(k),b.col(k),b.value(k));
  std::sort(aa.begin(),aa.end()); std::sort(bb.begin(),bb.end()); return aa == bb;
}
bool zero_dual(const HighsLp& lp, int col) {
  return lp.col_lower_[col] == 0 && lp.col_upper_[col] == 0;
}
bool bound_pair(const HighsLp& lp, int primal, int dual, bool upper, double bound) {
  if (zero_dual(lp,dual) || lp.col_lower_[primal] == lp.col_upper_[primal]) return true;
  for (const auto& p : lp.bilevel_.pairs)
    if (p.first == primal && p.second == dual && p.at_upper == upper && p.bound_val == bound)
      return true;
  return false;
}
bool row_pair(const HighsLp& lp, int row, int dual) {
  if (zero_dual(lp,dual) || lp.row_lower_[row] == lp.row_upper_[row]) return true;
  for (const auto& p : lp.bilevel_.row_pairs)
    if (p.first == row && p.second == dual && p.at_upper && p.bound_val == lp.row_upper_[row])
      return true;
  return false;
}
// Binding is intentionally strict. The inequality uses actual dual columns,
// so a raw packing match alone cannot establish its KKT proof.
bool bind_kkt(const Highs& target, const util::InstanceData& raw,
          const util::InstanceData& built, int first, const Data& data,
          std::vector<int>& resource_cols, std::string& why) {
  auto refuse = [&](const char* reason) { why=reason; return false; };
  const auto& lp = target.getLp(); const auto& opts = target.getOptions();
  const int n = data.item_count, nx = raw.ul_num_primal_vars;
  if (first != raw.num_primal_vars || raw.num_primal_vars != 2*n || nx != n ||
      built.num_primal_vars != raw.num_primal_vars || built.primal_vars.size() != raw.primal_vars.size() ||
      built.ul_num_primal_constraints != raw.ul_num_primal_constraints ||
      built.ll_num_primal_constraints != raw.ll_num_primal_constraints ||
      built.num_primal_constraints != raw.num_primal_constraints ||
      built.constraint_sense != raw.constraint_sense ||
      lp.num_col_ < first+built.num_ll_duals() ||
      lp.num_row_ < built.num_primal_constraints+n ||
      data.follower_row.size() != data.follower_rows.size() ||
      data.cap_row.size() != size_t(n) || data.leader_column.size() != size_t(n))
    return refuse("price mixing original KKT dimensions/row layout refused");
  if (!same(raw.C,built.C) || !same(raw.D,built.D) || !same(raw.b,built.b) ||
      !same(raw.dl,built.dl) || !same(raw.A,built.A) || !same(raw.B,built.B) ||
      !same(raw.a,built.a) || !same(raw.du,built.du) || !same(raw.cu,built.cu) ||
      !same(raw.cl,built.cl) || built.ul_obj_const != raw.ul_obj_const ||
      built.Gl.num_nonzeros() || built.Hl.num_nonzeros() || built.Gu.num_nonzeros() || built.Hu.num_nonzeros())
    return refuse("price mixing raw/built coefficients or objective changed");
  if (lp.sense_ != ObjSense::kMinimize || lp.offset_ != 0 ||
      opts.user_objective_scale != 0 || opts.user_bound_scale != 0 || util::hgs_num_qnzs(target))
    return refuse("price mixing requires unscaled zero-offset linear minimization");
  for (int j = 0; j < lp.num_col_; ++j) {
    const double expected = j >= nx && j < first ? data.p[j-nx] : 0.;
    if (lp.col_cost_[j] != expected) return refuse("price mixing target objective differs from follower profit");
    if (!lp.integrality_.empty() && (lp.integrality_.size() != size_t(lp.num_col_) ||
        lp.integrality_[j] != HighsVarType::kContinuous))
      return refuse("price mixing requires continuous target KKT columns");
  }
  for (int j = 0; j < first; ++j) {
    if (lp.col_names_.size() <= size_t(j) || lp.col_names_[j] != raw.primal_vars.name(j) ||
        built.primal_vars.name(j) != raw.primal_vars.name(j))
      return refuse("price mixing original primal name/index guard failed");
    if (!lp.integrality_.empty() && (lp.integrality_.size() != size_t(lp.num_col_) ||
        lp.integrality_[j] != HighsVarType::kContinuous))
      return refuse("price mixing requires continuous target primal columns");
    if (j < nx && (built.primal_vars.lb(j) != raw.primal_vars.lb(j) ||
        built.primal_vars.ub(j) != raw.primal_vars.ub(j) ||
        lp.col_lower_[j] != raw.primal_vars.lb(j) || lp.col_upper_[j] != raw.primal_vars.ub(j)))
      return refuse("price mixing upper seed requires unchanged original leader boxes");
    if (j >= nx && (built.primal_vars.lb(j) != 0 || lp.col_lower_[j] != 0 ||
        lp.col_upper_[j] != built.primal_vars.ub(j)))
      return refuse("price mixing requires actual zero follower lower bounds and built upper boxes");
  }
  const int m = built.ll_num_primal_constraints;
  for (int r = 0; r < m; ++r) {
    const int col = first+r, row = built.ul_num_primal_constraints+r;
    if (lp.col_lower_[col] < 0 || !std::isfinite(lp.col_lower_[col]) ||
        lp.col_names_.size() <= size_t(col) ||
        lp.col_names_[col] != "lambda_"+std::to_string(row))
      return refuse("price mixing follower row dual sign/name guard failed");
    if (!row_pair(lp,row,col)) return refuse("price mixing missing actual follower-row complementarity");
  }
  std::vector<int> lb(n,-1), ub(n,-1);
  if (built.ll_num_var_with_lb != int(built.ll_var_with_lb_idxs.size()) ||
      built.ll_num_var_with_ub != int(built.ll_var_with_ub_idxs.size()))
    return refuse("price mixing bound-dual position table differs");
  for (int side = 0; side < 2; ++side) {
    const auto& vars = side ? built.ll_var_with_ub_idxs : built.ll_var_with_lb_idxs;
    for (int pos = 0; pos < int(vars.size()); ++pos) {
      const int y=vars[pos], col=first+(side ? built.ub_dual_pos(pos) : built.lb_dual_pos(pos));
      if (y < nx || y >= first || (side ? ub[y-nx] : lb[y-nx]) >= 0 ||
          lp.col_lower_[col] < 0 || !std::isfinite(lp.col_lower_[col]))
        return refuse("price mixing bound-dual sign/index guard failed");
      (side ? ub[y-nx] : lb[y-nx]) = col;
      if (!bound_pair(lp,y,col,side, side ? lp.col_upper_[y] : lp.col_lower_[y]))
        return refuse("price mixing missing actual bound complementarity");
      if (side && lp.col_upper_[y] < 1 && !zero_dual(lp,col))
        return refuse("price mixing tightened follower upper bound has nonzero bound dual");
    }
  }
  for (int i = 0; i < n; ++i)
    if (lb[i] < 0 || (finite(lp.col_upper_[nx+i]) && ub[i] < 0))
      return refuse("price mixing required bound-dual column absent");
  // Check original follower primal rows and stationarity exactly. We do not
  // infer semantics from a width or a plausible dual name alone.
  HighsLp rows = lp; rows.a_matrix_.ensureRowwise();
  std::vector<std::map<int,double>> actual(rows.num_row_);
  for (int r = 0; r < rows.num_row_; ++r)
    for (HighsInt k = rows.a_matrix_.start_[r]; k < rows.a_matrix_.start_[r+1]; ++k)
      actual[r][rows.a_matrix_.index_[k]] += rows.a_matrix_.value_[k];
  // A guarded raw-domain seed must also belong to the target's original
  // leader domain. Added valid cutting planes remain caller-owned, but the
  // original prefix cannot silently encode a different leader problem.
  std::vector<std::map<int,double>> leader(built.ul_num_primal_constraints);
  std::vector<double> leader_rhs(built.ul_num_primal_constraints,0.);
  for (int k = 0; k < built.A.num_nonzeros(); ++k)
    leader[built.A.row(k)][built.A.col(k)] += built.A.value(k);
  for (int k = 0; k < built.B.num_nonzeros(); ++k)
    leader[built.B.row(k)][built.B.col(k)] += built.B.value(k);
  for (int k = 0; k < built.a.num_nonzeros(); ++k)
    leader_rhs[built.a.index(k)] += built.a.value(k);
  for (int r = 0; r < built.ul_num_primal_constraints; ++r)
    if (actual[r] != leader[r] || lp.row_lower_[r] != leader_rhs[r] || lp.row_upper_[r] < kHighsInf)
      return refuse("price mixing target original leader row differs from raw seed domain");
  std::vector<std::map<int,double>> primal(m), stationarity(n);
  std::vector<double> rhs(m,0.);
  for (int k = 0; k < built.C.num_nonzeros(); ++k)
    primal[built.C.row(k)-built.ul_num_primal_constraints][built.C.col(k)] += built.C.value(k);
  for (int k = 0; k < built.D.num_nonzeros(); ++k) {
    const int r=built.D.row(k)-built.ul_num_primal_constraints, j=built.D.col(k)-nx;
    primal[r][built.D.col(k)] += built.D.value(k);
    stationarity[j][first+r] -= built.D.value(k);
  }
  for (int k = 0; k < built.b.num_nonzeros(); ++k)
    rhs[built.b.index(k)-built.ul_num_primal_constraints] += built.b.value(k);
  for (int r = 0; r < m; ++r) {
    const int row=built.ul_num_primal_constraints+r;
    if (actual[row] != primal[r] || lp.row_upper_[row] != rhs[r] || lp.row_lower_[row] > -kHighsInf)
      return refuse("price mixing target follower primal row differs from built data");
  }
  for (int i = 0; i < n; ++i) {
    stationarity[i][lb[i]] += 1.;
    if (ub[i] >= 0) stationarity[i][ub[i]] -= 1.;
    const int r=built.num_primal_constraints+i;
    if (actual[r] != stationarity[i] || lp.row_lower_[r] != -data.p[i] || lp.row_upper_[r] != -data.p[i])
      return refuse("price mixing target stationarity row differs from built data");
  }
  resource_cols.clear();
  for (int r : data.follower_row) {
    if (r < 0 || r >= m) return refuse("price mixing raw resource dual index refused");
    resource_cols.push_back(first+r);
  }
  return true;
}
struct Observer : HighsMipHeuristicHook {
  std::vector<double> point;
  void runHeuristics(HighsMipHeuristicCallPoint cp, const HighsCallbackOutput& out,
                     HighsCallbackInput&) override {
    if (cp == HighsMipHeuristicCallPoint::kFirstRootLp && point.empty()) point=out.mip_solution;
  }
};
bool probe_point(Highs& target, bool annotated, double cap, int iterations,
                 std::vector<double>& point, long long& used) {
  if (!(cap > 0) || iterations <= 0) return false;
  const auto start=Clock::now(); Highs probe; Observer observer;
  check(probe.passOptions(target.getOptions()), "price mixing probe options");
  check(probe.setOptionValue("output_flag",false), "price mixing quiet probe");
  check(probe.setOptionValue("parallel","off"), "price mixing serial probe");
  check(probe.setOptionValue("threads",auxiliarySolveThreads()), "price mixing probe threads");
  check(probe.setOptionValue("simplex_iteration_limit",iterations), "price mixing probe iterations");
  HighsLp copy=target.getLp();
  if (annotated) {
    check(probe.setOptionValue("solver","choose"), "price mixing annotated solver");
    check(probe.setOptionValue("mip_max_nodes",HighsInt(1)), "price mixing probe node limit");
    check(probe.setOptionValue("mip_bilevel_root_heuristics",false), "price mixing probe bilevel heuristics");
    check(probe.setOptionValue("mip_heuristic_effort",0.), "price mixing probe effort");
    for (const char* option : {"mip_heuristic_run_feasibility_jump","mip_heuristic_run_rins",
         "mip_heuristic_run_rens","mip_heuristic_run_root_reduced_cost",
         "mip_heuristic_run_zi_round","mip_heuristic_run_shifting"})
      check(probe.setOptionValue(option,false), "price mixing native heuristic switch");
    check(probe.setMipHeuristicHook(&observer), "price mixing probe observer");
  } else {
    copy.bilevel_.clear(); copy.integrality_.clear();
    check(probe.setOptionValue("solver","simplex"), "price mixing clone solver");
  }
  check(probe.passModel(std::move(copy)), "price mixing probe model");
  if (!(cap-elapsed(start) > 0)) return false;
  check(probe.setOptionValue("time_limit",cap-elapsed(start)), "price mixing probe deadline");
  const auto status=probe.run(); used+=std::max<HighsInt>(0,probe.getInfo().simplex_iteration_count);
  if (annotated) check(probe.setMipHeuristicHook(nullptr), "price mixing clear observer");
  if (status == HighsStatus::kError || (!annotated && !probe.getSolution().value_valid)) return false;
  point=annotated ? observer.point : probe.getSolution().col_value;
  return point.size() == size_t(target.getNumCol());
}
bool append(Highs& target, const Data& data, int nx, const std::vector<int>& prices,
            const CutResult& cut, int round) {
  std::map<int,double> entries;
  long double rhs=0;
  for (int i=0;i<data.item_count;++i) {
    entries[nx+i]=data.p[i]; entries[data.leader_column[i]]=cut.availability[i];
    // Use the SAME represented A in coefficients and constant. This is
    // crucial when A has either sign; independently rounding the two
    // translations need not weaken over the unit availability box.
    rhs=lo(rhs+cut.availability[i]);
  }
  for (size_t s=0;s<prices.size();++s) entries[prices[s]]=-cut.resource[s];
  double tiny=1e-9; check(target.getOptionValue("small_matrix_value",tiny), "price mixing coefficient threshold");
  tiny=std::nextafter(tiny,inf);
  std::vector<HighsInt> indices; std::vector<double> values;
  const auto& lp=target.getLp();
  for (const auto& e:entries) {
    if (!finite(e.second)) return false;
    if (std::abs(e.second) <= tiny) {
      if (e.second > 0) {
        // A positive LHS coefficient cannot be dropped without its maximum
        // contribution. x,y are bounded by genuine unit gates; lambda
        // needs its ACTUAL finite global bound, never an assumed unit box.
        const double upper=e.first < 2*nx ? 1. : lp.col_upper_[e.first];
        if (!finite(upper)) return false;
        rhs=lo(rhs-hi((long double)e.second*upper));
      }
      continue; // negative coefficient removal only increases the LHS
    }
    indices.push_back(e.first); values.push_back(e.second);
  }
  const double delivered=down(rhs);
  if (!finite(delivered) || indices.empty()) return false;
  const int row=target.getNumRow();
  check(target.addRow(delivered,kHighsInf,indices.size(),indices.data(),values.data()), "price mixing target row");
  check(target.passRowName(row,"packing_price_mixing_"+std::to_string(round)), "price mixing row name");
  return target.getNumRow()==row+1;
}
}

namespace {
KktBinding bind_original_kkt_impl(
    const Highs& target, const util::InstanceData& raw,
    const util::InstanceData& built, int first,
    const vector_price_bound::Settings& detection_settings, bool density) {
  KktBinding result;
  Data data;
  std::vector<int> resource_columns;
  const bool detected = density
      ? vector_price_bound::detect_density_packing(raw,data,result.reason,detection_settings)
      : vector_price_bound::detect(raw,data,result.reason,detection_settings);
  if (!detected ||
      !bind_kkt(target,raw,built,first,data,resource_columns,result.reason))
    return result;
  result.data=std::move(data);
  result.resource_dual_columns=std::move(resource_columns);
  result.valid=true;
  result.reason="verified canonical original packing KKT binding";
  return result;
}

}  // namespace

KktBinding bind_original_kkt(
    const Highs& target, const util::InstanceData& raw,
    const util::InstanceData& built, int first,
    const vector_price_bound::Settings& detection_settings) {
  return bind_original_kkt_impl(target,raw,built,first,detection_settings,false);
}

KktBinding bind_density_original_kkt(
    const Highs& target, const util::InstanceData& raw,
    const util::InstanceData& built, int first,
    const vector_price_bound::Settings& detection_settings) {
  return bind_original_kkt_impl(target,raw,built,first,detection_settings,true);
}

bool enabled() { return util::hbs_env_on("HBS_PACKING_PRICE_MIXING_CUTS",false); }
int root_round_limit() {
  const char* value=std::getenv("HBS_PACKING_PRICE_MIXING_ROUNDS");
  if (!value || !*value) return 10;
  char* end=nullptr; const long count=std::strtol(value,&end,10);
  return end && !*end && count>=0 && count<=100 ? int(count) : 10;
}
CutResult separate(const Data& data, double upper, const std::vector<double>& a,
                   const std::vector<double>& y, const std::vector<double>& lambda,
                   const Settings& settings) {
  CutResult result;
  auto refuse=[&](const std::string& why) { result.reason=why; return result; };
  if (!ieee()) return refuse("price mixing requires round-to-nearest IEEE arithmetic");
  if (!finite(upper) || upper < 0 || !validate(data,settings,result.reason))
    return refuse(result.reason.empty() ? "price mixing requires a valid finite nonnegative upper bound" : result.reason);
  const int n=data.item_count, k=int(data.follower_rows.size());
  if (a.size()!=size_t(n) || y.size()!=size_t(n) || lambda.size()!=size_t(k))
    return refuse("price mixing guidance dimensions differ");
  for (int i=0;i<n;++i) if (!finite(a[i]) || a[i]<0 || a[i]>1 || !finite(y[i]) || y[i]<0 || y[i]>1)
    return refuse("price mixing primal guidance outside finite unit box");
  for (double value:lambda) if (!finite(value) || value<0)
    return refuse("price mixing resource-price guidance is negative/nonfinite");
  std::vector<std::vector<double>> f(n,std::vector<double>(k,0));
  for (int s=0;s<k;++s) for (const auto& e:data.follower_rows[s]) f[e.column][s]=e.value;
  result.tau.assign(n,0.); result.availability.resize(n);
  for (int i=0;i<n;++i) {
    double best=0.; long double best_value=-ldinf;
    std::vector<double> candidates{0.};
    for (int s=0;s<k;++s) {
      const double tau=f[i][s]/data.b[s];
      if (finite(tau) && tau>=0) candidates.push_back(tau);
    }
    // Guidance arithmetic need not be a certificate: EVERY selected finite
    // nonnegative tau has the exact mixing proof. Certify only the final row.
    for (double tau:candidates) {
      long double value=((long double)data.p[i]-(long double)upper*tau)*a[i];
      for (int s=0;s<k;++s)
        value-=std::max(0.L,(long double)f[i][s]-(long double)data.b[s]*tau)*lambda[s];
      if (value>best_value) { best_value=value; best=tau; }
    }
    result.tau[i]=best; if (best>0) ++result.nonzero_tau;
    result.availability[i]=down(lo((long double)data.p[i]-hi((long double)upper*best)));
    if (!finite(result.availability[i])) return refuse("price mixing nonfinite outward availability coefficient");
  }
  result.resource.resize(k);
  for (int s=0;s<k;++s) {
    long double value=data.b[s];
    for (int i=0;i<n;++i) {
      const long double product_lo=lo((long double)data.b[s]*result.tau[i]);
      const long double gain_hi=std::max(0.L,hi((long double)f[i][s]-product_lo));
      value=lo(value-gain_hi);
    }
    result.resource[s]=down(value);
    if (!finite(result.resource[s])) return refuse("price mixing nonfinite outward resource coefficient");
  }
  long double right_lo=0., left_hi=0.;
  for (int i=0;i<n;++i) {
    right_lo=lo(right_lo+lo((long double)result.availability[i]*a[i]));
    left_hi=hi(left_hi+hi((long double)data.p[i]*y[i]));
  }
  for (int s=0;s<k;++s) right_lo=lo(right_lo+lo((long double)result.resource[s]*lambda[s]));
  result.violation=down(lo(right_lo-left_hi));
  if (!finite(result.violation)) return refuse("price mixing nonfinite separation diagnostic");
  result.valid=true; result.reason="outward summed competitive-price mixing row certified"; return result;
}

Stats add_root_cuts(Highs& target, const util::InstanceData& raw,
                    const util::InstanceData& built, int first, double wall_cap,
                    const Settings& settings) {
  Stats stats; stats.enabled=enabled(); if (!stats.enabled) return stats;
  const auto start=Clock::now();
  auto finish=[&](const std::string& why) {
    stats.reason=why; stats.seconds=elapsed(start);
    std::ostringstream detail; detail<<std::setprecision(17)<<" upper="<<stats.upper<<" violation="<<stats.last_violation;
    std::cout<<"[packing-price-mixing-cuts] matched="<<stats.matched<<" added="<<stats.added
      <<" rounds="<<stats.rounds<<" seed_lp_solves="<<stats.seed_lp_solves<<" probes="<<stats.probes
      <<" captures="<<stats.captures<<" nonzero_tau="<<stats.nonzero_tau
      <<" first_probe_objective="<<stats.first_probe_objective
      <<" last_probe_objective="<<stats.last_probe_objective
      <<" iterations="<<stats.simplex_iterations<<detail.str()<<" source="<<stats.source
      <<" seconds="<<stats.seconds<<" reason="<<why<<'\n'; return stats;
  };
  if (!ieee()) return finish("price mixing requires round-to-nearest IEEE arithmetic");
  if (std::isnan(wall_cap) || wall_cap<=0 || !std::isfinite(settings.time_limit) || settings.time_limit<=0 ||
      !std::isfinite(settings.seed_time_limit) || settings.seed_time_limit<=0 ||
      !std::isfinite(settings.probe_time_limit) || settings.probe_time_limit<=0 ||
      settings.max_rounds<=0 || settings.max_rounds>100 || settings.max_simplex_iterations<=0)
    return finish("no valid price mixing root allowance");
  if (util::aux_lp_backend(target)!=LpBackendKind::kHiGHS) return finish("price mixing requires native HiGHS auxiliary backend");
  const double allowance=std::min({10.,wall_cap,settings.time_limit});
  auto remaining=[&]() { return allowance-elapsed(start); };
  auto iterations=[&]() { return std::max<long long>(0,settings.max_simplex_iterations-stats.simplex_iterations); };
  try {
    Data data; vector_price_bound::Settings seed_options;
    seed_options.max_items=settings.max_items; seed_options.max_resources=settings.max_resources;
    seed_options.max_leader_budgets=settings.max_leader_budgets;
    std::string why; std::vector<int> prices;
    if (!vector_price_bound::detect(raw,data,why,seed_options) || !validate(data,settings,why) ||
        !bind_kkt(target,raw,built,first,data,prices,why)) return finish(why);
    stats.matched=true;
    if (!(remaining()>0)) return finish("price mixing root allowance exhausted before seed");
    seed_options.time_limit=std::min({1.,settings.seed_time_limit,remaining()});
    seed_options.max_splits=0; seed_options.compact_relaxation=true;
    seed_options.max_lp_solves=100;
    seed_options.max_simplex_iterations=std::min(50000,int(iterations()));
    const auto seed=vector_price_bound::compute_bound(data,seed_options);
    stats.seed_lp_solves=seed.lp_solves; stats.simplex_iterations+=seed.simplex_iterations;
    if (!seed.has_incumbent || !finite(seed.upper_bound) || seed.upper_bound<0)
      return finish("no guarded feasible continuous-leader upper seed");
    stats.upper=seed.upper_bound;
    std::set<std::vector<double>> previous;
    for (int round=0;round<settings.max_rounds;++round) {
      if (!(remaining()>0) || iterations()<=0) return finish("price mixing shared root allowance exhausted");
      std::vector<double> point, actual; ++stats.probes;
      bool found=probe_point(target,false,std::min(.25,remaining()),int(iterations()),point,stats.simplex_iterations);
      stats.source=found ? "lp-clone-kkt-primal-dual" : "none";
      if (settings.annotated_probe && auxiliarySolveThreads()==1 && remaining()>0 && iterations()>0) {
        ++stats.probes;
        if (probe_point(target,true,std::min({.25,settings.probe_time_limit,remaining()}),int(iterations()),actual,stats.simplex_iterations)) {
          point=std::move(actual); found=true; ++stats.captures; stats.source="annotated-root-kkt-primal-dual";
        }
      }
      if (!found) return finish("no finite price mixing original KKT point captured");
      std::vector<double> a(data.item_count), y(data.item_count), lambda(prices.size());
      for (int i=0;i<data.item_count;++i) {
        const double x=point[data.leader_column[i]], yi=point[raw.ul_num_primal_vars+i];
        if (!finite(x) || !finite(yi) || x < -1e-5 || x > 1+1e-5 || yi < -1e-5 || yi > 1+1e-5)
          return finish("price mixing probe primal guidance outside tolerated unit box");
        a[i]=1-std::clamp(x,0.,1.); y[i]=std::clamp(yi,0.,1.);
      }
      for (size_t s=0;s<prices.size();++s) {
        if (!finite(point[prices[s]]) || point[prices[s]] < -1e-5)
          return finish("price mixing probe has invalid resource-price guidance");
        lambda[s]=std::max(0.,point[prices[s]]);
      }
      double objective=0.;
      for (int i=0;i<data.item_count;++i) objective+=data.p[i]*y[i];
      if (round==0) stats.first_probe_objective=objective;
      stats.last_probe_objective=objective;
      const auto cut=separate(data,stats.upper,a,y,lambda,settings);
      ++stats.rounds; stats.last_violation=cut.violation; stats.nonzero_tau+=cut.nonzero_tau;
      if (!cut.valid) return finish(cut.reason);
      if (!(cut.violation>1e-7)) return finish("no separating summed price mixing row");
      std::vector<double> signature=cut.availability;
      signature.insert(signature.end(),cut.resource.begin(),cut.resource.end());
      if (!previous.insert(signature).second) return finish("repeated summed mixing plane; no duplicate delivered");
      if (!(remaining()>0)) return finish("price mixing deadline before delivery");
      if (!append(target,data,raw.ul_num_primal_vars,prices,cut,round))
        return finish("price mixing row refused after coefficient compensation");
      ++stats.added;
    }
    return finish("bounded price mixing root rounds completed");
  } catch (const std::exception& e) { return finish(e.what()); }
}
}
