#include <bilevel/core/native_packing_policy_cuts.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/core/resource_core_price_floor.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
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
#include "mip/HighsAuxiliarySolve.h"

namespace highs::bilevel::core::native_packing_policy_cuts {
namespace {
using Clock=std::chrono::steady_clock;
using Data=vector_price_bound::Data;
constexpr double inf=std::numeric_limits<double>::infinity();
constexpr long double ldinf=std::numeric_limits<long double>::infinity();
long double hi(long double x) { return std::nextafter(x,ldinf); }
long double lo(long double x) { return std::nextafter(x,-ldinf); }
double down(long double x) { return std::nextafter(static_cast<double>(x),-inf); }
bool finite(double x) { return std::isfinite(x) && std::abs(x)<kHighsInf; }
bool arithmetic() {
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::numeric_limits<double>::is_iec559 && std::numeric_limits<long double>::is_iec559 &&
    std::numeric_limits<long double>::digits>=std::numeric_limits<double>::digits && std::fegetround()==FE_TONEAREST;
#endif
}
void check(HighsStatus s,const char* site) { if(s==HighsStatus::kError) throw std::runtime_error(site); }
double elapsed(Clock::time_point t) { return std::chrono::duration<double>(Clock::now()-t).count(); }
bool valid_data(const Data& d) {
  const int n=d.item_count;
  if(n<=0 || n>128 || d.p.size()!=size_t(n) || d.follower_rows.empty() ||
      d.follower_rows.size()>32 || d.b.size()!=d.follower_rows.size()) return false;
  for(double p:d.p) if(!finite(p) || !(p>0)) return false;
  for(size_t r=0;r<d.b.size();++r) {
    if(!finite(d.b[r]) || !(d.b[r]>0)) return false;
    int last=-1;
    for(const auto& e:d.follower_rows[r]) {
      if(e.column<=last || e.column>=n || !finite(e.value) || e.value<0) return false;
      last=e.column;
    }
  }
  return true;
}
long double load_upper(const vector_price_bound::Row& row,const std::vector<double>& q) {
  long double load=0;
  for(const auto& e:row) if(e.value!=0 && q[e.column]!=0)
    load=hi(load+hi((long double)e.value*q[e.column]));
  return load;
}
bool allowance(const Settings& s,double wall) {
  return arithmetic() && s.max_rows>0 && s.max_simplex_iterations>0 && !std::isnan(wall) && wall>0 &&
    std::isfinite(s.time_limit) && s.time_limit>0 && std::isfinite(s.probe_time_limit) && s.probe_time_limit>0 &&
    std::isfinite(s.policy_time_limit) && s.policy_time_limit>0;
}
packing_price_mixing_cuts::KktBinding bind(Highs& h,const util::InstanceData& raw,
    const util::InstanceData& built,int first,const Settings& s) {
  vector_price_bound::Settings detect; detect.max_items=std::min(128,s.max_items);
  detect.max_resources=std::min(32,s.max_resources); detect.max_leader_budgets=std::min(64,s.max_leader_budgets);
  return packing_price_mixing_cuts::bind_original_kkt(h,raw,built,first,detect);
}
Stats report(Stats stats,Clock::time_point start,const std::string& reason,bool explicit_q=false) {
  stats.seconds=elapsed(start); stats.reason=reason;
  std::ostringstream out; out << std::setprecision(17)
    << (explicit_q?"[native-diagonal-policy-explicit]":"[native-diagonal-policy-cuts]")
    << " matched=" << stats.matched << " added=" << stats.added << " row_limit=" << stats.row_limit
    << " direct_lps=" << stats.direct_lps << " direct_iterations=" << stats.simplex_iterations
    << " probes=" << stats.probes << " captures=" << stats.captures << " final_capture=" << stats.final_capture
    << " native_iterations=" << stats.native_iterations << " native_seconds=" << stats.native_seconds
    << " native_requested_seconds=" << stats.native_requested_seconds << " native_status=" << stats.native_status
    << " first_probe_objective=" << stats.first_probe_objective << " last_probe_objective=" << stats.last_probe_objective
    << " source_nonzeros=" << stats.source_nonzeros << " last_violation=" << stats.last_violation
    << " seconds=" << stats.seconds << " reason=" << reason << '\n'; std::cout << out.str(); return stats;
}
bool extract(const Data& d,int nx,const std::vector<double>& point,std::vector<double>& a,std::vector<double>& y) {
  if(point.size()<size_t(nx+d.item_count) || d.leader_column.size()!=size_t(d.item_count)) return false;
  a.resize(d.item_count); y.resize(d.item_count);
  for(int i=0;i<d.item_count;++i) {
    const double x=point[d.leader_column[i]],v=point[nx+i];
    if(!finite(x)||!finite(v)||x< -1e-5||x>1+1e-5||v< -1e-5||v>1+1e-5) return false;
    a[i]=1-std::clamp(x,0.,1.); y[i]=std::clamp(v,0.,1.);
  }
  return true;
}
bool append(Highs& h,const Data& d,int nx,Certificate proof,const std::vector<double>& a,
    const std::vector<double>& y,int serial,PublishedCut& published,double& violation,
    std::set<std::vector<double>>& delivered,const std::vector<double>* original_point=nullptr) {
  const int n=d.item_count;
  if(!proof.valid || a.size()!=size_t(n) || y.size()!=size_t(n)) return false;
  double tiny=0; check(h.getOptionValue("small_matrix_value",tiny),"native diagonal threshold");
  if(!finite(tiny)||tiny<0) return false;
  tiny=std::nextafter(tiny,inf);
  std::map<int,double> entries; long double rhs=0;
  for(int i=0;i<n;++i) {
    if(!finite(a[i])||!finite(y[i])||a[i]<0||a[i]>1||y[i]<0||y[i]>1) return false;
    // Omit tiny c on BOTH sides: the effective diagonal policy simply has
    // this item zero. No independent rounding of c_i and its constant.
    if(proof.availability[i]<=tiny) proof.availability[i]=0;
    const double c=proof.availability[i];
    if(c!=0) { entries[d.leader_column[i]]=c; rhs=lo(rhs+c); }
    if(d.p[i]<=tiny) {
      // Removing a positive follower coefficient from a >= row uses its
      // genuine raw unit upper bound, verified by the strict KKT binder.
      rhs=lo(rhs-d.p[i]);
    } else entries[nx+i]=d.p[i];
  }
  const double lower=rhs==0?0:down(rhs); if(!finite(lower)||entries.empty()) return false;
  long double activity=0;
  std::vector<int> index; std::vector<double> value,key;
  for(const auto& e:entries) {
    const int col=e.first; double point=0;
    if(col>=nx) point=y[col-nx];
    else {
      const auto it=std::find(d.leader_column.begin(),d.leader_column.end(),col);
      if(it==d.leader_column.end()) return false;
      point=1-a[it-d.leader_column.begin()];
    }
    if(original_point) {
      if(original_point->size()!=size_t(h.getNumCol()) || !finite((*original_point)[col])) return false;
      point=(*original_point)[col];
    }
    if(point!=0) activity=hi(activity+hi((long double)e.second*point));
    index.push_back(col); value.push_back(e.second); key.push_back(double(col)); key.push_back(e.second);
  }
  violation=down(lo((long double)lower-activity)); if(!(violation>1e-7)) return false;
  key.push_back(lower); if(!delivered.insert(key).second) return false;
  const int row=h.getNumRow();
  std::vector<HighsInt> native_index(index.begin(),index.end());
  check(h.addRow(lower,kHighsInf,native_index.size(),native_index.data(),value.data()),"native diagonal policy row");
  check(h.passRowName(row,"native_diagonal_policy_"+std::to_string(serial)),"native diagonal policy name");
  if(h.getNumRow()!=row+1) return false;
  published.certificate=std::move(proof); published.original_columns=std::move(index);
  published.source_availability=a; published.source_follower=y;
  published.coefficients=std::move(value); published.lower=lower; return true;
}
Certificate solve_policy(const Data& d,const std::vector<double>& a,double wall,long long iterations,Stats& stats) {
  Certificate result; const auto start=Clock::now();
  if(auxiliarySolveThreads()!=1) { result.reason="native diagonal requires serial auxiliary scheduler"; return result; }
  HighsLp lp; lp.num_col_=d.item_count; lp.num_row_=d.follower_rows.size();
  lp.col_lower_.assign(lp.num_col_,0.); lp.col_upper_.assign(lp.num_col_,1.); lp.col_cost_.resize(lp.num_col_);
  for(int i=0;i<d.item_count;++i) { lp.col_cost_[i]=-d.p[i]*a[i]; if(!finite(lp.col_cost_[i])) { result.reason="nonfinite diagonal guidance objective"; return result; } }
  lp.row_lower_.assign(lp.num_row_,-kHighsInf); lp.row_upper_=d.b;
  lp.a_matrix_.format_=MatrixFormat::kRowwise; lp.a_matrix_.start_.assign(1,0);
  for(const auto& row:d.follower_rows) {
    for(const auto& e:row) { lp.a_matrix_.index_.push_back(e.column); lp.a_matrix_.value_.push_back(e.value); }
    lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
  }
  Highs solver;
  check(solver.setOptionValue("output_flag",false),"diagonal output");
  check(solver.setOptionValue("threads",1),"diagonal threads");
  check(solver.setOptionValue("parallel","off"),"diagonal parallel");
  check(solver.setOptionValue("solver","simplex"),"diagonal simplex");
  check(solver.setOptionValue("presolve","off"),"diagonal presolve");
  check(solver.setOptionValue("simplex_iteration_limit",int(std::min(200000LL,iterations))),"diagonal iterations");
  check(solver.passModel(lp),"diagonal model");
  const double remaining=std::min(1.,wall)-elapsed(start);
  if(!(remaining>0)) { result.reason="diagonal LP construction exhausted allowance"; return result; }
  check(solver.setOptionValue("time_limit",remaining),"diagonal time");
  ++stats.direct_lps; const auto status=solver.run();
  stats.simplex_iterations+=std::max(HighsInt(0),solver.getInfo().simplex_iteration_count);
  if(status==HighsStatus::kError || !solver.getSolution().value_valid || solver.getSolution().col_value.size()!=size_t(d.item_count)) {
    result.reason="no finite diagonal primal guidance"; return result;
  }
  auto q=solver.getSolution().col_value;
  for(double& v:q) { if(!std::isfinite(v)) { result.reason="nonfinite diagonal guidance"; return result; } v=std::max(0.,v); }
  return certify_policy(d,q);
}
}  // namespace

bool enabled() { return util::hbs_env_on("HBS_NATIVE_DIAGONAL_POLICY_CUTS",false); }
int root_row_limit() {
  const char* value=std::getenv("HBS_NATIVE_DIAGONAL_POLICY_MAXROWS"); if(!value||!*value) return 1;
  char* end=nullptr; const long count=std::strtol(value,&end,10);
  return end && !*end && count>=0 && count<=3?int(count):1;
}
Certificate certify_policy(const Data& d,const std::vector<double>& candidate) {
  Certificate result;
  auto refuse=[&](const std::string& reason) { result.reason=reason; return result; };
  if(!arithmetic()) return refuse("diagonal certificate requires round-to-nearest IEEE arithmetic");
  if(!valid_data(d)||candidate.size()!=size_t(d.item_count)) return refuse("invalid diagonal packing data or policy dimensions");
  long double scale=1;
  for(double q:candidate) {
    if(!std::isfinite(q)||q<0) return refuse("nonfinite or negative diagonal policy guidance");
    if(q>1) scale=std::min(scale,lo(1/(long double)q));
  }
  for(size_t r=0;r<d.b.size();++r) {
    const long double load=load_upper(d.follower_rows[r],candidate);
    if(!std::isfinite(load)) return refuse("nonfinite diagonal policy resource load");
    if(load>d.b[r]) scale=std::min(scale,lo((long double)d.b[r]/load));
  }
  if(!(scale>0)||!std::isfinite(scale)) return refuse("no positive diagonal repair scale");
  result.rescaled=scale<1; result.q.resize(d.item_count); result.availability.resize(d.item_count);
  for(int i=0;i<d.item_count;++i) {
    double q=candidate[i];
    if(q!=0 && scale<1) q=std::max(0.,down(lo((long double)q*scale)));
    if(!std::isfinite(q)||q<0||q>1) return refuse("invalid represented repaired diagonal policy");
    result.q[i]=q;
  }
  for(size_t r=0;r<d.b.size();++r) if(load_upper(d.follower_rows[r],result.q)>d.b[r])
    return refuse("outward diagonal policy resource verification failed");
  for(int i=0;i<d.item_count;++i) {
    const long double product=result.q[i]==0?0:lo((long double)d.p[i]*result.q[i]);
    const double c=product<=0?0:std::max(0.,down(product));
    if(!finite(c)) return refuse("nonfinite represented diagonal profit coefficient");
    result.availability[i]=c; result.nonzeros+=c>0;
  }
  result.valid=true; result.reason="represented diagonal policy and profit coefficients independently certified"; return result;
}
Stats add_policy_cut(Highs& h,const util::InstanceData& raw,const util::InstanceData& built,int first,
    const std::vector<double>& q,const std::vector<double>& a,const std::vector<double>& y,double wall,const Settings& s) {
  Stats stats; stats.enabled=true; stats.row_limit=std::max(0,std::min(1,s.max_rows)); const auto start=Clock::now();
  auto finish=[&](const std::string& why) { return report(stats,start,why,true); };
  if(!allowance(s,wall)) return finish("no diagonal explicit allowance");
  const double cap=std::min({10.,s.time_limit,wall});
  try {
    if(util::aux_lp_backend(h)!=LpBackendKind::kHiGHS) return finish("diagonal requires native HiGHS backend");
    const auto binding=bind(h,raw,built,first,s); if(!binding.valid) return finish(binding.reason);
    stats.matched=true; stats.data=binding.data;
    const auto proof=certify_policy(binding.data,q); if(!proof.valid) return finish(proof.reason);
    stats.source_nonzeros=proof.nonzeros;
    if(elapsed(start)>=cap) return finish("explicit diagonal certificate exhausted allowance");
    PublishedCut published; std::set<std::vector<double>> delivered;
    if(append(h,binding.data,raw.ul_num_primal_vars,proof,a,y,0,published,stats.last_violation,delivered)) {
      stats.added=1; stats.published.push_back(std::move(published));
    }
    return finish(stats.added?"explicit diagonal row published":"explicit diagonal row unviolated or refused");
  } catch(const std::exception& e) { return finish(e.what()); }
}
Stats add_root_cuts(Highs& h,const util::InstanceData& raw,const util::InstanceData& built,int first,double wall,const Settings& s) {
  Stats stats; stats.enabled=enabled(); stats.row_limit=std::max(0,std::min(3,s.max_rows)); if(!stats.enabled) return stats;
  const auto start=Clock::now(); auto finish=[&](const std::string& why) { return report(stats,start,why); };
  if(!allowance(s,wall)) return finish("no native diagonal root allowance");
  const double cap=std::min({10.,s.time_limit,wall}); const long long limit=std::min(200000LL,s.max_simplex_iterations);
  auto remaining=[&]() { return cap-elapsed(start); };
  try {
    if(util::aux_lp_backend(h)!=LpBackendKind::kHiGHS) return finish("diagonal requires native HiGHS backend");
    if(auxiliarySolveThreads()!=1) return finish("diagonal requires serial auxiliary scheduler");
    const auto binding=bind(h,raw,built,first,s); if(!binding.valid) return finish(binding.reason);
    stats.matched=true; stats.data=binding.data; const auto& d=binding.data;
    std::vector<double> point,a,y; std::set<std::vector<double>> delivered;
    auto capture=[&]() {
      if(!(remaining()>0)||stats.probes>=4) return false;
      ++stats.probes; const auto probe=resource_core_price_floor::capture_native_first_lp(h,std::min({.5,s.probe_time_limit,remaining()}));
      stats.native_iterations+=probe.iterations; stats.native_seconds+=probe.seconds;
      stats.native_requested_seconds+=probe.requested_seconds; stats.native_status=probe.status;
      if(!probe.valid||!extract(d,raw.ul_num_primal_vars,probe.point,a,y)) return false;
      point=probe.point; ++stats.captures; long double value=0;
      for(int i=0;i<d.item_count;++i) value+=(long double)d.p[i]*point[raw.ul_num_primal_vars+i];
      stats.last_probe_objective=double(value); if(stats.captures==1) stats.first_probe_objective=double(value);
      stats.final_capture=stats.added>0; return true;
    };
    while(stats.added<stats.row_limit && stats.direct_lps<3 && remaining()>0 && stats.simplex_iterations<limit) {
      if(!capture()) return finish("native diagonal first-root point unavailable");
      if(!(remaining()>0)) return finish("native capture exhausted diagonal allowance");
      const auto proof=solve_policy(d,a,std::min({1.,s.policy_time_limit,remaining()}),limit-stats.simplex_iterations,stats);
      if(!proof.valid) return finish(proof.reason);
      stats.source_nonzeros+=proof.nonzeros;
      if(!(remaining()>0)) return finish("diagonal policy certificate exhausted allowance");
      PublishedCut published;
      if(!append(h,d,raw.ul_num_primal_vars,proof,a,y,stats.added,published,stats.last_violation,delivered,&point))
        return finish("native diagonal policy row unviolated or duplicate");
      ++stats.added; stats.final_capture=0; stats.published.push_back(std::move(published));
    }
    if(stats.added>0 && remaining()>0 && capture()) stats.final_capture=1;
    return finish("bounded native diagonal preparation completed");
  } catch(const std::exception& e) { return finish(e.what()); }
}
}
