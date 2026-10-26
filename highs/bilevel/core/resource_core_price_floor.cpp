#include <bilevel/core/resource_core_price_floor.h>
#include <bilevel/core/optimized_radial_bound.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/data/env_flag.hpp>
#include <Highs.h>
#include "mip/HighsAuxiliarySolve.h"
#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

namespace highs::bilevel::core::resource_core_price_floor {
namespace {
using Data = vector_price_bound::Data;
using Clock = std::chrono::steady_clock;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr long double ldinf = std::numeric_limits<long double>::infinity();
long double hi(long double v) { return std::nextafter(v,ldinf); }
long double lo(long double v) { return std::nextafter(v,-ldinf); }
double up(long double v) { return std::nextafter(static_cast<double>(v),inf); }
double down(long double v) { return std::nextafter(static_cast<double>(v),-inf); }
bool finite(double v) { return std::isfinite(v) && std::abs(v)<kHighsInf; }
bool ieee() {
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::numeric_limits<double>::is_iec559 && std::numeric_limits<long double>::is_iec559 &&
      std::fegetround()==FE_TONEAREST;
#endif
}
double elapsed(Clock::time_point start) { return std::chrono::duration<double>(Clock::now()-start).count(); }
void check(HighsStatus status,const char* site) { if(status==HighsStatus::kError) throw std::runtime_error(site); }
bool dimensions(const Data& d) {
  const int n=d.item_count;
  if(n<=0 || n>2000 || d.p.size()!=size_t(n) || d.follower_rows.empty() ||
     d.follower_rows.size()!=d.b.size() || d.b.size()>64) return false;
  for(double p:d.p) if(!finite(p) || p<=0) return false;
  for(size_t s=0;s<d.b.size();++s) {
    if(!finite(d.b[s]) || d.b[s]<=0) return false;
    int previous=-1;
    for(const auto& e:d.follower_rows[s]) {
      if(e.column<=previous || e.column>=n || !finite(e.value) || e.value<0) return false;
      previous=e.column;
    }
  }
  return true;
}
std::vector<std::vector<double>> dense(const Data& d) {
  std::vector<std::vector<double>> f(d.b.size(),std::vector<double>(d.item_count));
  for(size_t s=0;s<d.b.size();++s) for(const auto& e:d.follower_rows[s]) f[s][e.column]=e.value;
  return f;
}
Data reduced(const Data& d,const std::vector<int>& core) {
  Data r=d; r.follower_rows.clear(); r.b.clear(); r.follower_row.clear();
  for(int s:core) { r.follower_rows.push_back(d.follower_rows[s]); r.b.push_back(d.b[s]);
    if(!d.follower_row.empty()) r.follower_row.push_back(d.follower_row[s]); }
  return r;
}
// Only bisection guidance. Any approximation of this ceiling remains safe:
// compute_bound independently certifies every returned policy guarantee.
double search_ceiling(const Data& d) {
  const auto f=dense(d); long double best=0.; for(double p:d.p) best+=p;
  for(size_t s=0;s<d.b.size();++s) for(const auto& e:d.follower_rows[s]) if(e.value>0) {
    const long double price=(long double)d.p[e.column]/e.value;
    long double candidate=(long double)d.b[s]*price;
    for(int i=0;i<d.item_count;++i) candidate+=std::max(0.L,(long double)d.p[i]-price*f[s][i]);
    if(std::isfinite(candidate) && candidate>0) best=std::min(best,candidate);
  }
  return double(best);
}
bool probe_point(Highs& target,double cap,long long iterations,
                 std::vector<double>& point,long long& used) {
  if(!(cap>0) || iterations<=0) return false;
  const auto start=Clock::now(); Highs probe;
  check(probe.passOptions(target.getOptions()),"resource core probe options");
  check(probe.setOptionValue("output_flag",false),"resource core probe quiet");
  check(probe.setOptionValue("parallel","off"),"resource core serial probe");
  check(probe.setOptionValue("threads",auxiliarySolveThreads()),"resource core probe threads");
  check(probe.setOptionValue("simplex_iteration_limit",HighsInt(std::min<long long>(iterations,std::numeric_limits<HighsInt>::max()))),"resource core probe work");
  HighsLp copy=target.getLp();
  // Plain original-KKT clone only: the native MIP first-LP path resets
  // its own iteration limit, so it cannot honor this producer's hard cap.
  // Clearing annotations here changes guidance only; target stays intact.
  copy.bilevel_.clear(); copy.integrality_.clear();
  check(probe.setOptionValue("solver","simplex"),"resource core plain probe");
  check(probe.passModel(std::move(copy)),"resource core probe model");
  if(!(cap-elapsed(start)>0)) return false;
  check(probe.setOptionValue("time_limit",cap-elapsed(start)),"resource core probe deadline");
  const auto status=probe.run(); used+=std::max<HighsInt>(0,probe.getInfo().simplex_iteration_count);
  if(status==HighsStatus::kError || probe.getModelStatus()!=HighsModelStatus::kOptimal ||
      !probe.getSolution().value_valid) return false;
  point=probe.getSolution().col_value;
  return point.size()==size_t(target.getNumCol());
}
bool append(Highs& target,const Data& d,int nx,const std::vector<int>& duals,
            const std::vector<double>& penalties,double lower,const std::vector<double>* point,
            Stats& stats) {
  if(penalties.size()!=duals.size() || !finite(lower) || !(lower>0)) return false;
  std::map<int,double> entries;
  for(int i=0;i<d.item_count;++i) entries[nx+i]=d.p[i];
  for(size_t s=0;s<duals.size();++s) if(penalties[s]!=0) entries[duals[s]]=penalties[s];
  double tiny=1e-9; check(target.getOptionValue("small_matrix_value",tiny),"resource core target threshold");
  tiny=std::nextafter(tiny,inf);
  std::vector<HighsInt> idx; std::vector<double> val; long double activity=0.;
  for(const auto& e:entries) {
    double value=e.second;
    if(!finite(value)) return false;
    if(std::abs(value)<=tiny) {
      if(value<=0) continue; // nonnegative columns: removing a negative LHS term weakens
      value=std::nextafter(tiny,inf); ++stats.inflated_tiny;
    }
    if(!finite(value)) return false;
    idx.push_back(e.first); val.push_back(value);
    if(point) {
      if(point->size()!=size_t(target.getNumCol()) || !finite((*point)[e.first])) return false;
      activity=hi(activity+hi((long double)value*(*point)[e.first]));
    }
  }
  const double rhs=down(lower);
  if(!finite(rhs) || idx.empty()) return false;
  if(point) {
    stats.last_violation=down(lo((long double)rhs-activity));
    if(!(stats.last_violation>1e-7)) return false;
  }
  const int row=target.getNumRow();
  check(target.addRow(rhs,kHighsInf,idx.size(),idx.data(),val.data()),"resource core floor row");
  check(target.passRowName(row,"resource_core_price_floor_"+std::to_string(stats.added)),"resource core floor row name");
  return target.getNumRow()==row+1;
}
}

ConsumptionCertificate certify_consumption(const Data& d,const std::vector<int>& core,
    int resource,double floor,const std::vector<double>& mu,double tau) {
  ConsumptionCertificate out;
  auto refuse=[&](const char* why) { out.reason=why; return out; };
  if(!ieee() || !dimensions(d)) return refuse("resource core consumption data/arithmetic refused");
  if(resource<0 || resource>=int(d.b.size()) || mu.size()!=core.size() || !finite(floor) || floor<0 ||
     !finite(tau) || tau<0) return refuse("resource core consumption multiplier dimensions/signs refused");
  int previous=-1;
  for(size_t j=0;j<core.size();++j) {
    if(core[j]<=previous || core[j]>=int(d.b.size()) || core[j]==resource || !finite(mu[j]) || mu[j]<0)
      return refuse("resource core consumption core/multiplier refused");
    previous=core[j];
  }
  const auto f=dense(d); long double C=0.,box=0.;
  for(size_t j=0;j<core.size();++j) if(mu[j]!=0) C=hi(C+hi((long double)d.b[core[j]]*mu[j]));
  if(tau!=0 && floor!=0) C=hi(C-lo((long double)tau*floor));
  for(int i=0;i<d.item_count;++i) {
    long double residual=f[resource][i]; box=hi(box+f[resource][i]);
    for(size_t j=0;j<core.size();++j) if(mu[j]!=0 && f[core[j]][i]!=0)
      residual=hi(residual-lo((long double)f[core[j]][i]*mu[j]));
    if(tau!=0) residual=hi(residual+hi((long double)tau*d.p[i]));
    if(residual>0) C=hi(C+residual);
  }
  C=std::min(C,box); // independent unit-box upper bound always remains valid
  if(!std::isfinite(C) || C<0) return refuse("resource core consumption nonfinite/negative upper refused");
  out.capacity_upper=up(C);
  out.price_coefficient=up(hi((long double)out.capacity_upper-d.b[resource]));
  if(!finite(out.capacity_upper) || !finite(out.price_coefficient)) return refuse("resource core consumption conversion refused");
  out.valid=true; out.reason="outward arbitrary-multiplier consumption upper certificate"; return out;
}
bool enabled() { return util::hbs_env_on("HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS",false); }
int core_limit() {
  const char* p=std::getenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CORES"); if(!p || !*p) return 3;
  char* end=nullptr; const long count=std::strtol(p,&end,10);
  return end && !*end && count>=0 && count<=3 ? int(count):3;
}
Stats add_root_cuts(Highs& target,const util::InstanceData& raw,const util::InstanceData& built,
    int first,double wall_cap,const Settings& settings) {
  Stats stats; stats.enabled=enabled(); if(!stats.enabled) return stats;
  const auto start=Clock::now();
  auto finish=[&](const std::string& why) {
    stats.reason=why; stats.seconds=elapsed(start);
    std::cout << "[resource-core-price-floor] matched=" << stats.matched << " added=" << stats.added
      << " full_rows=" << stats.full_rows << " core_rows=" << stats.core_rows << " reduced_added=" << stats.core_rows
      << " cores=" << stats.cores << " core_attempts=" << stats.cores
      << " full_policy_trials=" << stats.full_policy_trials << " full_policy_lp_solves=" << stats.full_policy_lp_solves
      << " full_policy_iterations=" << stats.full_policy_iterations << " final_capture=" << stats.final_capture
      << " fallback_cores=" << stats.fallback_cores << " probe_source=plain-original-kkt-lp"
      << " full_floor=" << stats.full_floor << " best_core_floor=" << stats.best_core_floor
      << " policy_lp_solves=" << stats.policy_lp_solves << " usage_lp_solves=" << stats.usage_lp_solves
      << " usage_fallbacks=" << stats.usage_fallbacks << " probes=" << stats.probes << " captures=" << stats.captures
      << " first_probe_objective=" << stats.first_probe_objective << " last_probe_objective=" << stats.last_probe_objective
      << " last_violation=" << stats.last_violation << " signed_penalties=" << stats.signed_penalties
      << " inflated_tiny=" << stats.inflated_tiny << " iterations=" << stats.simplex_iterations
      << " seconds=" << stats.seconds << " reason=" << why << '\n'; return stats;
  };
  if(!ieee() || !std::isfinite(settings.time_limit) || settings.time_limit<=0 || std::isnan(wall_cap) || wall_cap<=0 ||
     !std::isfinite(settings.probe_time_limit) || settings.probe_time_limit<=0 || settings.max_cores<0 || settings.max_cores>3 ||
     settings.max_rows<=0 || settings.max_policy_trials<0 || settings.max_lp_solves<=0 || settings.max_simplex_iterations<=0)
    return finish("no valid resource core work allowance");
  const double allowance=std::min({10.,settings.time_limit,wall_cap});
  const long long iterations=std::min(200000LL,settings.max_simplex_iterations);
  auto remaining=[&]() { return allowance-elapsed(start); };
  auto work_left=[&]() { return remaining()>0 && stats.simplex_iterations<iterations &&
      stats.policy_lp_solves+stats.usage_lp_solves+stats.probes<settings.max_lp_solves; };
  try {
    vector_price_bound::Settings detection; detection.max_items=settings.max_items;
    detection.max_resources=settings.max_resources; detection.max_leader_budgets=settings.max_leader_budgets;
    const auto binding=packing_price_mixing_cuts::bind_original_kkt(target,raw,built,first,detection);
    if(!binding.valid) return finish(binding.reason);
    stats.matched=true; const Data& d=binding.data; const int k=int(d.b.size()),n=d.item_count;
    const auto f=dense(d); const int nx=raw.ul_num_primal_vars; const int limit=std::min(10,settings.max_rows);
    auto policy=[&](const std::vector<int>& core,double cap) {
      optimized_radial_bound::Settings p;
      p.time_limit=std::min(cap,remaining()); p.max_trials=settings.max_policy_trials;
      p.max_lp_solves=settings.max_lp_solves-stats.policy_lp_solves-stats.usage_lp_solves-stats.probes;
      p.max_simplex_iterations=iterations-stats.simplex_iterations;
      p.max_items=settings.max_items; p.max_resources=settings.max_resources;
      p.max_leader_budgets=settings.max_leader_budgets;
      const Data rd=reduced(d,core); p.search_upper_bound=search_ceiling(rd);
      auto result=optimized_radial_bound::compute_bound(rd,remaining(),p);
      stats.policy_lp_solves+=result.lp_solves; stats.simplex_iterations+=result.simplex_iterations;
      return result;
    };
    std::vector<int> all(k); std::iota(all.begin(),all.end(),0);
    if(!work_left()) return finish("resource core binding exhausted allowance");
    const auto full=policy(all,std::min(3.,remaining()));
    if(!full.valid || !(full.lower_bound>0) || full.theta.size()!=size_t(n) || full.branches!=k+1)
      return finish("no complete positive full-resource policy floor");
    stats.full_floor=full.lower_bound; stats.full_policy_trials=full.trials;
    stats.full_policy_lp_solves=full.lp_solves; stats.full_policy_iterations=full.simplex_iterations;
    if(!(remaining()>0) || !append(target,d,nx,binding.resource_dual_columns,std::vector<double>(k),full.lower_bound,nullptr,stats))
      return finish("full-resource floor delivery refused or deadline reached");
    ++stats.added; ++stats.full_rows;
    std::set<std::vector<int>> seen; seen.insert(all);
    for(int round=0;round<settings.max_cores && stats.added<limit && work_left();++round) {
      ++stats.probes; std::vector<double> point;
      if(!probe_point(target,std::min(settings.probe_time_limit,remaining()),
          iterations-stats.simplex_iterations,point,stats.simplex_iterations)) return finish("resource core probe point unavailable");
      ++stats.captures; long double objective=0.;
      for(int i=0;i<n;++i) { if(!finite(point[nx+i])) return finish("resource core nonfinite probe follower"); objective+=(long double)d.p[i]*point[nx+i]; }
      stats.last_probe_objective=double(objective); if(stats.captures==1) stats.first_probe_objective=double(objective);
      std::vector<int> core;
      for(int s=0;s<k;++s) {
        const double v=point[binding.resource_dual_columns[s]];
        if(!finite(v) || v< -1e-7) return finish("resource core negative/nonfinite price guidance");
        if(v>1e-8) core.push_back(s); // selection only; omitted prices remain in the valid row
      }
      if(core.empty()) {
        // No native SD rows are synthesized in this plain clone. All-zero
        // resource prices are therefore possible; choose one tightest raw
        // follower resource deterministically, solely as policy guidance.
        int selected=0; long double largest=-ldinf;
        for(int s=0;s<k;++s) {
          long double activity=0.; for(int i=0;i<n;++i) activity+=(long double)f[s][i]*point[nx+i];
          const long double ratio=activity/d.b[s];
          if(ratio>largest) { largest=ratio; selected=s; }
        }
        core.push_back(selected); ++stats.fallback_cores;
      }
      if(!seen.insert(core).second) return finish("resource core support already certified or full");
      if(!work_left()) return finish("resource core shared allowance reached after probe");
      ++stats.cores;
      // Leave half the fair remaining share for consumption and delivery.
      const double fair=remaining()/std::max(1,settings.max_cores-round);
      const auto bound=policy(core,std::max(.001,fair*.5));
      if(!bound.valid || !(bound.lower_bound>0) || bound.theta.size()!=size_t(n) || bound.branches!=int(core.size())+1)
        return finish("no complete reduced-resource policy floor");
      stats.best_core_floor=std::max(stats.best_core_floor,bound.lower_bound);
      std::vector<double> penalties(k,0.);
      Highs usage; HighsLp model; model.num_col_=n; model.num_row_=int(core.size())+1;
      model.sense_=ObjSense::kMaximize; model.col_cost_.assign(n,0.); model.col_lower_.assign(n,0.); model.col_upper_.assign(n,1.);
      model.row_lower_.assign(model.num_row_,-kHighsInf); model.row_upper_.resize(model.num_row_);
      model.a_matrix_.format_=MatrixFormat::kRowwise; model.a_matrix_.start_.push_back(0);
      for(size_t j=0;j<core.size();++j) {
        for(const auto& e:d.follower_rows[core[j]]) { model.a_matrix_.index_.push_back(e.column); model.a_matrix_.value_.push_back(e.value); }
        model.a_matrix_.start_.push_back(model.a_matrix_.index_.size()); model.row_upper_[j]=d.b[core[j]];
      }
      for(int i=0;i<n;++i) { model.a_matrix_.index_.push_back(i); model.a_matrix_.value_.push_back(d.p[i]); }
      model.a_matrix_.start_.push_back(model.a_matrix_.index_.size());
      model.row_lower_.back()=bound.lower_bound; model.row_upper_.back()=kHighsInf;
      check(usage.setOptionValue("output_flag",false),"resource core usage quiet");
      check(usage.setOptionValue("solver","simplex"),"resource core usage simplex");
      check(usage.setOptionValue("parallel","off"),"resource core usage serial");
      check(usage.setOptionValue("threads",auxiliarySolveThreads()),"resource core usage threads");
      check(usage.passModel(std::move(model)),"resource core usage model");
      for(int s=0;s<k;++s) {
        if(std::binary_search(core.begin(),core.end(),s)) continue;
        std::vector<double> mu(core.size(),0.); double tau=0.; bool selected=false;
        if(work_left()) {
          for(int i=0;i<n;++i) check(usage.changeColCost(i,f[s][i]),"resource core usage objective");
          check(usage.setOptionValue("simplex_iteration_limit",HighsInt(std::min<long long>(iterations-stats.simplex_iterations,std::numeric_limits<HighsInt>::max()))),"resource core usage iterations");
          check(usage.setOptionValue("time_limit",usage.getRunTime()+std::min(.2,remaining())),"resource core usage deadline");
          const auto status=usage.run(); ++stats.usage_lp_solves;
          stats.simplex_iterations+=std::max<HighsInt>(0,usage.getInfo().simplex_iteration_count);
          const auto& sol=usage.getSolution();
          if(status!=HighsStatus::kError && sol.dual_valid && sol.row_dual.size()==core.size()+1) {
            selected=true;
            for(size_t j=0;j<core.size();++j) if(finite(sol.row_dual[j])) mu[j]=std::max(0.,sol.row_dual[j]);
            if(finite(sol.row_dual.back())) tau=std::max(0.,-sol.row_dual.back());
          }
        }
        if(!selected) ++stats.usage_fallbacks;
        auto cert=certify_consumption(d,core,s,bound.lower_bound,mu,tau);
        if(!cert.valid) { ++stats.usage_fallbacks; cert=certify_consumption(d,core,s,bound.lower_bound,std::vector<double>(core.size()),0.); }
        if(!cert.valid) return finish("resource core consumption fallback refused");
        penalties[s]=cert.price_coefficient; if(penalties[s]<0) ++stats.signed_penalties;
      }
      if(!(remaining()>0)) return finish("resource core deadline reached before compensated delivery");
      if(!append(target,d,nx,binding.resource_dual_columns,penalties,bound.lower_bound,&point,stats))
        return finish("resource core compensated row unviolated or delivery refused");
      ++stats.added; ++stats.core_rows;
    }
    // A final successful cut has not yet been observed by a later round.
    // Capture its actual LP effect when the same charged allowance permits.
    if(stats.core_rows>0 && work_left()) {
      ++stats.probes; std::vector<double> point;
      if(probe_point(target,std::min(settings.probe_time_limit,remaining()),
          iterations-stats.simplex_iterations,point,stats.simplex_iterations)) {
        long double objective=0.; bool valid=true;
        for(int i=0;i<n;++i) { if(!finite(point[nx+i])) { valid=false; break; } objective+=(long double)d.p[i]*point[nx+i]; }
        if(valid) { ++stats.captures; stats.final_capture=1; stats.last_probe_objective=double(objective); }
      }
    }
    return finish("bounded resource core price floors completed");
  } catch(const std::exception& error) { return finish(error.what()); }
}
}
