#include <bilevel/core/slack_clause_root_cuts.h>
#include <bilevel/core/slack_clause_cglp.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/core/resource_core_price_floor.h>
#include <bilevel/data/aux_lp.h>
#include <bilevel/data/env_flag.hpp>
#include <Highs.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace highs::bilevel::core::slack_clause_root_cuts {
namespace {
using Clock=std::chrono::steady_clock;
using Data=vector_price_bound::Data;
using Clause=conic_exchange_cuts::SlackCertificate;
constexpr double inf=std::numeric_limits<double>::infinity();
constexpr long double ldinf=std::numeric_limits<long double>::infinity();
long double lo(long double x) { return std::nextafter(x,-ldinf); }
long double hi(long double x) { return std::nextafter(x,ldinf); }
double down(long double x) { return std::nextafter(static_cast<double>(x),-inf); }
bool finite(double x) { return std::isfinite(x) && std::abs(x)<kHighsInf; }
double elapsed(Clock::time_point start) { return std::chrono::duration<double>(Clock::now()-start).count(); }
void check(HighsStatus status,const char* site) { if(status==HighsStatus::kError) throw std::runtime_error(site); }
bool allowance(const Settings& o,double cap) {
  return std::isfinite(o.time_limit) && o.time_limit>0 && !std::isnan(cap) && cap>0 &&
      std::isfinite(o.probe_time_limit) && o.probe_time_limit>0 && std::isfinite(o.cglp_time_limit) && o.cglp_time_limit>0 &&
      o.max_cglps>0 && o.max_rows>0 && o.max_selectors>0 && o.max_clauses>0 && o.max_candidates>0 &&
      o.max_blockers>=3 && o.max_blockers<=8 && o.max_simplex_iterations>0;
}
packing_price_mixing_cuts::KktBinding bind(Highs& target,const util::InstanceData& raw,
    const util::InstanceData& built,int first,const Settings& o) {
  vector_price_bound::Settings detect;
  detect.max_items=std::min(128,o.max_items); detect.max_resources=std::min(32,o.max_resources);
  detect.max_leader_budgets=std::min(64,o.max_leader_budgets);
  return packing_price_mixing_cuts::bind_original_kkt(target,raw,built,first,detect);
}
slack_clause_cglp::Settings math_settings(const Settings& o,double cap,long long iterations) {
  slack_clause_cglp::Settings m; m.time_limit=std::min({1.,o.cglp_time_limit,cap});
  m.max_simplex_iterations=int(iterations); m.max_items=std::min(128,o.max_items);
  m.max_resources=std::min(32,o.max_resources); m.max_leader_budgets=std::min(64,o.max_leader_budgets);
  m.max_blockers=o.max_blockers; return m;
}
std::vector<int> signature(const Clause& c) {
  std::vector<int> s{c.receiver,c.resource}; s.insert(s.end(),c.donors.begin(),c.donors.end()); return s;
}
void log_list(std::ostringstream& out,const std::vector<int>& entries) {
  if(entries.empty()) out << "none";
  for(size_t i=0;i<entries.size();++i) { if(i) out << ','; out << entries[i]; }
}
void log_list(std::ostringstream& out,const std::vector<double>& entries) {
  if(entries.empty()) out << "none";
  for(size_t i=0;i<entries.size();++i) { if(i) out << ','; out << entries[i]; }
}
struct Attempt {
  Clause source;
  int raw_resource=-1, terms=0, expected_terms=0;
  bool valid=false, appended=false;
  double math_violation=0., actual_violation=0.;
  std::string reason;
};
Stats report(Stats stats,Clock::time_point start,const std::string& reason,
             const std::vector<Attempt>& attempts,bool explicit_source=false) {
  stats.reason=reason; stats.seconds=elapsed(start);
  for(size_t i=0;i<attempts.size();++i) {
    const auto& a=attempts[i]; std::ostringstream line; line << std::setprecision(17);
    line << "[slack-clause-cglp-source] attempt=" << i << " receiver=" << a.source.receiver
      << " resource=" << a.source.resource << " raw_resource_row=" << a.raw_resource << " donors=";
    log_list(line,a.source.donors); line << " weights="; log_list(line,a.source.weights);
    line << " valid=" << a.valid << " terms=" << a.terms << " expected_terms=" << a.expected_terms
      << " math_violation=" << a.math_violation << " actual_violation=" << a.actual_violation
      << " appended=" << a.appended << " reason=" << a.reason << '\n'; std::cout << line.str();
  }
  std::ostringstream line; line << std::setprecision(17)
    << (explicit_source?"[slack-clause-cglp-explicit]":"[slack-clause-cglp-cuts]")
    << " matched=" << stats.matched << " added=" << stats.added << " row_limit=" << stats.row_limit << " cglp_calls=" << stats.cglp_calls
    << " cglp_solves=" << stats.cglp_solves << " certified_terms=" << stats.certified_terms << " expected_terms=" << stats.expected_terms
    << " selectors=" << stats.selectors << " algebra_candidates=" << stats.algebra_candidates << " clauses=" << stats.clauses
    << " probes=" << stats.probes << " captures=" << stats.captures << " final_capture=" << stats.final_capture
    << " direct_iterations=" << stats.simplex_iterations << " native_iterations=" << stats.native_iterations
    << " native_seconds=" << stats.native_seconds << " native_requested_seconds=" << stats.native_requested_seconds
    << " native_status=" << stats.native_status << " discovery_seconds=" << stats.discovery_seconds
    << " first_probe_objective=" << stats.first_probe_objective << " last_probe_objective=" << stats.last_probe_objective
    << " last_violation=" << stats.last_violation << " unit_added=0 slack_added=0 rank_added=0 radial_added=0"
    << " seconds=" << stats.seconds << " reason=" << reason << '\n'; std::cout << line.str(); return stats;
}
bool extract(const Data& d,int nx,const std::vector<double>& point,
             std::vector<double>& a,std::vector<double>& y) {
  if(point.size()<size_t(2*nx) || d.leader_column.size()!=size_t(d.item_count)) return false;
  a.resize(d.item_count); y.resize(d.item_count);
  for(int i=0;i<d.item_count;++i) {
    const double x=point[d.leader_column[i]],v=point[nx+i];
    if(!finite(x) || !finite(v) || x< -1e-5 || x>1+1e-5 || v< -1e-5 || v>1+1e-5) return false;
    a[i]=1-std::clamp(x,0.,1.); y[i]=std::clamp(v,0.,1.);
  }
  return true;
}
bool append(Highs& target,const Data& d,int nx,const slack_clause_cglp::CutResult& cut,
    const std::vector<double>& point,int ordinal,double& violation,
    std::set<std::vector<double>>& delivered,PublishedCut& published) {
  const int n=d.item_count;
  if(!cut.valid || cut.gamma.size()!=size_t(2*n) || !finite(cut.delta) || point.size()!=size_t(target.getNumCol())) return false;
  double tiny=1e-9; check(target.getOptionValue("small_matrix_value",tiny),"slack CGLP target threshold");
  tiny=std::nextafter(tiny,inf);
  long double rhs=cut.delta; std::map<int,double> entries;
  for(int i=0;i<n;++i) {
    if(!finite(cut.gamma[i]) || !finite(cut.gamma[n+i])) return false;
    // SAME represented gamma_a in coefficient and availability constant.
    entries[d.leader_column[i]]=-cut.gamma[i]; entries[nx+i]=cut.gamma[n+i];
    rhs=lo(rhs-cut.gamma[i]);
  }
  std::vector<HighsInt> indices; std::vector<double> values;
  for(const auto& e:entries) {
    if(std::abs(e.second)<=tiny) {
      // All original x,y are unit boxed by the verified raw gates.
      if(e.second>0) rhs=lo(rhs-e.second);
    } else { indices.push_back(e.first); values.push_back(e.second); }
  }
  const double lower=down(rhs); if(!finite(lower) || indices.empty()) return false;
  long double activity=0.;
  for(size_t j=0;j<indices.size();++j) {
    if(!finite(point[indices[j]])) return false;
    activity=hi(activity+hi((long double)values[j]*point[indices[j]]));
  }
  violation=down(lo((long double)lower-activity)); if(!(violation>1e-7)) return false;
  std::vector<double> key; key.reserve(2*indices.size()+1);
  for(size_t j=0;j<indices.size();++j) { key.push_back(double(indices[j])); key.push_back(values[j]); }
  key.push_back(lower); if(!delivered.insert(key).second) return false;
  const int row=target.getNumRow();
  check(target.addRow(lower,kHighsInf,indices.size(),indices.data(),values.data()),"slack CGLP original target row");
  check(target.passRowName(row,"slack_clause_cglp_"+std::to_string(ordinal)),"slack CGLP row name");
  if(target.getNumRow()!=row+1) return false;
  published.proof=cut; published.lower=lower; published.coefficients=values;
  for(HighsInt index:indices) published.original_columns.push_back(int(index));
  return true;
}
void charge(Stats& stats,const slack_clause_cglp::CutResult& cut,Attempt& a) {
  ++stats.cglp_calls; stats.cglp_solves+=cut.lp_solves; stats.simplex_iterations+=cut.simplex_iterations;
  stats.certified_terms+=cut.terms; stats.expected_terms+=cut.expected_terms;
  a.valid=cut.valid; a.terms=cut.terms; a.expected_terms=cut.expected_terms;
  if(cut.valid) a.source=cut.certificate.source;
  a.math_violation=cut.violation; a.reason=cut.reason;
}
int select_clause(const Data& d,const std::vector<Clause>& pool,const std::vector<double>& a,
    const std::vector<double>& y,const std::set<std::vector<int>>& tried,int max_blockers) {
  int selected=-1; long double best=-ldinf;
  for(int c=0;c<int(pool.size());++c) {
    const auto& s=pool[c]; if(int(s.donors.size())+2>max_blockers || tried.count(signature(s))) continue;
    if(!(a[s.receiver]-y[s.receiver]>1e-8)) continue;
    bool positive=true; long double donors=0.;
    for(int j:s.donors) { if(!(y[j]>1e-8)) positive=false; donors+=y[j]; }
    if(!positive) continue;
    long double load=0.; std::vector<long double> coeff(d.item_count,0.);
    for(const auto& e:d.follower_rows[s.resource]) { load+=(long double)e.value*y[e.column]; coeff[e.column]=(long double)e.value/d.b[s.resource]; }
    const long double slack=1-load/d.b[s.resource]; if(!(slack>1e-8)) continue;
    coeff[s.receiver]+=1; for(int j:s.donors) coeff[j]-=1;
    long double norm=1; for(long double v:coeff) norm+=std::abs(v);
    const long double score=(a[s.receiver]-y[s.receiver]+donors+slack-s.donors.size()-1)/norm;
    if(selected<0 || score>best || (score==best && signature(s)<signature(pool[selected]))) { best=score; selected=c; }
  }
  return selected;
}
}
bool enabled() { return util::hbs_env_on("HBS_SLACK_CLAUSE_CGLP_CUTS",false); }
int root_row_limit() {
  const char* value=std::getenv("HBS_SLACK_CLAUSE_CGLP_MAXROWS"); if(!value || !*value) return 3;
  char* end=nullptr; const long count=std::strtol(value,&end,10);
  return end && !*end && count>=0 && count<=3?int(count):3;
}
Stats add_clause_cut(Highs& target,const util::InstanceData& raw,const util::InstanceData& built,int first,
    const Clause& source,const std::vector<double>& a,const std::vector<double>& y,double wall_cap,const Settings& o) {
  Stats stats; stats.enabled=true; stats.row_limit=1; const auto start=Clock::now(); std::vector<Attempt> attempts;
  auto finish=[&](const std::string& why) { return report(stats,start,why,attempts,true); };
  if(!allowance(o,wall_cap)) return finish("no explicit slack CGLP allowance");
  const double cap=std::min({10.,o.time_limit,wall_cap});
  auto remaining=[&]() { return cap-elapsed(start); };
  try {
    const auto binding=bind(target,raw,built,first,o); if(!binding.valid) return finish(binding.reason);
    stats.matched=true;
    if(!(remaining()>0)) return finish("explicit slack CGLP binding exhausted allowance");
    const auto cut=slack_clause_cglp::separate(binding.data,source,a,y,remaining(),math_settings(o,remaining(),std::min(200000LL,o.max_simplex_iterations)));
    Attempt attempt; attempt.source=source;
    if(source.resource>=0 && source.resource<int(binding.data.follower_row.size())) attempt.raw_resource=binding.data.follower_row[source.resource];
    charge(stats,cut,attempt);
    std::vector<double> point(target.getNumCol(),0.);
    if(a.size()==size_t(binding.data.item_count) && y.size()==a.size()) for(int i=0;i<binding.data.item_count;++i) {
      point[binding.data.leader_column[i]]=1-a[i]; point[raw.ul_num_primal_vars+i]=y[i];
    }
    std::set<std::vector<double>> delivered; PublishedCut published;
    if(remaining()>0 && append(target,binding.data,raw.ul_num_primal_vars,cut,point,0,attempt.actual_violation,delivered,published)) {
      ++stats.added; stats.published.push_back(std::move(published)); attempt.appended=true; stats.last_violation=attempt.actual_violation;
    }
    attempts.push_back(std::move(attempt)); return finish(stats.added?"explicit certified slack CGLP row published":"explicit slack CGLP row unviolated or refused");
  } catch(const std::exception& error) { return finish(error.what()); }
}
Stats add_root_cuts(Highs& target,const util::InstanceData& raw,const util::InstanceData& built,int first,
    double wall_cap,const Settings& o) {
  Stats stats; stats.row_limit=std::max(0,std::min(3,o.max_rows)); stats.enabled=enabled(); if(!stats.enabled) return stats;
  const auto start=Clock::now(); std::vector<Attempt> attempts;
  auto finish=[&](const std::string& why) { return report(stats,start,why,attempts); };
  if(!allowance(o,wall_cap)) return finish("no slack CGLP root allowance");
  const double cap=std::min({10.,o.time_limit,wall_cap}); const long long limit=std::min(200000LL,o.max_simplex_iterations);
  auto remaining=[&]() { return cap-elapsed(start); };
  auto iterations=[&]() { return limit-stats.simplex_iterations; };
  try {
    if(util::aux_lp_backend(target)!=LpBackendKind::kHiGHS) return finish("slack CGLP requires native HiGHS auxiliary backend");
    const auto binding=bind(target,raw,built,first,o); if(!binding.valid) return finish(binding.reason);
    stats.matched=true; const auto& d=binding.data; const int nx=raw.ul_num_primal_vars;
    std::vector<Clause> pool; std::set<std::vector<int>> pooled,tried;
    std::set<std::vector<double>> delivered; std::vector<double> point,a,y; bool need_probe=true,need_mining=false;
    auto capture=[&]() {
      if(!(remaining()>0)) return false;
      ++stats.probes; const auto probe=resource_core_price_floor::capture_native_first_lp(target,std::min({.5,o.probe_time_limit,remaining()}));
      stats.native_iterations+=probe.iterations; stats.native_seconds+=probe.seconds;
      stats.native_requested_seconds+=probe.requested_seconds; stats.native_status=probe.status;
      if(!probe.valid || !extract(d,nx,probe.point,a,y)) return false;
      point=probe.point; ++stats.captures; stats.final_capture=stats.added>0; long double objective=0.;
      for(int i=0;i<d.item_count;++i) objective+=(long double)d.p[i]*point[nx+i];
      stats.last_probe_objective=double(objective); if(stats.captures==1) stats.first_probe_objective=double(objective);
      return true;
    };
    while(stats.cglp_calls<std::min(3,o.max_cglps) && stats.added<std::min(3,o.max_rows) && remaining()>0 && iterations()>0) {
      if(need_probe) {
        if(!capture()) return finish("native first-root point unavailable");
        tried.clear(); need_probe=false; need_mining=true;
      }
      if(need_mining && pool.size()<size_t(std::min(100,o.max_clauses)) && stats.selectors<std::min(100,o.max_selectors) && stats.discovery_seconds<2.) {
        const auto discovery_start=Clock::now();
        conic_exchange_cuts::Settings select; select.slack_assisted=true; select.max_cuts=20;
        select.max_items=std::min(128,o.max_items); select.max_resources=std::min(32,o.max_resources);
        select.max_selectors=std::min(100,o.max_selectors)-stats.selectors; select.max_simplex_iterations=int(iterations());
        select.time_limit=std::min({1.5,remaining(),2.-stats.discovery_seconds});
        const auto sources=conic_exchange_cuts::separate(d,a,y,select.time_limit,select);
        stats.selectors+=sources.selector_solves; stats.simplex_iterations+=sources.simplex_iterations;
        const double discovery_left=2.-stats.discovery_seconds-elapsed(discovery_start);
        if(remaining()>0 && discovery_left>0 && stats.algebra_candidates<std::min(10000,o.max_candidates)) {
          const auto collected=conic_exchange_cuts::collect_slack_clauses(d,sources.candidate_directions,a,y,
              std::min({.5,remaining(),discovery_left}),std::min(100,o.max_clauses)-int(pool.size()),
              std::min(10000,o.max_candidates)-stats.algebra_candidates);
          stats.algebra_candidates+=collected.candidates;
          for(const auto& clause:collected.candidate_clauses) if(pooled.insert(signature(clause)).second) pool.push_back(clause);
        }
        stats.discovery_seconds+=elapsed(discovery_start); stats.clauses=pool.size();
      }
      need_mining=false;
      if(!(remaining()>0) || iterations()<=0) return finish("slack CGLP allowance exhausted after discovery");
      const int selected=select_clause(d,pool,a,y,tried,o.max_blockers);
      if(selected<0) return finish("no eligible independently certified slack clause in current native pool");
      const Clause& clause=pool[selected]; tried.insert(signature(clause));
      const auto cut=slack_clause_cglp::separate(d,clause,a,y,remaining(),math_settings(o,remaining(),iterations()));
      Attempt attempt; attempt.source=clause; attempt.raw_resource=d.follower_row[clause.resource]; charge(stats,cut,attempt);
      PublishedCut published;
      if(remaining()>0 && append(target,d,nx,cut,point,stats.added,attempt.actual_violation,delivered,published)) {
        ++stats.added; stats.published.push_back(std::move(published)); stats.final_capture=0; stats.last_violation=attempt.actual_violation; attempt.appended=true; need_probe=true;
      }
      attempts.push_back(std::move(attempt));
    }
    if(need_probe && stats.added>0 && remaining()>0 && capture()) stats.final_capture=1;
    return finish("bounded native slack-clause CGLP preparation completed");
  } catch(const std::exception& error) { return finish(error.what()); }
}
}
