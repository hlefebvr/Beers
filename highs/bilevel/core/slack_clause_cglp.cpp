#include <bilevel/core/slack_clause_cglp.h>
#include <Highs.h>
#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include "mip/HighsAuxiliarySolve.h"

namespace highs::bilevel::core::slack_clause_cglp {
namespace {
using Data = vector_price_bound::Data;
using Clock = std::chrono::steady_clock;
constexpr long double ldinf = std::numeric_limits<long double>::infinity();
constexpr double inf = std::numeric_limits<double>::infinity();
long double lo(long double value) { return std::nextafter(value,-ldinf); }
long double hi(long double value) { return std::nextafter(value,ldinf); }
double down(long double value) { return value==0 ? 0. : std::nextafter(static_cast<double>(value),-inf); }
double up(long double value) { return value==0 ? 0. : std::nextafter(static_cast<double>(value),inf); }
bool finite(double value) { return std::isfinite(value) && std::abs(value)<kHighsInf; }
bool ieee() {
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::numeric_limits<double>::is_iec559 &&
      std::numeric_limits<long double>::is_iec559 && std::fegetround()==FE_TONEAREST;
#endif
}
double elapsed(Clock::time_point start) { return std::chrono::duration<double>(Clock::now()-start).count(); }
void check(HighsStatus status,const char* why) { if(status==HighsStatus::kError) throw std::runtime_error(why); }
using Row = ProofRow;
struct Domain {
  int n=0;
  std::vector<Row> rows,branches;
  conic_exchange_cuts::SlackCertificate source;
};

bool normalize(Row& row) {
  double size=std::max(1.,std::abs(row.rhs));
  if(!finite(row.rhs)) return false;
  for(double v:row.value) { if(!finite(v)) return false; size=std::max(size,std::abs(v)); }
  double scale=1.;
  while(scale<size) { scale*=2.; if(!std::isfinite(scale)) return false; }
  for(double& v:row.value) {
    const double scaled=v/scale;
    if(!std::isfinite(scaled) || (v!=0 && (scaled==0 || scaled*scale!=v))) return false;
    v=scaled;
  }
  const double rhs=row.rhs/scale;
  if(!std::isfinite(rhs) || (row.rhs!=0 && (rhs==0 || rhs*scale!=row.rhs))) return false;
  row.rhs=rhs; return true;
}
bool build(const Data& d,const conic_exchange_cuts::SlackCertificate& source,
           const std::vector<double>& a,const std::vector<double>& y,const Settings& o,
           Domain& domain,std::string& why) {
  auto refuse=[&](const char* s) { why=s; return false; };
  const int n=d.item_count, k=int(d.follower_rows.size());
  if(!ieee()) return refuse("slack CGLP requires round-to-nearest IEEE arithmetic");
  if(n<=0 || n>std::min(128,o.max_items) || k<=0 || k>std::min(32,o.max_resources) ||
     d.p.size()!=size_t(n) || d.b.size()!=size_t(k) || d.d.size()!=d.leader_rows.size() ||
     o.max_leader_budgets<0 || d.leader_rows.size()>size_t(std::min(64,o.max_leader_budgets)) ||
     a.size()!=size_t(n) || y.size()!=size_t(n))
    return refuse("slack CGLP data/guidance dimensions or allowance refused");
  for(int i=0;i<n;++i)
    if(!finite(d.p[i]) || d.p[i]<=0 || !finite(a[i]) || a[i]<0 || a[i]>1 ||
       !finite(y[i]) || y[i]<0 || y[i]>1)
      return refuse("slack CGLP requires positive profits and finite boxed guidance");
  if(!d.leader_column.empty()) {
    if(d.leader_column.size()!=size_t(n)) return refuse("slack CGLP leader mapping dimension refused");
    std::vector<bool> seen(n,false);
    for(int c:d.leader_column) {
      if(c<0 || c>=n || seen[c]) return refuse("slack CGLP leader mapping is not bijective");
      seen[c]=true;
    }
  }
  if(!d.follower_row.empty() || !d.cap_row.empty()) {
    if(d.follower_row.size()!=size_t(k) || d.cap_row.size()!=size_t(n))
      return refuse("slack CGLP original follower row maps are incomplete");
    std::vector<bool> seen(n+k,false);
    for(const auto* map:{&d.follower_row,&d.cap_row}) for(int r:*map) {
      if(r<0 || r>=n+k || seen[r]) return refuse("slack CGLP original follower row maps overlap or repeat");
      seen[r]=true;
    }
  }
  for(int side=0;side<2;++side) {
    const auto& rows=side ? d.follower_rows:d.leader_rows;
    const auto& bounds=side ? d.b:d.d;
    for(size_t r=0;r<rows.size();++r) {
      if(!finite(bounds[r]) || bounds[r]<0 || (side && bounds[r]==0) || rows[r].empty())
        return refuse("slack CGLP packing row/capacity refused");
      int previous=-1;
      for(const auto& e:rows[r]) {
        if(e.column<=previous || e.column>=n || !finite(e.value) || e.value<0)
          return refuse("slack CGLP packing coordinates must be sorted unique and nonnegative");
        previous=e.column;
      }
    }
  }
  if(source.donors.size()>size_t(6) || o.max_blockers<3 || o.max_blockers>8)
    return refuse("slack CGLP blocker allowance refused");
  const auto clause=conic_exchange_cuts::certify_slack(d,source.receiver,source.donors,source.weights,source.resource);
  if(!clause.valid || clause.donors.size()+2>size_t(o.max_blockers))
    return refuse("slack CGLP source direction failed independent certification");
  domain.n=n; domain.source=clause;
  for(size_t r=0;r<d.leader_rows.size();++r) {
    Row row; long double rhs=d.d[r];
    for(const auto& e:d.leader_rows[r]) {
      if(e.value==0) continue;
      row.index.push_back(e.column); row.value.push_back(-e.value);
      rhs=hi(rhs-e.value);
    }
    row.rhs=up(rhs);
    if(!normalize(row)) return refuse("slack CGLP leader row normalization refused");
    domain.rows.push_back(std::move(row));
  }
  for(int r=0;r<k;++r) {
    Row row; row.rhs=d.b[r];
    for(const auto& e:d.follower_rows[r]) if(e.value!=0) {
      row.index.push_back(n+e.column); row.value.push_back(e.value);
    }
    if(!normalize(row)) return refuse("slack CGLP follower row normalization refused");
    domain.rows.push_back(std::move(row));
  }
  for(int i=0;i<n;++i) domain.rows.push_back({{i,n+i},{-1.,1.},0.});
  for(int i=0;i<2*n;++i) {
    domain.rows.push_back({{i},{-1.},0.}); domain.rows.push_back({{i},{1.},1.});
  }
  domain.branches.push_back({{clause.receiver,n+clause.receiver},{1.,-1.},0.});
  for(int j:clause.donors) domain.branches.push_back({{n+j},{1.},0.});
  Row residual; residual.rhs=-d.b[clause.resource];
  for(const auto& e:d.follower_rows[clause.resource]) if(e.value!=0) {
    residual.index.push_back(n+e.column); residual.value.push_back(-e.value);
  }
  if(!normalize(residual)) return refuse("slack CGLP branch normalization refused");
  domain.branches.push_back(std::move(residual)); return true;
}

CutResult certificate(const Domain& domain,const std::vector<std::vector<double>>& mu,
                      const std::vector<double>& a,const std::vector<double>& y) {
  CutResult out; out.expected_terms=int(domain.branches.size());
  auto refuse=[&](const char* why) { out.reason=why; return out; };
  if(mu.size()!=domain.branches.size()) return refuse("slack CGLP multiplier term count differs");
  std::vector<long double> common(2*domain.n,-ldinf); long double lower=ldinf;
  for(size_t t=0;t<mu.size();++t) {
    if(mu[t].size()!=domain.rows.size()+1) return refuse("slack CGLP multiplier row count differs");
    std::vector<long double> coefficients(2*domain.n,0.); long double rhs=0.;
    for(size_t r=0;r<mu[t].size();++r) {
      const double weight=mu[t][r];
      if(!finite(weight) || weight<0) return refuse("slack CGLP multiplier is negative or nonfinite");
      if(weight==0) continue;
      const auto& row=r<domain.rows.size() ? domain.rows[r]:domain.branches[t];
      if(row.rhs!=0) rhs=lo(rhs+lo(-(long double)weight*row.rhs));
      for(size_t k=0;k<row.index.size();++k) if(row.value[k]!=0)
        coefficients[row.index[k]]=hi(coefficients[row.index[k]]+hi(-(long double)weight*row.value[k]));
    }
    for(int j=0;j<2*domain.n;++j) {
      if(!std::isfinite(coefficients[j])) return refuse("slack CGLP coefficient interval overflow");
      common[j]=std::max(common[j],coefficients[j]);
    }
    if(!std::isfinite(rhs)) return refuse("slack CGLP RHS interval overflow");
    lower=std::min(lower,rhs); ++out.terms;
  }
  out.gamma.resize(2*domain.n);
  for(int j=0;j<2*domain.n;++j) {
    out.gamma[j]=up(common[j]);
    if(!finite(out.gamma[j])) return refuse("slack CGLP represented coefficient refused");
  }
  out.delta=down(lower);
  if(!finite(out.delta)) return refuse("slack CGLP represented RHS refused");
  long double activity=0.;
  for(int j=0;j<2*domain.n;++j) {
    const double point=j<domain.n ? a[j]:y[j-domain.n];
    if(point!=0 && out.gamma[j]!=0) activity=hi(activity+hi((long double)out.gamma[j]*point));
  }
  out.violation=down(lo((long double)out.delta-activity));
  if(!finite(out.violation)) return refuse("slack CGLP represented activity refused");
  out.certificate.item_count=domain.n;
  out.certificate.source=domain.source;
  out.certificate.common=domain.rows; out.certificate.branches=domain.branches;
  out.certificate.multipliers=mu;
  out.valid=true; out.reason="all-term outward nonnegative Farkas common row certified"; return out;
}
}  // namespace

CutResult certify(const Data& data,const conic_exchange_cuts::SlackCertificate& source,
                  const std::vector<std::vector<double>>& multipliers,
                  const std::vector<double>& a,const std::vector<double>& y,const Settings& settings) {
  const auto start=Clock::now(); Domain domain; CutResult out;
  if(build(data,source,a,y,settings,domain,out.reason)) out=certificate(domain,multipliers,a,y);
  out.seconds=elapsed(start); return out;
}

CutResult separate(const Data& data,const conic_exchange_cuts::SlackCertificate& source,
                   const std::vector<double>& a,const std::vector<double>& y,double wall_cap,
                   const Settings& settings) {
  const auto start=Clock::now(); CutResult out;
  auto finish=[&](const std::string& why) { out.reason=why; out.seconds=elapsed(start); return out; };
  if(std::isnan(wall_cap) || wall_cap<=0 || !std::isfinite(settings.time_limit) ||
     settings.time_limit<=0 || settings.max_simplex_iterations<=0)
    return finish("no slack CGLP root allowance");
  if(auxiliarySolveThreads()!=1)
    return finish("slack CGLP requires a one-thread auxiliary scheduler");
  const double allowance=std::min({1.,settings.time_limit,wall_cap});
  auto remaining=[&]() { return allowance-elapsed(start); };
  Domain domain;
  if(!build(data,source,a,y,settings,domain,out.reason)) return finish(out.reason);
  out.expected_terms=int(domain.branches.size());
  if(!(remaining()>0)) return finish("slack CGLP allowance exhausted during preparation");
  try {
    const int d=2*domain.n, block=int(domain.rows.size())+1, terms=int(domain.branches.size());
    const int columns=2*d+1+terms*block, delta=2*d, equality_count=terms*d;
    std::vector<std::vector<std::pair<int,double>>> rows(equality_count+terms+1);
    for(int t=0;t<terms;++t) {
      const int base=2*d+1+t*block;
      for(int j=0;j<d;++j) { rows[t*d+j].push_back({j,1.}); rows[t*d+j].push_back({d+j,-1.}); }
      rows[equality_count+t].push_back({delta,1.});
      for(int r=0;r<block;++r) {
        const auto& source_row=r<block-1 ? domain.rows[r]:domain.branches[t];
        for(size_t k=0;k<source_row.index.size();++k)
          rows[t*d+source_row.index[k]].push_back({base+r,source_row.value[k]});
        if(source_row.rhs!=0) rows[equality_count+t].push_back({base+r,source_row.rhs});
      }
    }
    for(int j=0;j<2*d;++j) rows.back().push_back({j,1.});
    HighsLp lp; lp.num_col_=columns; lp.num_row_=int(rows.size());
    lp.col_cost_.assign(columns,0.); lp.col_lower_.assign(columns,0.); lp.col_upper_.assign(columns,kHighsInf);
    lp.col_lower_[delta]=-kHighsInf; lp.col_cost_[delta]=-1.;
    for(int j=0;j<d;++j) {
      const double point=j<domain.n ? a[j]:y[j-domain.n];
      lp.col_cost_[j]=point; lp.col_cost_[d+j]=-point;
    }
    lp.row_lower_.assign(rows.size(),-kHighsInf); lp.row_upper_.assign(rows.size(),0.);
    for(int r=0;r<equality_count;++r) lp.row_lower_[r]=0.;
    lp.row_upper_.back()=1.;
    lp.a_matrix_.format_=MatrixFormat::kRowwise; lp.a_matrix_.start_.assign(1,0);
    for(const auto& row:rows) {
      for(const auto& e:row) { lp.a_matrix_.index_.push_back(e.first); lp.a_matrix_.value_.push_back(e.second); }
      lp.a_matrix_.start_.push_back(lp.a_matrix_.index_.size());
    }
    Highs selector;
    check(selector.setOptionValue("output_flag",false),"slack CGLP quiet selector");
    check(selector.setOptionValue("solver","simplex"),"slack CGLP simplex selector");
    check(selector.setOptionValue("parallel","off"),"slack CGLP serial selector");
    check(selector.setOptionValue("threads",1),"slack CGLP selector thread limit");
    check(selector.setOptionValue("presolve","off"),"slack CGLP selector presolve");
    check(selector.setOptionValue("small_matrix_value",1e-12),"slack CGLP selector matrix threshold");
    check(selector.setOptionValue("primal_feasibility_tolerance",1e-9),"slack CGLP selector tolerance");
    check(selector.setOptionValue("dual_feasibility_tolerance",1e-9),"slack CGLP selector dual tolerance");
    check(selector.passModel(std::move(lp)),"slack CGLP selector model");
    if(!(remaining()>0)) return finish("slack CGLP allowance exhausted before solve");
    check(selector.setOptionValue("time_limit",remaining()),"slack CGLP remaining wall allowance");
    check(selector.setOptionValue("simplex_iteration_limit",std::min(200000,settings.max_simplex_iterations)),"slack CGLP remaining iterations");
    ++out.lp_solves; const auto status=selector.run();
    out.simplex_iterations=std::max<HighsInt>(0,selector.getInfo().simplex_iteration_count);
    if(!(remaining()>0)) return finish("slack CGLP allowance exhausted before certification");
    const auto& solution=selector.getSolution();
    if(status==HighsStatus::kError || !solution.value_valid || solution.col_value.size()!=size_t(columns))
      return finish("slack CGLP has no finite primal multiplier guidance");
    std::vector<std::vector<double>> multipliers(terms,std::vector<double>(block));
    for(int t=0;t<terms;++t) for(int r=0;r<block;++r) {
      const double value=solution.col_value[2*d+1+t*block+r];
      if(!finite(value)) return finish("slack CGLP multiplier guidance is nonfinite");
      multipliers[t][r]=std::max(0.,value);
    }
    auto certified=certificate(domain,multipliers,a,y);
    out.valid=certified.valid; out.gamma=std::move(certified.gamma); out.delta=certified.delta;
    out.violation=certified.violation; out.terms=certified.terms;
    out.certificate=std::move(certified.certificate);
    if(!(remaining()>0)) {
      out.valid=false; out.gamma.clear(); out.certificate=Certificate();
      return finish("slack CGLP allowance exhausted during certification");
    }
    return finish(certified.reason);
  } catch(const std::exception& e) { return finish(e.what()); }
}
}  // namespace highs::bilevel::core::slack_clause_cglp
