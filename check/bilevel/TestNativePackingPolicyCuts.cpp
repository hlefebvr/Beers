#include <Highs.h>
#include <bilevel/core/native_packing_policy_cuts.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <limits>
#include "TestUtil.hpp"
namespace policy=highs::bilevel::core::native_packing_policy_cuts;
namespace price=highs::bilevel::core::vector_price_bound;
namespace binding_api=highs::bilevel::core::packing_price_mixing_cuts;
namespace util=highs::bilevel::util;
using hbs_test::check;
namespace {
price::Data toy() {
  price::Data d; d.item_count=2; d.p={1.5,1.};
  d.follower_rows={{{0,3.},{1,1.}},{{0,1.},{1,3.}}}; d.b={4.,3.}; return d;
}
util::InstanceData fixture(bool binary=false,double first_profit=1.5) {
  util::InstanceData r; r.num_primal_vars=4; r.ul_num_primal_vars=r.ll_num_primal_vars=2;
  r.ul_num_primal_constraints=1; r.ll_num_primal_constraints=4; r.num_primal_constraints=5;
  r.constraint_sense={'>','<','<','<','<'}; r.primal_vars.resize(4);
  // Reversed gate partners and asymmetric raw leader budget x0+2x1<=2.
  r.A.add_entry(0,0,-1.); r.A.add_entry(1,0,-2.); r.a.add_entry(0,-2.);
  r.D.add_entry(2,1,3.); r.D.add_entry(3,1,1.); r.b.add_entry(1,4.);
  r.D.add_entry(2,2,1.); r.D.add_entry(3,2,3.); r.b.add_entry(2,3.);
  for(int i=0;i<2;++i) {
    r.primal_vars.add_entry(i,0.,1.,binary?'B':'C',"x"+std::to_string(i));
    r.primal_vars.add_entry(2+i,0.,kHighsInf,'C',"y"+std::to_string(i));
    r.C.add_entry(1-i,3+i,1.); r.D.add_entry(2+i,3+i,1.); r.b.add_entry(3+i,1.);
    r.du.add_entry(2+i,i==0?first_profit:1.); r.dl.add_entry(2+i,i==0?first_profit:1.);
    r.ll_var_with_lb_idxs.push_back(2+i);
  }
  r.ll_num_var_with_lb=2; return r;
}
void build(Highs& h,const util::InstanceData& r) {
  util::hgs_init(h); util::ModelBuilder::hpr(h,r); util::ModelBuilder::dual_lower_level(h,r,4);
  for(int j=0;j<4;++j) check(h.addComplementarityRowPair(1+j,4+j)==HighsStatus::kOk,"register original row pairs");
  for(int j=0;j<2;++j) check(h.addComplementarityPair(2+j,4+r.lb_dual_pos(j),false)==HighsStatus::kOk,"register genuine lower-bound pairs");
}
bool stored_row_matches(const Highs& h,const policy::PublishedCut& cut) {
  auto lp=h.getLp(); lp.a_matrix_.ensureRowwise();
  const int row=lp.num_row_-1;
  if(lp.row_lower_[row]!=cut.lower || lp.row_upper_[row]!=kHighsInf ||
      lp.a_matrix_.start_[row+1]-lp.a_matrix_.start_[row]!=HighsInt(cut.coefficients.size())) return false;
  for(size_t k=0;k<cut.coefficients.size();++k) {
    const auto pos=lp.a_matrix_.start_[row]+k;
    if(lp.a_matrix_.index_[pos]!=cut.original_columns[k] || lp.a_matrix_.value_[pos]!=cut.coefficients[k]) return false;
  }
  return true;
}
bool follower_grid(const policy::PublishedCut& cut,int& count) {
  count=0;
  for(int i=0;i<=4;++i) for(int j=0;j<=4;++j) {
    const double a0=i/4.,a1=j/4.; if(2*a0+a1<1) continue;
    // Resource1 density:1.5/1>1/3; resource0 redundant on unit boxes
    // after item0 first. This gives an independently known optimum.
    const double y0=a0,y1=std::min(a1,1-a0/3.);
    if(y0+3*y1>3+1e-12||3*y0+y1>4+1e-12) return false;
    const std::vector<double> point{1-a1,1-a0,y0,y1};
    double activity=0;
    for(size_t k=0;k<cut.original_columns.size();++k) activity+=cut.coefficients[k]*point[cut.original_columns[k]];
    if(activity<cut.lower-1e-10) return false;
    ++count;
  }
  return true;
}
bool optimal_native_policy(const policy::PublishedCut& cut) {
  if(cut.source_availability.size()!=2 || cut.source_follower.size()!=2 ||
      cut.certificate.q.size()!=2) return false;
  // Enumerate the vertices of the TRUE fixture policy polytope directly.
  // This deliberately uses neither another LP builder nor the returned
  // resource rows: a shifted sparse-matrix start must change the answer.
  const std::array<std::array<long double,3>,6> rows{{
    {{-1,0,0}},{{0,-1,0}},{{1,0,1}},{{0,1,1}},{{3,1,4}},{{1,3,3}}
  }};
  const long double c0=1.5L*cut.source_availability[0],c1=cut.source_availability[1];
  if(!(c0+c1>0)) return false;
  auto feasible=[&](long double q0,long double q1) {
    for(const auto& r:rows) if(r[0]*q0+r[1]*q1>r[2]+1e-12L) return false;
    return true;
  };
  long double optimum=0;
  for(size_t i=0;i<rows.size();++i) for(size_t j=i+1;j<rows.size();++j) {
    const auto& r=rows[i]; const auto& s=rows[j];
    const long double det=r[0]*s[1]-r[1]*s[0];
    if(det==0) continue;
    const long double q0=(r[2]*s[1]-r[1]*s[2])/det;
    const long double q1=(r[0]*s[2]-r[2]*s[0])/det;
    if(feasible(q0,q1)) optimum=std::max(optimum,c0*q0+c1*q1);
  }
  const auto& q=cut.certificate.q;
  const long double actual=c0*q[0]+c1*q[1];
  return feasible(q[0],q[1]) && std::abs(actual-optimum)<=1e-9L;
}
}
int main() {
  const auto d=toy();
  const auto certified=policy::certify_policy(d,{1.,2./3.});
  check(certified.valid && certified.nonzeros==2 && certified.q.size()==2 &&
        certified.availability.size()==2 && certified.q[0]<=1. &&
        certified.q[0]+3*certified.q[1]<=3.,
        "independent outward arithmetic certifies a feasible represented diagonal policy");
  const auto repaired=policy::certify_policy(d,{3.,3.});
  check(repaired.valid && repaired.rescaled && repaired.q[0]<=1 && repaired.q[1]<=1 &&
        3*repaired.q[0]+repaired.q[1]<=4. && repaired.q[0]+3*repaired.q[1]<=3.,
        "infeasible finite guidance is scaled downward and rechecked instead of trusted");
  for(int i=0;i<2;++i) check(certified.availability[i]<=d.p[i]*certified.q[i],
        "represented profit coefficient rounds down from certified policy profit");
  check(!policy::certify_policy(d,{-1.,1.}).valid &&
        !policy::certify_policy(d,{std::numeric_limits<double>::quiet_NaN(),1.}).valid &&
        !policy::certify_policy(d,{1.}).valid,"negative/nonfinite/malformed policy guidance refuses");
  auto bad=d; bad.follower_rows[0]={{1,1.},{0,3.}};
  check(!policy::certify_policy(bad,{1.,1.}).valid,"unsorted raw resource coordinates refuse before arithmetic");
  std::fenv_t environment; const bool saved=std::fegetenv(&environment)==0;
  const int saved_rounding=std::fegetround();
  auto tiny=d; tiny.p[0]=std::numeric_limits<double>::denorm_min();
  const auto underflow=policy::certify_policy(tiny,{.25,0.});
  check(underflow.valid && underflow.availability[0]==0. && underflow.q[0]==.25,
        "positive profit product underflow safely yields a zero coefficient");
  const bool changed=std::fesetround(FE_UPWARD)==0;
  const auto wrong_rounding=policy::certify_policy(d,{1.,.5});
  const bool restored=saved?std::fesetenv(&environment)==0:std::fesetround(saved_rounding)==0;
  check(saved && changed && restored && !wrong_rounding.valid,
        "non-nearest arithmetic refuses and full process floating environment is restored");

  const auto raw=fixture(); Highs target; build(target,raw);
  const auto binding=binding_api::bind_original_kkt(target,raw,raw,4);
  check(binding.valid && binding.data.leader_column==std::vector<int>({1,0}) &&
        binding.data.leader_rows[0][0].value==2. && binding.data.leader_rows[0][1].value==1.,
        "strict original binding detects reversed gates and asymmetric follower-order budgets");
  const auto rows=target.getNumRow(),cols=target.getNumCol();
  const auto pairs=target.getLp().bilevel_.pairs.size(),row_pairs=target.getLp().bilevel_.row_pairs.size();
  const auto integrality=target.getLp().integrality_;
  const std::vector<double> a{1.,1.},y{.375,.875},q{1.,2./3.};
  unsetenv("HBS_NATIVE_DIAGONAL_POLICY_CUTS");
  const auto off=policy::add_root_cuts(target,raw,raw,4,5.);
  check(!off.enabled && !off.matched && off.direct_lps==0 && off.probes==0 && target.getNumRow()==rows,
        "default-off control does no binding, LP, probe or mutation");
  setenv("HBS_NATIVE_DIAGONAL_POLICY_CUTS","1",1);
  policy::Settings zero; zero.max_rows=0;
  const auto skipped=policy::add_root_cuts(target,raw,raw,4,5.,zero);
  check(!skipped.matched && skipped.direct_lps==0 && skipped.probes==0 && target.getNumRow()==rows,
        "zero row budget returns before binding/probe/LP/mutation");
  const auto no_wall=policy::add_policy_cut(target,raw,raw,4,q,a,y,0.);
  check(!no_wall.matched && no_wall.added==0 && target.getNumRow()==rows,
        "zero explicit wall allowance returns before binding or certificate work");
  policy::Settings no_iterations; no_iterations.max_simplex_iterations=0;
  check(!policy::add_root_cuts(target,raw,raw,4,5.,no_iterations).matched,
        "zero direct iteration budget returns before any native probe");
  const auto one=policy::add_policy_cut(target,raw,raw,4,q,a,y,5.);
  check(one.matched && one.added==1 && one.direct_lps==0 && one.probes==0 && one.published.size()==1 &&
        one.last_violation>.7 && target.getNumRow()==rows+1 && target.getNumCol()==cols,
        "explicit publisher recertifies and adds one violated diagonal policy row without an LP");
  check(target.getLp().bilevel_.pairs.size()==pairs && target.getLp().bilevel_.row_pairs.size()==row_pairs &&
        target.getLp().integrality_==integrality,
        "publication leaves columns, variable types and complementarity annotations untouched");
  if(one.published.size()==1) {
    const auto& cut=one.published[0]; int count=0;
    const auto p0=std::find(cut.original_columns.begin(),cut.original_columns.end(),0);
    const auto p1=std::find(cut.original_columns.begin(),cut.original_columns.end(),1);
    check(p0!=cut.original_columns.end() && p1!=cut.original_columns.end() &&
          cut.coefficients[p1-cut.original_columns.begin()]>cut.coefficients[p0-cut.original_columns.begin()],
          "asymmetric policy coefficients map to reversed raw leader partners exactly once");
    check(follower_grid(cut,count) && count==19,
          "published row retains all19 independently known optimal followers on allowed quarter-grid");
    check(one.data.p==d.p && cut.certificate.q.size()==2 && cut.certificate.availability.size()==2,
          "proof payload retains canonical raw packing data, feasible q and actual mapped row");
    check(cut.source_availability==a && cut.source_follower==y,
          "published payload retains the actual availability and follower source point");
  }
  Highs tiny_c_target; build(tiny_c_target,raw);
  const auto tiny_c=policy::add_policy_cut(tiny_c_target,raw,raw,4,{1e-12,.5},a,{0.,0.},5.);
  check(tiny_c.added==1 && tiny_c.published.size()==1,
        "tiny availability case reaches actual row publication");
  if(tiny_c.published.size()==1) {
    const auto& cut=tiny_c.published[0];
    const auto coefficient=std::find(cut.original_columns.begin(),cut.original_columns.end(),1);
    check(cut.certificate.q[0]>0 && cut.certificate.availability[0]==0 &&
          coefficient==cut.original_columns.end() && cut.lower<=cut.certificate.availability[1] &&
          stored_row_matches(tiny_c_target,cut),
          "actual backend row omits tiny availability on both sides using the represented payload");
  }
  const double tiny_profit=1e-10;
  const auto tiny_p_raw=fixture(false,tiny_profit); Highs tiny_p_target; build(tiny_p_target,tiny_p_raw);
  const auto tiny_p=policy::add_policy_cut(tiny_p_target,tiny_p_raw,tiny_p_raw,4,{1.,.5},a,{0.,0.},5.);
  check(tiny_p.added==1 && tiny_p.published.size()==1,
        "tiny follower-profit case reaches actual row publication");
  if(tiny_p.published.size()==1) {
    const auto& cut=tiny_p.published[0];
    check(std::find(cut.original_columns.begin(),cut.original_columns.end(),2)==cut.original_columns.end() &&
          cut.lower<=cut.certificate.availability[1]-tiny_profit &&
          cut.lower>cut.certificate.availability[1]-2*tiny_profit &&
          stored_row_matches(tiny_p_target,cut),
          "actual backend row omits tiny positive follower profit and compensates RHS with raw unit bound");
  }
  auto stale=raw; stale.b.clear();
  for(int i=0;i<raw.b.num_nonzeros();++i) stale.b.add_entry(raw.b.index(i),raw.b.value(i)*.5);
  const auto stale_result=policy::add_policy_cut(target,raw,stale,4,q,a,y,5.);
  check(!stale_result.matched && stale_result.added==0 && target.getNumRow()==rows+1,
        "raw/built capacity mismatch refuses instead of using a stale packing certificate");
  Highs binary_target; const auto binary=fixture(true); build(binary_target,binary);
  check(!policy::add_policy_cut(binary_target,binary,binary,4,q,a,y,5.).matched,
        "strict proof boundary refuses integer leader models");
  Highs native_target; build(native_target,raw);
  const auto native=policy::add_root_cuts(native_target,raw,raw,4,5.);
  check(native.matched && native.probes>=1 && native.probes<=2 && native.captures>=1 && native.direct_lps==1 &&
        native.simplex_iterations<=200000 && native.added==1 && native.published.size()==1 &&
        native.final_capture==1 && native.last_probe_objective>native.first_probe_objective+.1 &&
        stored_row_matches(native_target,native.published[0]),
        "actual native FIRST producer publishes a row and recaptures a stronger first-LP objective");
  check(native.published.size()==1 && optimal_native_policy(native.published[0]),
        "native selected policy maximizes source availability demand over independently enumerated true packing vertices");
  Highs few_target; build(few_target,raw); policy::Settings few_settings; few_settings.max_rows=3;
  const auto few=policy::add_root_cuts(few_target,raw,raw,4,5.,few_settings);
  check(few.added>=2 && few.added<=3 && few.direct_lps<=3 && few.probes<=4 &&
        few.simplex_iterations<=200000 && few.published.size()==size_t(few.added),
        "few-row native producer exercises later-source guidance within all direct-LP and capture caps");
  for(const auto& cut:few.published)
    check(optimal_native_policy(cut),
          "every native policy maximizes its retained source demand over the true two-resource packing polytope");
  if(!few.published.empty() && !native.published.empty())
    check(few.published[0].original_columns==native.published[0].original_columns &&
          few.published[0].coefficients==native.published[0].coefficients &&
          few.published[0].lower==native.published[0].lower,
          "one-row and few-row producers preserve the identical first-row prefix");
  setenv("HBS_NATIVE_DIAGONAL_POLICY_MAXROWS","0",1); check(policy::root_row_limit()==0,"zero configured row cap is accepted");
  setenv("HBS_NATIVE_DIAGONAL_POLICY_MAXROWS","4",1); check(policy::root_row_limit()==1,"invalid configured row cap restores default1");
  unsetenv("HBS_NATIVE_DIAGONAL_POLICY_MAXROWS"); unsetenv("HBS_NATIVE_DIAGONAL_POLICY_CUTS");
  return hbs_test::failures?1:0;
}
