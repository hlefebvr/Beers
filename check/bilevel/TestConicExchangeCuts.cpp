#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>
#include <Highs.h>
#include <bilevel/core/conic_exchange_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"

namespace cuts = highs::bilevel::core::conic_exchange_cuts;
namespace vp = highs::bilevel::core::vector_price_bound;
namespace util = highs::bilevel::util;
using hbs_test::check;
namespace {
vp::Data example() {
  vp::Data d; d.item_count = 3; d.p = {1.5,1,1};
  d.follower_rows = {{{0,2},{1,3},{2,1}}, {{0,2},{1,1},{2,3}}}; d.b = {4,4};
  d.leader_rows = {{{0,1},{1,1},{2,1}}}; d.d = {1}; return d;
}
util::InstanceData mapped_raw(bool binary = false) {
  util::InstanceData raw; raw.num_primal_vars = 6;
  raw.ul_num_primal_vars = raw.ll_num_primal_vars = 3;
  raw.ul_num_primal_constraints = 1; raw.ll_num_primal_constraints = 5;
  raw.num_primal_constraints = 6; raw.constraint_sense = {'>','<','<','<','<','<'};
  raw.primal_vars.resize(6); raw.a.add_entry(0,-1);
  const int partner[] = {2,0,1}; const double p[] = {1.5,1,1};
  const int F[2][3] = {{2,3,1},{2,1,3}};
  // The model builder consumes the loader's row-ordered sparse streams.
  for (int s = 0; s < 2; ++s) {
    for (int j = 0; j < 3; ++j) raw.D.add_entry(3+j,1+s,F[s][j]);
    raw.b.add_entry(1+s,4);
  }
  for (int j = 0; j < 3; ++j) {
    raw.primal_vars.add_entry(j,0,1,binary ? 'B' : 'C',"x"+std::to_string(j));
    raw.primal_vars.add_entry(3+j,0,kHighsInf,'C',"y"+std::to_string(j));
    raw.A.add_entry(j,0,-1); raw.du.add_entry(3+j,p[j]); raw.dl.add_entry(3+j,p[j]);
    raw.C.add_entry(partner[j],3+j,1); raw.D.add_entry(3+j,3+j,1); raw.b.add_entry(3+j,1);
  }
  return raw;
}
vp::Data triangle_data() {
  vp::Data d; d.item_count=6; d.p={1.5,1.5,1.5,1,1,1};
  d.follower_rows={{{0,2},{1,2},{2,2},{3,2},{4,2},{5,2}}}; d.b={4}; return d;
}
util::InstanceData mapped_triangle_raw() {
  util::InstanceData raw; raw.num_primal_vars=12;
  raw.ul_num_primal_vars=raw.ll_num_primal_vars=6;
  raw.ul_num_primal_constraints=1; raw.ll_num_primal_constraints=9;
  raw.num_primal_constraints=10; raw.constraint_sense.assign(10,'<'); raw.constraint_sense[0]='>';
  raw.primal_vars.resize(12); raw.a.add_entry(0,-1);
  const int partner[]={5,3,4,2,0,1};
  const double F[3][6]={{.5,0,.5,1,0,0},{.5,.5,0,0,1,0},{0,.5,.5,0,0,1}};
  // ModelBuilder consumes each sparse matrix as a row-ordered stream.
  // Append every resource row before the later gate rows.
  for(int r=0;r<3;++r) {
    raw.b.add_entry(1+r,1);
    for(int j=0;j<6;++j) if(F[r][j]!=0) raw.D.add_entry(6+j,1+r,F[r][j]);
  }
  for(int j=0;j<6;++j) {
    raw.primal_vars.add_entry(j,0,1,'C',"tx"+std::to_string(j));
    raw.primal_vars.add_entry(6+j,0,kHighsInf,'C',"ty"+std::to_string(j));
    raw.A.add_entry(j,0,-1); const double p=j<3?1.5:1;
    raw.du.add_entry(6+j,p); raw.dl.add_entry(6+j,p);
    raw.C.add_entry(partner[j],4+j,1); raw.D.add_entry(6+j,4+j,1); raw.b.add_entry(4+j,1);
  }
  return raw;
}
vp::Data slack_data(bool tiny = false) {
  vp::Data d; d.item_count=tiny?3:2; d.p=tiny?std::vector<double>{1.5,1,.25}:std::vector<double>{1.5,1};
  d.follower_rows={{{0,3},{1,1}},{{0,1},{1,3}}}; d.b={4,3};
  if(tiny) d.follower_rows[0].push_back({2,1e-12}); return d;
}
vp::Data common_rank_data() {
  vp::Data d; d.item_count=4; d.p={1.5,1.,1.,1.5};
  d.follower_rows={{{0,2},{1,1},{2,1},{3,3}},{{0,1},{1,2},{2,1},{3,2}},
                   {{0,1},{1,1},{2,2},{3,2}}};
  d.b={3.,2.25,2.25}; d.leader_rows={{{0,1},{1,1},{2,1},{3,1}}}; d.d={3.5};
  return d;
}
util::InstanceData private_raw(bool triangle = false) {
  const int n=triangle ? 4 : 2, budgets=2, resources=6;
  const auto d=common_rank_data();
  util::InstanceData raw;
  raw.ul_num_primal_vars=raw.ll_num_primal_vars=n; raw.num_primal_vars=2*n;
  raw.ul_num_primal_constraints=budgets; raw.ll_num_primal_constraints=n+resources;
  raw.num_primal_constraints=budgets+resources+n;
  raw.constraint_sense.assign(raw.num_primal_constraints,'<'); raw.primal_vars.resize(2*n);
  for(int r=0;r<budgets;++r) {
    raw.constraint_sense[r]='>'; raw.a.add_entry(r,triangle ? -3.5 : -.5);
    for(int j=0;j<n;++j) raw.A.add_entry(j,r,-1.);
  }
  for(int r=0;r<resources;++r) {
    raw.b.add_entry(budgets+r,triangle ? d.b[r%3] : 1.);
    for(int j=0;j<n;++j)
      raw.D.add_entry(n+j,budgets+r,triangle ? d.follower_rows[r%3][j].value : 1.);
  }
  for(int j=0;j<n;++j) {
    raw.primal_vars.add_entry(j,0.,1.,'C',"px"+std::to_string(j));
    raw.primal_vars.add_entry(n+j,0.,kHighsInf,'C',"py"+std::to_string(j));
    const double p=triangle ? d.p[j] : 1.;
    raw.du.add_entry(n+j,p); raw.dl.add_entry(n+j,p);
    const int gate=budgets+resources+j;
    raw.C.add_entry(n-1-j,gate,1.); raw.D.add_entry(n+j,gate,1.); raw.b.add_entry(gate,1.);
  }
  return raw;
}
bool unchanged(const HighsLp& before,const Highs& target) {
  const auto& after=target.getLp();
  HighsGlobalCutMenuRegistration domain; domain.snapshot=before;
  domain.snapshot.a_matrix_.ensureRowwise(); std::string why;
  return before.num_row_==after.num_row_ && before.num_col_==after.num_col_ &&
      before.col_lower_==after.col_lower_ && before.col_upper_==after.col_upper_ &&
      before.row_lower_==after.row_lower_ && before.row_upper_==after.row_upper_ &&
      before.integrality_==after.integrality_ &&
      highsGlobalCutMenuSnapshotMatches(domain,after,why);
}
util::InstanceData mapped_slack_raw(bool tiny = false) {
  const auto d=slack_data(tiny); const int n=d.item_count;
  util::InstanceData raw; raw.num_primal_vars=2*n; raw.ul_num_primal_vars=raw.ll_num_primal_vars=n;
  raw.ul_num_primal_constraints=1; raw.ll_num_primal_constraints=n+2; raw.num_primal_constraints=n+3;
  raw.constraint_sense.assign(n+3,'<'); raw.constraint_sense[0]='>'; raw.primal_vars.resize(2*n);
  raw.a.add_entry(0,-1);
  for(int r=0;r<2;++r) {
    raw.b.add_entry(1+r,d.b[r]);
    for(const auto& e:d.follower_rows[r]) raw.D.add_entry(n+e.column,1+r,e.value);
  }
  for(int j=0;j<n;++j) {
    raw.primal_vars.add_entry(j,0,1,'C',"sx"+std::to_string(j));
    raw.primal_vars.add_entry(n+j,0,kHighsInf,'C',"sy"+std::to_string(j));
    raw.A.add_entry(j,0,-1); raw.du.add_entry(n+j,d.p[j]); raw.dl.add_entry(n+j,d.p[j]);
    raw.C.add_entry(n-1-j,3+j,1); raw.D.add_entry(n+j,3+j,1); raw.b.add_entry(3+j,1);
  }
  return raw;
}
double conflict(const cuts::Certificate& c, const std::vector<double>& a,
                const std::vector<double>& y) {
  double value = a[c.receiver]-y[c.receiver]-c.donors.size();
  for (int j : c.donors) value += y[j]; return value;
}
// Independent vertex enumeration of three-variable follower LPs. Every
// optimum lies at a vertex; all optimal vertices are checked, including ties.
std::vector<std::vector<double>> optimal_vertices(const std::vector<double>& a) {
  std::vector<std::array<double,4>> rows{{{2,3,1,4}},{{2,1,3,4}}};
  for (int i = 0; i < 3; ++i) {
    std::array<double,4> lower{0,0,0,0}, upper{0,0,0,a[i]};
    lower[i] = -1; upper[i] = 1; rows.push_back(lower); rows.push_back(upper);
  }
  double best = -1; std::vector<std::vector<double>> optima;
  for (int i = 0; i < 8; ++i) for (int j = i+1; j < 8; ++j) for (int k = j+1; k < 8; ++k) {
    double m[3][4]; const int index[] = {i,j,k};
    for (int r = 0; r < 3; ++r) for (int c = 0; c < 4; ++c) m[r][c] = rows[index[r]][c];
    bool singular = false;
    for (int c = 0; c < 3; ++c) {
      int pivot = c; for (int r = c+1; r < 3; ++r) if (std::abs(m[r][c]) > std::abs(m[pivot][c])) pivot = r;
      if (std::abs(m[pivot][c]) < 1e-12) { singular = true; break; }
      for (int t = c; t < 4; ++t) std::swap(m[c][t],m[pivot][t]);
      const double v = m[c][c]; for (int t = c; t < 4; ++t) m[c][t] /= v;
      for (int r = 0; r < 3; ++r) if (r != c) {
        const double factor = m[r][c]; for (int t = c; t < 4; ++t) m[r][t] -= factor*m[c][t];
      }
    }
    if (singular) continue;
    std::vector<double> y{m[0][3],m[1][3],m[2][3]}; bool feasible = true;
    for (const auto& row : rows) if (row[0]*y[0]+row[1]*y[1]+row[2]*y[2] > row[3]+1e-9) feasible = false;
    if (!feasible) continue;
    const double value = 1.5*y[0]+y[1]+y[2];
    if (value > best+1e-9) { optima.clear(); best = value; }
    if (std::abs(value-best) <= 1e-9) optima.push_back(y);
  }
  return optima;
}
bool quiet_lp(Highs& model) {
  return model.setOptionValue("output_flag",false) == HighsStatus::kOk &&
         model.setOptionValue("threads",1) == HighsStatus::kOk &&
         model.setOptionValue("solver","simplex") == HighsStatus::kOk &&
         model.run() != HighsStatus::kError && model.getModelStatus() == HighsModelStatus::kOptimal;
}
}
int main() {
  const auto d = example();
  const auto cert = cuts::certify(d,0,{1,2},{.5,.5});
  check(cert.valid && cert.donors == std::vector<int>({1,2}) && cert.weights.size() == 2 &&
        cert.profit_gain_lower > .49 && cert.resource_residual_upper.size() == 2 &&
        *std::max_element(cert.resource_residual_upper.begin(),cert.resource_residual_upper.end()) <= 0,
        "two-donor tight resource faces receive an outward strict certificate");
  check(cert.valid && conflict(cert,{1,1,1},{0,1,1}) == 1,
        "live strictness point violates the conic unit cut by one");
  bool tight_resources = d.p[1]+d.p[2] == 2;
  for (int r = 0; r < 2; ++r) { double activity = 0;
    for (const auto& e : d.follower_rows[r]) if (e.column != 0) activity += e.value;
    tight_resources = tight_resources && activity == d.b[r]; }
  check(tight_resources,"strictness point satisfies global floor2 and both resource-tight maximality terms");
  check(!cuts::certify(d,0,{1},{2}).valid && !cuts::certify(d,0,{2},{2}).valid,
        "neither individual donor provides a profit-improving direction");
  auto tied = d; tied.p[0] = 1;
  check(!cuts::certify(tied,0,{1,2},{.5,.5}).valid,
        "equal-profit direction cannot exclude tied follower optima");
  // Infeasible weights are repairable when their repaired profit remains strict.
  check(cuts::certify(d,0,{1,2},{.1,.1}).valid,
        "selector feasibility is guidance and an undercovered direction can be repaired");
  for (double bad : {-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()})
    check(!cuts::certify(d,0,{1,2},{bad,.5}).valid,"invalid selector weight is refused");
  check(!cuts::certify(d,0,{1,1},{.5,.5}).valid && !cuts::certify(d,0,{0,2},{.5,.5}).valid &&
        !cuts::certify(d,0,{1,2},{1e-20,1e-20}).valid,
        "duplicate self and filtered-empty supports are refused");
  auto unsafe = d; unsafe.follower_rows.push_back({{0,1e-100},{1,1}});
  check(!cuts::certify(unsafe,0,{1,2},{1e-20,.5}).valid,
        "tiny filtered donor cannot silently leave a positive receiver resource uncovered");
  auto zeros = d; zeros.follower_rows.push_back({});
  check(cuts::certify(zeros,0,{1,2},{.5,.5}).valid,
        "structural zero resource products acquire no artificial outward error");
  auto bad_data = d; bad_data.follower_rows[0][0].value = -1;
  check(!cuts::certify(bad_data,0,{1,2},{.5,.5}).valid,"negative raw follower resources are refused");
  // Leader data is not used by the certificate, even for fractional leaders.
  auto no_leader = d; no_leader.leader_rows.clear(); no_leader.d.clear();
  check(cuts::certify(no_leader,0,{1,2},{.5,.5}).valid,"certificate uses no leader rows");
  bool grid_valid = cert.valid; int optima_checked = 0;
  for (int i = 0; i <= 4; ++i) for (int j = 0; j <= 4; ++j) for (int k = 0; k <= 4; ++k) {
    const std::vector<double> a{.25*i,.25*j,.25*k};
    const auto optima = optimal_vertices(a); if (optima.empty()) grid_valid = false;
    for (const auto& y : optima) { ++optima_checked; if (cert.valid && conflict(cert,a,y) > 1e-8) grid_valid = false; }
  }
  check(grid_valid && optima_checked >= 125,"all independently enumerated follower optima on the fractional unit grid satisfy the cut");
  const auto full = optimal_vertices({1,1,1});
  check(!full.empty() && std::abs(1.5*full[0][0]+full[0][1]+full[0][2]-2.5) < 1e-8,
        "independent follower optimum at zero interdiction is 2.5");
  // Concavity of the follower value on the leader budget simplex puts a
  // minimizing leader at a simplex vertex. Its four exact values are below.
  bool known = true; const std::vector<std::vector<double>> avail{{1,1,1},{0,1,1},{1,0,1},{1,1,0}};
  const double value[] = {2.5,2,13./6,13./6};
  for (int i = 0; i < 4; ++i) { const auto opt = optimal_vertices(avail[i]);
    known = known && !opt.empty() && std::abs(1.5*opt[0][0]+opt[0][1]+opt[0][2]-value[i]) < 1e-8; }
  check(known,"leader simplex vertices independently establish bilevel optimum2");
  const auto separated = cuts::separate(d,{1,1,1},{0,1,1},5);
  check(separated.selector_solves > 0 && separated.cuts.size() == 1 &&
        separated.cuts[0].valid && separated.cuts[0].violation > .99,
        "native selector generates the two-donor conflict at the strictness point");
  check(cuts::separate(d,{1,1,1},{1,.5,.5},5).cuts.empty(),"follower-optimal control cannot be separated");
  check(cuts::separate(d,{1,1,1},{0,1,1},0).selector_solves == 0,"zero wall allowance performs no selector solve");
  auto no_iterations = cuts::Settings(); no_iterations.max_simplex_iterations = 0;
  check(cuts::separate(d,{1,1,1},{0,1,1},5,no_iterations).cuts.empty(),"zero simplex allowance performs no separation");
  check(cuts::separate(d,{1,1,1},{0,std::numeric_limits<double>::quiet_NaN(),1},5).cuts.empty(),
        "nonfinite separation guidance is refused");

  const auto triangle=triangle_data();
  const std::vector<cuts::Certificate> menu{
    cuts::certify(triangle,0,{3,4},{.5,.5}),cuts::certify(triangle,1,{4,5},{.5,.5}),
    cuts::certify(triangle,2,{3,5},{.5,.5})};
  const std::vector<double> ta(6,1),ty{0,0,0,.5,.5,.5};
  const auto ranked=cuts::separate_rank_three(triangle,menu,ta,ty,5);
  check(ranked.candidates==1 && ranked.certified==1 && ranked.cuts.size()==1 && ranked.cuts[0].violation>.49,
        "three intersecting clauses give a live rank-two union");
  bool units_satisfied=true; for(const auto& c:menu) units_satisfied &= c.valid && conflict(c,ta,ty)<=1e-12;
  check(units_satisfied,"fractional rank witness satisfies all three constituent unit rows");
  auto residual_rank_a=ta; residual_rank_a[3]=.5-1e-12;
  const auto residual_rank=cuts::separate_rank_three(triangle,menu,residual_rank_a,ty,5);
  check(residual_rank.cuts.size()==1 && residual_rank.certified==1 && residual_rank.cuts[0].violation>.49,
        "rank selection accepts independently boxed guidance with a tiny positive gate residual");
  bool corners_valid=true; int accepted=0;
  for(int mask=0;mask<64;++mask) {
    const bool w[]={bool(mask&1),bool(mask&2),bool(mask&4),bool(mask&8),bool(mask&16),bool(mask&32)};
    if((w[0]&&w[3]&&w[4])||(w[1]&&w[4]&&w[5])||(w[2]&&w[3]&&w[5])) continue;
    ++accepted; int sum=0; for(bool v:w) sum+=v; if(sum>4) corners_valid=false;
  }
  check(corners_valid && accepted>0 && accepted<64,"exhaustive zero support corners prove the rank-two union");
  auto duplicates=menu; duplicates.push_back(menu[0]);
  const auto dedup=cuts::separate_rank_three(triangle,duplicates,ta,ty,5);
  check(dedup.candidates==1 && dedup.cuts.size()==1,"duplicate typed clauses do not duplicate rank triples or rows");
  auto common=menu; common[1]=cuts::certify(triangle,1,{3,5},{.5,.5});
  common[2]=cuts::certify(triangle,2,{3,4},{.5,.5});
  check(cuts::separate_rank_three(triangle,common,ta,ty,5).certified==0,"common triple blocker forbids a rank-two claim");
  auto forged=menu; forged[0].valid=true; forged[0].weights={0,0}; forged[0].profit_gain_lower=10;
  check(cuts::separate_rank_three(triangle,forged,ta,ty,5).cuts.empty(),"public rank API rechecks source directions instead of trusting valid flags");
  auto role_data=triangle; role_data.p[1]=role_data.p[2]=2;
  const std::vector<cuts::Certificate> overlap{
    cuts::certify(role_data,0,{3,4},{.5,.5}),cuts::certify(role_data,1,{0,4},{.5,.5}),
    cuts::certify(role_data,2,{0,3},{.5,.5})};
  const auto overlap_rank=cuts::separate_rank_three(role_data,overlap,ta,{.25,0,0,.625,.625,0},5);
  check(overlap_rank.cuts.size()==1 && overlap_rank.cuts[0].receivers==std::vector<int>({0,1,2}) &&
        overlap_rank.cuts[0].donors==std::vector<int>({0,3,4}) && overlap_rank.cuts[0].violation>.24,
        "cap and donor roles stay distinct while their follower-column coefficients cancel");
  const std::vector<cuts::Certificate> false_overlap{
    cuts::certify(role_data,0,{3},{1}),cuts::certify(role_data,1,{0},{1}),cuts::certify(role_data,2,{0,3},{.5,.5})};
  check(cuts::separate_rank_three(role_data,false_overlap,ta,ty,5).certified==0,
        "cap_i cannot count as donor_i in pair-intersection tests");
  check(cuts::separate_rank_three(triangle,menu,ta,ty,0).candidates==0 &&
        cuts::separate_rank_three(triangle,menu,ta,ty,5,0).candidates==0,"rank zero time and zero row controls perform no triple work");

  const auto crd=common_rank_data();
  const std::vector<double> cra{.75,.75,.75,1.}, cry{0.,.75,.75,0.};
  const std::vector<cuts::SlackCertificate> clauses{
      cuts::certify_slack(crd,0,{1},{1.},0),cuts::certify_slack(crd,0,{2},{1.},0),
      cuts::certify_slack(crd,3,{1,2},{2./3,2./3},0)};
  bool plain_slack_tight=true;
  for(const auto& c:clauses) {
    double lhs=c.leader_coefficient*(1-cra[c.receiver]);
    for(int i=0;i<4;++i) lhs+=c.follower_coefficients[i]*cry[i];
    if(!c.valid || std::abs(lhs-c.rhs)>1e-9) plain_slack_tight=false;
  }
  const auto common_rank=cuts::separate_common_slack_rank(crd,clauses,cra,cry,5.);
  check(plain_slack_tight && common_rank.valid && common_rank.certified==1 &&
        common_rank.receivers==std::vector<int>({0,3}) && common_rank.donors==std::vector<int>({1,2}) &&
        common_rank.leader_coefficient==3. && common_rank.follower_coefficients==std::vector<double>({7,-1,-1,9}) &&
        common_rank.rhs==0. && common_rank.violation>.749,
        "common-resource rank2 strictly separates three tight plain slack rows on the analytical four-item point");
  auto untrusted=clauses;
  for(auto& c:untrusted) { c.valid=false; c.profit_gain_lower=-1.; c.resource_residual_upper.clear(); }
  check(cuts::separate_common_slack_rank(crd,untrusted,cra,cry,5.).valid,
        "common-resource rank independently re-certifies directions rather than trusting public cached flags");
  untrusted=clauses; untrusted[0].weights={0.};
  check(!cuts::separate_common_slack_rank(crd,untrusted,cra,cry,5.).valid,
        "forged rank source with no improving direction cannot complete the triangle");
  check(!cuts::separate_common_slack_rank(crd,{clauses[0],clauses[0],clauses[1]},cra,cry,5.).valid,
        "duplicate clauses cannot invent rank2 from a common cap blocker");
  check(!cuts::separate_common_slack_rank(crd,clauses,cra,cry,0.).valid &&
        cuts::separate_common_slack_rank(crd,clauses,cra,cry,5.,0.,0).candidates==0,
        "common-resource rank zero time/triple allowance performs no candidate work");
  auto invalid_point=cry; invalid_point[0]=std::numeric_limits<double>::quiet_NaN();
  check(!cuts::separate_common_slack_rank(crd,clauses,cra,invalid_point,5.).valid,
        "nonfinite rank guidance is refused");
  // d=3.5 proves profit floor1/2 independently: sum availability>=1/2,
  // any half-unit follower vector fits all resources and every profit>=1.
  const auto capped_common_rank=cuts::separate_common_slack_rank(crd,clauses,cra,cry,5.,.5);
  check(capped_common_rank.valid && capped_common_rank.leader_coefficient>=2.5 &&
        capped_common_rank.leader_coefficient<2.5+1e-12 && capped_common_rank.violation>common_rank.violation+.3,
        "common-resource rank uses one consistently certified floor cap with fractional outward coefficients");
  if(capped_common_rank.valid) {
    const double M=capped_common_rank.leader_coefficient;
    check((long double)capped_common_rank.follower_coefficients[0]>=(long double)4.+M &&
          (long double)capped_common_rank.follower_coefficients[1]>=(long double)2.-M &&
          (long double)capped_common_rank.rhs<=(long double)6.-2.L*M,
          "fractional common-resource rank coefficients/RHS enclose their exact multiplied form");
  }
  check(!cuts::separate_common_slack_rank(crd,clauses,cra,cry,5.,std::numeric_limits<double>::infinity()).valid,
        "common-resource rank rejects a nonfinite floor premise");
  auto tiny_rank_data=crd; tiny_rank_data.item_count=5; tiny_rank_data.p.push_back(.25);
  tiny_rank_data.follower_rows[0].push_back({4,1e-12});
  const auto tiny_rank=cuts::separate_common_slack_rank(tiny_rank_data,clauses,{.75,.75,.75,1.,1.},
                                                     {0.,.75,.75,0.,0.},5.);
  check(tiny_rank.valid && tiny_rank.follower_coefficients[4]>=2e-12 && tiny_rank.violation>.749,
        "positive tiny resource coefficient remains explicit in the common rank proof before safe target omission");

  const auto sd=slack_data();
  check(!cuts::certify(sd,0,{1},{1}).valid,"two-item slack example has no profitable full-cone exchange");
  const auto sc=cuts::certify_slack(sd,0,{1},{1},0);
  check(sc.valid && sc.omitted_change_lower>2.6 && sc.profit_gain_lower>1.16 &&
        sc.resource_residual_upper.size()==2 && sc.resource_residual_upper[1]<=0 &&
        sc.leader_coefficient==4 && sc.follower_coefficients==std::vector<double>({7,-3}) && sc.rhs==0,
        "slack certificate proves retained rows profit and omitted increase with exact analytical row");
  const auto floor_caps=cuts::certify_slack_floor_caps(sd,1.);
  check(floor_caps.valid && floor_caps.tightened==2 && floor_caps.resource_minimum_lower.size()==2 &&
        floor_caps.resource_minimum_lower[0]<=1. && floor_caps.resource_minimum_lower[0]>1.-1e-12 &&
        floor_caps.residual_upper[0]>=3. && floor_caps.residual_upper[0]<3.+1e-12,
        "independent no-LP min-cover certificate bounds the true resource residual cap3 outward");
  const auto capped_slack=cuts::certify_floor_capped_slack(sd,0,{1},{1},0,1.);
  check(capped_slack.valid && capped_slack.floor_capped && capped_slack.residual_cap>=3. &&
        capped_slack.residual_cap<3.+1e-12 && capped_slack.leader_coefficient==capped_slack.residual_cap &&
        (long double)capped_slack.follower_coefficients[0]>=(long double)3.+capped_slack.residual_cap &&
        (long double)capped_slack.follower_coefficients[1]>=(long double)1.-capped_slack.residual_cap &&
        (long double)capped_slack.rhs<=(long double)4.-capped_slack.residual_cap,
        "floor-capped slack row coefficients round up and RHS down around the same represented cap");
  const double strict_plain=sc.rhs-sc.follower_coefficients[0]*(3./8)-sc.follower_coefficients[1]*(7./8);
  const double strict_cap=capped_slack.rhs-capped_slack.follower_coefficients[0]*(3./8)-
      capped_slack.follower_coefficients[1]*(7./8);
  check(std::abs(strict_plain)<1e-12 && strict_cap>.49,
        "floor cap strictly separates the analytical point obeying plain slack floor and maximality");
  bool capped_grid=capped_slack.valid; int cap_grid_points=0;
  for(int i=0;i<=10;++i) for(int j=0;j<=10;++j) {
    const double a0=.1*i,a1=.1*j;
    if(a0+a1<1.-1e-12) continue; // The leader-budget domain proves the supplied floor1.
    ++cap_grid_points; const double y0=a0,y1=std::min(a1,1-a0/3);
    if(1.5*y0+y1<1.-1e-12 || capped_slack.leader_coefficient*(1-a0)+
       capped_slack.follower_coefficients[0]*y0+capped_slack.follower_coefficients[1]*y1<capped_slack.rhs-1e-10)
      capped_grid=false;
  }
  check(cap_grid_points>50 && capped_grid,
        "all independent follower optima over the true leader simplex retain the floor-capped row");
  const auto fractional_cap=cuts::certify_floor_capped_slack(sd,0,{1},{1},0,.5);
  check(fractional_cap.valid && fractional_cap.floor_capped && fractional_cap.residual_cap>=3.5 &&
        fractional_cap.residual_cap<3.5+1e-12 &&
        (long double)fractional_cap.follower_coefficients[0]>=(long double)3.+fractional_cap.residual_cap &&
        (long double)fractional_cap.follower_coefficients[1]>=(long double)1.-fractional_cap.residual_cap &&
        (long double)fractional_cap.rhs<=(long double)4.-fractional_cap.residual_cap,
        "fractional residual cap3.5 keeps combined coefficients and RHS outward");
  check(!cuts::certify_slack_floor_caps(sd,2.5).valid,
        "nonpositive resource residual certificate refuses without division or an infeasibility claim");
  const auto zero_caps=cuts::certify_slack_floor_caps(sd,0.);
  const auto zero_cap_row=cuts::certify_floor_capped_slack(sd,0,{1},{1},0,0.);
  check(zero_caps.valid && zero_caps.tightened==0 && zero_caps.residual_upper==sd.b &&
        zero_cap_row.valid && !zero_cap_row.floor_capped && zero_cap_row.follower_coefficients==sc.follower_coefficients &&
        zero_cap_row.rhs==sc.rhs,"zero floor recovers the existing exact slack row without a rounding change");
  for(double bad_floor:{-1.,std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity(),3.})
    check(!cuts::certify_slack_floor_caps(sd,bad_floor).valid &&
          !cuts::certify_floor_capped_slack(sd,0,{1},{1},0,bad_floor).valid,
          "negative nonfinite and impossible unit-box profit premises refuse floor caps");
  check(!cuts::certify_floor_capped_slack(sd,0,{1},{1},1,1.).valid,
        "floor premise cannot replace independent strict-profit and resource direction certification");
  const auto tiny_caps=cuts::certify_slack_floor_caps(sd,64*std::numeric_limits<double>::denorm_min());
  check(tiny_caps.valid && tiny_caps.residual_upper[0]==sd.b[0] && tiny_caps.residual_upper[1]==sd.b[1],
        "subnormal profit floor safely gives no spurious residual tightening");
  auto extreme_cap=sd; extreme_cap.p={1e-300,1e-300};
  extreme_cap.follower_rows={{{0,1e300},{1,1e300}}}; extreme_cap.b={1e300};
  check(!cuts::certify_slack_floor_caps(extreme_cap,1.5e-300).valid,
        "overflowing breakpoint guidance refuses rather than propagating a nonfinite cap");
  auto underflow_cap=sd; underflow_cap.p={1e300,1e300};
  underflow_cap.follower_rows={{{0,1e-300},{1,1e-300}}}; underflow_cap.b={1e-300};
  const auto underflow_caps=cuts::certify_slack_floor_caps(underflow_cap,1e300);
  check(underflow_caps.valid && underflow_caps.residual_upper==underflow_cap.b &&
        underflow_caps.resource_minimum_lower[0]==0.,
        "underflowed multiplier guidance is independently certified as a harmless zero improvement");
  check(!cuts::certify_slack(sd,0,{1},{1},-1).valid && !cuts::certify_slack(sd,0,{1},{1},2).valid,
        "invalid omitted-resource indices are refused");
  auto invalid_slack=sd; invalid_slack.b[0]=0;
  check(!cuts::certify_slack(invalid_slack,0,{1},{1},0).valid,"slack normalization requires positive genuine capacity");
  invalid_slack=sd; invalid_slack.follower_rows[1][1].value=0;
  check(!cuts::certify_slack(invalid_slack,0,{1},{1},0).valid,"all nonomitted positive receiver resources require donor coverage");
  check(!cuts::certify_slack(sd,0,{1},{1},1).valid,"unprofitable repaired direction cannot use an omitted row");
  auto cancellation=sd; cancellation.follower_rows[0][1].value=4;
  const auto cancelled=cuts::certify_slack(cancellation,0,{1},{1},0);
  check(cancelled.valid && cancelled.follower_coefficients[1]==0,"resource and donor coefficients cancel before rounding");
  auto rounded_data=sd; rounded_data.b[0]=.3; rounded_data.follower_rows[0]={{0,.2},{1,.1}};
  const auto rounded=cuts::certify_slack(rounded_data,0,{1},{1},0);
  check(rounded.valid && (long double)rounded.follower_coefficients[0]>=(long double).2+.3 &&
        (long double)rounded.follower_coefficients[1]>=(long double).1-.3 && rounded.rhs<=0,
        "noninteger combined coefficients are rounded upward in the safe row direction");
  bool slack_grid=sc.valid;
  for(int i=0;i<=10;++i) for(int j=0;j<=10;++j) {
    const double a0=.1*i,a1=.1*j,y0=a0,y1=std::min(a1,1-a0/3);
    if(sc.valid && sc.leader_coefficient*(1-a0)+sc.follower_coefficients[0]*y0+
                  sc.follower_coefficients[1]*y1<sc.rhs-1e-10) slack_grid=false;
  }
  check(slack_grid,"all independently known fractional-grid two-item follower optima satisfy the slack cut");
  check(std::abs(1.5+std::min(1.,1-1./3)-13./6)<1e-12 && sd.p[1]==1 && sd.follower_rows[1][1].value==sd.b[1],
        "slack strictness point has floor value1 and a tight other resource while true zero-leader follower value is13/6");
  cuts::Certificate failed_guidance; failed_guidance.receiver=0; failed_guidance.donors={1}; failed_guidance.weights={3};
  const auto sm=cuts::separate_slack(sd,{failed_guidance},{1,1},{0,1},5);
  check(sm.cuts.size()==1 && sm.cuts[0].violation>2.99,"failed full-cone selector support independently yields a live slack row");
  const auto residual_slack=cuts::separate_slack(sd,{failed_guidance},{1,1-1e-12},{0,1},5);
  check(residual_slack.cuts.size()==1 && residual_slack.certified>0 && residual_slack.cuts[0].violation>2.99,
        "slack selection accepts independently boxed guidance with a tiny positive gate residual");
  check(cuts::separate_slack(sd,{failed_guidance},{1,1},{0,1},0).candidates==0,
        "slack zero-time control performs no mining");

  const auto raw = mapped_raw(); vp::Data detected; std::string why;
  check(vp::detect(raw,detected,why) && detected.leader_column == std::vector<int>({2,0,1}),
        "strict raw detector retains permuted gate partners");
  Highs target; util::hgs_init(target); util::ModelBuilder::hpr(target,raw);
  for (int j = 0; j < 3; ++j) check(target.changeColBounds(j,0,0) == HighsStatus::kOk,"fix zero-interdiction wrapper control");
  // This HPR-feasible face is bilevel infeasible: x=0 and both donors
  // fixed at one leave no receiver space, although follower value is2.5.
  check(target.changeColBounds(4,1,1) == HighsStatus::kOk &&
        target.changeColBounds(5,1,1) == HighsStatus::kOk,"fix a known bilevel-infeasible full-donor face");
  util::hgs_add_constr(target,3,{3,4,5},{1.5,1.,1.},util::hgs_greater_equal(),2.,"valid_global_floor2");
  util::hgs_update(target);
  check(target.addComplementarityPair(0,1) == HighsStatus::kOk,"live delivery has an original-column pair to preserve");
  const auto delivery_types = target.getLp().integrality_;
  const auto delivery_pairs = target.getLp().bilevel_.pairs;
  const int rows_before = target.getNumRow();
  check(quiet_lp(target) && std::abs(target.getObjectiveValue()-2) < 1e-8,
        "uncut HPR accepts the independently known bilevel-infeasible donor face at objective2");
  unsetenv("HBS_CONIC_EXCHANGE_CUTS");
  const auto off = cuts::add_root_cuts(target,raw,5);
  check(!off.enabled && off.probes == 0 && off.selector_solves == 0 && target.getNumRow() == rows_before,
        "default-off wrapper performs no root work or target change");
  cuts::Settings root; root.max_rounds = 1; root.annotated_probe = false;
  cuts::Settings resolved = root;
  resolved.activation_override = resolved.activate = true;
  Highs resolved_target;
  util::hgs_init(resolved_target);
  check(resolved_target.passModel(target.getModel()) == HighsStatus::kOk,
        "resolved-activation control copies the unchanged original model");
  const auto automatic_on = cuts::add_root_cuts(resolved_target, raw, 5, resolved);
  check(automatic_on.enabled && automatic_on.added == 1 && automatic_on.selector_solves > 0 &&
        resolved_target.getNumRow() == rows_before+1 && target.getNumRow() == rows_before,
        "explicit Settings activation reaches certified delivery with the environment parent unset");
  setenv("HBS_CONIC_EXCHANGE_SLACK_FLOOR_CAP","1",1);
  cuts::Settings inactive_cap=root; inactive_cap.slack_assisted=true; inactive_cap.slack_floor_cap=true;
  inactive_cap.certified_profit_floor=1.;
  const int inactive_rows=target.getNumRow();
  const auto inactive=cuts::add_root_cuts(target,raw,5,inactive_cap);
  check(!inactive.enabled && inactive.probes==0 && inactive.selector_solves==0 &&
        target.getNumRow()==inactive_rows && !target.getLp().bilevel_.deferred_objective_floor.enabled,
        "floor-cap child cannot activate an inactive conic parent or create a radial floor");
  unsetenv("HBS_CONIC_EXCHANGE_SLACK_FLOOR_CAP");
  setenv("HBS_CONIC_EXCHANGE_CUTS","1",1);
  resolved.activate = false;
  const auto resolved_off = cuts::add_root_cuts(target, raw, 5, resolved);
  check(!resolved_off.enabled && resolved_off.probes == 0 && resolved_off.selector_solves == 0 &&
        target.getNumRow() == rows_before,
        "explicit Settings disable wins over an enabled environment without probe or selector work");
  const auto on = cuts::add_root_cuts(target,raw,5,root);
  check(on.matched && on.added == 1 && on.selector_solves > 0 && target.getNumRow() == rows_before+1,
        "native wrapper generates and delivers the multi-donor row with a valid objective floor");
  check(target.getLp().integrality_ == delivery_types && target.getLp().bilevel_.pairs.size() == delivery_pairs.size() &&
        target.getLp().bilevel_.pairs[0].first == delivery_pairs[0].first &&
        target.getLp().bilevel_.pairs[0].second == delivery_pairs[0].second,
        "successful native delivery preserves target column types and original pair indices");
  if (on.added) {
    HighsLp lp = target.getLp(); lp.a_matrix_.ensureRowwise();
    std::vector<int> indices; std::vector<double> values;
    for (HighsInt k = lp.a_matrix_.start_[rows_before]; k < lp.a_matrix_.start_[rows_before+1]; ++k) {
      indices.push_back(lp.a_matrix_.index_[k]); values.push_back(lp.a_matrix_.value_[k]);
    }
    check(indices == std::vector<int>({2,3,4,5}) && values == std::vector<double>({1,1,-1,-1}) &&
          lp.row_lower_[rows_before] == -1,
          "exact unit row uses the receiver's mapped leader partner and original follower prefix");
    check(!quiet_lp(target) && target.getModelStatus() == HighsModelStatus::kInfeasible,
          "live global row fathoms the independently known bilevel-infeasible full-donor face");
    check(target.changeColBounds(4,0,kHighsInf) == HighsStatus::kOk &&
          target.changeColBounds(5,0,kHighsInf) == HighsStatus::kOk,
          "release diagnostic donor fixings after live conflict fathoming");
    check(quiet_lp(target),"released full-donor face remains feasible with the global row retained");
    for (int j = 0; j < 3; ++j) check(target.changeColBounds(j,0,1) == HighsStatus::kOk,
                                      "restore original leader domain for known optimum checks");
    lp = target.getLp(); lp.a_matrix_.ensureRowwise();
    bool known_points_valid = true;
    for (const auto& point : std::vector<std::vector<double>>{{0,0,0,1,.5,.5},{0,0,1,0,1,1}}) {
      for (int j = 0; j < lp.num_col_; ++j) if (point[j] < lp.col_lower_[j]-1e-8 || point[j] > lp.col_upper_[j]+1e-8)
        known_points_valid = false;
      for (int r = 0; r < lp.num_row_; ++r) { double activity = 0;
        for (HighsInt k = lp.a_matrix_.start_[r]; k < lp.a_matrix_.start_[r+1]; ++k)
          activity += lp.a_matrix_.value_[k]*point[lp.a_matrix_.index_[k]];
        if (activity < lp.row_lower_[r]-1e-8 || activity > lp.row_upper_[r]+1e-8) known_points_valid = false;
      }
    }
    check(known_points_valid,"all target rows retain the known zero-interdiction follower optimum and global bilevel optimum");
  }
  check(target.addComplementarityPair(0,2) == HighsStatus::kOk,"pair-preservation instrument is live");
  const auto types = target.getLp().integrality_; const auto pairs = target.getLp().bilevel_.pairs;
  const int retained_rows = target.getNumRow();
  const auto zero = cuts::add_root_cuts(target,raw,0,root);
  check(zero.added == 0 && zero.probes == 0 && target.getNumRow() == retained_rows &&
        target.getLp().integrality_ == types && target.getLp().bilevel_.pairs.size() == pairs.size() &&
        target.getLp().bilevel_.pairs[0].first == pairs[0].first && target.getLp().bilevel_.pairs[0].second == pairs[0].second,
        "zero-work refusal preserves row count target types and pair indices");
  const auto binary = mapped_raw(true); Highs integer; util::hgs_init(integer); util::ModelBuilder::hpr(integer,binary);
  const auto integer_types = integer.getLp().integrality_; const int integer_rows = integer.getNumRow();
  const auto refused = cuts::add_root_cuts(integer,binary,5,root);
  check(!refused.matched && refused.probes == 0 && refused.added == 0 && integer.getNumRow() == integer_rows &&
        integer.getLp().integrality_ == integer_types,"integer target leaders are explicitly refused with types unchanged");
  // Continuous improving directions need not be feasible for integer
  // followers. Here the binary follower optimum is the excluded donor
  // pair (profit2), whereas the continuous follower optimum is2.5.
  double binary_best=0;
  for (int mask=0;mask<8;++mask) {
    const double r=(mask&1)!=0, d0=(mask&2)!=0, d1=(mask&4)!=0;
    if (2*r+3*d0+d1<=4 && 2*r+d0+3*d1<=4)
      binary_best=std::max(binary_best,1.5*r+d0+d1);
  }
  check(binary_best==2., "integer-follower counterexample proves a continuous-direction guard is necessary");
  Highs integer_follower; util::hgs_init(integer_follower); util::ModelBuilder::hpr(integer_follower,raw);
  bool integer_types_live=true;
  for (int j=raw.ul_num_primal_vars;j<raw.num_primal_vars;++j)
    integer_types_live &= integer_follower.changeColIntegrality(j,HighsVarType::kInteger)==HighsStatus::kOk;
  check(integer_types_live,"integer-follower type instrument is live");
  const int integer_follower_rows=integer_follower.getNumRow();
  const auto follower_refusal=cuts::add_root_cuts(integer_follower,raw,5,root);
  check(!follower_refusal.matched && !follower_refusal.probes && !follower_refusal.added &&
        integer_follower.getNumRow()==integer_follower_rows,
        "integer followers are refused before selecting a continuous exchange");
  Highs stale; util::hgs_init(stale); util::ModelBuilder::hpr(stale,raw);
  check(stale.passColName(0,"wrong-column") == HighsStatus::kOk,"name mismatch instrument is live");
  const auto stale_result = cuts::add_root_cuts(stale,raw,5,root);
  check(!stale_result.matched && stale_result.probes == 0 && stale_result.reason.find("name/index") != std::string::npos,
        "stale original primal prefix is refused before probing");
  check(stale.setOptionValue("small_matrix_value",1.) == HighsStatus::kOk,"unit coefficient omission threshold instrument is live");
  check(stale.passColName(0,"x0") == HighsStatus::kOk,"restore raw prefix for threshold refusal");
  const auto dropped = cuts::add_root_cuts(stale,raw,5,root);
  check(!dropped.matched && dropped.probes == 0 && dropped.reason.find("threshold") != std::string::npos,
        "target threshold cannot silently discard exact unit cut coefficients");
  const auto traw=mapped_triangle_raw(); vp::Data td;
  check(std::is_sorted(traw.C.rows().begin(),traw.C.rows().end()) &&
        std::is_sorted(traw.D.rows().begin(),traw.D.rows().end()) &&
        std::is_sorted(traw.b.indices().begin(),traw.b.indices().end()),
        "rank fixture satisfies the model builder's ordered sparse-stream contract");
  check(vp::detect(traw,td,why) && td.leader_column==std::vector<int>({5,3,4,2,0,1}),"rank fixture retains permuted raw gate partners");
  auto prepare_triangle=[&](Highs& model) {
    util::hgs_init(model); util::ModelBuilder::hpr(model,traw);
    for(int j=0;j<6;++j) model.changeColBounds(j,0,0);
    for(int j=9;j<12;++j) model.changeColBounds(j,1,1);
  };
  Highs rank_target; prepare_triangle(rank_target);
  check(quiet_lp(rank_target),"uncut native rank full-donor face is feasible");
  const int rank_before=rank_target.getNumRow();
  cuts::Settings rank_settings=root; rank_settings.rank_three=true;
  const auto rank_on=cuts::add_root_cuts(rank_target,traw,5,rank_settings);
  check(rank_on.unit_added==3 && rank_on.rank_added==1 && rank_on.added==4 && rank_target.getNumRow()==rank_before+4,
        "rank child delivers three actual selector clauses and one global union row");
  if(rank_on.rank_added==1) {
    HighsLp lp=rank_target.getLp(); lp.a_matrix_.ensureRowwise(); const int r=rank_before+3;
    std::vector<int> index; std::vector<double> value;
    for(HighsInt k=lp.a_matrix_.start_[r];k<lp.a_matrix_.start_[r+1];++k) {
      index.push_back(lp.a_matrix_.index_[k]); value.push_back(lp.a_matrix_.value_[k]);
    }
    check(index==std::vector<int>({3,4,5,6,7,8,9,10,11}) &&
          value==std::vector<double>({1,1,1,1,1,1,-1,-1,-1}) && lp.row_lower_[r]==-1,
          "rank delivery maps receiver partners and combines exact integer columns");
  }
  Highs plain_units; prepare_triangle(plain_units);
  const auto rank_off=cuts::add_root_cuts(plain_units,traw,5,root);
  check(rank_off.unit_added==3 && rank_off.rank_added==0 && rank_off.rank_candidates==0 && rank_off.added==3,
        "child off retains the original unit-only path");
  Highs capped_rank; prepare_triangle(capped_rank); rank_settings.max_cuts=3;
  const auto capped=cuts::add_root_cuts(capped_rank,traw,5,rank_settings);
  check(capped.added==3 && capped.rank_added==0,"unit and rank rows share the aggregate row cap");
  const auto sraw=mapped_slack_raw();
  auto prepare_slack=[&](Highs& model,const util::InstanceData& data) {
    util::hgs_init(model); util::ModelBuilder::hpr(model,data);
    for(int j=0;j<data.ul_num_primal_vars;++j) model.changeColBounds(j,0,0);
    for(int j=data.ul_num_primal_vars+1;j<data.num_primal_vars;++j) model.changeColBounds(j,1,1);
  };
  Highs slack_off; prepare_slack(slack_off,sraw);
  const auto soff=cuts::add_root_cuts(slack_off,sraw,5,root);
  check(soff.added==0 && soff.slack_candidates==0,"slack child-off control preserves the full-cone-only result");
  Highs slack_target; prepare_slack(slack_target,sraw); check(quiet_lp(slack_target),"uncut two-item donor face is feasible");
  const int slack_before=slack_target.getNumRow(); cuts::Settings slack_settings=root; slack_settings.slack_assisted=true;
  const auto son=cuts::add_root_cuts(slack_target,sraw,5,slack_settings);
  check(son.unit_added==0 && son.slack_added==1 && son.added==1 && son.selector_solves==soff.selector_solves &&
        slack_target.getNumRow()==slack_before+1,"slack child independently delivers from failed selector guidance with no extra LP");
  if(son.slack_added) {
    HighsLp lp=slack_target.getLp(); lp.a_matrix_.ensureRowwise(); std::vector<int> index; std::vector<double> value;
    for(HighsInt k=lp.a_matrix_.start_[slack_before];k<lp.a_matrix_.start_[slack_before+1];++k) {
      index.push_back(lp.a_matrix_.index_[k]); value.push_back(lp.a_matrix_.value_[k]);
    }
    check(index==std::vector<int>({1,2,3}) && value==std::vector<double>({4,7,-3}) && lp.row_lower_[slack_before]==0,
          "native slack delivery uses the mapped receiver leader and exact combined follower row");
    check(!quiet_lp(slack_target) && slack_target.getModelStatus()==HighsModelStatus::kInfeasible,
          "slack row fathoms the known bilevel-infeasible two-item donor face");
  }
  Highs floor_target; prepare_slack(floor_target,sraw); floor_target.changeObjectiveOffset(100.);
  cuts::Settings floor_settings=slack_settings; floor_settings.slack_floor_cap=true;
  floor_settings.certified_profit_floor=1.;
  const int floor_before=floor_target.getNumRow();
  const auto floor_on=cuts::add_root_cuts(floor_target,sraw,5,floor_settings);
  check(floor_on.slack_floor_cap && !floor_on.floor_cap_fallback && floor_on.floor_cap_resources==2 &&
        floor_on.floor_cap_added==1 && floor_on.slack_added==1 && floor_on.certified_profit_floor==1. &&
        floor_on.selector_solves==son.selector_solves && floor_target.getNumRow()==floor_before+1 &&
        floor_target.getLp().offset_==100. && !floor_target.getLp().bilevel_.deferred_objective_floor.enabled,
        "actual floor-cap producer keeps explicit p'y units despite objective offset and adds no radial row or LP");
  if(floor_on.floor_cap_added) {
    HighsLp lp=floor_target.getLp(); lp.a_matrix_.ensureRowwise();
    std::vector<double> coeff(4,0.);
    for(HighsInt k=lp.a_matrix_.start_[floor_before];k<lp.a_matrix_.start_[floor_before+1];++k)
      coeff[lp.a_matrix_.index_[k]]=lp.a_matrix_.value_[k];
    check(coeff[0]==0. && coeff[1]>=3. && coeff[1]<3.+1e-12 && coeff[2]>=6. && coeff[2]<6.+1e-12 &&
          coeff[3]>=-2.-1e-12 && coeff[3]<-2.+1e-12 && lp.row_lower_[floor_before]>.99,
          "actual original-column cap row uses reversed gate partner and the strengthened analytical coefficients");
  }
  Highs missing_floor; prepare_slack(missing_floor,sraw);
  floor_settings.certified_profit_floor=0.;
  const auto missing_on=cuts::add_root_cuts(missing_floor,sraw,5,floor_settings);
  check(missing_on.floor_cap_fallback && missing_on.floor_cap_resources==0 && missing_on.floor_cap_added==0 &&
        missing_on.slack_added==son.slack_added && missing_on.selector_solves==son.selector_solves,
        "missing owner floor falls back to plain slack without inferring a premise from target/probe objectives");
  Highs invalid_floor_target; prepare_slack(invalid_floor_target,sraw);
  floor_settings.certified_profit_floor=std::numeric_limits<double>::quiet_NaN();
  const auto invalid_floor_on=cuts::add_root_cuts(invalid_floor_target,sraw,5,floor_settings);
  check(invalid_floor_on.floor_cap_fallback && invalid_floor_on.floor_cap_resources==0 &&
        invalid_floor_on.floor_cap_added==0 && invalid_floor_on.slack_added==son.slack_added,
        "nonfinite owner floor safely falls back to plain native slack rows");
  Highs unused_cap; prepare_slack(unused_cap,sraw);
  cuts::Settings no_slack=root; no_slack.slack_floor_cap=true; no_slack.certified_profit_floor=1.;
  const auto unused=cuts::add_root_cuts(unused_cap,sraw,5,no_slack);
  check(!unused.slack_floor_cap && unused.floor_cap_resources==0 && unused.floor_cap_added==0,
        "floor cap has no effect when its slack parent child is disabled");
  Highs base19; prepare_slack(base19,sraw);
  cuts::Settings base19_settings=slack_settings; base19_settings.max_cuts=19;
  const int base19_initial=base19.getNumRow();
  const auto base19_stats=cuts::add_root_cuts(base19,sraw,5,base19_settings);
  Highs rank20; prepare_slack(rank20,sraw);
  cuts::Settings rank20_settings=slack_settings; rank20_settings.max_cuts=20; rank20_settings.slack_rank_three=true;
  const auto rank20_stats=cuts::add_root_cuts(rank20,sraw,5,rank20_settings);
  HighsLp base19_lp=base19.getLp(), rank20_lp=rank20.getLp();
  base19_lp.a_matrix_.ensureRowwise(); rank20_lp.a_matrix_.ensureRowwise();
  const int prefix_rows=base19_initial+base19_stats.added;
  const HighsInt prefix_nz=base19_lp.a_matrix_.start_[prefix_rows];
  bool prefix_equal=rank20_lp.num_row_>=prefix_rows;
  for(int r=0;prefix_equal && r<=prefix_rows;++r)
    prefix_equal &= base19_lp.a_matrix_.start_[r]==rank20_lp.a_matrix_.start_[r];
  for(int r=0;prefix_equal && r<prefix_rows;++r)
    prefix_equal &= base19_lp.row_lower_[r]==rank20_lp.row_lower_[r] && base19_lp.row_upper_[r]==rank20_lp.row_upper_[r];
  for(HighsInt k=0;prefix_equal && k<prefix_nz;++k)
    prefix_equal &= base19_lp.a_matrix_.index_[k]==rank20_lp.a_matrix_.index_[k] &&
                    base19_lp.a_matrix_.value_[k]==rank20_lp.a_matrix_.value_[k];
  check(prefix_equal && base19_stats.base_cut_limit==19 && rank20_stats.base_cut_limit==19 &&
        rank20_stats.slack_rank_reserved==1 && rank20_stats.slack_rank_added==0 &&
        rank20_stats.added==base19_stats.added && rank20_stats.selector_solves==base19_stats.selector_solves &&
        rank20_stats.probes==base19_stats.probes && rank20_stats.rounds==base19_stats.rounds && rank20_stats.added<=20,
        "nominal20 rank child preserves the exact19-base rows/order/probes/selectors and reports an unused reserve");
  Highs empty_rank; util::hgs_init(empty_rank); util::ModelBuilder::hpr(empty_rank,sraw);
  const auto empty_rank_stats=cuts::add_root_cuts(empty_rank,sraw,5,rank20_settings);
  check(empty_rank_stats.added==0 && empty_rank_stats.slack_rank_added==0 &&
        empty_rank_stats.slack_rank_reserved==1 && empty_rank_stats.slack_rank_clauses==0,
        "no-new-base-cut exit safely finalizes an empty common-resource rank pool");
  cuts::Settings invalid_rank_budget=rank20_settings;
  invalid_rank_budget.max_cuts=std::numeric_limits<int>::min();
  const int invalid_rank_rows=empty_rank.getNumRow();
  const auto invalid_rank=cuts::add_root_cuts(empty_rank,sraw,5,invalid_rank_budget);
  check(invalid_rank.base_cut_limit==0 && invalid_rank.added==0 && invalid_rank.probes==0 &&
        invalid_rank.selector_solves==0 && empty_rank.getNumRow()==invalid_rank_rows,
        "most-negative rank cut allowance safely refuses before reserve subtraction or auxiliary work");
  const auto tiny_raw=mapped_slack_raw(true); Highs tiny_target; prepare_slack(tiny_target,tiny_raw);
  const int tiny_before=tiny_target.getNumRow();
  const auto tiny_on=cuts::add_root_cuts(tiny_target,tiny_raw,5,slack_settings);
  check(tiny_on.slack_added==1,"tiny positive resource term retains actual slack delivery");
  if(tiny_on.slack_added) {
    HighsLp lp=tiny_target.getLp(); lp.a_matrix_.ensureRowwise(); bool omitted=true;
    for(HighsInt k=lp.a_matrix_.start_[tiny_before];k<lp.a_matrix_.start_[tiny_before+1];++k)
      if(lp.a_matrix_.index_[k]==5) omitted=false;
    check(omitted && lp.row_lower_[tiny_before]<-0.999e-12,
          "backend omission of a tiny positive term is compensated by an outward lower RHS");
  }
  Highs tiny_floor_target; prepare_slack(tiny_floor_target,tiny_raw);
  floor_settings.certified_profit_floor=1.;
  const int tiny_floor_before=tiny_floor_target.getNumRow();
  const auto tiny_floor_on=cuts::add_root_cuts(tiny_floor_target,tiny_raw,5,floor_settings);
  const auto tiny_floor_proof=cuts::certify_floor_capped_slack(slack_data(true),0,{1},{1},0,1.);
  check(tiny_floor_on.floor_cap_added==1 && tiny_floor_proof.valid,
        "positive tiny resource coefficient retains actual floor-capped delivery");
  if(tiny_floor_on.floor_cap_added && tiny_floor_proof.valid) {
    HighsLp lp=tiny_floor_target.getLp(); lp.a_matrix_.ensureRowwise(); bool omitted=true;
    for(HighsInt k=lp.a_matrix_.start_[tiny_floor_before];k<lp.a_matrix_.start_[tiny_floor_before+1];++k)
      if(lp.a_matrix_.index_[k]==5) omitted=false;
    check(omitted && lp.row_lower_[tiny_floor_before]<tiny_floor_proof.rhs-.9e-12,
          "floor-capped tiny positive omission lowers RHS against its genuine unit box");
  }
  Highs integer_slack; util::hgs_init(integer_slack); util::ModelBuilder::hpr(integer_slack,sraw);
  check(integer_slack.changeColIntegrality(2,HighsVarType::kInteger)==HighsStatus::kOk,"slack integer-follower refusal instrument is live");
  const auto integer_slack_refused=cuts::add_root_cuts(integer_slack,sraw,5,slack_settings);
  check(integer_slack_refused.probes==0 && integer_slack_refused.slack_added==0,"slack child retains the continuous-follower target guard");
  Highs menu_target; util::hgs_init(menu_target); menu_target.setOptionValue("threads",1); util::ModelBuilder::hpr(menu_target,raw);
  for(int j=0;j<3;++j) menu_target.changeColBounds(j,0,0);
  menu_target.changeColBounds(4,1,1); menu_target.changeColBounds(5,1,1);
  check(menu_target.addComplementarityPair(0,1)==HighsStatus::kOk,"menu clone type/pair preservation control is live");
  const int menu_before=menu_target.getNumRow(); const auto menu_types=menu_target.getLp().integrality_;
  const auto menu_lower=menu_target.getLp().col_lower_,menu_upper=menu_target.getLp().col_upper_;
  unsetenv("HBS_CONIC_EXCHANGE_GLOBAL_MENU");
  const auto menu_off=cuts::prepare_global_menu(menu_target,raw,5,root);
  check(!menu_off.enabled && !menu_target.getGlobalCutMenuRegistration() && menu_target.getNumRow()==menu_before,
        "global menu off performs no clone preparation or registration");
  setenv("HBS_CONIC_EXCHANGE_GLOBAL_MENU","1",1);
  const auto menu_on=cuts::prepare_global_menu(menu_target,raw,5,root);
  const auto registration=menu_target.getGlobalCutMenuRegistration();
  check(menu_on.matched && menu_on.added==0 && menu_on.prepared==1 && menu_on.registered==1 && registration &&
        menu_target.getNumRow()==menu_before && menu_target.getLp().integrality_==menu_types &&
        menu_target.getLp().col_lower_==menu_lower && menu_target.getLp().col_upper_==menu_upper &&
        menu_target.getLp().bilevel_.pairs.size()==1 && menu_target.getLp().bilevel_.pairs[0].first==0 &&
        menu_target.getLp().bilevel_.pairs[0].second==1,
        "private worker prepares a certified menu while main rows boxes pairs and types stay unchanged");
  if(registration)
    check(registration->rows.size()==1 && registration->rows[0].index==std::vector<HighsInt>({2,3,4,5}) &&
          registration->rows[0].value==std::vector<double>({1,1,-1,-1}) && registration->rows[0].lower==-1,
          "menu extraction uses appended row count and preserves the exact original-space certificate");
  Highs menu_probe; menu_probe.passOptions(menu_target.getOptions()); menu_probe.passModel(menu_target.getModel());
  check(!menu_probe.getGlobalCutMenuRegistration(),"registered main menu never leaks through a model/options probe copy");
  unsetenv("HBS_CONIC_EXCHANGE_GLOBAL_MENU");
  unsetenv("HBS_RADIAL_POLICY_BOUND");
  const auto private_data=private_raw();
  Highs private_target; util::hgs_init(private_target); private_target.setOptionValue("threads",1);
  util::ModelBuilder::hpr(private_target,private_data);
  check(private_target.addComplementarityPair(2,3)==HighsStatus::kOk,
        "private no-rank metadata instrument is live");
  const auto private_before=private_target.getLp();
  cuts::Settings private_settings=root; private_settings.private_rank=true;
  private_settings.slack_assisted=private_settings.slack_rank_three=true;
  private_settings.activation_override=true; private_settings.activate=false;
  const auto private_off=cuts::prepare_private_rank(private_target,private_data,5.,private_settings);
  check(!private_off.enabled && private_off.worker_radial_solves==0 && unchanged(private_before,private_target),
        "inactive private parent performs no worker radial/conic work or main mutation");
  cuts::Settings private_environment=private_settings; private_environment.activation_override=false;
  setenv("HBS_CONIC_EXCHANGE_CUTS","0",1);
  const auto private_parent_off=cuts::prepare_private_rank(private_target,private_data,5.,private_environment);
  check(!private_parent_off.enabled && private_parent_off.worker_radial_solves==0 && unchanged(private_before,private_target),
        "explicit conic parent off prevents the private child from creating worker work");
  setenv("HBS_CONIC_EXCHANGE_CUTS","1",1);
  private_settings.activate=true;
  setenv("HBS_RADIAL_POLICY_BOUND","0",1);
  const auto private_radial_off=cuts::prepare_private_rank(private_target,private_data,5.,private_settings);
  check(private_radial_off.enabled && private_radial_off.worker_radial_solves==0 &&
        private_radial_off.probes==0 && unchanged(private_before,private_target),
        "explicit radial disable blocks the private companion before any worker solve");
  unsetenv("HBS_RADIAL_POLICY_BOUND");
  cuts::Settings no_private_time=private_settings; no_private_time.time_limit=0.;
  const auto private_zero=cuts::prepare_private_rank(private_target,private_data,5.,no_private_time);
  check(private_zero.worker_radial_solves==0 && private_zero.probes==0 && unchanged(private_before,private_target),
        "zero private allowance performs no worker solves and leaves main exact");
  cuts::Settings no_private_slack=private_settings; no_private_slack.slack_assisted=false;
  const auto private_no_parent=cuts::prepare_private_rank(private_target,private_data,5.,no_private_slack);
  check(private_no_parent.worker_radial_solves==0 && private_no_parent.probes==0 && unchanged(private_before,private_target),
        "private request cannot activate a missing slack parent");
  const auto private_empty=cuts::prepare_private_rank(private_target,private_data,5.,private_settings);
  check(private_empty.matched && private_empty.worker_radial_solves==7 && private_empty.worker_radial_added==1 &&
        private_empty.worker_rank==0 && !private_empty.rank_found && private_empty.payload_rows==0 &&
        private_empty.added==0 && private_empty.registered==0 && unchanged(private_before,private_target) &&
        !private_target.getGlobalCutMenuRegistration(),
        "real private radial proof and no-rank preparation discard every worker row and preserve main exactly");
  // Independent publication control: this known global rank row was proved
  // above from the three typed clauses. The preceding private floor/base
  // rows are deliberately present and must NEVER be published.
  const auto publish_raw=private_raw(true);
  auto construct_publication=[&](Highs& main,Highs& worker) {
    util::hgs_init(main); main.setOptionValue("threads",1); util::ModelBuilder::hpr(main,publish_raw);
    check(main.addComplementarityPair(4,5)==HighsStatus::kOk,"private publication pair guard instrument is live");
    worker.passOptions(main.getOptions()); worker.passModel(main.getModel());
    const HighsInt profit_index[]={4,5,6,7}; const double profit_value[]={1.5,1.,1.,1.5};
    check(worker.addRow(.5,kHighsInf,4,profit_index,profit_value)==HighsStatus::kOk,
          "worker-only certified floor is present before the conic row range");
    const int first=worker.getNumRow();
    const HighsInt base_index[]={3,4,5,6,7}; const double base_value[]={3.,5.,-2.,1.,3.};
    check(worker.addRow(0.,kHighsInf,5,base_index,base_value)==HighsStatus::kOk,
          "worker-only ordinary slack base precedes the final rank");
    const HighsInt rank_index[]={0,3,4,5,6,7}; const double rank_value[]={3.,3.,7.,-1.,-1.,9.};
    check(worker.addRow(0.,kHighsInf,6,rank_index,rank_value)==HighsStatus::kOk,
          "independently proved common rank is the final worker row");
    return first;
  };
  cuts::Stats known_prepared; known_prepared.matched=true; known_prepared.added=2;
  known_prepared.slack_added=1; known_prepared.slack_rank_added=1;
  Highs publish_static,publish_worker; const int publish_first=construct_publication(publish_static,publish_worker);
  const auto publish_before=publish_static.getLp(); std::string publish_reason;
  check(cuts::publish_final_private_rank(publish_static,publish_worker,publish_raw,publish_first,
                                       known_prepared,false,publish_reason),
        "known final private rank reaches static main delivery through the real publisher");
  HighsLp published=publish_static.getLp(); published.a_matrix_.ensureRowwise();
  const int published_row=publish_before.num_row_;
  std::vector<HighsInt> published_index; std::vector<double> published_value;
  for(HighsInt k=published.a_matrix_.start_[published_row];k<published.a_matrix_.start_[published_row+1];++k) {
    published_index.push_back(published.a_matrix_.index_[k]); published_value.push_back(published.a_matrix_.value_[k]);
  }
  check(publish_static.getNumRow()==publish_before.num_row_+1 &&
        published_index==std::vector<HighsInt>({0,3,4,5,6,7}) &&
        published_value==std::vector<double>({3,3,7,-1,-1,9}) && published.row_lower_[published_row]==0. &&
        published.col_lower_==publish_before.col_lower_ && published.col_upper_==publish_before.col_upper_ &&
        published.integrality_==publish_before.integrality_ && published.bilevel_.pairs.size()==1 &&
        published.bilevel_.pairs[0].first==4 && published.bilevel_.pairs[0].second==5 &&
        !publish_static.getGlobalCutMenuRegistration(),
        "static publication copies exactly one mapped rank row, no worker floor/base or changed boxes/types/pairs");
  Highs publish_passive,passive_worker; const int passive_first=construct_publication(publish_passive,passive_worker);
  const auto passive_before=publish_passive.getLp();
  check(cuts::publish_final_private_rank(publish_passive,passive_worker,publish_raw,passive_first,
                                       known_prepared,true,publish_reason),
        "known final private rank reaches passive main-owned registration");
  const auto private_registration=publish_passive.getGlobalCutMenuRegistration();
  check(private_registration && private_registration->rows.size()==1 &&
        private_registration->rows[0].index==published_index && private_registration->rows[0].value==published_value &&
        private_registration->snapshot.num_row_==passive_before.num_row_ && unchanged(passive_before,publish_passive),
        "passive snapshot belongs to untouched main and excludes every worker-only proof/base row");
  Highs private_clone; private_clone.passOptions(publish_passive.getOptions()); private_clone.passModel(publish_passive.getModel());
  check(!private_clone.getGlobalCutMenuRegistration(),"private rank registration cannot leak through a worker model/options copy");
  check(!cuts::publish_final_private_rank(publish_passive,passive_worker,publish_raw,passive_first,
                                        known_prepared,true,publish_reason) &&
        publish_passive.getGlobalCutMenuRegistration()==private_registration && unchanged(passive_before,publish_passive),
        "private passive publication cannot overwrite an existing owner menu");
  Highs guard_main,guard_worker; const int guard_first=construct_publication(guard_main,guard_worker);
  const auto guard_before=guard_main.getLp();
  auto no_rank_prepared=known_prepared; no_rank_prepared.slack_rank_added=0;
  check(!cuts::publish_final_private_rank(guard_main,guard_worker,publish_raw,guard_first,no_rank_prepared,false,publish_reason) &&
        unchanged(guard_before,guard_main),"missing final-rank provenance publishes no ordinary worker rows");
  check(!cuts::publish_final_private_rank(guard_main,guard_worker,publish_raw,guard_first,known_prepared,false,publish_reason,0.) &&
        unchanged(guard_before,guard_main),"expired publication budget leaves the main target unchanged");
  guard_worker.changeColBounds(0,-1.,1.);
  check(!cuts::publish_final_private_rank(guard_main,guard_worker,publish_raw,guard_first,known_prepared,false,publish_reason) &&
        unchanged(guard_before,guard_main),"relaxed worker proof-domain bound refuses final rank publication");
  guard_worker.changeColBounds(0,0.,1.); guard_worker.changeColIntegrality(0,HighsVarType::kInteger);
  check(!cuts::publish_final_private_rank(guard_main,guard_worker,publish_raw,guard_first,known_prepared,false,publish_reason),
        "retained integer worker type refuses private rank publication");
  guard_worker.changeColIntegrality(0,HighsVarType::kContinuous); guard_worker.passColName(0,"stale-private-column");
  check(!cuts::publish_final_private_rank(guard_main,guard_worker,publish_raw,guard_first,known_prepared,false,publish_reason),
        "changed worker name/index prefix refuses private rank publication");
  guard_worker.passColName(0,publish_raw.primal_vars.name(0)); guard_worker.clearComplementarityData();
  check(!cuts::publish_final_private_rank(guard_main,guard_worker,publish_raw,guard_first,known_prepared,false,publish_reason) &&
        unchanged(guard_before,guard_main),"removed worker pair premise refuses final private rank publication");
  unsetenv("HBS_CONIC_EXCHANGE_PRIVATE_RANK");
  unsetenv("HBS_CONIC_EXCHANGE_CUTS");
  return hbs_test::failures ? 1 : 0;
}
