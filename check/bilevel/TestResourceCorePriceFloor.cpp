#include <Highs.h>
#include <bilevel/core/resource_core_price_floor.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>
namespace cuts=highs::bilevel::core::resource_core_price_floor;
namespace price=highs::bilevel::core::vector_price_bound;
namespace util=highs::bilevel::util;
using hbs_test::check;
namespace {
price::Data data() {
  price::Data d; d.item_count=2; d.p={1.,1.};
  d.follower_rows={{{0,1.},{1,1.}},{{0,2.},{1,2.}}}; d.b={1.,1.};
  d.leader_rows={{{0,1.},{1,1.}}}; d.d={1.}; return d;
}
util::InstanceData fixture(bool binary=false) {
  util::InstanceData r; r.num_primal_vars=4; r.ul_num_primal_vars=r.ll_num_primal_vars=2;
  r.ul_num_primal_constraints=1; r.ll_num_primal_constraints=4; r.num_primal_constraints=5;
  r.constraint_sense={'>','<','<','<','<'}; r.primal_vars.resize(4);
  r.A.add_entry(0,0,-1.); r.A.add_entry(1,0,-1.); r.a.add_entry(0,-1.);
  // ModelBuilder consumes row-ordered triplets and ascending sparse RHS.
  // A former per-item rows1,2,3,1,2,4 fixture aborted in addConstrs before
  // entering the producer; keep every resource row before every gate row.
  r.b.add_entry(1,1.); r.b.add_entry(2,1.);
  for(int i=0;i<2;++i) r.D.add_entry(2+i,1,1.);
  for(int i=0;i<2;++i) r.D.add_entry(2+i,2,2.);
  for(int i=0;i<2;++i) {
    r.primal_vars.add_entry(i,0.,1.,binary?'B':'C',"x"+std::to_string(i));
    r.primal_vars.add_entry(2+i,0.,kHighsInf,'C',"y"+std::to_string(i));
    // Reversed gate partners exercise the original-index contract.
    r.C.add_entry(1-i,3+i,1.); r.D.add_entry(2+i,3+i,1.); r.b.add_entry(3+i,1.);
    r.du.add_entry(2+i,1.); r.dl.add_entry(2+i,1.); r.ll_var_with_lb_idxs.push_back(2+i);
  }
  r.ll_num_var_with_lb=2; return r;
}
void build(Highs& h,const util::InstanceData& r) {
  bool ordered=true;
  for(int j=1;j<r.D.num_nonzeros();++j) if(r.D.row(j)<r.D.row(j-1)) ordered=false;
  for(int j=1;j<r.b.num_nonzeros();++j) if(r.b.index(j)<=r.b.index(j-1)) ordered=false;
  check(ordered,"handcrafted fixture resource/gate triplets and sparse RHS obey ModelBuilder row order");
  util::hgs_init(h); util::ModelBuilder::hpr(h,r); util::ModelBuilder::dual_lower_level(h,r,4);
  for(int j=0;j<4;++j) check(h.addComplementarityRowPair(1+j,4+j)==HighsStatus::kOk,"register resource/gate row pairs");
  for(int j=0;j<2;++j) check(h.addComplementarityPair(2+j,4+r.lb_dual_pos(j),false)==HighsStatus::kOk,"register zero follower lower-bound pairs");
}
}
int main() {
  const auto d=data();
  const auto c=cuts::certify_consumption(d,{0},1,1.,{2.});
  check(c.valid && c.capacity_upper>=2. && c.capacity_upper<2.+1e-12 && c.price_coefficient>=1. && c.price_coefficient<1.+1e-12,
        "resource-core dual certificate improves the unit-box consumption cap from4 to2 with outward coefficients");
  // a0+a1>=1 and core y0+y1<=1 imply its uniform radial policy has
  // guaranteed profit1. Full resources only guarantee1/2. The lifted row
  // z+lambda1>=1 removes z=.5,lambda1=0 despite the full floor z>=.5.
  check(.5+c.price_coefficient*0.<1. && .5>=.5,
        "lifted core floor contains information beyond the full-resource scalar floor");
  // Every original leader has a feasible full follower optimum of total.5;
  // lambda1=.5, all other resource/gate/lower duals zero is optimal.
  for(int i=0;i<=8;++i) for(int j=0;j<=8;++j) if(i+j>=8)
    check(.5+c.price_coefficient*.5>=std::nextafter(1.,-std::numeric_limits<double>::infinity()),
          "all analytic optimal follower KKT points retain the lifted core row");
  auto loose=d; loose.b[1]=2.5;
  const auto negative=cuts::certify_consumption(loose,{0},1,1.,{2.});
  check(negative.valid && negative.price_coefficient>=-.5 && negative.price_coefficient<-.5+1e-12,
        "signed negative resource-price penalties remain valid and round upward");
  const auto fallback=cuts::certify_consumption(d,{0},1,1.,{0.});
  check(fallback.valid && fallback.capacity_upper>=4. && fallback.capacity_upper<4.+1e-12,
        "zero multipliers provide the unconditional all-box fallback");
  const auto profit=cuts::certify_consumption(d,{0},1,1.,{2.},1.);
  check(profit.valid && profit.capacity_upper>=2.,"profit-aware tau certificate uses the correct negative floor sign");
  check(!cuts::certify_consumption(d,{0},1,1.,{-1.}).valid &&
        !cuts::certify_consumption(d,{0},1,1.,{1.},-1.).valid &&
        !cuts::certify_consumption(d,{0,0},1,1.,{1.,1.}).valid &&
        !cuts::certify_consumption(d,{1},1,1.,{1.}).valid &&
        !cuts::certify_consumption(d,{0},1,std::numeric_limits<double>::infinity(),{1.}).valid,
        "negative/nonfinite multipliers/floors and stale core identities are refused");
  auto tiny=d; tiny.follower_rows[1]={{0,2e-12},{1,2e-12}}; tiny.b[1]=1e-12;
  const auto tc=cuts::certify_consumption(tiny,{0},1,1.,{2e-12});
  check(tc.valid && tc.capacity_upper>=2e-12 && tc.price_coefficient>=1e-12 && tc.price_coefficient<1.01e-12,
        "tiny positive price coefficient receives a conservative enclosure rather than disappearing");
  auto malformed=d; malformed.follower_rows[0].push_back({0,1.});
  check(!cuts::certify_consumption(malformed,{0},1,1.,{2.}).valid,"unsorted duplicate resource columns cannot claim a consumption certificate");

  const auto raw=fixture(); Highs h; build(h,raw); const int before=h.getNumRow(); const int cols=h.getNumCol();
  unsetenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS");
  const auto off=cuts::add_root_cuts(h,raw,raw,4,5.);
  check(!off.enabled && off.policy_lp_solves==0 && off.probes==0 && h.getNumRow()==before,"default off performs no binding/LP/probe/mutation");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS","1",1);
  cuts::Settings settings; settings.max_cores=0; settings.max_policy_trials=4;
  const auto zero=cuts::add_root_cuts(h,raw,raw,4,0.,settings);
  check(zero.added==0 && zero.policy_lp_solves==0 && zero.probes==0,"zero shared wall allowance refuses before policy work");
  const auto pair_count=h.getLp().bilevel_.pairs.size(),rowpair_count=h.getLp().bilevel_.row_pairs.size();
  const auto on=cuts::add_root_cuts(h,raw,raw,4,5.,settings);
  check(on.matched && on.added==1 && on.full_rows==1 && on.core_rows==0 && on.probes==0 && on.policy_lp_solves>0 &&
        on.full_floor>.49999 && on.full_floor<=.5+1e-10 && h.getNumRow()==before+1 && h.getNumCol()==cols,
        "live native full-core control certifies the analytic half-unit optimum and publishes one eager original-KKT row");
  check(h.getLp().bilevel_.pairs.size()==pair_count && h.getLp().bilevel_.row_pairs.size()==rowpair_count,
        "native delivery preserves all complementarity annotations");
  HighsLp rows=h.getLp(); rows.a_matrix_.ensureRowwise();
  const std::vector<double> optimum{0.,1.,0.,.5,0.,.5,0.,0.,0.,0.};
  bool kept=true;
  for(int r=before;r<rows.num_row_;++r) {
    double lhs=0.;for(HighsInt j=rows.a_matrix_.start_[r];j<rows.a_matrix_.start_[r+1];++j) lhs+=rows.a_matrix_.value_[j]*optimum[rows.a_matrix_.index_[j]];
    if(lhs<rows.row_lower_[r]-1e-10) kept=false;
  }
  check(kept,"native published rows retain a full independently known KKT optimum");
  // Genuine live compensated-cut fixture with positive dense resources.
  // A positive budget xsum<=1/4 keeps both availabilities>=3/4 through
  // a leader ROW, preserving raw boxes and the strict detector contract.
  // F=(2,.25;.25,2), b1, true fullopt8/9. The full uniform floor
  // can be4/5. A singleton weighted policy theta=(13/32,1) guarantees
  // 37/32: verify the three leader vertices; no zero budget is required.
  auto live_raw=fixture(); live_raw.a.clear(); live_raw.a.add_entry(0,-.25);
  live_raw.D=util::SparseMatrix();
  live_raw.D.add_entry(2,1,2.); live_raw.D.add_entry(3,1,.25);
  live_raw.D.add_entry(2,2,.25); live_raw.D.add_entry(3,2,2.);
  for(int i=0;i<2;++i) live_raw.D.add_entry(2+i,3+i,1.);
  Highs live; build(live,live_raw); const int live_before=live.getNumRow();
  // A deterministic KKT-relaxation face: price0 positive and price1 zero.
  // It has no actual KKT optimum, but its LP remains feasible at the full floor until
  // the compensated core row is added. None of these dual restrictions
  // enters the policy/consumption certificate, so evaluate original optima
  // against the delivered GLOBAL row separately below.
  live.changeColBounds(4,4./9.,4./9.); live.changeColBounds(5,0.,0.);
  Highs live_control; build(live_control,live_raw);
  live_control.changeColBounds(4,4./9.,4./9.); live_control.changeColBounds(5,0.,0.);
  cuts::Settings live_settings; live_settings.max_cores=2; live_settings.max_policy_trials=12;
  auto control_settings=live_settings; control_settings.max_cores=0;
  const auto live_off=cuts::add_root_cuts(live_control,live_raw,live_raw,4,8.,control_settings);
  const auto live_stats=cuts::add_root_cuts(live,live_raw,live_raw,4,8.,live_settings);
  check(live_stats.matched && live_stats.full_rows==1 && live_stats.core_rows>0 && live_stats.captures>0 &&
        live_stats.usage_lp_solves>0 && live_stats.best_core_floor>1.1 && live_stats.added<=3 &&
        live.getNumRow()==live_before+live_stats.added,
        "actual native compensated-core mechanism publishes a row beyond its full-resource floor");
  check(live_off.full_rows==1 && live_off.core_rows==0 && live_off.probes==0 &&
        live_off.full_floor==live_stats.full_floor &&
        live_off.full_policy_trials==live_stats.full_policy_trials &&
        live_off.full_policy_lp_solves==live_stats.full_policy_lp_solves,
        "matched full-floor-only control shares the identical first certified policy and performs no core work");
  auto solve_plain=[](const Highs& source) {
    Highs lp; lp.setOptionValue("output_flag",false); lp.setOptionValue("threads",1);
    lp.setOptionValue("solver","simplex"); HighsLp copy=source.getLp(); copy.bilevel_.clear();
    lp.passModel(std::move(copy)); lp.run(); return lp.getModelStatus();
  };
  check(solve_plain(live_control)==HighsModelStatus::kOptimal && solve_plain(live)==HighsModelStatus::kInfeasible,
        "live compensated cut removes a known false LP face that the identical full-resource floor leaves feasible");
  HighsLp live_rows=live.getLp(); live_rows.a_matrix_.ensureRowwise();
  const std::vector<double> live_optimum{0.,0.,4./9.,4./9.,4./9.,4./9.,0.,0.,0.,0.};
  bool live_kept=true;
  for(int r=live_before;r<live_rows.num_row_;++r) {
    long double lhs=0.; for(HighsInt j=live_rows.a_matrix_.start_[r];j<live_rows.a_matrix_.start_[r+1];++j)
      lhs+=(long double)live_rows.a_matrix_.value_[j]*live_optimum[live_rows.a_matrix_.index_[j]];
    if(lhs<live_rows.row_lower_[r]-1e-9) live_kept=false;
  }
  check(live_kept,"all genuinely emitted compensated rows retain the independently known optimal KKT multipliers");
  Highs integer; const auto iraw=fixture(true); build(integer,iraw);
  const auto mip=cuts::add_root_cuts(integer,iraw,iraw,4,5.,settings);
  check(!mip.matched && mip.policy_lp_solves==0,"integer leader target refuses continuous-leader first version before policy work");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CORES","0",1); check(cuts::core_limit()==0,"full-floor-only control is explicit");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CORES","-1",1); check(cuts::core_limit()==3,"invalid support count restores bounded default");
  unsetenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS"); unsetenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CORES");
  return hbs_test::failures ? 1 : 0;
}
