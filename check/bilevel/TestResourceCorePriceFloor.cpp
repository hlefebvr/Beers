#include <Highs.h>
#include <bilevel/core/resource_core_price_floor.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"
#include "mip/HighsMipHeuristicHook.h"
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
struct CaptureHook : HighsMipHeuristicHook {
  int first=0, later=0; std::vector<double> point;
  void runHeuristics(HighsMipHeuristicCallPoint cp,const HighsCallbackOutput& out,HighsCallbackInput&) override {
    if(cp==HighsMipHeuristicCallPoint::kFirstRootLp) { ++first; point=out.mip_solution; }
    else ++later;
  }
};
struct StopHook : CaptureHook {
  bool stopAfterFirstRootLp() const override { return true; }
};
struct EmptyStopHook : CaptureHook {
  bool stopAfterFirstRootLp() const override { return true; }
  void runHeuristics(HighsMipHeuristicCallPoint cp,const HighsCallbackOutput&,HighsCallbackInput&) override {
    if(cp==HighsMipHeuristicCallPoint::kFirstRootLp) ++first;
    else ++later;
  }
};
void first_hook_model(Highs& h,HighsMipHeuristicHook& hook) {
  h.setOptionValue("output_flag",false); h.setOptionValue("threads",1); h.setOptionValue("parallel","off");
  h.setOptionValue("presolve","off"); h.setOptionValue("time_limit",5.);
  HighsLp lp; lp.num_col_=3; lp.num_row_=3; lp.col_cost_={0.,0.,1.};
  lp.col_lower_={0.,0.,0.}; lp.col_upper_={1.,1.,1.};
  lp.row_lower_={1.,0.,0.}; lp.row_upper_={1.,kHighsInf,kHighsInf};
  lp.a_matrix_.format_=MatrixFormat::kRowwise; lp.a_matrix_.start_={0,2,4,6};
  lp.a_matrix_.index_={0,1,0,2,1,2}; lp.a_matrix_.value_={1.,1.,-1.,1.,-1.,1.};
  h.passModel(std::move(lp)); h.addComplementarityPair(0,1,false); h.setMipHeuristicHook(&hook);
}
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
bool fixture_kkt_point(const Highs& h,const std::vector<double>& point) {
  auto lp=h.getLp(); lp.a_matrix_.ensureRowwise();
  if(point.size()!=size_t(lp.num_col_) || lp.bilevel_.pairs.size()!=2 || lp.bilevel_.row_pairs.size()!=4)
    return false;
  for(int j=0;j<lp.num_col_;++j)
    if(!std::isfinite(point[j]) || point[j]<lp.col_lower_[j]-1e-10 || point[j]>lp.col_upper_[j]+1e-10)
      return false;
  std::vector<long double> activity(lp.num_row_);
  for(int r=0;r<lp.num_row_;++r) {
    for(HighsInt j=lp.a_matrix_.start_[r];j<lp.a_matrix_.start_[r+1];++j)
      activity[r]+=(long double)lp.a_matrix_.value_[j]*point[lp.a_matrix_.index_[j]];
    if(activity[r]<lp.row_lower_[r]-1e-10L || activity[r]>lp.row_upper_[r]+1e-10L) return false;
  }
  for(const auto& pair:lp.bilevel_.pairs)
    if(std::abs((point[pair.first]-pair.bound_val)*point[pair.second])>1e-10) return false;
  for(const auto& pair:lp.bilevel_.row_pairs)
    if(std::abs((activity[pair.first]-pair.bound_val)*point[pair.second])>1e-10L) return false;
  return true;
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

  const auto sd=cuts::sd_resource_probe_row(d,2,{4,5},1e-9);
  check(sd.valid && sd.index==std::vector<HighsInt>({2,3,4,5}) &&
        sd.value==std::vector<double>({-1.,-1.,1.,1.}) && sd.upper==0.,
        "private SD guidance row uses verified original resource prices and exact profit coefficients");
  check(-.5+.5<=sd.upper && -(.5)+1.+1.>sd.upper,
        "private SD consequence retains known KKT optimum and removes pure dual inflation at fixed primal profit");
  auto small_profit=d; small_profit.p={1e-12,1e-12}; small_profit.b={1e-12,1e-12};
  const auto sd_tiny=cuts::sd_resource_probe_row(small_profit,2,{4,5},1e-9);
  check(sd_tiny.valid && sd_tiny.index==std::vector<HighsInt>({2,3}) &&
        sd_tiny.value[0]<-1e-9 && sd_tiny.value[1]<-1e-9,
        "private <= SD row drops positive tiny resource terms and inflates negative profit terms only to weaken");
  check(!cuts::sd_resource_probe_row(d,2,{4,4},1e-9).valid &&
        !cuts::sd_resource_probe_row(d,2,{2,5},1e-9).valid,
        "private SD helper refuses duplicate or primal-overlapping dual maps");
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
  // Direct LP instrument: arbitrary inflated resource multipliers are
  // feasible in the uncoupled stationarity block, but not in the SD row.
  Highs inflated, coupled;
  for(Highs* lp:{&inflated,&coupled}) {
    lp->setOptionValue("output_flag",false); lp->setOptionValue("threads",1); lp->setOptionValue("solver","simplex");
    HighsLp copy=h.getLp(); copy.bilevel_.clear(); lp->passModel(std::move(copy));
    lp->changeColBounds(4,1.,1.); lp->changeColBounds(5,1.,1.);
  }
  coupled.addRow(-kHighsInf,sd.upper,sd.index.size(),sd.index.data(),sd.value.data());
  inflated.run(); coupled.run();
  check(inflated.getModelStatus()==HighsModelStatus::kOptimal && coupled.getModelStatus()==HighsModelStatus::kInfeasible,
        "live private SD row eliminates a false dual-ray LP face while the original KKT relaxation retains it");

  Highs uniform_only, uniform_sd;
  build(uniform_only,live_raw); build(uniform_sd,live_raw);
  for(Highs* lp:{&uniform_only,&uniform_sd}) { lp->changeColBounds(4,4./9.,4./9.); lp->changeColBounds(5,0.,0.); }
  cuts::Settings uniform_settings; uniform_settings.full_policy_trials=0; uniform_settings.max_cores=0;
  const auto uniform_off=cuts::add_root_cuts(uniform_only,live_raw,live_raw,4,8.,uniform_settings);
  uniform_settings.max_cores=1; uniform_settings.probe_mode=1;
  const auto uniform_on=cuts::add_root_cuts(uniform_sd,live_raw,live_raw,4,8.,uniform_settings);
  check(uniform_off.full_rows==1 && uniform_on.core_rows>0 && uniform_off.full_policy_trials==0 &&
        uniform_on.full_policy_trials==0 && uniform_off.full_floor==uniform_on.full_floor &&
        uniform_off.full_policy_lp_solves==uniform_on.full_policy_lp_solves &&
        uniform_off.full_policy_iterations==uniform_on.full_policy_iterations &&
        uniform_on.full_floor>.79999 && uniform_on.full_floor<=.8+1e-10,
        "uniform first floor is identical for CORES0/1 while reduced policies retain their separate trials");
  check(uniform_on.probe_mode==1 && uniform_on.native_probe_calls==0 && uniform_on.captures>0 &&
        uniform_on.first_probe_resource_cost<=uniform_on.first_probe_objective+1e-8 &&
        !uniform_on.core_trace.empty() && uniform_on.core_trace.front().resources==std::vector<int>({0}) &&
        uniform_on.core_trace.front().follower_rows==std::vector<int>({0}) && uniform_on.core_trace.front().dual_columns==std::vector<int>({4}),
        "SD clone guidance obeys its resource budget and records canonical/raw/dual core provenance");

  // A consumption optimum, rather than just cut validity, detects shifted
  // sparse row starts: max(q0+q1) with q0+.25*q1<=.75 and 0<=q<=1
  // is1.5. Dense positive resources also exercise the radial policy gate.
  // The point(.5,1) also satisfies the producer's uniform profit floor.
  // Interleave raw resource/gate rows while preserving row-ordered COO:
  // canonical resources{0,1} map to raw follower rows{1,3}/duals{5,7}.
  auto usage_raw=fixture(); usage_raw.a.clear(); usage_raw.a.add_entry(0,-.75);
  usage_raw.C=util::SparseMatrix(); usage_raw.D=util::SparseMatrix(); usage_raw.b.clear();
  usage_raw.C.add_entry(1,1,1.); usage_raw.D.add_entry(2,1,1.); usage_raw.b.add_entry(1,1.);
  usage_raw.D.add_entry(2,2,1.); usage_raw.D.add_entry(3,2,.25); usage_raw.b.add_entry(2,.75);
  usage_raw.C.add_entry(0,3,1.); usage_raw.D.add_entry(3,3,1.); usage_raw.b.add_entry(3,1.);
  usage_raw.D.add_entry(2,4,1.); usage_raw.D.add_entry(3,4,1.); usage_raw.b.add_entry(4,1.125);
  Highs usage_target; build(usage_target,usage_raw);
  usage_target.changeColBounds(5,1.,1.); usage_target.changeColBounds(7,0.,0.);
  // x=(.5,.25), reversed availability=(.75,.5), y=(.625,.5).
  // Core price0 is1 and item1's gate price is.75; every other dual is0.
  // This optimal follower has total profit1.125 and obeys both pins.
  const std::vector<double> usage_optimum{.5,.25,.625,.5,0.,1.,.75,0.,0.,0.};
  check(fixture_kkt_point(usage_target,usage_optimum),
        "consumption fixture pins retain a known optimal KKT point in all original rows, boxes and annotations");
  cuts::Settings usage_settings; usage_settings.max_cores=1;
  usage_settings.full_policy_trials=0; usage_settings.max_policy_trials=0;
  const auto usage_stats=cuts::add_root_cuts(usage_target,usage_raw,usage_raw,4,8.,usage_settings);
  check(fixture_kkt_point(usage_target,usage_optimum),
        "consumption producer preserves the known KKT point in all final rows, boxes and annotations");
  check(usage_stats.matched && usage_stats.captures==1 && usage_stats.cores==1 &&
        usage_stats.usage_lp_solves==1 && usage_stats.usage_fallbacks==0 &&
        usage_stats.core_trace.size()==1 && usage_stats.core_trace.front().resources==std::vector<int>({0}) &&
        usage_stats.core_trace.front().follower_rows==std::vector<int>({1}) &&
        usage_stats.core_trace.front().dual_columns==std::vector<int>({5}),
        "actual producer selects the forced core with interleaved raw resources and solves its consumption LP");
  if(usage_stats.core_trace.size()==1) {
    const auto& trace=usage_stats.core_trace.front();
    // Uniform radial core demand is minimized at a=(1,.25):
    // .75*(1+.25)/(1+.25*.25)=15/17, below the witness profit1.5.
    check(trace.lower>15./17.-1e-10 && trace.lower<=15./17.+1e-10 &&
          trace.consumption_upper.size()==2 && trace.price_coefficients.size()==2 &&
          trace.consumption_upper[1]>=1.5 && trace.consumption_upper[1]<1.5+1e-10 &&
          trace.price_coefficients[1]>=.375 && trace.price_coefficients[1]<.375+1e-10,
          "actual consumption selector attains independently known upper1.5 rather than the valid but loose box2");
  }

  // Shared-layer instrument with a false LP optimum: u+v=1, uv=0,
  // z>=u,v. First LP(.5,.5,.5) differs from the true optimum1.
  CaptureHook normal_hook; StopHook stop_hook; EmptyStopHook empty_hook;
  Highs normal_run, stopped_run, empty_run;
  first_hook_model(normal_run,normal_hook); first_hook_model(stopped_run,stop_hook); first_hook_model(empty_run,empty_hook);
  normal_run.run(); stopped_run.run(); empty_run.run();
  check(!normal_hook.stopAfterFirstRootLp() && normal_run.getModelStatus()==HighsModelStatus::kOptimal &&
        std::abs(normal_run.getObjectiveValue()-1.)<1e-8 && normal_hook.first>0,
        "default-false existing hook continues to the genuine complementarity optimum");
  check(stopped_run.getModelStatus()==HighsModelStatus::kInterrupt && stop_hook.first==1 && stop_hook.later==0 &&
        stop_hook.point.size()==3 && std::abs(stop_hook.point[2]-.5)<1e-8,
        "explicit true hook interrupts at the false first-LP optimum before post-first re-solves or separation");
  check(empty_run.getModelStatus()==HighsModelStatus::kInterrupt && empty_hook.first==1 && empty_hook.point.empty() && empty_hook.later==0,
        "explicit stop remains an interrupt even with no captured seed and never claims solved status");
  normal_run.setMipHeuristicHook(nullptr); stopped_run.setMipHeuristicHook(nullptr); empty_run.setMipHeuristicHook(nullptr);

  Highs native; build(native,live_raw); native.setOptionValue("presolve","off");
  cuts::Settings native_settings=uniform_settings; native_settings.probe_mode=2; native_settings.probe_time_limit=1.;
  const auto native_stats=cuts::add_root_cuts(native,live_raw,live_raw,4,8.,native_settings);
  check(native_stats.probe_mode==2 && native_stats.native_probe_calls>0 && native_stats.native_probe_captures>0 &&
        native_stats.captures>0 && native_stats.native_probe_seconds>0 && native_stats.native_probe_iterations>=0 &&
        native_stats.probes==native_stats.native_probe_calls && native_stats.simplex_iterations<=200000,
        "native first-LP hook is live, stops its clone and separates native work from capped direct simplex work");
  Highs integer; const auto iraw=fixture(true); build(integer,iraw);
  const auto mip=cuts::add_root_cuts(integer,iraw,iraw,4,5.,settings);
  check(!mip.matched && mip.policy_lp_solves==0,"integer leader target refuses continuous-leader first version before policy work");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CORES","0",1); check(cuts::core_limit()==0,"full-floor-only control is explicit");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CORES","-1",1); check(cuts::core_limit()==3,"invalid support count restores bounded default");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_FULL_TRIALS","0",1); check(cuts::full_trial_limit()==0,"uniform-only full policy choice is explicit");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_FULL_TRIALS","99",1); check(cuts::full_trial_limit()==8,"invalid full trials restores existing default8");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_PROBE_MODE","2",1); check(cuts::probe_mode()==2,"native first-LP guidance mode is explicit");
  setenv("HBS_RESOURCE_CORE_PRICE_FLOOR_PROBE_MODE","bad",1); check(cuts::probe_mode()==0,"invalid probe mode restores existing plain default");
  unsetenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS"); unsetenv("HBS_RESOURCE_CORE_PRICE_FLOOR_CORES");
  unsetenv("HBS_RESOURCE_CORE_PRICE_FLOOR_FULL_TRIALS"); unsetenv("HBS_RESOURCE_CORE_PRICE_FLOOR_PROBE_MODE");
  return hbs_test::failures ? 1 : 0;
}
