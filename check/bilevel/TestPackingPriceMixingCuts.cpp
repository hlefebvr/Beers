#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>
#include <Highs.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"
namespace cuts = highs::bilevel::core::packing_price_mixing_cuts;
namespace price = highs::bilevel::core::vector_price_bound;
namespace util = highs::bilevel::util;
using hbs_test::check;
namespace {
util::InstanceData fixture(bool binary=false, double follower_upper=kHighsInf) {
  util::InstanceData raw;
  raw.num_primal_vars=4; raw.ul_num_primal_vars=raw.ll_num_primal_vars=2;
  raw.ul_num_primal_constraints=1; raw.ll_num_primal_constraints=4; raw.num_primal_constraints=5;
  raw.constraint_sense={'>','<','<','<','<'}; raw.primal_vars.resize(4);
  raw.A.add_entry(0,0,-1.); raw.A.add_entry(1,0,-1.); raw.a.add_entry(0,-1.5);
  raw.D.add_entry(2,1,1.); raw.D.add_entry(3,1,.25); raw.b.add_entry(1,.5);
  raw.D.add_entry(2,2,.25); raw.D.add_entry(3,2,1.); raw.b.add_entry(2,.5);
  for (int i=0;i<2;++i) {
    raw.primal_vars.add_entry(i,0.,1.,binary ? 'B' : 'C',"x"+std::to_string(i));
    raw.primal_vars.add_entry(2+i,0.,follower_upper,'C',"y"+std::to_string(i));
    // Deliberately reversed gate partners.
    raw.C.add_entry(1-i,3+i,1.); raw.D.add_entry(2+i,3+i,1.); raw.b.add_entry(3+i,1.);
    raw.du.add_entry(2+i,1.); raw.dl.add_entry(2+i,1.);
    raw.ll_var_with_lb_idxs.push_back(2+i);
    if (follower_upper<kHighsInf) raw.ll_var_with_ub_idxs.push_back(2+i);
  }
  raw.ll_num_var_with_lb=int(raw.ll_var_with_lb_idxs.size());
  raw.ll_num_var_with_ub=int(raw.ll_var_with_ub_idxs.size());
  return raw;
}
util::InstanceData permute_follower_rows(const util::InstanceData& raw,
                                       const std::vector<int>& new_to_old) {
  util::InstanceData out=raw;
  out.C=util::SparseMatrix(); out.D=util::SparseMatrix(); out.b.clear();
  const int first=raw.ul_num_primal_constraints;
  // ModelBuilder consumes each sparse block and RHS in increasing row order.
  // Reorder the mathematical rows, then emit their triplets in that new order.
  for (int r=0;r<int(new_to_old.size());++r) {
    const int old_row=first+new_to_old[r], new_row=first+r;
    out.constraint_sense[new_row]=raw.constraint_sense[old_row];
    for (int k=0;k<raw.C.num_nonzeros();++k)
      if (raw.C.row(k)==old_row)
        out.C.add_entry(raw.C.col(k),new_row,raw.C.value(k));
    for (int k=0;k<raw.D.num_nonzeros();++k)
      if (raw.D.row(k)==old_row)
        out.D.add_entry(raw.D.col(k),new_row,raw.D.value(k));
    for (int k=0;k<raw.b.num_nonzeros();++k)
      if (raw.b.index(k)==old_row)
        out.b.add_entry(new_row,raw.b.value(k));
  }
  return out;
}
void build(Highs& target, const util::InstanceData& raw, bool pairs=true) {
  util::hgs_init(target); util::ModelBuilder::hpr(target,raw);
  util::ModelBuilder::dual_lower_level(target,raw,raw.num_primal_vars);
  if (!pairs) return;
  for (int r=0;r<raw.ll_num_primal_constraints;++r)
    check(target.addComplementarityRowPair(raw.ul_num_primal_constraints+r,4+r)==HighsStatus::kOk,
          "register original follower-row complementarity");
  for (int k=0;k<raw.ll_num_var_with_lb;++k)
    check(target.addComplementarityPair(raw.ll_var_with_lb_idxs[k],4+raw.lb_dual_pos(k),false)==HighsStatus::kOk,
          "register original zero-lower-bound complementarity");
  for (int k=0;k<raw.ll_num_var_with_ub;++k)
    check(target.addComplementarityPair(raw.ll_var_with_ub_idxs[k],4+raw.ub_dual_pos(k),true)==HighsStatus::kOk,
          "register original upper-bound complementarity");
}
double right(const cuts::CutResult& cut, const std::vector<double>& a, const std::vector<double>& lambda) {
  double r=0.; for (int i=0;i<int(a.size());++i) r+=cut.availability[i]*a[i];
  for (int s=0;s<int(lambda.size());++s) r+=cut.resource[s]*lambda[s]; return r;
}
}
int main() {
  price::Data d; d.item_count=2; d.p={1.,1.};
  d.follower_rows={{{0,1.},{1,.25}},{{0,.25},{1,1.}}}; d.b={.5,.5};
  d.leader_rows={{{0,1.},{1,1.}}}; d.d={1.5};
  const auto cut=cuts::separate(d,.5,{.25,.25},{.1,.1},{.2,.2});
  check(cut.valid && cut.nonzero_tau==2 && cut.violation>.074 &&
        std::abs(cut.tau[0]-.5)<1e-12 && std::abs(cut.tau[1]-.5)<1e-12,
        "mixing strictly separates a KKT relaxation point satisfying the tau-zero sum row");
  check(std::abs(.5-.75*.4-.2)<1e-12 && right(cut,{.25,.25},{.2,.2})>.274,
        "strictness control is live: tau-zero RHS .2, mixing RHS .275");
  // Independently solve tiny follower packings and obtain valid duals. Every
  // original leader point in the grid is allowed, including fractional ones.
  // Only competitive follower optima (value<=the VALID supplied U=.5) need
  // satisfy this optimality-valid inequality; retain all tested controls.
  int checked=0; bool all_valid=true;
  for (int i=0;i<=8;++i) for (int j=0;j<=8;++j) {
    const double a0=i/8.,a1=j/8.; if (a0+a1<.5-1e-12) continue;
    Highs follower; follower.setOptionValue("output_flag",false);
    follower.setOptionValue("threads",1); follower.setOptionValue("solver","simplex");
    HighsLp lp; lp.num_col_=2; lp.num_row_=2; lp.sense_=ObjSense::kMaximize;
    lp.col_cost_={1.,1.}; lp.col_lower_={0.,0.}; lp.col_upper_={a0,a1};
    lp.row_lower_={-kHighsInf,-kHighsInf}; lp.row_upper_={.5,.5};
    lp.a_matrix_.format_=MatrixFormat::kRowwise; lp.a_matrix_.start_={0,2,4};
    lp.a_matrix_.index_={0,1,0,1}; lp.a_matrix_.value_={1.,.25,.25,1.};
    follower.passModel(lp); follower.run();
    if (follower.getModelStatus()!=HighsModelStatus::kOptimal) { all_valid=false; continue; }
    const auto& sol=follower.getSolution(); const double obj=follower.getObjectiveValue();
    if (obj<=.5+1e-9) {
      ++checked; std::vector<double> lambda=sol.row_dual;
      for (double& v:lambda) v=std::max(0.,v);
      if (right(cut,{a0,a1},lambda)>obj+1e-8) all_valid=false;
    }
  }
  check(checked>=10 && all_valid,"all independently solved competitive grid follower optima satisfy the direct KKT cut");
  // Noncompetitive points can be excluded: this family intentionally uses U.
  check(!cuts::separate(d,std::numeric_limits<double>::quiet_NaN(),{.25,.25},{.1,.1},{.2,.2}).valid,
        "nonfinite objective upper certificate is refused");
  check(!cuts::separate(d,.5,{.25,.25},{.1,.1},{-.1,.2}).valid,
        "negative resource-price guidance is refused");
  check(!cuts::separate(d,.5,{.25,.25},{1.1,.1},{.2,.2}).valid,
        "unboxed follower guidance is refused");
  auto bad=d; bad.b[0]=0.;
  check(!cuts::separate(bad,.5,{.25,.25},{.1,.1},{.2,.2}).valid,
        "zero-capacity simplex data is refused");

  const auto raw=fixture(); Highs target; build(target,raw);
  price::Data detected; std::string why;
  check(price::detect(raw,detected,why) && detected.leader_column==std::vector<int>({1,0}),
        "binding fixture exercises reversed gate partners");
  const int rows=target.getNumRow(); const auto pairs=target.getLp().bilevel_.pairs;
  const auto row_pairs=target.getLp().bilevel_.row_pairs;
  unsetenv("HBS_PACKING_PRICE_MIXING_CUTS");
  const auto binding=cuts::bind_original_kkt(target,raw,raw,4);
  check(binding.valid && binding.data.leader_column==std::vector<int>({1,0}) &&
        binding.data.follower_row==std::vector<int>({0,1}) &&
        binding.resource_dual_columns==std::vector<int>({4,5}),
        "shared binding detects canonical original rows and absolute resource duals without its parent enabled");
  check(target.getNumRow()==rows && target.getNumCol()==4+raw.num_ll_duals() &&
        target.getLp().bilevel_.pairs.size()==pairs.size() &&
        target.getLp().bilevel_.row_pairs.size()==row_pairs.size(),
        "shared binding does not mutate the target or request an upper seed");
  auto unequal_capacity=fixture();
  unequal_capacity.b.clear();
  unequal_capacity.b.add_entry(1,.5); unequal_capacity.b.add_entry(2,.75);
  unequal_capacity.b.add_entry(3,1.); unequal_capacity.b.add_entry(4,1.);
  const auto reordered=permute_follower_rows(unequal_capacity,{2,1,3,0});
  Highs reordered_target; build(reordered_target,reordered);
  const auto reordered_binding=cuts::bind_original_kkt(reordered_target,reordered,reordered,4);
  check(reordered_binding.valid &&
        reordered_binding.data.leader_column==std::vector<int>({1,0}) &&
        reordered_binding.data.cap_row==std::vector<int>({0,2}) &&
        reordered_binding.data.follower_row==std::vector<int>({1,3}) &&
        reordered_binding.resource_dual_columns==std::vector<int>({5,7}) &&
        reordered_binding.data.b==std::vector<double>({.75,.5}),
        "shared binding carries unequal capacities with reordered interleaved resource rows and their original dual indices");
  bool exact_resource_rows=reordered_binding.valid && reordered_binding.data.follower_rows.size()==2;
  if (exact_resource_rows) {
    const auto& first_resource=reordered_binding.data.follower_rows[0];
    const auto& second_resource=reordered_binding.data.follower_rows[1];
    exact_resource_rows=first_resource.size()==2 && second_resource.size()==2 &&
        first_resource[0].column==0 && first_resource[0].value==.25 &&
        first_resource[1].column==1 && first_resource[1].value==1. &&
        second_resource[0].column==0 && second_resource[0].value==1. &&
        second_resource[1].column==1 && second_resource[1].value==.25;
  }
  check(exact_resource_rows,
        "canonical resource coefficients are checked exactly rather than by row count or names");
  Highs binding_stale_pair; build(binding_stale_pair,reordered);
  binding_stale_pair.changeRowBounds(2,-kHighsInf,.625);
  const auto stale_pair_refusal=cuts::bind_original_kkt(binding_stale_pair,reordered,reordered,4);
  check(!stale_pair_refusal.valid && stale_pair_refusal.resource_dual_columns.empty() &&
        stale_pair_refusal.reason.find("complementarity")!=std::string::npos,
        "changed row capacity with stale row-pair reference refuses before the row-prefix guard");
  auto changed_capacity=reordered;
  changed_capacity.b.clear();
  for (int k=0;k<reordered.b.num_nonzeros();++k)
    changed_capacity.b.add_entry(reordered.b.index(k),reordered.b.index(k)==2 ? .625 : reordered.b.value(k));
  // Rebuild the target so row-pair references match its changed capacity.
  // The exact actual-row/RHS guard, rather than a stale pair, must reject it.
  Highs binding_wrong_rhs; build(binding_wrong_rhs,changed_capacity);
  const auto rhs_refusal=cuts::bind_original_kkt(binding_wrong_rhs,reordered,reordered,4);
  check(!rhs_refusal.valid && rhs_refusal.data.item_count==0 &&
        rhs_refusal.resource_dual_columns.empty() && rhs_refusal.reason.find("primal row")!=std::string::npos,
        "a changed mapped resource capacity refuses and exposes no partially bound data");
  const auto built_rhs_refusal=cuts::bind_original_kkt(binding_wrong_rhs,reordered,changed_capacity,4);
  check(!built_rhs_refusal.valid && built_rhs_refusal.resource_dual_columns.empty() &&
        built_rhs_refusal.reason.find("raw/built")!=std::string::npos,
        "raw versus built resource capacities are checked independently of matching target row pairs");
  Highs binding_wrong_resource; build(binding_wrong_resource,reordered);
  binding_wrong_resource.changeCoeff(2,2,.5);
  const auto resource_refusal=cuts::bind_original_kkt(binding_wrong_resource,reordered,reordered,4);
  check(!resource_refusal.valid && resource_refusal.reason.find("primal row")!=std::string::npos,
        "a changed mapped resource coefficient refuses despite identical names and capacities");
  Highs binding_wrong_stationarity; build(binding_wrong_stationarity,reordered);
  binding_wrong_stationarity.changeCoeff(reordered.num_primal_constraints,5,-2.);
  const auto stationarity_refusal=cuts::bind_original_kkt(binding_wrong_stationarity,reordered,reordered,4);
  check(!stationarity_refusal.valid && stationarity_refusal.reason.find("stationarity")!=std::string::npos,
        "shared binding refuses wrong resource stationarity despite plausible original dual columns");
  Highs binding_no_pairs; build(binding_no_pairs,reordered,false);
  const auto missing_pair_refusal=cuts::bind_original_kkt(binding_no_pairs,reordered,reordered,4);
  check(!missing_pair_refusal.valid && missing_pair_refusal.reason.find("complementarity")!=std::string::npos,
        "shared binding requires full actual KKT complementarity without running any seed search");
  const auto shifted_binding=cuts::bind_original_kkt(reordered_target,reordered,reordered,5);
  check(!shifted_binding.valid && shifted_binding.resource_dual_columns.empty(),
        "shared binding refuses a shifted absolute dual block");
  const auto off=cuts::add_root_cuts(target,raw,raw,4,5.);
  check(!off.enabled && off.probes==0 && off.seed_lp_solves==0 && target.getNumRow()==rows,
        "default-off gate performs no work or target mutation");
  setenv("HBS_PACKING_PRICE_MIXING_CUTS","1",1);
  cuts::Settings settings; settings.max_rounds=3; settings.annotated_probe=false;
  const auto on=cuts::add_root_cuts(target,raw,raw,4,5.,settings);
  check(on.matched && on.added>0 && on.probes>0 && on.seed_lp_solves>0 && on.upper>=.5-1e-8 &&
        target.getNumRow()==rows+on.added && target.getNumCol()==4+raw.num_ll_duals(),
        "actual producer obtains guarded upper and adds original KKT summed rows");
  check(target.getLp().bilevel_.pairs.size()==pairs.size() && target.getLp().bilevel_.row_pairs.size()==row_pairs.size(),
        "cut delivery preserves original complementarity annotations");
  // Independently known global optimum: native leader x=(1,.5), availability
  // in follower order(.5,0), y=(.5,0), resource lambda0, gate mu=(1,1), nu0.
  // These duals give objective .5 and obey every complementarity condition.
  if (on.added>0) {
    HighsLp lp=target.getLp(); lp.a_matrix_.ensureRowwise();
    const std::vector<double> optimum{1.,.5,.5,0.,0.,0.,1.,1.,0.,0.};
    bool kept=true;
    for (int r=rows;r<target.getNumRow();++r) {
      double lhs=0.; for (HighsInt k=lp.a_matrix_.start_[r];k<lp.a_matrix_.start_[r+1];++k)
        lhs+=lp.a_matrix_.value_[k]*optimum[lp.a_matrix_.index_[k]];
      if (lhs<lp.row_lower_[r]-1e-8) kept=false;
    }
    check(kept,"all delivered mapped rows retain an independently known original-KKT global optimum");
  }
  const auto stopped=cuts::add_root_cuts(target,raw,raw,4,0.,settings);
  check(stopped.added==0 && stopped.seed_lp_solves==0 && stopped.probes==0,
        "zero global allowance refuses before auxiliary work");
  Highs malformed; build(malformed,raw,false);
  const auto no_pairs=cuts::add_root_cuts(malformed,raw,raw,4,5.,settings);
  check(!no_pairs.matched && no_pairs.seed_lp_solves==0 && no_pairs.reason.find("complementarity")!=std::string::npos,
        "stationarity-only target cannot claim the required strong-duality identity");
  Highs stale; build(stale,raw); stale.passColName(0,"wrong-name");
  check(!cuts::add_root_cuts(stale,raw,raw,4,5.,settings).matched,
        "stale original column name refuses before upper search");
  Highs wrong_cost; build(wrong_cost,raw); wrong_cost.changeColCost(2,2.);
  check(!cuts::add_root_cuts(wrong_cost,raw,raw,4,5.,settings).matched,
        "changed target objective cannot reuse the profit certificate");
  Highs wrong_stationarity; build(wrong_stationarity,raw);
  wrong_stationarity.changeCoeff(raw.num_primal_constraints,4,-2.);
  check(!cuts::add_root_cuts(wrong_stationarity,raw,raw,4,5.,settings).matched,
        "changed stationarity coefficient is refused despite matching dual names");
  Highs negative_nu; build(negative_nu,raw);
  negative_nu.changeColBounds(4+raw.lb_dual_pos(0),-1.,kHighsInf);
  check(!cuts::add_root_cuts(negative_nu,raw,raw,4,5.,settings).matched,
        "negative lower-bound dual sign cannot use the nonnegative dual-value proof");
  check(!cuts::add_root_cuts(target,raw,raw,5,5.,settings).matched,
        "plausible-width shifted original dual block is refused");
  Highs scaled; build(scaled,raw); scaled.setOptionValue("user_objective_scale",1);
  check(!cuts::add_root_cuts(scaled,raw,raw,4,5.,settings).matched,
        "user objective scaling is refused");
  const auto binary=fixture(true); Highs integral; build(integral,binary);
  check(!cuts::add_root_cuts(integral,binary,binary,4,5.,settings).matched,
        "integer target leaders cannot use a continuous-domain upper cutoff");
  auto changed=raw; changed.dl.clear(); changed.dl.add_entry(2,2.); changed.dl.add_entry(3,1.);
  Highs changed_data; build(changed_data,changed);
  check(!cuts::add_root_cuts(changed_data,raw,changed,4,5.,settings).matched,
        "raw/built follower objective mismatch is refused");
  const auto tight=fixture(false,.5); Highs tight_target; build(tight_target,tight);
  check(!cuts::add_root_cuts(tight_target,raw,tight,4,5.,settings).matched,
        "tightened follower upper bound with a live eta multiplier is refused");
  // When eta is genuinely fixed0, that extra bound contributes nothing to
  // the dual-value proof. This admission check still uses an unchanged
  // leader domain and zero lower bounds.
  for (int pos=0;pos<tight.ll_num_var_with_ub;++pos)
    tight_target.changeColBounds(4+tight.ub_dual_pos(pos),0.,0.);
  const auto pinned=cuts::add_root_cuts(tight_target,raw,tight,4,5.,settings);
  check(pinned.matched && pinned.seed_lp_solves>0,
        "live fixed-eta control passes the tightened-upper-bound admission guard");
  unsetenv("HBS_PACKING_PRICE_MIXING_CUTS");
  return hbs_test::failures ? 1 : 0;
}
