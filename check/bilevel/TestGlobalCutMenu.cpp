#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <Highs.h>
#include "lp_data/HighsGlobalCutMenu.h"
#include "mip/HighsGlobalCutMenu.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipHeuristicHook.h"
#include "presolve/HighsPostsolveStack.h"
#include "TestUtil.hpp"

using hbs_test::check;
namespace {
// u+v=1, s+t=1/4, u*v=s*t=0. z>=u,v; w>=4s,4t;
// w+u>=3/2; min 2z+w. Independent optimum is3 (u=1,w=1).
// Root LP: u=v=1/2,z=1/2,w=1, so the GLOBAL menu w>=1 is
// unviolated at the root. In the u=1 child, unresolved s=t=1/8
// permits w=1/2, and the menu must be selected at a non-root node.
HighsLp fixture() {
  HighsLp lp; lp.num_col_=6; lp.num_row_=7;
  lp.col_cost_={0,0,0,0,2,1}; lp.col_lower_.assign(6,0);
  lp.col_upper_={1,1,.25,.25,1,2};
  lp.row_lower_={1,.25,0,0,0,0,1.5};
  lp.row_upper_={1,.25,kHighsInf,kHighsInf,kHighsInf,kHighsInf,kHighsInf};
  lp.a_matrix_.format_=MatrixFormat::kRowwise;
  lp.a_matrix_.start_={0,2,4,6,8,10,12,14};
  lp.a_matrix_.index_={0,1,2,3,0,4,1,4,2,5,3,5,0,5};
  lp.a_matrix_.value_={1,1,1,1,-1,1,-1,1,-4,1,-4,1,1,1};
  lp.bilevel_.pairs={{0,1},{2,3}};
  lp.integrality_.assign(6,HighsVarType::kContinuous);
  return lp;
}
HighsGlobalCutMenuRow row() {
  HighsGlobalCutMenuRow result; result.index={5}; result.value={1}; result.lower=1; return result;
}
struct Observer : HighsMipHeuristicHook {
  HighsMipSolver* solver=nullptr;
  bool root_untouched=true;
  int roots=0;
  bool age_menu=false;
  bool aged=false;
  int aged_rows=0;
  void runHeuristics(HighsMipHeuristicCallPoint point,const HighsCallbackOutput& out,HighsCallbackInput&) override {
    auto& data=*solver->mipdata_;
    if (point==HighsMipHeuristicCallPoint::kRootDone) {
      ++roots;
      root_untouched &= data.global_menu_seeded_generation_!=data.global_menu_.generation &&
                        data.global_menu_seeded_==0 && data.global_menu_node_selected_.load()==0;
      root_untouched &= data.getLp().getObjective()<2.000001;
    }
    if (age_menu && !aged && point==HighsMipHeuristicCallPoint::kNode) {
      auto& pool=data.getCutPool(); const HighsInt before=pool.getNumCuts();
      for(int i=0;i<100;++i) pool.performAging();
      aged_rows=before-pool.getNumCuts(); aged=true;
    }
    (void)out;
  }
};
void configure(Highs& owner) {
  owner.setOptionValue("output_flag",false);
  owner.setOptionValue("threads",1); owner.setOptionValue("parallel","off");
  owner.setOptionValue("presolve","off"); owner.setOptionValue("time_limit",20.);
  owner.setOptionValue("mip_allow_restart",false);
  owner.setOptionValue("mip_complementarity_root_cuts",false);
  owner.setOptionValue("mip_complementarity_node_cuts",false);
  owner.setOptionValue("mip_bilevel_root_heuristics",false);
  owner.setOptionValue("mip_heuristic_effort",0.);
  for(const char* option : {"mip_heuristic_run_feasibility_jump","mip_heuristic_run_rins",
      "mip_heuristic_run_rens","mip_heuristic_run_root_reduced_cost","mip_heuristic_run_zi_round",
      "mip_heuristic_run_shifting"}) owner.setOptionValue(option,false);
}
struct Outcome {
  HighsModelStatus status=HighsModelStatus::kNotset;
  double objective=kHighsInf;
  int roots=0,seeded=0,node_selected=0,first_depth=-1,reinserted=0,aged_rows=0;
  bool root_untouched=false;
};
Outcome solve(bool menu,bool age=false) {
  Highs owner; configure(owner);
  check(owner.passModel(fixture())==HighsStatus::kOk,"pass independent non-root delivery fixture");
  if(menu) check(owner.setGlobalCutMenu({row()})==HighsStatus::kOk,"register a caller-proved global row without model mutation");
  check(owner.initializeMultiThreading()==HighsStatus::kOk,"initialize serial global-menu test scheduler");
  HighsProfiling profiling; owner.initializeSingleThreadedProfiling(&profiling);
  HighsCallback callback(nullptr); Observer observer; callback.mip_heuristic_hook=&observer;
  HighsSolution empty; HighsMipSolver solver(callback,owner.getOptions(),owner.getLp(),empty);
  if(menu) solver.setGlobalCutMenu(owner.getGlobalCutMenuRegistration());
  observer.solver=&solver; observer.age_menu=age;
  setenv("HIGHS_USERSOL_NODE_FREQ","1",1);
  solver.setProfiling(&profiling); solver.run();
  unsetenv("HIGHS_USERSOL_NODE_FREQ");
  Outcome result; result.status=solver.modelstatus_; result.objective=solver.primal_bound_;
  result.roots=observer.roots; result.root_untouched=observer.root_untouched; result.aged_rows=observer.aged_rows;
  if(solver.mipdata_) {
    const auto& data=*solver.mipdata_;
    result.seeded=data.global_menu_seeded_; result.node_selected=data.global_menu_node_selected_.load();
    result.first_depth=data.global_menu_first_selected_depth_.load(); result.reinserted=data.global_menu_reinserted_.load();
  }
  if(menu && !age && solver.mipdata_) {
    auto& pool=solver.mipdata_->getCutPool();
    std::vector<HighsInt> index{0,4}; std::vector<double> value{1,1};
    const HighsInt ordinary=pool.addCut(solver,index.data(),value.data(),2,0,HighsCutSense::kGe,false,false,false);
    check(ordinary>=0 && !pool.cutIsGlobalMenu(ordinary),"foreign ordinary cut has no menu attribution");
    if(ordinary>=0) {
      index={0,4}; value={1,1};
      const HighsInt duplicate=pool.addCut(solver,index.data(),value.data(),2,0,HighsCutSense::kGe,false,false,false);
      check(duplicate<0 && !pool.cutIsGlobalMenu(ordinary),"pool duplicate refusal cannot credit a foreign existing cut as menu delivery");
      pool.setCutFamilyGlobalMenu(ordinary); const auto generation=pool.getSlotGeneration(ordinary);
      pool.retractCut(ordinary); index={1,4}; value={1,1};
      const HighsInt reused=pool.addCut(solver,index.data(),value.data(),2,0,HighsCutSense::kGe,false,false,false);
      check(reused==ordinary && pool.getSlotGeneration(reused)>generation && !pool.cutIsGlobalMenu(reused),
            "a reused pool slot cannot inherit stale menu attribution");
    }
  }
  return result;
}
}
int main() {
  // The tiny tree otherwise finishes inside one full plunge, before the
  // existing ordinary node-separation boundary. Apply the same established
  // test-only search cadence to the control, public API, and aging arms.
  setenv("HBS_PLUNGE","1",1);
  Highs owner; owner.setOptionValue("output_flag",false); owner.setOptionValue("threads",1);
  check(owner.passModel(fixture())==HighsStatus::kOk,"construct registration lifetime fixture");
  const auto original=owner.getLp();
  check(owner.setGlobalCutMenu({row()})==HighsStatus::kOk && owner.getNumRow()==original.num_row_ &&
        owner.getLp().integrality_==original.integrality_ && owner.getLp().bilevel_.pairs.size()==2,
        "registration preserves main rows, types, and complementarity pairs");
  const auto registration=owner.getGlobalCutMenuRegistration();
  Highs clone; clone.setOptionValue("output_flag",false); clone.passOptions(owner.getOptions()); clone.passModel(owner.getModel());
  check(!clone.getGlobalCutMenuRegistration(),"passModel and passOptions cannot inherit a menu into a probe clone");
  HighsCallback callback(nullptr); HighsSolution empty;
  HighsMipSolver sub(callback,owner.getOptions(),owner.getLp(),empty,true,1);
  sub.setGlobalCutMenu(registration);
  check(!sub.global_cut_menu_,"explicit sub-MIP refuses registration inheritance");
  owner.clearSolver(); check(owner.getGlobalCutMenuRegistration()==registration,"clearSolver retains the immutable original registration");
  owner.passModel(owner.getModel()); check(!owner.getGlobalCutMenuRegistration(),"new passModel clears registration even on the same model");
  owner.setGlobalCutMenu({row()}); owner.clearGlobalCutMenu();
  check(!owner.getGlobalCutMenuRegistration(),"explicit menu clear changes no model rows");
  auto integer=fixture(); integer.integrality_[2]=HighsVarType::kInteger;
  Highs integral; integral.setOptionValue("output_flag",false); integral.passModel(integer);
  check(integral.setGlobalCutMenu({row()})==HighsStatus::kError,"registration requires every original column continuous");

  std::string why;
  auto changed=original; changed.col_upper_[5]=3;
  check(!highsGlobalCutMenuSnapshotMatches(*registration,changed,why),"a relaxed proof-domain box refuses stale menu use");
  changed=original; changed.col_upper_[5]=1.75;
  check(highsGlobalCutMenuSnapshotMatches(*registration,changed,why),"stronger original bounds preserve menu validity");
  changed=original; changed.a_matrix_.value_[0]=2;
  check(!highsGlobalCutMenuSnapshotMatches(*registration,changed,why),"changed original coefficients refuse stale menu use");
  changed=original; changed.bilevel_.pairs.pop_back();
  check(!highsGlobalCutMenuSnapshotMatches(*registration,changed,why),"removed complementarity premise refuses stale menu use");
  Highs appended; appended.setOptionValue("output_flag",false); appended.passModel(original);
  HighsInt col=5; double value=1;
  check(appended.addRow(0,kHighsInf,1,&col,&value)==HighsStatus::kOk &&
        highsGlobalCutMenuSnapshotMatches(*registration,appended.getLp(),why),"appended constraints retain the unchanged proof-domain prefix");

  auto annotated=original;
  annotated.bilevel_.sd_template.base_index={5}; annotated.bilevel_.sd_template.base_value={1};
  annotated.bilevel_.sd_template.aggregate_root=true;
  HighsLp::HighsSdLink sd_link; sd_link.u_col=0; sd_link.expr_index={1}; sd_link.expr_value={1};
  sd_link.expr_lb=0; sd_link.expr_ub=1; sd_link.u_lb=0; sd_link.u_ub=1;
  annotated.bilevel_.sd_template.links.push_back(sd_link);
  HighsLp::HighsSdCapBoundLink cap_link; cap_link.u_col=0; cap_link.h_col=1; cap_link.y_col=2;
  cap_link.m_installed=1; cap_link.outdeg=1;
  annotated.bilevel_.sd_capbound.links.push_back(cap_link);
  annotated.bilevel_.sd_capbound.published_num_col=6;
  auto& floor=annotated.bilevel_.deferred_objective_floor;
  floor.enabled=true; floor.lower=0; floor.original_cost=annotated.col_cost_; floor.original_offset=annotated.offset_;
  std::shared_ptr<const HighsGlobalCutMenuRegistration> annotation_registration;
  check(highsMakeGlobalCutMenu(annotated,{row()},annotation_registration,why) &&
        highsGlobalCutMenuSnapshotMatches(*annotation_registration,annotated,why) &&
        annotation_registration->snapshot.bilevel_.sd_template.links.size()==1 &&
        annotation_registration->snapshot.bilevel_.sd_capbound.links.size()==1 &&
        annotation_registration->snapshot.bilevel_.deferred_objective_floor.enabled,
        "generic registration retains live SD capacity and objective-floor premise snapshots");
  changed=annotated; changed.bilevel_.sd_template.links[0].expr_value[0]=2;
  check(!highsGlobalCutMenuSnapshotMatches(*annotation_registration,changed,why),
        "changed SD-template coefficient refuses a potentially dependent generic menu");
  changed=annotated; changed.bilevel_.sd_capbound.obj_ratio=2;
  check(!highsGlobalCutMenuSnapshotMatches(*annotation_registration,changed,why),
        "changed capacity-bound premise refuses a potentially dependent generic menu");
  changed=annotated; changed.bilevel_.deferred_objective_floor.lower=.5;
  check(!highsGlobalCutMenuSnapshotMatches(*annotation_registration,changed,why),
        "changed deferred floor refuses a potentially dependent generic menu");
  for(int premise=0;premise<3;++premise) {
    changed=annotated;
    if(premise==0) changed.bilevel_.sd_template=HighsLp::HighsSdTemplate();
    if(premise==1) changed.bilevel_.sd_capbound.clear();
    if(premise==2) changed.bilevel_.deferred_objective_floor.clear();
    check(!highsGlobalCutMenuSnapshotMatches(*annotation_registration,changed,why),
          "removing any SD capacity or floor premise refuses stale generic row consumption");
  }
  changed=annotated; changed.col_cost_[5]=2;
  check(!highsGlobalCutMenuSnapshotMatches(*annotation_registration,changed,why),
        "objective change invalidates the conservative generic floor/capacity premise snapshot");

  presolve::HighsPostsolveStack stack; stack.initializeIndexMaps(original.num_row_,original.num_col_);
  HighsMappedGlobalCutMenu mapped;
  check(highsMapGlobalCutMenu(*registration,original,original,stack,1e-9,1e15,1,mapped) &&
        mapped.rows.size()==1 && mapped.rows[0].index==std::vector<HighsInt>({5}),"strict serial identity mapping accepts an unchanged original support");
  std::vector<HighsInt> rows(original.num_row_);
  for(HighsInt i=0;i<original.num_row_;++i) rows[i]=i;
  // compressIndexMaps supports monotone deletion, not arbitrary cyclic
  // permutation (which would overwrite its source in place). Simulate a
  // real restart that removes the unrelated auxiliary z column instead.
  stack.compressIndexMaps(rows,{0,1,2,3,-1,4});
  Highs restarted; restarted.setOptionValue("output_flag",false); restarted.passModel(original);
  restarted.deleteCols(4,4);
  check(highsMapGlobalCutMenu(*registration,original,restarted.getLp(),stack,1e-9,1e15,2,mapped) &&
        mapped.generation==2 && mapped.rows.size()==1 && mapped.rows[0].index==std::vector<HighsInt>({4}),
        "restart generation rebuilds the surviving original-to-current identity after column removal");
  for(double shift : {0.,1.}) {
    presolve::HighsPostsolveStack transformed; transformed.initializeIndexMaps(original.num_row_,original.num_col_);
    transformed.linearTransform(5,2,shift);
    check(highsMapGlobalCutMenu(*registration,original,original,transformed,1e-9,1e15,1,mapped) && mapped.rows.empty() &&
          mapped.refused_columns==1,"same original index with a scaling or affine shift is explicitly refused");
  }
  presolve::HighsPostsolveStack chosen; chosen.initializeIndexMaps(original.num_row_,original.num_col_); chosen.markOptimalityFix(5);
  check(highsMapGlobalCutMenu(*registration,original,original,chosen,1e-9,1e15,1,mapped) && mapped.rows.empty(),
        "chosen recovery cannot certify identity-based menu transfer");
  presolve::HighsPostsolveStack duplicate; duplicate.initializeIndexMaps(original.num_row_,original.num_col_);
  check(duplicate.duplicateColumn(1,0,1,0,2,4,5,false,false,1e-9),"duplicate-column transformation instrument is live");
  check(highsMapGlobalCutMenu(*registration,original,original,duplicate,1e-9,1e15,1,mapped) && mapped.rows.empty(),
        "duplicate absorption does not inherit the kept column's original identity");
  presolve::HighsPostsolveStack missing; missing.initializeIndexMaps(original.num_row_,original.num_col_);
  missing.compressIndexMaps(rows,{0,1,2,3,4,-1}); auto fewer=original; fewer.num_col_=5; fewer.integrality_.resize(5);
  check(highsMapGlobalCutMenu(*registration,original,fewer,missing,1e-9,1e15,1,mapped) && mapped.rows.empty(),
        "eliminated nonzero original support refuses the row rather than guessing a substitution");
  presolve::HighsPostsolveStack exact; exact.initializeIndexMaps(original.num_row_,original.num_col_);
  check(highsMapGlobalCutMenu(*registration,original,original,exact,1,1e15,1,mapped) && mapped.rows.empty(),
        "backend omission threshold cannot discard a mapped coefficient");

  Highs parallel; configure(parallel); parallel.setOptionValue("threads",2); parallel.passModel(fixture());
  check(parallel.setGlobalCutMenu({row()})==HighsStatus::kError && !parallel.getGlobalCutMenuRegistration(),
        "unsupported thread count refuses menu registration before worker creation");
  Highs public_owner; configure(public_owner); public_owner.passModel(fixture());
  std::string log;
  public_owner.setOptionValue("output_flag",true); public_owner.setOptionValue("log_to_console",false);
  public_owner.setCallback([](int type,const std::string& message,const HighsCallbackOutput*,HighsCallbackInput*,void* data) {
    if(type==kCallbackLogging) static_cast<std::string*>(data)->append(message);
  },&log);
  public_owner.startCallback(kCallbackLogging);
  check(public_owner.setGlobalCutMenu({row()})==HighsStatus::kOk && public_owner.run()!=HighsStatus::kError &&
        public_owner.getModelStatus()==HighsModelStatus::kOptimal && std::abs(public_owner.getObjectiveValue()-3)<1e-8 &&
        log.find("stage=post-root-done generation=1 seeded=1")!=std::string::npos &&
        log.find("stage=node-selected")!=std::string::npos,
        "public Highs::run explicitly hands off the registry and actually selects its row in the tree");
  bool branch_optima=true;
  for(double u : {0.,1.}) for(double s : {0.,.25}) {
    const double t=.25-s,w=std::max({4*s,4*t,1.5-u});
    const double known=u==0 ? 3.5 : 3.;
    branch_optima &= std::abs(2+w-known)<1e-12 && w>=1;
  }
  check(branch_optima,"independent complementarity corners prove both branch values and the global menu row");
  const auto control=solve(false),on=solve(true),aged=solve(true,true);
  for (const auto* r : {&control,&on,&aged}) std::fprintf(stderr,"MENU outcome status=%d obj=%.12g roots=%d untouched=%d seeded=%d selected=%d depth=%d reinsert=%d aged=%d\n",int(r->status),r->objective,r->roots,r->root_untouched,r->seeded,r->node_selected,r->first_depth,r->reinserted,r->aged_rows);
  check(control.status==HighsModelStatus::kOptimal && std::abs(control.objective-3)<1e-8 && control.seeded==0,
        "independent ordinary pair control attains the known optimum3 without any menu");
  check(on.status==HighsModelStatus::kOptimal && std::abs(on.objective-3)<1e-8 && on.roots>0 && on.root_untouched &&
        on.seeded>0 && on.node_selected>0 && on.first_depth>0,
        "passive post-root menu is actually selected into a non-root LP while preserving both branch optima");
  check(aged.status==HighsModelStatus::kOptimal && std::abs(aged.objective-3)<1e-8 && aged.aged_rows>0 &&
        aged.reinserted>0 && aged.node_selected>0 && aged.first_depth>0,
        "cached global rows reinsert after real pool aging and are delivered by ordinary node separation");
  unsetenv("HBS_PLUNGE");
  return hbs_test::failures ? 1 : 0;
}
