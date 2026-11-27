// Tests of the node-LP engine composite (BeersLpKernel over the HiGHS LP
// LP): the composite's routes and fallbacks, the neutral route surface (hints, kept
// starts, retained bytes), the checkpoint cache and the cleanup lane, each
// compared with the native solver on the same LPs.
// Available under the MIT License; see LICENSE.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "beers/check/BeersLpTestKernel.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/BeersLpCleanupLane.h"
#include "beers/lp_iface/BeersLpStartStore.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#include "Highs.h"
#include "mip/HighsLpRelaxation.h"
#include "parallel/HighsParallel.h"

namespace {
void check(bool condition,const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}
LpModel smallModel(LpSense sense=LpSense::kMinimize) {
  // min x+2y, x+y>=3, x-y<=2, with a free third variable fixed by a
  // nonzero equality. A redundant ranged row exercises both logical bounds.
  LpModel m;
  m.num_col=4; m.num_row=4; m.sense=sense; m.offset=7;
  m.col_cost={1,2,0,0};
  if (sense==LpSense::kMaximize) for (double& c:m.col_cost) c=-c;
  m.col_lower={0,0,-kLpInf,2}; m.col_upper={10,10,kLpInf,2};
  m.row_lower={3,-kLpInf,4,-5}; m.row_upper={kLpInf,2,4,20};
  m.a_start={0,3,6,7,8}; m.a_index={0,1,3,0,1,3,2,2};
  m.a_value={1,1,2,1,-1,1,1,1};
  return m;
}
void setup(BeersTestLp& b, const LpModel& model, bool enabled) {
  enableNodeLp(b, enabled);
  LpSettings settings; settings.method=LpMethod::kDualSimplex;
  settings.presolve=LpToggle::kOff; settings.threads=LpThreads::kSerial;
  check(b.configure(settings)!=LpReturn::kError,"configure");
  check(b.loadModel(model)!=LpReturn::kError,"load");
}
LpSolveResult solve(BeersLpKernel& b, bool hint=true) {
  LpSolveRequest r; r.method=LpMethod::kDualSimplex;
  r.presolve=LpToggle::kOff;
  if (hint) r.hints=kLpHintBilevelPairTree;
  LpSolveResult result;
  // A declined request comes back unanswered with call status kError.
  check(b.solve(r,result)!=LpReturn::kError || result.route==LpSolveRoute::kUnanswered,"solve call");
  return result;
}
void compare(BeersLpKernel& kernel, BeersLpKernel& reference, const char* label) {
  const auto accepted_before=kernel.nodeStats().accepted;
  auto a=solve(kernel), b=solve(reference);
  check(a.status==b.status,std::string(label)+": status");
  if (a.status==LpStatus::kOptimal) {
    check(std::abs(a.objective-b.objective)<1e-7*(1+std::abs(b.objective)),std::string(label)+": objective");
    check(a.max_primal_infeasibility<=1e-7,std::string(label)+": primal residual");
    check(a.max_dual_infeasibility<=1e-7,std::string(label)+": dual residual");
    check(kernel.primalValuesValid() && kernel.dualValuesValid(),"valid solution");
    LpBasis basis; kernel.getBasis(basis); check(basis.valid,"valid basis");
    if (kernel.nodeStats().accepted>accepted_before && kernel.hasFactorization()) {
      const double* weights=kernel.dualEdgeWeights();
      if (weights) {
        // One positive weight per basis position. They are the engine's
        // own (its scaled units, exact or updated as its weight rule keeps
        // them), so they equal the squared norms of the exported rows of
        // B^-1 only on an LP it does not scale, right after an install
        // (beers-simplex-dual-edge-weights checks the order there).
        std::vector<double> copy(weights,weights+kernel.numRows()), inverse(kernel.numRows());
        for (int i=0;i<kernel.numRows();++i) {
          check(kernel.basisInverseRowDense(i,inverse.data())==LpReturn::kOk,"verified inverse export");
          check(std::isfinite(copy[i]) && copy[i]>0,"one positive DSE weight per basis position");
        }
        LpSparseVector column;
        for (int j=0;j<kernel.numCols();++j)
          check(kernel.tableauColumn(j,column)==LpReturn::kOk,"verified transformed column export");
      }
    }
  }
}
void scenarios() {
  {
    auto model=smallModel(LpSense::kMinimize);
    BeersLpKernel kernel, reference;
    setup(kernel,model,true); setup(reference,model,false);
    compare(kernel,reference,"bootstrap");
    compare(kernel,reference,"zero pivot");
    check(kernel.nodeStats().accepted>0,"kernel gate actually fired");
    const auto starts_before_reconfigure=(kernel.nodeStats().native_starts+kernel.nodeStats().slack_starts);
    LpSettings repeated_settings; repeated_settings.method=LpMethod::kDualSimplex;
    repeated_settings.presolve=LpToggle::kOff; repeated_settings.threads=LpThreads::kSerial;
    repeated_settings.primal_feasibility_tolerance=1e-7;
    repeated_settings.dual_feasibility_tolerance=1e-7;
    kernel.configure(repeated_settings);
    compare(kernel,reference,"identical settings retain engine state");
    check((kernel.nodeStats().native_starts+kernel.nodeStats().slack_starts)==starts_before_reconfigure,"repeated configure avoids tableau rebuild");
    int unchanged_col=0; double unchanged_lo=0, unchanged_up=9;
    kernel.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    reference.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    compare(kernel,reference,"satisfied bound reuses matrix certificate");
    const double canonical_x=kernel.colValues()[0];
    kernel.mutableColValues()[0]=1234;
    kernel.mutableColDuals()[0]=-1234;
    compare(kernel,reference,"mutable overlays reset from canonical certificate");
    check(std::abs(kernel.colValues()[0]-canonical_x)<1e-8,"reused certificate republishes primal point");
    LpBasis cached_parent; kernel.getBasis(cached_parent);
    const auto hits_before=kernel.nodeStats().cache_hits;
    unchanged_up=0;
    kernel.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    reference.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    compare(kernel,reference,"cached parent child pivot");
    unchanged_up=10;
    kernel.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    reference.changeColBounds(1,&unchanged_col,&unchanged_lo,&unchanged_up);
    kernel.setBasis(cached_parent);
    compare(kernel,reference,"cached numerical parent restoration");
    check(kernel.nodeStats().cache_hits>hits_before,"basis checkpoint hit counter fired");
    for (int round=0;round<8;++round) {
      const int col=round%2; double lo=0, up=round%3==0 ? 0 : 10;
      kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
      check(!kernel.primalValuesValid(),"edit invalidates result");
      compare(kernel,reference,"column pin or restoration");
      up=10; kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
      compare(kernel,reference,"restore column bound");
      int row=0; lo=3+0.1*round; up=lo;
      kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
      compare(kernel,reference,"row pin with nonzero rhs");
      up=kLpInf; lo=3;
      kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
      compare(kernel,reference,"restore row bound");
    }
    check(kernel.nodeStats().iterations+kernel.nodeStats().declined_iterations>0,"independent pivots actually ran");
    // Snapshot restoration keeps the numerical state, not just a basis.
    LpBasis parent; kernel.getBasis(parent);
    check(kernel.saveIterate()==LpReturn::kOk,"save numerical state");
    int row=0; double lo=4, up=kLpInf;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compare(kernel,reference,"snapshot child");
    lo=3; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    check(kernel.restoreIterate()==LpReturn::kOk,"restore numerical state");
    compare(kernel,reference,"snapshot restored");
    const double optimum=kernel.objectiveValue();
    check(std::abs(kernel.highs().getInfo().objective_function_value-optimum)<1e-7,"raw access synchronizes");
    compare(kernel,reference,"after raw access");
    // Crossed bounds and infeasibility are native fallbacks, never claims
    // made from an almost-zero pivot.
    int col=0; lo=2; up=1;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    compare(kernel,reference,"crossed bounds refusal");
    lo=0; up=10;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    compare(kernel,reference,"recover after infeasibility");
    kernel.changeCoefficient(0,0,1.1); reference.changeCoefficient(0,0,1.1);
    compare(kernel,reference,"structural edit invalidates tableau");
    compare(kernel,reference,"reseed after structural edit");
    LpSolveRequest limited; limited.hints=kLpHintBilevelPairTree;
    limited.method=LpMethod::kDualSimplex; limited.work_limit=0;
    LpSolveResult limited_result;
    auto accepted=kernel.nodeStats().accepted;
    kernel.solve(limited,limited_result);
    // (no pivot is due at this optimum, so the spent limit ends nothing)
    check(kernel.nodeStats().accepted==accepted+1 && limited_result.status==LpStatus::kOptimal &&
          limited_result.simplex_iterations==0,"a work-limited request is the kernel's");
    accepted=kernel.nodeStats().accepted;
    limited.work_limit=kLpInf; limited.iteration_limit=0;
    kernel.solve(limited,limited_result);
    check(kernel.nodeStats().accepted==accepted,"finite iteration bypasses kernel");
    // Invalid bootstrap factors must be refused rather than published.
    kernel.setHighsOptionValue("time_limit",0.0);
    LpSolveRequest sticky; sticky.hints=kLpHintBilevelPairTree;
    kernel.solve(sticky,limited_result);
    check(kernel.nodeStats().accepted==accepted,"sticky time limit bypasses kernel");
    kernel.setHighsOptionValue("time_limit",kHighsInf);
    compare(kernel,reference,"recover from sticky time limit");
  }
}
// ---- engine `sparse` (Beers LP, M3) --------------------------------------
// Outcomes that prune the same node: Cutoff, Infeasible, Optimal above cutoff.
bool pruned(const LpSolveResult& r,double cutoff) {
  return r.status==LpStatus::kObjectiveCutoff || r.status==LpStatus::kInfeasible ||
      (r.status==LpStatus::kOptimal && r.objective>cutoff);
}
LpSolveResult solveWith(BeersLpKernel& b,double cutoff,LpCount iterations=kLpCountInf,
                        uint32_t hints=kLpHintBilevelPairTree) {
  LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
  r.hints=hints;
  r.objective_cutoff=cutoff; r.iteration_limit=iterations;
  LpSolveResult result;
  // A declined request comes back unanswered with call status kError.
  check(b.solve(r,result)!=LpReturn::kError || result.route==LpSolveRoute::kUnanswered,"solve call");
  return result;
}
// The tree's Farkas consumer (HighsLpRelaxation::storeDualInfProof): w > 0
// pairs with row upper, w < 0 with row lower; the proof w^T A x <= rhs must
// be violated by every x in the column box.
void checkFarkas(BeersLpKernel& b,const char* label,bool strict=true) {
  bool has_ray=false; LpSparseVector w;
  check(b.getFarkasRay(has_ray,w)==LpReturn::kOk && has_ray,std::string(label)+": ray exported");
  check(b.lastResult().basis_valid,std::string(label)+": basis valid with ray");
  LpModel model; BeersObjectLp::fromHighsLp(b.highs().getLp(), model);
  double rhs=0; std::vector<double> ap(model.num_col,0.0);
  for (int k=0;k<w.count;++k) {
    const int i=w.index[k]; const double wi=w.array[i];
    if (!strict && (std::abs(wi)<=1e-9 || (wi>0 ? model.row_upper[i]>=kLpInf : model.row_lower[i]<=-kLpInf))) {
      w.array[i]=0; continue;  // what the tree's consumer skips
    }
    if (wi>0) { check(model.row_upper[i]<kLpInf,std::string(label)+": finite upper"); rhs+=wi*model.row_upper[i]; }
    else if (wi<0) { check(model.row_lower[i]>-kLpInf,std::string(label)+": finite lower"); rhs+=wi*model.row_lower[i]; }
  }
  std::vector<double> mag(model.num_col,0.0);
  for (int j=0;j<model.num_col;++j)
    for (int e=model.a_start[j];e<model.a_start[j+1];++e) {
      ap[j]+=w.array[model.a_index[e]]*model.a_value[e];
      mag[j]+=std::abs(w.array[model.a_index[e]]*model.a_value[e]);
    }
  double minimum=0;
  for (int j=0;j<model.num_col;++j) {
    // An entry on an infinite side within the rounding of its sum,
    // 2 (nnz_j + 1) 2^-53 sum_i |w_i a_ij|, is zero (the engine's Farkas
    // rule; free columns meet it); native's rays within 1e-9 of it, as the
    // tree's consumer skips their small multipliers.
    double round=2.0*(model.a_start[j+1]-model.a_start[j]+1)*1.1102230246251565e-16*mag[j];
    if (!strict) round=std::max(round,1e-9*mag[j]);
    if ((ap[j]>0 ? model.col_lower[j]<=-kLpInf : model.col_upper[j]>=kLpInf) && std::abs(ap[j])<=round) continue;
    if (ap[j]>0) { check(model.col_lower[j]>-kLpInf,std::string(label)+": bounded proof"); minimum+=ap[j]*model.col_lower[j]; }
    else if (ap[j]<0) { check(model.col_upper[j]<kLpInf,std::string(label)+": bounded proof"); minimum+=ap[j]*model.col_upper[j]; }
  }
  check(minimum>rhs+1e-9,std::string(label)+": proof min_x w^T A x > rhs");
}
void compareSparse(BeersLpKernel& kernel,BeersLpKernel& reference,const char* label,
                   double cutoff=kLpInf,uint32_t hints=kLpHintBilevelPairTree) {
  auto a=solveWith(kernel,cutoff,kLpCountInf,hints), b=solveWith(reference,cutoff,kLpCountInf,hints);
  const std::string l(label);
  if (pruned(a,cutoff) || pruned(b,cutoff)) {
    check(pruned(a,cutoff) && pruned(b,cutoff),l+": prune-equivalent status");
    if (a.status==LpStatus::kInfeasible && kernel.nodeStats().status[3]>0) checkFarkas(kernel,(l+" [kernel]").c_str());
    if (b.status==LpStatus::kInfeasible) checkFarkas(reference,(l+" [native]").c_str(),false);
    if (a.status==LpStatus::kObjectiveCutoff) {
      check(kernel.dualValuesValid() && kernel.rowDuals().size()==size_t(kernel.numRows()),l+": cutoff duals");
      if (kernel.nodeStats().status[2]>0)
        check(a.objective>cutoff,l+": cutoff objective is the verified bound above the cutoff");
    }
    return;
  }
  if (a.route==LpSolveRoute::kUnanswered) {
    // No other simplex stands behind the engine: a decline is returned
    // unanswered, with no solution.  The node route declines an unbounded
    // LP (it does not answer unboundedness); any other decline fails.
    check(a.status==LpStatus::kUnknown && a.call_status==LpReturn::kError &&
              !kernel.primalValuesValid() && !kernel.dualValuesValid(),
          l+": a decline is returned unanswered");
    check(b.status==LpStatus::kUnbounded,l+": only an unbounded LP is declined");
    return;
  }
  check(a.status==b.status,l+": status");
  if (a.status!=LpStatus::kOptimal) return;
  check(std::abs(a.objective-b.objective)<1e-7*(1+std::abs(b.objective)),l+": objective");
  check(std::abs(kernel.objectiveValue()-a.objective)<1e-9*(1+std::abs(a.objective)),l+": objectiveValue");
  check(a.max_primal_infeasibility<=1e-7 && a.max_dual_infeasibility<=1e-7,l+": residuals");
  check(kernel.primalValuesValid() && kernel.dualValuesValid(),l+": valid solution");
  // Independent KKT check of the exported point in original units.
  LpModel m; BeersObjectLp::fromHighsLp(kernel.highs().getLp(), m);
  const auto& x=kernel.colValues(); const auto& rv=kernel.rowValues();
  const auto& y=kernel.rowDuals(); const auto& d=kernel.colDuals();
  double obj=m.offset;
  for (int j=0;j<m.num_col;++j) {
    obj+=m.col_cost[j]*x[j];
    check(x[j]>=m.col_lower[j]-1e-7 && x[j]<=m.col_upper[j]+1e-7,l+": column bound");
    double dj=m.col_cost[j], act=0;
    for (int e=m.a_start[j];e<m.a_start[j+1];++e) dj-=y[m.a_index[e]]*m.a_value[e];
    (void)act;
    check(std::abs(dj-d[j])<1e-7*(1+std::abs(dj)),l+": reduced cost = c - A^T y");
  }
  std::vector<double> activity(m.num_row,0.0);
  for (int j=0;j<m.num_col;++j)
    for (int e=m.a_start[j];e<m.a_start[j+1];++e) activity[m.a_index[e]]+=m.a_value[e]*x[j];
  for (int i=0;i<m.num_row;++i) {
    check(std::abs(activity[i]-rv[i])<1e-7*(1+std::abs(rv[i])),l+": row value = activity");
    check(rv[i]>=m.row_lower[i]-1e-7 && rv[i]<=m.row_upper[i]+1e-7,l+": row bound");
  }
  check(std::abs(obj-a.objective)<1e-7*(1+std::abs(obj)),l+": objective of exported point");
  LpBasis basis; kernel.getBasis(basis); check(basis.valid && basis.exact,l+": valid basis");
}
// Basis-matrix exports of the sparse engine equal native's on the same basis.
void compareExports(BeersLpKernel& kernel,BeersLpKernel& reference,const char* label) {
  LpBasis basis; kernel.getBasis(basis);
  LpBasis plain=basis; plain.payload_source=BeersLpSource::kNone;
  plain.payload_tags[0]=plain.payload_tags[1]=-1;
  check(reference.setBasis(plain)==LpReturn::kOk,"reference basis");
  LpSolveRequest r; r.method=LpMethod::kDualSimplex; LpSolveResult result;
  reference.solve(r,result);
  check(result.status==LpStatus::kOptimal,"reference re-solve");
  const int m=kernel.numRows(), n=kernel.numCols();
  const int* hk=kernel.basicHeader(); const int* hr=reference.basicHeader();
  check(hk && hr,std::string(label)+": headers");
  std::vector<int> header_k(hk,hk+m), header_r(hr,hr+m);
  std::vector<double> a(m),b(m),ta(n),tb(n);
  for (int p=0;p<m;++p) {
    int q=-1; for (int k=0;k<m;++k) if (header_r[k]==header_k[p]) q=k;
    check(q>=0,std::string(label)+": same basic set");
    check(kernel.basisInverseRowDense(p,a.data())==LpReturn::kOk &&
          reference.basisInverseRowDense(q,b.data())==LpReturn::kOk,"inverse rows");
    for (int i=0;i<m;++i) check(std::abs(a[i]-b[i])<1e-9*(1+std::abs(b[i])),std::string(label)+": inverse row");
    check(kernel.tableauRowDense(p,ta.data())==LpReturn::kOk &&
          reference.tableauRowDense(q,tb.data())==LpReturn::kOk,"tableau rows");
    for (int j=0;j<n;++j) check(std::abs(ta[j]-tb[j])<1e-9*(1+std::abs(tb[j])),std::string(label)+": tableau row");
  }
  LpSparseVector ca,cb;
  for (int j=0;j<n;++j) {
    check(kernel.tableauColumn(j,ca)==LpReturn::kOk && reference.tableauColumn(j,cb)==LpReturn::kOk,"columns");
    for (int p=0;p<m;++p) {
      int q=-1; for (int k=0;k<m;++k) if (header_r[k]==header_k[p]) q=k;
      check(std::abs(ca.array[p]-cb.array[q])<1e-9*(1+std::abs(cb.array[q])),std::string(label)+": tableau column");
    }
  }
}
void sparseScenarios() {
  auto model=smallModel();
  BeersLpKernel kernel,reference;
  setup(kernel,model,true); setup(reference,model,false);
  compareSparse(kernel,reference,"sparse bootstrap");
  check(kernel.nodeStats().slack_starts==1 && kernel.nodeStats().accepted==1,
        "the first solve starts the engine from the slack basis");
  compareSparse(kernel,reference,"sparse zero pivot");
  check(kernel.nodeStats().accepted>0 && kernel.nodeStats().zero_pivot>0,"sparse accepted zero pivot");
  compareExports(kernel,reference,"exports after the first solve");
  // Pins, releases and row pins with a nonzero rhs.
  for (int round=0;round<8;++round) {
    const int col=round%2; double lo=0, up=round%3==0 ? 0 : 10;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    check(!kernel.primalValuesValid(),"edit invalidates result");
    compareSparse(kernel,reference,"sparse column pin");
    up=10; kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    compareSparse(kernel,reference,"sparse column release");
    int row=0; lo=3+0.1*round; up=lo;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse row pin");
    up=kLpInf; lo=3;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse row release");
  }
  check(kernel.nodeStats().iterations>0,"sparse pivots ran");
  check(kernel.nodeStats().full_diffs==0,"warm path used the edit log only");
  compareExports(kernel,reference,"exports after pivots");
  // Infeasible node (x, y <= 1 against x + y >= 3): returned, not declined,
  // with a ray the tree's proof builder accepts.
  {
    const int cols[2]={0,1}; const double lo[2]={0,0}, up[2]={1,1};
    const auto declined=kernel.nodeStats().declined;
    kernel.changeColBounds(2,cols,lo,up); reference.changeColBounds(2,cols,lo,up);
    compareSparse(kernel,reference,"sparse infeasible node");
    check(kernel.lastResult().status==LpStatus::kInfeasible,"sparse infeasible status");
    check(kernel.nodeStats().declined==declined && kernel.nodeStats().status[3]>0,
          "infeasible node answered by the engine");
    const double up2[2]={10,10};
    kernel.changeColBounds(2,cols,lo,up2); reference.changeColBounds(2,cols,lo,up2);
    compareSparse(kernel,reference,"sparse recover after infeasible");
  }
  // Cutoff: a child whose bound passes the cutoff.
  {
    compareSparse(kernel,reference,"sparse parent");
    const double parent=kernel.objectiveValue();
    LpBasis parent_basis; kernel.getBasis(parent_basis);
    int row=0; double lo=6, up=kLpInf;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse cutoff child",parent+0.5);
    lo=3; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    const auto tags=kernel.nodeStats().hit_tag;
    kernel.setBasis(parent_basis);
    check(kernel.nodeStats().hit_tag==tags+1,"tagged checkpoint hit");
    compareSparse(kernel,reference,"sparse restored parent");
    check(std::abs(kernel.objectiveValue()-parent)<1e-9*(1+std::abs(parent)),"restored parent objective");
    // M4e: the restore replays the edits since the parent's epoch from the
    // edit history instead of a full diff.
    // (a parent whose state is a shared base after zero-pivot solves has no
    // epoch: full diff).
    check(kernel.nodeStats().full_diffs+kernel.nodeStats().log_replays>0,
          "restore path diffs the bounds (full or edit history)");
    // The same statuses without the tag: hash path.
    LpBasis untagged=parent_basis; untagged.payload_source=BeersLpSource::kNone;
    untagged.payload_tags[0]=untagged.payload_tags[1]=-1;
    lo=4; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse child before hash restore");
    lo=3; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    const auto hashes=kernel.nodeStats().hit_hash+kernel.nodeStats().hit_same;
    kernel.setBasis(untagged);
    check(kernel.nodeStats().hit_hash+kernel.nodeStats().hit_same>hashes,"status hash hit");
    compareSparse(kernel,reference,"sparse hash restored parent");
  }
  // Foreign basis: the slack basis -> cold start in the engine.
  {
    LpBasis slack; slack.valid=true; slack.exact=false;
    slack.col_status.assign(model.num_col,LpBasisStatus::kLower);
    slack.row_status.assign(model.num_row,LpBasisStatus::kBasic);
    slack.col_status[2]=LpBasisStatus::kZero;
    const auto cold=kernel.nodeStats().cold;
    kernel.setBasis(slack);
    compareSparse(kernel,reference,"sparse cold restore");
    check(kernel.nodeStats().cold==cold+1 && kernel.nodeStats().cold_restores>0,"cold restore in engine");
  }
  // Iterate snapshot.
  {
    check(kernel.saveIterate()==LpReturn::kOk,"save");
    const double before=kernel.objectiveValue();
    int row=0; double lo=4, up=kLpInf;
    kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    compareSparse(kernel,reference,"sparse snapshot child");
    lo=3; kernel.changeRowBounds(1,&row,&lo,&up); reference.changeRowBounds(1,&row,&lo,&up);
    check(kernel.restoreIterate()==LpReturn::kOk,"restore");
    compareSparse(kernel,reference,"sparse snapshot restored");
    check(std::abs(kernel.objectiveValue()-before)<1e-9*(1+std::abs(before)),"snapshot objective");
  }
  // Mutable exports detach (C8): the next solve republishes the engine point.
  {
    const double x0=kernel.colValues()[0];
    kernel.mutableColValues()[0]=1234; kernel.mutableColDuals()[0]=-1234;
    check(kernel.colValues()[0]==1234,"overlay visible until the next solve");
    compareSparse(kernel,reference,"sparse after overlay");
    check(std::abs(kernel.colValues()[0]-x0)<1e-8,"engine point republished");
  }
  // Iteration limit is returned (with a valid basis), not declined.
  {
    const int cols[2]={0,1}; const double lo[2]={0,0}, up[2]={0,0};
    kernel.changeColBounds(2,cols,lo,up); reference.changeColBounds(2,cols,lo,up);
    const auto declined=kernel.nodeStats().declined;
    auto a=solveWith(kernel,kLpInf,1);
    check(a.status==LpStatus::kIterationLimit || a.status==LpStatus::kOptimal ||
          a.status==LpStatus::kInfeasible,"iteration-limited outcome");
    check(a.simplex_iterations<=1 && kernel.nodeStats().declined==declined,"iteration limit not declined");
    const double up2[2]={10,10};
    kernel.changeColBounds(2,cols,lo,up2); reference.changeColBounds(2,cols,lo,up2);
    compareSparse(kernel,reference,"sparse after iteration limit");
  }
  // Raw access synchronizes; structural edits reload the workspace.
  {
    const BeersLpKernel& readonly=kernel;
    check(std::abs(readonly.highs().getInfo().objective_function_value-kernel.objectiveValue())<1e-7,
          "raw access synchronizes");
    compareSparse(kernel,reference,"sparse after raw access");
    const auto loads=kernel.nodeStats().loads;
    kernel.changeCoefficient(0,0,1.1); reference.changeCoefficient(0,0,1.1);
    compareSparse(kernel,reference,"sparse structural edit");
    compareSparse(kernel,reference,"sparse after structural edit");
    check(kernel.nodeStats().loads==loads+1,"workspace reloaded after structural edit");
  }
  // Maximize: answered by the engine in the model's sense (objective,
  // duals and reduced costs as native's), and an infeasible node with its
  // ray.
  {
    BeersLpKernel kmax,rmax;
    setup(kmax,smallModel(LpSense::kMaximize),true); setup(rmax,smallModel(LpSense::kMaximize),false);
    compareSparse(kmax,rmax,"maximize bootstrap"); compareSparse(kmax,rmax,"maximize second");
    const int col=0; const double lo=0, up=9;
    kmax.changeColBounds(1,&col,&lo,&up); rmax.changeColBounds(1,&col,&lo,&up);
    compareSparse(kmax,rmax,"maximize engine solve");
    check(kmax.nodeStats().accepted>0 && kmax.nodeStats().seed_size_refusals==0,"maximize answered");
    check(std::abs(kmax.objectiveValue()-rmax.objectiveValue())<1e-9,"maximize objective");
    for (int j=0;j<kmax.numCols();++j)
      check(std::abs(kmax.colDuals()[j]-rmax.colDuals()[j])<1e-9,"maximize reduced costs as native");
    for (int i=0;i<kmax.numRows();++i)
      check(std::abs(kmax.rowDuals()[i]-rmax.rowDuals()[i])<1e-9,"maximize row duals as native");
    const int cols[2]={0,1}; const double lo2[2]={0,0}, up2[2]={1,1};
    kmax.changeColBounds(2,cols,lo2,up2); rmax.changeColBounds(2,cols,lo2,up2);
    const auto infeasible_before=kmax.nodeStats().status[int(beers::lp::Status::kInfeasible)];
    compareSparse(kmax,rmax,"maximize infeasible");
    check(kmax.nodeStats().status[int(beers::lp::Status::kInfeasible)]>infeasible_before,
          "maximize infeasible answered by the engine");
  }
}

// Random bounded LPs with many pin/release/restore steps: every engine
// answer (Optimal, Cutoff, Infeasible) is checked against native.
// The absolute infeasibility rule at the adapter: a node LP infeasible by
// more than tolP on one row but feasible once every bound is loosened by
// tolP (enigma's shape: the ray (1, -1e6) charges 1e6 tolP = 0.1 against a
// violation of 1e-2) is answered Infeasible by the engine, not declined,
// with a ray the tree's proof builder accepts and the native solver's
// agreement; a node violated by less than tolP is not claimed.
void sparseScaledInfeasible() {
  // min -y, y - 1e6 x = 0, y + z <= 3, y in [1, 2], x in [0, 1e-5], z in [0, 1].
  LpModel m;
  m.num_col=3; m.num_row=2; m.sense=LpSense::kMinimize; m.offset=0;
  m.col_cost={-1,0,0};
  m.col_lower={1,0,0}; m.col_upper={2,1e-5,1};
  m.row_lower={0,-kLpInf}; m.row_upper={0,3};
  m.a_start={0,2,3,4}; m.a_index={0,1,0,1}; m.a_value={1,1,-1e6,1};
  BeersLpKernel kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  compareSparse(kernel,reference,"scaled bootstrap");
  compareSparse(kernel,reference,"scaled warm");
  const int col=1; const double lo=0;
  {
    const double up=1e-6-1e-8;  // y <= 1 - 1e-2
    const auto declined=kernel.nodeStats().declined;
    const auto infeasible=kernel.nodeStats().status[3];
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    compareSparse(kernel,reference,"scaled infeasible node");
    check(kernel.lastResult().status==LpStatus::kInfeasible,"scaled infeasible status");
    check(kernel.nodeStats().declined==declined && kernel.nodeStats().status[3]==infeasible+1,
          "scaled infeasible node answered by the engine");
    checkFarkas(kernel,"scaled infeasible node [kernel, exact]");
  }
  {
    const double up=1e-6-1e-14;  // y <= 1 - 1e-8: within tolP
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    const auto a=solveWith(kernel,kLpInf);
    check(a.status!=LpStatus::kInfeasible,"scaled within-tolerance node claimed Infeasible");
  }
  const double up=1e-5;
  kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
  compareSparse(kernel,reference,"scaled recover after infeasible");
}
void sparseRandomSequences() {
  std::mt19937 rng(20261019);
  for (int instance=0;instance<12;++instance) {
    const int rows=4+instance%7, cols=2*rows+instance%5;
    std::uniform_real_distribution<double> coef(-1,1), cost(0.1,2);
    LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
    m.col_lower.assign(cols,0); m.col_upper.assign(cols,5);
    m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
    m.col_cost.resize(cols); m.a_start.push_back(0);
    for (int j=0;j<cols;++j) {
      m.col_cost[j]=cost(rng);
      for (int i=0;i<rows;++i) if ((rng()%3)!=0 || i==j%rows) {
        double v=coef(rng); if (std::abs(v)<0.1) v=0.5;
        m.a_index.push_back(i); m.a_value.push_back(i==j%rows ? std::abs(v)+0.5 : v);
      }
      m.a_start.push_back(m.a_index.size());
    }
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,"random bootstrap");
    std::vector<LpBasis> stack;
    for (int step=0;step<60;++step) {
      const int what=rng()%5;
      if (what<=1) {
        const int j=rng()%cols; const double lo=0, up=(rng()%2) ? 0 : 5;
        kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      } else if (what==2) {
        const int i=rng()%rows; const double lo=1+(rng()%3), up=(rng()%2) ? lo : kLpInf;
        kernel.changeRowBounds(1,&i,&lo,&up); reference.changeRowBounds(1,&i,&lo,&up);
      } else if (what==3 && !stack.empty()) {
        kernel.setBasis(stack[rng()%stack.size()]);
      } else {
        LpBasis b; kernel.getBasis(b); stack.push_back(b);
      }
      const double cutoff=(rng()%4==0) ? 3.0+(rng()%5) : kLpInf;
      compareSparse(kernel,reference,"random step",cutoff);
    }
    check(kernel.nodeStats().accepted>0,"random sequence accepted solves");
  }
}

// Shared checkpoints (M4): states reached by zero-pivot solves share their
// base checkpoint instead of copying it; restoring such a state (its tag)
// diffs the requested bounds against the base.  Chains of small bound
// edits with a getBasis after every solve and restores of random earlier
// tags, every answer checked against native.  (A restored tag is a warm
// start, so a wrong share costs pivots, not answers: this guards the
// bound handling of shared restores.)
void sparseSharedSnapshots() {
  std::mt19937 rng(20261020);
  int64_t shared=0;
  for (int instance=0;instance<10;++instance) {
    const int rows=5+instance%6, cols=3*rows;
    std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
    LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
    m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
    m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
    m.col_cost.resize(cols); m.a_start.push_back(0);
    for (int j=0;j<cols;++j) {
      m.col_cost[j]=cost(rng);
      for (int i=0;i<rows;++i) if ((rng()%2)!=0 || i==j%rows) {
        m.a_index.push_back(i); m.a_value.push_back(coef(rng));
      }
      m.a_start.push_back(m.a_index.size());
    }
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,"shared bootstrap");
    std::vector<LpBasis> stack;
    for (int step=0;step<80;++step) {
      LpBasis b; kernel.getBasis(b); stack.push_back(b);
      const int what=rng()%6;
      // Upper bounds of nonbasic-at-lower columns: mostly zero-pivot edits.
      const int j=rng()%cols; const double lo=0, up=1+(rng()%4);
      kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      if (what==0) {
        const int k=rng()%cols; const double z=0;
        kernel.changeColBounds(1,&k,&z,&z); reference.changeColBounds(1,&k,&z,&z);
      } else if (what==1) {
        kernel.setBasis(stack[rng()%stack.size()]);
      }
      compareSparse(kernel,reference,"shared step",(rng()%5==0) ? 2.0+(rng()%4) : kLpInf);
    }
    shared+=kernel.sharedSnapshots();
  }
  check(shared>0,"zero-pivot states shared their base checkpoint");
}

// Deterministic work clock (M4f): engine solves charge the engine's own
// iteration solve work (BasisFactor::iterationWork, in native tick units),
// so effort() grows with every pivoting engine solve and stays comparable
// to native's ticks on the same sequence (the M4 per-iteration native rate
// charged neos-1337307 ~35x less).  The band is loose on purpose: a small
// LP does not calibrate anything, it only catches a clock that stands still
// or is off by orders of magnitude.  Also checks the M4 rate mode knob.
void sparseWorkCharge() {
  std::mt19937 rng(20261019);
  const int rows=40, cols=120;
  std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
  LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
  m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
  m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(cols); m.a_start.push_back(0);
  for (int j=0;j<cols;++j) {
    m.col_cost[j]=cost(rng);
    for (int i=0;i<rows;++i) if ((rng()%4)==0 || i==j%rows) {
      m.a_index.push_back(i); m.a_value.push_back(coef(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  BeersLpKernel kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  compareSparse(kernel,reference,"work bootstrap");
  const double kernel0=kernel.effort(), reference0=reference.effort();
  int64_t pivoting=0, grew=0;
  for (int step=0;step<120;++step) {
    const int j=rng()%cols; const double lo=0, up=(rng()%3)==0 ? 0.0 : 1.0+(rng()%3);
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    const int64_t pivots0=kernel.nodeStats().iterations;
    const double before=kernel.effort();
    compareSparse(kernel,reference,"work step");
    check(kernel.effort()>=before,"engine work clock is monotone");
    if (kernel.nodeStats().iterations>pivots0) {
      ++pivoting;
      grew+=kernel.effort()>before;
    }
  }
  check(pivoting>10,"work sequence pivots in the engine");
  check(grew==pivoting,"every pivoting engine solve charges work");
  const double charged=kernel.effort()-kernel0, native=reference.effort()-reference0;
  check(native>0 && charged>0.05*native && charged<20*native,
        "engine work charge within 20x of native ticks on the same sequence");
  // The engine books its charge on the solver object's tick clock, which
  // is the LP's clock: the routes' charge is part of it.
  const double objectTicks=kernel.highs().cumulativeSyntheticTick();
  check(std::fabs(kernel.effort()-objectTicks)<=1e-9*std::max(1.0,objectTicks),
        "the LP's clock is the solver object's tick clock");
  check(kernel.nodeStats().ticks>0 &&
            kernel.nodeStats().ticks<=kernel.effort()*(1+1e-9),
        "sparse_ticks reports the charged engine work, part of the clock");
}

// Checkpoint cache policy (M4d): the root checkpoint (first of its
// generation) and a checkpoint requested twice survive hundreds of younger
// records nobody requests (the lambda-probe pattern that evicted the root
// on OR5x500).  Every answer is checked against native.
void sparseCacheTiers() {
  std::mt19937 rng(20261021);
  const int rows=6, cols=18;
  std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
  LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
  m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
  m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(cols); m.a_start.push_back(0);
  for (int j=0;j<cols;++j) {
    m.col_cost[j]=cost(rng);
    for (int i=0;i<rows;++i) if ((rng()%2)!=0 || i==j%rows) {
      m.a_index.push_back(i); m.a_value.push_back(coef(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  BeersLpKernel kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  compareSparse(kernel,reference,"tiers bootstrap");
  LpBasis root, hot; kernel.getBasis(root);
  for (int step=0;step<300;++step) {
    const int j=rng()%cols; const double lo=0, up=1+(rng()%4);
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    if (step==5) kernel.getBasis(hot);
    if (step==20 || step==40) kernel.setBasis(hot);
    compareSparse(kernel,reference,"tiers step");
    LpBasis b; kernel.getBasis(b);  // a record nobody requests
  }
  const auto& s=kernel.nodeStats();
  const auto tag=s.hit_tag, cold=s.cold_restores;
  check(tag>=2,"hot checkpoint hit while recent");
  kernel.setBasis(hot);
  compareSparse(kernel,reference,"tiers hot restore");
  kernel.setBasis(root);
  compareSparse(kernel,reference,"tiers root restore");
  check(s.hit_tag==tag+2 && s.cold_restores==cold,"root and hot checkpoints protected");
}

// Plunge tier (M4d): the first record after a far restore (a checkpoint
// more than 64 records old, or a cold start) is the plunge start the tree
// reinstalls when the plunge ends; it survives a 200-record dive.
// Answers checked against native.
void sparseCachePlunge() {
  std::mt19937 rng(20261023);
  const int rows=6, cols=18;
  std::uniform_real_distribution<double> coef(0.1,1), cost(0.1,2);
  LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
  m.col_lower.assign(cols,0); m.col_upper.assign(cols,4);
  m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(cols); m.a_start.push_back(0);
  for (int j=0;j<cols;++j) {
    m.col_cost[j]=cost(rng);
    for (int i=0;i<rows;++i) if ((rng()%2)!=0 || i==j%rows) {
      m.a_index.push_back(i); m.a_value.push_back(coef(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  BeersLpKernel kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  compareSparse(kernel,reference,"plunge bootstrap");
  auto step=[&](const char* label) {
    const int j=rng()%cols; const double lo=0, up=1+(rng()%4);
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    compareSparse(kernel,reference,label);
  };
  LpBasis b, old, R;
  step("plunge first"); kernel.getBasis(b);
  step("plunge old"); kernel.getBasis(old);
  for (int k=0;k<100;++k) { step("plunge filler"); kernel.getBasis(b); }
  kernel.setBasis(old);  // 100 records back: a far restore
  step("plunge start"); kernel.getBasis(R);
  for (int k=0;k<200;++k) { step("plunge dive"); kernel.getBasis(b); }
  const auto& s=kernel.nodeStats();
  const auto tag=s.hit_tag;
  kernel.setBasis(R);
  compareSparse(kernel,reference,"plunge restore");
  check(s.hit_tag==tag+1,"plunge start protected");
}

// Parent start (BeersLpRoutes::BeersLpRoute::parentStart), forced: the node is
// solved from a restored checkpoint (child A, x0 fixed at 0 with reduced
// cost -1) at bounds where x0 is free above 0, so A's start leaves a
// wrong-signed unfix of 1e7 tolD; the search named the root state
// (keepStart / preferStart), which must become the start.  min -x0 - 2 x1,
// x0 + x1 <= 10, x0 >= 0, x1 in [0, 4]; node B: x1 <= 3 (optimum -13).
// The control run, without preferStart, sees the same trigger, keeps A's
// start and must reach the same status and objective, as must native.
void parentStartWrongSign() {
  LpModel m; m.num_col=2; m.num_row=1; m.sense=LpSense::kMinimize;
  m.col_cost={-1,-2}; m.col_lower={0,0}; m.col_upper={kLpInf,4};
  m.row_lower={-kLpInf}; m.row_upper={10};
  m.a_start={0,1,2}; m.a_index={0,0}; m.a_value={1,1};
  LpSolveResult results[2];
  for (int prefer=1;prefer>=0;--prefer) {
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    const std::string arm=prefer ? "parent start" : "parent start control";
    compareSparse(kernel,reference,(arm+": root").c_str());
    LpBasis root; kernel.getBasis(root);
    LpStartTag rootTag(root);
    check(rootTag.source!=BeersLpSource::kNone,arm+": root state is tagged");
    kernel.keepStart(rootTag);
    int col=0; double lo=0, up=0;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    compareSparse(kernel,reference,(arm+": child A (x0 fixed)").c_str());
    LpBasis childA; kernel.getBasis(childA);
    up=kLpInf;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    col=1; up=3;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    kernel.setBasis(childA);  // the tree reinstalls the latest start
    const auto& s=kernel.nodeStats();
    const int64_t triggers=s.parent_triggers, starts=s.parent_starts;
    if (prefer) kernel.preferStart(rootTag);
    const LpSolveResult a=solveWith(kernel,kLpInf), b=solveWith(reference,kLpInf);
    check(s.parent_triggers==triggers+1,arm+": wrong-signed unfix trigger fired");
    check(s.parent_starts==starts+(prefer ? 1 : 0),
          arm+(prefer ? ": the kept root state is the start" : ": no parent start without preferStart"));
    check(a.status==LpStatus::kOptimal && b.status==LpStatus::kOptimal,arm+": node B optimal");
    check(std::abs(a.objective-b.objective)<1e-9 && std::abs(a.objective+13)<1e-9,arm+": node B objective");
    results[prefer]=a;
  }
  check(results[0].status==results[1].status &&
        std::abs(results[0].objective-results[1].objective)<1e-9,
        "parent start: same status and objective as the no-parent-start run");
}

// Kept budget (BeersLpStartStore::keptBudget): 32 MiB before the first parent
// trigger, doubled each time the trigger count doubles, capped at 512 MiB
// until a live kept state has been evicted and at 1024 MiB after it, from
// the sixteenth trigger on.
void keptBudgetGrowth() {
  const size_t mib=size_t(1)<<20;
  const int64_t triggers[]={0,1,2,3,4,7,8,15,16,31,1000000};
  const size_t closed[]={32,64,128,128,256,256,512,512,512,512,512};
  const size_t open[]={32,64,128,128,256,256,512,512,1024,1024,1024};
  for (size_t k=0;k<sizeof(triggers)/sizeof(triggers[0]);++k) {
    check(BeersLpStartStore::keptBudget(triggers[k],false)==closed[k]*mib,
          "kept budget after "+std::to_string(triggers[k])+
          " triggers, no live eviction");
    check(BeersLpStartStore::keptBudget(triggers[k],true)==open[k]*mib,
          "kept budget after "+std::to_string(triggers[k])+
          " triggers and a live eviction");
  }
}

// Incremental kept-state tally (BeersLpStartStore, Seal): a random tree
// search on one workspace keeps, names, takes up and drops states while
// the store recounts on its own schedule; every few steps checkTally()
// recounts and compares the incremental figures with a full walk of the
// cache, kept states, live states and pool.  The tree is large enough for
// the 32 MiB kept floor to bind, so heavy states are released (unsealing
// their groups) besides being handed out, named, dropped and swept;
// zero-pivot children share their parent's checkpoint (shared groups).
void keptTallyIncremental() {
  using beers::lp::Engine;
  const int n=300, m=200;
  std::mt19937 rng(135);
  LpModel md; md.num_col=n; md.num_row=m; md.sense=LpSense::kMinimize;
  md.col_lower.assign(n,0); md.col_upper.assign(n,10);
  for (int j=0;j<n;++j) md.col_cost.push_back(-double(1+rng()%9));
  std::vector<std::vector<std::pair<int,double>>> cols(n);
  for (int i=0;i<m;++i) {
    for (int k=0;k<6;++k) cols[rng()%n].push_back({i,double(1+rng()%5)});
    md.row_lower.push_back(-kLpInf); md.row_upper.push_back(double(20+rng()%40));
  }
  md.a_start.push_back(0);
  for (int j=0;j<n;++j) {
    std::sort(cols[j].begin(),cols[j].end());
    for (size_t k=0;k<cols[j].size();++k) {
      if (k && cols[j][k].first==cols[j][k-1].first) { md.a_value.back()+=cols[j][k].second; continue; }
      md.a_index.push_back(cols[j][k].first); md.a_value.push_back(cols[j][k].second);
    }
    md.a_start.push_back(LpIndex(md.a_index.size()));
  }
  auto ws=std::make_shared<beers::lp::Workspace>();
  check(ws->ds.load(md),"tally: load");
  BeersLpStartStore::State live, saved;
  BeersLpStartStore store(live,saved,ws);
  struct Node { uint64_t serial; std::vector<double> lo,up; LpStartTag tag; };
  auto solveLive=[&](const std::vector<double>& lo,const std::vector<double>& up) {
    beers::lp::Edits ed; ed.full=true;
    ed.colLower=lo.data(); ed.colUpper=up.data();
    ed.rowLower=md.row_lower.data(); ed.rowUpper=md.row_upper.data();
    beers::lp::Request req;
    return live->engine()->solve(ed,req);
  };
  auto engineFrom=[&](Engine* source) {
    return std::make_shared<BeersLpNodeState>(std::unique_ptr<Engine>(
        source ? new Engine(ws,*source) : new Engine(ws,LpBasis())));
  };
  std::vector<Node> open;
  live=engineFrom(nullptr);
  solveLive(md.col_lower,md.col_upper);
  store.remember();
  open.push_back(Node{live->engine()->serial(),md.col_lower,md.col_upper,{}});
  store.keep(open.back().serial,open.back().tag);
  int64_t solves=0;
  for (int step=0;step<7000 && !open.empty();++step) {
    // Mostly depth first (the newest node), sometimes a random one.
    const size_t pick=rng()%4 ? open.size()-1 : rng()%open.size();
    Node node=std::move(open[pick]);
    open[pick]=std::move(open.back()); open.pop_back();
    store.prefer(node.serial);
    uint64_t named=0;
    BeersLpStartStore::State parent=store.takeParent(named);
    live=engineFrom(parent ? parent->engine() : nullptr);
    parent.reset();
    if (rng()%2) store.release(node.serial,node.tag.holder.get());
    node.tag=LpStartTag();
    const beers::lp::Result r=solveLive(node.lo,node.up);
    ++solves;
    if (rng()%3==0) live->engine()->colValues();
    store.remember();
    if (r.status==beers::lp::Status::kOptimal) {
      const int j=int(rng()%uint32_t(n));
      if (node.lo[j]<node.up[j]) {
        const double mid=std::floor(0.5*(node.lo[j]+node.up[j]));
        Node a{live->engine()->serial(),node.lo,node.up,{}};
        store.keep(a.serial,a.tag);
        Node b=a;
        a.up[j]=mid; b.lo[j]=mid+1;
        open.push_back(std::move(b)); open.push_back(std::move(a));
      }
    }
    // Pruned nodes go without a hint (the sweep finds their keeps dead).
    while (open.size()>7000 || (open.size()>1 && rng()%12==0)) {
      const size_t drop=rng()%open.size();
      open[drop]=std::move(open.back()); open.pop_back();
    }
    if (step%16==15) check(store.checkTally(),"tally: incremental figures equal the walk at step "+std::to_string(step));
  }
  check(store.checkTally(),"tally: final check");
  const BeersLpStartStore::Stats& st=store.stats();
  check(st.tally_verify_mismatch==0,"tally: no verification mismatch");
  check(st.tally_sealed_peak>100,"tally: kept states were sealed");
  check(st.kept_released>0,"tally: the kept bound released heavy states");
  check(st.kept_dead>0,"tally: dead keeps were swept");
  check(st.kept_evicted>0,"tally: live kept states were evicted");
  check(ws->sharedSnapshots>0,"tally: shared checkpoints");
  std::cout<<"tally: "<<solves<<" solves, recounts "<<st.mem_recounts<<", walks "<<st.tally_walks
           <<", sealed peak "<<st.tally_sealed_peak<<", kept peak "<<st.kept_peak<<", released "<<st.kept_released
           <<", dead "<<st.kept_dead<<", evicted "<<st.kept_evicted<<", shared snapshots "<<ws->sharedSnapshots<<"\n";
}

// A tally counts an LP table once, also when a workspace on another thread
// shares the table and tallies in between (DualSimplex::load on another
// engine's data: each worker's store recounts on its own thread).  Here
// the other tally runs between two visits of the first one on the same
// thread, the order a race between two stores can take.
void tallySharedTable() {
  using beers::lp::MemoryTally;
  const LpModel md=smallModel();
  auto ws=std::make_shared<beers::lp::Workspace>();
  auto other=std::make_shared<beers::lp::Workspace>();
  check(ws->ds.load(md),"shared table: load");
  check(other->ds.load(ws->ds.data(),md.col_lower.data(),md.col_upper.data()),"shared table: load on the table");
  check(other->ds.data().tableId()==ws->ds.data().tableId(),"shared table: one table");
  const size_t bytes=ws->ds.data().tableBytes();
  MemoryTally mine, theirs;
  mine.clear();
  mine.addTable(ws->ds.data());
  theirs.clear();
  theirs.addTable(other->ds.data());
  mine.addTable(ws->ds.data());
  check(mine.tables==1 && mine.tableBytes==bytes && mine.bytes==bytes,
        "shared table: counted once by a tally ("+std::to_string(mine.tables)+" tables)");
  check(theirs.tables==1 && theirs.bytes==bytes,"shared table: counted once by the other tally");
  mine.clear();
  mine.addTable(ws->ds.data());
  check(mine.tables==1 && mine.bytes==bytes,"shared table: counted again by a new tally");
}

LpModel denseModel(int rows) {
  std::mt19937 rng(41827);
  std::uniform_real_distribution<double> random(0.2,1.0);
  LpModel m; m.num_row=rows; m.num_col=2*rows;
  m.col_lower.assign(m.num_col,0); m.col_upper.assign(m.num_col,10);
  m.row_lower.assign(rows,10); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(m.num_col); m.a_start.push_back(0);
  for (int j=0;j<m.num_col;++j) {
    m.col_cost[j]=random(rng);
    for (int i=0;i<rows;++i) {
      m.a_index.push_back(i); m.a_value.push_back(random(rng));
    }
    m.a_start.push_back(m.a_index.size());
  }
  return m;
}
void fixedRelease() {
  auto model=smallModel(); model.col_cost[3]=3;
  BeersLpKernel kernel,reference;
  setup(kernel,model,true); setup(reference,model,false);
  compare(kernel,reference,"fixed-cost bootstrap");
  compare(kernel,reference,"fixed-cost seed");
  int col=3; double lo=2, up=10;
  kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
  compare(kernel,reference,"release fixed variable at same lower endpoint");
  lo=0;
  kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
  compare(kernel,reference,"release fixed variable moves primal point");
}

void finiteIterations() {
  BeersLpKernel kernel,reference;
  setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
  compare(kernel,reference,"iteration-control bootstrap");
  compare(kernel,reference,"iteration-control seed");
  LpSettings settings; settings.iteration_limit=10000;
  kernel.configure(settings);
  const auto accepted=kernel.nodeStats().accepted;
  auto result=solve(kernel);
  check(result.status==LpStatus::kOptimal && kernel.nodeStats().accepted>accepted,
        "finite sticky node cap still accepts independent solves");
  check(kernel.nodeStats().finite_iteration_attempts>0,"finite cap instrument fired");
  settings.iteration_limit=1; kernel.configure(settings);
  int cols[2]={0,1}; double lo[2]={0,0},up[2]={0,0};
  kernel.changeColBounds(2,cols,lo,up);
  LpSolveRequest request; request.method=LpMethod::kDualSimplex;
  request.hints=kLpHintBilevelPairTree;
  kernel.solve(request,result);
  check(result.simplex_iterations>=0 && result.simplex_iterations<=1,
        "independent plus native fallback pivots respect sticky cap");
}

void iterationOverride() {
  LpModel model; model.num_col=4; model.num_row=2;
  model.col_cost={1,2,1,2}; model.col_lower={0,0,0,0}; model.col_upper={10,10,10,10};
  model.row_lower={1,1}; model.row_upper={kLpInf,kLpInf};
  model.a_start={0,1,2,3,4}; model.a_index={0,0,1,1}; model.a_value={1,1,1,1};
  BeersLpKernel kernel,reference;
  setup(kernel,model,true); setup(reference,model,false);
  compare(kernel,reference,"override bootstrap"); compare(kernel,reference,"override seed");
  LpSettings sticky; sticky.iteration_limit=1; kernel.configure(sticky);
  int cols[2]={0,2}; double lower[2]={0,0},upper[2]={0,0};
  kernel.changeColBounds(2,cols,lower,upper);
  LpSolveRequest request; request.method=LpMethod::kDualSimplex;
  request.hints=kLpHintBilevelPairTree; request.iteration_limit=10;
  LpSolveResult result; kernel.solve(request,result);
  check(result.status==LpStatus::kOptimal && result.simplex_iterations==2,
        "finite request overrides smaller sticky cap for two independent repairs");
  check(kernel.nodeStats().accepted_pivots[2]>0,"override actually took more than sticky allowance");
}

void rawObjectiveEscape() {
  for (bool restore_saved:{false,true}) {
    BeersLpKernel kernel,reference;
    setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
    compare(kernel,reference,"raw-objective bootstrap");
    compare(kernel,reference,"raw-objective seed");
    LpBasis parent; kernel.getBasis(parent);
    check(kernel.saveIterate()==LpReturn::kOk,"raw-objective save independent parent");
    const BeersLpKernel& readonly=kernel;
    check(std::abs(readonly.highs().getInfo().objective_function_value-
                   reference.objectiveValue())<1e-7,"const raw access synchronizes objective");
    check(kernel.restoreIterate()==LpReturn::kOk,"const raw access retains independent snapshot");
    compare(kernel,reference,"const raw snapshot remains valid");
    (void)readonly.highs();
    const auto const_hits=kernel.nodeStats().cache_hits;
    kernel.setBasis(parent);
    check(kernel.nodeStats().cache_hits>const_hits,"const raw access retains basis cache");
    const auto hits=kernel.nodeStats().cache_hits;
    check(kernel.highs().changeColCost(0,10)!=HighsStatus::kError,"raw objective mutation");
    const int col=0; const double cost=10;
    reference.changeColCosts(1,&col,&cost);
    if (restore_saved) kernel.restoreIterate();
    else kernel.setBasis(parent);
    compare(kernel,reference,"mutable raw objective cannot restore old-cost core");
    check(std::abs(kernel.objectiveValue()-13)<1e-7,"raw objective uses changed costs");
    check(kernel.nodeStats().cache_hits==hits,"mutable raw access discards basis cache");
  }
}

void routingHints() {
  BeersLpKernel kernel,reference;
  setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
  LpSolveRequest request; request.method=LpMethod::kDualSimplex;
  request.presolve=LpToggle::kOff;
  auto run=[&]() {
    LpSolveResult actual,expected;
    check(kernel.solve(request,actual)!=LpReturn::kError &&
          reference.solve(request,expected)!=LpReturn::kError,"routing solve call");
    check(actual.status==LpStatus::kOptimal && expected.status==LpStatus::kOptimal &&
          std::abs(actual.objective-expected.objective)<1e-7,"routing native comparison");
  };
  request.hints=kLpHintNone; run(); run();
  check(kernel.nodeStats().attempts==0 && (kernel.nodeStats().native_starts+kernel.nodeStats().slack_starts)==0 &&
        kernel.nodeStats().accepted==0,"unhinted warm re-solves cannot prepare or repair independently");
  // The pure-pair tree bit is sufficient on its own.
  request.hints=kLpHintBilevelPairTree; run();
  check(kernel.nodeStats().accepted>0 && (kernel.nodeStats().native_starts+kernel.nodeStats().slack_starts)>0,
        "actual pair-tree hint activates independent preparation and repair");
  const auto attempts=kernel.nodeStats().attempts,starts=(kernel.nodeStats().native_starts+kernel.nodeStats().slack_starts);
  const auto accepted=kernel.nodeStats().accepted;
  request.hints=kLpHintNone; run();
  check(kernel.nodeStats().attempts==attempts && (kernel.nodeStats().native_starts+kernel.nodeStats().slack_starts)==starts &&
        kernel.nodeStats().accepted==accepted,"unhinted request cannot restart the engine after an independent episode");
  request.hints=kLpHintBilevelPairTree; run();
  check(kernel.nodeStats().accepted>accepted,"pair-tree hint routes again after an unhinted solve");
}



void denseSequence(int rows,int repetitions,bool benchmark) {
  const auto model=denseModel(rows);
  HighsProfiling candidate_profile,reference_profile;
  BeersLpKernel candidate,reference;
  highs::parallel::initialize_scheduler();
  candidate.setRunEntry(false);
  reference.setRunEntry(false);
  candidate.initializeSingleThreadedProfiling(&candidate_profile);
  reference.initializeSingleThreadedProfiling(&reference_profile);
  HighsOptions options;
  HighsLpRelaxation::applyRelaxationTuning(candidate.native().highs(),options);
  HighsLpRelaxation::applyRelaxationTuning(reference.native().highs(),options);
  setup(candidate,model,true); setup(reference,model,false);
  compare(candidate,reference,"dense bootstrap");
  compare(candidate,reference,"dense seed");
  double seconds[2]={0,0};
  for (int mode=0;mode<2;++mode) {
    auto& b=mode==0 ? reference : candidate;
    const auto start=std::chrono::steady_clock::now();
    for (int k=0;k<repetitions;++k) {
      int row=k%rows; double lo=10+0.03*(k%7), up=kLpInf;
      check(b.changeRowBounds(1,&row,&lo,&up)!=LpReturn::kError,"dense row edit");
      auto result=solve(b);
      check(result.status==LpStatus::kOptimal,"dense optimal");
    }
    seconds[mode]=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  }
  check(std::abs(candidate.objectiveValue()-reference.objectiveValue())<1e-6,"dense sequence final objective");
  check(candidate.nodeStats().accepted>0,"dense independent lane accepted");
  if (!benchmark) compare(candidate,reference,"dense sequence checked factor and norm exports");
  if (benchmark) {
    const auto& s=candidate.nodeStats();
    std::cout<<"rows="<<rows<<" cols="<<2*rows<<" repetitions="<<repetitions
      <<" native_seconds="<<seconds[0]<<" beers_lp_seconds="<<seconds[1]
      <<" accepted="<<s.accepted<<" declined="<<s.declined
      <<" iterations="<<s.iterations<<"\n";
  }
}
}
// Cleanup lane from a given optimal basis: min l1 + l2 s.t.
// l1 + l2 - l3 = 1, l2 - l4 = 0 (feastol-widened, as the cleanup builds
// them), l >= 0, l3 <= 5.  The start basis (l2, l4 basic) is min-gap optimal
// at the lambda-heavy vertex (0, 1, 0, 1) of the face l1 + l2 = 1, l3 = 0;
// the lane answers it and keeps that vertex (the minimum-mass second
// stage that moved it to (1, 0, 0, 0) is in Removed options).
void cleanupStartVertex() {
  BeersLpKernel b;
  b.enableNodeLp(true);
  b.enableCleanup(true);
  LpSettings settings; settings.method=LpMethod::kDualSimplex;
  settings.presolve=LpToggle::kOff; settings.threads=LpThreads::kSerial;
  settings.iteration_limit=10000;
  check(b.configure(settings)!=LpReturn::kError,"cleanup configure");
  LpModel m;
  m.num_col=4; m.num_row=2;
  m.col_cost={1,1,0,0};
  m.col_lower={0,0,0,0}; m.col_upper={kLpInf,kLpInf,5,kLpInf};
  m.row_lower={1-1e-6,-1e-6}; m.row_upper={1+1e-6,1e-6};
  m.a_start={0,1,3,4,5}; m.a_index={0,0,1,0,1}; m.a_value={1,1,1,-1,-1};
  check(b.loadModel(m)!=LpReturn::kError,"cleanup load");
  LpBasis basis; basis.valid=true; basis.exact=true;
  basis.col_status={LpBasisStatus::kLower,LpBasisStatus::kBasic,LpBasisStatus::kLower,LpBasisStatus::kBasic};
  basis.row_status={LpBasisStatus::kLower,LpBasisStatus::kLower};
  check(b.setBasis(basis)!=LpReturn::kError,"cleanup basis");
  LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
  r.hints=kLpHintBilevelCleanup;
  LpSolveResult result;
  check(b.solve(r,result)!=LpReturn::kError,"cleanup solve");
  check(result.status==LpStatus::kOptimal,"cleanup status");
  check(std::fabs(result.objective-1)<=2e-6,"cleanup objective");
  check(b.cleanupStats().answered==1,"cleanup answered by the lane");
  const std::vector<double> x=b.colValues();
  check(std::fabs(x[0]+x[1]-1)<=2e-6 && std::fabs(x[2])<=1e-9,"cleanup optimum");
  check(std::fabs(x[1]-1)<=2e-6 && std::fabs(x[3]-1)<=3e-6,"cleanup: start vertex kept");
}
// Cleanup lane on a maximize model: the lane answers in the model's sense
// (objective as native's, and the objective of its exported point; the
// lane exports column values only), also after cost edits in that sense,
// warm.
void cleanupMaximize() {
  BeersLpKernel lane, native;
  lane.enableCleanup(true);
  setup(lane,smallModel(LpSense::kMaximize),true);
  setup(native,smallModel(LpSense::kMaximize),false);
  auto run=[](BeersLpKernel& b) {
    LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
    r.hints=kLpHintBilevelCleanup;
    LpSolveResult result;
    check(b.solve(r,result)!=LpReturn::kError,"cleanup max solve");
    return result;
  };
  for (int round=0;round<3;++round) {
    if (round>0) {
      const LpIndex col=round-1; const double cost=round==1 ? -1.5 : -0.25;
      lane.changeColCosts(1,&col,&cost); native.changeColCosts(1,&col,&cost);
    }
    const auto answered=lane.cleanupStats().answered;
    const LpSolveResult a=run(lane), b=run(native);
    const std::string l="cleanup max round "+std::to_string(round);
    check(lane.cleanupStats().answered==answered+1,l+": answered by the lane");
    check(a.status==LpStatus::kOptimal && b.status==LpStatus::kOptimal,l+": optimal");
    check(std::abs(a.objective-b.objective)<1e-9*(1+std::abs(b.objective)),l+": objective");
    LpModel m; BeersObjectLp::fromHighsLp(lane.highs().getLp(), m);
    const std::vector<double>& x=lane.colValues();
    double obj=m.offset;
    for (int j=0;j<m.num_col;++j) obj+=m.col_cost[j]*x[j];
    check(std::abs(obj-a.objective)<1e-9*(1+std::abs(obj)),l+": objective of the exported point");
  }
}
// A solve without the cleanup hint after an answer of the cleanup lane, with
// no edit or basis change in between: the reads are those of the latest
// solve, not the lane's.  The LP is the one of cleanupStartVertex with
// costs (1, 2, 0, 0), for which the start basis (l2, l4) at (0, 1, 0, 1)
// is not optimal: the lane moves to (1, 0, 0, 0), the solver object
// keeps the start basis.  Case 0: the node route answers the later solve
// and stops on an objective cutoff below the optimum.  Case 1: the standard
// LP answers it and stops at the start vertex on an iteration limit
// of 0.
void cleanupThenOtherSolve() {
  for (int which=0;which<2;++which) {
    const std::string l=which==0 ? "lane then node route" : "lane then standard";
    BeersLpKernel b;
    b.enableNodeLp(true); b.enableCleanup(true);
    LpSettings settings; settings.method=LpMethod::kDualSimplex;
    settings.presolve=LpToggle::kOff; settings.threads=LpThreads::kSerial;
    check(b.configure(settings)!=LpReturn::kError,l+": configure");
    LpModel m; m.num_col=4; m.num_row=2;
    m.col_cost={1,2,0,0}; m.col_lower={0,0,0,0}; m.col_upper={kLpInf,kLpInf,5,kLpInf};
    m.row_lower={1-1e-6,-1e-6}; m.row_upper={1+1e-6,1e-6};
    m.a_start={0,1,3,4,5}; m.a_index={0,0,1,0,1}; m.a_value={1,1,1,-1,-1};
    check(b.loadModel(m)!=LpReturn::kError,l+": load");
    LpBasis start; start.valid=true; start.exact=true;
    start.col_status={LpBasisStatus::kLower,LpBasisStatus::kBasic,LpBasisStatus::kLower,LpBasisStatus::kBasic};
    start.row_status={LpBasisStatus::kLower,LpBasisStatus::kLower};
    check(b.setBasis(start)!=LpReturn::kError,l+": basis");
    LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
    r.hints=kLpHintBilevelCleanup;
    LpSolveResult lane;
    check(b.solve(r,lane)!=LpReturn::kError && lane.status==LpStatus::kOptimal &&
          b.cleanupStats().answered==1,l+": answered by the lane");
    LpBasis laneBasis; b.getBasis(laneBasis);
    check(std::fabs(lane.objective-1)<=2e-6 && std::fabs(b.colValues()[0]-1)<=2e-6 &&
          laneBasis.col_status[0]==LpBasisStatus::kBasic && laneBasis.col_status[1]!=LpBasisStatus::kBasic,
          l+": the lane's answer");
    const int64_t accepted=b.nodeStats().accepted;
    LpSolveResult later;
    if (which==0) {
      r.hints=kLpHintBilevelPairTree; r.objective_cutoff=0.5;
      check(b.solve(r,later)!=LpReturn::kError && later.route==LpSolveRoute::kSpecialised &&
            b.nodeStats().accepted==accepted+1 && later.status==LpStatus::kObjectiveCutoff,
            l+": answered by the node route");
    } else {
      r.hints=0; r.iteration_limit=0;
      check(b.solve(r,later)!=LpReturn::kError && later.route==LpSolveRoute::kObject &&
            b.nodeStats().accepted==accepted && later.status==LpStatus::kIterationLimit,
            l+": answered by the solver object");
    }
    check(b.cleanupStats().answered==1,l+": the lane did not run again");
    LpSolveResult state;
    check(b.currentSolveState(state)!=LpReturn::kError && state.status==later.status &&
          state.objective==later.objective,l+": the state read is the later solve's");
    check(b.objectiveValue()==later.objective,l+": the objective read is the later solve's");
    LpBasis basis; b.getBasis(basis);
    if (which==1) {
      // The solver object did not move: its start vertex, objective 2.
      check(std::fabs(later.objective-2)<=4e-6 && std::fabs(b.colValues()[1]-1)<=2e-6 &&
            std::fabs(b.colValues()[0])<=1e-9,l+": the values read are the later solve's");
      check(basis.valid && basis.col_status==start.col_status && basis.row_status==start.row_status,
            l+": the basis read is the later solve's");
    } else {
      // The engine's own state answers the reads.
      check(b.nodeEngine()!=nullptr && b.hasFactorization() && basis.valid &&
            basis.payload_source==BeersLpSource::kBeersLp,l+": the basis read is the engine's");
    }
  }
}
// The neutral route surface (LpSolveResult::route,
// saveIterateForHints / hintedIterateSaved), exercised
// through the base class only, as the MIP relaxation uses it; plus clone()
// carrying the engine switches and a native LP answering nothing.
// The root route: a root cut loop on random bounded LPs.  The first solve
// is unhinted (native); every re-solve carries the root hint after cut rows
// were appended (rows that cut off the current point), cut rows were aged
// out (basic rows deleted and the compacted basis reinstalled, or tight rows
// deleted without a basis), or column bounds were tightened, some under a
// cutoff.  Every answer is checked against native; the engine must answer
// the re-solves and take every row event in place.  `tree_hint`: the hint
// of the tree the root's LP serves next (the pair-tree hint, or the
// integer-tree hint of a model with integer columns or of a sub-MIP).
void rootCutLoop(uint32_t tree_hint) {
  const uint32_t root=kLpHintBilevelRoot|tree_hint;
  std::mt19937 rng(20261120);
  lpRouteTallyReset();
  for (int instance=0;instance<10;++instance) {
    const int rows=4+instance%5, cols=2*rows+instance%4;
    std::uniform_real_distribution<double> coef(-1,1), cost(0.1,2);
    LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
    m.col_lower.assign(cols,0); m.col_upper.assign(cols,5);
    m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
    m.col_cost.resize(cols); m.a_start.push_back(0);
    for (int j=0;j<cols;++j) {
      m.col_cost[j]=cost(rng);
      for (int i=0;i<rows;++i) if ((rng()%3)!=0 || i==j%rows) {
        double v=coef(rng); if (std::abs(v)<0.1) v=0.5;
        m.a_index.push_back(i); m.a_value.push_back(i==j%rows ? std::abs(v)+0.5 : v);
      }
      m.a_start.push_back(m.a_index.size());
    }
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,"root first solve",kLpInf,kLpHintNone);
    check(kernel.nodeStats().attempts==0,"root: the first solve is native");
    for (int round=0;round<12;++round) {
      const int what=rng()%4;
      if (what<=1) {
        // Cuts a.x >= b with b above the current activity: rows the point
        // violates (stated as -a.x <= -b, as the cut pool states them).
        const int ncuts=1+int(rng()%3);
        const std::vector<double> x=kernel.colValues();
        std::vector<double> lo(ncuts,-kLpInf), up(ncuts), val;
        std::vector<LpIndex> start, index;
        for (int c=0;c<ncuts;++c) {
          start.push_back(LpIndex(index.size()));
          double act=0;
          for (int j=0;j<cols;++j) if (rng()%2==0) {
            const double v=0.2+std::abs(coef(rng));
            index.push_back(j); val.push_back(-v); act-=v*x[j];
          }
          if (index.size()==size_t(start.back())) {
            index.push_back(0); val.push_back(-1); act-=x[0];
          }
          up[c]=act-0.1-0.2*std::abs(coef(rng));
        }
        const LpIndex nnz=LpIndex(index.size());
        check(kernel.addRows(ncuts,lo.data(),up.data(),nnz,start.data(),index.data(),val.data())==LpReturn::kOk &&
              reference.addRows(ncuts,lo.data(),up.data(),nnz,start.data(),index.data(),val.data())==LpReturn::kOk,
              "root: cut rows added");
      } else if (what==2 && kernel.numRows()>rows) {
        // Aging: the basic cut rows go and the compacted basis is
        // reinstalled (removeCuts with only basic rows deleted).
        const LpIndex m0=kernel.numRows();
        LpBasis basis; kernel.getBasis(basis);
        std::vector<LpIndex> mask(m0,0), refmask(m0,0);
        int deleted=0;
        for (LpIndex i=rows;i<m0;++i)
          if (kernel.rowBasisStatus(i)==LpBasisStatus::kBasic) { mask[i]=refmask[i]=1; ++deleted; }
        if (deleted==0) continue;
        check(kernel.deleteRowsMask(mask.data())==LpReturn::kOk &&
              reference.deleteRowsMask(refmask.data())==LpReturn::kOk,"root: basic cut rows deleted");
        for (LpIndex i=rows;i<m0;++i)
          if (mask[i]>=0) basis.row_status[mask[i]]=basis.row_status[i];
        basis.row_status.resize(size_t(m0-deleted));
        check(kernel.setBasis(basis)==LpReturn::kOk,"root: compacted basis");
      } else if (what==3 && kernel.numRows()>rows) {
        // A tight cut row deleted without a basis (the basis is one basic
        // short; the engine exchanges the row in place).
        const LpIndex m0=kernel.numRows();
        LpIndex victim=-1;
        for (LpIndex i=m0-1;i>=rows;--i)
          if (kernel.rowBasisStatus(i)!=LpBasisStatus::kBasic) { victim=i; break; }
        if (victim<0) continue;
        std::vector<LpIndex> mask(m0,0), refmask(m0,0);
        mask[victim]=refmask[victim]=1;
        check(kernel.deleteRowsMask(mask.data())==LpReturn::kOk &&
              reference.deleteRowsMask(refmask.data())==LpReturn::kOk,"root: tight cut row deleted");
      }
      if (rng()%3==0) {
        // Root bound tightening (propagation, reduced-cost fixing).
        const int j=int(rng()%cols); const double lo=0, up=1+int(rng()%4);
        kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      }
      const double cutoff=(rng()%5==0) ? 2.0+(rng()%6) : kLpInf;
      compareSparse(kernel,reference,"root re-solve",cutoff,root);
      if (pruned(kernel.lastResult(),cutoff)) break;
    }
    check(kernel.nodeStats().root_solves>0 &&
          kernel.nodeStats().root_accepted==kernel.nodeStats().root_shaped,
          "root: every shaped re-solve answered by the engine");
    check(kernel.nodeStats().drops_row_add==0 && kernel.nodeStats().drops_row_delete==0 &&
          kernel.nodeStats().row_event_drops==0,"root: row events taken in place");
  }
  LpRouteCounts tally; lpRouteTallyRead(tally);
  const LpRouteClassCounts& rc=tally.cls[int(LpRouteClass::kRoot)];
  check(rc.offered>0 && rc.answered==rc.offered && rc.declined==0,
        "root: the tally's root row counts the answered re-solves");
  check(tally.cls[int(LpRouteClass::kTree)].offered==0 && tally.cls[int(LpRouteClass::kMipTree)].offered==0,
        "root: no root re-solve is tallied as a tree node");
  {
    BeersLpKernel kernel;
    setup(kernel,smallModel(),true);
    check(kernel.routesHints(kLpHintBilevelRoot),"root: routed with the engine on");
    kernel.enableNodeLp(false);
    check(!kernel.routesHints(kLpHintBilevelRoot),"root: not routed with the engine off");
  }
}

// The hand-over from the root route to the tree: root re-solves keep their
// workspace; the first tree solve after them starts on a fresh workspace from
// the root's final basis (one load, one native start), once.
void rootHandOver() {
  const uint32_t root=kLpHintBilevelRoot|kLpHintBilevelPairTree;
  BeersLpKernel kernel,reference;
  setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
  compareSparse(kernel,reference,"handover first solve",kLpInf,kLpHintNone);
  auto tighten=[&](int j,double lo,double up) {
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
  };
  const BeersLpNodeStats& s=kernel.nodeStats();
  tighten(0,1,10);
  compareSparse(kernel,reference,"handover root re-solve",kLpInf,root);
  tighten(1,0,9);
  compareSparse(kernel,reference,"handover second root re-solve",kLpInf,root);
  check(s.root_accepted==2 && s.root_handovers==0,"handover: root re-solves keep the workspace");
  const int64_t loads=s.loads, starts=s.native_starts;
  tighten(0,1.5,10);
  compareSparse(kernel,reference,"handover tree solve");
  check(s.root_handovers==1,"handover: the first tree solve hands over");
  check(s.loads==loads+1 && s.native_starts==starts+1,
        "handover: the tree starts on a fresh workspace from the root's basis");
  check(kernel.lastResult().route==LpSolveRoute::kSpecialised,"handover: the tree solve is the engine's");
  tighten(1,0.5,9);
  compareSparse(kernel,reference,"handover second tree solve");
  check(s.root_handovers==1 && s.loads==loads+1,"handover: once");
}

// The root re-solves of a model with integer columns or of a sub-MIP
// (kLpHintBilevelRoot with kLpHintMipTree): answered by the engine on a
// workspace with the integer-tree settings (the entry perturbation on for
// the root re-solve only, off again after it), and the first node of the
// integer tree starts on a fresh workspace from the root's final basis, as
// a pair tree does.
void integerRootHandOver() {
  const uint32_t root=kLpHintBilevelRoot|kLpHintMipTree;
  BeersLpKernel kernel,reference;
  setup(kernel,smallModel(),true); setup(reference,smallModel(),false);
  compareSparse(kernel,reference,"integer root first solve",kLpInf,kLpHintNone);
  auto tighten=[&](int j,double lo,double up) {
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
  };
  const BeersLpNodeStats& s=kernel.nodeStats();
  lpRouteTallyReset();
  tighten(0,1,10);
  compareSparse(kernel,reference,"integer root re-solve",kLpInf,root);
  check(kernel.lastResult().route==LpSolveRoute::kSpecialised,"integer root: the re-solve is the engine's");
  check(kernel.nodeEngine()!=nullptr && !kernel.nodeEngine()->config().entryPerturb,
        "integer root: the workspace has the integer-tree settings");
  tighten(1,0,9);
  compareSparse(kernel,reference,"integer root second re-solve",kLpInf,root);
  check(s.root_solves==2 && s.root_accepted==2 && s.root_handovers==0 && s.mip_solves==0,
        "integer root: root re-solves keep the workspace and are no tree solves");
  const int64_t loads=s.loads, starts=s.native_starts;
  tighten(0,1.5,10);
  compareSparse(kernel,reference,"integer root tree solve",kLpInf,kLpHintMipTree);
  check(s.root_handovers==1 && s.loads==loads+1 && s.native_starts==starts+1,
        "integer root: the tree starts on a fresh workspace from the root's basis");
  check(kernel.lastResult().route==LpSolveRoute::kSpecialised && s.mip_accepted==1,
        "integer root: the tree solve is the engine's");
  check(!kernel.nodeEngine()->config().entryPerturb,"integer root: the tree's workspace keeps the settings");
  tighten(1,0.5,9);
  compareSparse(kernel,reference,"integer root second tree solve",kLpInf,kLpHintMipTree);
  check(s.root_handovers==1 && s.loads==loads+1,"integer root: one hand-over");
  // A root re-solve after the tree (a restart's root without a reload).
  tighten(1,0.5,8);
  compareSparse(kernel,reference,"integer root re-solve after the tree",kLpInf,root);
  check(s.root_accepted==3,"integer root: answered after the tree");
  LpRouteCounts tally; lpRouteTallyRead(tally);
  check(tally.cls[int(LpRouteClass::kRoot)].answered==3 && tally.cls[int(LpRouteClass::kMipTree)].answered==2,
        "integer root: the tally's root and mip rows");
}

// A random boxed LP of an integer tree: columns in [0, ub], covering rows.
LpModel boxedModel(std::mt19937& rng,int rows,int cols) {
  std::uniform_real_distribution<double> coef(-1,1), cost(0.1,2);
  LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
  m.col_lower.assign(cols,0); m.col_upper.assign(cols,1+int(rng()%3));
  m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
  m.col_cost.resize(cols); m.a_start.push_back(0);
  for (int j=0;j<cols;++j) {
    m.col_cost[j]=cost(rng);
    for (int i=0;i<rows;++i) if ((rng()%3)!=0 || i==j%rows) {
      double v=coef(rng); if (std::abs(v)<0.1) v=0.5;
      m.a_index.push_back(i); m.a_value.push_back(i==j%rows ? std::abs(v)+0.5 : v);
    }
    m.a_start.push_back(m.a_index.size());
  }
  return m;
}

// The integer-tree route (kLpHintMipTree): branching bound edits on boxed
// columns, cut rows appended and deleted in place, every solve compared
// with the native solver; the tally's mip row counts them, the pair-tree
// row none.
void mipTreeRoute() {
  std::mt19937 rng(20261121);
  lpRouteTallyReset();
  for (int instance=0;instance<10;++instance) {
    const int rows=4+instance%5, cols=2*rows+instance%4;
    const LpModel m=boxedModel(rng,rows,cols);
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,"mip root",kLpInf,kLpHintNone);
    for (int node=0;node<16;++node) {
      // A branching: a column's box halves at an integer point.
      const int j=int(rng()%cols);
      double lo=0, up=m.col_upper[j];
      if (rng()%2) up=std::floor(up/2); else lo=std::ceil(up/2);
      kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      if (node%4==1) {
        // A cut x_a + x_b <= 1 (stated as the pool states its rows).
        const LpIndex start=0, idx[2]={LpIndex(rng()%cols),LpIndex(rng()%cols)};
        const double val[2]={1,1}, clo=-kLpInf, cup=idx[0]==idx[1] ? 2 : 1;
        check(kernel.addRows(1,&clo,&cup,2,&start,idx,val)==LpReturn::kOk &&
              reference.addRows(1,&clo,&cup,2,&start,idx,val)==LpReturn::kOk,"mip: cut row added");
      } else if (node%4==3 && kernel.numRows()>rows) {
        std::vector<LpIndex> mask(kernel.numRows(),0), refmask(kernel.numRows(),0);
        mask[rows]=refmask[rows]=1;
        check(kernel.deleteRowsMask(mask.data())==LpReturn::kOk &&
              reference.deleteRowsMask(refmask.data())==LpReturn::kOk,"mip: cut row deleted");
      }
      const double cutoff=(rng()%5==0) ? 1.0+(rng()%6) : kLpInf;
      compareSparse(kernel,reference,"mip node",cutoff,kLpHintMipTree);
      if (pruned(kernel.lastResult(),cutoff) || kernel.lastResult().status!=LpStatus::kOptimal) {
        // Backtrack: the root box again.
        for (int c=0;c<cols;++c) {
          const double l=0, u=m.col_upper[c];
          kernel.changeColBounds(1,&c,&l,&u); reference.changeColBounds(1,&c,&l,&u);
        }
      }
    }
    const BeersLpNodeStats& s=kernel.nodeStats();
    check(s.mip_solves>0 && s.mip_accepted==s.mip_shaped && s.mip_declined==0,
          "mip: every shaped node solve answered by the engine");
    check(s.drops_row_add==0 && s.drops_row_delete==0 && s.row_event_drops==0,
          "mip: row events taken in place");
  }
  LpRouteCounts tally; lpRouteTallyRead(tally);
  const LpRouteClassCounts& rc=tally.cls[int(LpRouteClass::kMipTree)];
  check(rc.offered>0 && rc.answered==rc.offered,"mip: the tally's mip row counts the node solves");
  check(tally.cls[int(LpRouteClass::kTree)].offered==0,"mip: no integer-tree solve is tallied as a pair-tree node");
  check(std::string(lpRouteClassName(LpRouteClass::kMipTree))=="mip","mip: class name");
  BeersLpKernel kernel;
  setup(kernel,smallModel(),true);
  check(kernel.routesHints(kLpHintMipTree),"mip: routed with the engine on");
  kernel.enableNodeLp(false);
  check(!kernel.routesHints(kLpHintMipTree),"mip: not routed with the engine off");
}

// The integer-tree start rule: a node taken from the queue starts from its
// parent's kept state when that state differs from the node's bounds in
// fewer variables than the start the tree reinstalled; boxed unfixes are
// no wrong-signed unfixes, so the pair-tree trigger would not fire.
void integerTreeParentStart() {
  std::mt19937 rng(7);
  const LpModel m=boxedModel(rng,5,12);
  for (int prefer=1;prefer>=0;--prefer) {
    const std::string arm=prefer ? "integer parent start" : "integer parent start control";
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,(arm+": root").c_str(),kLpInf,kLpHintNone);
    compareSparse(kernel,reference,(arm+": root node").c_str(),kLpInf,kLpHintMipTree);
    LpBasis root; kernel.getBasis(root);
    LpStartTag rootTag(root);
    check(rootTag.source!=BeersLpSource::kNone,arm+": root state is tagged");
    kernel.keepStart(rootTag);
    // A plunge: four branchings deep.
    for (int j=0;j<4;++j) {
      const double lo=0, up=0;
      kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      compareSparse(kernel,reference,(arm+": plunge").c_str(),kLpInf,kLpHintMipTree);
    }
    LpBasis deep; kernel.getBasis(deep);
    // The queued node: the root's box with one other branching.
    for (int j=0;j<4;++j) {
      const double lo=0, up=m.col_upper[j];
      kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    }
    const int col=5; const double lo=m.col_upper[col], up=m.col_upper[col];
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    kernel.setBasis(deep);  // the tree reinstalls the plunge's start
    const BeersLpNodeStats& s=kernel.nodeStats();
    const int64_t triggers=s.parent_triggers, starts=s.parent_starts;
    if (prefer) kernel.preferStart(rootTag);
    compareSparse(kernel,reference,(arm+": queued node").c_str(),kLpInf,kLpHintMipTree);
    check(s.parent_triggers==triggers+(prefer ? 1 : 0),arm+": a named parent is compared");
    check(s.parent_starts==starts+(prefer ? 1 : 0),
          arm+(prefer ? ": the kept root state is the start" : ": no parent start without preferStart"));
  }
}

// Strong-branching trials on the integer-tree route: the node's engine
// state is saved, each trial (a child's bounds, kLpHintTrial) agrees with
// the native solver, and the re-solve after the session restores the
// node's point, duals and objective exactly.
void mipTrials() {
  std::mt19937 rng(11);
  for (int instance=0;instance<6;++instance) {
    const LpModel m=boxedModel(rng,4+instance,10+2*instance);
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,"trials root",kLpInf,kLpHintNone);
    compareSparse(kernel,reference,"trials node",kLpInf,kLpHintMipTree);
    const std::vector<double> x=kernel.colValues(), y=kernel.rowDuals(), d=kernel.colDuals();
    const double objective=kernel.objectiveValue();
    const int64_t trials0=kernel.nodeStats().trial_accepted;
    check(kernel.saveIterate()==LpReturn::kOk,"trials: save");
    int done=0;
    for (int j=0;j<m.num_col;++j) {
      for (int side=0;side<2;++side) {
        const double lo=side ? std::ceil(x[j]+1e-9) : 0;
        const double up=side ? m.col_upper[j] : std::floor(x[j]-1e-9);
        if (lo>up || (lo==0 && up==m.col_upper[j])) continue;
        if (done++>0) check(kernel.restoreIterate()==LpReturn::kOk,"trials: restore");
        kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
        compareSparse(kernel,reference,"trial",kLpInf,kLpHintMipTree|kLpHintTrial);
        const double l0=0, u0=m.col_upper[j];
        kernel.changeColBounds(1,&j,&l0,&u0); reference.changeColBounds(1,&j,&l0,&u0);
      }
    }
    if (done==0) continue;
    check(kernel.restoreIterate()==LpReturn::kOk,"trials: final restore");
    const LpSolveResult r=solveWith(kernel,kLpInf,kLpCountInf,kLpHintMipTree|kLpHintTrial);
    check(r.status==LpStatus::kOptimal && r.simplex_iterations==0,"trials: the node re-solve takes no pivot");
    check(kernel.objectiveValue()==objective && kernel.colValues()==x && kernel.rowDuals()==y &&
          kernel.colDuals()==d,"trials: the node's point and duals are restored exactly");
    check(kernel.nodeStats().trial_accepted>=trials0+done,"trials: answered by the engine");
  }
}

void neutralRoutes() {
  const uint32_t probe = kLpHintComplProbe | kLpHintBilevelPairTree;
  std::unique_ptr<BeersTestLp> lp = makeTestLp(true);
  check(lp != nullptr, "routes: create");
  setup(*lp, smallModel(), true);
  BeersLpKernel reference;
  setup(reference, smallModel(), false);
  LpSolveRequest request; request.method = LpMethod::kDualSimplex;
  request.presolve = LpToggle::kOff;
  LpSolveResult res, ref;
  check(lp->solve(request, res) != LpReturn::kError &&
        res.status == LpStatus::kOptimal && res.route == LpSolveRoute::kObject,
        "routes: unhinted solve is standard");
  check(reference.solve(request, ref) != LpReturn::kError, "routes: reference");
  check(lp->saveIterateForHints(kLpHintNone) == LpReturn::kWarning &&
        !lp->hintedIterateSaved(), "routes: no route for no hints");
  check(lp->saveIterateForHints(probe) == LpReturn::kWarning && !lp->hintedIterateSaved(),
        "routes: no checkpoint without an engine answer");
  request.hints = probe;
  check(lp->solve(request, res) != LpReturn::kError &&
        res.route == LpSolveRoute::kSpecialised &&
        std::abs(res.objective - ref.objective) < 1e-7,
        "routes: the probe's first solve starts the engine from the standard basis");
  request.hints = kLpHintNone;
  check(lp->saveIterateForHints(probe) == LpReturn::kOk && lp->hintedIterateSaved(),
        "routes: probe checkpoint held by the engine");
  const LpIndex col = 0; const double lo = 1.5, up = 10;
  lp->changeColBounds(1, &col, &lo, &up);
  reference.changeColBounds(1, &col, &lo, &up);
  request.hints = probe;
  check(lp->solve(request, res) != LpReturn::kError &&
        res.route == LpSolveRoute::kSpecialised, "routes: hinted solve answered by the engine");
  check(reference.solve(request, ref) != LpReturn::kError &&
        res.status == ref.status && std::abs(res.objective - ref.objective) < 1e-7,
        "routes: engine answer matches native");
  check(lp->restoreIterate() == LpReturn::kOk && lp->hintedIterateSaved(),
        "routes: restore keeps the checkpoint");
  check(lp->solve(request, res) != LpReturn::kError &&
        res.route == LpSolveRoute::kSpecialised &&
        std::abs(res.objective - ref.objective) < 1e-7, "routes: re-solve from the checkpoint");
  request.hints = kLpHintNone;
  check(lp->solve(request, res) != LpReturn::kError && res.route == LpSolveRoute::kObject &&
        res.status == LpStatus::kOptimal && std::abs(res.objective - ref.objective) < 1e-7,
        "routes: standard solve after leaving the route");
  check(lp->hintedIterateSaved(), "routes: checkpoint survives leaving the route");
  // clone: same switches (cleanup lane off carries), no checkpoint
  lp->enableCleanupLane(false);
  std::unique_ptr<BeersTestLp> copy = lp->clone();
  check(copy != nullptr && !copy->hintedIterateSaved(), "routes: clone has no checkpoint");
  request.hints = kLpHintBilevelCleanup;
  check(copy->solve(request, res) != LpReturn::kError && res.route == LpSolveRoute::kObject &&
        std::abs(res.objective - ref.objective) < 1e-7, "routes: clone keeps the cleanup lane off");
  request.hints = probe;
  check(copy->solve(request, res) != LpReturn::kError && res.status == LpStatus::kOptimal,
        "routes: clone solves hinted requests");
  // an LP whose engine is off answers everything with its object's own solve
  BeersLpKernel native;
  setup(native, smallModel(), false);
  check(native.solve(request, res) != LpReturn::kError && res.route == LpSolveRoute::kObject,
        "routes: native backend is standard");
  check(native.saveIterateForHints(probe) == LpReturn::kWarning && !native.hintedIterateSaved(),
        "routes: native backend saves no hinted checkpoint");
  {
    // the LP without the engine composite routes nothing
    std::unique_ptr<BeersTestLp> plain =
        makeTestLp(false);
    check(plain != nullptr && plain->loadModel(smallModel()) != LpReturn::kError,
          "routes: engine-less backend load");
    check(plain->solve(request, res) != LpReturn::kError && res.route == LpSolveRoute::kObject,
          "routes: engine-less backend is standard");
    check(plain->saveIterateForHints(probe) == LpReturn::kWarning && !plain->hintedIterateSaved(),
          "routes: engine-less backend has no hinted route");
  }
}

// Cost, column and coefficient edits on a node-route LP: cost edits keep
// the loaded workspace and its states (a restored state from before a cost
// edit solves at the current costs); appended and deleted columns and
// changed coefficients carry the live basis across a reload (deleted basic
// columns replaced by logicals), and the next solve is the engine's again.
// Random LPs, every other one degenerate (most costs zero, equality rows,
// duplicated columns), sequences of mixed edits with bound edits, basis
// restores and cutoffs.  Every answer is compared with the built-in solver
// through the neutral interface (compareSparse) and, when the engine
// answered, with a cold engine solve of the edited model.
void freshCompare(BeersLpKernel& kernel,const std::string& label) {
  const LpSolveResult& a=kernel.lastResult();
  if (a.route!=LpSolveRoute::kSpecialised) return;
  if (a.status!=LpStatus::kOptimal && a.status!=LpStatus::kInfeasible) return;
  LpModel m; BeersObjectLp::fromHighsLp(kernel.highs().getLp(), m);
  beers::lp::DualSimplex fresh;
  check(fresh.load(m),label+": fresh load");
  const beers::lp::Result f=fresh.solveFromBasis(LpBasis(),beers::lp::Request());
  if (f.status==beers::lp::Status::kUnreliable) return;
  if (a.status==LpStatus::kOptimal) {
    check(f.status==beers::lp::Status::kOptimal,label+": fresh engine status");
    check(std::abs(a.objective-f.objective)<1e-7*(1+std::abs(f.objective)),label+": fresh engine objective");
  } else {
    check(f.status==beers::lp::Status::kInfeasible,label+": fresh engine infeasible");
  }
}
void columnAndCostEdits() {
  std::mt19937 rng(20261121);
  int64_t after_event=0, after_event_engine=0;
  BeersLpNodeStats total;
  for (int instance=0;instance<16;++instance) {
    const bool degenerate=instance%2==1;
    const int rows=4+instance%6, cols=2*rows+instance%5;
    std::uniform_real_distribution<double> coef(-1,1), cost(0.1,2);
    LpModel m; m.num_row=rows; m.num_col=cols; m.sense=LpSense::kMinimize;
    m.col_lower.assign(cols,0); m.col_upper.assign(cols,5);
    m.row_lower.assign(rows,1); m.row_upper.assign(rows,kLpInf);
    if (degenerate) for (int i=0;i<rows;i+=2) m.row_upper[i]=1;
    m.col_cost.resize(cols); m.a_start.push_back(0);
    for (int j=0;j<cols;++j) {
      m.col_cost[j]=degenerate && rng()%3!=0 ? 0.0 : cost(rng);
      const int src=degenerate && j%5==4 ? j-1 : -1;
      if (src>=0) {
        // a duplicated column
        for (int e=m.a_start[src];e<m.a_start[src+1];++e) {
          m.a_index.push_back(m.a_index[e]); m.a_value.push_back(m.a_value[e]);
        }
        m.col_cost[j]=m.col_cost[src];
      } else {
        for (int i=0;i<rows;++i) if ((rng()%3)!=0 || i==j%rows) {
          double v=coef(rng); if (std::abs(v)<0.1) v=0.5;
          m.a_index.push_back(i); m.a_value.push_back(i==j%rows ? std::abs(v)+0.5 : v);
        }
      }
      m.a_start.push_back(m.a_index.size());
    }
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    const std::string tag="edits instance "+std::to_string(instance);
    compareSparse(kernel,reference,(tag+" bootstrap").c_str());
    compareSparse(kernel,reference,(tag+" seed").c_str());
    {
      // A cost edit keeps the workspace; a state from before it, restored
      // by its tag, is solved at the current costs.
      const BeersLpNodeStats& s=kernel.nodeStats();
      LpBasis before; kernel.getBasis(before);
      const int64_t loads=s.loads, drops=s.drops_all, hits=s.hit_tag;
      const LpIndex j=LpIndex(rng()%kernel.numCols()); const double c=-1.0;
      kernel.changeColCosts(1,&j,&c); reference.changeColCosts(1,&j,&c);
      compareSparse(kernel,reference,(tag+" cost edit").c_str());
      check(kernel.lastResult().route==LpSolveRoute::kSpecialised,tag+": cost edit answered by the engine");
      check(s.loads==loads && s.drops_all==drops,tag+": cost edit keeps the workspace");
      freshCompare(kernel,tag+" cost edit");
      check(kernel.setBasis(before)==LpReturn::kOk && reference.setBasis(before)==LpReturn::kOk,tag+": restore");
      compareSparse(kernel,reference,(tag+" restore across a cost edit").c_str());
      check(s.hit_tag+s.hit_same>hits || s.cold_restores>0,tag+": restore served by the route");
      freshCompare(kernel,tag+" restore across a cost edit");
    }
    std::vector<LpBasis> stack;
    bool event=false;
    for (int step=0;step<60;++step) {
      const int what=int(rng()%9);
      const LpIndex n=kernel.numCols(), mr=kernel.numRows();
      if (what==0) {
        const LpIndex j=LpIndex(rng()%n); const double lo=kernel.colLowerData()[j], up=(rng()%2) ? lo : 5;
        kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      } else if (what==1) {
        const LpIndex i=LpIndex(rng()%mr); const double lo=1+(rng()%3), up=(rng()%2) ? lo : kLpInf;
        kernel.changeRowBounds(1,&i,&lo,&up); reference.changeRowBounds(1,&i,&lo,&up);
      } else if (what==2) {
        // Costs of a few columns (the boxed columns keep the LP bounded,
        // free columns keep a zero cost).
        std::vector<LpIndex> idx; std::vector<double> c;
        for (int k=0;k<1+int(rng()%3);++k) {
          const LpIndex j=LpIndex(rng()%n);
          if (std::find(idx.begin(),idx.end(),j)!=idx.end()) continue;
          idx.push_back(j);
          const bool free_col=kernel.colLowerData()[j]<=-kLpInfiniteBound;
          c.push_back(free_col ? 0.0 : degenerate && rng()%2 ? 0.0 : 2*coef(rng));
        }
        kernel.changeColCosts(LpIndex(idx.size()),idx.data(),c.data());
        reference.changeColCosts(LpIndex(idx.size()),idx.data(),c.data());
      } else if (what==3) {
        std::vector<double> c(n);
        for (LpIndex j=0;j<n;++j)
          c[j]=kernel.colLowerData()[j]<=-kLpInfiniteBound ? 0.0 : kernel.colCostData()[j]+0.25*coef(rng);
        kernel.changeColCostsRange(0,n-1,c.data()); reference.changeColCostsRange(0,n-1,c.data());
      } else if (what==4) {
        // One or two columns: boxed at zero, boxed at a nonzero lower bound,
        // or free with a zero cost.
        const LpIndex k=1+LpIndex(rng()%2);
        std::vector<double> c, lo, up, val; std::vector<LpIndex> start, index;
        for (LpIndex a=0;a<k;++a) {
          start.push_back(LpIndex(index.size()));
          for (LpIndex i=0;i<mr;++i) if (rng()%2==0) { index.push_back(i); val.push_back(coef(rng)+(coef(rng)>0 ? 0.5 : -0.5)); }
          const int type=int(rng()%3);
          lo.push_back(type==0 ? 0.0 : type==1 ? 1.0 : -kLpInf);
          up.push_back(type==2 ? kLpInf : 4.0);
          c.push_back(type==2 ? 0.0 : degenerate && rng()%2 ? 0.0 : 2*coef(rng));
        }
        const LpIndex nnz=LpIndex(index.size());
        check(kernel.addCols(k,c.data(),lo.data(),up.data(),nnz,start.data(),index.data(),val.data())!=LpReturn::kError &&
              reference.addCols(k,c.data(),lo.data(),up.data(),nnz,start.data(),index.data(),val.data())!=LpReturn::kError,
              tag+": columns added");
        stack.clear(); event=true;
      } else if (what==5 && n>rows) {
        // Delete one or two columns, a basic one when there is one.
        std::vector<LpIndex> mask(n,0);
        LpIndex j=LpIndex(rng()%n);
        if (rng()%3!=0)
          for (LpIndex t=0;t<n;++t)
            if (kernel.colBasisStatus((j+t)%n)==LpBasisStatus::kBasic) { j=(j+t)%n; break; }
        mask[j]=1;
        if (rng()%3==0) mask[(j+1)%n]=1;
        std::vector<LpIndex> refmask=mask;
        if (rng()%2==0 && !mask[(j+1)%n]) {
          check(kernel.deleteColsRange(j,j)!=LpReturn::kError && reference.deleteColsRange(j,j)!=LpReturn::kError,
                tag+": column range deleted");
        } else {
          check(kernel.deleteColsMask(mask.data())!=LpReturn::kError &&
                reference.deleteColsMask(refmask.data())!=LpReturn::kError,tag+": columns deleted");
        }
        stack.clear(); event=true;
      } else if (what==6) {
        // A coefficient of a basic column half the time; zero removes it.
        const LpIndex i=LpIndex(rng()%mr);
        LpIndex j=LpIndex(rng()%n);
        if (rng()%2==0)
          for (LpIndex t=0;t<n;++t)
            if (kernel.colBasisStatus((j+t)%n)==LpBasisStatus::kBasic) { j=(j+t)%n; break; }
        const double v=rng()%6==0 ? 0.0 : coef(rng)+(coef(rng)>0 ? 0.5 : -0.5);
        check(kernel.changeCoefficient(i,j,v)!=LpReturn::kError && reference.changeCoefficient(i,j,v)!=LpReturn::kError,
              tag+": coefficient changed");
        stack.clear(); event=true;
      } else if (what==7 && !stack.empty()) {
        const LpBasis& b=stack[rng()%stack.size()];
        kernel.setBasis(b); reference.setBasis(b);
      } else {
        LpBasis b; kernel.getBasis(b); stack.push_back(b);
      }
      // Edits in a row: a third of the steps solve only after the next one.
      if (rng()%3==0 && step+1<60) continue;
      const double cutoff=(rng()%5==0) ? 3.0+(rng()%5) : kLpInf;
      const std::string label=tag+" step "+std::to_string(step);
      compareSparse(kernel,reference,label.c_str(),cutoff);
      if (cutoff==kLpInf) freshCompare(kernel,label);
      if (event) {
        ++after_event;
        if (kernel.lastResult().route==LpSolveRoute::kSpecialised) ++after_event_engine;
        event=false;
      }
    }
    const BeersLpNodeStats& s=kernel.nodeStats();
    check(s.drops_all==0,tag+": no edit dropped the workspace");
    total.cost_edit_batches+=s.cost_edit_batches;
    total.col_add_events+=s.col_add_events; total.col_delete_events+=s.col_delete_events;
    total.coef_events+=s.coef_events; total.col_repairs+=s.col_repairs; total.col_fills+=s.col_fills;
    total.cols_appended+=s.cols_appended; total.cols_deleted+=s.cols_deleted;
  }
  std::cout<<"edits: cost batches "<<total.cost_edit_batches<<", column adds "<<total.col_add_events
           <<" ("<<total.cols_appended<<" columns), deletes "<<total.col_delete_events<<" ("<<total.cols_deleted
           <<" columns, "<<total.col_repairs<<" repairs, "<<total.col_fills<<" fills), coefficients "
           <<total.coef_events<<"; solves after an event "<<after_event<<", engine "<<after_event_engine<<"\n";
  check(total.cost_edit_batches>0 && total.col_add_events>0 && total.col_delete_events>0 &&
        total.coef_events>0 && total.col_repairs>0,"edits: every edit kind reached the route");
  check(after_event_engine*10>=after_event*9,"edits: the engine answers the solves after column events");
}


// ---- Own bootstrap: engine starts without a native solve ----------------
// The check LPs of the in-tree solver's agreement test (their LP
// relaxations), read with the native reader.
bool readCheckLp(const std::string& name,LpModel& m) {
  Highs h; h.setOptionValue("output_flag",false);
  if (h.readModel(std::string(BEERS_CHECK_LP_DIR)+"/"+name+".mps")==HighsStatus::kError) return false;
  HighsLp lp=h.getLp(); lp.a_matrix_.ensureColwise();
  m=LpModel();
  m.num_col=lp.num_col_; m.num_row=lp.num_row_;
  m.sense=lp.sense_==ObjSense::kMaximize ? LpSense::kMaximize : LpSense::kMinimize;
  m.offset=lp.offset_;
  m.col_cost=lp.col_cost_; m.col_lower=lp.col_lower_; m.col_upper=lp.col_upper_;
  m.row_lower=lp.row_lower_; m.row_upper=lp.row_upper_;
  m.a_start.assign(lp.a_matrix_.start_.begin(),lp.a_matrix_.start_.end());
  m.a_index.assign(lp.a_matrix_.index_.begin(),lp.a_matrix_.index_.end());
  m.a_value=lp.a_matrix_.value_;
  return true;
}
// Same outcome as the native solver: status, and at Optimal the objective
// within 1e-6 relative and the reported residuals within the tolerances.
void checkAgainst(const LpSolveResult& a,const LpSolveResult& b,const std::string& l) {
  check(a.status==b.status,l+": status");
  if (a.status!=LpStatus::kOptimal) return;
  check(std::abs(a.objective-b.objective)<=1e-6*std::max(1.0,std::abs(b.objective)),l+": objective");
  check(a.max_primal_infeasibility<=1e-6 && a.max_dual_infeasibility<=1e-6,l+": residuals");
}
// The first hinted solve of a freshly loaded LP has no native basis: the
// engine starts from the slack basis and answers it on its own (no native
// solve, no seed); a decline comes back unanswered.
void firstSolveWithoutBasis() {
  const char* names[]={"adlittle","afiro","25fv47","e226","etamacro","israel",
      "klein1","perold","scrs8","shell","stair","standata","standmps","sctest",
      "refinery","forest6","greenbea","80bau3b","woodinfe","lseu","p0548","egout",
      "bell5","flugpl","gesa2","dcmulti","qap04"};
  int answered=0, declined=0;
  for (const char* name:names) {
    LpModel m;
    check(readCheckLp(name,m),std::string(name)+": read");
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    check(!kernel.basisValid(),std::string(name)+": no basis before the first solve");
    const auto a=solveWith(kernel,kLpInf), b=solveWith(reference,kLpInf);
    const BeersLpNodeStats& s=kernel.nodeStats();
    check(s.slack_starts==1 && s.native_starts==0,std::string(name)+": slack start");
    if (a.route==LpSolveRoute::kSpecialised) {
      checkAgainst(a,b,std::string("first solve ")+name);
      ++answered;
    } else {
      // No other simplex stands behind the engine: a decline is returned
      // unanswered.
      check(a.route==LpSolveRoute::kUnanswered && s.declined==1 &&
                a.status==LpStatus::kUnknown && a.call_status==LpReturn::kError &&
                !kernel.primalValuesValid(),
            std::string(name)+": a decline is returned unanswered");
      ++declined;
    }
  }
  std::cout<<"first solves without a basis: "<<answered<<" answered by the engine, "
           <<declined<<" declined"<<std::endl;
  check(answered>=24,"first solves without a basis: the engine answers almost all");
}
// A basis the engine's state produced reaches the solver object
// unrepaired, as statuses with exactly num_row basic variables, and the
// engine's factor repairs a singular one when the next solve installs it.
// A caller's inexact basis is repaired by the solver object, behind the
// composite as on its own (the control: the repair is live).
void singularBasisToEngine() {
  const LpModel m=smallModel();
  // Columns 2 and 3 are both e_2: basic together they are dependent.
  LpBasis singular;
  singular.valid=true; singular.exact=false;
  singular.col_status={LpBasisStatus::kLower,LpBasisStatus::kLower,
                       LpBasisStatus::kBasic,LpBasisStatus::kBasic};
  singular.row_status={LpBasisStatus::kBasic,LpBasisStatus::kBasic,
                       LpBasisStatus::kLower,LpBasisStatus::kLower};
  {
    BeersTestLp alone;
    LpSettings settings; settings.method=LpMethod::kDualSimplex;
    settings.presolve=LpToggle::kOff; settings.threads=LpThreads::kSerial;
    check(alone.configure(settings)!=LpReturn::kError && alone.loadModel(m)!=LpReturn::kError,
          "singular basis: standard load");
    check(alone.setBasis(singular)==LpReturn::kOk,"singular basis: standard set");
    LpBasis held; alone.getBasis(held);
    check(held.col_status!=singular.col_status || held.row_status!=singular.row_status,
          "singular basis: the solver object alone repairs it when it is set");
    BeersLpKernel kernel;
    setup(kernel,m,true);
    check(kernel.setBasis(singular)==LpReturn::kOk,"singular basis: composite set");
    LpBasis via; kernel.native().getBasis(via);
    check(via.col_status==held.col_status && via.row_status==held.row_status,
          "singular basis: a caller's inexact basis is repaired as on the solver object");
  }
  // A coefficient event on the basic columns of the engine's optimal basis
  // that makes two basic columns equal: the carried basis is singular.
  BeersLpKernel kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  checkAgainst(solve(kernel),solve(reference),"carried singular basis: first solve");
  check(kernel.colBasisStatus(0)==LpBasisStatus::kBasic &&
        kernel.colBasisStatus(1)==LpBasisStatus::kBasic,
        "carried singular basis: columns 0 and 1 basic at the optimum");
  LpBasis before; kernel.getBasis(before);
  // Column 1 becomes column 0: rows 1 and 3 take column 0's entries.
  check(kernel.changeCoefficient(1,1,1.0)!=LpReturn::kError &&
        reference.changeCoefficient(1,1,1.0)!=LpReturn::kError &&
        kernel.changeCoefficient(3,1,2.0)!=LpReturn::kError &&
        reference.changeCoefficient(3,1,2.0)!=LpReturn::kError,
        "carried singular basis: coefficients changed");
  check(kernel.nodeStats().coef_events==2,"carried singular basis: both events carried the basis");
  LpBasis held; kernel.native().getBasis(held);
  check(held.exact && held.col_status==before.col_status && held.row_status==before.row_status,
        "carried singular basis: the solver object holds the carried statuses unrepaired");
  const LpSolveResult a=solve(kernel), b=solve(reference);
  check(a.route==LpSolveRoute::kSpecialised,"carried singular basis: the engine answers from it");
  checkAgainst(a,b,"carried singular basis");
}
// A restart reloads the model (a structural reload drops the engine and the
// native basis): the next solve starts the engine from the slack basis.
void restartReload() {
  LpModel m;
  check(readCheckLp("afiro",m),"reload: read");
  BeersLpKernel kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  checkAgainst(solveWith(kernel,kLpInf),solveWith(reference,kLpInf),"reload: first solve");
  const LpBasis before=[&]{ LpBasis b; kernel.getBasis(b); return b; }();
  check(before.valid,"reload: basis after the first solve");
  for (int round=0;round<2;++round) {
    for (int j=0;j<m.num_col;j+=3) m.col_upper[j]=std::min(m.col_upper[j],500.0);
    check(kernel.loadModel(m)!=LpReturn::kError && reference.loadModel(m)!=LpReturn::kError,
          "reload: load");
    const int64_t slack=kernel.nodeStats().slack_starts, loads=kernel.nodeStats().loads;
    const auto a=solveWith(kernel,kLpInf), b=solveWith(reference,kLpInf);
    checkAgainst(a,b,"reload: solve after the reload");
    check(a.route==LpSolveRoute::kSpecialised,"reload: answered by the engine");
    check(kernel.nodeStats().slack_starts==slack+1 && kernel.nodeStats().loads==loads+1,
          "reload: a fresh workspace from the slack basis");
    const int col=1; const double lo=0, up=10;
    kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
    checkAgainst(solveWith(kernel,kLpInf),solveWith(reference,kLpInf),"reload: warm after the reload");
  }
}
// A decline is returned unanswered; the next request starts the engine
// from the basis the declined attempt reached (no seed solve and no
// agreement check) and the engine answers it.
void reseedAfterDecline() {
  // min -x0, x0 - x1 <= 1, x >= 0: unbounded.  The node route does not
  // answer unboundedness (no cost edits, no primal phase 2 on its LPs) and
  // declines.  Bounding x1 makes it a node LP.
  LpModel m;
  m.num_col=2; m.num_row=1; m.sense=LpSense::kMinimize; m.offset=0;
  m.col_cost={-1,0};
  m.col_lower={0,0}; m.col_upper={kLpInf,kLpInf};
  m.row_lower={-kLpInf}; m.row_upper={1};
  m.a_start={0,1,2}; m.a_index={0,0}; m.a_value={1,-1};
  BeersLpKernel kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  const BeersLpNodeStats& s=kernel.nodeStats();
  const auto a=solveWith(kernel,kLpInf), b=solveWith(reference,kLpInf);
  check(s.declined==1 && a.route==LpSolveRoute::kUnanswered,
        "reseed: the unbounded LP is declined");
  check(b.status==LpStatus::kUnbounded && a.status==LpStatus::kUnknown &&
            a.call_status==LpReturn::kError && !kernel.primalValuesValid() &&
            kernel.colValues().size()==size_t(m.num_col),
        "reseed: the decline is unanswered, no solution");
  const auto native_starts=s.native_starts, attempts=s.attempts;
  const int col=1; const double lo=0;
  double up=5;
  kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
  compareSparse(kernel,reference,"reseed: the next node");
  check(kernel.lastResult().route==LpSolveRoute::kSpecialised,"reseed: the next node is the engine's");
  check(s.native_starts==native_starts+1 && s.attempts==attempts+1 && s.post_decline_cold==1,
        "reseed: the engine starts from the reached basis");
  up=3;
  kernel.changeColBounds(1,&col,&lo,&up); reference.changeColBounds(1,&col,&lo,&up);
  compareSparse(kernel,reference,"reseed: warm after the restart");
  check(s.native_starts==native_starts+1 && kernel.lastResult().route==LpSolveRoute::kSpecialised,
        "reseed: warm, no further start");
}

// The engine's recovery chain on the node route: a node solve whose first
// attempt declines (forced through the engine's decline hook) is answered
// by the engine's restart from the basis it reached, or from the basis it
// started from, or by its standalone solve from that basis, with the native
// solver's outcome and without a decline or a native solve; only when all
// three decline does the route decline (the request is returned
// unanswered), and the next solve is the engine's again.
void recoveryChain() {
  LpModel m;
  check(readCheckLp("adlittle",m),"recovery: read");
  BeersLpKernel kernel,reference;
  setup(kernel,m,true); setup(reference,m,false);
  checkAgainst(solveWith(kernel,kLpInf),solveWith(reference,kLpInf),"recovery: first solve");
  const BeersLpNodeStats& s=kernel.nodeStats();
  beers::lp::DualSimplex* ds=kernel.nodeEngine();
  check(ds && ds->config().recoverDeclines,"recovery: the engine recovers");
  const int fresh=int(beers::lp::Recovery::kFreshBasis), entry=int(beers::lp::Recovery::kEntryBasis);
  const int reason=int(beers::lp::Decline::kPivotRejected);
  const int standalone=int(beers::lp::Recovery::kStandalone);
  int done[5]={0,0,0,0,0};
  // Nodes: halve the range of one column after the other below its value.
  for (int j=0;j<m.num_col && (done[1]<2 || done[2]<2 || done[3]<2 || done[4]<2);++j) {
    const double x=kernel.colValues()[j], lo=m.col_lower[j];
    if (!(lo>-kLpInf) || !(x>lo+1e-3)) continue;
    const double up=lo+0.5*(x-lo);
    kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
    const int attempts=1+(done[1]+done[2]+done[3]+done[4])%4;
    ds=kernel.nodeEngine();
    check(ds!=nullptr,"recovery: workspace");
    const beers::lp::Counters before=ds->counters();
    LpRouteCounts tally0; lpRouteTallyRead(tally0);
    const int64_t declined=s.declined, accepted=s.accepted;
    ds->testDeclineReason=beers::lp::Decline::kPivotRejected;
    ds->testDeclineAttempts=attempts;
    const auto a=solveWith(kernel,kLpInf), b=solveWith(reference,kLpInf);
    const int left=ds->testDeclineAttempts;
    ds->testDeclineAttempts=0;
    const std::string l="recovery: column "+std::to_string(j)+" attempts "+std::to_string(attempts);
    if (a.route!=LpSolveRoute::kUnanswered) checkAgainst(a,b,l);
    if (left==attempts) continue;  // answered without a pivot
    check(left==0,l+": every armed attempt declined");
    const beers::lp::Counters& c=ds->counters();
    LpRouteCounts tally1; lpRouteTallyRead(tally1);
    check(c.recoveryTried[fresh][reason]==before.recoveryTried[fresh][reason]+1,l+": fresh basis tried");
    if (attempts==1) {
      check(a.route==LpSolveRoute::kSpecialised && s.declined==declined && s.accepted==accepted+1,
            l+": answered by the engine");
      check(c.recoveryAnswered[fresh][reason]==before.recoveryAnswered[fresh][reason]+1 &&
            c.recoveryTried[entry][reason]==before.recoveryTried[entry][reason],l+": by the fresh basis");
      check(tally1.recovered_fresh==tally0.recovered_fresh+1 && tally1.recovered_entry==tally0.recovered_entry &&
            tally1.recovered_standalone==tally0.recovered_standalone,l+": tally");
    } else if (attempts==2) {
      check(a.route==LpSolveRoute::kSpecialised && s.declined==declined && s.accepted==accepted+1,
            l+": answered by the engine");
      check(c.recoveryAnswered[fresh][reason]==before.recoveryAnswered[fresh][reason] &&
            c.recoveryAnswered[entry][reason]==before.recoveryAnswered[entry][reason]+1,l+": by the entry basis");
      check(tally1.recovered_entry==tally0.recovered_entry+1 && tally1.recovered_fresh==tally0.recovered_fresh &&
            tally1.recovered_standalone==tally0.recovered_standalone,l+": tally");
    } else if (attempts==3) {
      check(a.route==LpSolveRoute::kSpecialised && s.declined==declined && s.accepted==accepted+1,
            l+": answered by the engine");
      check(c.recoveryAnswered[fresh][reason]==before.recoveryAnswered[fresh][reason] &&
            c.recoveryAnswered[entry][reason]==before.recoveryAnswered[entry][reason] &&
            c.recoveryAnswered[standalone][reason]==before.recoveryAnswered[standalone][reason]+1,
            l+": by the standalone solve");
      check(tally1.recovered_standalone==tally0.recovered_standalone+1 &&
            tally1.recovered_entry==tally0.recovered_entry && tally1.recovered_fresh==tally0.recovered_fresh,
            l+": tally");
    } else {
      check(a.route==LpSolveRoute::kUnanswered && s.declined==declined+1 &&
            s.unreliable[reason]>0 && a.status==LpStatus::kUnknown,l+": declined, unanswered");
      check(c.recoveryTried[entry][reason]==before.recoveryTried[entry][reason]+1 &&
            c.recoveryAnswered[fresh][reason]==before.recoveryAnswered[fresh][reason] &&
            c.recoveryAnswered[entry][reason]==before.recoveryAnswered[entry][reason] &&
            c.recoveryTried[standalone][reason]==before.recoveryTried[standalone][reason]+1 &&
            c.recoveryAnswered[standalone][reason]==before.recoveryAnswered[standalone][reason],
            l+": every step declined");
      check(tally1.recovered_fresh==tally0.recovered_fresh && tally1.recovered_entry==tally0.recovered_entry &&
            tally1.recovered_standalone==tally0.recovered_standalone,l+": tally");
      // The same node again: the engine answers it from the basis the
      // declined attempt reached.
      const auto c=solveWith(kernel,kLpInf);
      check(c.route==LpSolveRoute::kSpecialised,l+": the next solve is the engine's");
      checkAgainst(c,b,l+": next solve");
    }
    ++done[attempts];
  }
  std::cout<<"recovery chain on the node route: "<<done[1]<<" by the fresh basis, "<<done[2]
           <<" by the entry basis, "<<done[3]<<" by the standalone solve, "<<done[4]<<" declined"<<std::endl;
  check(done[1]>=2 && done[2]>=2 && done[3]>=2 && done[4]>=2,"recovery: every outcome reached");
}

// A primal tolerance tightened for one solve and restored (the rejected-leaf
// retry of the tree search): the workspace, its kept starts and the state
// of the last solve stay; the tightened solve is answered by the engine
// with a point feasible at the tight tolerance; and the answer is still the
// one read after the tolerance is restored.  A dual tolerance change leaves
// the answer of the last solve readable too (node route and cleanup lane);
// the engines are dropped by the next solve, edit or basis change, and the
// next solve reloads them at the new tolerance.
void tightenedSolve() {
  const auto setPrimal=[](BeersLpKernel& b,double tol) {
    LpSettings s; s.primal_feasibility_tolerance=tol;
    check(b.configure(s)!=LpReturn::kError,"tightened: configure");
  };
  const auto primalResidual=[](const BeersLpKernel& b,const LpModel& m) {
    const std::vector<double>& x=b.colValues();
    double worst=0;
    for (int j=0;j<m.num_col;++j)
      worst=std::max(worst,std::max(b.colLowerData()[j]-x[j],x[j]-b.colUpperData()[j]));
    std::vector<double> act(m.num_row,0.0);
    for (int j=0;j<m.num_col;++j)
      for (int k=m.a_start[j];k<m.a_start[j+1];++k) act[m.a_index[k]]+=m.a_value[k]*x[j];
    for (int i=0;i<m.num_row;++i)
      worst=std::max(worst,std::max(m.row_lower[i]-act[i],act[i]-m.row_upper[i]));
    return worst;
  };
  const auto setDual=[](BeersLpKernel& b,double tol) {
    LpSettings s; s.dual_feasibility_tolerance=tol;
    check(b.configure(s)!=LpReturn::kError,"tightened: dual configure");
  };
  // What a caller reads of the last solve.
  struct Answer {
    std::vector<double> x,dj,act,y; double objective=0; LpBasis basis; LpSolveResult state;
    bool primal=false, dual=false;
    bool operator==(const Answer& o) const {
      return x==o.x && dj==o.dj && act==o.act && y==o.y && objective==o.objective &&
             basis.valid==o.basis.valid && basis.col_status==o.basis.col_status &&
             basis.row_status==o.basis.row_status && state.status==o.state.status &&
             state.objective==o.state.objective && state.simplex_iterations==o.state.simplex_iterations &&
             primal==o.primal && dual==o.dual;
    }
  };
  const auto read=[](const BeersLpKernel& b,bool duals) {
    Answer a;
    a.x=b.colValues(); a.objective=b.objectiveValue();
    if (duals) { a.dj=b.colDuals(); a.act=b.rowValues(); a.y=b.rowDuals(); a.dual=b.dualValuesValid(); }
    a.primal=b.primalValuesValid();
    check((b.getBasis(a.basis), true),"tightened: basis read");
    check(b.currentSolveState(a.state)!=LpReturn::kError,"tightened: state read");
    return a;
  };
  const double loose=1e-6, tight=1e-9;
  // 1. A point the loose tolerance accepts and the tight one does not:
  //    min x + 2 y, x + y >= 3; x basic at 3, then its upper bound 3 - 5e-7.
  {
    LpModel m; m.num_col=2; m.num_row=1; m.sense=LpSense::kMinimize;
    m.col_cost={1,2}; m.col_lower={0,0}; m.col_upper={10,10};
    m.row_lower={3}; m.row_upper={kLpInf};
    m.a_start={0,1,2}; m.a_index={0,0}; m.a_value={1,1};
    BeersLpKernel kernel;
    setup(kernel,m,true); setPrimal(kernel,loose);
    auto r=solveWith(kernel,kLpInf);
    check(r.route==LpSolveRoute::kSpecialised && r.status==LpStatus::kOptimal,"tightened: base solve by the engine");
    const int col=0; const double lo=0, up=3-5e-7;
    kernel.changeColBounds(1,&col,&lo,&up);
    r=solveWith(kernel,kLpInf);
    check(r.route==LpSolveRoute::kSpecialised && r.status==LpStatus::kOptimal && r.simplex_iterations==0 &&
          kernel.colValues()[0]==3.0,"tightened: the loose tolerance accepts the point");
    const BeersLpNodeStats& s=kernel.nodeStats();
    const int64_t loads=s.loads, drops=s.drops_all, cold=s.cold;
    setPrimal(kernel,tight);
    check(kernel.colValues()[0]==3.0 && kernel.primalValuesValid(),"tightened: the last answer stays readable");
    r=solveWith(kernel,kLpInf);
    check(r.route==LpSolveRoute::kSpecialised && r.status==LpStatus::kOptimal && r.simplex_iterations>=1,
          "tightened: the engine pivots at the tight tolerance");
    const std::vector<double> answer=kernel.colValues();
    check(primalResidual(kernel,m)<=tight,"tightened: feasible at the tight tolerance");
    check(std::abs(r.objective-(3+5e-7))<=1e-9,"tightened: objective");
    setPrimal(kernel,loose);
    check(kernel.colValues()==answer && kernel.primalValuesValid() && kernel.objectiveValue()==r.objective,
          "tightened: the answer survives the restored tolerance");
    r=solveWith(kernel,kLpInf);
    check(r.route==LpSolveRoute::kSpecialised && r.status==LpStatus::kOptimal && r.simplex_iterations==0 &&
          kernel.colValues()==answer,"tightened: the next loose solve continues from it");
    check(s.loads==loads && s.drops_all==drops && s.cold==cold,"tightened: no workspace drop, load or cold start");
    // A dual tolerance change: the engine's answer stays the one read (the
    // solver object never solved this LP), also through the reads of the
    // factorization; the next solve drops and reloads the engines.
    const Answer before=read(kernel,true);
    check(before.primal && before.dual && before.basis.valid && before.state.status==LpStatus::kOptimal &&
          before.x==answer,"tightened: the engine's answer before the dual tolerance change");
    setDual(kernel,1e-8);
    check(read(kernel,true)==before,"tightened: the answer survives a dual tolerance change");
    std::vector<double> inverse(m.num_row); LpSparseVector column;
    check(kernel.hasFactorization() && kernel.basisInverseRowDense(0,inverse.data())==LpReturn::kOk &&
          kernel.tableauColumn(1,column)==LpReturn::kOk,"tightened: factorization reads after the change");
    check(read(kernel,true)==before && s.drops_all==drops && s.loads==loads,
          "tightened: reads do not drop the workspace");
    r=solveWith(kernel,kLpInf);
    check(s.drops_all==drops+1 && s.loads==loads+1,"tightened: the next solve drops and reloads the workspace");
    check(r.route==LpSolveRoute::kSpecialised && r.status==LpStatus::kOptimal &&
          std::abs(r.objective-(3+5e-7))<=1e-9 && primalResidual(kernel,m)<=loose &&
          r.max_dual_infeasibility<=1e-8 && kernel.dualFeasibilityTolerance()==1e-8,
          "tightened: solved at the new dual tolerance");
    // An edit or a basis change before the next solve drops them as well.
    const Answer second=read(kernel,true);
    setDual(kernel,1e-7);
    check(read(kernel,true)==second && s.drops_all==drops+1,"tightened: second dual tolerance change");
    kernel.changeColBounds(1,&col,&lo,&up);
    check(s.drops_all==drops+2,"tightened: an edit drops the stale workspace");
    r=solveWith(kernel,kLpInf);
    check(r.route==LpSolveRoute::kSpecialised && r.status==LpStatus::kOptimal && s.loads==loads+2,
          "tightened: reloaded after the edit");
    LpBasis basis; kernel.getBasis(basis);
    setDual(kernel,1e-8);
    check(kernel.setBasis(basis)!=LpReturn::kError && s.drops_all==drops+3,
          "tightened: a basis change drops the stale workspace");
    r=solveWith(kernel,kLpInf);
    check(r.route==LpSolveRoute::kSpecialised && r.status==LpStatus::kOptimal && s.loads==loads+3 &&
          std::abs(r.objective-(3+5e-7))<=1e-9,"tightened: reloaded after the basis change");
  }
  // 1b. An answer the cleanup lane holds (the LP of cleanupStartVertex; the
  //     solver object has the start basis and no solution): it survives
  //     a change of either tolerance, and the next lane solve starts cold
  //     on a reloaded engine.
  for (int which=0;which<2;++which) {
    BeersLpKernel b;
    b.enableNodeLp(true); b.enableCleanup(true);
    LpSettings settings; settings.method=LpMethod::kDualSimplex;
    settings.presolve=LpToggle::kOff; settings.threads=LpThreads::kSerial;
    check(b.configure(settings)!=LpReturn::kError,"tightened lane: configure");
    LpModel m; m.num_col=4; m.num_row=2;
    m.col_cost={1,1,0,0}; m.col_lower={0,0,0,0}; m.col_upper={kLpInf,kLpInf,5,kLpInf};
    m.row_lower={1-1e-6,-1e-6}; m.row_upper={1+1e-6,1e-6};
    m.a_start={0,1,3,4,5}; m.a_index={0,0,1,0,1}; m.a_value={1,1,1,-1,-1};
    check(b.loadModel(m)!=LpReturn::kError,"tightened lane: load");
    LpBasis basis; basis.valid=true; basis.exact=true;
    basis.col_status={LpBasisStatus::kLower,LpBasisStatus::kBasic,LpBasisStatus::kLower,LpBasisStatus::kBasic};
    basis.row_status={LpBasisStatus::kLower,LpBasisStatus::kLower};
    check(b.setBasis(basis)!=LpReturn::kError,"tightened lane: basis");
    const auto run=[&b]() {
      LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
      r.hints=kLpHintBilevelCleanup;
      LpSolveResult result;
      check(b.solve(r,result)!=LpReturn::kError,"tightened lane: solve");
      return result;
    };
    const BeersLpCleanupStats& s=b.cleanupStats();
    LpSolveResult r=run();
    check(r.status==LpStatus::kOptimal && s.answered==1 && s.cold==1,"tightened lane: answered by the lane");
    r=run();
    check(r.status==LpStatus::kOptimal && s.answered==2 && s.cold==1 && s.warm==1,
          "tightened lane: the lane continues warm");
    const Answer before=read(b,false);
    check(before.primal && before.basis.valid && before.state.status==LpStatus::kOptimal &&
          before.x.size()==4 && std::fabs(before.x[1]-1)<=2e-6,"tightened lane: the lane's answer");
    const beers::lp::DualSimplex* engine=b.cleanupEngine();
    if (which==0) setDual(b,1e-8); else setPrimal(b,1e-8);
    check(read(b,false)==before && b.cleanupEngine()==engine,
          which==0 ? "tightened lane: the answer survives a dual tolerance change"
                   : "tightened lane: the answer survives a primal tolerance change");
    r=run();
    check(r.status==LpStatus::kOptimal && s.answered==3 && s.cold==2 && s.warm==1 &&
          std::fabs(r.objective-1)<=2e-6,"tightened lane: the next solve starts cold at the new tolerance");
  }
  // 2. Tree sequences with a tightened re-solve at every third node,
  //    against the object's own solve under the same tolerances; kept starts
  //    taken under one tolerance are restored under the other.
  std::mt19937 rng(20261122);
  int64_t tightened=0, pivoted=0;
  for (int instance=0;instance<8;++instance) {
    const int rows=5+instance%4, cols=2*rows+instance%3;
    const LpModel m=boxedModel(rng,rows,cols);
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    setPrimal(kernel,loose); setPrimal(reference,loose);
    compareSparse(kernel,reference,"tightened root",kLpInf,kLpHintMipTree);
    const BeersLpNodeStats& s=kernel.nodeStats();
    const int64_t loads=s.loads, drops=s.drops_all;
    LpBasis kept; bool have=false;
    for (int node=0;node<24;++node) {
      const int j=int(rng()%cols);
      double lo=0, up=m.col_upper[j];
      if (rng()%2) up=std::floor(up/2); else lo=std::ceil(up/2);
      kernel.changeColBounds(1,&j,&lo,&up); reference.changeColBounds(1,&j,&lo,&up);
      compareSparse(kernel,reference,"tightened node",kLpInf,kLpHintMipTree);
      const bool optimal=kernel.lastResult().status==LpStatus::kOptimal;
      if (optimal && node%3==0) {
        setPrimal(kernel,tight); setPrimal(reference,tight);
        const auto a=solveWith(kernel,kLpInf,kLpCountInf,kLpHintMipTree);
        const auto b=solveWith(reference,kLpInf,kLpCountInf,kLpHintMipTree);
        check(a.status==b.status,"tightened node: status of the tight solve");
        if (a.status==LpStatus::kOptimal) {
          check(std::abs(a.objective-b.objective)<=1e-7*std::max(1.0,std::abs(b.objective)),
                "tightened node: objective of the tight solve");
          check(a.route!=LpSolveRoute::kSpecialised || primalResidual(kernel,m)<=10*tight,
                "tightened node: feasible at the tight tolerance");
        }
        ++tightened; if (a.simplex_iterations>0) ++pivoted;
        const std::vector<double> answer=kernel.colValues();
        if (node%2==0) { kernel.getBasis(kept); have=kept.valid; }
        setPrimal(kernel,loose); setPrimal(reference,loose);
        check(kernel.colValues()==answer,"tightened node: the answer survives the restored tolerance");
      } else if (optimal && node%3==1) {
        kernel.getBasis(kept); have=kept.valid;
      } else if (have && node%3==2) {
        // Back to a kept start (taken under either tolerance).
        check(kernel.setBasis(kept)!=LpReturn::kError,"tightened node: kept start");
      }
      if (!optimal) {
        for (int c=0;c<cols;++c) {
          const double l=0, u=m.col_upper[c];
          kernel.changeColBounds(1,&c,&l,&u); reference.changeColBounds(1,&c,&l,&u);
        }
        have=false;
      }
    }
    check(s.loads==loads && s.drops_all==drops,"tightened node: the workspace is never dropped");
  }
  check(tightened>=20,"tightened node: tight solves ran");
  std::cout<<"tightened solves: "<<tightened<<", "<<pivoted<<" with pivots"<<std::endl;
}

// ---- The dive route (kLpHintDive): node LPs of heuristic searches on LP copies ----

BeersTestLp& routedCopy(std::unique_ptr<BeersTestLp>& copy) {
  // A clone is a plain BeersTestLp (not a BeersLpKernel): its routes are
  // read through nodeStatsOf.
  check(routesOf(copy.get())!=nullptr,"dive: a clone of a routed LP has routes");
  return *copy;
}
LpSolveResult diveSolve(BeersTestLp& b,uint32_t base,double work_limit=kLpInf,double work_deadline=kLpInf) {
  LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
  r.hints=base|kLpHintDive; r.work_limit=work_limit; r.work_deadline=work_deadline;
  LpSolveResult result;
  check(b.solve(r,result)!=LpReturn::kError || result.route==LpSolveRoute::kUnanswered,"dive: solve call");
  return result;
}
// A dive on a copy: fixings of random columns at a box end, a solve after
// each; the trace of statuses, objectives and iterations.
struct DiveTrace {
  std::vector<int> status; std::vector<double> objective; std::vector<LpCount> iterations;
  bool operator==(const DiveTrace& o) const {
    return status==o.status && objective==o.objective && iterations==o.iterations;
  }
};
DiveTrace runDive(BeersTestLp& lp,const LpModel& m,uint32_t seed,uint32_t base,int nodes,double work_limit=kLpInf) {
  std::mt19937 rng(seed);
  DiveTrace t;
  for (int node=0;node<nodes;++node) {
    const int j=int(rng()%m.num_col);
    const double v=(rng()%2) ? m.col_upper[j] : 0.0;
    lp.changeColBounds(1,&j,&v,&v);
    const LpSolveResult r=diveSolve(lp,base,work_limit);
    t.status.push_back(int(r.status)); t.iterations.push_back(r.simplex_iterations);
    t.objective.push_back(r.status==LpStatus::kOptimal ? r.objective : 0.0);
    if (r.status!=LpStatus::kOptimal) {
      // Backtrack: the root box again.
      for (int c=0;c<m.num_col;++c) { const double l=0, u=m.col_upper[c]; lp.changeColBounds(1,&c,&l,&u); }
    }
  }
  return t;
}

// Dive solves on copies agree with the object's own solve, are tallied as
// dives, and take the table of their model from the slot they share with
// their source, unless the model changed in between.
void diveRoute() {
  std::mt19937 rng(20261122);
  lpRouteTallyReset();
  for (int instance=0;instance<8;++instance) {
    const int rows=5+instance%5, cols=2*rows+3+instance%4;
    const LpModel m=boxedModel(rng,rows,cols);
    const uint32_t base=(instance%2) ? kLpHintMipTree : kLpHintBilevelPairTree;
    const std::string tag="dive "+std::to_string(instance);
    BeersLpKernel kernel,reference;
    setup(kernel,m,true); setup(reference,m,false);
    compareSparse(kernel,reference,(tag+" root").c_str(),kLpInf,kLpHintNone);
    // No workspace on the source yet: the first copy loads the model and
    // fills the slot, the second copy takes the table.
    std::unique_ptr<BeersTestLp> c1=kernel.clone(), c2=kernel.clone(), r1=reference.clone();
    BeersTestLp& k1=routedCopy(c1); BeersTestLp& k2=routedCopy(c2);
    for (int node=0;node<12;++node) {
      const int j=int(rng()%cols);
      const double v=(rng()%2) ? m.col_upper[j] : 0.0;
      k1.changeColBounds(1,&j,&v,&v); k2.changeColBounds(1,&j,&v,&v); r1->changeColBounds(1,&j,&v,&v);
      const LpSolveResult a=diveSolve(k1,base), b=diveSolve(k2,base), n=diveSolve(*r1,base);
      check(a.route==LpSolveRoute::kSpecialised && b.route==LpSolveRoute::kSpecialised,tag+": answered by the engine");
      check(a.status==b.status && a.simplex_iterations==b.simplex_iterations &&
            (a.status!=LpStatus::kOptimal || a.objective==b.objective),
            tag+": a copy on the shared table solves as a copy that loaded the model");
      check((a.status==LpStatus::kOptimal)==(n.status==LpStatus::kOptimal),tag+": status against the object's own solve");
      if (a.status==LpStatus::kOptimal)
        check(std::abs(a.objective-n.objective)<1e-7*(1+std::abs(n.objective)),tag+": objective against the object's own solve");
      else
        for (int c=0;c<cols;++c) {
          const double l=0, u=m.col_upper[c];
          k1.changeColBounds(1,&c,&l,&u); k2.changeColBounds(1,&c,&l,&u); r1->changeColBounds(1,&c,&l,&u);
        }
    }
    check(nodeStatsOf(k1).loads==1 && nodeStatsOf(k1).shared_loads==0,tag+": the first copy loads the model");
    check(nodeStatsOf(k2).loads==1 && nodeStatsOf(k2).shared_loads==1,tag+": the second copy takes the shared table");
    check(nodeStatsOf(k1).dive_solves==12 && nodeStatsOf(k1).dive_accepted==nodeStatsOf(k1).dive_shaped &&
          nodeStatsOf(k1).dive_declined==0,tag+": every dive solve answered");
    // The source loads its workspace on the same table (a tree node), and a
    // later copy takes it from the source.
    compareSparse(kernel,reference,(tag+" source node").c_str(),kLpInf,base);
    check(kernel.nodeStats().loads==1 && kernel.nodeStats().shared_loads==1,tag+": the source takes the copies' table");
    // A cost edit on a copy before its first solve: the table's costs are
    // not the copy's, so it loads its own model.
    {
      std::unique_ptr<BeersTestLp> c3=kernel.clone(), r3=reference.clone();
      BeersTestLp& k3=routedCopy(c3);
      const int j=0; const double cost=m.col_cost[0]+3.0;
      k3.changeColCosts(1,&j,&cost); r3->changeColCosts(1,&j,&cost);
      const LpSolveResult a=diveSolve(k3,base), n=diveSolve(*r3,base);
      check(nodeStatsOf(k3).loads==1 && nodeStatsOf(k3).shared_loads==0,tag+": a copy with edited costs loads its model");
      check(a.status==n.status && (a.status!=LpStatus::kOptimal ||
            std::abs(a.objective-n.objective)<1e-7*(1+std::abs(n.objective))),tag+": edited costs: objective");
    }
    // A cut row on the source: its table is rebuilt in place and no longer
    // offered; a copy made afterwards holds the row and loads its model.
    {
      const LpIndex start=0, idx[2]={0,1};
      const double val[2]={1,1}, clo=-kLpInf, cup=1;
      check(kernel.addRows(1,&clo,&cup,2,&start,idx,val)==LpReturn::kOk &&
            reference.addRows(1,&clo,&cup,2,&start,idx,val)==LpReturn::kOk,tag+": cut row added");
      compareSparse(kernel,reference,(tag+" source after the cut").c_str(),kLpInf,base);
      check(kernel.nodeStats().drops_row_add==0,tag+": the source took the row in place");
      std::unique_ptr<BeersTestLp> c4=kernel.clone(), c5=kernel.clone(), r4=reference.clone();
      BeersTestLp& k4=routedCopy(c4); BeersTestLp& k5=routedCopy(c5);
      const LpSolveResult a=diveSolve(k4,base), b=diveSolve(k5,base), n=diveSolve(*r4,base);
      check(k4.numRows()==rows+1 && nodeStatsOf(k4).shared_loads==0,tag+": a copy after the row event loads its model");
      check(nodeStatsOf(k5).shared_loads==1,tag+": ... and offers its table to the next copy");
      check(a.status==n.status && b.status==n.status && (a.status!=LpStatus::kOptimal ||
            (std::abs(a.objective-n.objective)<1e-7*(1+std::abs(n.objective)) && a.objective==b.objective)),
            tag+": copies after the row event: objective");
    }
  }
  LpRouteCounts tally; lpRouteTallyRead(tally);
  const LpRouteClassCounts& rc=tally.cls[int(LpRouteClass::kDive)];
  check(rc.offered>0 && rc.answered==rc.offered,"dive: the tally's dive row counts the dive solves");
  check(std::string(lpRouteClassName(LpRouteClass::kDive))=="dive","dive: class name");
  BeersLpKernel kernel;
  setup(kernel,smallModel(),true);
  check(kernel.routesHints(kLpHintDive),"dive: routed with the engine on");
  kernel.enableNodeLp(false);
  check(!kernel.routesHints(kLpHintDive),"dive: not routed with the engine off");
}

// A work limit or deadline on a cleanup-lane request binds: the lane
// answers with the work-limit status (no standard solve), the charged work
// stays within 1.1 times the limit, the basis is valid, and the next lane
// solve continues warm to the optimum of the unlimited solve.
void cleanupWorkCap() {
  std::mt19937 rng(515151);
  int bound=0;
  for (int instance=0;instance<6;++instance) {
    const int rows=60+10*instance, cols=3*rows;
    const LpModel m=boxedModel(rng,rows,cols);
    const std::string tag="cleanup work cap "+std::to_string(instance);
    auto request=[](double limit,double deadline) {
      LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff;
      r.hints=kLpHintBilevelCleanup; r.work_limit=limit; r.work_deadline=deadline;
      return r;
    };
    // Three lanes at the same optimum, then the same bound edits on each.
    BeersLpKernel lanes[3];
    for (BeersLpKernel& b : lanes) {
      b.enableCleanup(true);
      setup(b,m,true);
      LpSolveResult first;
      check(b.solve(request(kLpInf,kLpInf),first)!=LpReturn::kError && first.status==LpStatus::kOptimal &&
            first.route==LpSolveRoute::kSpecialised,tag+": first lane solve");
      for (int j=0;j<cols;j+=3) { const double v=m.col_upper[j]; b.changeColBounds(1,&j,&v,&v); }
    }
    BeersLpKernel &free=lanes[0], &limited=lanes[1], &deadline=lanes[2];
    LpSolveResult whole;
    check(free.solve(request(kLpInf,kLpInf),whole)!=LpReturn::kError && whole.route==LpSolveRoute::kSpecialised,
          tag+": answered by the lane");
    if (whole.status!=LpStatus::kOptimal || whole.simplex_iterations<40 || whole.work<=0) continue;
    ++bound;
    const double cap=whole.work/3;
    LpSolveResult a;
    check(limited.solve(request(cap,kLpInf),a)!=LpReturn::kError && a.route==LpSolveRoute::kSpecialised,
          tag+": the limited solve is answered by the lane");
    check(a.status==LpStatus::kWorkLimit,tag+": a limit that binds ends at the work-limit status, got "+
          lpStatusToString(a.status));
    check(a.work>0 && a.work<=1.1*cap,tag+": charged work "+std::to_string(a.work)+" within 1.1 x the limit "+
          std::to_string(cap));
    check(a.simplex_iterations>0 && a.simplex_iterations<whole.simplex_iterations,tag+": the limited solve stops early");
    LpBasis stopped;
    check(a.basis_valid && (limited.getBasis(stopped), true) && stopped.valid,
          tag+": basis valid at the work limit");
    const double effort0=deadline.effort();
    LpSolveResult d;
    check(deadline.solve(request(kLpInf,effort0+cap),d)!=LpReturn::kError && d.status==LpStatus::kWorkLimit &&
          deadline.effort()-effort0<=1.1*cap,tag+": a deadline binds the same way");
    check(d.simplex_iterations==a.simplex_iterations,tag+": limit and deadline stop at the same iteration");
    // A deadline already passed: a work stop without a pivot.
    LpSolveResult p;
    check(deadline.solve(request(kLpInf,deadline.effort()),p)!=LpReturn::kError && p.status==LpStatus::kWorkLimit &&
          p.simplex_iterations==0,tag+": no work left, no pivot");
    // The next lane solve continues to the optimum of the unlimited one.
    LpSolveResult rest;
    check(limited.solve(request(kLpInf,kLpInf),rest)!=LpReturn::kError && rest.status==LpStatus::kOptimal &&
          std::abs(rest.objective-whole.objective)<1e-7*(1+std::abs(whole.objective)),tag+": continued to the optimum");
    check(a.simplex_iterations+rest.simplex_iterations<=whole.simplex_iterations+5,tag+": the continuation is warm");
    const BeersLpCleanupStats& s=limited.cleanupStats();
    check(s.work_limited==1 && s.work_stops==1 && s.work_charged<=1.1*s.work_allowed && s.unanswered==0 &&
          s.not_shaped==0 && s.answered==s.solves,tag+": work-limited lane solves counted, none left to the object's own solve");
    const BeersLpCleanupStats& sd=deadline.cleanupStats();
    check(sd.work_limited==2 && sd.work_stops==2 && sd.no_work==1 && sd.unanswered==0,tag+": deadline solves counted");
  }
  check(bound>=3,"cleanup work cap: limits bound on at least three models");
  std::cout<<"cleanup work cap: "<<bound<<" models with a binding limit"<<std::endl;
}

// A long solve stays on the cleanup lane.  A cold λ-cleanup or face request
// that needs more than the 1000 iterations after which the lane counts a
// cold solve as long is answered by the lane's engine (no standard solve),
// which switches to exact weights at that count, with the standard
// solver's optimum; the caller's iteration limit still binds, as the
// lane's own answer, and the next lane solve continues warm to the optimum.
void cleanupLongSolve() {
  std::mt19937 rng(20261122);
  const LpModel m=boxedModel(rng,560,1900);
  BeersLpKernel reference;
  setup(reference,m,false);
  LpSolveRequest plain; plain.method=LpMethod::kDualSimplex; plain.presolve=LpToggle::kOff;
  LpSolveResult ref;
  check(reference.solve(plain,ref)!=LpReturn::kError && ref.status==LpStatus::kOptimal,"long lane solve: reference");
  for (int face=0;face<2;++face) {
    const std::string tag=face ? "long face solve" : "long cleanup solve";
    auto request=[&](LpCount limit) {
      LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff; r.start=LpStart::kCold;
      r.hints=kLpHintBilevelCleanup|(face ? uint32_t(kLpHintFaceLp) : 0u); r.iteration_limit=limit;
      return r;
    };
    BeersLpKernel whole,limited;
    for (BeersLpKernel* b : {&whole,&limited}) { b->enableCleanup(true); setup(*b,m,true); }
    LpSolveResult a;
    check(whole.solve(request(kLpCountInf),a)!=LpReturn::kError && a.route==LpSolveRoute::kSpecialised,
          tag+": answered by the lane");
    check(a.status==LpStatus::kOptimal && std::abs(a.objective-ref.objective)<1e-7*(1+std::abs(ref.objective)),
          tag+": the solver object's optimum, "+lpStatusToString(a.status));
    check(a.simplex_iterations>1000,tag+": more than 1000 iterations (vacuous otherwise), "+
          std::to_string((long long)a.simplex_iterations));
    const BeersLpCleanupStats& s=whole.cleanupStats();
    check(s.unanswered==0 && s.answered==s.solves && s.long_solves==1,tag+": no standard solve, one long solve");
    check(whole.cleanupEngine() && whole.cleanupEngine()->counters().exactWeightSwitches==1,
          tag+": exact weights from the long-solve count on");
    // The caller's limit, above the long-solve count: the lane's own answer.
    LpSolveResult cut;
    const LpCount limit=1000+(a.simplex_iterations-1000)/2;
    check(limited.solve(request(limit),cut)!=LpReturn::kError && cut.route==LpSolveRoute::kSpecialised &&
          cut.status==LpStatus::kIterationLimit && cut.simplex_iterations==limit,
          tag+": the caller's iteration limit binds on the lane, "+lpStatusToString(cut.status));
    LpSolveRequest warm=request(kLpCountInf); warm.start=LpStart::kWarm;
    LpSolveResult rest;
    check(limited.solve(warm,rest)!=LpReturn::kError && rest.route==LpSolveRoute::kSpecialised &&
          rest.status==LpStatus::kOptimal && std::abs(rest.objective-ref.objective)<1e-7*(1+std::abs(ref.objective)),
          tag+": continued warm to the optimum");
    check(limited.cleanupStats().unanswered==0,tag+": no standard solve after the limit");
  }
}

// A work limit or deadline on a dive request binds: the engine answers
// with the work-limit status, the charged work stays within 1.1 times the
// limit, the basis is valid, and the solve continues to the optimum.
void diveWorkCap() {
  std::mt19937 rng(424242);
  int bound=0;
  for (int instance=0;instance<6;++instance) {
    const int rows=60+10*instance, cols=3*rows;
    const LpModel m=boxedModel(rng,rows,cols);
    const uint32_t base=(instance%2) ? kLpHintMipTree : kLpHintBilevelPairTree;
    const std::string tag="dive work cap "+std::to_string(instance);
    BeersLpKernel kernel;
    setup(kernel,m,true);
    solveWith(kernel,kLpInf,kLpCountInf,kLpHintNone);
    std::unique_ptr<BeersTestLp> free=kernel.clone(), limited=kernel.clone(), deadline=kernel.clone();
    // A neighbourhood: a third of the columns fixed at their upper bound.
    for (int j=0;j<cols;j+=3) {
      const double v=m.col_upper[j];
      free->changeColBounds(1,&j,&v,&v); limited->changeColBounds(1,&j,&v,&v); deadline->changeColBounds(1,&j,&v,&v);
    }
    const LpSolveResult whole=diveSolve(*free,base);
    check(whole.route==LpSolveRoute::kSpecialised,tag+": answered by the engine");
    if (whole.status!=LpStatus::kOptimal || whole.simplex_iterations<40 || whole.work<=0) continue;
    ++bound;
    const double cap=whole.work/3;
    const LpSolveResult a=diveSolve(*limited,base,cap);
    check(a.route==LpSolveRoute::kSpecialised,tag+": the limited solve is answered by the engine");
    check(a.status==LpStatus::kWorkLimit,tag+": a limit that binds ends at the work-limit status, got "+
          lpStatusToString(a.status));
    check(a.work>0 && a.work<=1.1*cap,tag+": charged work "+std::to_string(a.work)+" within 1.1 x the limit "+
          std::to_string(cap));
    check(a.simplex_iterations>0 && a.simplex_iterations<whole.simplex_iterations,tag+": the limited solve stops early");
    check(a.basis_valid && limited->basisValid(),tag+": basis valid at the work limit");
    const double effort0=deadline->effort();
    const LpSolveResult d=diveSolve(*deadline,base,kLpInf,effort0+cap);
    check(d.status==LpStatus::kWorkLimit && deadline->effort()-effort0<=1.1*cap,tag+": a deadline binds the same way");
    check(d.simplex_iterations==a.simplex_iterations,tag+": limit and deadline stop at the same iteration");
    // A deadline already passed: a work stop without a pivot.
    const LpSolveResult p=diveSolve(*deadline,base,kLpInf,deadline->effort());
    check(p.status==LpStatus::kWorkLimit && p.simplex_iterations==0,tag+": no work left, no pivot");
    // The solve continues to the optimum of the unlimited one.
    const LpSolveResult rest=diveSolve(*limited,base);
    check(rest.status==LpStatus::kOptimal && std::abs(rest.objective-whole.objective)<1e-7*(1+std::abs(whole.objective)),
          tag+": continued to the optimum");
    const BeersLpNodeStats& s=nodeStatsOf(routedCopy(limited));
    check(s.dive_work_limited==1 && s.dive_work_stops==1 && s.dive_work_charged<=1.1*s.dive_work_allowed,
          tag+": work-limited dive solves counted");
    // The same request without the dive marker (a tree node under a work
    // limit): the route answers it the same way.
    LpSolveRequest r; r.method=LpMethod::kDualSimplex; r.presolve=LpToggle::kOff; r.hints=base; r.work_limit=cap;
    LpSolveResult plain;
    std::unique_ptr<BeersTestLp> other=kernel.clone();
    for (int j=0;j<cols;j+=3) { const double v=m.col_upper[j]; other->changeColBounds(1,&j,&v,&v); }
    check(other->solve(r,plain)!=LpReturn::kError && plain.route==LpSolveRoute::kSpecialised,
          tag+": a work-limited tree request is answered by the engine");
    check(plain.status==LpStatus::kWorkLimit && plain.work>0 && plain.work<=1.1*cap &&
          plain.simplex_iterations==a.simplex_iterations,
          tag+": a work-limited tree request stops as the dive request does");
  }
  check(bound>=3,"dive work cap: limits bound on at least three models");
  std::cout<<"dive work cap: "<<bound<<" models with a binding limit"<<std::endl;
}

// Dive copies on threads: each thread drives its own copy; the copies
// share the source's table.  Every concurrent trace must equal the trace
// of the same dive run serially.
void diveCopiesThreads() {
  std::mt19937 rng(77);
  const LpModel m=boxedModel(rng,40,110);
  for (int arm=0;arm<2;++arm) {
    const uint32_t base=arm ? kLpHintMipTree : kLpHintBilevelPairTree;
    BeersLpKernel kernel;
    setup(kernel,m,true);
    solveWith(kernel,kLpInf,kLpCountInf,kLpHintNone);
    // The source's own workspace (a tree node): its table is the shared one.
    solveWith(kernel,kLpInf,kLpCountInf,base);
    const int threads=6, nodes=60;
    auto seedOf=[](int t) { return uint32_t(1000+t%3); };  // pairs of threads run the same dive
    auto limitOf=[](int t) { return t%3==1 ? 4.0e4 : kLpInf; };  // one dive of three under a work limit
    std::vector<DiveTrace> serial(threads), parallel(threads);
    for (int t=0;t<threads;++t) {
      std::unique_ptr<BeersTestLp> copy=kernel.clone();
      serial[t]=runDive(*copy,m,seedOf(t),base,nodes,limitOf(t));
      check(nodeStatsOf(routedCopy(copy)).shared_loads==1,"dive threads: serial copy on the shared table");
    }
    std::vector<std::unique_ptr<BeersTestLp>> copies;
    for (int t=0;t<threads;++t) copies.push_back(kernel.clone());
    std::vector<std::thread> pool;
    for (int t=0;t<threads;++t)
      pool.emplace_back([&,t] { parallel[t]=runDive(*copies[t],m,seedOf(t),base,nodes,limitOf(t)); });
    for (std::thread& th : pool) th.join();
    int stops=0;
    for (int t=0;t<threads;++t) {
      check(parallel[t]==serial[t],"dive threads: thread "+std::to_string(t)+" equals its serial trace");
      const BeersLpNodeStats& s=nodeStatsOf(routedCopy(copies[t]));
      check(s.shared_loads==1 && s.dive_declined==0,"dive threads: copy on the shared table, no decline");
      stops+=int(s.dive_work_stops);
    }
    check(parallel[0]==parallel[3] && parallel[1]==parallel[4] && parallel[2]==parallel[5],
          "dive threads: equal dives give equal traces");
    std::cout<<"dive threads: arm "<<arm<<", work stops "<<stops<<std::endl;
  }
}

int main(int argc,char** argv) {
  // Kernel cycle counters on by default here, for the reports (off by
  // default in the solver); BEERS_LP_TIMERS follows the solver's switch
  // rule, so 0 / off / false / no measure without them.
  beers::lp::setTimers(beers::lp::envOn("BEERS_LP_TIMERS", true));
  if (argc>1 && std::string(argv[1])=="--benchmark") {
    denseSequence(argc>2 ? std::stoi(argv[2]) : 80,argc>3 ? std::stoi(argv[3]) : 1000,true);
  } else {
    scenarios(); fixedRelease(); finiteIterations(); iterationOverride();
    sparseScenarios(); sparseScaledInfeasible(); sparseRandomSequences(); sparseSharedSnapshots(); sparseWorkCharge();
    sparseCacheTiers(); sparseCachePlunge(); parentStartWrongSign(); keptBudgetGrowth(); keptTallyIncremental();
    tallySharedTable();
    rawObjectiveEscape(); routingHints(); rootCutLoop(kLpHintBilevelPairTree); rootCutLoop(kLpHintMipTree);
    rootHandOver(); integerRootHandOver(); neutralRoutes(); cleanupStartVertex();
    cleanupMaximize(); cleanupThenOtherSolve(); columnAndCostEdits();
    cleanupWorkCap(); cleanupLongSolve();
    firstSolveWithoutBasis(); singularBasisToEngine(); restartReload(); reseedAfterDecline(); recoveryChain();
    mipTreeRoute(); integerTreeParentStart(); mipTrials(); tightenedSolve();
    diveRoute(); diveWorkCap(); diveCopiesThreads();
    denseSequence(12,80,false); denseSequence(13,80,false);
    std::cout<<"Beers LP node-LP tests passed\n";
  }
}
