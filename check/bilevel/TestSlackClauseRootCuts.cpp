#include <Highs.h>
#include <bilevel/core/slack_clause_root_cuts.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <limits>
#include <string>
#include <vector>
namespace root=highs::bilevel::core::slack_clause_root_cuts;
namespace conic=highs::bilevel::core::conic_exchange_cuts;
namespace binding_api=highs::bilevel::core::packing_price_mixing_cuts;
namespace util=highs::bilevel::util;
using hbs_test::check;
namespace {
util::InstanceData fixture(bool binary=false) {
  util::InstanceData r; r.num_primal_vars=4; r.ul_num_primal_vars=r.ll_num_primal_vars=2;
  r.ul_num_primal_constraints=1; r.ll_num_primal_constraints=4; r.num_primal_constraints=5;
  r.constraint_sense={'>','<','<','<','<'}; r.primal_vars.resize(4);
  // Asymmetric RAW leader budget x0+2x1<=2. Reversed gate partners below
  // make the follower-order budget 2(1-a0)+(1-a1)<=2.
  r.A.add_entry(0,0,-1.); r.A.add_entry(1,0,-2.); r.a.add_entry(0,-2.);
  r.D.add_entry(2,1,3.); r.D.add_entry(3,1,1.); r.b.add_entry(1,4.);
  r.D.add_entry(2,2,1.); r.D.add_entry(3,2,3.); r.b.add_entry(2,3.);
  for(int i=0;i<2;++i) {
    r.primal_vars.add_entry(i,0.,1.,binary?'B':'C',"x"+std::to_string(i));
    r.primal_vars.add_entry(2+i,0.,kHighsInf,'C',"y"+std::to_string(i));
    r.C.add_entry(1-i,3+i,1.); r.D.add_entry(2+i,3+i,1.); r.b.add_entry(3+i,1.);
    r.du.add_entry(2+i,i==0?1.5:1.); r.dl.add_entry(2+i,i==0?1.5:1.);
    r.ll_var_with_lb_idxs.push_back(2+i);
  }
  r.ll_num_var_with_lb=2; return r;
}
void build(Highs& h,const util::InstanceData& raw) {
  util::hgs_init(h); util::ModelBuilder::hpr(h,raw); util::ModelBuilder::dual_lower_level(h,raw,4);
  for(int j=0;j<4;++j) check(h.addComplementarityRowPair(1+j,4+j)==HighsStatus::kOk,"register original resource/gate pairs");
  for(int j=0;j<2;++j) check(h.addComplementarityPair(2+j,4+raw.lb_dual_pos(j),false)==HighsStatus::kOk,"register genuine zero lower-bound pairs");
}
conic::SlackCertificate source() {
  conic::SlackCertificate c; c.receiver=0; c.resource=0; c.donors={1}; c.weights={1./3.};
  // These cached fields are deliberately false/unusable: the explicit
  // producer must independently certify the actual direction before CGLP.
  c.valid=false; c.profit_gain_lower=-1.; c.residual_cap=-1.; return c;
}
void hex_value(std::ostream& out,double value) {
  std::ostringstream encoded; encoded << std::hexfloat << value;
  out << '"' << encoded.str() << '"';
}
void integers(std::ostream& out,const std::vector<int>& values) {
  out << '['; for(size_t i=0;i<values.size();++i) { if(i) out << ','; out << values[i]; } out << ']';
}
void hex_values(std::ostream& out,const std::vector<double>& values) {
  out << '['; for(size_t i=0;i<values.size();++i) { if(i) out << ','; hex_value(out,values[i]); } out << ']';
}
void sparse_rows(std::ostream& out,const std::vector<highs::bilevel::core::vector_price_bound::Row>& rows) {
  out << '[';
  for(size_t r=0;r<rows.size();++r) {
    if(r) out << ','; out << '[';
    for(size_t i=0;i<rows[r].size();++i) {
      if(i) out << ','; out << '[' << rows[r][i].column << ','; hex_value(out,rows[r][i].value); out << ']';
    }
    out << ']';
  }
  out << ']';
}
void proof_rows(std::ostream& out,const std::vector<highs::bilevel::core::slack_clause_cglp::ProofRow>& rows) {
  out << '[';
  for(size_t r=0;r<rows.size();++r) {
    if(r) out << ','; out << "{\"index\":"; integers(out,rows[r].index);
    out << ",\"value_hex\":"; hex_values(out,rows[r].value);
    out << ",\"rhs_hex\":"; hex_value(out,rows[r].rhs); out << '}';
  }
  out << ']';
}
void export_proof(std::ostream& out,const highs::bilevel::core::vector_price_bound::Data& d,
    const root::PublishedCut& payload,const std::vector<double>& a,const std::vector<double>& y,double tiny) {
  const auto& certificate=payload.proof.certificate; const auto& c=certificate.source;
  out << "{\"fixture\":\"asymmetric-reversed-gate-two-item\",\"data\":{\"n\":" << d.item_count << ",\"p_hex\":";
  hex_values(out,d.p); out << ",\"W\":"; sparse_rows(out,d.leader_rows); out << ",\"d_hex\":"; hex_values(out,d.d);
  out << ",\"F\":"; sparse_rows(out,d.follower_rows); out << ",\"b_hex\":"; hex_values(out,d.b);
  out << ",\"leader_column\":"; integers(out,d.leader_column); out << ",\"follower_row\":"; integers(out,d.follower_row);
  out << ",\"cap_row\":"; integers(out,d.cap_row); out << "},\"source\":{\"receiver\":" << c.receiver
      << ",\"resource\":" << c.resource << ",\"donors\":"; integers(out,c.donors);
  out << ",\"weights_hex\":"; hex_values(out,c.weights); out << "},\"common\":"; proof_rows(out,certificate.common);
  out << ",\"branches\":"; proof_rows(out,certificate.branches); out << ",\"multipliers_hex\":[";
  for(size_t i=0;i<certificate.multipliers.size();++i) { if(i) out << ','; hex_values(out,certificate.multipliers[i]); }
  out << "],\"gamma_hex\":"; hex_values(out,payload.proof.gamma); out << ",\"delta_hex\":"; hex_value(out,payload.proof.delta);
  out << ",\"published\":{\"index\":"; integers(out,payload.original_columns); out << ",\"value_hex\":";
  hex_values(out,payload.coefficients); out << ",\"lower_hex\":"; hex_value(out,payload.lower);
  out << ",\"small_matrix_value_hex\":"; hex_value(out,tiny); out << "},\"point\":{\"a_hex\":";
  hex_values(out,a); out << ",\"y_hex\":"; hex_values(out,y); out << "}}\n";
}
}
int main(int argc,char** argv) {
  std::string export_path;
  if(argc==3 && std::string(argv[1])=="--export-proof") export_path=argv[2];
  else if(argc!=1) return 2;
  const auto raw=fixture(); Highs target; build(target,raw);
  const auto binding=binding_api::bind_original_kkt(target,raw,raw,4);
  check(binding.valid && binding.data.leader_column==std::vector<int>({1,0}) && binding.data.leader_rows.size()==1 &&
        binding.data.leader_rows[0].size()==2 && binding.data.leader_rows[0][0].column==0 && binding.data.leader_rows[0][0].value==2. &&
        binding.data.leader_rows[0][1].column==1 && binding.data.leader_rows[0][1].value==1. && binding.data.d[0]==2.,
        "canonical binding reindexes asymmetric raw budget into follower-item availability order with reversed gates");
  const std::vector<double> a{1.,1.},y{3./8.,7./8.};
  conic::Certificate guidance; guidance.receiver=0; guidance.donors={1}; guidance.weights={3.};
  unsetenv("HBS_CONIC_EXCHANGE_CUTS"); unsetenv("HBS_CONIC_EXCHANGE_SLACK_RANK_THREE_CUTS");
  const auto ordinary=conic::separate_slack(binding.data,{guidance},a,y,.5);
  const auto collected=conic::collect_slack_clauses(binding.data,{guidance},a,y,.5,1);
  check(ordinary.cuts.empty() && ordinary.candidate_clauses.empty() && collected.cuts.empty() &&
        collected.candidate_clauses.size()==1 && collected.candidate_clauses[0].resource==0 && collected.candidate_clauses[0].receiver==0,
        "independent guidance collector retains a certified NON-boxviolated slack clause without rank flags or target rows");
  check(conic::collect_slack_clauses(binding.data,{guidance},a,y,.5,0).candidate_clauses.empty(),
        "zero clause collection allowance performs no algebraic discovery");

  const int rows=target.getNumRow(),columns=target.getNumCol();
  const auto pairs=target.getLp().bilevel_.pairs.size(),row_pairs=target.getLp().bilevel_.row_pairs.size();
  unsetenv("HBS_SLACK_CLAUSE_CGLP_CUTS");
  const auto off=root::add_root_cuts(target,raw,raw,4,5.);
  check(!off.enabled && off.cglp_solves==0 && off.selectors==0 && off.probes==0 && target.getNumRow()==rows,
        "default-off main producer performs no LP/probe/mutation");
  root::Settings settings; settings.max_rows=1; settings.max_cglps=1;
  const auto zero=root::add_clause_cut(target,raw,raw,4,source(),a,y,0.,settings);
  check(zero.added==0 && zero.cglp_solves==0 && target.getNumRow()==rows,"zero explicit wall allowance refuses before separation");
  const auto one=root::add_clause_cut(target,raw,raw,4,source(),a,y,5.,settings);
  check(one.matched && one.added==1 && one.cglp_solves==1 && one.certified_terms==3 && one.expected_terms==3 &&
        one.probes==0 && one.selectors==0 && one.published.size()==1 && one.published[0].proof.terms==3 && one.last_violation>1e-7 && target.getNumRow()==rows+1 && target.getNumCol()==columns,
        "explicit actual publisher independently separates and maps one resource-face CGLP row with no base bundle");
  check(target.getLp().bilevel_.pairs.size()==pairs && target.getLp().bilevel_.row_pairs.size()==row_pairs,
        "only original-space CGLP rows are added; columns and all complementarity annotations remain unchanged");
  HighsLp published=target.getLp(); published.a_matrix_.ensureRowwise();
  if(one.published.size()==1) {
    const auto& payload=one.published[0];
    check(payload.proof.certificate.common.size()==13 && payload.proof.certificate.branches.size()==3 &&
          payload.proof.certificate.multipliers.size()==3 && payload.proof.certificate.source.valid &&
          payload.proof.certificate.source.profit_gain_lower>0,
          "actual mathematical proof payload retains all normalized domains, terms, nonnegative multipliers and repaired source");
    bool identical=payload.lower==published.row_lower_[rows];
    const HighsInt begin=published.a_matrix_.start_[rows],end=published.a_matrix_.start_[rows+1];
    identical=identical && payload.original_columns.size()==size_t(end-begin) && payload.coefficients.size()==size_t(end-begin);
    if(identical) for(HighsInt k=begin;k<end;++k) {
      identical=identical && payload.original_columns[k-begin]==published.a_matrix_.index_[k] &&
          payload.coefficients[k-begin]==published.a_matrix_.value_[k];
    }
    check(identical,"returned bounded certificate payload retains the exact published mapped row after tiny compensation");
  }
  bool all_optima_kept=true; int checked=0;
  for(int i=0;i<=8;++i) for(int j=0;j<=8;++j) {
    const double a0=i/8.,a1=j/8.; if(2*a0+a1<1.) continue;
    // Resource0 is unit-box redundant. In resource1 item0 has the strictly
    // larger profit/resource ratio, hence this is the exact follower optimum.
    const double y0=a0,y1=std::min(a1,1.-a0/3.);
    const std::vector<double> point{1-a1,1-a0,y0,y1};
    ++checked;
    for(int r=rows;r<published.num_row_;++r) {
      long double lhs=0.;
      for(HighsInt k=published.a_matrix_.start_[r];k<published.a_matrix_.start_[r+1];++k) {
        if(published.a_matrix_.index_[k]>=4) all_optima_kept=false;
        else lhs+=(long double)published.a_matrix_.value_[k]*point[published.a_matrix_.index_[k]];
      }
      if(lhs<published.row_lower_[r]-1e-8) all_optima_kept=false;
    }
  }
  check(checked>=40 && all_optima_kept,"actual reversed-gate/asymmetric-budget mapped rows retain an analytic grid of genuine follower optima");

  if(!export_path.empty()) {
    check(one.published.size()==1,"proof exporter requires exactly one actual computed publisher payload");
    if(hbs_test::failures || one.published.size()!=1) return 1;
    std::ofstream stream(export_path); check(bool(stream),"proof exporter opened its explicit test-only destination");
    if(!stream) return 1;
    double tiny=1e-9; target.getOptionValue("small_matrix_value",tiny);
    export_proof(stream,binding.data,one.published[0],a,y,tiny); stream.close();
    check(bool(stream),"proof exporter wrote one bounded exact binary64 payload");
    return hbs_test::failures?1:0;
  }
  Highs wrong_name; build(wrong_name,raw); wrong_name.passColName(1,"stale-leader");
  const auto stale=root::add_clause_cut(wrong_name,raw,raw,4,source(),a,y,5.,settings);
  check(!stale.matched && stale.cglp_solves==0,"stale original raw names refuse before a CGLP");
  Highs wrong_gate; build(wrong_gate,raw); wrong_gate.changeCoeff(3,1,2.);
  const auto gate=root::add_clause_cut(wrong_gate,raw,raw,4,source(),a,y,5.,settings);
  check(!gate.matched && gate.cglp_solves==0,"changed raw gate coefficient refuses before a CGLP");
  auto invalid_source=source(); invalid_source.weights[0]=std::numeric_limits<double>::quiet_NaN();
  const int before_invalid=target.getNumRow();
  const auto invalid=root::add_clause_cut(target,raw,raw,4,invalid_source,a,y,5.,settings);
  check(invalid.added==0 && invalid.cglp_solves==0 && target.getNumRow()==before_invalid,"nonfinite source guidance cannot bypass direction certification");
  const auto integer_raw=fixture(true); Highs integer; build(integer,integer_raw);
  const auto mip=root::add_clause_cut(integer,integer_raw,integer_raw,4,source(),a,y,5.,settings);
  check(!mip.matched && mip.cglp_solves==0,"integer leader target refuses the continuous first version");

  setenv("HBS_SLACK_CLAUSE_CGLP_CUTS","1",1); Highs smoke; build(smoke,raw); const int smoke_rows=smoke.getNumRow();
  root::Settings bounded=settings; bounded.time_limit=2.; bounded.max_selectors=10;
  const auto active=root::add_root_cuts(smoke,raw,raw,4,2.,bounded);
  check(active.enabled && active.matched && active.probes>0 && active.added<=1 && active.cglp_solves<=1 &&
        smoke.getNumRow()==smoke_rows+active.added,
        "native source pipeline is live and bounded independently of conic/core parent flags; actual cohort publication is checked separately");
  bounded.max_rows=0;
  const auto no_rows=root::add_root_cuts(smoke,raw,raw,4,5.,bounded);
  check(no_rows.added==0 && no_rows.probes==0 && no_rows.selectors==0 && no_rows.cglp_solves==0,"zero row allowance refuses all discovery work");
  setenv("HBS_SLACK_CLAUSE_CGLP_MAXROWS","1",1); check(root::root_row_limit()==1,"one-row ablation limit is explicit");
  setenv("HBS_SLACK_CLAUSE_CGLP_MAXROWS","bad",1); check(root::root_row_limit()==3,"invalid row limit restores bounded default3");
  unsetenv("HBS_SLACK_CLAUSE_CGLP_CUTS"); unsetenv("HBS_SLACK_CLAUSE_CGLP_MAXROWS");
  return hbs_test::failures?1:0;
}
