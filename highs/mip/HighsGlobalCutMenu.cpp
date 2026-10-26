#include "mip/HighsGlobalCutMenu.h"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "presolve/HighsPostsolveStack.h"

namespace {
bool continuous(const HighsLp& lp) {
  if (lp.integrality_.empty()) return true;
  if (lp.integrality_.size() != std::size_t(lp.num_col_)) return false;
  for (HighsVarType type : lp.integrality_) if (type != HighsVarType::kContinuous) return false;
  return true;
}
bool ieee() {
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ > 0)
  return false;
#else
  return std::fegetround() == FE_TONEAREST && std::numeric_limits<double>::is_iec559 &&
         std::numeric_limits<long double>::is_iec559;
#endif
}
bool validRows(const std::vector<HighsGlobalCutMenuRow>& rows,HighsInt columns,std::string& reason) {
  auto refuse=[&](const char* text) { reason=text; return false; };
  if (rows.empty() || rows.size()>20) return refuse("global menu row count refused");
  for (const auto& row : rows) {
    if (row.index.empty() || row.index.size()>4096 || row.index.size()!=row.value.size() ||
        !std::isfinite(row.lower) || std::abs(row.lower)>=kHighsInf)
      return refuse("invalid global menu row dimensions or RHS");
    HighsInt previous=-1;
    for (std::size_t k=0;k<row.index.size();++k) {
      if (row.index[k]<=previous || row.index[k]<0 || row.index[k]>=columns ||
          !std::isfinite(row.value[k]) || row.value[k]==0 || std::abs(row.value[k])>=kHighsInf)
        return refuse("global menu requires sorted unique finite nonzero coefficients");
      previous=row.index[k];
    }
  }
  return true;
}
bool sameSdLink(const HighsLp::HighsSdLink& a,const HighsLp::HighsSdLink& b) {
  return std::tie(a.u_col,a.expr_index,a.expr_value,a.expr_lb,a.expr_ub,a.u_lb,a.u_ub,a.expr_shift,
                  a.u_scale,a.u_shift,a.u_form_index,a.u_form_value,a.has_compl_form,a.compl_b,
                  a.expr2_index,a.expr2_value,a.expr2_lb,a.expr2_ub,a.expr2_shift)==
         std::tie(b.u_col,b.expr_index,b.expr_value,b.expr_lb,b.expr_ub,b.u_lb,b.u_ub,b.expr_shift,
                  b.u_scale,b.u_shift,b.u_form_index,b.u_form_value,b.has_compl_form,b.compl_b,
                  b.expr2_index,b.expr2_value,b.expr2_lb,b.expr2_ub,b.expr2_shift);
}
bool sameFeasibilityAnnotations(const HighsLp::HighsBilevelAnnotations& a,
                                const HighsLp::HighsBilevelAnnotations& b) {
  const auto& x=a.sd_template; const auto& y=b.sd_template;
  if (std::tie(x.base_index,x.base_value,x.base_const,x.presolve_transform,x.aggregate_root)!=
      std::tie(y.base_index,y.base_value,y.base_const,y.presolve_transform,y.aggregate_root) ||
      x.links.size()!=y.links.size()) return false;
  for (std::size_t i=0;i<x.links.size();++i) if (!sameSdLink(x.links[i],y.links[i])) return false;
  const auto& c=a.sd_capbound; const auto& d=b.sd_capbound;
  if (std::tie(c.lambda,c.obj_ratio,c.published_num_col,c.mapped_generation)!=
      std::tie(d.lambda,d.obj_ratio,d.published_num_col,d.mapped_generation) ||
      c.links.size()!=d.links.size()) return false;
  for (std::size_t i=0;i<c.links.size();++i) {
    const auto& left=c.links[i]; const auto& right=d.links[i];
    if (std::tie(left.u_col,left.h_col,left.y_col,left.m_installed,left.outdeg,left.node_w)!=
        std::tie(right.u_col,right.h_col,right.y_col,right.m_installed,right.outdeg,right.node_w)) return false;
  }
  const auto& f=a.deferred_objective_floor; const auto& g=b.deferred_objective_floor;
  return std::tie(f.enabled,f.lower,f.original_offset,f.original_cost)==
         std::tie(g.enabled,g.lower,g.original_offset,g.original_cost);
}
template <typename Pair>
bool prefixPairs(const std::vector<Pair>& saved, const std::vector<Pair>& current) {
  if (saved.size() > current.size()) return false;
  for (std::size_t i=0;i<saved.size();++i)
    if (saved[i].first != current[i].first || saved[i].second != current[i].second ||
        saved[i].at_upper != current[i].at_upper || saved[i].bound_val != current[i].bound_val) return false;
  return true;
}
}

bool highsMakeGlobalCutMenu(const HighsLp& lp,
                           const std::vector<HighsGlobalCutMenuRow>& rows,
                           std::shared_ptr<const HighsGlobalCutMenuRegistration>& result,
                           std::string& reason) {
  auto refuse=[&](const char* text) { reason=text; return false; };
  if (!ieee() || lp.num_col_<=0 || lp.num_row_<0 || !continuous(lp) ||
      lp.col_lower_.size()!=std::size_t(lp.num_col_) || lp.col_upper_.size()!=std::size_t(lp.num_col_) ||
      lp.row_lower_.size()!=std::size_t(lp.num_row_) || lp.row_upper_.size()!=std::size_t(lp.num_row_))
    return refuse("global menu requires valid continuous original columns and IEEE arithmetic");
  if (!validRows(rows,lp.num_col_,reason)) return false;
  for (HighsInt j=0;j<lp.num_col_;++j)
    if (std::isnan(lp.col_lower_[j]) || std::isnan(lp.col_upper_[j]) || lp.col_lower_[j]>lp.col_upper_[j])
      return refuse("invalid global menu original column bounds");
  for (HighsInt r=0;r<lp.num_row_;++r)
    if (std::isnan(lp.row_lower_[r]) || std::isnan(lp.row_upper_[r]) || lp.row_lower_[r]>lp.row_upper_[r])
      return refuse("invalid global menu original row bounds");
  auto registration=std::make_shared<HighsGlobalCutMenuRegistration>();
  registration->snapshot=lp;
  // Retain the COMPLETE original annotation snapshot. Generic callers may
  // rely on SD/capacity/floor premises; deleting those must refuse transfer.
  registration->snapshot.a_matrix_.ensureRowwise();
  registration->rows=rows;
  result=std::move(registration); reason="original global menu registered"; return true;
}

bool highsGlobalCutMenuSnapshotMatches(const HighsGlobalCutMenuRegistration& menu,
                                       const HighsLp& lp, std::string& reason) {
  auto refuse=[&](const char* text) { reason=text; return false; };
  const auto& saved=menu.snapshot;
  if (!continuous(lp) || lp.num_col_!=saved.num_col_ || lp.num_row_<saved.num_row_ ||
      lp.col_names_!=saved.col_names_ || lp.col_lower_.size()!=saved.col_lower_.size() ||
      lp.col_upper_.size()!=saved.col_upper_.size() ||
      lp.row_lower_.size()!=std::size_t(lp.num_row_) || lp.row_upper_.size()!=std::size_t(lp.num_row_))
    return refuse("global menu original column/type/name or row prefix changed");
  // A floor/capacity premise can depend on the objective. Conservatively
  // preserve the full objective snapshot even for objective-independent rows.
  if (lp.sense_!=saved.sense_ || lp.offset_!=saved.offset_ || lp.col_cost_!=saved.col_cost_)
    return refuse("global menu original objective snapshot changed");
  if (!sameFeasibilityAnnotations(saved.bilevel_,lp.bilevel_))
    return refuse("global menu original feasibility annotations changed");
  for (HighsInt j=0;j<lp.num_col_;++j)
    if (std::isnan(lp.col_lower_[j]) || std::isnan(lp.col_upper_[j]) ||
        lp.col_lower_[j]<saved.col_lower_[j] || lp.col_upper_[j]>saved.col_upper_[j] ||
        lp.col_lower_[j]>lp.col_upper_[j]) return refuse("global menu original box relaxed or invalid");
  for (HighsInt r=0;r<saved.num_row_;++r)
    if (std::isnan(lp.row_lower_[r]) || std::isnan(lp.row_upper_[r]) ||
        lp.row_lower_[r]<saved.row_lower_[r] || lp.row_upper_[r]>saved.row_upper_[r] ||
        lp.row_lower_[r]>lp.row_upper_[r]) return refuse("global menu original row bound relaxed or invalid");
  if (!prefixPairs(saved.bilevel_.pairs,lp.bilevel_.pairs) ||
      !prefixPairs(saved.bilevel_.row_pairs,lp.bilevel_.row_pairs))
    return refuse("global menu original complementarity prefix changed");
  HighsSparseMatrix matrix=lp.a_matrix_; matrix.ensureRowwise();
  const auto& snapshot=saved.a_matrix_;
  if (matrix.start_.size()<=std::size_t(saved.num_row_) ||
      snapshot.start_.size()<=std::size_t(saved.num_row_)) return refuse("global menu original matrix prefix missing");
  for (HighsInt r=0;r<=saved.num_row_;++r)
    if (matrix.start_[r]!=snapshot.start_[r]) return refuse("global menu original row coefficients changed");
  const HighsInt count=snapshot.start_[saved.num_row_];
  if (count<0 || matrix.index_.size()<std::size_t(count) || matrix.value_.size()<std::size_t(count) ||
      snapshot.index_.size()<std::size_t(count) || snapshot.value_.size()<std::size_t(count))
    return refuse("global menu original coefficient prefix missing");
  for (HighsInt k=0;k<count;++k)
    if (matrix.index_[k]!=snapshot.index_[k] || matrix.value_[k]!=snapshot.value_[k])
      return refuse("global menu original row coefficients changed");
  return true;
}

bool highsMapGlobalCutMenu(const HighsGlobalCutMenuRegistration& menu,
                           const HighsLp& original, const HighsLp& reduced,
                           presolve::HighsPostsolveStack& stack,
                           double tiny, double large, HighsInt generation,
                           HighsMappedGlobalCutMenu& mapped) {
  mapped=HighsMappedGlobalCutMenu(); mapped.generation=generation;
  mapped.original_rows=HighsInt(menu.rows.size());
  if (!ieee() || !std::isfinite(tiny) || tiny<0 || !std::isfinite(large) || large<=tiny ||
      stack.getNumColIndex()!=reduced.num_col_ || !continuous(original) || !continuous(reduced)) {
    mapped.reason="global menu arithmetic, dimensions, types, or coefficient thresholds refused";
    mapped.refused_rows=mapped.original_rows; return false;
  }
  if (!validRows(menu.rows,original.num_col_,mapped.reason) ||
      !highsGlobalCutMenuSnapshotMatches(menu,original,mapped.reason)) {
    mapped.refused_rows=mapped.original_rows; return false;
  }
  std::set<HighsInt> support;
  for (const auto& row : menu.rows) support.insert(row.index.begin(),row.index.end());
  const std::vector<HighsInt> requested(support.begin(),support.end());
  presolve::HighsPostsolveStack::AffinePrimalMap recovery;
  if (!stack.buildAffinePrimalMap(requested,recovery)) {
    mapped.reason="global menu original-column recovery unavailable";
    mapped.refused_rows=mapped.original_rows; return false;
  }
  std::map<HighsInt,HighsInt> identity;
  std::set<HighsInt> used;
  for (HighsInt original_column : requested) {
    const auto it=recovery.expr.find(original_column);
    if (it==recovery.expr.end() || it->second.poisoned || it->second.chosen ||
        stack.origColTransformed(original_column) || it->second.constant!=0 || it->second.lin.size()!=1 ||
        it->second.lin[0].second!=1) { ++mapped.refused_columns; continue; }
    const HighsInt column=it->second.lin[0].first;
    if (column<0 || column>=reduced.num_col_ || stack.getOrigColIndex(column)!=original_column ||
        !used.insert(column).second) { ++mapped.refused_columns; continue; }
    identity.emplace(original_column,column); ++mapped.identity_columns;
  }
  for (const auto& row : menu.rows) {
    HighsGlobalCutMenuRow out; out.lower=row.lower; out.family=row.family;
    std::vector<std::pair<HighsInt,double>> entries; bool safe=true;
    for (std::size_t k=0;k<row.index.size();++k) {
      const auto it=identity.find(row.index[k]);
      if (it==identity.end() || std::abs(row.value[k])<=tiny || std::abs(row.value[k])>=large) { safe=false; break; }
      entries.emplace_back(it->second,row.value[k]);
    }
    if (!safe) { ++mapped.refused_rows; continue; }
    std::sort(entries.begin(),entries.end());
    for (const auto& entry : entries) { out.index.push_back(entry.first); out.value.push_back(entry.second); }
    mapped.rows.push_back(std::move(out));
  }
  mapped.reason=mapped.rows.empty() ? "global menu has no strict identity rows" : "strict identity global menu mapped";
  return true;
}

void HighsGlobalCutMenuSeparator::separateLpSolution(HighsLpRelaxation& lp, HighsLpAggregator&,
                                                   HighsTransformedLp&, HighsCutPool& pool) {
  const auto& mip=lp.getMipSolver();
  if (mip.submip || !mip.global_cut_menu_ || !mip.mipdata_) return;
  auto& data=*mip.mipdata_;
  if (data.root_eval_active_ || data.global_menu_seeded_generation_!=data.global_menu_.generation ||
      data.global_menu_.generation!=data.numRestarts+1 || data.global_menu_.rows.empty()) return;
  const auto& point=lp.colValues();
  if (point.size()!=std::size_t(mip.numCol())) return;
  ++data.global_menu_node_scans_;
  const long double inf=std::numeric_limits<long double>::infinity();
  for (const auto& row : data.global_menu_.rows) {
    long double upper=0; bool finite=true;
    for (std::size_t k=0;k<row.index.size();++k) {
      const double x=point[row.index[k]];
      if (!std::isfinite(x)) { finite=false; break; }
      upper=std::nextafter(upper+std::nextafter((long double)row.value[k]*x,inf),inf);
    }
    if (!finite || !((long double)row.lower-upper>data.feastol)) continue;
    auto index=row.index; auto value=row.value;
    const HighsInt cut=pool.addCut(mip,index.data(),value.data(),HighsInt(index.size()),row.lower,
                                  HighsCutSense::kGe,false,false,false);
    if (cut>=0) { pool.setCutFamilyGlobalMenu(cut); ++data.global_menu_reinserted_; }
  }
}

void HighsMipSolverData::mapGlobalCutMenu() {
  global_menu_=HighsMappedGlobalCutMenu();
  global_menu_seeded_generation_=-1;
  const auto& registration=mipsolver.global_cut_menu_;
  if (!registration || mipsolver.submip) return;
  if (mipsolver.options_mip_->threads != 1) {
    global_menu_.reason="global menu first implementation requires threads=1";
  } else if (mipsolver.options_mip_->user_objective_scale != 0 || mipsolver.options_mip_->user_bound_scale != 0) {
    global_menu_.reason="global menu requires zero user objective/bound scaling";
  } else {
    highsMapGlobalCutMenu(*registration,*mipsolver.orig_model_,*mipsolver.model_,postSolveStack,
        mipsolver.options_mip_->small_matrix_value,mipsolver.options_mip_->large_matrix_value,
        numRestarts+1,global_menu_);
    std::vector<HighsGlobalCutMenuRow> bounded;
    for (const auto& row : global_menu_.rows)
      if (std::abs(row.lower)<mipsolver.options_mip_->infinite_bound) bounded.push_back(row);
      else ++global_menu_.refused_rows;
    global_menu_.rows=std::move(bounded);
  }
  if (global_menu_.generation<0) global_menu_.refused_rows=HighsInt(registration->rows.size());
  highsLogUser(mipsolver.options_mip_->log_options,HighsLogType::kInfo,
               "[conic-global-menu] stage=map generation=%d original=%d mapped=%d refused=%d "
               "identity_columns=%d refused_columns=%d reason=%s\n",
               int(global_menu_.generation),int(registration->rows.size()),int(global_menu_.rows.size()),
               int(global_menu_.refused_rows),int(global_menu_.identity_columns),int(global_menu_.refused_columns),
               global_menu_.reason.c_str());
}

void HighsMipSolverData::seedGlobalCutMenu() {
  if (!mipsolver.global_cut_menu_ || mipsolver.submip || !root_eval_active_ ||
      global_menu_.generation != numRestarts+1 || global_menu_seeded_generation_ == global_menu_.generation)
    return;
  global_menu_seeded_generation_=global_menu_.generation;
  HighsInt added=0;
  for (const auto& row : global_menu_.rows) {
    if (checkLimits()) break;
    auto index=row.index; auto value=row.value;
    const HighsInt cut=getCutPool().addCut(mipsolver,index.data(),value.data(),HighsInt(index.size()),
                                          row.lower,HighsCutSense::kGe,false,false,false);
    if (cut>=0) { getCutPool().setCutFamilyGlobalMenu(cut); ++added; }
  }
  global_menu_seeded_+=added;
  highsLogUser(mipsolver.options_mip_->log_options,HighsLogType::kInfo,
               "[conic-global-menu] stage=post-root-done generation=%d seeded=%d mapped=%d "
               "main_rows_added=0 extra_lp_solves=0\n",int(global_menu_.generation),int(added),
               int(global_menu_.rows.size()));
}
