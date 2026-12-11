/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the remap of the
// complementarity pairs, the capacity-bound links and the strong-duality
// template from the original model into the presolved one, and the row
// scales presolve leaves.  The forked beers/forked/mip/HighsMipSolverData.cpp
// keeps the upstream members.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/core/det_effort.hpp"
#include "beers/core/root_primal.hpp"
#include "beers/data/env_flag.hpp"
#include "beers/data/log_layout.hpp"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/ComplementarityBranching.h"
#include "beers/mip/HeuristicCandidate.h"
#include "beers/mip/MipHeuristicHook.h"
#include "beers/mip/SdRootAggregate.h"
#include "beers/util/MemoryProbe.h"
#include "lp_data/HighsModelUtils.h"
#include "mip/HighsCutSafety.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsRedcostFixing.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "presolve/HPresolve.h"
#include "util/HighsIntegers.h"

using namespace beers::mip;

void HighsMipSolverData::notePresolveRowScale(HighsInt orig_row,
                                              double scale) {
  const HighsInt num_orig_row = mipsolver.orig_model_->num_row_;
  if (orig_row < 0 || orig_row >= num_orig_row) return;
  if (orig_row_scale_.empty()) orig_row_scale_.assign(num_orig_row, 1.0);
  orig_row_scale_[orig_row] *= scale;
}

double HighsMipSolverData::presolvedRowScale(HighsInt row) const {
  if (orig_row_scale_.empty() || row < 0 ||
      row >= postSolveStack.getNumRowIndex())
    return 1.0;
  const HighsInt orow = postSolveStack.getOrigRowIndex(row);
  if (orow < 0 || orow >= (HighsInt)orig_row_scale_.size()) return 1.0;
  return std::fabs(orig_row_scale_[orow]);
}

// Shared inverse-map builder for the four remap/seed sites (see the header
// declaration): origColIndex[presolved_col] = original_col, inverted with
// the bounds guard on the original index.
HighsMipSolverData::PresolvedColMap HighsMipSolverData::buildPresolvedColMap(
    HighsInt n_pres) const {
  PresolvedColMap map;
  map.n_orig = mipsolver.orig_model_->num_col_;
  map.orig_col = postSolveStack.getOrigColsIndex();
  map.stack = &postSolveStack;
  map.presolved_of.assign(map.n_orig, -1);
  for (HighsInt j = 0; j < n_pres; ++j) {
    const HighsInt oc = map.orig_col[j];
    if (oc >= 0 && oc < map.n_orig) map.presolved_of[oc] = j;
  }
  return map;
}

void HighsMipSolverData::remapComplementarityPairs() {
  // The postsolve stack is cumulative: it is initialised once in init() with
  // the original dimensions, and getOrigColsIndex()[j] maps presolved column j
  // back to the *original* model column across all (restart) presolve rounds.
  //
  // Therefore we must always remap from the immutable original pairs (which
  // presolve never modifies) rather than from presolvedModel's pairs.  The
  // latter get overwritten with presolved indices here, and on a restart round
  // re-mapping them as if they were original indices would corrupt the result.
  const auto& orig_pairs = mipsolver.orig_model_->bilevel_.pairs;
  const auto& orig_row_pairs =
      mipsolver.orig_model_->bilevel_.row_pairs;
  if (orig_pairs.empty() && orig_row_pairs.empty()) return;

  // origColIndex[presolved_col] = original_col.  Build the inverse (shared
  // helper; carries the bounds guard).
  const HighsInt n_orig = mipsolver.orig_model_->num_col_;
  const PresolvedColMap cmap = buildPresolvedColMap(presolvedModel.num_col_);
  const std::vector<HighsInt>& presolved_of = cmap.presolved_of;

  // Keep only pairs where both sides survive presolve.  A side that was fixed
  // (necessarily to 0, since member columns are protected from substitution)
  // satisfies complementarity trivially, so dropping that pair is correct.
  // While remapping, categorise how presolve resolved each pair for reporting:
  // did it fix the primal lower-level variable, or the dual lower-level column?
  const double eps = feastol;
  // "fixed" counters mean VERIFIED here (bounds inspected in the presolved
  // model); "removed" means the side no longer exists so nothing could be
  // checked.  Keeping them apart matters: on OR30x100-0.75_4.dat-0 all 100
  // releases land in the removed bucket while the pre-presolve dual upper
  // bound was +inf, and reporting those as "dual fixed" hid that entirely.
  HighsInt col_kept = 0, col_primal_fixed = 0, col_dual_fixed = 0;
  HighsInt col_primal_removed = 0, col_dual_removed = 0;
  HighsInt zero_set_changed = 0;
  auto& pairs = presolvedModel.bilevel_.pairs;
  pairs.clear();
  pairs.reserve(orig_pairs.size());
  for (const auto& orig_pair : orig_pairs) {
    const HighsInt s = orig_pair.first, lam = orig_pair.second;
    const HighsInt ps = (s >= 0 && s < n_orig) ? presolved_of[s] : -1;
    const HighsInt pl = (lam >= 0 && lam < n_orig) ? presolved_of[lam] : -1;
    // A member whose ZERO SET presolve changed (shifting linear transform or
    // duplicate-column absorption) no longer encodes s*lambda = 0 under its
    // presolved identity: keeping the pair would enforce the WRONG product,
    // e.g. (s - lb)*lambda = 0 after an implied-integer bound shift.  All
    // such reductions are guarded off for members (convertImpliedInteger,
    // dup-col merge), so this should never fire -- it is the last line of
    // defence the sibling remaps (remapSdTemplate etc.) already have via
    // origColTransformed and this remap historically lacked.  Dropping the
    // pair relaxes the model; the final solve re-checks all pairs in the
    // original space and reports any residual violation.
    if ((ps >= 0 && postSolveStack.origColZeroSetChanged(s)) ||
        (pl >= 0 && postSolveStack.origColZeroSetChanged(lam))) {
      ++zero_set_changed;
      continue;
    }
    // A BOUND-AWARE pair's reference bound is a snapshot in the member's
    // original units, so ANY linear transform of the member invalidates it
    // -- including pure scalings, which the zero-set defence above ignores
    // by design (they preserve x == 0 but not x == bound_val).  HPresolve
    // skips scaling such members (colBoundPairPrimal), so this is the
    // last-line defence the zero-set check is for the historic pairs.
    // Dropping the pair relaxes the model; the final solve re-checks all
    // pairs in the original space.  Only a pair whose dual column SURVIVES
    // can be relaxed: a member's pair vanishes from the presolve only
    // through dropResolvedComplementarityPairs, i.e. once one side is
    // resolved (the dual pinned at zero, or the primal side resolved), and
    // then it is satisfied whatever happened to the primal's units (the
    // pl < 0 branch below counts it).  Without this test the
    // sibling bound pair of a column that shares both a lower- and an
    // upper-side pair (atlanta-ip: 301 of them) was reported as relaxed
    // after the column's other pair let scaleMIP scale it.
    if ((orig_pair.at_upper || orig_pair.bound_val != 0.0) && ps >= 0 &&
        pl >= 0 && postSolveStack.origColTransformed(s)) {
      ++zero_set_changed;
      continue;
    }
    if (ps >= 0 && pl >= 0) {
      // both sides survive; a side pinned by bounds (fixed but not removed,
      // e.g. at a reduction limit) still satisfies the pair trivially -- do
      // not register it for branching.  "Pinned" for the primal side means
      // AT the pair's reference bound (bound_val == 0 with lower side
      // reduces to the historic at-zero test); for the dual side it stays
      // at zero.  A primal member whose presolved bound moved STRICTLY
      // INSIDE the reference bound can never be tight, which forces the
      // dual to zero -- commit that instead of keeping a pair whose
      // primal-tight child would be infeasible.
      const double bv = orig_pair.bound_val;
      const bool primal_pinned = presolvedModel.col_upper_[ps] <= bv + eps &&
                                 presolvedModel.col_lower_[ps] >= bv - eps;
      if (presolvedModel.col_upper_[pl] <= eps) {
        ++col_dual_fixed;
      } else if (primal_pinned) {
        ++col_primal_fixed;
      } else {
        // Keep the pair even when the presolved primal bound moved strictly
        // inside the reference bound (the primal-tight child is then
        // infeasible): node propagation's residual rule fixes the dual to
        // zero at the root, and mutating presolvedModel bounds here would
        // race the domain construction inside presolve.
        pairs.push_back({ps, pl, orig_pair.at_upper, bv});
        ++col_kept;
      }
    } else if (pl < 0) {
      // The dual column is GONE from the presolved model, so unlike the
      // branch above we cannot check that it was pinned at zero -- its bounds
      // no longer exist here, and HPresolve's complColFixValue (which does
      // carry the fix value) is private and cleared in shrinkProblem.  The
      // reduction is expected to be sound: dropResolvedComplementarityPairs
      // only releases a pair once complSideFixedAtZero() holds, and member
      // columns are protected from substitution.  But that is an invariant
      // maintained elsewhere, NOT something verified at this site, so count
      // it separately instead of asserting "fixed" the way this line used to.
      ++col_dual_removed;
    } else {
      ++col_primal_removed;  // primal side gone; same caveat as above
    }
  }

  // Row-based pairs: remap the row via origRowIndex and the dual column via
  // origColIndex.  The row and dual column are both protected from presolve
  // removal (rowComplMember / colComplMember), so surviving pairs keep both.
  HighsInt row_kept = 0, row_primal_active = 0, row_dual_fixed = 0;
  HighsInt row_dual_removed = 0;
  auto& row_pairs = presolvedModel.bilevel_.row_pairs;
  row_pairs.clear();
  if (!orig_row_pairs.empty()) {
    const HighsInt n_orig_row = mipsolver.orig_model_->num_row_;
    const HighsInt n_pres_row = presolvedModel.num_row_;
    const HighsInt* orig_row = postSolveStack.getOrigRowsIndex();
    std::vector<HighsInt> presolved_row_of(n_orig_row, -1);
    for (HighsInt i = 0; i < n_pres_row; ++i) {
      // Only original model rows can be members of original row pairs.
      const HighsInt orow = orig_row[i];
      if (orow >= 0 && orow < n_orig_row) presolved_row_of[orow] = i;
    }
    row_pairs.reserve(orig_row_pairs.size());
    for (const auto& orig_rpair : orig_row_pairs) {
      const HighsInt row = orig_rpair.first, lam = orig_rpair.second;
      const HighsInt pr =
          (row >= 0 && row < n_orig_row) ? presolved_row_of[row] : -1;
      const HighsInt pl = (lam >= 0 && lam < n_orig) ? presolved_of[lam] : -1;
      // Same zero-set defence as for column pairs above.
      if (pl >= 0 && postSolveStack.origColZeroSetChanged(lam)) {
        ++zero_set_changed;
        continue;
      }
      if (pr >= 0 && pl >= 0) {
        // A surviving row pinned to equality has its residual identically
        // zero -- the pair is trivially satisfied and must not be branched
        // on; likewise a dual pinned at zero by bounds.
        const double prl = presolvedModel.row_lower_[pr];
        const double pru = presolvedModel.row_upper_[pr];
        if (prl >= pru - eps) {
          ++row_primal_active;
        } else if (presolvedModel.col_upper_[pl] <= eps) {
          ++row_dual_fixed;
        } else {
          // Re-derive the pair's side metadata FROM THE PRESOLVED ROW rather
          // than carrying the original snapshot: unlike member columns,
          // member rows are legitimately rewritten by presolve (substitution
          // shifts, fixed-column removal, scaleMIP scaling including sense
          // flips), so the original-frame bound_val does not describe the
          // presolved row.  A surviving non-equality row is one-sided today
          // (ranged rows never reach the pipeline), which identifies the
          // side unambiguously; ranged-row support needs presolve to hand
          // its flip-maintained side through this boundary (see
          // ComplementarityRowPair).  This also subsumes the
          // "registration bound tightened strictly inside" deduction the
          // column pairs make from their frozen snapshot: for rows that
          // deduction lives where it is decidable, in HPresolve's
          // row-nonbinding certificate against the live reference bound.
          bool at_upper;
          if (prl <= -kHighsInf && pru < kHighsInf)
            at_upper = true;
          else if (pru >= kHighsInf && prl > -kHighsInf)
            at_upper = false;
          else {
            // Ranged survivor: cannot tell which side the original pair
            // bound.  Unreachable today (see above); dropping relaxes the
            // model, and the final solve re-checks all pairs in the
            // original space.
            ++zero_set_changed;
            continue;
          }
          row_pairs.push_back({pr, pl, at_upper, at_upper ? pru : prl});
          ++row_kept;
        }
      } else {
        // Row and/or dual column gone.  A "model may be relaxed" warning
        // here was retired: once the row is gone, the sound equality-pin
        // case is indistinguishable from a genuine relaxation, so it fired
        // on sound reductions.  The check now lives in
        // HPresolve::dropResolvedComplementarityPairs, which sees all three
        // release reasons at the moment of release.  What is left here is
        // bookkeeping. (retired-warning history: docs/internal/misc.md)
        if (pl >= 0) {
          // Dual column survives and is pinned at zero: verified.
          ++row_dual_fixed;
        } else {
          // Dual column is GONE, so nothing here can check that it was pinned
          // at zero -- same situation as the column-pair path.  Count it as
          // unverified rather than asserting "fixed"; on co-100_0_100 all 201
          // releases land here, and reporting them as verified hid that.
          ++row_dual_removed;
        }
      }
    }
  }

  // Record the census for the KKT model block's Compl. presolve row, which
  // HighsMipSolver::run prints after the Presolve row.  The five-column table
  // below (what was primal- or dual-fixed, what was released unverified) is
  // the -V detail behind that row.
  compl_col_total_ = (int)orig_pairs.size();
  compl_col_kept_ = (int)col_kept;
  compl_row_total_ = (int)orig_row_pairs.size();
  compl_row_kept_ = (int)row_kept;
  if (!mipsolver.submip && (!orig_pairs.empty() || !orig_row_pairs.empty()) &&
      beers::util::beers_verbose())
    highsLogUser(
        mipsolver.options_mip_->log_options, HighsLogType::kInfo,
        "Complementarity presolve\n"
        "  pair type       total     kept   primal fixed    dual fixed"
        "   removed (unverified)\n"
        "  column pairs   %6d   %6d         %6d        %6d"
        "         %6d/%6d\n"
        "  row pairs      %6d   %6d         %6d        %6d"
        "         %6d\n",
        (int)orig_pairs.size(), (int)col_kept, (int)col_primal_fixed,
        (int)col_dual_fixed, (int)col_primal_removed, (int)col_dual_removed,
        (int)orig_row_pairs.size(), (int)row_kept, (int)row_primal_active,
        (int)row_dual_fixed, (int)row_dual_removed);
  // Should-never-fire (see the zero-set comment in the loop): every
  // zero-set-changing reduction is guarded off for pair members, so a
  // nonzero count means a guard is missing and the model just got RELAXED.
  // Warn loudly rather than assert -- the relaxation is caught again by the
  // original-space complementarity re-check after the final solve.
  if (zero_set_changed > 0)
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                 "%d complementarity pair(s) dropped: presolve changed a "
                 "member's zero set despite member guards; model may be "
                 "relaxed\n",
                 (int)zero_set_changed);
}

void HighsMipSolverData::remapCapBoundLinks() {
  // ALWAYS transform FROM the immutable original -- postSolveStack is
  // cumulative; same rule as remapComplementarityPairs.
  const auto& src = mipsolver.orig_model_->bilevel_.sd_capbound;
  auto& dst = presolvedModel.bilevel_.sd_capbound;
  // Copy-then-overwrite: naming the carried fields one by one silently
  // dropped obj_ratio when that field was added later, making M' tighter
  // than justified -- which could remove the optimum.  A full copy makes a
  // newly added field carry by default; every field HOLDING AN INDEX must be
  // cleared and rebuilt below -- here exactly `links`.
  // (incident history: docs/presolve_raw_index_contract.md)
  dst = src;
  dst.links.clear();
  dst.orig_first_dual_col = -1;  // original-space only, see HighsLp.h
  if (src.links.empty()) {
    dst.clear();
    return;
  }

  const HighsInt n_pres = presolvedModel.num_col_;
  const PresolvedColMap cmap = buildPresolvedColMap(n_pres);

  // Identity-only mapping: a column presolve merely RENUMBERED is safe to
  // follow; one it substituted, aggregated, complemented or dup-merged is not
  // representable as a single index, and origColTransformed flags exactly
  // those (BOTH members of a duplicate merge included).  Conservative by
  // construction: dropping a link costs strength, following a transformed one
  // would be silently wrong.  The round trip (orig_col[pc] == oc, see
  // PresolvedColMap::identityMapped) is checked HERE and enforced by dropping
  // (release builds are -DNDEBUG; dropping is unconditionally sound for this
  // family).
  auto map1 = [&](HighsInt oc) -> HighsInt { return cmap.identityMapped(oc); };

  HighsInt kept = 0, dropped = 0;
  for (const auto& lk : src.links) {
    const HighsInt pu = map1(lk.u_col);
    const HighsInt ph = map1(lk.h_col);
    const HighsInt py = map1(lk.y_col);
    if (pu < 0 || ph < 0 || py < 0) {
      ++dropped;
      continue;
    }
    HighsLp::SdCapBoundLink out = lk;
    out.u_col = pu;
    out.h_col = ph;
    out.y_col = py;
    dst.links.push_back(out);
    ++kept;
  }

  dst.mapped_generation = numRestarts + 1;
  dst.published_num_col = n_pres;
  if (std::getenv("BEERS_SD_CAPBOUND_DEBUG"))
    std::fprintf(stderr,
                 "[sd-capbound-remap] %d/%d links survive presolve "
                 "(%d dropped as transformed/removed), gen %d, "
                 "lambda %g obj_ratio %g\n",
                 (int)kept, (int)src.links.size(), (int)dropped,
                 (int)dst.mapped_generation, dst.lambda, dst.obj_ratio);
}

namespace {
// True when the double-double value is exactly zero.
bool cdoubleIsZero(HighsCDouble x) {
  x.renormalize();
  return double(x) == 0.0;
}

// The double equal to the double-double value; false when it is not one.
bool cdoubleToDouble(HighsCDouble x, double& out) {
  x.renormalize();
  out = double(x);
  return double(x - out) == 0.0;
}

// Composition state for the mapped column-list branch of
// HighsMipSolverData::remapSdTemplate: the affine postsolve map `amap`, the
// disable diagnostics `fail`, the accumulating base form (base_acc/base_cst)
// and the per-channel counters are shared by the affine composer and all
// three channel mappers, so they live together here rather than as a long
// parameter list.  Every phase reads and writes `usable`; once it is false
// the later phases are no-ops, exactly as the original `if (usable && ...)`
// guards enforced.
struct SdTemplateRemapper {
  using AffinePrimalMap = presolve::HighsPostsolveStack::AffinePrimalMap;

  explicit SdTemplateRemapper(const HighsLp::SdTemplate& src)
      : src(src) {}

  const HighsLp::SdTemplate& src;
  AffinePrimalMap amap;

  // Precise disable diagnostics (item: sound template mapping).  Records
  // the FIRST mechanism that fails a form: which poison type bound and the
  // first offending ORIGINAL column.  transformForm fills kind/col; the
  // call sites fill where/link.  Diagnostic only -- every soundness
  // decision still keys on the boolean failure itself.
  struct RemapFail {
    const char* where = nullptr;  // "base" / "link-expr" / "u_col" / ...
    HighsInt link = -1;           // ordinal in the ORIGINAL link list
    const char* kind = nullptr;   // mechanism name
    HighsInt col = -1;            // first offending original column
  } fail;

  HighsLp::SdTemplate out;
  // The base form's coefficients and constant in double-double: publish()
  // rounds each coefficient once and pays its residual on base_const.
  HighsCDouble base_cst = 0.0;
  std::map<HighsInt, HighsCDouble> base_acc;
  HighsInt links_kept = 0, links_zero = 0, links_folded = 0, links_merged = 0;
  // Folded because the EXPR factor was constant (the mirror of
  // links_folded, which counts a constant LAMBDA factor).  Counted
  // separately so the report says WHICH factor collapsed.
  HighsInt links_expr_folded = 0;
  bool usable = false;

  static const char* poisonKind(const AffinePrimalMap::Expr& e) {
    return AffinePrimalMap::poisonCauseName(e.cause);
  }

  bool buildAffineMap(presolve::HighsPostsolveStack& postSolveStack);
  bool composeForm(const std::vector<HighsInt>& idx,
                   const std::vector<HighsCDouble>& val,
                   std::map<HighsInt, HighsCDouble>& acc, HighsCDouble& cst);
  bool transformForm(const std::vector<HighsInt>& idx,
                     const std::vector<HighsCDouble>& val,
                     std::vector<HighsInt>& out_idx,
                     std::vector<HighsCDouble>& out_val,
                     HighsCDouble& out_const);
  void mapBaseForm();
  void mapRowChannel();
  void publish(HighsLp::SdTemplate& dst, const std::vector<double>& lower,
               const std::vector<double>& upper);
  void report(const HighsLogOptions& log_options,
              const HighsLp::SdTemplate& dst) const;
};

// Collect the support of every original form the template references and ask
// the cumulative postsolve stack for the affine recovery of those columns.
bool SdTemplateRemapper::buildAffineMap(
    presolve::HighsPostsolveStack& postSolveStack) {
  std::vector<HighsInt> support;
  for (HighsInt c : src.base_index) support.push_back(c);
  for (const auto& lk : src.links) {
    support.push_back(lk.u_col);
    for (HighsInt c : lk.expr_index) support.push_back(c);
    for (HighsInt c : lk.expr2_index) support.push_back(c);
  }
  return postSolveStack.buildAffinePrimalMap(support, amap);
}

// Compose a linear form; returns false if any support column is
// poisoned.  The composed coefficients and constant are added to acc / cst,
// exact in double-double (products of doubles, and sums).
//
// DUPLICATE-COLUMN PAIR REWRITE: a merged pair's individual recoveries
// are piecewise (poisoned), but when the FORM contains both members
// with coefficients proportional by the merge scale,
//   c_col*x_col + c_dup*x_dup = c_col*(x_col + scale*x_dup) = c_col*z
// is an exact identity at every feasible point, and z (the merged
// variable) recovers affinely -- substitute c_col * z-expression.
// The proportionality is CHECKED per form, exactly, never assumed: template
// forms drawn from model rows satisfy it automatically (that is what
// made the columns mergeable), while forms with private coefficients
// (the base form's d_l on follower duplicates with differing costs)
// fail the check and correctly keep the form unmappable.  Single-
// column uses (u_col, pair/col channels) never see this path: they
// read amap.expr directly and stay disabled on poisoned entries.
bool SdTemplateRemapper::composeForm(const std::vector<HighsInt>& idx,
                                     const std::vector<HighsCDouble>& val,
                                     std::map<HighsInt, HighsCDouble>& acc,
                                     HighsCDouble& cst) {
  // Pass A: raw per-original-column coefficients (a column may repeat).
  std::map<HighsInt, HighsCDouble> raw;
  for (size_t k = 0; k < idx.size(); ++k) raw[idx[k]] += val[k];
  // Per-form failure slots; call sites decide whether the form failure
  // disables anything before promoting them into `fail`.
  fail.kind = nullptr;
  fail.col = -1;
  for (const auto& kv : raw) {
    const HighsInt oc = kv.first;
    const HighsCDouble c = kv.second;
    auto it = amap.expr.find(oc);
    if (it == amap.expr.end()) {
      fail.kind = "no-amap-entry";
      fail.col = oc;
      return false;
    }
    if (!it->second.poisoned) {
      cst += c * it->second.constant;
      for (const auto& t : it->second.lin) acc[t.first] += c * t.second;
      continue;
    }
    auto dit = amap.dup.find(oc);
    if (dit == amap.dup.end() || !dit->second.z_ok) {
      if (dit == amap.dup.end()) {
        fail.kind = poisonKind(it->second);
      } else {
        // Name what poisoned the MERGED variable's recovery: chained
        // DuplicateColumn merges vs a ForcingColumn on the merged slot.
        using PC = AffinePrimalMap::PoisonCause;
        switch (dit->second.z_cause) {
          case PC::kDuplicateColumn:
            fail.kind = "dup-chained-merge";
            break;
          case PC::kForcingColumn:
            fail.kind = "dup-then-forcing-column";
            break;
          default:
            fail.kind = "dup-merged-var-nonaffine";
            break;
        }
      }
      fail.col = it->second.cause_col >= 0 ? it->second.cause_col : oc;
      return false;
    }
    const auto& di = dit->second;
    // Process each pair once, from its `col` member; the partner's
    // entry is consumed here and skipped when its own turn comes.
    if (!di.is_col) {
      auto pit = raw.find(di.partner);
      if (pit == raw.end()) {  // dup present, col absent
        fail.kind = "dup-partner-absent-from-form";
        fail.col = oc;
        return false;
      }
      continue;  // handled from the col side
    }
    auto pit = raw.find(di.partner);
    if (pit == raw.end()) {  // col present, dup absent
      fail.kind = "dup-partner-absent-from-form";
      fail.col = oc;
      return false;
    }
    // Proportionality check: c_dup == scale * c_col exactly; the rewrite is
    // an identity only then.  Both coefficients must be doubles, so the
    // product is a two-product and the test exact.
    double c_col = 0.0, c_dup = 0.0;
    if (!cdoubleToDouble(c, c_col) || !cdoubleToDouble(pit->second, c_dup) ||
        !cdoubleIsZero(HighsCDouble(c_col) * di.scale - c_dup)) {
      fail.kind = "dup-nonproportional-coeffs";
      fail.col = oc;
      return false;
    }
    cst += HighsCDouble(c_col) * di.zconst;
    for (const auto& t : di.zlin)
      acc[t.first] += HighsCDouble(c_col) * t.second;
  }
  return true;
}

// composeForm into sparse lists, in double-double.  A link form is an
// identity that every facet multiplies by a different bound, so a rounding of
// it could not be paid on one side; it stays unrounded, and each facet rounds
// its own coefficients once and pays the residuals over the column box.
bool SdTemplateRemapper::transformForm(const std::vector<HighsInt>& idx,
                                       const std::vector<HighsCDouble>& val,
                                       std::vector<HighsInt>& out_idx,
                                       std::vector<HighsCDouble>& out_val,
                                       HighsCDouble& out_const) {
  std::map<HighsInt, HighsCDouble> acc;
  HighsCDouble cst = 0.0;
  if (!composeForm(idx, val, acc, cst)) return false;
  out_idx.clear();
  out_val.clear();
  for (auto& t : acc) {
    // Keep every nonzero: the composed form is an exact affine identity
    // used for both cut assembly and box computation, and dropping even
    // cancellation noise without bound-aware rhs compensation breaks
    // exactness.  (The separator's assembly does the sound, compensated
    // drop of tiny coefficients.)
    t.second.renormalize();
    if (double(t.second) == 0.0) continue;
    out_idx.push_back(t.first);
    out_val.push_back(t.second);
  }
  cst.renormalize();
  out_const = cst;
  return true;
}

// form2 == s * form1 exactly, per aggregated original coefficient over the
// union of supports: the merged bilinear term is an identity only then.
bool formsProportional(const std::vector<HighsInt>& i1,
                       const std::vector<HighsCDouble>& v1,
                       const std::vector<HighsInt>& i2,
                       const std::vector<HighsCDouble>& v2, double s) {
  std::map<HighsInt, HighsCDouble> diff;
  for (size_t k = 0; k < i2.size(); ++k) diff[i2[k]] += v2[k];
  for (size_t k = 0; k < i1.size(); ++k)
    diff[i1[k]] -= v1[k] * s;
  for (const auto& t : diff)
    if (!cdoubleIsZero(t.second)) return false;
  return true;
}

// Interval of x from valid bounds [lb, ub] on s*x (sign- and inf-safe),
// rounded outward.
void divBounds(double lb, double ub, double s, double& olb, double& oub) {
  const double at_lo = s > 0 ? lb : ub;
  const double at_hi = s > 0 ? ub : lb;
  olb = std::abs(at_lo) >= kHighsInf
            ? -kHighsInf
            : highsRoundQuotient(at_lo, s, HighsCutSense::kGe);
  oub = std::abs(at_hi) >= kHighsInf
            ? kHighsInf
            : highsRoundQuotient(at_hi, s, HighsCutSense::kLe);
}

// Bounds on a + s*b from boxes of a and b (inf-safe), rounded outward.
void sumScaledBounds(double alb, double aub, double blb, double bub, double s,
                     double& olb, double& oub) {
  HighsBoxInterval box;
  box.add(1.0, alb, aub);
  box.add(s, blb, bub);
  olb = box.lower();
  oub = box.upper();
}

// Intersect two valid intervals for the same quantity; on a numerically
// crossed result keep the first (same convention as intersectBox in the
// aggregate-root consumer).
void safeIntersect(double plb, double pub, double qlb, double qub, double& olb,
                   double& oub) {
  olb = std::max(plb, qlb);
  oub = std::min(pub, qub);
  if (olb > oub + 1e-9) {
    olb = plb;
    oub = pub;
  }
}

// SOUNDNESS: the SD identity needs EVERY bilinear term, so a link may
// only be dropped when its term provably vanishes (lambda fixed to 0).
// A lambda fixed at nonzero c, or recovered as an affine c + s*z, has
// its constant part  c * expr  folded into the base form; the scaled
// part rides as u_scale.  Any link that fits none of these disables the
// WHOLE template -- an incomplete sum is not a valid inequality.
void SdTemplateRemapper::mapBaseForm() {
  out.aggregate_root = src.aggregate_root;
  // The base form is a >= row: its coefficients may stay in double-double
  // here, publish() rounds them and pays the residuals on base_const.
  const std::vector<HighsCDouble> base_value(src.base_value.begin(),
                                             src.base_value.end());
  usable = composeForm(src.base_index, base_value, base_acc, base_cst);
  if (!usable) fail.where = "base";
}

// Channel A (row slicing), plus the LAMBDA-DUPLICATE LINK MERGING support.
// When the u_cols of two links p, q were merged by DuplicateColumn into
//   zeta = lambda_p + s*lambda_q   (affine recovery, amap.dup),
// the two bilinear terms merge EXACTLY into one, PROVIDED the expr
// forms close the algebra:
//   z_p + z_q = lambda_p*(C_p x) + lambda_q*(C_q x) = zeta*(C_p x)
// requires  C_q == s * C_p  (then lambda_p*C_p x + lambda_q*s*C_p x
// = (lambda_p + s*lambda_q)*(C_p x), an identity at every point --
// no selection involved).  The condition is CHECKED per pair; any
// miss fails closed with an instrument line.  Compl candidates merge
// only under the additional checked conditions  b_q == s*b_p  and
// D_q == s*D_p  (then b_p*zeta - zeta*(D_p y) = z_p + z_q at every
// bilevel-feasible point); otherwise they are DROPPED for the merged
// link -- candidate-dropping is sound, term-dropping is not.
void SdTemplateRemapper::mapRowChannel() {
  if (!usable) return;

  std::map<HighsInt, HighsInt> link_of_ucol;
  bool ucol_unique = true;
  for (size_t li2 = 0; li2 < src.links.size(); ++li2)
    if (!link_of_ucol.emplace(src.links[li2].u_col, (HighsInt)li2).second)
      ucol_unique = false;
  std::vector<uint8_t> link_consumed(src.links.size(), 0);

  for (size_t li = 0; li < src.links.size(); ++li) {
    if (link_consumed[li]) continue;  // merged from its partner link
    const auto& lk = src.links[li];
    auto uit = amap.expr.find(lk.u_col);
    if (uit != amap.expr.end() && uit->second.poisoned) {
      // Poisoned multiplier: the only sound rescue is the link merge
      // above -- attempt it, else fail closed with the mechanism.
      auto dit = amap.dup.find(lk.u_col);
      if (dit != amap.dup.end() && dit->second.z_ok && ucol_unique &&
          dit->second.scale != 0.0) {
        const auto& di = dit->second;
        auto pit2 = link_of_ucol.find(di.partner);
        if (pit2 == link_of_ucol.end() || (size_t)pit2->second == li) {
          fail.where = "u_col";
          fail.link = (HighsInt)li;
          fail.kind = "dup-u-partner-not-a-link";
          fail.col = lk.u_col;
          usable = false;
          return;
        }
        const size_t lj = (size_t)pit2->second;
        const size_t lp = di.is_col ? li : lj;  // z = lam_p + s*lam_q
        const size_t lq = di.is_col ? lj : li;
        const auto& L_p = src.links[lp];
        const auto& L_q = src.links[lq];
        const double s = di.scale;
        if (!formsProportional(L_p.expr_index, L_p.expr_value, L_q.expr_index,
                               L_q.expr_value, s)) {
          fail.where = "u_col";
          fail.link = (HighsInt)li;
          fail.kind = "dup-u-links-nonproportional-exprs";
          fail.col = lk.u_col;
          usable = false;
          return;
        }
        HighsLp::SdLink m;
        HighsCDouble cstm = 0.0;
        if (!transformForm(L_p.expr_index, L_p.expr_value, m.expr_index,
                           m.expr_value, cstm)) {
          fail.where = "link-expr";
          fail.link = (HighsInt)lp;
          usable = false;
          return;
        }
        if (di.zlin.empty()) {
          // zeta fixed at zconst: the merged term is purely linear,
          // zconst * (C_p x) -- fold into the base (or vanish at 0).
          if (di.zconst == 0.0) {
            links_zero += 2;
          } else {
            for (size_t k = 0; k < m.expr_index.size(); ++k)
              base_acc[m.expr_index[k]] +=
                  HighsCDouble(di.zconst) * m.expr_value[k];
            base_cst += HighsCDouble(di.zconst) * cstm;
            links_folded += 2;
          }
          link_consumed[lj] = 1;
          continue;
        }
        if (di.zlin.size() == 1) {
          m.u_col = di.zlin[0].first;
          m.u_scale = di.zlin[0].second;
          m.u_shift = di.zconst;
        } else if (src.aggregate_root) {
          m.u_col = -1;
          m.u_scale = 0.0;
          m.u_form_index.reserve(di.zlin.size());
          m.u_form_value.reserve(di.zlin.size());
          for (const auto& t : di.zlin) {
            m.u_form_index.push_back(t.first);
            m.u_form_value.push_back(t.second);
          }
          m.u_shift = di.zconst;
        } else {
          fail.where = "u_col";
          fail.link = (HighsInt)li;
          fail.kind = "multi-column-u-recovery";
          fail.col = lk.u_col;
          usable = false;
          return;
        }
        m.expr_shift = cstm;
        // expr bounds describe C_p x; q's stored bounds describe
        // C_q x = s*(C_p x) and rescale into the same space.
        double qelb, qeub;
        divBounds(L_q.expr_lb, L_q.expr_ub, s, qelb, qeub);
        safeIntersect(L_p.expr_lb, L_p.expr_ub, qelb, qeub, m.expr_lb,
                      m.expr_ub);
        // u bounds on zeta = lambda_p + s*lambda_q.
        sumScaledBounds(L_p.u_lb, L_p.u_ub, L_q.u_lb, L_q.u_ub, s, m.u_lb,
                        m.u_ub);
        // b_q == s * b_p exactly: with a b off by d the merged facets
        // C1/C2 would miss the term d * lambda_q.
        if (L_p.has_compl_form && L_q.has_compl_form) {
          if (cdoubleIsZero(HighsCDouble(L_q.compl_b) -
                            HighsCDouble(L_p.compl_b) * s) &&
              formsProportional(L_p.expr2_index, L_p.expr2_value,
                                L_q.expr2_index, L_q.expr2_value, s)) {
            HighsCDouble cst2 = 0.0;
            if (transformForm(L_p.expr2_index, L_p.expr2_value, m.expr2_index,
                              m.expr2_value, cst2)) {
              m.has_compl_form = true;
              m.compl_b = L_p.compl_b;
              m.expr2_shift = cst2;
              double q2lb, q2ub;
              divBounds(L_q.expr2_lb, L_q.expr2_ub, s, q2lb, q2ub);
              safeIntersect(L_p.expr2_lb, L_p.expr2_ub, q2lb, q2ub,
                            m.expr2_lb, m.expr2_ub);
            }
          }
          // else: compl candidates dropped for the merged link (sound).
        }
        out.links.push_back(std::move(m));
        ++links_kept;
        ++links_merged;
        link_consumed[lj] = 1;
        continue;
      }
    }
    if (uit == amap.expr.end() || uit->second.poisoned) {
      fail.where = "u_col";
      fail.link = (HighsInt)li;
      if (uit == amap.expr.end()) {
        fail.kind = "no-amap-entry";
        fail.col = lk.u_col;
      } else {
        auto dit = amap.dup.find(lk.u_col);
        if (dit != amap.dup.end() && !dit->second.z_ok) {
          using PC = AffinePrimalMap::PoisonCause;
          fail.kind = dit->second.z_cause == PC::kDuplicateColumn
                          ? "dup-chained-merge"
                      : dit->second.z_cause == PC::kForcingColumn
                          ? "dup-then-forcing-column"
                          : "dup-merged-var-nonaffine";
        } else if (dit != amap.dup.end() && !ucol_unique) {
          fail.kind = "dup-u-ambiguous-links";
        } else {
          fail.kind = poisonKind(uit->second);
        }
        fail.col = uit->second.cause_col >= 0 ? uit->second.cause_col
                                              : lk.u_col;
      }
      usable = false;
      return;
    }
    const auto& ue = uit->second;
    HighsLp::SdLink out_lk;
    HighsCDouble cst = 0.0;
    if (!transformForm(lk.expr_index, lk.expr_value, out_lk.expr_index,
                       out_lk.expr_value, cst)) {
      // Expr unmappable: sound only if the term vanishes anyway.
      if (ue.lin.empty() && ue.constant == 0.0) {
        ++links_zero;
        continue;
      }
      fail.where = "link-expr";
      fail.link = (HighsInt)li;
      usable = false;
      return;
    }
    if (ue.lin.empty()) {
      // lambda fully fixed at c: the whole term is the linear base
      // contribution  c * expr_orig  (= c * (form + shift)), or zero.
      if (ue.constant == 0.0) {
        ++links_zero;
      } else {
        for (size_t k = 0; k < out_lk.expr_index.size(); ++k)
          base_acc[out_lk.expr_index[k]] +=
              HighsCDouble(ue.constant) * out_lk.expr_value[k];
        base_cst += HighsCDouble(ue.constant) * cst;
        ++links_folded;
      }
      continue;
    }
    // MIRROR OF THE lambda-FIXED BRANCH ABOVE, for the OTHER factor.
    //
    // z_p = lambda_p * (C_p x).  The branch above folds the term when the
    // LAMBDA factor recovers to a constant; this one folds it when the EXPR
    // factor does.  An empty transformed index list is exactly that condition
    // and not a proxy for it: transformForm pushes every column's affine
    // recovery through, a presolve-FIXED column recovers to a constant and so
    // lands in `cst` rather than in the index list.  (Equivalently, it is the
    // only way deriveSdBlockAndCorners can see e_lo == e_hi, since
    // formInterval derives a degenerate interval only when every column of
    // the form is individually fixed.)
    //
    // With the expr equal to the constant `cst`, z_p = cst * lambda_p is
    // LINEAR: it needs no McCormick estimator, no z column and no facet.
    // Compose with lambda's own affine recovery  lambda_p = ue.constant +
    // sum_k ue.lin[k].second * w_k  -- the exact mirror of what the branch
    // above does with the expr's form and shift.
    //
    // WHY THIS IS NOT TERM-DROPPING (the rule the coverage gate enforces):
    // the term is not discarded, it is MOVED into the base form, exactly and
    // at every feasible point.  Only a term we cannot ESTIMATE may not be
    // dropped; this one we can represent exactly.
    //
    // Leaving it un-folded was not unsound -- the resulting facets over a
    // degenerate box are exact -- but it spent a z column and two redundant
    // facets per link, and, because corners are assembled from the surviving
    // link list, put the pair into every corner row as well.
    if (out_lk.expr_index.empty()) {
      if (double(cst) == 0.0) {
        // z_p is identically zero whatever lambda does.
        ++links_zero;
      } else {
        base_cst += cst * ue.constant;
        for (const auto& t : ue.lin)
          base_acc[t.first] += cst * t.second;
        ++links_expr_folded;
      }
      continue;
    }
    if (ue.lin.size() != 1) {
      // Multi-column affine lambda recovery: exactly representable via
      // the link's u-form vectors, but only the aggregate-root consumer
      // (SdRootAggregate) reads them -- the projected-cuts
      // separator is single-column.  The separator is never armed for
      // aggregate_root templates (HighsSeparation/HighsMipSolver gate),
      // so store the composed form there and fail closed elsewhere.
      if (!src.aggregate_root) {
        fail.where = "u_col";
        fail.link = (HighsInt)li;
        fail.kind = "multi-column-u-recovery";
        fail.col = lk.u_col;
        usable = false;
        return;
      }
      out_lk.u_col = -1;  // sentinel: single-column consumers bail
      out_lk.u_scale = 0.0;
      out_lk.u_form_index.reserve(ue.lin.size());
      out_lk.u_form_value.reserve(ue.lin.size());
      for (const auto& t : ue.lin) {
        out_lk.u_form_index.push_back(t.first);
        out_lk.u_form_value.push_back(t.second);
      }
      out_lk.u_shift = ue.constant;
    } else {
      out_lk.u_col = ue.lin[0].first;
      out_lk.u_scale = ue.lin[0].second;
      // Affine recovery lambda = c + s*z keeps its constant ON the link
      // (u_shift), so u remains the ORIGINAL lambda and the lambda-space
      // bounds below merge without offset.  (Folding c*expr into the base
      // and merging unshifted bounds into the (lambda - c) box was
      // inconsistent -- an invalid McCormick box whenever c != 0.)
      out_lk.u_shift = ue.constant;
    }
    out_lk.expr_shift = cst;
    out_lk.expr_lb = lk.expr_lb;
    out_lk.expr_ub = lk.expr_ub;
    out_lk.u_lb = lk.u_lb;
    out_lk.u_ub = lk.u_ub;
    // Compl-substituted estimator data: OPTIONAL candidates, so an
    // unmappable D_i y form just drops them for this link (sound --
    // unlike term-dropping).
    if (lk.has_compl_form) {
      HighsCDouble cst2 = 0.0;
      if (transformForm(lk.expr2_index, lk.expr2_value, out_lk.expr2_index,
                        out_lk.expr2_value, cst2)) {
        out_lk.has_compl_form = true;
        out_lk.compl_b = lk.compl_b;
        out_lk.expr2_shift = cst2;
        out_lk.expr2_lb = lk.expr2_lb;
        out_lk.expr2_ub = lk.expr2_ub;
      }
    }
    out.links.push_back(std::move(out_lk));
    ++links_kept;
  }
}

// links_kept == 0 with every link accounted for (zero/folded) is NOT a
// failure: all bilinear terms provably vanished (lambda fixed at 0) or
// folded into the base, so lin_sd DEGENERATES TO THE PURELY LINEAR ROW
//   base(v) >= -base_const
// over presolved columns -- valid outright, no z, no block, no EF.
// Keep the template with EMPTY links as the carrier; the rows delivery
// appends the base row and nothing else arms (separator and gate both
// key on links).  Measured population: most of the 21 formerly
// DISABLED instances (neos-1109824 809/809 zero, sorrell3 126k/126k).
// ... and the same case one more time: `src.links.empty()` means the template
// was BUILT with no bilinear terms (no lower-level row mentions a leader
// variable), so lin_sd is the purely linear base row from the outset --
// exactly the same delivered object as the all-links-vanished case above,
// reached without presolve having to remove anything.  Without that arm the
// mapped base form is computed and then dropped on the floor, and the root
// delivery sees an EMPTY presolved template.
//
// The base form is summed in double-double; lin_sd reads  base'w + sum_p z_p
// >= -base_const, so each coefficient is rounded with its residual paid on
// the side -base_const over the presolved column box [lower, upper]
// (highsRoundCoefficientOverBox), and base_const is rounded up.  A
// coefficient on a free column that is not a double disables the template.
void SdTemplateRemapper::publish(HighsLp::SdTemplate& dst,
                                 const std::vector<double>& lower,
                                 const std::vector<double>& upper) {
  if (usable &&
      (links_kept > 0 ||
       (src.aggregate_root &&
        (links_zero + links_folded + links_expr_folded > 0 ||
         src.links.empty())))) {
    out.base_index.clear();
    out.base_value.clear();
    HighsCDouble side = -(base_cst + src.base_const);
    for (const auto& t : base_acc) {
      // Same rule as transformForm: keep every nonzero.
      double a = 0.0;
      if (!highsRoundCoefficientOverBox(t.second, lower[t.first],
                                        upper[t.first], HighsCutSense::kGe, a,
                                        side)) {
        usable = false;
        fail.where = "base";
        fail.kind = "inexact-on-free-column";
        fail.col = t.first;
        return;
      }
      if (a == 0.0) continue;
      out.base_index.push_back(t.first);
      out.base_value.push_back(a);
    }
    out.base_const = -highsRoundCutRhs(side, HighsCutSense::kGe);
    dst = std::move(out);
  }
}

void SdTemplateRemapper::report(const HighsLogOptions& log_options,
                               const HighsLp::SdTemplate& dst) const {
  // Always-on disable report for the root-aggregation carrier: the user
  // decision on this path is "no SD rows at all when presolve breaks the
  // template, but MEASURE how often that happens" (docs/sd_aggregation.md).
  if (src.aggregate_root && !usable)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] template DISABLED by presolve: form %s "
                 "(link %d) mechanism %s first-offending-origcol %d; no "
                 "root aggregation\n",
                 fail.where ? fail.where : "unknown", (int)fail.link,
                 fail.kind ? fail.kind : "unknown", (int)fail.col);
  else if (src.aggregate_root && links_kept == 0 &&
           links_zero + links_folded + links_expr_folded > 0)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] all %d link(s) vanished under presolve "
                 "(%d zero, %d lambda-folded, %d expr-folded); lin_sd "
                 "degenerates to a LINEAR row\n",
                 (int)(links_zero + links_folded + links_expr_folded),
                 (int)links_zero, (int)links_folded, (int)links_expr_folded);
  // PARTIAL collapse was previously invisible: the line above fires only
  // when EVERY link vanishes (and the [sd-remap] stderr breakdown that once
  // showed it went with its log switch in the knob cull).
  // That is why a whole class of foldable links went unnoticed.  Report it
  // whenever anything collapsed.
  else if (src.aggregate_root && links_kept > 0 &&
           links_zero + links_folded + links_expr_folded > 0)
    highsLogUser(log_options, HighsLogType::kInfo,
                 "[sd-root-agg] %d of %d link(s) collapsed to linear "
                 "(%d zero, %d lambda-folded, %d expr-folded); %d bilinear "
                 "link(s) reach the EF\n",
                 (int)(links_zero + links_folded + links_expr_folded),
                 (int)src.links.size(), (int)links_zero, (int)links_folded,
                 (int)links_expr_folded, (int)links_kept);
}
}  // namespace

void HighsMipSolverData::remapSdTemplate() {
  const auto& src = mipsolver.orig_model_->bilevel_.sd_template;
  auto& dst = presolvedModel.bilevel_.sd_template;

  // Push the ORIGINAL template's forms through the affine postsolve map into presolved-space column
  // lists.  x_orig = P(z) is affine per column (except ForcingColumn /
  // DuplicateColumn recoveries -- poisoned, dropped conservatively), so
  //   a'x_orig = (composed)'z + constant
  // is exact at every feasible point.  Expr constants fold into base_const /
  // expr_shift; multiplier constants ride on the link as u_shift (kept
  // links) or fold into the base (fully fixed lambda, links_folded).
  // Always transforms FROM the immutable original template via
  // the cumulative stack, so restarts compose (same rule as the pairs).
  //
  // NOTE this deliberately builds `out` FRESH rather than using the
  // copy-then-overwrite idiom that remapCapBoundLinks
  // adopted after the obj_ratio omission. The trade is opposite here. Those
  // two carry exactly ONE index-bearing field, so a full copy is safe and
  // protects the scalar metadata. This template carries index-bearing data in
  // base_index/base_value and links, which are conditionally dropped when
  // their transform fails. Starting from a copy would leave the
  // ORIGINAL-space version of any such field in place on the failure path --
  // trading a missing-scalar bug for a stale-index bug, which is the far worse
  // of the two. Fresh-build plus explicit assignment of every scalar
  // (aggregate_root, base_const) is the right idiom for this one.
  // Same liveness rule as the call-site gate in runMipPresolve: a template
  // with a base form but no links still has to be pushed through the affine
  // map, because its base_index is exactly what the root delivery appends.
  // Guarding on `!src.links.empty()` here sent a base-only template to the
  // clear-everything fallback below -- sound (nothing is delivered) but it
  // threw away a perfectly mappable row, and it left the ACTUAL hazard in
  // place whenever the call-site gate had already let such a template
  // through unmapped.
  if (!src.links.empty() || !src.base_index.empty()) {
    dst = HighsLp::SdTemplate();
    SdTemplateRemapper remap(src);
    if (!remap.buildAffineMap(postSolveStack)) {
      if (src.aggregate_root)
        highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                     "[sd-root-agg] template DISABLED by presolve (affine map "
                     "unavailable); no root aggregation\n");
      return;
    }
    remap.mapBaseForm();
    remap.mapRowChannel();
    remap.publish(dst, presolvedModel.col_lower_, presolvedModel.col_upper_);
    // The remap only ever DROPS links relative to the original template
    // (see the CONTRACT on SdTemplate::links); a grown count would
    // mean a consumer-visible index-space invention.
    assert(dst.links.size() <= src.links.size());
    remap.report(mipsolver.options_mip_->log_options, dst);
    return;
  }

  // Fell through: a template with neither links nor a base form (the -R
  // carrier before anything is filled in).  There is nothing to map, so the
  // presolved copy is empty.  (A failed affine transform above also leaves
  // it empty: nothing sound can be salvaged per-link -- dropping a link
  // whose columns were transformed drops a bilinear TERM, and an incomplete
  // sum is not a valid inequality.)  Template consumers read the SOLVING
  // model only and have no fallback to orig_model_, so an empty template
  // means they stay silent rather than reverting to original-space indices.
  dst = HighsLp::SdTemplate();
}
