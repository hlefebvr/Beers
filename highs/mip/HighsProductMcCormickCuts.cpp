/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsProductMcCormickCuts.cpp
 * @brief Lazy McCormick separation for registered bilinear product links.
 */

#include "mip/HighsProductMcCormickCuts.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>

#include "Highs.h"
#include "lp_data/HConst.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"

// Reject a facet whose coefficient dynamism (max/min |a|) exceeds this.
//
// DEFAULT LOWERED 1e8 -> 1e5 (2026-08-02) after this separator was found to
// HANG the solver. The McCormick multipliers here are variable BOUNDS
// (`uhi`/`whi`/`ulo`/`wlo` below), so a dual variable with a huge-but-finite
// upper bound puts that bound straight into the row as a coefficient -- i.e.
// this separator quietly reintroduces the big-M rows the whole fork exists to
// avoid (see the opening of highs/bilevel/docs/propagation_hardening.md), and
// 1e8 was far too loose to catch it.
//
// Measured on general20-20-10-20-20-4 (-r lp-lp -R -j 1, links registered via
// HBS_PRODUCT_PROP=1): the run emits exactly ONE distinct facet, dynamism
// 7.22e5, carrying a_w = 721836 taken from a lambda upper bound, as a
// node-local cut. It is mathematically valid -- plain McCormick from
// (uhi - u)(w - wlo) >= 0 -- but adding it drives stock HiGHS's dual simplex
// into a repeated factorSolveError/rebuildRefactor cycle that never returns.
// Sweep: 1e8/1e7/1e6 hang, 1e5 and below clean.
//
// Cost of the tighter default, measured over the instances where links
// actually register: 2AP05-1, K5020W01.KNP and bmilplib_310_10 emit no facets
// at either threshold; 2AP05-13 emits 6 and keeps all 6 at 1e5 (their
// dynamism is already below it). Node counts identical in every case. So on
// the corpus tested this rejects only the pathological facet. NOTE this is a
// 4-instance sample -- a full-corpus A/B is still owed before treating the
// separator's value at this threshold as settled.
//
// This mitigates the symptom, not the underlying fragility: a VALID row
// should not be able to hang the simplex, so there is a stock-HiGHS
// robustness bug here too. Refusing to hand it big-M rows is the right move
// for this fork regardless.
static double productCutMaxDynamism() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_PRODUCT_CUT_DYN");
    return p ? std::atof(p) : 1e5;
  }();
  return v;
}

void HighsProductMcCormickCuts::separateLpSolution(
    HighsLpRelaxation& lpRelaxation, HighsLpAggregator& /*lpAggregator*/,
    HighsTransformedLp& /*transLp*/, HighsCutPool& cutpool) {
  const HighsMipSolver& mip = lpRelaxation.getMipSolver();
  const auto& data = mip.model_->bilevel_.product;
  const auto& triples = data.triples;
  if (triples.empty()) return;

  static const bool enabled = [] {
    const char* p = std::getenv("HIGHS_PRODUCT_CUTS");
    return !p || std::atoi(p) != 0;
  }();
  if (!enabled) return;

  // Column-space check. Either the triples were remapped into this model's
  // space by remapProductTriples() (presolve on), or they are still in the
  // publisher's space and the width must match exactly (presolve off).
  // NOTE: comparing model_ against orig_model_ does NOT work as a guard --
  // HPresolve::okSetInput repoints model_ at presolvedModel unconditionally,
  // even for a no-op presolve, so that test rejects every run and silently
  // disables this separator.
  if (data.published_num_col < 0 ||
      mip.model_->num_col_ != data.published_num_col) {
    // Announce the refusal once. A silent column-space refusal disables this
    // separator for the whole solve, which is indistinguishable from "the
    // feature simply never helped" -- the failure mode the old
    // model_ != orig_model_ guard produced.
    static std::atomic<bool> reported{false};
    if (std::getenv("HBS_PRODUCT_PROP_DEBUG") && !reported.exchange(true))
      std::fprintf(stderr,
                   "[product-cuts] REFUSED: model has %d columns but the "
                   "triples were published/remapped against %d -- separator "
                   "disabled for this solve\n",
                   (int)mip.model_->num_col_, (int)data.published_num_col);
    return;
  }

  Highs& lp = lpRelaxation.getLpSolver();
  const HighsSolution& sol = lp.getSolution();
  if ((HighsInt)sol.col_value.size() < mip.numCol()) return;

  const HighsInt numCol = mip.numCol();
  const double feastol = mip.mipdata_->feastol;
  // Root-vs-node via the explicit root-eval window, NOT num_nodes == 0:
  // num_nodes is only flushed after a plunge completes, so it reads 0 for
  // every node of the FIRST plunge -- those calls would take the root branch
  // and POOL their facets globally.  That is the same wrong-Optimal trap that
  // was fixed in HighsSdProjectedCuts.cpp and HighsComplementarityCuts.cpp;
  // it is not a soundness bug HERE only because the box below is global (so
  // the facet is globally valid at either sink), but the predicate is wrong
  // regardless and must not be reintroduced.
  const bool atRoot = mip.mipdata_->root_eval_active_;

  // Box is ALWAYS the GLOBAL domain -- at the root and at interior nodes
  // alike.  A McCormick facet is only valid over the box its multipliers
  // (uhi/whi/ulo/wlo below) were taken from, so a global box yields a
  // globally valid facet, which is what the root sink (cutpool.addCut,
  // pooled for the whole tree) requires.  The node sink (addLocalCut) is
  // subtree-only and would ALSO accept a tighter node-local box, but do NOT
  // switch this to the node LP bounds without also making the root/node
  // split exact: with the old num_nodes == 0 predicate above, first-plunge
  // nodes took the ROOT sink, and a node-local box there pools a facet that
  // is invalid outside the plunge -- exactly the wrong-Optimal bug fixed in
  // the two separators named above.
  const HighsDomain& dom = mip.mipdata_->getDomain();
  if ((HighsInt)dom.col_lower_.size() < numCol) return;
  const std::vector<double>& clo = dom.col_lower_;
  const std::vector<double>& cup = dom.col_upper_;

  const HighsInt cut_limit =
      mip.options_mip_->mip_complementarity_cut_limit > 0
          ? mip.options_mip_->mip_complementarity_cut_limit
          : 10;
  if (atRoot &&
      cutpool.getNumAvailableCuts() > mip.options_mip_->mip_pool_soft_limit)
    return;

  std::vector<HighsInt> cut_inds;
  std::vector<double> cut_vals;
  HighsInt cutsAdded = 0;

  // Emit one overestimator facet:  z - a_u*u - sum a_w*w_j <= rhs, given at
  // the current point the violation was already checked.  Column-keyed
  // accumulation folds coincident indices (u appearing in the expression,
  // etc.).  Returns false on a numerically unreliable facet.
  auto emitFacet = [&](HighsInt z_col, HighsInt u_col, double a_u,
                       const std::vector<HighsInt>& e_idx,
                       const std::vector<double>& e_val, double a_w_scale,
                       double rhs) -> bool {
    std::map<HighsInt, double> coeff;
    coeff[z_col] += 1.0;
    coeff[u_col] += -a_u;
    for (size_t k = 0; k < e_idx.size(); ++k)
      coeff[e_idx[k]] += -a_w_scale * e_val[k];

    cut_inds.clear();
    cut_vals.clear();
    double maxc = 0.0, minc = kHighsInf;
    for (const auto& cv : coeff) {
      const HighsInt c = cv.first;
      const double v = cv.second;
      if (std::abs(v) <= 1e-11) {
        // Exactly zero: nothing to compensate (and 0 * inf would be NaN).
        if (v == 0.0) continue;
        // The facet is in the <= form (a'x <= rhs, see above), so dropping a
        // term v*x_c is sound only after weakening the rhs by that term's
        // MINIMUM over a box valid wherever the cut applies:
        //   sum_{i!=c} a_i x_i = a'x - v*x_c <= rhs - min_box(v*x_c).
        // The box is [clo, cup] = the GLOBAL domain (see its declaration
        // above), which is valid at BOTH sinks -- the root pool and the
        // node-local cut.  Dropping uncompensated is not covered by the
        // dynamism guard below, which bounds only the RETAINED coefficient
        // band, never (dropped coefficient x reachable value).
        // The compensation is a WEAKENING, so it is only worth paying when it
        // is provably immaterial: compensate ONLY when the shift is itself
        // <= feastol, and otherwise KEEP the coefficient (sound AND exact).
        // Same policy as HighsComplementarityCuts::buildCut -- see the long
        // note there for why "always keep" is the wrong answer (a retained
        // 1e-10 coefficient trips the dynamism screen below and costs the
        // whole facet).  No finite minimum in the needed direction ->
        // std::abs(mn) is inf, which fails the test, so the coefficient is
        // kept rather than dropped uncompensated.
        //
        // This branch is unexercised on the measured corpus: every
        // coefficient reaching it is exactly 0.0 and takes the fast path
        // above, so this site performs zero compensations and zero keeps.
        // It is kept consistent with the complementarity site regardless.
        const double mn = v > 0 ? v * clo[c] : v * cup[c];
        if (std::abs(mn) <= feastol) {
          rhs -= mn;
          continue;
        }
      }
      cut_inds.push_back(c);
      cut_vals.push_back(v);
      maxc = std::max(maxc, std::abs(v));
      minc = std::min(minc, std::abs(v));
    }
    if (cut_inds.empty()) return false;
    // HBS_PRODUCT_CUT_DIAG=1 dumps every facet considered, accepted or not.
    // Kept (not temporary): this separator is known to be able to hang the
    // solver by emitting a big-M row, the dynamism default above is tuned off
    // a 4-instance sample, and both facts mean the next person here will want
    // to see exactly what is being emitted. Free when the variable is unset.
    if (std::getenv("HBS_PRODUCT_CUT_DIAG")) {
      static std::atomic<long> nemit{0};
      const long n = ++nemit;
      const bool rejected = maxc > minc * productCutMaxDynamism();
      if (n <= 40 || n % 200 == 0)
        std::fprintf(stderr,
                     "[cutdiag] #%ld nodes=%lld root=%d %s z=%d u=%d nnz=%d "
                     "maxc=%.6g minc=%.6g dyn=%.3g rhs=%.6g a_u=%.6g "
                     "a_w=%.6g\n",
                     n, (long long)mip.mipdata_->num_nodes, (int)atRoot,
                     rejected ? "REJECT" : "ACCEPT", (int)z_col, (int)u_col,
                     (int)cut_inds.size(), maxc, minc, maxc / minc, rhs, a_u,
                     a_w_scale);
    }
    if (maxc > minc * productCutMaxDynamism()) return false;

    if (atRoot) {
      cutpool.addCut(mip, cut_inds.data(), cut_vals.data(),
                     static_cast<HighsInt>(cut_inds.size()), rhs,
                     HighsCutSense::kLe,
                     /*integral=*/false, /*propagate=*/false,
                     /*extractCliques=*/false);
    } else {
      // The facet is derived in the <= form (see the comment above).
      lpRelaxation.addLocalCut(cut_inds.data(), cut_vals.data(),
                               static_cast<HighsInt>(cut_inds.size()), rhs,
                               HighsCutSense::kLe);
    }
    ++cutsAdded;
    return true;
  };

  for (const auto& t : triples) {
    if (cutsAdded >= cut_limit) break;
    if (t.z_col < 0 || t.z_col >= numCol || t.u_col < 0 || t.u_col >= numCol)
      continue;

    // Expression activity bounds [wlo, whi] over the current box.
    double wlo = 0.0, whi = 0.0;
    bool bad = false;
    for (size_t k = 0; k < t.expr_index.size(); ++k) {
      const HighsInt c = t.expr_index[k];
      if (c < 0 || c >= numCol) {
        bad = true;
        break;
      }
      const double v = t.expr_value[k];
      if (v == 0.0) continue;  // 0 * inf bound would be NaN
      const double lo_term = v > 0 ? v * clo[c] : v * cup[c];
      const double hi_term = v > 0 ? v * cup[c] : v * clo[c];
      wlo = (std::abs(lo_term) >= kHighsInf || std::abs(wlo) >= kHighsInf)
                ? -kHighsInf
                : wlo + lo_term;
      whi = (std::abs(hi_term) >= kHighsInf || std::abs(whi) >= kHighsInf)
                ? kHighsInf
                : whi + hi_term;
    }
    if (bad) continue;

    // Tighten with externally supplied expression bounds (e.g. root-LP
    // max/min of a'x, far tighter than interval arithmetic and valid at
    // every node since the node relaxation is a subset).  Both sources are
    // valid, so take the tightest.
    if (t.expr_ub < whi) whi = t.expr_ub;
    if (t.expr_lb > wlo) wlo = t.expr_lb;

    const double ulo = clo[t.u_col];
    const double uhi = cup[t.u_col];

    // Values at the current LP point.
    const double z_val = sol.col_value[t.z_col];
    const double u_val = sol.col_value[t.u_col];
    double w_val = 0.0;
    for (size_t k = 0; k < t.expr_index.size(); ++k)
      w_val += t.expr_value[k] * sol.col_value[t.expr_index[k]];

    // OE1: z <= uhi*w + wlo*u - uhi*wlo
    if (uhi < kHighsInf && wlo > -kHighsInf) {
      const double bound = uhi * w_val + wlo * u_val - uhi * wlo;
      if (z_val > bound + feastol)
        emitFacet(t.z_col, t.u_col, /*a_u=*/wlo, t.expr_index, t.expr_value,
                  /*a_w_scale=*/uhi, /*rhs=*/-uhi * wlo);
    }
    // OE2: z <= ulo*w + whi*u - ulo*whi
    if (cutsAdded < cut_limit && ulo > -kHighsInf && whi < kHighsInf) {
      const double bound = ulo * w_val + whi * u_val - ulo * whi;
      if (z_val > bound + feastol)
        emitFacet(t.z_col, t.u_col, /*a_u=*/whi, t.expr_index, t.expr_value,
                  /*a_w_scale=*/ulo, /*rhs=*/-ulo * whi);
    }
  }
}
