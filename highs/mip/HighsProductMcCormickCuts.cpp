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
#include <vector>

#include "Highs.h"
#include "lp_data/HConst.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsCutSafety.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"

// Reject a facet whose coefficient dynamism (max/min |a|) exceeds this.
// The McCormick multipliers are variable BOUNDS, so a huge-but-finite dual
// bound would reintroduce exactly the big-M rows this fork exists to avoid;
// one such (valid) facet hung the dual simplex, hence the tight 1e5 default
// (lowered from 1e8, 2026-08-02).
// (hang record + threshold sweep: docs/propagation_hardening.md)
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
  // Root-vs-node via the explicit root-eval window, NOT num_nodes == 0
  // (num_nodes reads 0 for every node of the FIRST plunge; the wrong
  // predicate must not be reintroduced -- docs/intersection_cuts.md).
  const bool atRoot = mip.mipdata_->root_eval_active_;

  // CONTRACT: the box is ALWAYS the GLOBAL domain, at the root and at
  // interior nodes alike.  A McCormick facet is only valid over the box its
  // multipliers (uhi/whi/ulo/wlo below) were taken from, so a global box
  // yields a globally valid facet, which is what the root sink (cutpool,
  // whole tree) requires.  Do NOT switch the node sink to a node-local box
  // without also making the root/node split exact.
  // (the wrong-Optimal trap behind this rule: docs/intersection_cuts.md)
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
  // Dense member scratch (all-zero / all-clear between facets; see header).
  cut_coeff_.assign(numCol, 0.0);
  cut_touch_mark_.assign(numCol, 0);
  cut_touched_.clear();

  // Emit one overestimator facet:  z - a_u*u - sum a_w*w_j <= rhs, given at
  // the current point the violation was already checked.  Column-keyed
  // accumulation folds coincident indices (u appearing in the expression,
  // etc.) via the dense scratch + touched-index pattern; entries that cancel
  // to 0 are still emitted, exactly like the old std::map accumulator.
  // Returns false on a numerically unreliable facet.
  auto emitFacet = [&](HighsInt z_col, HighsInt u_col, double a_u,
                       const std::vector<HighsInt>& e_idx,
                       const std::vector<double>& e_val, double a_w_scale,
                       double rhs) -> bool {
    auto addCoeff = [&](HighsInt c, double v) {
      if (!cut_touch_mark_[c]) {
        cut_touch_mark_[c] = 1;
        cut_touched_.push_back(c);
      }
      cut_coeff_[c] += v;
    };
    addCoeff(z_col, 1.0);
    addCoeff(u_col, -a_u);
    for (size_t k = 0; k < e_idx.size(); ++k)
      addCoeff(e_idx[k], -a_w_scale * e_val[k]);

    // Ascending index order, as the map iteration produced.
    std::sort(cut_touched_.begin(), cut_touched_.end());
    cut_inds.clear();
    cut_vals.clear();
    for (const HighsInt c : cut_touched_) {
      cut_inds.push_back(c);
      cut_vals.push_back(cut_coeff_[c]);
      cut_coeff_[c] = 0.0;
      cut_touch_mark_[c] = 0;
    }
    cut_touched_.clear();
    // CONTRACT: the facet is in the <= form (a'x <= rhs), so dropping a
    // tiny term v*x_c is sound only after weakening the rhs by that term's
    // MINIMUM over a box valid wherever the cut applies:
    //   sum_{i!=c} a_i x_i = a'x - v*x_c <= rhs - min_box(v*x_c).
    // The box is [clo, cup] = the GLOBAL domain, valid at BOTH sinks.
    // Compensate ONLY when the shift is itself <= feastol, otherwise
    // KEEP the coefficient (sound AND exact) -- same policy as the
    // complementarity intersection cuts.  No finite minimum in the
    // needed direction -> the shift is inf, fails the test, and the
    // coefficient is kept rather than dropped uncompensated.
    // (rationale + measurements: docs/intersection_cuts.md)
    highsSafeDropTinyCoefficientsOverBox(cut_inds, cut_vals, rhs,
                                         HighsCutSense::kLe, clo, cup,
                                         /*tiny_tol=*/1e-11,
                                         /*max_shift=*/feastol);
    if (cut_inds.empty()) return false;
    double maxc = 0.0, minc = kHighsInf;
    for (double v : cut_vals) {
      maxc = std::max(maxc, std::abs(v));
      minc = std::min(minc, std::abs(v));
    }
    // HBS_PRODUCT_CUT_DIAG=1 dumps every facet considered, accepted or not.
    // Kept permanently, not temporary (why: docs/propagation_hardening.md).
    // Free when the variable is unset.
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
      highsIntervalAddBoxedTerm(t.expr_value[k], clo[c], cup[c], wlo, whi);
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
