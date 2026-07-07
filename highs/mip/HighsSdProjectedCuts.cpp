/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsSdProjectedCuts.cpp
 * @brief z-free lazy separation of a strong-duality projected cut.
 */

#include "mip/HighsSdProjectedCuts.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <vector>

#include "Highs.h"
#include "lp_data/HConst.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"

static double sdProjCutMaxDynamism() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_DYN");
    return p ? std::atof(p) : 1e8;
  }();
  return v;
}

// Diagnostic (HIGHS_SD_PROJ_STATS=1): how often the separator fired, how
// many cuts it added, and how many were at the root vs nodes -- tells
// churn (many node cuts) from a stable set (few, mostly root).
struct SdProjStats {
  long calls = 0, root_cuts = 0, node_cuts = 0, satisfied = 0, invalid = 0;
  const bool enabled = std::getenv("HIGHS_SD_PROJ_STATS") != nullptr;
  ~SdProjStats() {
    if (enabled && calls)
      std::fprintf(stderr,
                   "[sd-proj] calls %ld root-cuts %ld node-cuts %ld "
                   "already-satisfied %ld invalid %ld\n",
                   calls, root_cuts, node_cuts, satisfied, invalid);
  }
};
static SdProjStats sdstats;

void HighsSdProjectedCuts::separateLpSolution(
    HighsLpRelaxation& lpRelaxation, HighsLpAggregator& /*lpAggregator*/,
    HighsTransformedLp& /*transLp*/, HighsCutPool& cutpool) {
  const HighsMipSolver& mip = lpRelaxation.getMipSolver();
  // The template lives on orig_model_ in original-column space; the SD cut
  // requires presolve OFF to fire (presolve transforms away ~half the
  // base-form columns -- remapSdTemplate measured this and disables the
  // template under presolve).  The num_col guard below enforces that the
  // solving model still matches the original indexing.
  const HighsLp::HighsSdTemplate& tmpl = mip.orig_model_->sd_template_;
  if (tmpl.links.empty()) return;

  static const bool enabled = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_CUTS");
    return !p || std::atoi(p) != 0;
  }();
  if (!enabled) return;

  // Template indices are original-space and not remapped by presolve.  The
  // solving model_ is a copy of orig_model_ with IDENTICAL column indexing
  // when presolve is off (the mode's precondition), so the indices are
  // valid against model_'s solution/domain even though model_ != orig_model_
  // as pointers.  Guard on matching column count: the template indices are
  // original-space and only valid when the solving model was not reduced
  // (presolve off).  If presolve reduced columns, do not fire.
  if (mip.model_->num_col_ != mip.orig_model_->num_col_) return;

  Highs& lp = lpRelaxation.getLpSolver();
  const HighsSolution& sol = lp.getSolution();
  const HighsInt numCol = mip.numCol();
  if ((HighsInt)sol.col_value.size() < numCol) return;

  const double feastol = mip.mipdata_->feastol;
  const bool atRoot = (mip.mipdata_->num_nodes == 0);
  // Node-level re-derivation churns (the z-free relaxation violates the SD
  // inequality almost everywhere, so a cut is separated every node);
  // default to root-only pooling and let the pool re-select/age, as the
  // globalized cuts do.  HIGHS_SD_PROJ_NODE=1 re-enables node separation.
  // Node separation IS wanted here: with fixed root bounds the cut is not
  // re-violated at children, but as redcost fixing tightens u and node
  // domains tighten x, the re-derived (stronger) cut can cut the node
  // point.  Default on; HIGHS_SD_PROJ_NODE=0 restricts to root.
  static const bool node_ok = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_NODE");
    return !p || std::atoi(p) != 0;
  }();
  if (!atRoot && !node_ok) return;
  if (atRoot &&
      cutpool.getNumAvailableCuts() > mip.options_mip_->mip_pool_soft_limit)
    return;
  ++sdstats.calls;

  const HighsDomain& dom = mip.mipdata_->getDomain();
  if ((HighsInt)dom.col_lower_.size() < numCol) return;
  const std::vector<double>& clo = dom.col_lower_;
  const std::vector<double>& cup = dom.col_upper_;

  // The strong-duality VI is  base + sum_i lambda_i*(C_i x) <= 0  (call the
  // LHS the "gap": >= 0 on the whole relaxation by weak duality, = 0 at
  // bilevel-feasible points).  Linearize each bilinear term by a McCormick
  // UNDERestimator UE_i <= lambda_i*(C_i x); then base + sum UE_i <=
  // base + sum lambda(Cx), so the cut  base + sum UE_i <= 0  is satisfied
  // at every bilevel-feasible point (where base + sum lambda(Cx) = 0) and
  // is violated at a relaxation point when base + sum UE_i > 0.  Picking
  // the LARGER (tighter) underestimator per term maximizes the chance of a
  // violation while staying valid.
  //
  // Assemble  LHS = base_lin + sum UE_i  as coeff'v + constant; the cut is
  // LHS <= 0, violated when LHS(v*) > feastol.
  std::map<HighsInt, double> coeff;
  double constant = tmpl.base_const;
  for (size_t k = 0; k < tmpl.base_index.size(); ++k)
    coeff[tmpl.base_index[k]] += tmpl.base_value[k];

  bool ok = true;
  for (const auto& link : tmpl.links) {
    if (link.u_col < 0 || link.u_col >= numCol) {
      ok = false;
      break;
    }
    double wlo = 0.0, whi = 0.0, w_val = 0.0;
    bool bad = false;
    for (size_t k = 0; k < link.expr_index.size(); ++k) {
      const HighsInt c = link.expr_index[k];
      if (c < 0 || c >= numCol) {
        bad = true;
        break;
      }
      const double a = link.expr_value[k];
      const double lo_t = a > 0 ? a * clo[c] : a * cup[c];
      const double hi_t = a > 0 ? a * cup[c] : a * clo[c];
      wlo = (std::abs(lo_t) >= kHighsInf || std::abs(wlo) >= kHighsInf)
                ? -kHighsInf : wlo + lo_t;
      whi = (std::abs(hi_t) >= kHighsInf || std::abs(whi) >= kHighsInf)
                ? kHighsInf : whi + hi_t;
      w_val += a * sol.col_value[c];
    }
    if (bad) {
      ok = false;
      break;
    }
    if (link.expr_ub < whi) whi = link.expr_ub;
    if (link.expr_lb > wlo) wlo = link.expr_lb;

    double ulo = clo[link.u_col];
    double uhi = cup[link.u_col];
    if (link.u_lb > ulo) ulo = link.u_lb;
    if (link.u_ub < uhi) uhi = link.u_ub;
    const double u_val = sol.col_value[link.u_col];

    // McCormick estimator of z = u*w folded into the SD-cut LHS.  Two
    // variants, chosen by HIGHS_SD_PROJ_OVER, so the harness (validity at
    // the feasible reference) + the root-bound measurement decide which is
    // correct rather than a hand-derived sign:
    //
    //   default (underestimator, LHS = base + sum UE, cut LHS <= 0)
    //   OVER=1  (overestimator, matching static -R's first OE:
    //            z <= whi*u + ulo*w - ulo*whi ; cut base + sum OE >= 0)
    static const bool over = [] {
      const char* p = std::getenv("HIGHS_SD_PROJ_OVER");
      return p && std::atoi(p) != 0;
    }();
    if (!over) {
      // UNDERestimators: UE1=ulo*w+wlo*u-ulo*wlo, UE2=uhi*w+whi*u-uhi*whi.
      const bool h1 = ulo > -kHighsInf && wlo > -kHighsInf;
      const bool h2 = uhi < kHighsInf && whi < kHighsInf;
      if (!h1 && !h2) { ok = false; break; }
      const double v1 = h1 ? ulo * w_val + wlo * u_val - ulo * wlo : -kHighsInf;
      const double v2 = h2 ? uhi * w_val + whi * u_val - uhi * whi : -kHighsInf;
      if (h1 && (!h2 || v1 >= v2)) {
        for (size_t k = 0; k < link.expr_index.size(); ++k)
          coeff[link.expr_index[k]] += ulo * link.expr_value[k];
        coeff[link.u_col] += wlo;
        constant += -ulo * wlo;
      } else {
        for (size_t k = 0; k < link.expr_index.size(); ++k)
          coeff[link.expr_index[k]] += uhi * link.expr_value[k];
        coeff[link.u_col] += whi;
        constant += -uhi * whi;
      }
    } else {
      // OVERestimators (static -R form): z <= OE.
      //   OE1 = uhi*w + wlo*u - uhi*wlo   (needs uhi, wlo finite)
      //   OE2 = whi*u + ulo*w - ulo*whi   (needs ulo, whi finite; -R's first)
      const bool h1 = uhi < kHighsInf && wlo > -kHighsInf;
      const bool h2 = ulo > -kHighsInf && whi < kHighsInf;
      if (!h1 && !h2) { ok = false; break; }
      const double v1 = h1 ? uhi * w_val + wlo * u_val - uhi * wlo : kHighsInf;
      const double v2 = h2 ? whi * u_val + ulo * w_val - ulo * whi : kHighsInf;
      if (h1 && (!h2 || v1 <= v2)) {
        for (size_t k = 0; k < link.expr_index.size(); ++k)
          coeff[link.expr_index[k]] += wlo * link.expr_value[k];
        coeff[link.u_col] += uhi;
        constant += -uhi * wlo;
      } else {
        for (size_t k = 0; k < link.expr_index.size(); ++k)
          coeff[link.expr_index[k]] += ulo * link.expr_value[k];
        coeff[link.u_col] += whi;
        constant += -ulo * whi;
      }
    }
  }
  if (!ok) return;

  // Underestimator: cut is (base + sum UE) <= 0, violated if LHS > tol.
  // Overestimator: cut is (base + sum OE) >= 0, violated if LHS < -tol.
  static const bool over_sign = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_OVER");
    return p && std::atoi(p) != 0;
  }();
  double act = constant;
  for (const auto& [c, v] : coeff)
    if (std::abs(v) > 1e-11) act += v * sol.col_value[c];
  const bool violated = over_sign ? (act < -feastol) : (act > feastol);
  if (!violated) {  // self-gate, add nothing
    ++sdstats.satisfied;
    return;
  }

  // Cut LHS = coeff'v + constant.  Pool stores a'v <= rhs.
  //   underestimator: LHS <= 0  ->  coeff'v <= -constant   (a=coeff)
  //   overestimator:  LHS >= 0  ->  -coeff'v <= constant   (a=-coeff)
  const double sgn = over_sign ? -1.0 : 1.0;
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double maxc = 0.0, minc = kHighsInf;
  for (const auto& [c, v] : coeff) {
    if (std::abs(v) <= 1e-11) continue;
    inds.push_back(c);
    vals.push_back(sgn * v);
    maxc = std::max(maxc, std::abs(v));
    minc = std::min(minc, std::abs(v));
  }
  if (inds.empty()) return;
  if (maxc > minc * sdProjCutMaxDynamism()) return;
  const double rhs = sgn * (-constant);

  // Per-cut validity check against a known bilevel-feasible reference
  // (HIGHS_COMPL_CUT_CHECK_SOL): the cut a'v <= rhs MUST hold there.  A
  // violation means the cut is invalid (a derivation bug) -- don't add it.
  static const std::vector<double>& ref = [] () -> const std::vector<double>& {
    static std::vector<double> r;
    if (const char* p = std::getenv("HIGHS_COMPL_CUT_CHECK_SOL")) {
      std::ifstream in(p);
      double v;
      while (in >> v) r.push_back(v);
    }
    return r;
  }();
  if ((HighsInt)ref.size() >= numCol) {
    double lhs = 0.0;
    for (size_t i = 0; i < inds.size(); ++i) lhs += vals[i] * ref[inds[i]];
    if (lhs > rhs + 1e-6) {
      std::fprintf(stderr,
                   "[sd-proj] INVALID cut: violates reference by %.3g "
                   "(atRoot=%d over=%d) -- not adding\n",
                   lhs - rhs, (int)atRoot, (int)over_sign);
      ++sdstats.invalid;
      return;
    }
  }

  if (atRoot) {
    cutpool.addCut(mip, inds.data(), vals.data(),
                   static_cast<HighsInt>(inds.size()), rhs,
                   /*integral=*/false, /*propagate=*/false,
                   /*extractCliques=*/false);
    ++sdstats.root_cuts;
  } else {
    lpRelaxation.addLocalCut(inds.data(), vals.data(),
                             static_cast<HighsInt>(inds.size()), rhs);
    ++sdstats.node_cuts;
  }
}
