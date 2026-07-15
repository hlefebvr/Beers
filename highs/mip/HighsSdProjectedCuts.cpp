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
  long refine_lps = 0, refine_wins = 0;
  const bool enabled = std::getenv("HIGHS_SD_PROJ_STATS") != nullptr;
  ~SdProjStats() {
    if (enabled && calls)
      std::fprintf(stderr,
                   "[sd-proj] calls %ld root-cuts %ld node-cuts %ld "
                   "already-satisfied %ld invalid %ld refine-lps %ld "
                   "refine-wins %ld\n",
                   calls, root_cuts, node_cuts, satisfied, invalid,
                   refine_lps, refine_wins);
  }
};
static SdProjStats sdstats;

void HighsSdProjectedCuts::separateLpSolution(
    HighsLpRelaxation& lpRelaxation, HighsLpAggregator& /*lpAggregator*/,
    HighsTransformedLp& /*transLp*/, HighsCutPool& cutpool) {
  const HighsMipSolver& mip = lpRelaxation.getMipSolver();
  // Template source.  Row-carried templates (base_row >= 0) live on the
  // SOLVING model in ITS index space: with presolve on they were remapped
  // there by remapSdTemplate (protected carrier rows, pure index remap);
  // with presolve off the solving model's copy carries the install indices
  // unchanged.  Legacy column-list templates live on orig_model_ in
  // original-column space and require presolve OFF (presolve transforms
  // away ~half the base-form columns); the num_col guard enforces that.
  const bool row_mode = mip.model_->sd_template_.base_row >= 0;
  // Mapped column-list templates (presolve_transform) live on the SOLVING
  // model in presolved coordinates (produced by remapSdTemplate's affine
  // transform); legacy column-list templates live on orig_model_ and
  // require presolve OFF (num_col guard).
  const bool mapped_mode =
      !row_mode && mip.model_->sd_template_.presolve_transform &&
      !mip.model_->sd_template_.links.empty();
  const HighsLp::HighsSdTemplate& tmpl =
      (row_mode || mapped_mode) ? mip.model_->sd_template_
                                : mip.orig_model_->sd_template_;
  if (tmpl.links.empty()) return;

  static const bool enabled = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_CUTS");
    return !p || std::atoi(p) != 0;
  }();
  if (!enabled) return;

  if (!row_mode && !mapped_mode &&
      mip.model_->num_col_ != mip.orig_model_->num_col_)
    return;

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
  // Dry-out: SD cuts are optimality cuts against the DUAL bound; if the
  // bound has not improved over the last HIGHS_SD_DRYOUT added cuts, the
  // remaining gap is not SD-linearizable at the points being visited
  // (xuLarge: needs branching; rndgraph: structural) and further
  // separation is churn -- stop for the rest of the solve.  Any bound
  // improvement re-arms the counter, so productive phases (clique root,
  // hp1/K5030 node cuts) are unaffected.
  static const HighsInt dryout_limit = [] {
    const char* p = std::getenv("HIGHS_SD_DRYOUT");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)12;
  }();
  {
    HighsMipSolverData& md = *mip.mipdata_;
    const double tol =
        mip.mipdata_->feastol * std::max(1.0, std::abs(md.sd_dryout_ref_bound_));
    if (md.lower_bound > md.sd_dryout_ref_bound_ + tol) {
      md.sd_dryout_ref_bound_ = md.lower_bound;
      md.sd_cuts_since_gain_ = 0;
    }
    if (md.sd_cuts_since_gain_ >= dryout_limit) return;
  }
  ++sdstats.calls;

  const HighsDomain& dom = mip.mipdata_->getDomain();
  if ((HighsInt)dom.col_lower_.size() < numCol) return;
  const std::vector<double>& clo = dom.col_lower_;
  const std::vector<double>& cup = dom.col_upper_;

  // McCormick estimator variant, chosen by HIGHS_SD_PROJ_OVER.  The
  // root-bound measurement (BOBILib clique/normalClique40-70-1, lp-lp)
  // decided it: the OVERestimator variant matches static -R and closes the
  // root gap with a single cut, while the underestimator LHS satisfies
  // base + sum UE <= base + sum u*(Cx) <= 0 at EVERY relaxation point by
  // weak duality, so that cut can never be violated (measured: 118/118
  // separation calls "already-satisfied", bound frozen).
  //
  //   default (overestimator, matching static -R's first OE:
  //            z <= whi*u + ulo*w - ulo*whi ; cut base + sum OE >= 0)
  //   OVER=0  (underestimator, LHS = base + sum UE, cut LHS <= 0;
  //            provably inert for this base form, kept for A/B only)
  static const bool over = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_OVER");
    return !p || std::atoi(p) != 0;
  }();
  // Dynamic bound refinement (over mode; HIGHS_SD_REFINE=0 disables): when
  // the box-bound cut is slack but the TRUE bilinear SD gap at the point is
  // violated, tighter expr bounds can convert the miss into a cut.  The
  // per-link McCormick slack  est_i - u_i*(C_i x)  says exactly which links'
  // loose bounds are responsible, so refine in slack order until the cut
  // goes violated or the per-call LP budget (HIGHS_SD_REFINE_K) runs out.
  static const bool refine_enabled = [] {
    const char* p = std::getenv("HIGHS_SD_REFINE");
    return !p || std::atoi(p) != 0;
  }();
  static const HighsInt refine_k = [] {
    const char* p = std::getenv("HIGHS_SD_REFINE_K");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)32;
  }();

  // Phase 1: evaluate.  Per link, merge the McCormick box from the live
  // domain, the template bounds and any refined bounds, pick the tighter
  // estimator at the current point, and accumulate the cut activity plus
  // the true bilinear gap (base + sum u_i*(C_i x) at the point -- needs no
  // bounds; tells whether refinement can possibly help).
  struct LinkEval {
    const HighsLp::HighsSdLink* lk;
    HighsInt k;                    // link index (refiner key)
    double u_val, w_val;
    double ulo, uhi, wlo, whi;
    // compl-substituted candidate data (v = D_i y at the point, boxed);
    // meaningful only when lk->has_compl_form
    double v_val = 0.0, vlo = 0.0, vhi = 0.0;
    double est;                    // chosen estimator value at the point
  };
  // Chosen-candidate coefficients: contribution = u_coeff*u + w_scale*w +
  // v_scale*v + cconst, where u/w/v are the link's multiplier, expr and
  // expr2 (D_i y) values.  Used for both the value (evaluation/refine) and
  // the assembly, so the enumeration cannot drift between the two.
  struct Cand {
    double value;
    double u_coeff, w_scale, v_scale, cconst;
  };
  auto chooseCand = [&](const LinkEval& e) -> Cand {
    if (over) {
      Cand best{kHighsInf, 0, 0, 0, 0};
      auto consider = [&](bool ok, double u_coeff, double w_scale,
                          double v_scale, double cconst) {
        if (!ok) return;
        const double val = u_coeff * e.u_val + w_scale * e.w_val +
                           v_scale * e.v_val + cconst;
        if (val < best.value) best = {val, u_coeff, w_scale, v_scale, cconst};
      };
      // Classic McCormick facets of z = u*w:
      //   OE1 = uhi*w + wlo*u - uhi*wlo,  OE2 = ulo*w + whi*u - ulo*whi
      consider(e.uhi < kHighsInf && e.wlo > -kHighsInf, e.wlo, e.uhi, 0.0,
               -e.uhi * e.wlo);
      consider(e.ulo > -kHighsInf && e.whi < kHighsInf, e.whi, e.ulo, 0.0,
               -e.ulo * e.whi);
      // Compl-substituted candidates: at bilevel-feasible points
      // z = b*u - u*v (v = D_i y), so overestimating z means
      // UNDERestimating u*v:  UE1 = ulo*v + vlo*u - ulo*vlo,
      // UE2 = uhi*v + vhi*u - uhi*vhi.  Validity of the aggregated cut is
      // claimed only at bilevel-feasible points, so candidates valid THERE
      // are admissible.  Empty expr2 (D_i = 0) gives v = vlo = vhi = 0 and
      // the exact candidate z = b*u.
      // OPT-IN (default OFF): on miblp_20_20_50_0110_15_5 (lp-lp,
      // row-pair reformulation, <= rows) the c1 candidate cuts off the
      // known optimum (-245.5 converged vs -285.8 true) even though every
      // ingredient checks out in isolation (b matches the model rhs, C+D
      // reconstruct the rows exactly, indices are global, the McCormick
      // underestimator algebra is standard).  Root cause open -- suspect
      // the pair/dual semantics on this reformulation variant differ from
      // the lambda_i*r_i=0 assumption.  Candidates were performance-neutral
      // on all measured families, so nothing is lost by gating them.
      static const bool compl_cands = [] {
        const char* p = std::getenv("HIGHS_SD_COMPL_CANDS");
        return p && std::atoi(p) != 0;
      }();
      if (compl_cands && e.lk->has_compl_form) {
        static const bool c1_on = [] {
          const char* p = std::getenv("HIGHS_SD_COMPL_C1");
          return !p || std::atoi(p) != 0;
        }();
        static const bool c2_on = [] {
          const char* p = std::getenv("HIGHS_SD_COMPL_C2");
          return !p || std::atoi(p) != 0;
        }();
        const double b = e.lk->compl_b;
        consider(c1_on && e.ulo > -kHighsInf && e.vlo > -kHighsInf, b - e.vlo,
                 0.0, -e.ulo, e.ulo * e.vlo);
        consider(c2_on && e.uhi < kHighsInf && e.vhi < kHighsInf, b - e.vhi,
                 0.0, -e.uhi, e.uhi * e.vhi);
      }
      return best;
    }
    // Underestimator mode (legacy A/B): classic facets only.
    Cand best{-kHighsInf, 0, 0, 0, 0};
    auto consider = [&](bool ok, double u_coeff, double w_scale,
                        double cconst) {
      if (!ok) return;
      const double val = u_coeff * e.u_val + w_scale * e.w_val + cconst;
      if (val > best.value) best = {val, u_coeff, w_scale, 0.0, cconst};
    };
    consider(e.ulo > -kHighsInf && e.wlo > -kHighsInf, e.wlo, e.ulo,
             -e.ulo * e.wlo);
    consider(e.uhi < kHighsInf && e.whi < kHighsInf, e.whi, e.uhi,
             -e.uhi * e.whi);
    return best;
  };
  auto chooseEst = [&](const LinkEval& e) -> double {
    return chooseCand(e).value;
  };

  // Row-mode: the carrier rows are MODEL rows of the solving LP, so their
  // activities come straight from the LP solution and their coefficients
  // from mipdata's row-wise matrix; expr_shift converts presolved row form
  // values back to ORIGINAL expr values (all template/refiner bounds are
  // original-space scalars).
  const HighsInt numModelRow = mip.numRow();
  if (row_mode) {
    if (tmpl.base_row >= numModelRow ||
        (HighsInt)sol.row_value.size() <= tmpl.base_row)
      return;
    for (const auto& link : tmpl.links)
      if (link.expr_row < 0 || link.expr_row >= numModelRow) return;
  }

  double base_act = tmpl.base_const;
  if (row_mode) {
    base_act += sol.row_value[tmpl.base_row] + tmpl.base_shift;
  } else {
    for (size_t k = 0; k < tmpl.base_index.size(); ++k) {
      const HighsInt c = tmpl.base_index[k];
      if (c < 0 || c >= numCol) return;
      base_act += tmpl.base_value[k] * sol.col_value[c];
    }
  }

  HighsLp::HighsSdBoundRefiner* refiner = tmpl.refiner.get();

  // Two channels, two independent aggregated cuts: the row slicing
  // (tmpl.links, with refiner + compl candidates) and the column slicing
  // (tmpl.col_links -- the SAME bilinear block partitioned per leader
  // column, u = x_j, expr = C_.j' lambda; a different partition cannot be
  // mixed per-term with the row slicing, so it separates in parallel).
  // The column channel is over-mode only (its validity derivation is) and
  // empty for row-carried templates.
  for (int channel = 0; channel < 2; ++channel) {
  const std::vector<HighsLp::HighsSdLink>& ch_links =
      channel == 0 ? tmpl.links : tmpl.col_links;
  static const bool col_channel = [] {
    const char* p = std::getenv("HIGHS_SD_COL_CHANNEL");
    return !p || std::atoi(p) != 0;
  }();
  if (channel == 1 && (ch_links.empty() || !over || row_mode || !col_channel))
    break;
  bool channel_bad = false;

  std::vector<LinkEval> evals;
  evals.reserve(ch_links.size());
  double act = base_act;
  double true_gap = base_act;
  for (size_t li = 0; li < ch_links.size(); ++li) {
    const auto& link = ch_links[li];
    if (link.u_col < 0 || link.u_col >= numCol) return;
    LinkEval e;
    e.lk = &link;
    e.k = (HighsInt)li;
    e.wlo = 0.0;
    e.whi = 0.0;
    e.w_val = 0.0;
    if (row_mode) {
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      mip.mipdata_->getRow(link.expr_row, len, inds, vals);
      for (HighsInt k = 0; k < len; ++k) {
        const HighsInt c = inds[k];
        if (c < 0 || c >= numCol) return;
        const double a = vals[k];
        const double lo_t = a > 0 ? a * clo[c] : a * cup[c];
        const double hi_t = a > 0 ? a * cup[c] : a * clo[c];
        e.wlo = (std::abs(lo_t) >= kHighsInf || std::abs(e.wlo) >= kHighsInf)
                    ? -kHighsInf : e.wlo + lo_t;
        e.whi = (std::abs(hi_t) >= kHighsInf || std::abs(e.whi) >= kHighsInf)
                    ? kHighsInf : e.whi + hi_t;
      }
      // Shift the presolved-form box and value into original expr space.
      if (e.wlo > -kHighsInf) e.wlo += link.expr_shift;
      if (e.whi < kHighsInf) e.whi += link.expr_shift;
      e.w_val = sol.row_value[link.expr_row] + link.expr_shift;
    } else {
      for (size_t k = 0; k < link.expr_index.size(); ++k) {
        const HighsInt c = link.expr_index[k];
        if (c < 0 || c >= numCol) return;
        const double a = link.expr_value[k];
        const double lo_t = a > 0 ? a * clo[c] : a * cup[c];
        const double hi_t = a > 0 ? a * cup[c] : a * clo[c];
        e.wlo = (std::abs(lo_t) >= kHighsInf || std::abs(e.wlo) >= kHighsInf)
                    ? -kHighsInf : e.wlo + lo_t;
        e.whi = (std::abs(hi_t) >= kHighsInf || std::abs(e.whi) >= kHighsInf)
                    ? kHighsInf : e.whi + hi_t;
        e.w_val += a * sol.col_value[c];
      }
      // Mapped templates carry the affine transform constant in expr_shift
      // (0 for legacy): original expr value = presolved form + shift.
      if (link.expr_shift != 0.0) {
        if (e.wlo > -kHighsInf) e.wlo += link.expr_shift;
        if (e.whi < kHighsInf) e.whi += link.expr_shift;
        e.w_val += link.expr_shift;
      }
    }
    if (link.expr_ub < e.whi) e.whi = link.expr_ub;
    if (link.expr_lb > e.wlo) e.wlo = link.expr_lb;
    if (refiner && channel == 0) {
      e.whi = std::min(e.whi, refiner->exprUb(e.k));
    } else if (refiner && channel == 1) {
      // Dual-form OBBT bounds: what makes the column channel bite (the
      // live lambda domain box is [0, inf)).
      if (refiner->colLo(e.k) > e.wlo) e.wlo = refiner->colLo(e.k);
      if (refiner->colHi(e.k) < e.whi) e.whi = refiner->colHi(e.k);
    }

    // Compl-substituted candidate data: v = D_i y at the point, boxed from
    // the live domain (+ shift), merged with the template bounds.
    if (link.has_compl_form) {
      for (size_t k = 0; k < link.expr2_index.size(); ++k) {
        const HighsInt c = link.expr2_index[k];
        if (c < 0 || c >= numCol) return;
        const double a = link.expr2_value[k];
        const double lo_t = a > 0 ? a * clo[c] : a * cup[c];
        const double hi_t = a > 0 ? a * cup[c] : a * clo[c];
        e.vlo = (std::abs(lo_t) >= kHighsInf || std::abs(e.vlo) >= kHighsInf)
                    ? -kHighsInf : e.vlo + lo_t;
        e.vhi = (std::abs(hi_t) >= kHighsInf || std::abs(e.vhi) >= kHighsInf)
                    ? kHighsInf : e.vhi + hi_t;
        e.v_val += a * sol.col_value[c];
      }
      if (link.expr2_shift != 0.0) {
        if (e.vlo > -kHighsInf) e.vlo += link.expr2_shift;
        if (e.vhi < kHighsInf) e.vhi += link.expr2_shift;
        e.v_val += link.expr2_shift;
      }
      if (link.expr2_ub < e.vhi) e.vhi = link.expr2_ub;
      if (link.expr2_lb > e.vlo) e.vlo = link.expr2_lb;
    }

    // u is the ORIGINAL multiplier value; mapped templates recover it as
    // u_scale * z[u_col] (scale 1 elsewhere).  Domain box scales (and
    // swaps for negative scale) before merging the original-space
    // template bounds.
    const double us = link.u_scale;
    if (us >= 0) {
      e.ulo = us * clo[link.u_col];
      e.uhi = us * cup[link.u_col];
    } else {
      e.ulo = us * cup[link.u_col];
      e.uhi = us * clo[link.u_col];
    }
    if (link.u_lb > e.ulo) e.ulo = link.u_lb;
    if (link.u_ub < e.uhi) e.uhi = link.u_ub;
    if (refiner && channel == 0) {
      const double rlb = refiner->uLb(e.k);
      if (rlb > e.ulo) e.ulo = rlb;
    }
    e.u_val = us * sol.col_value[link.u_col];

    e.est = chooseEst(e);
    if (std::abs(e.est) >= kHighsInf) {  // no valid estimator for this link
      channel_bad = true;                // an incomplete sum is not a cut
      break;
    }
    act += e.est;
    true_gap += e.u_val * e.w_val;
    evals.push_back(e);
  }

  if (channel_bad) continue;

  bool violated = over ? (act < -feastol) : (act > feastol);

  // Phase 2: refine.  Only worthwhile when the true bilinear gap is
  // violated (otherwise NO bound choice can produce a violated cut at this
  // point -- skip, that is the xuLarge regime).  Greedy in McCormick-slack
  // order; each refined bound persists in the refiner, so later calls (and
  // deeper nodes) start from the tightened box.
  if (!violated && over && refiner && refine_enabled &&
      true_gap < -feastol) {
    std::vector<size_t> order(evals.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return (evals[a].est - evals[a].u_val * evals[a].w_val) >
             (evals[b].est - evals[b].u_val * evals[b].w_val);
    });
    HighsInt lps = 0;
    for (size_t oi = 0; oi < order.size() && lps < refine_k; ++oi) {
      LinkEval& e = evals[order[oi]];
      const double slack = e.est - e.u_val * e.w_val;
      if (slack <= feastol) break;  // sorted: nothing useful remains
      bool improved = false;
      if (channel == 0) {
        // Row channel: expr upper bound first (usually the bigger lever),
        // then the lambda lower bound (the (8b)-over-(9) tightening).
        if (!refiner->exprUbDone(e.k)) {
          const double nb = refiner->refineExprUb(e.k);
          ++lps;
          ++sdstats.refine_lps;
          if (nb < e.whi) {
            e.whi = nb;
            improved = true;
          }
        } else if (!refiner->uLbDone(e.k)) {
          const double nl = refiner->refineULb(e.k);
          ++lps;
          ++sdstats.refine_lps;
          if (nl > e.ulo) {
            e.ulo = nl;
            improved = true;
          }
        } else {
          continue;  // both bound LPs already attempted
        }
      } else {
        // Column channel: one visit solves both dual-form bound LPs.
        if (refiner->colDone(e.k)) continue;
        refiner->refineCol(e.k);
        lps += 2;
        sdstats.refine_lps += 2;
        if (refiner->colLo(e.k) > e.wlo) {
          e.wlo = refiner->colLo(e.k);
          improved = true;
        }
        if (refiner->colHi(e.k) < e.whi) {
          e.whi = refiner->colHi(e.k);
          improved = true;
        }
      }
      if (improved) {
        const double est_new = chooseEst(e);
        act += est_new - e.est;
        e.est = est_new;
        if (over ? (act < -feastol) : (act > feastol)) {
          violated = true;
          ++sdstats.refine_wins;
          break;
        }
      }
    }
  }

  if (!violated) {  // self-gate, add nothing for this channel
    ++sdstats.satisfied;
    continue;
  }

  // Phase 3: assemble the chosen estimators into  coeff'v + constant.
  const bool over_sign = over;
  std::map<HighsInt, double> coeff;
  double constant = tmpl.base_const;
  if (row_mode) {
    HighsInt len;
    const HighsInt* inds_b;
    const double* vals_b;
    mip.mipdata_->getRow(tmpl.base_row, len, inds_b, vals_b);
    for (HighsInt k = 0; k < len; ++k) coeff[inds_b[k]] += vals_b[k];
    constant += tmpl.base_shift;
  } else {
    for (size_t k = 0; k < tmpl.base_index.size(); ++k)
      coeff[tmpl.base_index[k]] += tmpl.base_value[k];
  }
  for (const LinkEval& e : evals) {
    const auto& link = *e.lk;
    // Re-derive the chosen candidate through the SAME enumeration used for
    // evaluation (chooseCand), so value and assembly cannot drift.  (An
    // earlier hand-written OE1 assembly had the w/u coefficients swapped;
    // it never fired at the root -- OE1 needs a finite u upper bound --
    // but would have assembled an invalid node cut once redcost fixing
    // bounded a lambda.)
    const Cand cand = chooseCand(e);
    // w is the ORIGINAL expr value.  In row mode the model row carries the
    // presolved form (w = row form + expr_shift), so w_scale*w expands to
    // w_scale*(row coefficients) plus the constant w_scale*expr_shift.
    if (row_mode) {
      HighsInt len;
      const HighsInt* inds_r;
      const double* vals_r;
      mip.mipdata_->getRow(link.expr_row, len, inds_r, vals_r);
      for (HighsInt k = 0; k < len; ++k)
        coeff[inds_r[k]] += cand.w_scale * vals_r[k];
    } else {
      for (size_t k = 0; k < link.expr_index.size(); ++k)
        coeff[link.expr_index[k]] += cand.w_scale * link.expr_value[k];
    }
    constant += cand.cconst + cand.w_scale * link.expr_shift;
    // v = expr2 form (+ shift), only ever nonzero-scaled in over mode with
    // a compl-substituted candidate chosen.
    if (cand.v_scale != 0.0) {
      for (size_t k = 0; k < link.expr2_index.size(); ++k)
        coeff[link.expr2_index[k]] += cand.v_scale * link.expr2_value[k];
      constant += cand.v_scale * link.expr2_shift;
    }
    coeff[link.u_col] += cand.u_coeff * link.u_scale;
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
  if (inds.empty()) continue;
  if (maxc > minc * sdProjCutMaxDynamism()) continue;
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
  // In row mode the cut indices are presolved-space; the reference file is
  // original-space, so the check is only meaningful when presolve did not
  // reduce columns.
  const bool ref_space_ok =
      (!row_mode && !mapped_mode) ||
      mip.model_->num_col_ == mip.orig_model_->num_col_;
  if (ref_space_ok && (HighsInt)ref.size() >= numCol) {
    double lhs = 0.0;
    for (size_t i = 0; i < inds.size(); ++i) lhs += vals[i] * ref[inds[i]];
    if (lhs > rhs + 1e-6) {
      std::fprintf(stderr,
                   "[sd-proj] INVALID cut: violates reference by %.3g "
                   "(atRoot=%d over=%d) -- not adding\n",
                   lhs - rhs, (int)atRoot, (int)over_sign);
      ++sdstats.invalid;
      continue;
    }
  }

  if (atRoot) {
    cutpool.addCut(mip, inds.data(), vals.data(),
                   static_cast<HighsInt>(inds.size()), rhs,
                   /*integral=*/false, /*propagate=*/false,
                   /*extractCliques=*/false);
    ++sdstats.root_cuts;
    ++mip.mipdata_->sd_cuts_since_gain_;
  } else {
    lpRelaxation.addLocalCut(inds.data(), vals.data(),
                             static_cast<HighsInt>(inds.size()), rhs);
    ++sdstats.node_cuts;
    ++mip.mipdata_->sd_cuts_since_gain_;
  }
  }  // channel loop
}
