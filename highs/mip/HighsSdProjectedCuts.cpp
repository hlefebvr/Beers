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
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>

#include "Highs.h"
#include "lp_data/HConst.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsCutSafety.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "util/HighsCDouble.h"

static double sdProjCutMaxDynamism() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_DYN");
    return p ? std::atof(p) : 1e8;
  }();
  return v;
}

// Diagnostic (HIGHS_SD_PROJ_STATS=1): how often the separator fired, how
// many cuts it added, and how many were at the root vs nodes -- tells
// churn (many node cuts) from a stable set (few, mostly root).  Atomic:
// separation runs in MIP workers under parallel tree search.
struct SdProjStats {
  std::atomic<long> calls{0}, root_cuts{0}, node_cuts{0}, satisfied{0},
      invalid{0};
  std::atomic<long> refine_lps{0}, refine_wins{0}, retracted{0};
  std::atomic<long> refine_latched{0};
  // Largest number of consecutive dry (win-less) refine LPs that immediately
  // PRECEDED a win -- the empirical answer to "how big must the latch budget
  // be so it never cuts off a reachable win". If this stays small across
  // families, the latch is not a gamble.
  std::atomic<long> max_lps_to_win{0};
  // How many calls (and cuts) came from inside a SUB-MIP. The SD template is
  // deliberately carried into sub-MIPs by HighsLpRelaxation::loadModel
  // (sound; worth unmeasured -- see docs/misc.md).
  std::atomic<long> submip_calls{0}, submip_cuts{0};
  const bool enabled = std::getenv("HIGHS_SD_PROJ_STATS") != nullptr;
  ~SdProjStats() {
    if (enabled && calls.load())
      std::fprintf(stderr,
                   "[sd-proj] calls %ld root-cuts %ld node-cuts %ld "
                   "already-satisfied %ld invalid %ld refine-lps %ld "
                   "refine-wins %ld retracted %ld refine-latched %ld "
                   "max-lps-to-win %ld submip-calls %ld submip-cuts %ld\n",
                   calls.load(), root_cuts.load(), node_cuts.load(),
                   satisfied.load(), invalid.load(), refine_lps.load(),
                   refine_wins.load(), retracted.load(),
                   refine_latched.load(), max_lps_to_win.load(),
                   submip_calls.load(), submip_cuts.load());
  }
};
static SdProjStats sdstats;

namespace {

// Per-link evaluation state of one channel (see separateChannel's phase 1).
struct LinkEval {
  const HighsLp::HighsSdLink* lk;
  HighsInt k;                    // refiner key (ORIGINAL install position,
                                 // NOT the position in tmpl.links: the
                                 // remap may drop links, shifting
                                 // positions while the shared refiner's
                                 // slots stay put; -1 = no slot, refiner
                                 // returns no-information values)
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

Cand chooseCand(const LinkEval& e, const bool over) {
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
    // OPT-IN (default OFF) -- OPEN soundness question: on
    // miblp_20_20_50_0110_15_5 (lp-lp, row-pair reformulation, <= rows)
    // the c1 candidate cuts off the known optimum (-245.5 converged vs
    // -285.8 true); root cause open.  Do NOT enable by default until
    // resolved.  Candidates were performance-neutral where measured, so
    // nothing is lost by gating them.  (full record: docs/open_problems.md)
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
}

double chooseEst(const LinkEval& e, const bool over) {
  return chooseCand(e, over).value;
}

}  // namespace

// Per-call context: everything the extracted phases of separateLpSolution
// share.  The references are bound once per call; the trailing fields are
// filled in the original in-line order (box source, estimator mode and base
// activity only exist once the admission phases have passed).
struct HighsSdProjectedCuts::SepCtx {
  HighsLpRelaxation& lpRelaxation;
  HighsCutPool& cutpool;
  const HighsMipSolver& mip;
  const HighsSolution& sol;
  const HighsLp::HighsSdTemplate& tmpl;
  HighsInt numCol;
  double feastol;
  bool atRoot;
  bool provisional;
  bool row_mode;
  // Filled between the admission phases and the channel loop:
  bool over;             // estimator variant (HIGHS_SD_PROJ_OVER)
  bool use_local;        // node-LP box source in use (see separateLpSolution)
  const std::vector<double>* clo;  // McCormick box source
  const std::vector<double>* cup;
  double base_act;
  HighsLp::HighsSdBoundRefiner* refiner;
  // Does the NODE still contain the debug reference point?  Computed under
  // HIGHS_DEBUGSOL only; false otherwise.
  bool dbg_node_contains;
};

// Phase (a) -- provisional-root acceptance (HIGHS_SD_PROVISIONAL, default
// on): root SD cuts are optimality cuts whose worth shows in the BOUND.  The
// round loop resolved the LP between our calls, so check the cuts recorded
// last call: lifted -> accepted; not lifted -> RETRACT them from pool and LP
// before any tree is built, and strike.  Two strikes latch root SD
// separation off for this solve.  (rationale + measurements:
// docs/sd_lazy_modes.md)  Returns false when this call must not separate.
bool HighsSdProjectedCuts::provisionalVerdictPhase(SepCtx& ctx) {
  const HighsMipSolver& mip = ctx.mip;
  HighsLpRelaxation& lpRelaxation = ctx.lpRelaxation;
  HighsCutPool& cutpool = ctx.cutpool;
  const double feastol = ctx.feastol;
  const bool atRoot = ctx.atRoot;
  const bool provisional = ctx.provisional;
  HighsMipSolverData& md = *mip.mipdata_;
  if (provisional && !md.sd_pending_cuts_.empty()) {
    if (md.parallelLockActive()) {
      // Retraction is a serial-mode mechanism: under parallel tree search
      // the pending indices may refer to worker pools and the LP copies
      // are shared, so neither the verdict nor the retraction is
      // well-defined.  The cuts are valid inequalities -- accept them.
      md.sd_pending_cuts_.clear();
    } else if (atRoot &&
               !lpRelaxation.scaledOptimal(lpRelaxation.getStatus())) {
      // No usable objective to judge against.  Do NOT separate either:
      // adding more cuts would overwrite the recorded baseline and mix
      // verdict rounds (a later no-lift would then retract cuts that
      // demonstrably lifted).  Keep pending for the next call.
      return false;
    } else {
      // Observed bound: the resolved root LP objective while still at the
      // root; once the root loop has ended (pending outlived it -- the
      // stall path: unproven cuts otherwise ride into the whole tree), the
      // global dual bound at the first node call serves as the verdict.
      const double obs =
          atRoot ? lpRelaxation.getObjective() : md.lower_bound;
      const double tol =
          10.0 * feastol * std::max(1.0, std::abs(md.sd_pending_obj_));
      if (sdstats.enabled)
        std::fprintf(stderr,
                     "[sd-provisional] pending %d obj %.10g -> %.10g "
                     "(tol %.3g, %s) => %s\n",
                     (int)md.sd_pending_cuts_.size(), md.sd_pending_obj_,
                     obs, tol, atRoot ? "root" : "node",
                     obs > md.sd_pending_obj_ + tol ? "ACCEPT" : "RETRACT");
      if (obs > md.sd_pending_obj_ + tol) {
        md.sd_pending_cuts_.clear();  // lifted: accepted, keep
      } else {
        // Retract only entries whose pool slot still holds OUR cut: slots
        // can be aged out and reused between record and verdict (5x
        // performAging after root eval, OBBT pushes at nodes), and
        // retracting a reused slot would delete an unrelated valid cut.
        // The recorded slot generation identifies OUR cut exactly.
        std::vector<HighsInt> retract;
        for (const auto& pend : md.sd_pending_cuts_) {
          const HighsInt c = pend.first;
          if (cutpool.getSlotGeneration(c) != pend.second)
            continue;  // aged out / slot reused
          cutpool.retractCut(c);
          retract.push_back(c);
        }
        lpRelaxation.removePoolCuts(cutpool, retract);
        sdstats.retracted += (long)retract.size();
        md.sd_pending_cuts_.clear();
        md.sd_retract_obj_ = md.sd_pending_obj_;
        if (++md.sd_root_retract_strikes_ >= 2)
          md.sd_root_churn_latch_ = true;
        // Do NOT separate on the same call: the LP just returned to the
        // pre-cut vertex, so we would re-derive the very cuts we
        // retracted and re-add them unproven (if the root loop ends
        // before our next call, they ride into the whole tree -- the
        // stall this mechanism exists to prevent).
        return false;
      }
    }
  }
  if (provisional && atRoot && md.sd_root_churn_latch_) return false;
  // Same-vertex guard after a retraction: the removePoolCuts re-solve
  // returns the root LP to the pre-cut vertex, where separation would
  // re-derive the identical bound-neutral cut and burn the second strike
  // on zero new information.  Only try again once the root objective has
  // moved (another separator lifted it) -- that is a different vertex and
  // deserves the designed second chance.
  if (provisional && atRoot && md.sd_root_retract_strikes_ > 0 &&
      lpRelaxation.getObjective() <=
          md.sd_retract_obj_ +
              10.0 * feastol * std::max(1.0, std::abs(md.sd_retract_obj_)))
    return false;
  // A root retraction strike is direct evidence that the SD inequality
  // is bound-neutral on THIS instance; node re-derivations churn subtrees
  // the same way, so any strike also stops node separation.  Instances
  // whose node cuts pay are root-SLACK and cannot strike.
  // (measurements: docs/sd_lazy_modes.md)
  if (provisional && !atRoot && md.sd_root_retract_strikes_ > 0) return false;
  return true;
}

// Phase (b) -- node/pool/dry-out admission.  Returns false when this call
// must not separate.
bool HighsSdProjectedCuts::admissionPhase(SepCtx& ctx) {
  const HighsMipSolver& mip = ctx.mip;
  const bool atRoot = ctx.atRoot;
  // Node separation, default ON (HIGHS_SD_PROJ_NODE=0 restricts to root):
  // as redcost fixing tightens u and node domains tighten x, the re-derived
  // (stronger) cut can cut the node point; the provisional strikes and the
  // dry-out below keep the churn regimes in check.
  // (default history: docs/sd_lazy_modes.md)
  static const bool node_ok = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_NODE");
    return !p || std::atoi(p) != 0;
  }();
  if (!atRoot && !node_ok) return false;
  if (atRoot &&
      ctx.cutpool.getNumAvailableCuts() >
          mip.options_mip_->mip_pool_soft_limit)
    return false;
  // Dry-out: if the dual bound has not improved over the last
  // HIGHS_SD_DRYOUT added cuts, further separation is churn -- stop for the
  // rest of the solve.  Any bound improvement re-arms the counter.
  // (family rationale: docs/sd_lazy_modes.md)
  static const HighsInt dryout_limit = [] {
    const char* p = std::getenv("HIGHS_SD_DRYOUT");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)12;
  }();
  {
    HighsMipSolverData& md = *mip.mipdata_;
    const double ref = md.sd_dryout_ref_bound_.load(std::memory_order_relaxed);
    // ref == -inf is the unarmed state (initial, and re-set at each restart
    // since the objective offset changes the bound space): treat as improved
    // so the reference initializes.  The tol arithmetic must not touch the
    // infinite ref (feastol * inf -> ref + tol == NaN, which would make the
    // comparison permanently false and freeze the counter).
    const bool improved =
        ref == -kHighsInf ||
        md.lower_bound > ref + mip.mipdata_->feastol * std::max(1.0, std::abs(ref));
    if (improved) {
      // Racing workers may both take this branch; a double reset of the
      // counter is benign (the bound DID improve).
      md.sd_dryout_ref_bound_.store(md.lower_bound, std::memory_order_relaxed);
      md.sd_cuts_since_gain_.store(0, std::memory_order_relaxed);
      // A bound gain (branching, probe, other cuts) may open a region where
      // refinement newly pays; re-arm the refine latch too.
      md.sd_refine_micros_since_win_.store(0, std::memory_order_relaxed);
      md.sd_refine_lps_since_win_.store(0, std::memory_order_relaxed);
    }
    if (md.sd_cuts_since_gain_.load(std::memory_order_relaxed) >= dryout_limit)
      return false;
  }
  return true;
}

// Phase (c) -- one channel's evaluate / refine / assemble pass (see the
// channel enumeration in separateLpSolution).  Returns false to abort the
// remaining channels: invalid template data for this model, the old
// whole-function early return.
bool HighsSdProjectedCuts::separateChannel(SepCtx& ctx, const int channel) {
  const HighsMipSolver& mip = ctx.mip;
  HighsLpRelaxation& lpRelaxation = ctx.lpRelaxation;
  HighsCutPool& cutpool = ctx.cutpool;
  const HighsSolution& sol = ctx.sol;
  const HighsLp::HighsSdTemplate& tmpl = ctx.tmpl;
  const HighsInt numCol = ctx.numCol;
  const double feastol = ctx.feastol;
  const bool atRoot = ctx.atRoot;
  const bool row_mode = ctx.row_mode;
  const bool over = ctx.over;
  const std::vector<double>& clo = *ctx.clo;
  const std::vector<double>& cup = *ctx.cup;
  const double base_act = ctx.base_act;
  HighsLp::HighsSdBoundRefiner* refiner = ctx.refiner;

  const std::vector<HighsLp::HighsSdLink>& ch_links =
      channel == 0   ? tmpl.links
      : channel == 1 ? tmpl.col_links
                     : tmpl.pair_links;
  static const bool col_channel = [] {
    const char* p = std::getenv("HIGHS_SD_COL_CHANNEL");
    return p && std::atoi(p) != 0;
  }();
  static const bool pair_channel = [] {
    const char* p = std::getenv("HIGHS_SD_PAIR_CHANNEL");
    return p && std::atoi(p) != 0;
  }();
  if (channel > 0 && (ch_links.empty() || !over || row_mode ||
                      (channel == 1 && !col_channel) ||
                      (channel == 2 && !pair_channel)))
    return true;
  bool channel_bad = false;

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
  // Refinement latch: two thresholds, AND-combined -- latch only once BOTH a
  // wall-TIME floor (HIGHS_SD_REFINE_BUDGET_MS, default 1000) AND a
  // non-firing-LP-COUNT ceiling (HIGHS_SD_REFINE_MAX_LPS, default 16) have
  // been passed without a win; the time floor protects cheap refinement, the
  // count ceiling caps expensive refinement.  Either threshold set to 0
  // disables the latch.  Reset on win / bound gain.
  // (design rationale + measurements: docs/sd_lazy_modes.md)
  static const long refine_budget_us = [] {
    const char* p = std::getenv("HIGHS_SD_REFINE_BUDGET_MS");
    return p ? (long)std::atoi(p) * 1000L : 1000L * 1000L;
  }();
  static const HighsInt refine_max_lps = [] {
    const char* p = std::getenv("HIGHS_SD_REFINE_MAX_LPS");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)16;
  }();
  const bool refine_latch_on = refine_budget_us > 0 && refine_max_lps > 0;

  // OBBT push-back (HIGHS_SD_OBBT_PUSH, default on): a completed refine LP
  // is a GLOBALLY valid linear fact -- the side models are frozen global
  // relaxations of the KKT model, never touched by node bounds -- so push
  // it into the cut pool (propagate=true) and let domain propagation,
  // other separators and branching profit instead of keeping it private to
  // this separator's McCormick boxes.  Emitted at the synchronous refine
  // sites only (exactly once per bound: the refine loop checks !Done
  // before paying the LP); background-completed bounds still serve the
  // boxes but are not pushed (the worker thread must not touch the pool).
  // NOT counted against the SD dry-out: these are feasibility-valid
  // tightenings, not SD optimality cuts.
  static const bool obbt_push = [] {
    const char* p = std::getenv("HIGHS_SD_OBBT_PUSH");
    return !p || std::atoi(p) != 0;
  }();
  auto pushGlobalFact = [&](const std::vector<HighsInt>& inds,
                            const std::vector<double>& vals, double rhs,
                            HighsCutSense sense) {
    if (!obbt_push || inds.empty()) return;
    // addCut reorders its input arrays in place, so copy into the reusable
    // member buffers -- callers can then hand over the link's own vectors
    // without a fresh per-push copy.
    push_inds_.assign(inds.begin(), inds.end());
    push_vals_.assign(vals.begin(), vals.end());
    cutpool.addCut(mip, push_inds_.data(), push_vals_.data(),
                   (HighsInt)push_inds_.size(), rhs, sense,
                   /*integral=*/false, /*propagate=*/true,
                   /*extractCliques=*/false);
  };
  // expr form (current solving space) <= ub  /  >= lb; the template forms
  // carry the affine constant in expr_shift.  Empty forms (row-carried
  // links) fall through pushGlobalFact's empty guard.
  auto pushLinkExprUb = [&](const HighsLp::HighsSdLink& lk, double ub) {
    if (std::abs(ub) >= kHighsInf) return;
    pushGlobalFact(lk.expr_index, lk.expr_value, ub - lk.expr_shift,
                   HighsCutSense::kLe);
  };
  auto pushLinkExprLb = [&](const HighsLp::HighsSdLink& lk, double lb) {
    if (std::abs(lb) >= kHighsInf) return;
    pushGlobalFact(lk.expr_index, lk.expr_value, lb - lk.expr_shift,
                   HighsCutSense::kGe);
  };
  // lambda-space bound b on u = u_scale*z[u_col] + u_shift, rewritten as a
  // single-column cut on z (propagate=true makes it an effective bound).
  auto pushLinkUBound = [&](const HighsLp::HighsSdLink& lk, double b,
                            bool upper) {
    if (std::abs(b) >= kHighsInf || lk.u_scale == 0.0) return;
    const std::vector<HighsInt> ii{lk.u_col};
    const std::vector<double> vv{lk.u_scale};
    pushGlobalFact(ii, vv, b - lk.u_shift,
                   upper ? HighsCutSense::kLe : HighsCutSense::kGe);
  };

  // Phase 1: evaluate.  Per link, merge the McCormick box from the live
  // domain, the template bounds and any refined bounds, pick the tighter
  // estimator at the current point, and accumulate the cut activity plus
  // the true bilinear gap (base + sum u_i*(C_i x) at the point -- needs no
  // bounds; tells whether refinement can possibly help).
  std::vector<LinkEval> evals;
  evals.reserve(ch_links.size());
  double act = base_act;
  double true_gap = base_act;
  for (size_t li = 0; li < ch_links.size(); ++li) {
    const auto& link = ch_links[li];
    if (link.u_col < 0 || link.u_col >= numCol) return false;
    LinkEval e;
    e.lk = &link;
    e.k = link.refiner_key;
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
        if (c < 0 || c >= numCol) return false;
        highsIntervalAddBoxedTerm(vals[k], clo[c], cup[c], e.wlo, e.whi);
      }
      // Shift the presolved-form box and value into original expr space.
      if (e.wlo > -kHighsInf) e.wlo += link.expr_shift;
      if (e.whi < kHighsInf) e.whi += link.expr_shift;
      e.w_val = sol.row_value[link.expr_row] + link.expr_shift;
    } else {
      for (size_t k = 0; k < link.expr_index.size(); ++k) {
        const HighsInt c = link.expr_index[k];
        if (c < 0 || c >= numCol) return false;
        const double a = link.expr_value[k];
        if (a == 0.0) continue;  // 0 * inf bound would be NaN
        highsIntervalAddBoxedTerm(a, clo[c], cup[c], e.wlo, e.whi);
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
      const double rwlo = refiner->exprLb(e.k);
      if (rwlo > e.wlo) e.wlo = rwlo;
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
        if (c < 0 || c >= numCol) return false;
        const double a = link.expr2_value[k];
        if (a == 0.0) continue;  // 0 * inf bound would be NaN
        highsIntervalAddBoxedTerm(a, clo[c], cup[c], e.vlo, e.vhi);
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
    // u_scale * z[u_col] + u_shift (scale 1, shift 0 elsewhere).  Domain
    // box scales (and swaps for negative scale) and shifts before merging
    // the original-space template/refiner bounds -- all of which are
    // lambda-space and need u to BE lambda.
    const double us = link.u_scale;
    if (us >= 0) {
      e.ulo = us * clo[link.u_col];
      e.uhi = us * cup[link.u_col];
    } else {
      e.ulo = us * cup[link.u_col];
      e.uhi = us * clo[link.u_col];
    }
    if (link.u_shift != 0.0) {
      if (e.ulo > -kHighsInf) e.ulo += link.u_shift;
      if (e.uhi < kHighsInf) e.uhi += link.u_shift;
    }
    if (link.u_lb > e.ulo) e.ulo = link.u_lb;
    if (link.u_ub < e.uhi) e.uhi = link.u_ub;
    // Channel 2 shares the row links' lambda-corner slots via refiner_key
    // (u IS lambda_i there); its expr is a single leader column, so the
    // aggregate expr corners do not apply.
    if (refiner && (channel == 0 || channel == 2)) {
      const double rlb = refiner->uLb(e.k);
      if (rlb > e.ulo) e.ulo = rlb;
      const double rub = refiner->uUb(e.k);
      if (rub < e.uhi) e.uhi = rub;
    }
    e.u_val = us * sol.col_value[link.u_col] + link.u_shift;

    e.est = chooseEst(e, over);
    if (std::abs(e.est) >= kHighsInf) {  // no valid estimator for this link
      channel_bad = true;                // an incomplete sum is not a cut
      break;
    }
    act += e.est;
    true_gap += e.u_val * e.w_val;
    evals.push_back(e);
  }

  if (channel_bad) return true;

  bool violated = over ? (act < -feastol) : (act > feastol);

  // Phase 2: refine.  Only worthwhile when the true bilinear gap is
  // violated (otherwise NO bound choice can produce a violated cut at this
  // point -- skip, that is the xuLarge regime).  Greedy in McCormick-slack
  // order; each refined bound persists in the refiner, so later calls (and
  // deeper nodes) start from the tightened box.  Channel 2 requests no
  // LPs of its own: its only refinable bounds are the row links'
  // lambda corners, which channel 0 populates (and channel 2 reads via
  // refiner_key in phase 1).
  auto refineLatched = [&]() {
    return refine_latch_on &&
           mip.mipdata_->sd_refine_micros_since_win_.load(
               std::memory_order_relaxed) >= refine_budget_us &&
           mip.mipdata_->sd_refine_lps_since_win_.load(
               std::memory_order_relaxed) >= refine_max_lps;
  };
  const bool refine_latched = refineLatched();
  if (refine_latched) ++sdstats.refine_latched;
  if (!violated && over && refiner && refine_enabled && channel != 2 &&
      !refine_latched && true_gap < -feastol) {
    std::vector<size_t> order(evals.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return (evals[a].est - evals[a].u_val * evals[a].w_val) >
             (evals[b].est - evals[b].u_val * evals[b].w_val);
    });
    // Local OBBT (HIGHS_SD_LOCAL_OBBT, default OFF): when a link's four
    // global corner LPs are exhausted and the cut is still slack at a
    // NODE, re-solve min lambda_k with the node's lambda boxes imposed on
    // the dual block.  The boxes are the evals' merged u boxes (ORIGINAL
    // lambda space, node-local since the McCormick box source is the node
    // LP).  The result is subtree-valid only: it feeds THIS cut (added via
    // addLocalCut) and is never persisted, so it re-fires per call --
    // strictly budgeted by refine_k and opt-in.
    static const bool local_obbt = [] {
      const char* p = std::getenv("HIGHS_SD_LOCAL_OBBT");
      return p && std::atoi(p) != 0;
    }();
    std::vector<double> lam_lo, lam_hi;
    bool lam_built = false;
    HighsInt lps = 0;
    for (size_t oi = 0; oi < order.size() && lps < refine_k; ++oi) {
      // Latch checked LIVE (not just per call), so a futile call is stopped
      // mid-batch once the wall budget is burned; winners fire on their
      // first LP after a reset and never approach the budget.
      // (census + measurements: docs/sd_lazy_modes.md)
      if (refineLatched()) break;
      const HighsInt lps0 = lps;
      const auto refine_t0 = std::chrono::steady_clock::now();
      LinkEval& e = evals[order[oi]];
      const double slack = e.est - e.u_val * e.w_val;
      if (slack <= feastol) break;  // sorted: nothing useful remains
      bool improved = false;
      if (channel == 0) {
        // Row channel corner chain: expr upper bound first (usually the
        // bigger lever), then the lambda lower bound (the (8b)-over-(9)
        // tightening) -- these strengthen OE2 -- then the OE1 pair:
        // lambda upper bound and expr lower bound (OE1 needs BOTH finite,
        // so they only pay off together; uUb first since a finite lambda
        // ub also arms the pair channel).
        if (!refiner->exprUbDone(e.k)) {
          const double nb = refiner->refineExprUb(e.k);
          ++lps;
          ++sdstats.refine_lps;
          pushLinkExprUb(*e.lk, nb);
          if (nb < e.whi) {
            e.whi = nb;
            improved = true;
          }
        } else if (!refiner->uLbDone(e.k)) {
          const double nl = refiner->refineULb(e.k);
          ++lps;
          ++sdstats.refine_lps;
          pushLinkUBound(*e.lk, nl, /*upper=*/false);
          if (nl > e.ulo) {
            e.ulo = nl;
            improved = true;
          }
        } else if (!refiner->uUbDone(e.k)) {
          const double nu = refiner->refineUUb(e.k);
          ++lps;
          ++sdstats.refine_lps;
          pushLinkUBound(*e.lk, nu, /*upper=*/true);
          if (nu < e.uhi) {
            e.uhi = nu;
            improved = true;
          }
        } else if (!refiner->exprLbDone(e.k)) {
          const double nw = refiner->refineExprLb(e.k);
          ++lps;
          ++sdstats.refine_lps;
          pushLinkExprLb(*e.lk, nw);
          if (nw > e.wlo) {
            e.wlo = nw;
            improved = true;
          }
        } else if (local_obbt && !atRoot) {
          if (!lam_built) {
            lam_built = true;
            HighsInt maxkey = -1;
            for (const LinkEval& le : evals) maxkey = std::max(maxkey, le.k);
            lam_lo.assign(maxkey + 1, -kHighsInf);
            lam_hi.assign(maxkey + 1, kHighsInf);
            for (const LinkEval& le : evals)
              if (le.k >= 0) {
                lam_lo[le.k] = le.ulo;
                lam_hi[le.k] = le.uhi;
              }
          }
          const double nl = refiner->refineULbLocal(e.k, lam_lo, lam_hi);
          ++lps;
          ++sdstats.refine_lps;
          if (nl > e.ulo) {
            e.ulo = nl;
            improved = true;
          }
        } else {
          continue;  // all four corner LPs already attempted
        }
      } else {
        // Column channel: one visit solves both dual-form bound LPs.
        if (refiner->colDone(e.k)) continue;
        refiner->refineCol(e.k);
        lps += 2;
        sdstats.refine_lps += 2;
        pushLinkExprLb(*e.lk, refiner->colLo(e.k));
        pushLinkExprUb(*e.lk, refiner->colHi(e.k));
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
        const double est_new = chooseEst(e, over);
        act += est_new - e.est;
        e.est = est_new;
        if (over ? (act < -feastol) : (act > feastol)) {
          violated = true;
          ++sdstats.refine_wins;
          // Record how many dry LPs preceded this win, then re-arm the latch
          // (this budget was well spent).
          {
            const long dry = (long)mip.mipdata_->sd_refine_lps_since_win_.load(
                std::memory_order_relaxed);
            long prev = sdstats.max_lps_to_win.load(std::memory_order_relaxed);
            while (dry > prev && !sdstats.max_lps_to_win.compare_exchange_weak(
                                     prev, dry, std::memory_order_relaxed)) {
            }
          }
          mip.mipdata_->sd_refine_micros_since_win_.store(
              0, std::memory_order_relaxed);
          mip.mipdata_->sd_refine_lps_since_win_.store(
              0, std::memory_order_relaxed);
          break;
        }
      }
      // Charge this iteration's LP wall against the latch (live, so a futile
      // call is stopped mid-batch by the guard at the loop top). lps count is
      // kept in parallel purely for the max-lps-to-win diagnostic.
      if (lps > lps0) {
        const long us =
            std::chrono::duration_cast<std::chrono::microseconds>(
                std::chrono::steady_clock::now() - refine_t0)
                .count();
        mip.mipdata_->sd_refine_micros_since_win_.fetch_add(
            us, std::memory_order_relaxed);
        mip.mipdata_->sd_refine_lps_since_win_.fetch_add(
            lps - lps0, std::memory_order_relaxed);
      }
    }
    // Background prefetch (HIGHS_SD_REFINE_BG, default on): whatever the
    // synchronous budget could not pay is queued for the refiner's worker
    // thread, so the NEXT call -- same node or deeper -- starts from
    // tighter boxes without blocking separation.  Only when this call
    // ends unviolated: a violated call already got its cut.
    static const bool bg_prefetch = [] {
      const char* p = std::getenv("HIGHS_SD_REFINE_BG");
      return !p || std::atoi(p) != 0;
    }();
    static const HighsInt bg_max = [] {
      const char* p = std::getenv("HIGHS_SD_REFINE_BG_MAX");
      return p ? (HighsInt)std::atoi(p) : (HighsInt)32;
    }();
    // Respect the latch here too: the background worker solves the SAME
    // OBBT models under the refiner's mutex, so a futile prefetch batch
    // contends with foreground separation.  A winning call is already
    // `violated` and never prefetches, so gating on the latch costs
    // productive instances nothing.  (measurements: docs/sd_lazy_modes.md)
    const bool latched_now = refineLatched();
    if (bg_prefetch && !violated && !latched_now) {
      HighsInt queued = 0;
      for (size_t oi = 0; oi < order.size() && queued < bg_max; ++oi) {
        const LinkEval& pe = evals[order[oi]];
        if (pe.est - pe.u_val * pe.w_val <= feastol) break;
        refiner->requestAsync(channel == 0 ? 0 : 1, pe.k);
        ++queued;
      }
    }
  }

  if (!violated) {  // self-gate, add nothing for this channel
    ++sdstats.satisfied;
    return true;
  }

  // Phase 3: assemble the chosen estimators into  coeff'v + constant.
  // Column-keyed accumulation via the dense member scratch + touched-index
  // pattern (see the header); entries that cancel to 0 are still emitted,
  // exactly like the old std::map accumulator.
  const bool over_sign = over;
  cut_coeff_.assign(numCol, 0.0);
  cut_touch_mark_.assign(numCol, 0);
  cut_touched_.clear();
  auto addCoeff = [&](HighsInt c, double v) {
    if (!cut_touch_mark_[c]) {
      cut_touch_mark_[c] = 1;
      cut_touched_.push_back(c);
    }
    cut_coeff_[c] += v;
  };
  double constant = tmpl.base_const;
  if (row_mode) {
    HighsInt len;
    const HighsInt* inds_b;
    const double* vals_b;
    mip.mipdata_->getRow(tmpl.base_row, len, inds_b, vals_b);
    for (HighsInt k = 0; k < len; ++k) addCoeff(inds_b[k], vals_b[k]);
    constant += tmpl.base_shift;
  } else {
    for (size_t k = 0; k < tmpl.base_index.size(); ++k)
      addCoeff(tmpl.base_index[k], tmpl.base_value[k]);
  }
  for (const LinkEval& e : evals) {
    const auto& link = *e.lk;
    // Re-derive the chosen candidate through the SAME enumeration used for
    // evaluation (chooseCand), so value and assembly cannot drift.
    // (the swapped-coefficient near-miss behind this rule:
    // docs/sd_lazy_modes.md)
    const Cand cand = chooseCand(e, over);
    // w is the ORIGINAL expr value.  In row mode the model row carries the
    // presolved form (w = row form + expr_shift), so w_scale*w expands to
    // w_scale*(row coefficients) plus the constant w_scale*expr_shift.
    if (row_mode) {
      HighsInt len;
      const HighsInt* inds_r;
      const double* vals_r;
      mip.mipdata_->getRow(link.expr_row, len, inds_r, vals_r);
      for (HighsInt k = 0; k < len; ++k)
        addCoeff(inds_r[k], cand.w_scale * vals_r[k]);
    } else {
      for (size_t k = 0; k < link.expr_index.size(); ++k)
        addCoeff(link.expr_index[k], cand.w_scale * link.expr_value[k]);
    }
    constant += cand.cconst + cand.w_scale * link.expr_shift;
    // v = expr2 form (+ shift), only ever nonzero-scaled in over mode with
    // a compl-substituted candidate chosen.
    if (cand.v_scale != 0.0) {
      for (size_t k = 0; k < link.expr2_index.size(); ++k)
        addCoeff(link.expr2_index[k], cand.v_scale * link.expr2_value[k]);
      constant += cand.v_scale * link.expr2_shift;
    }
    // u = u_scale*z[u_col] + u_shift, so u_coeff*u expands to a column
    // coefficient plus a constant.
    addCoeff(link.u_col, cand.u_coeff * link.u_scale);
    constant += cand.u_coeff * link.u_shift;
  }

  // Cut LHS = coeff'v + constant.  Pool stores a'v <= rhs.
  //   underestimator: LHS <= 0  ->  coeff'v <= -constant   (a=coeff)
  //   overestimator:  LHS >= 0  ->  -coeff'v <= constant   (a=-coeff)
  const double sgn = over_sign ? -1.0 : 1.0;
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs = sgn * (-constant);
  // Ascending index order, as the map iteration produced.
  std::sort(cut_touched_.begin(), cut_touched_.end());
  for (const HighsInt c : cut_touched_) {
    inds.push_back(c);
    vals.push_back(sgn * cut_coeff_[c]);
  }
  // Dropping a tiny term from a'x <= rhs is only sound with rhs
  // compensation by the term's minimum over a valid box (the same box
  // source as the cut: global at the root, node LP bounds at nodes --
  // both valid wherever the cut applies).  Unbounded direction: no
  // finite minimum exists, keep the coefficient instead (max_shift ==
  // kHighsInf: any FINITE shift is accepted here, unlike the feastol cap
  // of the McCormick/complementarity sites).
  highsSafeDropTinyCoefficientsOverBox(inds, vals, rhs, HighsCutSense::kLe,
                                       clo, cup, /*tiny_tol=*/1e-11,
                                       /*max_shift=*/kHighsInf);
  if (inds.empty()) return true;
  double maxc = 0.0, minc = kHighsInf;
  for (double v : vals) {
    maxc = std::max(maxc, std::abs(v));
    minc = std::min(minc, std::abs(v));
  }
  if (maxc > minc * sdProjCutMaxDynamism()) return true;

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
  // The cut indices are always solving-model space now; the reference file is
  // original-space, so the check is only meaningful when presolve did not
  // reduce columns.
  const bool ref_space_ok =
      mip.model_->num_col_ == mip.orig_model_->num_col_;
#ifdef HIGHS_DEBUGSOL
  if (mip.mipdata_->debugSolution.debugSolActive) {
    const auto& dsol = mip.mipdata_->debugSolution.debugSolution;
    if ((HighsInt)dsol.size() >= numCol) {
      double lhs = 0.0;
      for (size_t i = 0; i < inds.size(); ++i) lhs += vals[i] * dsol[inds[i]];
      if (lhs > rhs + 1e-6)
        std::fprintf(stderr,
                     "[sd-proj/dbgsol] VIOLATED cut by %.6g (atRoot=%d over=%d "
                     "use_local=%d nodeContains=%d): lhs=%.10g rhs=%.10g\n",
                     lhs - rhs, (int)atRoot, (int)over_sign,
                     (int)ctx.use_local, (int)ctx.dbg_node_contains, lhs, rhs);
    }
  }
#endif
  if (ref_space_ok && (HighsInt)ref.size() >= numCol) {
    double lhs = 0.0;
    for (size_t i = 0; i < inds.size(); ++i) lhs += vals[i] * ref[inds[i]];
    if (lhs > rhs + 1e-6) {
      std::fprintf(stderr,
                   "[sd-proj] INVALID cut: violates reference by %.3g "
                   "(atRoot=%d over=%d) -- not adding\n",
                   lhs - rhs, (int)atRoot, (int)over_sign);
      ++sdstats.invalid;
      return true;
    }
  }

  if (atRoot) {
    const HighsInt cut_idx =
        cutpool.addCut(mip, inds.data(), vals.data(),
                       static_cast<HighsInt>(inds.size()), rhs,
                       HighsCutSense::kLe,
                       /*integral=*/false, /*propagate=*/false,
                       /*extractCliques=*/false);
    if (ctx.provisional && cut_idx >= 0 &&
        !mip.mipdata_->parallelLockActive()) {
      // Provisional until the next call sees the root LP objective lift
      // (see provisionalVerdictPhase).  The slot generation is recorded
      // so the verdict can tell whether the pool slot still holds this cut.
      // Root eval is serial, so the parallel guard is only a backstop.
      mip.mipdata_->sd_pending_cuts_.emplace_back(
          cut_idx, cutpool.getSlotGeneration(cut_idx));
      mip.mipdata_->sd_pending_obj_ = lpRelaxation.getObjective();
    }
    ++sdstats.root_cuts;
    if (mip.submip) ++sdstats.submip_cuts;
    ++mip.mipdata_->sd_cuts_since_gain_;
  } else {
    // (inds, vals, rhs) is the a'v <= rhs form derived above -- the same
    // form handed to the pool at the root.
    lpRelaxation.addLocalCut(inds.data(), vals.data(),
                             static_cast<HighsInt>(inds.size()), rhs,
                             HighsCutSense::kLe);
    ++sdstats.node_cuts;
    if (mip.submip) ++sdstats.submip_cuts;
    ++mip.mipdata_->sd_cuts_since_gain_;
  }
  return true;
}

void HighsSdProjectedCuts::separateLpSolution(
    HighsLpRelaxation& lpRelaxation, HighsLpAggregator& /*lpAggregator*/,
    HighsTransformedLp& /*transLp*/, HighsCutPool& cutpool) {
  const HighsMipSolver& mip = lpRelaxation.getMipSolver();
  // Template source: ALWAYS the SOLVING model, in ITS index space.  Both
  // surviving template forms are maintained there -- row-carried ones
  // (base_row >= 0) by presolve itself (protected carrier rows, indices
  // remapped and constant shifts accumulated at every reduction), mapped
  // column-list ones by remapSdTemplate's affine postsolve transform.  With
  // presolve off the solving model IS the original, so the installed indices
  // are already the right ones.
  //
  // There is deliberately NO fallback to orig_model_.  The legacy column-list
  // template that needed one -- original-space indices, presolve forced off,
  // admitted by a num_col equality check -- is gone, and reviving that path
  // would be unsound rather than merely weak: equal width does not imply an
  // identity mapping (presolve can complement or rescale a column in place),
  // so it would silently read unrelated columns.  If remapSdTemplate dropped
  // the template, the correct behaviour is to separate nothing.
  const bool row_mode = mip.model_->bilevel_.sd_template.base_row >= 0;
  const bool mapped_mode =
      !row_mode && mip.model_->bilevel_.sd_template.presolve_transform &&
      !mip.model_->bilevel_.sd_template.links.empty();
  const HighsLp::HighsSdTemplate& tmpl = mip.model_->bilevel_.sd_template;
  if (tmpl.links.empty()) return;
  if (!row_mode && !mapped_mode) return;

  static const bool enabled = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_CUTS");
    return !p || std::atoi(p) != 0;
  }();
  if (!enabled) return;

  Highs& lp = lpRelaxation.getLpSolver();
  const HighsSolution& sol = lp.getSolution();
  const HighsInt numCol = mip.numCol();
  if ((HighsInt)sol.col_value.size() < numCol) return;

  const double feastol = mip.mipdata_->feastol;
  // Root-vs-node via the explicit root-eval window, NOT num_nodes == 0:
  // num_nodes is only flushed after a plunge completes, so it reads 0 for
  // every node of the FIRST plunge -- those calls would take the root branch
  // (sound, global boxes, but pooled) and, worse, record provisional
  // baselines from node LP objectives, turning the verdict below into noise
  // strikes that latch productive node separation off.
  const bool atRoot = mip.mipdata_->root_eval_active_;

  // Provisional-root acceptance flag; the mechanism itself lives in
  // provisionalVerdictPhase.
  static const bool provisional = [] {
    const char* p = std::getenv("HIGHS_SD_PROVISIONAL");
    return !p || std::atoi(p) != 0;
  }();

  // Per-call context shared with the extracted phases (see SepCtx); the
  // trailing fields are filled below, in the original in-line order.
  SepCtx ctx{lpRelaxation, cutpool, mip,         sol,  tmpl,
             numCol,       feastol, atRoot,      provisional, row_mode};

  // (a) Provisional verdict / retraction and its strike latches.
  if (!provisionalVerdictPhase(ctx)) return;
  // (b) Node/pool/dry-out admission.
  if (!admissionPhase(ctx)) return;
  ++sdstats.calls;
  if (mip.submip) ++sdstats.submip_calls;

  const HighsDomain& dom = mip.mipdata_->getDomain();
  if ((HighsInt)dom.col_lower_.size() < numCol) return;
  // McCormick box source.  Root cuts go to the GLOBAL pool, so they must
  // use the global domain box.  Node cuts are added via addLocalCut (valid
  // only in the subtree), so they may -- and should -- use the NODE LP's
  // column bounds: branching and local propagation shrink the boxes far
  // below the global ones (a lambda_i fixed to 0 zeroes its term exactly),
  // which is what makes a re-derived node cut stronger than the pooled
  // root cuts.  The node LP carries the local bound changes (the search
  // domain flushes into it), so its col bounds ARE the local box.
  const HighsLp& node_lp = lp.getLp();
  const bool use_local =
      !atRoot && (HighsInt)node_lp.col_lower_.size() >= numCol;
  ctx.use_local = use_local;
  ctx.clo = use_local ? &node_lp.col_lower_ : &dom.col_lower_;
  ctx.cup = use_local ? &node_lp.col_upper_ : &dom.col_upper_;

#ifdef HIGHS_DEBUGSOL
  // Does the NODE (its column bounds and every model-row bound on the path)
  // still contain the debug reference point?  Only then is a node-local cut
  // excluding the reference a validity bug rather than a legitimate
  // subtree-only inequality.
  if (mip.mipdata_->debugSolution.debugSolActive) {
    const auto& dsol = mip.mipdata_->debugSolution.debugSolution;
    if ((HighsInt)dsol.size() >= numCol) {
      bool dbg_node_contains = true;
      for (HighsInt j = 0; j < numCol && dbg_node_contains; ++j)
        dbg_node_contains = dsol[j] >= node_lp.col_lower_[j] - 1e-6 &&
                            dsol[j] <= node_lp.col_upper_[j] + 1e-6;
      const HighsInt nmr = mip.numRow();
      const auto& ARstart = mip.mipdata_->ARstart_;
      for (HighsInt k = 0; k < nmr && dbg_node_contains; ++k) {
        if (k + 1 >= (HighsInt)ARstart.size()) break;
        HighsCDouble a = 0.0;
        for (HighsInt e = ARstart[k]; e < ARstart[k + 1]; ++e)
          a += mip.mipdata_->ARvalue_[e] * dsol[mip.mipdata_->ARindex_[e]];
        dbg_node_contains = double(a) >= node_lp.row_lower_[k] - 1e-6 &&
                            double(a) <= node_lp.row_upper_[k] + 1e-6;
      }
      ctx.dbg_node_contains = dbg_node_contains;
    }
  }
#endif

  // McCormick estimator variant, chosen by HIGHS_SD_PROJ_OVER:
  //   default (overestimator, matching static -R's first OE:
  //            z <= whi*u + ulo*w - ulo*whi ; cut base + sum OE >= 0)
  //   OVER=0  (underestimator, LHS = base + sum UE, cut LHS <= 0;
  //            provably inert for this base form by weak duality, kept for
  //            A/B only -- measurements: docs/sd_lazy_modes.md)
  static const bool over = [] {
    const char* p = std::getenv("HIGHS_SD_PROJ_OVER");
    return !p || std::atoi(p) != 0;
  }();
  ctx.over = over;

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
  ctx.base_act = base_act;
  ctx.refiner = tmpl.refiner.get();

  // Three channels, three independent aggregated cuts -- three PARTITIONS
  // of the same bilinear block lambda'Cx, which cannot be mixed per-term:
  //   0 row slicing   (tmpl.links, with refiner + compl candidates)
  //   1 column slicing (tmpl.col_links: per leader column, u = x_j,
  //     expr = C_.j' lambda)
  //   2 pair slicing  (tmpl.pair_links: per C nonzero, u = lambda_i,
  //     expr = C_ij*x_j -- no bound LPs, boxes straight from the domain;
  //     reads the row links' lambda-corner OBBT via shared refiner_key)
  // Channels 1 and 2 are over-mode only (their validity derivations are)
  // and empty for row-carried templates.  Both DEFAULT OFF: measured inert
  // on the benchmark set -- zero additional nodes closed while costing
  // 31-43% wall time (docs/sd_lazy_modes.md); =1 re-enables them for
  // experiments.
  for (int channel = 0; channel < 3; ++channel)
    if (!separateChannel(ctx, channel)) return;
}
