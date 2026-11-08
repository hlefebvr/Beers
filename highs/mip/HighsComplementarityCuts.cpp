/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsComplementarityCuts.cpp
 * @brief Balas (1971) intersection cuts from complementarity disjunctions.
 *
 * Complementarity is represented in two forms:
 *  - column pairs (s, λ): both are columns, s * λ = 0 required;
 *  - row pairs (r, λ): the residual of inequality row r (distance of the
 *    activity from its finite bound) must be complementary to column λ.
 *
 * At an LP vertex x* where a pair has both members > feastol, the pair
 * defines the convex set Q = {s > 0 AND λ > 0} whose interior contains x*
 * but no bilevel-feasible point.  The intersection cut is the supporting
 * hyperplane of Q at the vertex, obtained by intersecting each extreme ray
 * of the basis cone with the boundary of Q.
 *
 * Ray/step derivation.  HiGHS's simplex works on [A I][x; s_log] = 0 with
 * logical s_log(k) = -activity(k) in [-U_k, -L_k], so for a basic variable
 * at basis position p and a nonbasic entity moved by δ >= 0 into its
 * feasible direction the basic value changes by
 *   structural j at lower  (x_j += δ):  Δbasic_p = -δ (B^{-1}A)_{p,j}
 *   structural j at upper  (x_j -= δ):  Δbasic_p = +δ (B^{-1}A)_{p,j}
 *   row k at lower  (activity += δ):    Δbasic_p = +δ (B^{-1})_{p,k}
 *   row k at upper  (activity -= δ):    Δbasic_p = -δ (B^{-1})_{p,k}
 *
 * Column-pair sides and the residual of a <= row (res = U - act, which
 * equals U + s_log so Δres = Δbasic) decrease like the basic variable;
 * the residual of a >= row (res = act - L = -s_log - L) moves opposite,
 * handled by a sign flip on the tableau entries.  The step for ray j is
 *   t_j = min over both pair sides of  value / τ_j   (τ_j > 0 required),
 * where τ_j is the (sign-adjusted) rate of decrease, and the cut is
 *   Σ_j (ray displacement of ray j) / t_j  >=  1.
 *
 * Validity: any bilevel-feasible solution lies outside int Q, hence
 * satisfies the intersection cut (Balas 1971).  No integrality is needed.
 * Cuts derived at interior nodes use node-local bounds and are therefore
 * only valid in the subtree; they are never delivered as such.  What leaves
 * this separator below the root is the globally valid shifted-apex variant
 * (see next paragraph); root cuts are globally valid as derived.
 *
 * Shifted-apex globalization (HIGHS_COMPL_GLOBALIZE).  The disjunction Q is
 * globally valid; only the basis cone makes a node cut local, through the
 * bounds at which the nonbasic entities sit.  A second, globally valid cut
 * is derived from the SAME basis by moving the cone apex so that every
 * nonbasic entity sits at a globally valid bound, with the pair margins
 * (v_s, v_l) adjusted by the induced apex displacement
 *   Δv = Σ_j (apex shift of entity j) * (pair-value derivative of entity j).
 * If either adjusted margin is nonpositive the shifted apex left int Q and
 * no global cut exists for this basis.  A nonbasic whose global bound on the
 * status side is infinite is anchored at the opposite finite bound (the ray
 * then points the other way); with no finite global bound at all the entity
 * must not affect the pair (same rule as free nonbasics), else the global
 * variant is abandoned.
 *
 * Soundness INVARIANT (the margin check above is necessary but NOT
 * sufficient on its own).  Write every feasible point as
 * y = apex + Σ_j δ_j r_j with δ_j = (y_j's displacement from j's anchor)
 * >= 0 for EVERY nonbasic entity j.  With per-side decrease rates τ_side,j,
 * validity of  Σ_j δ_j / t_j >= 1  follows from the standard Balas argument
 * iff for BOTH sides and EVERY ray  τ_side,j <= v_side / t_j.  A side
 * treated as non-binding (its rate ignored in t_j) or a ray dropped
 * altogether (t_j = +infinity) therefore needs a CERTIFICATE keyed to
 * entity j's own reachable displacement `range`, not to the pair's margins:
 * either the rate has the sign that only helps, or rate * range stays
 * within the margin-relative eps, or (range unbounded) the rate is zero up
 * to floating-point noise (kUnboundedZeroTol).  A rate failing all three is
 * honored at its true step v/te no matter how small te is; if that step
 * exceeds kMaxStep the whole cut for this pair is abandoned (HBS_CUT_DIAG's
 * f_widerisk counter) rather than published with a coefficient that cannot
 * be justified.  The margin-scaled eps_s/eps_l floors alone are NOT such a
 * certificate, and the rule applies to EVERY rayed entity of EVERY build --
 * interior-node builds are NOT exempt; `range` is read off the LP the
 * build is derived on (global bounds at the root, node bounds at an
 * interior node).
 * (rationale + the three wrong-optimum incidents that fixed this rule:
 * docs/intersection_cuts.md)
 *
 * The global variant shares all tableau work with the node-local build (one
 * extra dense pass), is only kept when it still cuts off the current LP
 * vertex, and goes to the global cut pool where separationRound can select
 * it anywhere in the tree.  It is the ONLY sink for a node candidate.
 */

#include "mip/HighsComplementarityCuts.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <atomic>
#include <fstream>
#include <mutex>
#include <utility>
#include <vector>

#include "Highs.h"
#include "bilevel/data/env_flag.hpp"
#include "lp_data/HConst.h"
#include "lp_data/HighsLp.h"
#include "mip/HighsCutGeneration.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsCutSafety.h"
#include "util/HighsCDouble.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"

// Relative threshold for tableau / B^{-1} entries to suppress numerical noise.
// Applied as ε_rel * max(1, |variable_value|) to handle large dual values.
static constexpr double kEpsRel = 1e-7;
// A step below kMinStep would produce a huge, numerically meaningless
// coefficient: the whole cut is abandoned.  A finite step above kMaxStep
// means a binding side whose coefficient 1/t the numerics cannot represent
// reliably: the whole cut is abandoned in EVERY build (see rayStep); only a
// side certified non-binding under the range-aware certificate yields an
// infinite step (coefficient 0).
static constexpr double kMinStep = 1e-10;
static constexpr double kMaxStep = 1e10;
// Absolute (not margin-relative) floor for "this tableau entry is exactly
// zero, up to floating-point noise".  Used by the soundness gate of globally
// pooled builds (see the invariant note in the file header and rayStep): an
// entity whose reachable displacement is unbounded can turn ANY nonzero
// rate into an unbounded change of the pair's margins, so eps_s/eps_l (which
// scale with the margin, not with the entity's range) are not a safe cutoff
// there -- only genuine floating-point noise may be ignored.
static constexpr double kUnboundedZeroTol = 1e-9;
// Default cut cap (overridden at runtime by mip_complementarity_cut_limit).
static constexpr HighsInt kDefaultCutLimit = 10;
// Reject cuts whose coefficient dynamism (max|a| / min|a|) exceeds this.
// (temporary env overrides for A/B experiments)
static double maxDynamism() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_COMPL_DYN");
    return p ? std::atof(p) : 1e7;
  }();
  return v;
}
// Tilt far-bound guard: skip a tilt when the gap to the bound exceeds this
// multiple of the value scale (the sacrificed margin would buy negligible
// slope).
static constexpr double kTiltFarBound = 1e3;
// Node-cut selection: reject a candidate whose cosine to an already accepted
// cut exceeds this (near-parallel duplicate).  > 1 disables the filter.
static double maxParallelism() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_COMPL_PAR");
    return p ? std::atof(p) : 0.9;
  }();
  return v;
}
// Tilt (bound) strengthening: with a valid upper bound s̄ on the s side, the
// disjunctive set Q = {s > 0, λ > 0} enlarges to
//   S = {s > 0, λ + α (s - s̄) > 0},  0 < α < λ*/(s̄ - s*),
// whose interior still avoids every feasible point (on the s-arm of the
// complementarity "L", λ = 0 and s <= s̄ give λ + α(s - s̄) <= 0; the λ-arm
// fails s > 0).  Rays along which s increases now exit later -> deeper cut;
// rays decreasing s exit sooner, so α trades depth between directions.  A
// finite λ̄ symmetrically tilts the s-constraint.  α is chosen as a fraction
// of its maximum (which would put the vertex on the boundary): 0 disables.
static double tiltFraction() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_COMPL_TILT");
    return p ? std::atof(p) : 0.5;
  }();
  return v;
}
// Candidate fraction for the lambda-bound (beta) tilt.  A beta tilt always
// sacrifices this fraction of the s margin while a far bound buys negligible
// slope, so it is never applied blindly: the separator builds the cut with
// and without it (the tableau work is shared) and keeps the better-scored
// variant.  0 disables the attempt entirely.
static double tiltLambdaFraction() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_COMPL_TILT_L");
    return p ? std::atof(p) : 0.5;
  }();
  return v;
}
// Best-of-three tilt selection, DEFAULT ON since 2026-07-31: build the
// untilted variant alongside the alpha-tilted one and keep the best score --
// this only ever keeps the better of two candidate cuts, so it cannot lose
// ground.  HBS_CUT_TILT_BESTOF=0 restores the old blind alpha tilt.
// (rationale + measurements: docs/intersection_cuts.md)
static bool tiltBestOf() {
  static bool v = [] {
    const char* p = std::getenv("HBS_CUT_TILT_BESTOF");
    return p ? std::atoi(p) != 0 : true;
  }();
  return v;
}
// Node-cut selection: build candidates for this multiple of the cut limit.
// Default 1: node cuts must target the most-violated pairs -- the same
// disjunctions branching resolves; the scoring below then only orders the
// set and feeds the parallelism/dynamism filters.
// (A/B measurements behind the default: docs/intersection_cuts.md)
static HighsInt candidateMult() {
  static HighsInt v = [] {
    const char* p = std::getenv("HIGHS_COMPL_CAND_MULT");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)1;
  }();
  return v;
}
// Shifted-apex globalization of node cuts (see file header): 0 disables,
// 1 pools the globally valid variant of every built node-cut candidate,
// 2 pools it only for candidates the node-cut selection accepts (keeps the
// pool aligned with the most-violated-pair targeting; see candidateMult).
static int globalizeNodeCuts() {
  static int v = [] {
    const char* p = std::getenv("HIGHS_COMPL_GLOBALIZE");
    return p ? std::atoi(p) : 2;
  }();
  return v;
}
// Mode-2 pooling gate: the global variant is pooled only when its efficacy
// score at the deriving vertex is at least this fraction of the node
// build's -- a far-shifted (weak) global cut only churns the tree.
// (family split behind the gate: docs/intersection_cuts.md)
static double globalizeMinRelScore() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_COMPL_GLOBALIZE_MINREL");
    return p ? std::atof(p) : 0.5;
  }();
  return v;
}
// Adaptive kill-switch (see HighsComplementarityCuts.h): disable
// globalization for the rest of the search phase once at least
// kGlobalizeMinAttempts attempts have been made and more than this fraction
// died at the margin check.
static double globalizeMaxMarginDead() {
  static double v = [] {
    const char* p = std::getenv("HIGHS_COMPL_GLOBALIZE_MAXDEAD");
    return p ? std::atof(p) : 0.2;
  }();
  return v;
}
// Probing-window size for the regime decision (wins run 0-8% margin-dead,
// losses >25%).  Cuts built during the window are buffered, not pooled:
// nothing may reach the pool before the regime is known.
// (window-sizing incidents: docs/intersection_cuts.md)
static constexpr HighsInt kGlobalizeMinAttempts = 50;
// Bound-product cuts (s/s_ub + l/l_ub <= 1 from finite globally valid
// bounds on BOTH pair sides): 0 disables.  The bounds appear dynamically --
// cutoff-driven redcost tightening flips l bounds from inf to finite on
// incumbent improvements (Slater bounds, when applied, provide them
// statically) -- so the cuts are emitted from the separator whenever a
// violated pair has both bounds, and re-emitted when a bound improves.
static bool bpcEnabled() {
  static bool v = [] {
    const char* p = std::getenv("HIGHS_COMPL_BPC");
    return p ? std::atoi(p) != 0 : true;
  }();
  return v;
}
// Anchor-side choice for the shifted-apex cone, DEFAULT ON since 2026-07-31
// (HBS_CUT_ANCHOR_MINSHIFT=0 restores the old rule): when a nonbasic entity
// has finite global bounds on BOTH sides, either bound is an equally valid
// anchor (the ray simply points the other way), so choose the side that
// MINIMIZES |value - bound| and keeps the apex where the LP already is --
// copying the LOCAL basis status can anchor a node-fixed column at a far
// bound M, displacing the apex by M.
// (measurements + the lambda-bound false-suspect story:
// docs/intersection_cuts.md)
static bool anchorMinShift() {
  static bool v = [] {
    const char* p = std::getenv("HBS_CUT_ANCHOR_MINSHIFT");
    return p ? std::atoi(p) != 0 : true;
  }();
  return v;
}

// Diagnostics (HBS_CUT_DIAG=1): exit-time summary of where the cut depth goes.
struct CutDiag {
  const bool enabled = std::getenv("HBS_CUT_DIAG") != nullptr;
  // apex-shift composition
  long shift_cols = 0, shift_rows = 0;
  double shift_col_abs = 0.0, shift_row_abs = 0.0;
  long shift_lambda_cols = 0;
  double shift_lambda_abs = 0.0;
  long shift_side_flip = 0;      // entities where minshift would pick the
                                 // other side than the status rule
  double shift_flip_saved = 0.0; // |delta| avoided by those
  // margin outcome of the shift
  long g_attempt = 0, g_dead_s = 0, g_dead_l = 0;
  double g_absdvs = 0.0, g_absdvl = 0.0;
  // per-cut geometry (local winning cuts)
  long cuts = 0, bind_l = 0, bind_s = 0, argmin_col_upper = 0,
       argmin_col_lower = 0, argmin_row = 0, argmin_is_lambda = 0;
  double sum_ratio = 0.0;  // min_t / min(s*, l*)
  double sum_mint = 0.0, sum_minmarg = 0.0, sum_score = 0.0;
  // build failures
  long f_needzero = 0, f_minstep = 0, f_dyn = 0, f_viol = 0, f_empty = 0;
  // Abandoned because an entity's rate could not be certified negligible
  // over its full reachable range (see rayStep).
  long f_widerisk = 0;
  // Rays whose rate the margin-scaled eps floor would have written off but
  // the range-aware rule binds -- each of these is a cut the pre-fix code
  // would have published unsoundly.
  long g_eps_rescued = 0;
  ~CutDiag() {
    if (!enabled) return;
    std::fprintf(stderr,
                 "[cutdiag] shift: cols %ld (sum|d| %.4g, of which lambda %ld "
                 "sum|d| %.4g) rows %ld (sum|d| %.4g) | side-flips %ld "
                 "saving %.4g\n",
                 shift_cols, shift_col_abs, shift_lambda_cols,
                 shift_lambda_abs, shift_rows, shift_row_abs, shift_side_flip,
                 shift_flip_saved);
    std::fprintf(stderr,
                 "[cutdiag] globalize: attempts %ld dead-s %ld dead-l %ld "
                 "avg|dv_s| %.4g avg|dv_l| %.4g\n",
                 g_attempt, g_dead_s, g_dead_l,
                 g_attempt ? g_absdvs / g_attempt : 0.0,
                 g_attempt ? g_absdvl / g_attempt : 0.0);
    std::fprintf(stderr,
                 "[cutdiag] node builds %ld: avg min(s*,l*) %.4g avg min_t "
                 "%.4g avg ratio %.4g avg score %.4g | bind l %ld s %ld | "
                 "argmin ray: col@lo %ld col@up %ld row %ld (lambda %ld)\n",
                 cuts, cuts ? sum_minmarg / cuts : 0.0,
                 cuts ? sum_mint / cuts : 0.0, cuts ? sum_ratio / cuts : 0.0,
                 cuts ? sum_score / cuts : 0.0, bind_l, bind_s,
                 argmin_col_lower, argmin_col_upper, argmin_row,
                 argmin_is_lambda);
    std::fprintf(stderr,
                 "[cutdiag] build failures: needs-zero %ld min-step %ld "
                 "dynamism %ld viol %ld empty %ld wide-risk %ld | "
                 "eps-rescued rays %ld\n",
                 f_needzero, f_minstep, f_dyn, f_viol, f_empty, f_widerisk,
                 g_eps_rescued);
  }
};
static CutDiag cdiag;

// TEMPORARY INSTRUMENTATION (HBS_CANDSTAT=1): node-cut candidate accounting.
// Counts, per non-root separation call in the MAIN solve only (sub-MIPs are
// excluded), how many violated pairs existed, how many candidates were
// actually built, how many the greedy selection accepted, and why the rest
// were dropped.
struct CandStat {
  const bool enabled = std::getenv("HBS_CANDSTAT") != nullptr;
  std::atomic<long> calls{0}, viol{0}, cand_limit{0}, built{0}, accepted{0},
      rej_par{0}, hit_limit{0}, viol_gt_limit{0}, sub_calls{0}, sub_built{0},
      sub_accepted{0};
  ~CandStat() {
    if (!enabled) return;
    const double c = (double)std::max<long>(1, calls.load());
    std::fprintf(stderr,
                 "[candstat] main-node calls %ld | violated %ld (%.2f/call, "
                 "calls with n_violated>cand_limit: %ld) | built %ld "
                 "(%.2f/call) | accepted %ld (%.2f/call) | rejected-parallel "
                 "%ld | calls hitting cut limit %ld\n",
                 calls.load(), viol.load(), viol.load() / c,
                 viol_gt_limit.load(), built.load(), built.load() / c,
                 accepted.load(), accepted.load() / c, rej_par.load(),
                 hit_limit.load());
    std::fprintf(stderr,
                 "[candstat] sub-MIP node calls %ld built %ld accepted %ld\n",
                 sub_calls.load(), sub_built.load(), sub_accepted.load());
  }
};
static CandStat cstat;

// ---------------------------------------------------------------------------
// Node-cut DEPTH gate + per-depth accounting.
//
// Node complementarity cuts had no notion of search depth anywhere in the
// stack before this.  Two shapes are exposed, both read once from the
// environment (so a run is a single fixed policy, deterministic):
//
//   HBS_CUT_DEPTH=D    hard cutoff: no node cuts at depth > D (0/unset=off).
//   HBS_CUT_DEPTH_STEP=k  decaying budget: the per-node accepted-cut cap
//                      becomes max(1, cut_limit - depth/k) (0/unset=off).
//
// HBS_DEPTHSTAT=1 prints, per log2 depth bucket, how many node separation
// calls happened and how many cuts they accepted.
// ---------------------------------------------------------------------------
static int cutDepthBucket(HighsInt d) {
  if (d <= 0) return 0;
  int b = 1;
  while ((HighsInt{1} << b) <= d && b < 12) ++b;
  return b;
}
static const char* const kCutDepthName[13] = {
    "0",      "1",       "2-3",     "4-7",    "8-15", "16-31", "32-63",
    "64-127", "128-255", "256-511", "512-1k", "1k-2k", "2k+"};
// Hard depth cutoff for node cuts; 0 = disabled.
static HighsInt cutDepthMax() {
  static const HighsInt v = [] {
    const char* p = std::getenv("HBS_CUT_DEPTH");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)0;
  }();
  return v;
}
// Depth step for the decaying budget; 0 = disabled (flat budget).
static HighsInt cutDepthStep() {
  static const HighsInt v = [] {
    const char* p = std::getenv("HBS_CUT_DEPTH_STEP");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)0;
  }();
  return v;
}
struct CutDepthStat {
  const bool enabled = std::getenv("HBS_DEPTHSTAT") != nullptr;
  std::atomic<long> calls[13];
  std::atomic<long> cuts[13];
  std::atomic<long> gated{0};
  CutDepthStat() {
    for (int i = 0; i < 13; ++i) {
      calls[i].store(0);
      cuts[i].store(0);
    }
  }
  ~CutDepthStat() {
    if (!enabled) return;
    long tc = 0, tk = 0;
    for (int i = 0; i < 13; ++i) {
      tc += calls[i].load();
      tk += cuts[i].load();
    }
    std::fprintf(stderr,
                 "[depthstat-cut] main-node sepa calls %ld, cuts accepted %ld "
                 "(%.2f/call), depth-gated calls %ld\n",
                 tc, tk, tc ? (double)tk / tc : 0.0, gated.load());
    for (int i = 0; i < 13; ++i) {
      const long c = calls[i].load();
      if (!c) continue;
      std::fprintf(stderr,
                   "[depthstat-cut]   d=%-8s calls %8ld (%5.1f%%) cuts %8ld "
                   "(%5.1f%%, %.2f/call)\n",
                   kCutDepthName[i], c, 100.0 * c / std::max(1L, tc),
                   cuts[i].load(), 100.0 * cuts[i].load() / std::max(1L, tk),
                   (double)cuts[i].load() / c);
    }
  }
};
static CutDepthStat cdepth;

// ---------------------------------------------------------------------------
// Add-time efficacy floor on the NODE cut path (HBS_CUT_MINSCORE=1).
//
// The node path had NO strength threshold: buildCut only rejects a cut that
// is not violated at all (viol <= feastol), and the score
//   viol / (support * ||a||)
// was used purely to ORDER candidates and to run the parallelism filter.
// The cut POOL, which node cuts deliberately bypass (they are derived on the
// node-local domain and must not be globalised), does carry such a filter:
//   minScore = minScoreFactor * bestObservedScore          (HighsCutPool.cpp)
// a RELATIVE floor that self-calibrates, so it needs no per-instance tuning.
// This ports that same rule, including its ratchet:
//   * candidates are sorted by score (already the case);
//   * bestObservedScore is the running maximum of the best score per round;
//   * if fewer than n/20 candidates clear the floor the floor is RELAXED to
//     admit n/2 and the factor is re-derived from that candidate -- so the
//     floor can never starve a round below half its candidates;
//   * if every candidate clears it, the factor is tightened to the weakest
//     accepted one.
// State is per separator object, i.e. per HighsMipWorker, matching the
// pool's own scope.
// ---------------------------------------------------------------------------
// 0 = off (default), 1 = faithful HighsCutPool port (floor relative to the
// best score observed SO FAR in this worker, with the pool's ratchet),
// 2 = per-round floor (relative to the best score in THIS round only).
//
// Mode 2 exists because the pool's cross-round memory is there to rank an
// ACCUMULATED pool; the node path rebuilds its candidate set from scratch at
// every round, so "much weaker than the best cut available at this node right
// now" is the scale-free statement that actually applies, and it cannot
// ratchet itself into starving a cut-dependent instance.
static int nodeCutMinScore() {
  static const int v = [] {
    const char* p = std::getenv("HBS_CUT_MINSCORE");
    return p ? std::atoi(p) : 2;
  }();
  return v;
}
// Depth below which the floor is NOT applied (HBS_CUT_MINSCORE_DEPTH, 0=off).
// Motivated by the depth histograms: the genuinely cut-dependent instances cut
// SHALLOW (lotsize_0_100 does 79% of its node cutting at depth <= 7) while the
// churn families cut deep (plusBCP/2AP05/enigma/ic97: 60-95% at depth >= 8).
// Exempting the shallow rounds keeps the cut supply of the instances that need
// it while still filtering the deep churn.
static HighsInt nodeCutMinScoreDepth() {
  static const HighsInt v = [] {
    const char* p = std::getenv("HBS_CUT_MINSCORE_DEPTH");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)8;
  }();
  return v;
}
// Initial floor factor; HighsCutPool starts at 0.9.
static double nodeCutMinScoreF0() {
  static const double v = [] {
    const char* p = std::getenv("HBS_CUT_MINSCORE_F0");
    return p ? std::atof(p) : 0.5;
  }();
  return v;
}
struct FloorStat {
  const bool enabled = std::getenv("HBS_FLOORSTAT") != nullptr;
  std::atomic<long> rounds{0}, cand{0}, passed{0}, relaxed{0}, tightened{0};
  ~FloorStat() {
    if (!enabled) return;
    const double r = (double)std::max<long>(1, rounds.load());
    std::fprintf(stderr,
                 "[floorstat] node rounds %ld | candidates %ld (%.2f/round) | "
                 "cleared floor %ld (%.1f%%) | rounds relaxed-to-half %ld | "
                 "rounds all-passed %ld\n",
                 rounds.load(), cand.load(), cand.load() / r, passed.load(),
                 100.0 * passed.load() / std::max<long>(1, cand.load()),
                 relaxed.load(), tightened.load());
  }
};
static FloorStat fstat;

// Exit-time one-liner under HIGHS_COMPL_GLOBAL_STATS=1: outcome counts of
// node-cut globalization attempts.  Atomic: the increments run
// unconditionally (only the print is env-gated) and separation runs in
// parallel MIP workers.
struct GlobalizeStats {
  std::atomic<long> attempts{0}, pooled{0}, margin_dead{0}, build_dead{0},
      score_dead{0}, bpc{0};
  // Why a violated pair produced NO bound-product cut (same env gate).  The
  // family is emitted only where BOTH pair sides carry a finite globally
  // valid bound, so "which filter ate them" is the first question whenever a
  // family reports zero of them.
  std::atomic<long> bpc_pass_blocked{0},  // whole pass skipped: pool too full
      bpc_pass_run{0}, bpc_seen{0},       // violated pairs offered to the pass
      bpc_no_lub{0},                      // lambda side has no finite ub
      bpc_no_sub{0},                      // s side residual ub is infinite
      bpc_not_viol{0},                    // finite both sides, but not cut off
      bpc_throttled{0},                   // same bound level as last emission
      bpc_dynamism{0};                    // rejected by the dynamism screen
  const bool enabled = std::getenv("HIGHS_COMPL_GLOBAL_STATS") != nullptr;
  ~GlobalizeStats() {
    if (enabled && (attempts.load() || bpc.load() || bpc_seen.load()))
      std::fprintf(stderr,
                   "[compl-globalize] attempts %ld pooled %ld margin-dead %ld "
                   "build-dead %ld score-dead %ld bpc %ld\n"
                   "[compl-bpc] pass run %ld blocked(pool-full) %ld | pairs "
                   "seen %ld -> no-lambda-ub %ld no-s-ub %ld not-violated %ld "
                   "throttled %ld dynamism %ld emitted %ld\n",
                   attempts.load(), pooled.load(), margin_dead.load(),
                   build_dead.load(), score_dead.load(), bpc.load(),
                   bpc_pass_run.load(), bpc_pass_blocked.load(),
                   bpc_seen.load(), bpc_no_lub.load(), bpc_no_sub.load(),
                   bpc_not_viol.load(), bpc_throttled.load(),
                   bpc_dynamism.load(), bpc.load());
  }
};
static GlobalizeStats gstats;

// Debug: when HIGHS_COMPL_CUT_CHECK_SOL names a file with one column value
// per line (a known complementarity-feasible solution in the LP's column
// space, so only usable with presolve off), every generated cut is evaluated
// at that point and violations are reported.  Diagnostic only.
static std::atomic<long> debugCheckCount{0};

static const std::vector<double>& debugCheckSolution() {
  static std::vector<double> sol = [] {
    std::vector<double> s;
    if (const char* p = std::getenv("HIGHS_COMPL_CUT_CHECK_SOL")) {
      std::ifstream in(p);
      double v;
      while (in >> v) s.push_back(v);
      std::fprintf(stderr, "[compl-cut-check] loaded %zu values from %s\n",
                   s.size(), p);
      // Final tally so a validity test can assert it actually checked
      // something -- a run where no separator fired must not read as a
      // pass (see check/bilevel/TestCutValidity.cpp).
      if (!s.empty())
        std::atexit([] {
          std::fprintf(stderr, "[compl-cut-check] total cuts checked: %ld\n",
                       debugCheckCount.load());
        });
    }
    return s;
  }();
  return sol;
}

namespace {

// A violated complementarity pair at the current LP vertex.  Both sides must
// be basic; s_sign is -1 when the s side moves opposite to its carrier (the
// residual of a >= row, or an upper-side column pair whose residual is
// bound_val - x).
struct ViolatedPair {
  HighsInt p_s, p_l;      // basis positions of the two sides
  double s_val, l_val;    // current RESIDUAL values (s_val is the row
                          // residual for row pairs, the reference-bound
                          // residual for column pairs)
  double s_ub, l_ub;      // valid upper bounds on the two sides' residuals
                          // (kHighsInf if none); used for tilt
                          // strengthening
  double s_sign;          // +1 lower-side column / <= row residual, -1 for
                          // >= row / upper-side column
  double violation;
  HighsInt id_s;          // column index, or row index for row pairs
  bool s_is_row;          // s side is a row residual
  HighsInt col_l;         // column index of the dual (λ) side
  double s_bound_val;     // the reference bound the residual is measured
                          // from: the pair's own model bound for column
                          // pairs (0 for historic pairs), the row bound on
                          // the pair's side for row pairs
  // A NONBASIC side has no basis row; its expression over the nonbasics
  // is its own unit vector (the column IS a nonbasic coordinate), so the
  // build synthesizes tableau_row = e_col, bi_row = 0 instead of BTRANs.
  // (why this lane exists + measurements: docs/intersection_cuts.md)
  bool s_unit_row;        // column pairs only: s side nonbasic
  bool l_unit_row;        // dual side nonbasic (at a positive bound)
};

// Side codes per nonbasic entity for the GLOBAL cone: 0 = no ray (basic,
// or globally fixed), 1 = ray increasing from the global lower bound,
// 2 = ray decreasing from the global upper bound, 3 = no finite globally
// valid bound -- the entity must not affect the pair (checked per pair
// against the tableau entries), else the global variant is abandoned.
// The side choice depends only on basis status, values and global bounds,
// so it is shared by all pairs; only the per-pair margin adjustment is
// pair-specific.
constexpr int8_t kNoRay = 0, kRayLower = 1, kRayUpper = 2, kNeedsZero = 3;

// Entities whose apex position moves from the local to the global bound.
// delta is signed so that (pair-value change) = delta * (sign-adjusted
// tableau entry of the pair's basis row): a structural step x_j += d
// changes a basic value by -d * (B^-1 A)_{p,j}, so columns store
// (value - bound); a row-activity step act += d changes it by
// +d * (B^-1)_{p,k}, so rows store (bound - activity).
struct ApexShift {
  HighsInt idx;
  double delta;
};

}  // namespace

// Per-call context: everything the extracted phases of separateLpSolution
// share.  The references are bound once per call; the vectors are per-call
// state produced by one phase and consumed by later ones.
struct HighsComplementarityCuts::SepCtx {
  HighsLpRelaxation& lpRelaxation;
  HighsCutPool& cutpool;
  const HighsMipSolver& mip;
  // Live views of the LP (valid while it is not changed; separation does
  // not change it).  Basis statuses are read through lpRelaxation.
  const HighsLpRelaxation::Solution sol;
  const HighsLpRelaxation::ModelView model_lp;
  const HighsLpRelaxation::MatrixView A;
  const HighsInt numCol;
  const HighsInt numRow;
  const HighsInt numModelRow;
  const double feastol;
  const HighsDomain& gdom;
  const std::vector<double>& growLower;
  const std::vector<double>& growUpper;
  const bool atRoot;
  // Does the NODE still contain the debug reference point?  Computed under
  // HIGHS_DEBUGSOL only; false otherwise.
  bool dbg_node_contains;
  // Violated pairs, most-violated first.
  std::vector<ViolatedPair> violated;
  // Diagnostics: the lambda (dual) columns of every registered pair (filled
  // only when cut diagnostics are enabled).
  std::vector<char> is_lambda_col;
  // Apex displacements of the shifted-apex globalization (see
  // buildGlobalizationTables).
  std::vector<ApexShift> shifted_cols, shifted_rows;
};

// Node-cut candidates kept for scoring/selection after the build loop.
struct HighsComplementarityCuts::Candidate {
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs;
  double score;  // viol / (support * ||a||), as in HighsCutPool::separate
  double norm;
  // Globally valid shifted-apex variant (globalize mode 2): pooled only
  // if this candidate is accepted by the node-cut selection.  Empty inds
  // if no global variant survived.
  std::vector<HighsInt> ginds;
  std::vector<double> gvals;
  double grhs = 0.0;
};

// One built cut variant for a given tilt configuration.
struct HighsComplementarityCuts::BuiltCut {
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  double rhs;
  double norm;
  double score;  // viol / (support * ||a||), as HighsCutPool::separate
  // diagnostics: the binding (smallest) exit step and its ray
  double min_t = kHighsInf;
  int kind = -1;      // 0 col@lower, 1 col@upper, 2 row
  bool bind_l = false;  // the lambda-side margin set that step
  HighsInt idx = -1;
  // ray census: entities with a finite exit step, and how many of the
  // column rays are lambda columns sitting at a finite upper bound
  int n_colray = 0, n_rowray = 0, n_lamray = 0, n_lamray_up = 0;
};

// Upper bound on the residual of a row pair via interval arithmetic on the
// row's activity, using the node-local column bounds (global == false) or
// the globally valid bounds (global == true).  The residual is measured
// from the pair's stored reference bound `bound_val` (which equals the
// static model bound on the pair's side; row-active pins only move the
// OPPOSITE side, so no live row-bound read belongs here).  Returns
// kHighsInf when the activity is unbounded on the relevant side.
double HighsComplementarityCuts::rowResidualUpperBound(const SepCtx& ctx,
                                                       HighsInt row,
                                                       double s_sign,
                                                       double bound_val,
                                                       bool global) const {
  const auto& ARstart = ctx.mip.mipdata_->ARstart_;
  const auto& ARindex = ctx.mip.mipdata_->ARindex_;
  const auto& ARvalue = ctx.mip.mipdata_->ARvalue_;
  if (row + 1 >= (HighsInt)ARstart.size()) return kHighsInf;
  HighsCDouble act = 0.0;
  for (HighsInt k = ARstart[row]; k < ARstart[row + 1]; ++k) {
    const HighsInt j = ARindex[k];
    const double a = ARvalue[k];
    // upper side (s_sign +1): res = bv - a'x, need the activity minimum.
    // lower side (s_sign -1): res = a'x - bv, need the activity maximum.
    if (!highsIntervalAddBoxedTermExact(
            a, global ? ctx.gdom.col_lower_[j] : ctx.model_lp.col_lower[j],
            global ? ctx.gdom.col_upper_[j] : ctx.model_lp.col_upper[j],
            /*want_min=*/s_sign > 0, act))
      return kHighsInf;
  }
  return s_sign > 0 ? bound_val - double(act) : double(act) - bound_val;
}

// Pool a globally valid cut held in the buffer's canonical a'x >= rhs
// form.  The pool normalizes to its own storage form; nothing is negated
// here.  addCut reorders its arguments in place, hence the non-const refs.
void HighsComplementarityCuts::addGlobalCutToPool(SepCtx& ctx,
                                                  std::vector<HighsInt>& inds,
                                                  std::vector<double>& vals,
                                                  double rhs, bool is_bpc) {
  const HighsInt row = ctx.cutpool.addCut(
      ctx.mip, inds.data(), vals.data(), static_cast<HighsInt>(inds.size()),
      rhs, HighsCutSense::kGe,
      /*integral=*/false, /*propagate=*/false,
      /*extractCliques=*/false);
  // addCut returns -1 for a duplicate it rejected; only accepted cuts move
  // the pool delta that getNumCutsFound() reports, so only those are counted.
  if (row >= 0) {
    if (is_bpc) {
      ++bpc_pooled_;
      ctx.cutpool.setCutFamilyBpc(row);
    } else {
      ++ic_global_;
    }
  }
  ++gstats.pooled;
}

// Phase-aware sink: while probing, cuts wait in the buffer so that NOTHING
// reaches the pool before the margin-death regime is known (see header).
// Callers state the sense they derived; the buffer's canonical form is
// a'x >= rhs, so a kLe cut is normalized here, once, on the way in.
void HighsComplementarityCuts::poolGlobalCut(SepCtx& ctx,
                                             std::vector<HighsInt> inds,
                                             std::vector<double> vals,
                                             double rhs, HighsCutSense sense,
                                             bool is_bpc) {
  if (sense == HighsCutSense::kLe) {
    for (double& v : vals) v = -v;
    rhs = -rhs;
  }
  switch (ctx.mip.mipdata_->globalize_phase_.load(std::memory_order_relaxed)) {
    case 0:  // probing: hold in this worker's buffer until the regime is known
      gbuf_inds_.push_back(std::move(inds));
      gbuf_vals_.push_back(std::move(vals));
      gbuf_rhs_.push_back(rhs);
      gbuf_is_bpc_.push_back(is_bpc ? uint8_t{1} : uint8_t{0});
      break;
    case 1:  // active
      addGlobalCutToPool(ctx, inds, vals, rhs, is_bpc);
      break;
    default:  // 2 = disabled
      break;
  }
}

// Discard or flush this worker's probing-window buffer once the shared regime
// is decided.
void HighsComplementarityCuts::drainGlobalBuffer(bool pool, SepCtx& ctx) {
  if (gbuf_inds_.empty()) return;
  if (pool)
    for (size_t i = 0; i < gbuf_inds_.size(); ++i)
      addGlobalCutToPool(ctx, gbuf_inds_[i], gbuf_vals_[i], gbuf_rhs_[i],
                         gbuf_is_bpc_[i] != 0);
  gbuf_inds_.clear();
  gbuf_vals_.clear();
  gbuf_rhs_.clear();
  gbuf_is_bpc_.clear();
  gbuf_inds_.shrink_to_fit();
  gbuf_vals_.shrink_to_fit();
  gbuf_rhs_.shrink_to_fit();
  gbuf_is_bpc_.shrink_to_fit();
}

// Regime decision on the AGGREGATE cross-worker sample (HighsMipSolverData).
// Two robustness points over the old per-separator one-shot:
//  - The probing window scales with the worker count. Margin-death grows with
//    node depth (deep general* domains); N workers each reach ~1/N the depth in
//    the first kGlobalizeMinAttempts aggregate attempts, so an early shallow
//    "clean streak" would wrongly activate. Requiring N x more attempts makes
//    the sample depth-comparable to serial's (N=1 keeps serial behaviour).
//  - The kill-switch is re-evaluatable: probing->active->disabled is allowed
//    (never the reverse), so a family whose death rate only reveals itself at
//    depth is still shut off rather than locked active by a lucky start.
void HighsComplementarityCuts::decideGlobalizePhase(SepCtx& ctx) {
  auto& md = *ctx.mip.mipdata_;
  int cur = md.globalize_phase_.load(std::memory_order_relaxed);
  if (cur == 2) return;  // terminal
  const int64_t att = md.globalize_attempts_.load();
  const HighsInt nworkers =
      std::max(HighsInt{1}, static_cast<HighsInt>(md.workers.size()));
  if (att < static_cast<int64_t>(kGlobalizeMinAttempts) * nworkers) return;
  const bool pathological =
      md.globalize_margin_dead_.load() > globalizeMaxMarginDead() * att;
  if (pathological) {
    // Advance to disabled from wherever we are (probing or active).
    while (cur != 2 && !md.globalize_phase_.compare_exchange_weak(cur, 2)) {
    }
    drainGlobalBuffer(/*pool=*/false, ctx);
  } else {
    if (cur == 0) md.globalize_phase_.compare_exchange_strong(cur, 1);
    drainGlobalBuffer(/*pool=*/md.globalize_phase_.load() == 1, ctx);
  }
}

// Per-family split of this separator's output.  The base class' cut count is
// a pool delta and therefore SUMS the two families this separator emits;
// they have different controls (the bound-product pass runs over the full
// violated list, before the candidate limit, so no cut limit / candidate
// multiplier / add-time efficacy floor applies to it).  Reported as
// sub-lines of the family total; the entries are DELIVERY STAGES, so they
// are not meant to sum to it.
std::vector<std::pair<std::string, int64_t>>
HighsComplementarityCuts::cutBreakdown() const {
  return {{"intersection (root, pooled)", ic_root_pooled_},
          {"intersection (global companion, pooled)", ic_global_},
          {"bound-product (emitted)", bpc_emitted_},
          {"bound-product (pooled)", bpc_pooled_},
          {"intersection (dense, refused)", dense_refused_}};
}

// --- Bound-product cuts --------------------------------------------
// For a pair whose BOTH sides carry finite, globally valid upper bounds,
// s * l = 0 implies the linear cut  s/s_ub + l/l_ub <= 1  (each disjunct
// zeroes one term, the other is at most 1; only upper bounds are needed).
// These are McCormick-type "simple cuts" of the LPCC literature, made
// dynamic: the l bounds appear during the search via cutoff-driven
// redcost tightening (optimality-valid, like the rest of the pool).  For
// a row pair the residual is expanded through the row: e.g. a <= row with
// global bound U gives  -a'x/res_ub + l/l_ub <= 1 - U/res_ub.  Emitted
// over the FULL violated list (before the candidate resize), only when
// violated at the current point, and re-emitted only when a bound
// improved by >1% since the pair's last emission.
void HighsComplementarityCuts::emitBoundProductCuts(SepCtx& ctx) {
  // Root BPC is measurably causally inert: rootnobpc-300 vs rootcuts-300
  // put a bound-product line in 115 of 434 logs (~16k cuts) with sgeo
  // 0.9991, zero status changes -- pure work for no effect.  Skipped at
  // the root since 2026-09-09 (the -C root default flip was certified with
  // HIGHS_COMPL_BPC=0); node-level BPC behavior is unchanged.
  if (ctx.atRoot) return;
  const HighsMipSolver& mip = ctx.mip;
  HighsCutPool& cutpool = ctx.cutpool;
  const HighsDomain& gdom = ctx.gdom;
  const double feastol = ctx.feastol;
  const HighsInt numCol = ctx.numCol;
  if (gstats.enabled && bpcEnabled()) {
    if (cutpool.getNumAvailableCuts() > mip.options_mip_->mip_pool_soft_limit)
      ++gstats.bpc_pass_blocked;
    else
      ++gstats.bpc_pass_run;
  }
  if (bpcEnabled() &&
      cutpool.getNumAvailableCuts() <= mip.options_mip_->mip_pool_soft_limit) {
    std::vector<HighsInt> bpc_inds;
    std::vector<double> bpc_vals;
    for (const ViolatedPair& vp : ctx.violated) {
      if (gstats.enabled) ++gstats.bpc_seen;
      const double l_ub = gdom.col_upper_[vp.col_l];
      if (l_ub >= kHighsInf || l_ub <= feastol) {
        if (gstats.enabled) ++gstats.bpc_no_lub;
        continue;
      }
      // Column pairs: globally valid upper bound on the RESIDUAL from the
      // global domain (s_sign < 0 means residual = bound_val - x, bounded
      // by bound_val - global col_lower).
      const double s_ub =
          vp.s_is_row ? rowResidualUpperBound(ctx, vp.id_s, vp.s_sign,
                                              vp.s_bound_val, true)
          : vp.s_sign > 0
              ? (gdom.col_upper_[vp.id_s] >= kHighsInf
                     ? kHighsInf
                     : gdom.col_upper_[vp.id_s] - vp.s_bound_val)
              : (gdom.col_lower_[vp.id_s] <= -kHighsInf
                     ? kHighsInf
                     : vp.s_bound_val - gdom.col_lower_[vp.id_s]);
      if (s_ub >= kHighsInf || s_ub <= feastol) {
        if (gstats.enabled) ++gstats.bpc_no_sub;
        continue;
      }
      // Violation at the current LP point.
      if (vp.s_val / s_ub + vp.l_val / l_ub <= 1.0 + feastol) {
        if (gstats.enabled) ++gstats.bpc_not_viol;
        continue;
      }
      // Emit once per bound level.
      auto& last = bpc_last_[{vp.s_is_row, vp.id_s, vp.col_l}];
      if (last.first != 0.0 && s_ub > 0.99 * last.first &&
          l_ub > 0.99 * last.second) {
        if (gstats.enabled) ++gstats.bpc_throttled;
        continue;
      }

      bpc_inds.clear();
      bpc_vals.clear();
      double bpc_rhs = 1.0;
      bool numerics_ok = true;
      if (!vp.s_is_row) {
        // Residual form r/s_ub + l/l_ub <= 1 with r = s_sign*(x - bv*s_sign)
        // ... written out per side:
        //   lower (s_sign +1): r = x - bv  ->  x/s_ub + l/l_ub <= 1 + bv/s_ub
        //   upper (s_sign -1): r = bv - x  -> -x/s_ub + l/l_ub <= 1 - bv/s_ub
        // (bv == 0, lower side reproduces the historic cut exactly.)
        bpc_inds = {vp.id_s, vp.col_l};
        bpc_vals = {vp.s_sign / s_ub, 1.0 / l_ub};
        bpc_rhs = 1.0 + vp.s_sign * vp.s_bound_val / s_ub;
      } else {
        // Expand the residual through the row's coefficients.
        const auto& ARstart = mip.mipdata_->ARstart_;
        const auto& ARindex = mip.mipdata_->ARindex_;
        const auto& ARvalue = mip.mipdata_->ARvalue_;
        if (vp.id_s + 1 >= (HighsInt)ARstart.size()) continue;
        // s_sign +1: res = bv - a'x; s_sign -1: res = a'x - bv, with bv the
        // pair's stored reference bound (== the globally valid model bound
        // on its side; pins only move the opposite side).
        const double asign = -vp.s_sign / s_ub;
        bpc_rhs = 1.0 - vp.s_sign * vp.s_bound_val / s_ub;
        double lam_coef = 1.0 / l_ub;
        for (HighsInt k = ARstart[vp.id_s]; k < ARstart[vp.id_s + 1]; ++k) {
          if (ARindex[k] == vp.col_l) {
            lam_coef += asign * ARvalue[k];
            continue;
          }
          bpc_inds.push_back(ARindex[k]);
          bpc_vals.push_back(asign * ARvalue[k]);
        }
        bpc_inds.push_back(vp.col_l);
        bpc_vals.push_back(lam_coef);
      }
      // Same dynamism screen as the intersection cuts.
      double maxc = 0.0, minc = kHighsInf;
      for (double v : bpc_vals) {
        const double a = std::abs(v);
        if (a <= 1e-12) continue;
        maxc = std::max(maxc, a);
        minc = std::min(minc, a);
      }
      numerics_ok = maxc > 0.0 && maxc <= minc * maxDynamism();
      if (!numerics_ok) {
        if (gstats.enabled) ++gstats.bpc_dynamism;
        continue;
      }

      // Same reference-point validity check the intersection cuts get
      // (HIGHS_COMPL_CUT_CHECK_SOL): BPC cuts are pooled globally, so an
      // invalid one is a model-corrupting bug worth reporting directly.
      {
#ifdef HIGHS_DEBUGSOL
        if (mip.mipdata_->debugSolution.debugSolActive) {
          const auto& dsol = mip.mipdata_->debugSolution.debugSolution;
          if ((HighsInt)dsol.size() >= numCol) {
            double act = 0.0;
            for (size_t i = 0; i < bpc_inds.size(); ++i)
              act += bpc_vals[i] * dsol[bpc_inds[i]];
            if (act > bpc_rhs + 1e-6)
              std::fprintf(stderr,
                           "[compl-cut-check/dbgsol] VIOLATED bpc cut from %s "
                           "pair (id_s=%d s_sign=%+.0f bv=%g s_ub=%g "
                           "l_ub=%g col_l=%d) atRoot=%d nodeContains=%d: "
                           "act=%.10g rhs=%.10g viol=%.3g\n",
                           vp.s_is_row ? "row" : "col", (int)vp.id_s, vp.s_sign,
                           vp.s_bound_val, s_ub, l_ub, (int)vp.col_l,
                           (int)ctx.atRoot, (int)ctx.dbg_node_contains, act,
                           bpc_rhs, act - bpc_rhs);
          }
        }
#endif
        const std::vector<double>& ref = debugCheckSolution();
        if ((HighsInt)ref.size() >= numCol) {
          ++debugCheckCount;
          double act = 0.0;
          for (size_t i = 0; i < bpc_inds.size(); ++i)
            act += bpc_vals[i] * ref[bpc_inds[i]];
          if (act > bpc_rhs + 1e-6)
            std::fprintf(stderr,
                         "[compl-cut-check] VIOLATED bpc cut from %s pair "
                         "(id_s=%d s_sign=%+.0f bv=%g s_ub=%g l_ub=%g): "
                         "act=%.10g rhs=%.10g viol=%.3g\n",
                         vp.s_is_row ? "row" : "col", (int)vp.id_s, vp.s_sign,
                         vp.s_bound_val, s_ub, l_ub, act, bpc_rhs,
                         act - bpc_rhs);
        }
      }

      last = {s_ub, l_ub};
      // BPC pooling follows the same regime decision as globalization
      // (same family split -- measurements: docs/intersection_cuts.md):
      // route through the phase-aware sink, which takes cuts in whatever
      // sense the caller derived.  With globalization disabled entirely
      // there is no regime signal and the cut is pooled directly (explicit
      // override).  Either way the cut is the a'x <= rhs form derived above.
      if (globalizeNodeCuts() == 0) {
        const HighsInt brow =
            cutpool.addCut(mip, bpc_inds.data(), bpc_vals.data(),
                           static_cast<HighsInt>(bpc_inds.size()), bpc_rhs,
                           HighsCutSense::kLe,
                           /*integral=*/false, /*propagate=*/false,
                           /*extractCliques=*/false);
        if (brow >= 0) {
          ++bpc_pooled_;
          cutpool.setCutFamilyBpc(brow);
        }
      } else {
        poolGlobalCut(ctx, bpc_inds, bpc_vals, bpc_rhs, HighsCutSense::kLe,
                      /*is_bpc=*/true);
      }
      ++bpc_emitted_;
      ++gstats.bpc;
    }
  }
}

// --- Shifted-apex globalization tables (see file header) ---------------
// Fills the per-entity side codes (gcol_side_/grow_side_, see kNoRay..
// kNeedsZero above) and anchor bounds (gcol_bound_/grow_bound_) for the
// GLOBAL cone, and collects the apex displacements (ctx.shifted_cols /
// ctx.shifted_rows) of every nonbasic entity whose anchor differs from its
// LP value.
void HighsComplementarityCuts::buildGlobalizationTables(SepCtx& ctx) {
  const HighsLpRelaxation& lp = ctx.lpRelaxation;
  const HighsDomain& gdom = ctx.gdom;
  const HighsLpRelaxation::Solution& sol = ctx.sol;
  const HighsLpRelaxation::ModelView& model_lp = ctx.model_lp;
  const HighsInt numCol = ctx.numCol;
  const HighsInt numRow = ctx.numRow;
  const HighsInt numModelRow = ctx.numModelRow;
  const double feastol = ctx.feastol;
  std::vector<ApexShift>& shifted_cols = ctx.shifted_cols;
  std::vector<ApexShift>& shifted_rows = ctx.shifted_rows;
  gcol_side_.assign(numCol, kNoRay);
  gcol_bound_.assign(numCol, 0.0);
  grow_side_.assign(numRow, kNoRay);
  grow_bound_.assign(numRow, 0.0);
  for (HighsInt j = 0; j < numCol; ++j) {
    const LpBasisStatus st = lp.colBasisStatus(j);
    if (st == LpBasisStatus::kBasic) continue;
    const double gl = gdom.col_lower_[j];
    const double gu = gdom.col_upper_[j];
    const double v = sol.col_value[j];
    if (gu - gl <= 0.0) {
      // Globally fixed: no ray; a (transient) offset of the LP value from
      // the global fixing still displaces the apex.
      if (gl > -kHighsInf && std::abs(v - gl) > feastol)
        shifted_cols.push_back({j, v - gl});
      continue;
    }
    int8_t side;
    if (st == LpBasisStatus::kLower)
      side = gl > -kHighsInf ? kRayLower
                             : (gu < kHighsInf ? kRayUpper : kNeedsZero);
    else if (st == LpBasisStatus::kUpper)
      side = gu < kHighsInf ? kRayUpper
                            : (gl > -kHighsInf ? kRayLower : kNeedsZero);
    else
      side = kNeedsZero;  // free nonbasic (kZero) or defensive
    // Both bounds finite: the side is free (see anchorMinShift).
    if (side != kNeedsZero && gl > -kHighsInf && gu < kHighsInf) {
      const int8_t near =
          std::abs(v - gl) <= std::abs(v - gu) ? kRayLower : kRayUpper;
      if (near != side) {
        if (cdiag.enabled) {
          ++cdiag.shift_side_flip;
          cdiag.shift_flip_saved +=
              std::abs(v - (side == kRayLower ? gl : gu)) -
              std::abs(v - (near == kRayLower ? gl : gu));
        }
        if (anchorMinShift()) side = near;
      }
    }
    gcol_side_[j] = side;
    if (side == kNeedsZero) continue;
    const double b = side == kRayLower ? gl : gu;
    gcol_bound_[j] = b;
    if (std::abs(v - b) > feastol) {
      shifted_cols.push_back({j, v - b});
      if (cdiag.enabled) {
        ++cdiag.shift_cols;
        cdiag.shift_col_abs += std::abs(v - b);
        if (ctx.is_lambda_col[j]) {
          ++cdiag.shift_lambda_cols;
          cdiag.shift_lambda_abs += std::abs(v - b);
        }
      }
    }
  }
  for (HighsInt k = 0; k < numRow; ++k) {
    const LpBasisStatus rst = lp.rowBasisStatus(k);
    if (rst == LpBasisStatus::kBasic) continue;
    double grl, gru;
    if (k < numModelRow) {
      grl = ctx.growLower[k];
      gru = ctx.growUpper[k];
    } else {
      // Cut-pool row: its LP bounds are globally valid.
      grl = model_lp.row_lower[k];
      gru = model_lp.row_upper[k];
    }
    const double act = sol.row_value[k];
    if (gru - grl <= feastol) {
      // Global equality: no ray; account a possible activity offset.
      if (gru < kHighsInf && std::abs(act - gru) > feastol)
        shifted_rows.push_back({k, gru - act});
      continue;
    }
    int8_t side;
    if (rst == LpBasisStatus::kLower)
      side = grl > -kHighsInf ? kRayLower
                              : (gru < kHighsInf ? kRayUpper : kNeedsZero);
    else if (rst == LpBasisStatus::kUpper)
      side = gru < kHighsInf ? kRayUpper
                             : (grl > -kHighsInf ? kRayLower : kNeedsZero);
    else
      side = kNeedsZero;
    if (side != kNeedsZero && grl > -kHighsInf && gru < kHighsInf) {
      const int8_t near =
          std::abs(act - grl) <= std::abs(act - gru) ? kRayLower : kRayUpper;
      if (near != side) {
        if (cdiag.enabled) {
          ++cdiag.shift_side_flip;
          cdiag.shift_flip_saved +=
              std::abs(act - (side == kRayLower ? grl : gru)) -
              std::abs(act - (near == kRayLower ? grl : gru));
        }
        if (anchorMinShift()) side = near;
      }
    }
    grow_side_[k] = side;
    if (side == kNeedsZero) continue;
    const double b = side == kRayLower ? grl : gru;
    grow_bound_[k] = b;
    if (std::abs(act - b) > feastol) {
      shifted_rows.push_back({k, b - act});
      if (cdiag.enabled) {
        ++cdiag.shift_rows;
        cdiag.shift_row_abs += std::abs(act - b);
      }
    }
  }
}

// Build one cut for a given tilt configuration (see tiltFraction): with
// finite s̄ the λ constraint becomes λ + α(s - s̄) > 0, with finite λ̄
// the s constraint becomes s + β(λ - λ̄) > 0; v_s / v_l are the
// constraint margins at the vertex.  The expensive per-pair tableau data
// (tableau_row_s_/l_, bi_row_s_/l_) is shared between configurations --
// only this dense pass differs.
// global == true derives the shifted-apex globally valid variant: rays
// and bounds come from the globalization tables (v_s / v_l must already
// be the margins at the SHIFTED apex).
bool HighsComplementarityCuts::buildCutForPair(SepCtx& ctx, double alpha,
                                               double beta, double v_s,
                                               double v_l, double s_sign,
                                               bool global, BuiltCut& out) {
  const HighsInt numCol = ctx.numCol;
  const HighsInt numRow = ctx.numRow;
  const HighsInt numModelRow = ctx.numModelRow;
  const double feastol = ctx.feastol;
  const HighsLpRelaxation& lp = ctx.lpRelaxation;
  const HighsLpRelaxation::ModelView& model_lp = ctx.model_lp;
  const HighsDomain& gdom = ctx.gdom;
  const HighsLpRelaxation::MatrixView& A = ctx.A;
  const HighsLpRelaxation::Solution& sol = ctx.sol;
  const std::vector<char>& is_lambda_col = ctx.is_lambda_col;

  const double eps_s = kEpsRel * std::max(1.0, v_s);
  const double eps_l = kEpsRel * std::max(1.0, v_l);

  std::fill(cut_coeff_.begin(), cut_coeff_.end(), 0.0);
  std::fill(row_inv_t_.begin(), row_inv_t_.end(), 0.0);
  double cut_rhs = 1.0;
  bool has_finite = false;
  out.min_t = kHighsInf;
  out.kind = -1;
  out.idx = -1;
  bool bind_l_last = false;
  out.n_colray = out.n_rowray = out.n_lamray = out.n_lamray_up = 0;
  auto noteStep = [&](double t, int kind, HighsInt idx) {
    if (cdiag.enabled) {
      if (kind == 2) {
        ++out.n_rowray;
      } else {
        ++out.n_colray;
        if (idx < (HighsInt)is_lambda_col.size() && is_lambda_col[idx]) {
          ++out.n_lamray;
          if (kind == 1) ++out.n_lamray_up;
        }
      }
    }
    if (t < out.min_t) {
      out.min_t = t;
      out.kind = kind;
      out.idx = idx;
      out.bind_l = bind_l_last;
    }
  };

  // Step along one ray: τ_s / τ_l are the rates at which the two pair
  // sides decrease.  With tilting, the constraint expressions decrease
  // at the combined rates τ_s + β τ_l and τ_l + α τ_s from margins
  // v_s / v_l.  Returns +inf when the ray never leaves S, -1 (abandon)
  // when the exit step is below kMinStep, and -2 (abandon) when a build
  // cannot certify a huge-step ray (below).
  //
  // CONTRACT (see the file-header invariant): `range` is the entity's
  // reachable displacement from the bound its ray is anchored at,
  // measured on the bounds the cut must be valid against -- the GLOBAL
  // domain for a globally pooled build (shifted-apex and root), the
  // NODE's LP bounds for an interior-node build -- and is required
  // (>= 0, possibly kHighsInf) for every rayed entity of every build;
  // node-local builds are NOT exempt.  A side may be treated as
  // non-binding only under a range-keyed certificate: te <= 0 (moving
  // the entity away from its anchor only helps), or te * range <= eps
  // (total motion over the whole range is tolerance-level), or (range
  // unbounded) te is zero up to floating-point noise.  A rate that
  // fails those tests is HONORED at its true exit step v / te no matter
  // how small te is -- the margin-scaled eps_s/eps_l floors alone are
  // NOT a certificate.  If the honored step exceeds kMaxStep the
  // coefficient cannot be represented reliably and the whole cut is
  // abandoned (-2, counted as f_widerisk).
  // (the wrong-optimum incidents behind this rule:
  // docs/intersection_cuts.md)
  auto rayStep = [&](double tau_s, double tau_l, double range) -> double {
    assert(range >= 0.0);
    const double te_s = tau_s + beta * tau_l;
    const double te_l = tau_l + alpha * tau_s;
    auto binding = [&](double te, double eps) {
      if (te <= 0.0) return false;
      const bool bind = range >= kHighsInf ? te > kUnboundedZeroTol
                                           : te * range > eps;
      // Diagnostic: rate below the margin-scaled floor that the
      // range-aware rule binds -- the exact regime of the fixed bug.
      if (cdiag.enabled && bind && te <= eps) ++cdiag.g_eps_rescued;
      return bind;
    };
    const double t_s = binding(te_s, eps_s) ? v_s / te_s : kHighsInf;
    const double t_l = binding(te_l, eps_l) ? v_l / te_l : kHighsInf;
    const double t = std::min(t_s, t_l);
    bind_l_last = t_l <= t_s;
    if (t > kMaxStep) {
      // A finite t here means a side is binding (its rate-times-range is
      // NOT negligible) yet its coefficient 1/t would fall below what the
      // numerics keep -- uncertifiable, so abandon the cut.
      if (t < kHighsInf) return -2.0;
      return kHighsInf;
    }
    if (t < kMinStep) return -1.0;
    return t;
  };

  // --- Structural (column) non-basics ---
  for (HighsInt j = 0; j < numCol; ++j) {
    int8_t side;
    double bnd = 0.0;
    double range = 0.0;  // reachable displacement from the ray anchor
    if (global) {
      side = gcol_side_[j];
      if (side == kNoRay) continue;
      bnd = gcol_bound_[j];
      // Reachable displacement of j from its global anchor: the full
      // global box width, for EVERY rayed entity -- whether THIS node
      // narrowed j is irrelevant, the pooled cut faces the whole global
      // domain (see rayStep and the file header).
      if (side == kRayLower || side == kRayUpper)
        range = gdom.col_upper_[j] - gdom.col_lower_[j];
    } else {
      const LpBasisStatus st = lp.colBasisStatus(j);
      if (st == LpBasisStatus::kBasic) continue;
      // Fixed columns cannot move: no ray.
      if (model_lp.col_upper[j] - model_lp.col_lower[j] <= 0.0) continue;
      if (st == LpBasisStatus::kLower) {
        side = kRayLower;
        bnd = model_lp.col_lower[j];
      } else if (st == LpBasisStatus::kUpper) {
        side = kRayUpper;
        bnd = model_lp.col_upper[j];
      } else if (st == LpBasisStatus::kZero) {
        side = kNeedsZero;
      } else {
        continue;
      }
      // The bounds this build's cut must be valid against are the LP's
      // own: at the root those ARE the global bounds, at an interior node
      // they are the node's.  Either way a ray drop is certified against
      // the displacement the entity can actually reach there.
      if (side != kNeedsZero)
        range = model_lp.col_upper[j] - model_lp.col_lower[j];
    }

    const double ys = s_sign * tableau_row_s_[j];
    const double yl = tableau_row_l_[j];

    if (side == kNeedsZero) {
      // Free non-basic (or, globally, an entity without any finite
      // valid bound -- reachable displacement unbounded on BOTH sides):
      // it can move in both directions, so no single linear coefficient
      // covers both rays unless neither side of the pair is affected at
      // all.  The entity's range is unbounded in the local build just as
      // in the global one, so a margin-relative eps_s/eps_l cutoff is not
      // a valid "negligible" test anywhere: require the tableau entry to
      // be zero up to floating-point noise.
      if (std::abs(ys) > kUnboundedZeroTol ||
          std::abs(yl) > kUnboundedZeroTol) {
        if (cdiag.enabled) ++cdiag.f_needzero;
        return false;
      }
      continue;
    }

    if (side == kRayLower) {
      // Ray at lower bound: x_j increases, basic values move -ȳ.
      const double t_j = rayStep(ys, yl, range);
      if (t_j < 0.0) {
        if (cdiag.enabled) {
          if (t_j == -2.0)
            ++cdiag.f_widerisk;
          else
            ++cdiag.f_minstep;
        }
        return false;
      }
      if (t_j == kHighsInf) continue;
      noteStep(t_j, 0, j);

      const double inv_t = 1.0 / t_j;
      cut_coeff_[j] += inv_t;
      cut_rhs += bnd * inv_t;
      has_finite = true;

    } else {
      // Ray at upper bound: x_j decreases, basic values move +ȳ.
      const double t_j = rayStep(-ys, -yl, range);
      if (t_j < 0.0) {
        if (cdiag.enabled) {
          if (t_j == -2.0)
            ++cdiag.f_widerisk;
          else
            ++cdiag.f_minstep;
        }
        return false;
      }
      if (t_j == kHighsInf) continue;
      noteStep(t_j, 1, j);

      const double inv_t = 1.0 / t_j;
      cut_coeff_[j] -= inv_t;
      cut_rhs -= bnd * inv_t;
      has_finite = true;
    }
  }

  // --- Row (logical) non-basics ---
  for (HighsInt k = 0; k < numRow; ++k) {
    int8_t side;
    double bound = 0.0;
    double range = 0.0;  // reachable displacement from the ray anchor
    if (global) {
      side = grow_side_[k];
      if (side == kNoRay) continue;
      bound = grow_bound_[k];
      // Reachable displacement of the row activity from its global
      // anchor: the full global row range, for EVERY rayed entity (see
      // the column loop above and the file header).
      if (side == kRayLower || side == kRayUpper) {
        const double grl = k < numModelRow ? ctx.growLower[k]
                                            : model_lp.row_lower[k];
        const double gru = k < numModelRow ? ctx.growUpper[k]
                                            : model_lp.row_upper[k];
        range = gru - grl;
      }
    } else {
      const LpBasisStatus rst = lp.rowBasisStatus(k);
      if (rst == LpBasisStatus::kBasic) continue;
      // Equality rows (including rows pinned by row-active branching)
      // cannot move: no ray.
      if (model_lp.row_upper[k] - model_lp.row_lower[k] <= feastol)
        continue;
      if (rst == LpBasisStatus::kLower) {
        side = kRayLower;
        bound = model_lp.row_lower[k];
      } else if (rst == LpBasisStatus::kUpper) {
        side = kRayUpper;
        bound = model_lp.row_upper[k];
      } else {
        continue;
      }
      // Certify against the range the row activity can actually reach in
      // the LP this build is derived on (see the column loop).
      range = model_lp.row_upper[k] - model_lp.row_lower[k];
    }

    const double bi_s = s_sign * bi_row_s_[k];
    const double bi_l = bi_row_l_[k];

    if (side == kNeedsZero) {
      // A locally-valid cut row (or a row without a finite valid bound)
      // has no usable ray anchor and an unbounded reachable range; it must
      // not affect the pair (checked against floating-point noise, not the
      // margin-relative eps -- see the column loop's kNeedsZero branch),
      // else this variant is abandoned.
      if (std::abs(bi_s) > kUnboundedZeroTol ||
          std::abs(bi_l) > kUnboundedZeroTol) {
        if (cdiag.enabled) ++cdiag.f_needzero;
        return false;
      }
      continue;
    }

    double t_k, sign;
    if (side == kRayLower) {
      // Activity at the lower bound moves up by δ: basic values change
      // by +δ B^{-1}, so the decrease rate is -B^{-1}.
      t_k = rayStep(-bi_s, -bi_l, range);
      sign = 1.0;
    } else {
      // Activity at the upper bound moves down by δ: basic values change
      // by -δ B^{-1}, so the decrease rate is +B^{-1}.
      t_k = rayStep(bi_s, bi_l, range);
      sign = -1.0;
    }

    if (t_k < 0.0) {
      if (cdiag.enabled) {
        if (t_k == -2.0)
          ++cdiag.f_widerisk;
        else
          ++cdiag.f_minstep;
      }
      return false;
    }
    if (t_k == kHighsInf) continue;
    noteStep(t_k, 2, k);

    row_inv_t_[k] = sign / t_k;
    cut_rhs += sign * bound / t_k;
    has_finite = true;
  }
  if (!has_finite) return false;

  // Expand row displacement terms (a_k'x - bound)/t into column
  // coefficients via A.
  bool any_row_slack = false;
  for (HighsInt k = 0; k < numRow; ++k)
    if (row_inv_t_[k] != 0.0) { any_row_slack = true; break; }

  if (any_row_slack) {
    // A is column-wise (the LP interface's matrix view).
    for (HighsInt j = 0; j < numCol; ++j) {
      for (HighsInt el = A.start[j]; el < A.start[j + 1]; ++el) {
        const HighsInt k = A.index[el];
        if (row_inv_t_[k] != 0.0)
          cut_coeff_[j] += row_inv_t_[k] * A.value[el];
      }
    }
  }

  // Collect nonzeros.
  //
  // CONTRACT: the cut being assembled here is in the a'x >= cut_rhs form
  // (kGe -- see the addCut/poolGlobalCut sinks, and the
  // violation test further down, which fires on a'x < cut_rhs).  So
  // dropping a term a_j*x_j is sound only after weakening the rhs by that
  // term's MAXIMUM over a box valid wherever the cut applies:
  //   sum_{i!=j} a_i x_i = a'x - a_j x_j >= cut_rhs - max_box(a_j x_j).
  // (Note the GE sense flips this relative to a <=-form cut, which
  // subtracts the MINIMUM instead.)  The
  // dynamism guard below is no substitute: it bounds only the RETAINED
  // coefficient band, never (dropped coefficient x reachable value).
  //
  // The compensation is a WEAKENING, so compensate ONLY when the shift
  // is itself <= feastol (it cannot move any feasibility verdict) and
  // otherwise KEEP the coefficient, which is both sound and exact.
  // Deliberately NOT "always keep": a retained tiny coefficient fails
  // the dynamism screen and discards the WHOLE cut.
  // (rationale + measurements: docs/intersection_cuts.md)
  //
  // Box source matches the cut's validity scope, exactly as the ray
  // `range` derivation above does: the globalized build (global==true) is
  // pooled for the whole tree, so it uses the GLOBAL domain; the local
  // build (global==false) is valid only against the LP's own bounds,
  // which at the root ARE the global bounds and at an interior node are
  // the node's (that build's only sink is the root pool; below the root it
  // is scored and selected, and only its globalized companion is kept).
  // No finite maximum in the needed direction -> KEEP the coefficient
  // rather than dropping it uncompensated.
  // (All of the above is the shared helper's policy, parameterized here as
  // kGe / max_shift = feastol / this build's box.)
  const double* box_lo =
      global ? gdom.col_lower_.data() : model_lp.col_lower;
  const double* box_up =
      global ? gdom.col_upper_.data() : model_lp.col_upper;
  out.inds.clear();
  out.vals.clear();
  for (HighsInt j = 0; j < numCol; ++j) {
    if (cut_coeff_[j] == 0.0) continue;
    out.inds.push_back(j);
    out.vals.push_back(cut_coeff_[j]);
  }
  highsSafeDropTinyCoefficientsOverBox(out.inds, out.vals, cut_rhs,
                                       HighsCutSense::kGe, box_lo, box_up,
                                       /*tiny_tol=*/1e-10,
                                       /*max_shift=*/feastol);
  if (out.inds.empty()) {
    if (cdiag.enabled) ++cdiag.f_empty;
    return false;
  }

  // Normalize by max coefficient to improve LP numerical conditioning.
  double maxc = 0.0;
  for (double v : out.vals) maxc = std::max(maxc, std::abs(v));
  if (maxc > 1e-10) {
    for (double& v : out.vals) v /= maxc;
    cut_rhs /= maxc;
  }

  // Reject numerically unreliable cuts: after normalization the largest
  // magnitude is 1, so the dynamism is 1 / min |a_j|.
  double minc = kHighsInf;
  for (double v : out.vals) minc = std::min(minc, std::abs(v));
  if (minc * maxDynamism() < 1.0) {
    if (cdiag.enabled) ++cdiag.f_dyn;
    return false;
  }

  out.rhs = cut_rhs;
  HighsCDouble viol = cut_rhs;
  HighsCDouble sqnorm = 0.0;
  for (size_t i = 0; i < out.inds.size(); ++i) {
    viol -= out.vals[i] * sol.col_value[out.inds[i]];
    sqnorm += out.vals[i] * out.vals[i];
  }
  if (double(viol) <= feastol) {
    if (cdiag.enabled) ++cdiag.f_viol;
    return false;  // defensive
  }
  out.norm = std::sqrt(double(sqnorm));
  out.score = double(viol) /
              (double(out.inds.size()) * std::max(out.norm, 1e-30));
  return true;
}

#ifdef HIGHS_DEBUGSOL
namespace {
// Does the NODE (its column bounds and its model-row bounds, i.e. every
// branching decision on the path) still contain the debug reference point?
// Only then is a node-derived cut excluding the reference a validity bug.
bool debugNodeContainsReference(const HighsMipSolver& mip,
                                const HighsLpRelaxation::ModelView& model_lp,
                                const HighsLpRelaxation::MatrixView& A,
                                HighsInt numCol,
                                HighsInt numRow) {
  bool dbg_node_contains = false;
  if (mip.mipdata_->debugSolution.debugSolActive) {
    const auto& dsol = mip.mipdata_->debugSolution.debugSolution;
    if ((HighsInt)dsol.size() >= numCol) {
      dbg_node_contains = true;
      for (HighsInt j = 0; j < numCol && dbg_node_contains; ++j)
        dbg_node_contains = dsol[j] >= model_lp.col_lower[j] - 1e-6 &&
                            dsol[j] <= model_lp.col_upper[j] + 1e-6;
      const HighsInt nmr = mip.numRow();
      for (HighsInt k = 0; k < nmr && dbg_node_contains; ++k) {
        const auto& ARstart = mip.mipdata_->ARstart_;
        if (k + 1 >= (HighsInt)ARstart.size()) break;
        HighsCDouble a = 0.0;
        for (HighsInt e = ARstart[k]; e < ARstart[k + 1]; ++e)
          a += mip.mipdata_->ARvalue_[e] * dsol[mip.mipdata_->ARindex_[e]];
        dbg_node_contains = double(a) >= model_lp.row_lower[k] - 1e-6 &&
                            double(a) <= model_lp.row_upper[k] + 1e-6;
      }
    }
    // The node still contains the reference point: then EVERY row currently in
    // this node's LP -- model rows and every separator's cut rows alike -- must
    // hold at it.  A violated cut row here is a validity bug no matter which
    // separator produced it, so report it (once per row, per node).
    static const bool dbg_lpscan =
        highs::bilevel::util::hbs_env_on("HBS_DBGSOL_LPSCAN", false);
    if (dbg_node_contains && dbg_lpscan) {
      std::vector<double> ract(numRow, 0.0);
      for (HighsInt j = 0; j < numCol; ++j) {
        const double v = dsol[j];
        if (v == 0.0) continue;
        for (HighsInt e = A.start[j]; e < A.start[j + 1]; ++e)
          ract[A.index[e]] += A.value[e] * v;
      }
      for (HighsInt k = mip.numRow(); k < numRow; ++k) {
        const double lo = model_lp.row_lower[k], up = model_lp.row_upper[k];
        const double vio = std::max(lo - ract[k], ract[k] - up);
        if (vio > 1e-6)
          std::fprintf(stderr,
                       "[dbgsol-lpscan] LP cut row %d (%s) violated by %.6g at "
                       "the reference point (act=%.10g in [%g, %g])\n",
                       (int)k,
                       "cutpool", vio,
                       ract[k], lo, up);
      }
    }
  }
  return dbg_node_contains;
}
}  // namespace
#endif

// One-shot analytics (HIGHS_COMPL_ANALYTICS=1): how many pair sides carry
// finite upper bounds -- i.e. how much tilt-strengthening potential exists
// on the λ side and the s side -- and how large the λ bounds are.  Bounds
// are read from the LP at the first separation call (root bounds unless
// node cuts fire first).
void HighsComplementarityCuts::reportComplAnalytics(const SepCtx& ctx) const {
  static bool analytics_done = false;
  if (analytics_done || !std::getenv("HIGHS_COMPL_ANALYTICS")) return;
  analytics_done = true;
  const auto& pairs = ctx.mip.model_->bilevel_.pairs;
  const auto& row_pairs = ctx.mip.model_->bilevel_.row_pairs;
  const HighsLpRelaxation::ModelView& model_lp = ctx.model_lp;
  const HighsInt numCol = ctx.numCol;
  const HighsInt numRow = ctx.numRow;
  auto stats = [](std::vector<double>& v) {
    std::sort(v.begin(), v.end());
    std::fprintf(stderr, "min %.3g / med %.3g / max %.3g", v.front(),
                 v[v.size() / 2], v.back());
  };
  std::vector<double> lub;
  HighsInt col_l_fin = 0, col_s_fin = 0;
  for (const auto& pair : pairs) {
    if (model_lp.col_upper[pair.second] < kHighsInf) {
      ++col_l_fin;
      lub.push_back(model_lp.col_upper[pair.second]);
    }
    // finite s-RESIDUAL bound: the far bound of the column relative to
    // the pair's reference bound
    const double far = pair.at_upper ? -model_lp.col_lower[pair.first]
                                     : model_lp.col_upper[pair.first];
    if (far < kHighsInf) ++col_s_fin;
  }
  HighsInt row_l_fin = 0, row_s_fin = 0;
  for (const auto& rpair : row_pairs) {
    const HighsInt row = rpair.first, col_l = rpair.second;
    if (row < 0 || row >= numRow || col_l < 0 || col_l >= numCol) continue;
    if (model_lp.col_upper[col_l] < kHighsInf) {
      ++row_l_fin;
      lub.push_back(model_lp.col_upper[col_l]);
    }
    const double s_sign = rpair.at_upper ? 1.0 : -1.0;
    if (rowResidualUpperBound(ctx, row, s_sign, rpair.bound_val, false) <
        kHighsInf)
      ++row_s_fin;
  }
  std::fprintf(stderr,
               "[compl-analytics] col pairs %d: finite λ-ub %d, finite "
               "s-ub %d | row pairs %d: finite λ-ub %d, finite res-ub %d\n",
               (int)pairs.size(), (int)col_l_fin, (int)col_s_fin,
               (int)row_pairs.size(), (int)row_l_fin, (int)row_s_fin);
  std::fprintf(stderr,
               "[compl-analytics] λ-side tilt potential: %d/%d pairs; "
               "s-side tilt potential: %d/%d pairs",
               (int)(col_l_fin + row_l_fin),
               (int)(pairs.size() + row_pairs.size()),
               (int)(col_s_fin + row_s_fin),
               (int)(pairs.size() + row_pairs.size()));
  if (!lub.empty()) {
    std::fprintf(stderr, "; finite λ-ub magnitudes: ");
    stats(lub);
  }
  std::fprintf(stderr, "\n");
}

// Evaluate phase: collect violated pairs sorted by product s * λ (largest
// first); see ViolatedPair (file scope) for the member semantics.  Reads the
// basis-position maps built by the caller.
void HighsComplementarityCuts::collectViolatedPairs(SepCtx& ctx) {
  const HighsMipSolver& mip = ctx.mip;
  const auto& pairs = mip.model_->bilevel_.pairs;
  const auto& row_pairs = mip.model_->bilevel_.row_pairs;
  const HighsLpRelaxation::Solution& sol = ctx.sol;
  const HighsLpRelaxation::ModelView& model_lp = ctx.model_lp;
  const HighsInt numCol = ctx.numCol;
  const HighsInt numRow = ctx.numRow;
  const double feastol = ctx.feastol;

  std::vector<ViolatedPair>& violated = ctx.violated;
  violated.reserve(pairs.size() + row_pairs.size());
  for (const auto& pair : pairs) {
    const HighsInt col_s = pair.first, col_l = pair.second;
    // s side measured as its RESIDUAL from the pair's reference bound; an
    // upper-side pair's residual moves opposite to the column, which the
    // existing >= -row s_sign machinery expresses (ys = s_sign * tableau).
    // The residual's valid upper bound comes from the column's model
    // bounds: bound_val - col_lower for upper side, col_upper - bound_val
    // for lower side (col_upper for the historic bound_val == 0 pairs).
    const double s_val = pair.at_upper
                             ? pair.bound_val - sol.col_value[col_s]
                             : sol.col_value[col_s] - pair.bound_val;
    const double l_val = sol.col_value[col_l];
    if (s_val <= feastol || l_val <= feastol) continue;
    HighsInt p_s = col_to_basis_row_[col_s];
    HighsInt p_l = col_to_basis_row_[col_l];
    // A nonbasic side is handled with a synthetic unit tableau row (see
    // ViolatedPair::s_unit_row); only a genuinely un-expressible side --
    // there is none for structural columns -- would be skipped.
    const bool s_unit = p_s < 0;
    const bool l_unit = p_l < 0;
    const double s_res_ub =
        pair.at_upper
            ? (model_lp.col_lower[col_s] <= -kHighsInf
                   ? kHighsInf
                   : pair.bound_val - model_lp.col_lower[col_s])
            : (model_lp.col_upper[col_s] >= kHighsInf
                   ? kHighsInf
                   : model_lp.col_upper[col_s] - pair.bound_val);
    violated.push_back({p_s, p_l, s_val, l_val, s_res_ub,
                        model_lp.col_upper[col_l],
                        pair.at_upper ? -1.0 : 1.0, s_val * l_val, col_s,
                        false, col_l, pair.bound_val, s_unit, l_unit});
  }
  if (!row_pairs.empty() &&
      (HighsInt)sol.row_value.size() == numRow) {
    for (const auto& rpair : row_pairs) {
      const HighsInt row = rpair.first, col_l = rpair.second;
      if (row < 0 || row >= numRow || col_l < 0 || col_l >= numCol) continue;
      // Residual from the pair's stored side/reference bound.  A row pinned
      // active by branching has its activity forced to that bound, so res ~ 0
      // and the pair drops out below -- the same verdict the old
      // bound-structure reading gave by classifying it an equality.
      const double act = sol.row_value[row];
      const double s_sign = rpair.at_upper ? 1.0 : -1.0;
      const double res = rpair.at_upper ? rpair.bound_val - act
                                        : act - rpair.bound_val;
      const double l_val = sol.col_value[col_l];
      if (res <= feastol || l_val <= feastol) continue;
      HighsInt p_s = row_to_basis_row_[row];
      HighsInt p_l = col_to_basis_row_[col_l];
      // A violated row pair's logical is basic (a nonbasic logical means
      // the row is at a bound, i.e. residual 0), so only the dual side can
      // be nonbasic here (at a positive committed upper bound).
      if (p_s < 0) continue;
      const bool l_unit = p_l < 0;
      violated.push_back({p_s, p_l, res, l_val,
                          rowResidualUpperBound(ctx, row, s_sign,
                                                rpair.bound_val, false),
                          model_lp.col_upper[col_l], s_sign, res * l_val, row,
                          true, col_l, rpair.bound_val, false, l_unit});
    }
  }
}

// Assemble phase: node cuts bypass the cut pool, so select here: greedily
// accept the best-scored candidates (efficacy with a support penalty, the
// same score HighsCutPool::separate uses) while rejecting candidates nearly
// parallel to an already accepted cut.  Only the globally valid shifted-apex
// variant of an accepted candidate reaches the pool; the local row itself is
// not delivered anywhere.
void HighsComplementarityCuts::selectNodeCuts(SepCtx& ctx,
                                              std::vector<Candidate>& candidates,
                                              HighsInt node_depth,
                                              HighsInt effective_limit,
                                              HighsInt& cutsAdded) {
  if (ctx.atRoot || candidates.empty()) return;
  std::sort(candidates.begin(), candidates.end(),
            [](const Candidate& a, const Candidate& b) {
              return a.score > b.score;
            });
  // Add-time efficacy floor (see the FloorStat block at the top of this
  // file).  Drops the tail of the sorted candidate list before the budget
  // and parallelism filters see it, so a weak cut is not merely
  // out-prioritised but never added at all.
  size_t n_pass = candidates.size();
  const bool floor_here =
      nodeCutMinScore() != 0 && node_depth > nodeCutMinScoreDepth();
  if (!floor_here) {
    // no filtering at this node
  } else if (nodeCutMinScore() == 2) {
    // Per-round relative floor: drop everything below f * (best score in
    // this round).  candidates[0] always clears it, so a round never goes
    // empty; there is no cross-round state, hence nothing to ratchet.
    const double minScore = nodeCutMinScoreF0() * candidates[0].score;
    size_t k = 0;
    while (k < candidates.size() && candidates[k].score >= minScore) ++k;
    n_pass = std::max(k, size_t{1});
    if (fstat.enabled && !ctx.mip.submip) {
      ++fstat.rounds;
      fstat.cand += (long)candidates.size();
      fstat.passed += (long)n_pass;
      if (n_pass == candidates.size()) ++fstat.tightened;
    }
    if (n_pass < candidates.size()) candidates.resize(n_pass);
  } else if (nodeCutMinScore() == 1) {
    if (node_min_score_factor_ < 0.0)
      node_min_score_factor_ = nodeCutMinScoreF0();
    node_best_score_ = std::max(node_best_score_, candidates[0].score);
    const double minScore = node_min_score_factor_ * node_best_score_;
    size_t k = 0;
    while (k < candidates.size() && candidates[k].score >= minScore) ++k;
    // HighsCutPool uses n/20; at node scale n is at most
    // candidateMult()*cut_limit (10 by default), so n/20 is 0 and the
    // relax branch below would be inert.  HBS_CUT_MINSCORE_LOW exposes
    // the divisor so the starvation guard can be made to bite.
    static const size_t low_div = [] {
      const char* p = std::getenv("HBS_CUT_MINSCORE_LOW");
      return p ? (size_t)std::max(1, std::atoi(p)) : (size_t)20;
    }();
    const size_t lowerThreshold = candidates.size() / low_div;
    const size_t upperThreshold = candidates.size() - 1;
    bool relaxed = false, tightened = false;
    if (k <= lowerThreshold) {
      // Never starve a round below half its candidates; re-derive the
      // factor from the candidate that ends up at the boundary.
      k = std::max(candidates.size() / 2, size_t{1});
      node_min_score_factor_ =
          candidates[k - 1].score / std::max(node_best_score_, 1e-30);
      relaxed = true;
    } else if (k > upperThreshold) {
      node_min_score_factor_ =
          candidates[upperThreshold].score / std::max(node_best_score_, 1e-30);
      tightened = true;
    }
    n_pass = k;
    if (fstat.enabled && !ctx.mip.submip) {
      ++fstat.rounds;
      fstat.cand += (long)candidates.size();
      fstat.passed += (long)n_pass;
      if (relaxed) ++fstat.relaxed;
      if (tightened) ++fstat.tightened;
    }
    if (n_pass < candidates.size()) candidates.resize(n_pass);
  }
  // Accepted cuts are kept SPARSE; one reusable dense scatter of the
  // CANDIDATE serves every parallelism dot product.  Each dot sums the
  // same nonzero products in the same ascending-index order as the old
  // dense-accepted form (indices absent from either cut contribute an
  // exact 0), so the dot results are identical.
  std::vector<std::vector<HighsInt>> accepted_inds;
  std::vector<std::vector<double>> accepted_vals;
  std::vector<double> accepted_norms;
  std::vector<double> dense(ctx.numCol, 0.0);
  for (const Candidate& cand : candidates) {
    if (cutsAdded >= effective_limit) {
      if (cstat.enabled && !ctx.mip.submip) ++cstat.hit_limit;
      break;
    }
    for (size_t i = 0; i < cand.inds.size(); ++i)
      dense[cand.inds[i]] = cand.vals[i];
    bool parallel = false;
    for (size_t a = 0; a < accepted_inds.size() && !parallel; ++a) {
      double dot = 0.0;
      for (size_t i = 0; i < accepted_inds[a].size(); ++i)
        dot += accepted_vals[a][i] * dense[accepted_inds[a][i]];
      parallel =
          std::abs(dot) > maxParallelism() * cand.norm * accepted_norms[a];
    }
    // Clear only the touched entries; the scatter stays all-zero between
    // candidates.
    for (size_t i = 0; i < cand.inds.size(); ++i) dense[cand.inds[i]] = 0.0;
    if (parallel) {
      if (cstat.enabled && !ctx.mip.submip) ++cstat.rej_par;
      continue;
    }

    // The node cut itself is not delivered anywhere: only its globally
    // valid shifted-apex variant is pooled below.  It is still counted, so
    // the cut limit, the parallelism filter and hence the pooled global set
    // are exactly what they were when the local row was appended too.
    ++cutsAdded;
    // Accepted candidate: pool its globally valid variant (mode 2).
    if (!cand.ginds.empty())
      poolGlobalCut(ctx, cand.ginds, cand.gvals, cand.grhs,
                    HighsCutSense::kGe, /*is_bpc=*/false);
    accepted_inds.push_back(cand.inds);
    accepted_vals.push_back(cand.vals);
    accepted_norms.push_back(cand.norm);
  }
}

// Refine phase: one pass over the violated pairs.  Extracts the tableau /
// basis-inverse rows for both sides, builds the tilt variants and the
// globally valid shifted-apex companion, pools root cuts directly and
// returns node cuts as scored candidates for selectNodeCuts.
//
// Every local below is an alias for a field of the per-call context, kept
// under its original name so the body is unchanged from when it was inline
// in separateLpSolution.
// Debug validity check against a known-feasible reference solution.
// Cuts here are valid for the domain they were derived on: node
// builds for the node domain, globalized/root cuts for the *current
// global domain* -- which is optimality-tightened (redcost fixing,
// depth-0 bound promotions), so a reference optimum that the domain has
// already excluded may legitimately violate them.  A violation is only
// reported as VIOLATED when the reference still lies inside the current
// global domain (a definite validity bug for global/root cuts);
// otherwise it is reported informationally as excluded-by-domain.
void HighsComplementarityCuts::debugCheckCut(const SepCtx& ctx, size_t vi,
                                             const BuiltCut& c,
                                             const char* tag) const {
  const ViolatedPair& vp = ctx.violated[vi];
  const double s_val = vp.s_val;
  const double l_val = vp.l_val;
  const HighsMipSolver& mip = ctx.mip;
  const HighsInt numCol = ctx.numCol;
  const HighsInt numModelRow = ctx.numModelRow;
  const HighsDomain& gdom = ctx.gdom;
  const std::vector<double>& growLower = ctx.growLower;
  const std::vector<double>& growUpper = ctx.growUpper;
  const bool atRoot = ctx.atRoot;
#ifdef HIGHS_DEBUGSOL
  const bool dbg_node_contains = ctx.dbg_node_contains;
#endif
#ifdef HIGHS_DEBUGSOL
  // Prefer the DebugSol facility's PRESOLVED-space mapping when active:
  // the env-file reference is in original space and misaligns under
  // presolve.
  if (mip.mipdata_->debugSolution.debugSolActive) {
    const auto& dsol = mip.mipdata_->debugSolution.debugSolution;
    if ((HighsInt)dsol.size() >= numCol) {
      double act = 0.0;
      for (size_t i = 0; i < c.inds.size(); ++i)
        act += c.vals[i] * dsol[c.inds[i]];
      if (act < c.rhs - 1e-6)
        std::fprintf(stderr,
                     "[compl-cut-check/dbgsol] VIOLATED %s cut from %s "
                     "pair (id_s=%d s_sign=%+.0f bv=%g s_val=%g l_val=%g "
                     "s_ub=%g l_ub=%g) atRoot=%d nodeContains=%d: "
                     "act=%.10g rhs=%.10g | min_t=%.6g kind=%d idx=%d\n",
                     tag, vp.s_is_row ? "row" : "col", (int)vp.id_s,
                     vp.s_sign, vp.s_bound_val, s_val, l_val, vp.s_ub,
                     vp.l_ub, (int)atRoot, (int)dbg_node_contains, act,
                     c.rhs, c.min_t, c.kind, (int)c.idx);
    }
  }
#endif
  const std::vector<double>& ref = debugCheckSolution();
  if ((HighsInt)ref.size() < numCol) return;
  ++debugCheckCount;
  double act = 0.0;
  for (size_t i = 0; i < c.inds.size(); ++i)
    act += c.vals[i] * ref[c.inds[i]];
  if (act >= c.rhs - 1e-6) return;
  bool inDomain = true;
  for (HighsInt j = 0; j < numCol && inDomain; ++j)
    inDomain = ref[j] >= gdom.col_lower_[j] - 1e-6 &&
               ref[j] <= gdom.col_upper_[j] + 1e-6;
  for (HighsInt k = 0; k < numModelRow && inDomain; ++k) {
    const auto& ARstart = mip.mipdata_->ARstart_;
    if (k + 1 >= (HighsInt)ARstart.size()) break;
    HighsCDouble a = 0.0;
    for (HighsInt e = ARstart[k]; e < ARstart[k + 1]; ++e)
      a += mip.mipdata_->ARvalue_[e] * ref[mip.mipdata_->ARindex_[e]];
    inDomain = double(a) >= growLower[k] - 1e-6 &&
               double(a) <= growUpper[k] + 1e-6;
  }
  std::fprintf(stderr,
               "[compl-cut-check] %s %s cut from %s pair "
               "(id_s=%d s_sign=%+.0f s_val=%g l_val=%g) atRoot=%d: "
               "act=%.10g rhs=%.10g viol=%.3g\n",
               inDomain ? "VIOLATED" : "excluded-by-domain", tag,
               vp.s_is_row ? "row" : "col", (int)vp.id_s, vp.s_sign,
               s_val, l_val, (int)atRoot, act, c.rhs, c.rhs - act);
}

// Globally valid shifted-apex variant (see file header): the pair
// margins at the shifted apex follow from the precollected apex
// displacements and this pair's tableau data.  Derived independently of
// the local variants below -- same tableau work, one extra dense pass.
// The β tilt is skipped here (its best-of-both scoring would double the
// extra dense passes); the α tilt is re-anchored on globally valid
// bounds relative to the shifted margins.
// Returns true and fills `gcut` when a globally valid variant survived; the
// caller only invokes this when globalization is armed for the round.
bool HighsComplementarityCuts::buildGlobalApexVariant(SepCtx& ctx, size_t vi,
                                                      BuiltCut& gcut) {
  const ViolatedPair& vp = ctx.violated[vi];
  const double s_val = vp.s_val;
  const double l_val = vp.l_val;
  const double s_sign = vp.s_sign;
  const HighsMipSolver& mip = ctx.mip;
  const double feastol = ctx.feastol;
  const HighsDomain& gdom = ctx.gdom;
  const std::vector<ApexShift>& shifted_cols = ctx.shifted_cols;
  const std::vector<ApexShift>& shifted_rows = ctx.shifted_rows;
  // Thin binding of buildCutForPair to this pair's s_sign, as in the caller.
  auto buildCut = [&](double alpha, double beta, double v_s, double v_l,
                      bool global, BuiltCut& out) -> bool {
    return buildCutForPair(ctx, alpha, beta, v_s, v_l, s_sign, global, out);
  };
  bool have_gcut = false;
  HighsCDouble dv_s = 0.0, dv_l = 0.0;
  for (const ApexShift& sh : shifted_cols) {
    dv_s += sh.delta * (s_sign * tableau_row_s_[sh.idx]);
    dv_l += sh.delta * tableau_row_l_[sh.idx];
  }
  for (const ApexShift& sh : shifted_rows) {
    dv_s += sh.delta * (s_sign * bi_row_s_[sh.idx]);
    dv_l += sh.delta * bi_row_l_[sh.idx];
  }
  const double gs = s_val + double(dv_s);
  const double glam = l_val + double(dv_l);
  ++gstats.attempts;
  ++mip.mipdata_->globalize_attempts_;
  if (cdiag.enabled) {
    ++cdiag.g_attempt;
    cdiag.g_absdvs += std::abs(double(dv_s));
    cdiag.g_absdvl += std::abs(double(dv_l));
    if (gs <= feastol) ++cdiag.g_dead_s;
    if (glam <= feastol) ++cdiag.g_dead_l;
  }
  // Both margins must survive the shift: otherwise the shifted apex has
  // left int Q and this basis yields no globally valid cut.  The
  // margin-death rate drives the probing-window regime decision.
  if (gs <= feastol || glam <= feastol) {
    ++gstats.margin_dead;
    ++mip.mipdata_->globalize_margin_dead_;
  }
  decideGlobalizePhase(ctx);
  if (gs > feastol && glam > feastol) {
    double galpha = 0.0;
    double gv_l = glam;
    const double gtilt = tiltFraction();
    if (gtilt > 0.0) {
      // Globally valid upper bound on the s RESIDUAL, side-aware: for
      // an upper-side pair (s = bound_val - x) the residual's bound
      // comes from the column's global LOWER bound; the raw column
      // upper bound would be wrong there.
      const double gs_ub =
          vp.s_is_row ? rowResidualUpperBound(ctx, vp.id_s, s_sign,
                                              vp.s_bound_val, true)
          : vp.s_sign > 0
              ? (gdom.col_upper_[vp.id_s] >= kHighsInf
                     ? kHighsInf
                     : gdom.col_upper_[vp.id_s] - vp.s_bound_val)
              : (gdom.col_lower_[vp.id_s] <= -kHighsInf
                     ? kHighsInf
                     : vp.s_bound_val - gdom.col_lower_[vp.id_s]);
      const double gs_gap = gs_ub - gs;
      if (gs_ub < kHighsInf && gs_gap > feastol &&
          gs_gap <= kTiltFarBound * std::max(1.0, gs)) {
        galpha = gtilt * glam / gs_gap;
        gv_l = glam - galpha * gs_gap;
      }
    }
    if (!buildCut(galpha, 0.0, gs, gv_l, /*global=*/true, gcut)) {
      ++gstats.build_dead;
    } else {
      have_gcut = true;
    }
    // Untilted global variant (see tiltBestOf).
    if (tiltBestOf() && galpha > 0.0) {
      BuiltCut gplain;
      if (buildCut(0.0, 0.0, gs, glam, /*global=*/true, gplain) &&
          (!have_gcut || gplain.score > gcut.score)) {
        gcut = std::move(gplain);
        have_gcut = true;
      }
    }
    if (have_gcut) debugCheckCut(ctx, vi, gcut, "global");
  }
  return have_gcut;
}

// R12 dense intersection cuts.  A cut's support is the union of its column
// rays and of the rows of every nonbasic row ray (expanded through A), so a
// ray through a long row (the strong-duality aggregate and corner rows of
// the pair models, 500-1500 entries) or through an earlier dense cut makes
// the cut dense, and each dense cut in the LP makes the next round's cuts
// dense in turn.  On interKP-500-100-3-1 (probe-route root) 27 cuts of 1380
// entries enter in one round, the LP grows from 6.7k to ~95k entries, and
// the tree takes 1.4x the nodes at twice the cost per node, in both node-LP
// solvers.  The dense cuts have the HIGHER efficacy (0.58 vs 0.27 for the
// sparse ones) and lift the root bound, so no efficacy test separates them.
//   dense length  max(HBS_CUT_DENSE_FRAC x columns, HBS_CUT_DENSE_MINNZ),
//                 defaults 0.3 and 200 (the engine's dense-row rule, R10);
//   budget        HBS_CUT_DENSE_BUDGET = beta (default 0): dense cuts are
//                 pooled while their entries total at most beta x the
//                 entries of the model rows; beta < 0 disables the rule.
//                 beta 1 and 2 (4-9 dense cuts on interKP) kept most of the
//                 node increase, so the default admits none.
// Measured on the 137 of 326 espresso+lungo instances where it fires
// (-t 60): solved counts unchanged, shifted geomean 0.92 (engine node LPs)
// and 0.91 (reference node LPs); interKP-500-100-{2-2,4-2,3-1} 0.19-0.43
// (report R12).
static double denseCutLength(HighsInt numCol) {
  static const double frac = [] {
    const char* p = std::getenv("HBS_CUT_DENSE_FRAC");
    return p ? std::atof(p) : 0.3;
  }();
  static const double minNz = [] {
    const char* p = std::getenv("HBS_CUT_DENSE_MINNZ");
    return p ? std::atof(p) : 200.0;
  }();
  return std::max(frac * double(numCol), minNz);
}
static double denseCutBudget() {
  static const double beta = [] {
    const char* p = std::getenv("HBS_CUT_DENSE_BUDGET");
    return p ? std::atof(p) : 0.0;
  }();
  return beta;
}

void HighsComplementarityCuts::buildCutCandidates(
    SepCtx& ctx, bool globalize, std::vector<Candidate>& candidates,
    HighsInt& cutsAdded) {
  HighsLpRelaxation& lp = ctx.lpRelaxation;
  const HighsMipSolver& mip = ctx.mip;
  const HighsInt numCol = ctx.numCol;
  const HighsInt numRow = ctx.numRow;
  const HighsInt numModelRow = ctx.numModelRow;
  const double feastol = ctx.feastol;
  const HighsDomain& gdom = ctx.gdom;
  const std::vector<double>& growLower = ctx.growLower;
  const std::vector<double>& growUpper = ctx.growUpper;
  const bool atRoot = ctx.atRoot;
  HighsCutPool& cutpool = ctx.cutpool;
  std::vector<ViolatedPair>& violated = ctx.violated;
  const std::vector<char>& is_lambda_col = ctx.is_lambda_col;
  const std::vector<ApexShift>& shifted_cols = ctx.shifted_cols;
  const std::vector<ApexShift>& shifted_rows = ctx.shifted_rows;
#ifdef HIGHS_DEBUGSOL
  const bool dbg_node_contains = ctx.dbg_node_contains;
#endif

  // Reusable dense buffers (persistent members; assign() gives them the
  // same size and zero contents the old per-call construction did, while
  // keeping the heap capacity across calls).
  tableau_row_s_.assign(numCol, 0.0);
  tableau_row_l_.assign(numCol, 0.0);
  bi_row_s_.assign(numRow, 0.0);
  bi_row_l_.assign(numRow, 0.0);
  cut_coeff_.assign(numCol, 0.0);
  row_inv_t_.assign(numRow, 0.0);
  std::vector<HighsInt> cut_inds;
  std::vector<double> cut_vals;

  if (!atRoot) candidates.reserve(violated.size());

  for (size_t vi = 0; vi < violated.size(); ++vi) {
    const ViolatedPair& vp = violated[vi];
    const HighsInt p_s = vp.p_s, p_l = vp.p_l;
    const double s_val = vp.s_val;
    const double l_val = vp.l_val;
    const double s_sign = vp.s_sign;

    // B^{-1} rows for row (logical) steps, and tableau rows (B^{-1}A)_{p,:}
    // for structural column steps -- for a BASIC side.  A NONBASIC side is
    // its own nonbasic coordinate: its expression over the nonbasics is the
    // unit vector on itself and no logical enters, so synthesize
    // tableau_row = e_col, bi_row = 0 with no BTRAN at all (see
    // ViolatedPair::s_unit_row).  Reuse of the B^{-T}e_p vector between
    // getBasisInverseRow and getReducedRow halves the BTRANs per basic side;
    // the cut coefficients are bit-identical.  HBS_CCUT_NO_BTRAN_REUSE=1
    // restores the recompute path (A/B check).
    static const bool _no_reuse =
        std::getenv("HBS_CCUT_NO_BTRAN_REUSE") != nullptr;
    if (vp.s_unit_row) {
      std::fill(bi_row_s_.begin(), bi_row_s_.end(), 0.0);
      std::fill(tableau_row_s_.begin(), tableau_row_s_.end(), 0.0);
      // -1, not +1: the machinery's convention is "a basic entity's value
      // moves as -tableau * t along ray t".  The nonbasic member's own value
      // moves as +t along its own ray, so mimicking the convention needs
      // tableau = -e_col.  (+1 inverts the member's own ray direction and
      // produced invalid cuts: docs/intersection_cuts.md)
      tableau_row_s_[vp.id_s] = -1.0;
    } else {
      if (lp.basisInverseRowDense(p_s, bi_row_s_.data()) != LpReturn::kOk)
        continue;
      const double* reuse_s = _no_reuse ? nullptr : bi_row_s_.data();
      if (lp.tableauRowDense(p_s, tableau_row_s_.data(), reuse_s) !=
          LpReturn::kOk)
        continue;
    }
    if (vp.l_unit_row) {
      std::fill(bi_row_l_.begin(), bi_row_l_.end(), 0.0);
      std::fill(tableau_row_l_.begin(), tableau_row_l_.end(), 0.0);
      // -1 for the same value-convention reason as the s side above
      tableau_row_l_[vp.col_l] = -1.0;
    } else {
      if (lp.basisInverseRowDense(p_l, bi_row_l_.data()) != LpReturn::kOk)
        continue;
      const double* reuse_l = _no_reuse ? nullptr : bi_row_l_.data();
      if (lp.tableauRowDense(p_l, tableau_row_l_.data(), reuse_l) !=
          LpReturn::kOk)
        continue;
    }

    // Build one cut for a given tilt configuration: thin binding of the
    // extracted buildCutForPair (see its definition above, including the
    // tilt semantics and the rayStep soundness contract) to this pair's
    // s_sign and the per-call context.
    auto buildCut = [&](double alpha, double beta, double v_s, double v_l,
                        bool global, BuiltCut& out) -> bool {
      return buildCutForPair(ctx, alpha, beta, v_s, v_l, s_sign, global, out);
    };

    // Globally valid shifted-apex variant of this pair (see
    // buildGlobalApexVariant).
    BuiltCut gcut;
    const bool have_gcut = globalize && buildGlobalApexVariant(ctx, vi, gcut);
    // Mode 1 pools every built global variant immediately; mode 2 defers to
    // the node-cut selection below and pools only accepted candidates.
    if (have_gcut && globalizeNodeCuts() == 1)
      poolGlobalCut(ctx, gcut.inds, gcut.vals, gcut.rhs, HighsCutSense::kGe,
                    /*is_bpc=*/false);

    // Tilt configurations.  The α (s̄-side) tilt is applied per the far-bound
    // guard.  The β (λ̄-side) tilt always sacrifices tiltLambdaFraction of
    // the s margin while a far bound buys little slope, so instead of a
    // fixed policy the cut is built with and without it and the deeper
    // (better-scored) variant wins -- the tableau work above is shared, only
    // the dense pass repeats.
    const double tilt = tiltFraction();
    double alpha = 0.0;
    double v_l = l_val;
    if (tilt > 0.0) {
      const double s_gap = vp.s_ub - s_val;
      if (vp.s_ub < kHighsInf && s_gap > feastol &&
          s_gap <= kTiltFarBound * std::max(1.0, s_val)) {
        alpha = tilt * l_val / s_gap;
        v_l = l_val - alpha * s_gap;
      }
    }

    BuiltCut base, tilted, notilt;
    const bool have_base = buildCut(alpha, 0.0, s_val, v_l, false, base);
    bool have_tilted = false;
    const double tilt_l = tiltLambdaFraction();
    if (tilt_l > 0.0) {
      const double l_gap = vp.l_ub - l_val;
      if (vp.l_ub < kHighsInf && l_gap > feastol) {
        const double beta = tilt_l * s_val / l_gap;
        have_tilted =
            buildCut(alpha, beta, s_val - beta * l_gap, v_l, false, tilted);
      }
    }
    // Untilted variant (see tiltBestOf): only meaningful when alpha fired.
    const bool have_notilt =
        tiltBestOf() && alpha > 0.0 &&
        buildCut(0.0, 0.0, s_val, l_val, false, notilt);
    if (!have_base && !have_tilted && !have_notilt) continue;
    const BuiltCut* winp = nullptr;
    if (have_base) winp = &base;
    if (have_tilted && (!winp || tilted.score > winp->score)) winp = &tilted;
    if (have_notilt && (!winp || notilt.score > winp->score)) winp = &notilt;
    const BuiltCut& win = *winp;

    debugCheckCut(ctx, vi, win, atRoot ? "root" : "local");

    // R12 dense-cut rule (see denseCutLength): at the root, a cut longer
    // than the dense length is pooled only while the dense cuts pooled so
    // far, this one included, hold at most budget x the entries of the
    // model rows; the default budget 0 pools none.  Node builds (off by
    // default) are not affected.
    const bool denseCut =
        atRoot && double(win.inds.size()) > denseCutLength(numCol);
    if (denseCut && denseCutBudget() >= 0.0) {
      bool refuse = denseCutBudget() == 0.0;
      if (!refuse) {
        int64_t modelEntries = 0;
        for (HighsInt el = 0; el < ctx.A.start[numCol]; ++el)
          modelEntries += ctx.A.index[el] < numModelRow;
        refuse = double(dense_nnz_pooled_ + int64_t(win.inds.size())) >
                 denseCutBudget() * double(modelEntries);
      }
      if (refuse) {
        ++dense_refused_;
        continue;
      }
    }

    if (cdiag.enabled) {
      const double minmarg = std::min(s_val, l_val);
      ++cdiag.cuts;
      cdiag.sum_minmarg += minmarg;
      cdiag.sum_mint += std::min(win.min_t, 1e12);
      cdiag.sum_score += win.score;
      if (minmarg > 0.0 && win.min_t < 1e12)
        cdiag.sum_ratio += win.min_t / minmarg;
      if (win.bind_l) ++cdiag.bind_l; else ++cdiag.bind_s;
      if (win.kind == 0) ++cdiag.argmin_col_lower;
      else if (win.kind == 1) ++cdiag.argmin_col_upper;
      else if (win.kind == 2) ++cdiag.argmin_row;
      if (win.kind >= 0 && win.kind <= 1 && win.idx >= 0 &&
          win.idx < (HighsInt)is_lambda_col.size() && is_lambda_col[win.idx])
        ++cdiag.argmin_is_lambda;
      // Latched once: the per-built-cut getenv would rescan the environment
      // on every winning cut.
      static const bool cutrow_diag = [] {
        const char* p = std::getenv("HBS_CUT_DIAG");
        return p && p[0] == '2';
      }();
      if (cutrow_diag)
        std::fprintf(stderr,
                     "[cutrow] s=%.6g l=%.6g s_ub=%.6g l_ub=%.6g mint=%.6g "
                     "viol=%.6g score=%.6g supp=%d nrm=%.4g cray=%d rray=%d "
                     "lray=%d lrayup=%d bind=%c kind=%d lam=%d\n",
                     s_val, l_val, vp.s_ub, vp.l_ub, win.min_t,
                     win.score * double(win.inds.size()) * win.norm, win.score,
                     (int)win.inds.size(), win.norm, win.n_colray, win.n_rowray,
                     win.n_lamray, win.n_lamray_up, win.bind_l ? 'l' : 's',
                     win.kind,
                     (win.kind >= 0 && win.kind <= 1 && win.idx >= 0 &&
                      win.idx < (HighsInt)is_lambda_col.size() &&
                      is_lambda_col[win.idx])
                         ? 1
                         : 0);
    }

    if (atRoot) {
      // Root cuts go through HighsCutGeneration::finalizeAndAddCut -- the
      // entry vanilla HiGHS provides for externally generated cuts (its other
      // caller is HighsPathSeparator).  That buys the coefficient cleanup,
      // the 10*feastol violation check, tightenCoefficients and duplicate
      // rejection that every upstream separator passes through and this one
      // previously skipped by calling cutpool.addCut directly.
      //
      // finalizeAndAddCut works in the a'x <= rhs form, so negate the kGe
      // intersection cut -- exactly the transform addCut applied internally.
      cut_inds = win.inds;
      cut_vals = win.vals;
      for (double& v : cut_vals) v = -v;
      double le_rhs = -win.rhs;
      HighsCutGeneration cutGen(ctx.lpRelaxation, cutpool);
      // skipTinyDrop: skipping the tiny-coefficient drop ENTIRELY is what
      // preserves these cuts.  The drop compensates the rhs over the column's
      // bound, so on a LARGE bound -- and KKT models are full of them -- it
      // moves the cut far enough to erase its violation.  Measured on
      // lotsize_0_100: 757 root cuts pooled in 0.82s with the drop skipped
      // versus 123 and a time limit with it, and merely bounding the shift to
      // feastol still costs 46x.  Keeping every coefficient is sound by
      // construction: an unmodified cut cannot be weakened.
      // propagate = true: the pooled cut takes part in CutpoolPropagation, so
      // it tightens bounds as well as cutting -- deliberate, and the reason
      // this sink does not simply mirror the old direct addCut call.
      // extractCliques = false: these are continuous cuts over KKT variables
      // (slacks and multipliers), so there is no clique structure to find and
      // the extraction is pure cost.  Every cut sink in this fork passes
      // false; only vanilla HiGHS's own binary-row separators want it.
      if (cutGen.finalizeAndAddCut(ctx.gdom, cut_inds, cut_vals, le_rhs,
                                   /*skipTinyDrop=*/true,
                                   /*propagate=*/true,
                                   /*extractCliques=*/false)) {
        ++ic_root_pooled_;
        if (denseCut) dense_nnz_pooled_ += int64_t(cut_inds.size());
      }
      ++cutsAdded;
    } else {
      // Keep as a candidate; scoring and selection happen after the loop.
      Candidate cand;
      cand.inds = win.inds;
      cand.vals = win.vals;
      cand.rhs = win.rhs;
      cand.norm = win.norm;
      cand.score = win.score;
      if (have_gcut && globalizeNodeCuts() == 2) {
        // Relative-score gate (see globalizeMinRelScore): a far-shifted
        // apex leaves a weak global cut -- keep it out of the pool.
        if (gcut.score >= globalizeMinRelScore() * win.score) {
          cand.ginds = std::move(gcut.inds);
          cand.gvals = std::move(gcut.vals);
          cand.grhs = gcut.rhs;
        } else {
          ++gstats.score_dead;
        }
      }
      candidates.push_back(std::move(cand));
    }
  }
}

void HighsComplementarityCuts::separateLpSolution(
    HighsLpRelaxation& lpRelaxation, HighsLpAggregator& /*lpAggregator*/,
    HighsTransformedLp& /*transLp*/, HighsCutPool& cutpool) {
  if (!lpRelaxation.hasFactorization()) return;

  const HighsMipSolver& mip = lpRelaxation.getMipSolver();
  const auto& pairs = mip.model_->bilevel_.pairs;
  const auto& row_pairs = mip.model_->bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) return;

  // The file-static diagnostic accumulators (cdiag/gstats/debug analytics)
  // are unsynchronized; when any of them is enabled, serialize separation
  // calls so parallel workers do not race on them.  All are env-gated
  // measurement aids, normally run at -j 1, so this costs nothing in
  // production runs.
  static std::mutex diag_mu;
  std::unique_lock<std::mutex> diag_lock;
  static const bool analytics_on =
      std::getenv("HIGHS_COMPL_ANALYTICS") != nullptr;
  if (cdiag.enabled || gstats.enabled || analytics_on)
    diag_lock = std::unique_lock<std::mutex>(diag_mu);

  // Respect the enable/disable flag and frequency setting.
  if (!mip.options_mip_->mip_complementarity_cuts) return;

  // Root-vs-node via the explicit root-eval window, NOT num_nodes == 0:
  // num_nodes is only flushed after a plunge completes, so it reads 0 for
  // every node of the FIRST plunge.  Those calls previously took the root
  // branch, and the root branch POOLS the winning locally-derived cone
  // (rays anchored on the node-LOCAL domain, including complementarity
  // branching pins made during the plunge) into the GLOBAL cutpool -- an
  // invalid globalization whenever local != global.  (The same fix was
  // applied to the SD projected-cut separator before it was deleted.)
  const bool atRoot = mip.mipdata_->root_eval_active_;
  if (atRoot && !mip.options_mip_->mip_complementarity_root_cuts) return;
  if (!atRoot && !mip.options_mip_->mip_complementarity_node_cuts) return;
  // Cut-usefulness kill-switch (node cuts only): if the detector found these cuts
  // are bound-neutral churn on this instance (general* family), stop generating
  // them. Root cuts are exempt -- they are measured/decided separately and are
  // not the churn source. See HighsMipSolverData cutuse_*.
  if (!atRoot &&
      mip.mipdata_->cutuse_phase_.load(std::memory_order_relaxed) == 2)
    return;

  // Depth gate (node cuts only).  nodeDepth() is the search depth of the node
  // being separated, refreshed once per HighsSeparation::separate() call.
  const HighsInt node_depth = atRoot ? HighsInt{0} : nodeDepth();
  if (!atRoot && cutDepthMax() > 0 && node_depth > cutDepthMax()) {
    if (cdepth.enabled && !mip.submip) ++cdepth.gated;
    return;
  }

  const HighsInt freq = mip.options_mip_->mip_complementarity_cut_frequency;
  if (freq <= 0) return;
  if (freq > 1 && (mip.mipdata_->num_nodes % freq) != 0) return;

  if (atRoot &&
      cutpool.getNumAvailableCuts() > mip.options_mip_->mip_pool_soft_limit)
    return;

  const HighsLpRelaxation::Solution sol = lpRelaxation.getSolution();
  const HighsLpRelaxation::ModelView model_lp = lpRelaxation.getModelView();
  const HighsLpRelaxation::MatrixView A = lpRelaxation.getMatrixView();

  const HighsInt numCol = lpRelaxation.numCols();
  const HighsInt numRow = lpRelaxation.numRows();
  const double feastol = mip.mipdata_->feastol;

  // Map LP column / LP row logical → basis position (-1 if non-basic).
  col_to_basis_row_.assign(numCol, -1);
  row_to_basis_row_.assign(numRow, -1);
  {
    const HighsInt* basisinds = lpRelaxation.basicHeader();
    for (HighsInt r = 0; r < numRow; ++r) {
      HighsInt bv = basisinds[r];
      if (bv >= 0 && bv < numCol)
        col_to_basis_row_[bv] = r;
      else if (bv >= numCol && bv < numCol + numRow)
        row_to_basis_row_[bv - numCol] = r;
    }
  }

  // Globally valid bounds: the global domain for columns; for the model rows
  // the domain's row bounds when row-active branching maintains them (see
  // resetToGlobalDomain), else the model's static row bounds.
  const HighsDomain& gdom = mip.mipdata_->getDomain();
#ifdef HIGHS_DEBUGSOL
  const bool dbg_node_contains =
      debugNodeContainsReference(mip, model_lp, A, numCol, numRow);
#endif
  const HighsInt numModelRow = mip.numRow();
  const std::vector<double>& growLower =
      (HighsInt)gdom.row_lower_.size() >= numModelRow ? gdom.row_lower_
                                                      : mip.model_->row_lower_;
  const std::vector<double>& growUpper =
      (HighsInt)gdom.row_upper_.size() >= numModelRow ? gdom.row_upper_
                                                      : mip.model_->row_upper_;

  // Per-call context shared with the extracted phases (see SepCtx).
  SepCtx ctx{lpRelaxation, cutpool,   mip,      sol,       model_lp,
             A,            numCol,    numRow,   numModelRow,
             feastol,      gdom,      growLower, growUpper,
             atRoot,       false};
#ifdef HIGHS_DEBUGSOL
  ctx.dbg_node_contains = dbg_node_contains;
#endif

  // One-shot HIGHS_COMPL_ANALYTICS report (see reportComplAnalytics).
  reportComplAnalytics(ctx);

  // Evaluate phase: the violated-pair list every later phase works from.
  collectViolatedPairs(ctx);
  std::vector<ViolatedPair>& violated = ctx.violated;

  if (violated.empty()) return;

  // TEMPORARY (HBS_CUT_LIMIT=n): override the node cut cap from the
  // environment so a A/B can hold the accepted-cut budget fixed while
  // widening the candidate pool (HIGHS_COMPL_CAND_MULT).  There is no CLI
  // or env for mip_complementarity_cut_limit otherwise.
  static const HighsInt env_cut_limit = [] {
    const char* p = std::getenv("HBS_CUT_LIMIT");
    return p ? (HighsInt)std::atoi(p) : (HighsInt)0;
  }();
  const HighsInt base_cut_limit =
      env_cut_limit > 0
          ? env_cut_limit
          : (mip.options_mip_->mip_complementarity_cut_limit > 0
                 ? mip.options_mip_->mip_complementarity_cut_limit
                 : kDefaultCutLimit);
  // Decaying budget: at node depth d the accepted-cut cap shrinks by one per
  // HBS_CUT_DEPTH_STEP levels, floored at 1.  Root cuts are unaffected (they
  // use the fixed cap 100 below).
  const HighsInt cut_limit =
      (!atRoot && cutDepthStep() > 0)
          ? std::max(HighsInt{1}, base_cut_limit - node_depth / cutDepthStep())
          : base_cut_limit;

  // Process most-violated pairs first.
  // At the root node (atRoot above -- root_eval_active_, NOT num_nodes == 0)
  // use a larger cap (100) for aggressive
  // root cutting; the cut pool performs the actual efficacy-based selection
  // there.  At interior nodes only the globalized companion of an ACCEPTED
  // candidate reaches the pool, so we build candidates for more pairs than
  // the cut_limit and select the best ourselves by an efficacy score with
  // an orthogonality filter (below).
  std::sort(violated.begin(), violated.end(),
            [](const ViolatedPair& a, const ViolatedPair& b) {
              return a.violation > b.violation;
            });

  // A regime decided by ANOTHER worker must still flush/discard THIS
  // worker's probing buffer: without this, a worker whose subtree stops
  // producing globalization attempts keeps valid global cuts buffered (and
  // unpooled) until resetSepa.  (Pool plumbing: addGlobalCutToPool /
  // poolGlobalCut / drainGlobalBuffer / decideGlobalizePhase members.)
  {
    const int cur = mip.mipdata_->globalize_phase_.load(std::memory_order_relaxed);
    if (cur != 0) drainGlobalBuffer(/*pool=*/cur == 1, ctx);
  }

  // Bound-product cuts over the FULL violated list (before the candidate
  // resize below); see emitBoundProductCuts.
  emitBoundProductCuts(ctx);

  // Diagnostics: mark the lambda (dual) columns of every registered pair.
  std::vector<char>& is_lambda_col = ctx.is_lambda_col;
  if (cdiag.enabled) {
    is_lambda_col.assign(numCol, 0);
    for (const auto& pair : pairs)
      if (pair.second >= 0 && pair.second < numCol)
        is_lambda_col[pair.second] = 1;
    for (const auto& rpair : row_pairs)
      if (rpair.second >= 0 && rpair.second < numCol)
        is_lambda_col[rpair.second] = 1;
  }

  const HighsInt n_violated = static_cast<HighsInt>(violated.size());
  // Root cap, HBS_CUT_ROOT_LIMIT (default 100 -- the historical hard-coded
  // value).  Diagnostic knob: root separation cost tracks cuts PER ROUND,
  // not the number of rounds (neos-934278 saturates this cap at ~85 cuts a
  // call and spends 271s over 26 rounds, while lotsize emits ~9 a call and
  // needs 83 rounds), so a round cap cannot separate the two but a volume
  // cap might.
  // Clamped at 0: candidate_limit feeds violated.resize(), so a negative
  // value would convert to SIZE_MAX and throw std::length_error.  0 is a
  // legitimate setting -- "separate no root cuts".  Parsed via hbs_env_int:
  // off-words mean 0, and a typo keeps the default instead of silently
  // disabling root cuts (the old atoi read non-numeric input as 0).
  // Default 30 since 2026-09-09 (was 100, the historical hard-coded value):
  // the cap-30 arm matched cap-100 on solved and cut the per-round volume
  // cost (rootcap30-300 vs rootcuts-300), and 30 is the value the -C root
  // DEFAULT was certified with (boundstall2-rootcap30-300).
  static const HighsInt env_root_limit = std::max(
      HighsInt{0},
      (HighsInt)highs::bilevel::util::hbs_env_int("HBS_CUT_ROOT_LIMIT", 30));
  const HighsInt effective_limit =
      (atRoot && mip.options_mip_->mip_complementarity_root_cuts)
          ? env_root_limit
          : cut_limit;
  const HighsInt candidate_limit =
      atRoot ? effective_limit
             : std::min(n_violated, candidateMult() * effective_limit);

  if (cdepth.enabled && !atRoot && !mip.submip)
    ++cdepth.calls[cutDepthBucket(node_depth)];
  if (cstat.enabled && !atRoot) {
    if (mip.submip) {
      ++cstat.sub_calls;
    } else {
      ++cstat.calls;
      cstat.viol += n_violated;
      cstat.cand_limit += candidate_limit;
      if (n_violated > candidate_limit) ++cstat.viol_gt_limit;
    }
  }

  if (n_violated > candidate_limit)
    violated.resize(candidate_limit);

  const bool globalize =
      !atRoot && globalizeNodeCuts() &&
      mip.mipdata_->globalize_phase_.load(std::memory_order_relaxed) != 2 &&
      (HighsInt)sol.row_value.size() == numRow &&
      cutpool.getNumAvailableCuts() <= mip.options_mip_->mip_pool_soft_limit;

  // poolGlobalCut is the ONLY node sink, and it only fires under `globalize`:
  // the locally derived cut is never delivered anywhere (see the selection
  // loop below).  So with globalize false -- globalizeNodeCuts() == 0, the
  // adaptive kill switch latched at phase 2, a stale row_value, or a cut pool
  // over the soft limit -- everything from here on is dead work: the BTRANs
  // and tableau extractions, every buildCutForPair, the sort, the score floor
  // and the O(k^2) parallelism filter, all producing nothing.  Bail out, the
  // way the root path bails on an over-full pool above.
  //
  // Placed AFTER emitBoundProductCuts, the buffer drain and the candidate-cap
  // bookkeeping, so bound-product cuts are exactly what they were and the set
  // of cuts produced is unchanged.
  //
  // The per-round diagnostic counters (cstat/fstat/cdepth) and, under
  // HBS_CUT_MINSCORE=1 ONLY, the cross-round floor state node_best_score_ /
  // node_min_score_factor_ are not updated on a skipped round.  `globalize`
  // includes a dynamic pool-fullness test that can flip back to true after
  // aging, so under mode 1 a later round could see a staler floor than it
  // would have without this return.  The DEFAULT is mode 2, a per-round
  // floor with no cross-round state, so the default path is unaffected.
  if (!atRoot && !globalize) return;

  // --- Shifted-apex globalization tables (see file header and
  // buildGlobalizationTables) ---
  if (globalize) buildGlobalizationTables(ctx);

  std::vector<Candidate> candidates;
  HighsInt cutsAdded = 0;
  // Refine phase: tableau extraction, tilt variants and the globally
  // valid shifted-apex companion, per violated pair (see
  // buildCutCandidates).  Root cuts are pooled inside; node cuts come
  // back as candidates for the selection below.
  buildCutCandidates(ctx, globalize, candidates, cutsAdded);

  // Node cuts bypass the cut pool, so select here: greedily accept the
  // best-scored candidates (efficacy with a support penalty, the same score
  // HighsCutPool::separate uses) while rejecting candidates nearly parallel
  // to an already accepted cut.
  if (cstat.enabled && !atRoot) {
    if (mip.submip) {
      cstat.sub_built += (long)candidates.size();
    } else {
      cstat.built += (long)candidates.size();
    }
  }
  const HighsInt cstat_added_before = cutsAdded;
  selectNodeCuts(ctx, candidates, node_depth, effective_limit, cutsAdded);
  if (cstat.enabled && !atRoot) {
    const long added = (long)(cutsAdded - cstat_added_before);
    if (mip.submip)
      cstat.sub_accepted += added;
    else
      cstat.accepted += added;
  }
  if (cdepth.enabled && !atRoot && !mip.submip)
    cdepth.cuts[cutDepthBucket(node_depth)] +=
        (long)(cutsAdded - cstat_added_before);
}
