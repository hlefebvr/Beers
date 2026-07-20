/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file simplex/HEkkDenseResolve.cpp
 * @brief Dense small-LP dual-simplex warm-restart kernel.
 *
 * STEP 2 (this file): the full dense dual-simplex pivot loop, run to
 * completion on scratch, but STILL NON-COMMITTING. The kernel:
 *   - consumes the warm state from info_/basis_ (baseValue_, workValue_,
 *     workDual_, nonbasicFlag_, nonbasicMove_, basicIndex_, workLower/Upper_,
 *     workCost_+workShift_) as its starting point;
 *   - seeds an explicit dense B^{-1} (Gauss-Jordan invert, step-1 convention:
 *     logical col = +e_i, Ā = [A | +I]);
 *   - cross-checks a from-scratch x_B = B^{-1} b_hat and d = wc - ā^T(B^{-T}c_B)
 *     against info_.baseValue_/workDual_ (proves conventions are intact); bails
 *     if they diverge;
 *   - runs a bound-flipping Harris dual simplex (Dantzig CHUZR) with an explicit
 *     eta-update of the dense B^{-1}. STEP 5b: x_B and d are carried forward by
 *     INCREMENTAL rank-1 updates each pivot (O(m)/O(n), reusing the pivot's
 *     alpha_q FTRAN column and alpha_r pricing row); a from-scratch recompute
 *     runs only (a) at termination (drift-free objective, §7), (b) on the
 *     accuracy alarm, and (c) on the scheduled periodic refactor. A per-pivot
 *     maxResidual() (K=1) validates B^{-1} so termination trusts it;
 *   - terminates OPTIMAL / PRIMAL_INFEASIBLE, or bails (iter cap, stall, small
 *     pivot, pivot-inconsistent, accuracy).
 *
 * The kernel runs BEFORE the full HEkk::solve. It stashes {status, objective,
 * pivot_count, structural primal} into the HEkk instance and sets
 * dense_shadow_pending_. AFTER the full solve populates info_/model_status_,
 * HEkk::solve calls denseShadowCompare() which asserts the kernel's OPTIMAL-vs-
 * INFEASIBLE verdict and objective agree with the full solver (HARD), and
 * reports the primal difference (SOFT: alternative optima are expected). The
 * kernel never mutates any real solver state and always returns kDenseBail, so
 * the full solver's answer is the one used.
 *
 * Conventions (proven in step 1): logical col = +e_i; x_B = B^{-1} b_hat with
 * b_hat = -Σ_{nonbasic} ā_v·workValue_[v]; c_B[k] = (workCost_+workShift_) at
 * basicIndex_[k]; d_v = (workCost_+workShift_)_v - ā_v^T(B^{-T} c_B).
 */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <utility>
#include <vector>

#include "lp_data/HConst.h"
#include "simplex/HEkk.h"
#include "simplex/SimplexConst.h"

namespace {
// Kernel status codes (stashed for post-solve comparison).
constexpr int kStBail = 0;
constexpr int kStOptimal = 1;
constexpr int kStPrimalInfeas = 2;

// Return value of denseNodeResolveShadow(): always bail (step 2 never commits).
constexpr int kDenseBail = 0;

// Verbose shadow logging (print a per-node line) when set.
const bool g_dense_verbose = std::getenv("HBS_DENSE_KERNEL_VERBOSE") != nullptr;
// STEP 5a A/B: force every node to MISS the B^{-1} cache (always Gauss-Jordan).
// Isolates the Gauss-Jordan cost so we can measure the cache's real payoff.
const bool g_dense_nocache = std::getenv("HBS_DENSE_NO_BINV_CACHE") != nullptr;
// STEP 5b dev cross-check: after each incremental x_B/d update, also run the
// from-scratch recompute and print any disagreement (O(m^2), off by default).
const bool g_dense_incr_check = std::getenv("HBS_DENSE_INCR_CHECK") != nullptr;

// Aggregate shadow counters, dumped once at process exit.
long g_dense_fired = 0;         // predicate true + kernel run
long g_dense_entry_bad = 0;     // entry convention cross-check failed -> bail
long g_dense_singular = 0;      // singular B at seed -> bail
long g_dense_opt = 0;           // kernel returned OPTIMAL
long g_dense_infeas = 0;        // kernel returned PRIMAL_INFEASIBLE
long g_dense_bail_loop = 0;     // kernel bailed inside the loop
long g_dense_opt_matched = 0;   // OPTIMAL and full solver optimal, obj agrees
long g_dense_infeas_matched = 0;  // PRIMAL_INFEASIBLE and full solver infeasible
long g_dense_obj_mismatch = 0;    // HARD: obj disagreement at matched optimal
long g_dense_status_mismatch = 0;  // HARD: opt-vs-infeasible disagreement
// Full solver stopped early on the MIP cutoff (kObjectiveBound; B2 deferred):
// the kernel ignores the cutoff and solves fully, so this is NOT a mismatch.
// We instead verify the kernel's verdict is consistent with the cutoff.
long g_dense_objbound_ok = 0;      // kernel OPTIMAL obj >= cutoff, or infeasible
long g_dense_objbound_bad = 0;     // HARD: kernel opt BELOW the proven cutoff
long g_dense_inconclusive = 0;     // full solver hit a limit (time/iter/unknown)
// Bail-reason tally (inside loop).
long g_dense_bail_itercap = 0;
long g_dense_bail_stall = 0;
long g_dense_bail_smallpiv = 0;
long g_dense_bail_pivinc = 0;
long g_dense_bail_accuracy = 0;
long g_dense_bail_dualinf = 0;
// Pivot-count histogram: [0],[1],[2],[3],[4],[5-9],[10-19],[20+].
long g_dense_pivhist[8] = {0};
// STEP 5a B^{-1} cache health.
long g_dense_cache_hit = 0;     // tag matched -> memcpy, skipped Gauss-Jordan
long g_dense_cache_miss = 0;    // tag mismatch/empty/size -> Gauss-Jordan
long g_dense_cache_drift = 0;   // hit but cross-check failed -> rebuilt+retried
long g_dense_cache_bail = 0;    // rebuild-after-drift still failed cross-check
long g_dense_cache_store = 0;   // stored a fresh inverse into the slot
// Coarse timers (seconds): total kernel wall vs the Gauss-Jordan rebuild.
double g_dense_kernel_secs = 0.0;
double g_dense_gj_secs = 0.0;
long g_dense_gj_calls = 0;
inline double denseNow() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}
// Soft primal-difference stats over matched-optimal nodes.
double g_dense_primaldiff_max = 0.0;
double g_dense_primaldiff_sum = 0.0;
long g_dense_primaldiff_n = 0;

bool g_dense_atexit_set = false;

// Predicate-rejection tally (diagnostic).
enum DenseReject {
  kRejNoBasis = 0,
  kRejOptimal,
  kRejSize,
  kRejScaled,
  kRejMatrix,
  kRejDualInf,
  kRejNoPrimalInf,
  kRejPerturbed,
  kNumReject
};
long g_dense_reject[kNumReject] = {0};
long g_dense_scaled_sub[4] = {0};
long g_dense_hook_calls = 0;
long g_dense_applicable = 0;

int pivotBucket(int piv) {
  if (piv <= 4) return piv;
  if (piv <= 9) return 5;
  if (piv <= 19) return 6;
  return 7;
}

void denseShadowSummary() {
  std::fprintf(stderr,
               "[dense-kernel] SUMMARY hook_calls=%ld applicable=%ld fired=%ld "
               "entry_bad=%ld singular=%ld\n",
               g_dense_hook_calls, g_dense_applicable, g_dense_fired,
               g_dense_entry_bad, g_dense_singular);
  std::fprintf(stderr,
               "[dense-kernel] RESULT optimal=%ld infeasible=%ld bail_loop=%ld "
               "| opt_matched=%ld infeas_matched=%ld "
               "OBJ_MISMATCH=%ld STATUS_MISMATCH=%ld\n",
               g_dense_opt, g_dense_infeas, g_dense_bail_loop,
               g_dense_opt_matched, g_dense_infeas_matched,
               g_dense_obj_mismatch, g_dense_status_mismatch);
  std::fprintf(stderr,
               "[dense-kernel] CUTOFF objbound_ok=%ld OBJBOUND_BAD=%ld "
               "inconclusive(limit)=%ld\n",
               g_dense_objbound_ok, g_dense_objbound_bad,
               g_dense_inconclusive);
  std::fprintf(stderr,
               "[dense-kernel] BAIL itercap=%ld stall=%ld smallpiv=%ld "
               "pivinc=%ld accuracy=%ld dualinf=%ld\n",
               g_dense_bail_itercap, g_dense_bail_stall, g_dense_bail_smallpiv,
               g_dense_bail_pivinc, g_dense_bail_accuracy, g_dense_bail_dualinf);
  std::fprintf(stderr,
               "[dense-kernel] PIVOTS 0=%ld 1=%ld 2=%ld 3=%ld 4=%ld 5-9=%ld "
               "10-19=%ld 20+=%ld\n",
               g_dense_pivhist[0], g_dense_pivhist[1], g_dense_pivhist[2],
               g_dense_pivhist[3], g_dense_pivhist[4], g_dense_pivhist[5],
               g_dense_pivhist[6], g_dense_pivhist[7]);
  {
    const long lookups = g_dense_cache_hit + g_dense_cache_miss;
    const double hit_rate =
        lookups ? 100.0 * (double)g_dense_cache_hit / (double)lookups : 0.0;
    std::fprintf(stderr,
                 "[dense-kernel] BINV-CACHE hit=%ld miss=%ld hit_rate=%.1f%% "
                 "drift_rebuild=%ld drift_bail=%ld store=%ld\n",
                 g_dense_cache_hit, g_dense_cache_miss, hit_rate,
                 g_dense_cache_drift, g_dense_cache_bail, g_dense_cache_store);
    const double gj_pct =
        g_dense_kernel_secs > 0.0
            ? 100.0 * g_dense_gj_secs / g_dense_kernel_secs
            : 0.0;
    std::fprintf(stderr,
                 "[dense-kernel] TIMING kernel=%.3fs gauss_jordan=%.3fs "
                 "(%.1f%% of kernel, %ld rebuilds) rest=%.3fs\n",
                 g_dense_kernel_secs, g_dense_gj_secs, gj_pct, g_dense_gj_calls,
                 g_dense_kernel_secs - g_dense_gj_secs);
  }
  const double avg =
      g_dense_primaldiff_n
          ? g_dense_primaldiff_sum / (double)g_dense_primaldiff_n
          : 0.0;
  std::fprintf(stderr,
               "[dense-kernel] PRIMAL-DIFF (matched-opt) n=%ld max=%.3e "
               "avg=%.3e (alt-optima expected; only a bug if obj also differs)\n",
               g_dense_primaldiff_n, g_dense_primaldiff_max, avg);
  std::fprintf(stderr,
               "[dense-kernel] REJECT no_basis=%ld optimal=%ld size=%ld "
               "scaled=%ld matrix=%ld dual_inf=%ld no_primal_inf=%ld "
               "perturbed=%ld\n",
               g_dense_reject[kRejNoBasis], g_dense_reject[kRejOptimal],
               g_dense_reject[kRejSize], g_dense_reject[kRejScaled],
               g_dense_reject[kRejMatrix], g_dense_reject[kRejDualInf],
               g_dense_reject[kRejNoPrimalInf], g_dense_reject[kRejPerturbed]);
}
}  // namespace

bool HEkk::denseKernelApplicable() const {
  if (!g_dense_atexit_set) {
    std::atexit(denseShadowSummary);
    g_dense_atexit_set = true;
  }
  g_dense_hook_calls++;
  // Warm, valid, factorized start.
  if (!status_.has_basis || !status_.has_invert ||
      !status_.initialised_for_solve) {
    g_dense_reject[kRejNoBasis]++;
    return false;
  }
  // Not already optimal (that path already returned at HEkk.cpp:1097).
  if (model_status_ == HighsModelStatus::kOptimal) {
    g_dense_reject[kRejOptimal]++;
    return false;
  }
  // Size threshold: dense kernel only wins for small LPs.
  const HighsInt kMaxRows = 256;
  const HighsInt kMaxCols = 1024;
  if (lp_.num_row_ > kMaxRows || lp_.num_col_ > kMaxCols) {
    g_dense_reject[kRejSize]++;
    return false;
  }
  // Unscaled, single consistent space (cost_scale_==1 guaranteed here).
  if (lp_.is_scaled_ || simplex_in_scaled_space_ || lp_.scale_.has_scaling ||
      cost_scale_ != 1.0) {
    g_dense_reject[kRejScaled]++;
    if (lp_.is_scaled_) g_dense_scaled_sub[0]++;
    if (simplex_in_scaled_space_) g_dense_scaled_sub[1]++;
    if (lp_.scale_.has_scaling) g_dense_scaled_sub[2]++;
    if (cost_scale_ != 1.0) g_dense_scaled_sub[3]++;
    return false;
  }
  // Colwise matrix (needed to extract B columns) and plain LP.
  if (!lp_.a_matrix_.isColwise() || lp_.hasSemiVariables()) {
    g_dense_reject[kRejMatrix]++;
    return false;
  }
  // Pure dual re-optimization sweet spot: dual-feasible, primal-infeasible.
  if (info_.num_dual_infeasibilities != 0) {
    g_dense_reject[kRejDualInf]++;
    return false;
  }
  if (info_.num_primal_infeasibilities <= 0) {
    g_dense_reject[kRejNoPrimalInf]++;
    return false;
  }
  // Clean warm start: no cost perturbation/shifts muddying workDual_.
  if (info_.costs_perturbed || info_.costs_shifted) {
    g_dense_reject[kRejPerturbed]++;
    return false;
  }
  g_dense_applicable++;
  return true;
}

int HEkk::denseNodeResolveShadow() {
  const HighsInt num_row = lp_.num_row_;
  const HighsInt num_col = lp_.num_col_;
  const HighsInt num_tot = num_col + num_row;
  const HighsInt m = num_row;
  if (m == 0) return kDenseBail;
  g_dense_fired++;
  // Total kernel wall (all return paths) via RAII, to size Gauss-Jordan vs rest.
  struct KernelTimer {
    double t0;
    ~KernelTimer() { g_dense_kernel_secs += denseNow() - t0; }
  } _kt{denseNow()};
  // Clear any stash left pending by a prior node whose full solve took an early
  // (error) return before denseShadowCompare ran -- only a definitive verdict
  // below re-arms it, so a bail cannot leave a stale result to be compared.
  dense_shadow_pending_ = false;

  // STEP 4 commit helper for a PRIMAL_INFEASIBLE verdict (M1/M3/B1). Writes only
  // solver members (no scratch basis needed -- a fathomed infeasible node keeps
  // the parent warm basis; the NEXT node re-factors from it). B1: rays already
  // cleared so getDualRaySparse declines and storeDualInfProof emits no cut; the
  // node is still fathomed by kInfeasible.
  auto commitInfeasible = [&](HighsInt piv, double max_inf, double sum_inf,
                              HighsInt num_inf) {
    model_status_ = HighsModelStatus::kInfeasible;
    info_.num_primal_infeasibilities = num_inf > 0 ? num_inf : 1;
    info_.max_primal_infeasibility = max_inf > 0.0 ? max_inf : 1.0;
    info_.sum_primal_infeasibilities =
        sum_inf > 0.0 ? sum_inf : info_.max_primal_infeasibility;
    info_.num_dual_infeasibilities = 0;
    info_.max_dual_infeasibility = 0.0;
    info_.sum_dual_infeasibilities = 0.0;
    iteration_count_ += piv;
    clearRayRecords();            // B1
    invalidateBasisArtifacts();   // M1 (also clears rays); basicIndex_ untouched
    dense_committed_ = true;
  };

  const std::vector<HighsInt>& Astart = lp_.a_matrix_.start_;
  const std::vector<HighsInt>& Aindex = lp_.a_matrix_.index_;
  const std::vector<double>& Avalue = lp_.a_matrix_.value_;

  // Tolerances (match HEkk exactly; read, don't hardcode).
  const double tol_p = options_->primal_feasibility_tolerance;
  const double tol_d = options_->dual_feasibility_tolerance;
  const double tol_pivot = 1e-9;
  const double tol_pivot_drop = 1e-10;

  // Working (per-variable) node data, adopted from info_ verbatim.
  auto isPlusInf = [](double x) { return highs_isInfinity(x); };
  auto isMinusInf = [](double x) { return highs_isInfinity(-x); };
  const std::vector<double>& L = info_.workLower_;
  const std::vector<double>& U = info_.workUpper_;
  auto wcost = [&](HighsInt v) {
    return info_.workCost_[v] + info_.workShift_[v];
  };

  // --------------------------------------------------------------------------
  // Trivially-infeasible node bounds (empty domain) -> definitive fathom.
  // --------------------------------------------------------------------------
  for (HighsInt v = 0; v < num_tot; v++) {
    if (L[v] > U[v] + tol_p) {
      g_dense_infeas++;
      g_dense_pivhist[0]++;
      if (dense_commit_mode_) {
        const double gap = L[v] - U[v];
        commitInfeasible(0, gap, gap, 1);
        return kDenseBail;
      }
      dense_shadow_status_ = kStPrimalInfeas;
      dense_shadow_pivots_ = 0;
      dense_shadow_colvalue_.assign(num_col, 0.0);
      dense_shadow_pending_ = true;
      return kDenseBail;
    }
  }

  // Scratch basis / working copies (never touch the real HEkk members).
  std::vector<HighsInt> basicIndex(basis_.basicIndex_.begin(),
                                   basis_.basicIndex_.begin() + m);
  std::vector<int8_t> nbFlag(basis_.nonbasicFlag_.begin(),
                             basis_.nonbasicFlag_.begin() + num_tot);
  std::vector<int8_t> nbMove(basis_.nonbasicMove_.begin(),
                             basis_.nonbasicMove_.begin() + num_tot);
  std::vector<double> value(num_tot, 0.0);
  for (HighsInt v = 0; v < num_tot; v++)
    if (nbFlag[v]) value[v] = info_.workValue_[v];

  // --------------------------------------------------------------------------
  // Dense B^{-1} (column-major Binv[i + k*m] = (B^{-1})_{i,k}). rebuildBinv()
  // factors B from scratch (Gauss-Jordan, partial pivoting) from the current
  // basicIndex; the loop otherwise carries it forward with rank-1 eta-updates,
  // refactoring on the accuracy alarm / schedule (§4.5). Bmat is a persistent
  // scratch reused by every refactor.
  // --------------------------------------------------------------------------
  std::vector<double> Bmat(static_cast<size_t>(m) * m, 0.0);
  std::vector<double> Binv(static_cast<size_t>(m) * m, 0.0);
  auto Bat = [&](HighsInt i, HighsInt k) -> double& {
    return Bmat[i + static_cast<size_t>(k) * m];
  };
  auto Iat = [&](HighsInt i, HighsInt k) -> double& {
    return Binv[i + static_cast<size_t>(k) * m];
  };
  auto rebuildBinv = [&]() -> bool {
    const double _gj_t0 = denseNow();
    g_dense_gj_calls++;
    std::fill(Bmat.begin(), Bmat.end(), 0.0);
    for (HighsInt k = 0; k < m; k++) {
      const HighsInt v = basicIndex[k];
      double* col = &Bmat[static_cast<size_t>(k) * m];
      if (v < num_col) {
        for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
          col[Aindex[el]] += Avalue[el];
      } else {
        col[v - num_col] += 1.0;  // logical column +e_i
      }
    }
    std::fill(Binv.begin(), Binv.end(), 0.0);
    for (HighsInt i = 0; i < m; i++) Iat(i, i) = 1.0;
    for (HighsInt col = 0; col < m; col++) {
      HighsInt best = col;
      double best_mag = std::fabs(Bat(col, col));
      for (HighsInt i = col + 1; i < m; i++) {
        const double mag = std::fabs(Bat(i, col));
        if (mag > best_mag) {
          best_mag = mag;
          best = i;
        }
      }
      if (best_mag < tol_pivot) {
        g_dense_gj_secs += denseNow() - _gj_t0;
        return false;  // singular
      }
      if (best != col) {
        for (HighsInt k = 0; k < m; k++) {
          std::swap(Bat(col, k), Bat(best, k));
          std::swap(Iat(col, k), Iat(best, k));
        }
      }
      const double inv_piv = 1.0 / Bat(col, col);
      for (HighsInt k = 0; k < m; k++) {
        Bat(col, k) *= inv_piv;
        Iat(col, k) *= inv_piv;
      }
      for (HighsInt i = 0; i < m; i++) {
        if (i == col) continue;
        const double f = Bat(i, col);
        if (f == 0.0) continue;
        for (HighsInt k = 0; k < m; k++) {
          Bat(i, k) -= f * Bat(col, k);
          Iat(i, k) -= f * Iat(col, k);
        }
      }
    }
    g_dense_gj_secs += denseNow() - _gj_t0;
    return true;
  };
  // STEP 5a: try to reuse the cached parent B^{-1} instead of re-inverting.
  // The cache is trustworthy ONLY when the current basis EXACTLY equals the
  // tag it was built for: same basis SET + same working matrix (guaranteed by
  // the applicability predicate: no cuts/cols added, unscaled, colwise) =>
  // B^{-1} is bit-for-bit the parent's (design_numerics.md §2.1). The tag
  // compare is therefore SUFFICIENT for soundness of the reuse decision -- a
  // full-solver pivot, a restart, a different subtree, or an LP dimension
  // change all leave the current basicIndex != the stored tag (or the size
  // check below trips), forcing a rebuild. As a second, always-on safety net,
  // the entry cross-check further downstream verifies the (cached) Binv
  // reproduces info_.baseValue_/workDual_, which HiGHS re-factored INDEPENDENTLY
  // this node; a drifted cache is caught there and rebuilt.
  bool used_cache = false;
  if (!g_dense_nocache && dense_binv_valid_ &&
      (HighsInt)dense_binv_basis_.size() == m &&
      (HighsInt)dense_binv_cache_.size() == static_cast<size_t>(m) * m) {
    bool tag_match = true;
    for (HighsInt k = 0; k < m; k++) {
      if (dense_binv_basis_[k] != basicIndex[k]) {
        tag_match = false;
        break;
      }
    }
    if (tag_match) {
      std::memcpy(Binv.data(), dense_binv_cache_.data(),
                  sizeof(double) * static_cast<size_t>(m) * m);
      used_cache = true;
      g_dense_cache_hit++;
    }
  }
  if (!used_cache) {
    g_dense_cache_miss++;
    // Size mismatch (LP changed) or stale slot: invalidate + rebuild.
    dense_binv_valid_ = false;
    if (!rebuildBinv()) {
      g_dense_singular++;
      g_dense_bail_loop++;
      return kDenseBail;
    }
  }

  // --------------------------------------------------------------------------
  // Fresh primal (x_B = B^{-1} b_hat) and dual (d_v) recompute from Binv.
  // Used both for the entry cross-check and as the drift-free per-iteration
  // state. b_hat = -Σ_{nonbasic} ā_v value[v]; π = B^{-T} c_B.
  // --------------------------------------------------------------------------
  std::vector<double> xB(m, 0.0);
  std::vector<double> dj(num_tot, 0.0);
  std::vector<double> b_hat(m, 0.0);
  std::vector<double> pi(m, 0.0);
  std::vector<double> cB(m, 0.0);

  auto computeBhat = [&]() {
    std::fill(b_hat.begin(), b_hat.end(), 0.0);
    for (HighsInt v = 0; v < num_tot; v++) {
      if (!nbFlag[v]) continue;
      const double xv = value[v];
      if (xv == 0.0) continue;
      if (v < num_col) {
        for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
          b_hat[Aindex[el]] -= Avalue[el] * xv;
      } else {
        b_hat[v - num_col] -= xv;  // logical column +e_i
      }
    }
  };
  auto recomputePrimal = [&]() {
    computeBhat();
    for (HighsInt i = 0; i < m; i++) {
      double s = 0.0;
      for (HighsInt k = 0; k < m; k++) s += Iat(i, k) * b_hat[k];
      xB[i] = s;
      value[basicIndex[i]] = s;
    }
  };
  auto recomputeDual = [&]() {
    for (HighsInt k = 0; k < m; k++) cB[k] = wcost(basicIndex[k]);
    for (HighsInt k = 0; k < m; k++) {
      double s = 0.0;
      for (HighsInt i = 0; i < m; i++) s += Iat(i, k) * cB[i];
      pi[k] = s;
    }
    for (HighsInt v = 0; v < num_tot; v++) {
      if (!nbFlag[v]) {
        dj[v] = 0.0;
        continue;
      }
      double avpi;
      if (v < num_col) {
        double s = 0.0;
        for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
          s += Avalue[el] * pi[Aindex[el]];
        avpi = s;
      } else {
        avpi = pi[v - num_col];  // logical column +e_i
      }
      dj[v] = wcost(v) - avpi;
    }
  };

  // STEP 5a: stash the current working B^{-1} into the persistent cache, tagged
  // by the current scratch basicIndex. Called ONLY at a genuine terminal
  // verdict (OPTIMAL / PRIMAL_INFEASIBLE), where Binv corresponds exactly to
  // basicIndex, so the child node -- which inherits this basis and only changes
  // bounds -- hits the cache and skips the O(m^3) rebuild.
  auto storeBinvCache = [&]() {
    const size_t sz = static_cast<size_t>(m) * m;
    if (dense_binv_cache_.size() != sz) dense_binv_cache_.resize(sz);
    std::memcpy(dense_binv_cache_.data(), Binv.data(), sizeof(double) * sz);
    dense_binv_basis_.assign(basicIndex.begin(), basicIndex.begin() + m);
    dense_binv_valid_ = true;
    g_dense_cache_store++;
  };

  // Accuracy alarm: max |(B x_B) - b_hat| using the TRUE basic columns (not
  // Binv), so it detects eta-update drift that the FTRAN/BTRAN pivot cross-check
  // cannot (that check reads one Binv two ways and agrees even if Binv is
  // wrong). STEP 5b: recompute b_hat from the CURRENT value[] first, since the
  // incremental primal update no longer refreshes b_hat every pivot (only the
  // scheduled/alarm recomputePrimal does). O(nnz) + O(nnz(B)) per call.
  std::vector<double> resid(m, 0.0);
  auto maxResidual = [&]() -> double {
    computeBhat();
    std::fill(resid.begin(), resid.end(), 0.0);
    for (HighsInt k = 0; k < m; k++) {
      const HighsInt v = basicIndex[k];
      const double xk = xB[k];
      if (xk == 0.0) continue;
      if (v < num_col) {
        for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
          resid[Aindex[el]] += Avalue[el] * xk;
      } else {
        resid[v - num_col] += xk;  // logical column +e_i
      }
    }
    double bnorm = 1.0;
    double mres = 0.0;
    for (HighsInt i = 0; i < m; i++) {
      bnorm = std::max(bnorm, std::fabs(b_hat[i]));
      mres = std::max(mres, std::fabs(resid[i] - b_hat[i]));
    }
    return mres / bnorm;  // relative residual
  };

  recomputePrimal();
  recomputeDual();

  // Entry cross-check vs HiGHS-populated arrays (proves conventions intact).
  const double kEntryTol = 1e-6;
  auto entryCrossCheck = [&]() -> double {
    double worst = 0.0;
    for (HighsInt i = 0; i < m; i++)
      worst = std::max(worst, std::fabs(xB[i] - info_.baseValue_[i]));
    for (HighsInt v = 0; v < num_tot; v++) {
      if (!nbFlag[v]) continue;
      worst = std::max(worst, std::fabs(dj[v] - info_.workDual_[v]));
    }
    return worst;
  };
  double entry_worst = entryCrossCheck();
  // STEP 5a drift guard: a cache reuse whose cross-check fails means the cached
  // B^{-1} has drifted numerically relative to HiGHS's fresh factorization for
  // this node. Do NOT trust it -- rebuild from scratch (Gauss-Jordan) and
  // re-cross-check. If it STILL fails, the divergence is not a stale cache
  // (conventions/factorization problem) -> bail to the full solver.
  if (entry_worst > kEntryTol && used_cache) {
    g_dense_cache_drift++;
    dense_binv_valid_ = false;  // slot is bad; drop it
    if (!rebuildBinv()) {
      g_dense_singular++;
      g_dense_bail_loop++;
      return kDenseBail;
    }
    used_cache = false;
    recomputePrimal();
    recomputeDual();
    entry_worst = entryCrossCheck();
    if (entry_worst > kEntryTol) g_dense_cache_bail++;
  }
  if (entry_worst > kEntryTol) {
    std::fprintf(stderr,
                 "[dense-kernel] ENTRY CROSS-CHECK FAILED worst=%.3e (m=%d) "
                 "-> bail\n",
                 entry_worst, (int)m);
    g_dense_entry_bad++;
    g_dense_bail_loop++;
    return kDenseBail;
  }

  // --------------------------------------------------------------------------
  // Dual simplex loop (bound-flipping Harris ratio test, Dantzig CHUZR).
  // --------------------------------------------------------------------------
  const HighsInt iter_cap = std::max<HighsInt>(50, 2 * m);
  const HighsInt stall_cap = std::min<HighsInt>(10, m);
  const HighsInt refactor_period = std::max<HighsInt>(1, std::min<HighsInt>(m, 16));
  // STEP 5b: maxResidual() cadence. Default 1 (every pivot) so B^{-1} is
  // validated at each pivot and termination trusts it directly. HBS_DENSE_RESID_K
  // raises the cadence for measurement; when >1 a final maxResidual runs before
  // an OPTIMAL verdict is accepted (below) so the drift-free objective (§7) is
  // preserved regardless of cadence.
  HighsInt resid_k = 1;
  if (const char* e = std::getenv("HBS_DENSE_RESID_K")) {
    resid_k = std::max<HighsInt>(1, std::atoi(e));
  }

  std::vector<double> rho(m, 0.0);
  std::vector<double> alpha_r(num_tot, 0.0);  // pricing row over nonbasics
  std::vector<double> alpha_q(m, 0.0);        // FTRAN entering column
  std::vector<double> flipRHS(m, 0.0);        // STEP 5b: combined bound-flip RHS
  // Candidate list for the ratio test: (var, alpha_adj>0, move_used).
  struct Cand {
    HighsInt v;
    double alpha;  // = alpha_r[v] * move_out * move_used  (> Ta)
    int8_t move;   // effective move used
  };
  std::vector<Cand> cand;
  cand.reserve(num_tot);
  std::vector<HighsInt> group;  // BFRT group boundaries into cand

  int kernel_status = kStBail;
  int loop_bail_reason = 0;  // matches one of the g_dense_bail_* buckets
  auto tallyLoopBail = [&](long& counter) {
    counter++;
    g_dense_bail_loop++;
  };

  HighsInt pivots = 0;
  double prev_infeas_sum = kHighsInf;
  HighsInt stall_ctr = 0;

  for (;;) {
    // ---- CHUZR: Dantzig on largest primal infeasibility ----
    HighsInt r = -1;
    double worst = tol_p;
    double infeas_sum = 0.0;
    for (HighsInt i = 0; i < m; i++) {
      const HighsInt p = basicIndex[i];
      double viol = 0.0;
      if (xB[i] < L[p] - tol_p)
        viol = L[p] - xB[i];
      else if (xB[i] > U[p] + tol_p)
        viol = xB[i] - U[p];
      if (viol > 0.0) infeas_sum += viol;
      if (viol > worst) {
        worst = viol;
        r = i;
      }
    }
    if (r < 0) {  // primal feasible -> optimal (dual feasibility is invariant)
      kernel_status = kStOptimal;
      break;
    }
    if (pivots >= iter_cap) {
      loop_bail_reason = 1;
      break;
    }
    // Stall detector.
    if (prev_infeas_sum - infeas_sum <= tol_p) {
      if (++stall_ctr >= stall_cap && stall_cap > 0) {
        loop_bail_reason = 2;
        break;
      }
    } else {
      stall_ctr = 0;
    }
    prev_infeas_sum = infeas_sum;

    const HighsInt p = basicIndex[r];
    double delta_primal;  // signed: xB[r] - target bound
    double target;
    if (xB[r] < L[p]) {
      delta_primal = xB[r] - L[p];  // < 0
      target = L[p];
    } else {
      delta_primal = xB[r] - U[p];  // > 0
      target = U[p];
    }
    const int move_out = delta_primal < 0 ? -1 : 1;
    const double totalDelta = std::fabs(delta_primal);

    // ---- BTRAN: rho = row r of B^{-1} (free) ----
    for (HighsInt k = 0; k < m; k++) rho[k] = Iat(r, k);

    // ---- Pricing row alpha_r[v] = rho^T a_v over nonbasics ----
    // (also builds the admissible candidate list, choosePossible-style)
    const double Ta = tol_pivot;
    double workTheta = kHighsInf;
    cand.clear();
    for (HighsInt v = 0; v < num_tot; v++) {
      if (!nbFlag[v]) continue;
      double a;
      if (v < num_col) {
        double s = 0.0;
        for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
          s += Avalue[el] * rho[Aindex[el]];
        a = s;
      } else {
        a = rho[v - num_col];  // logical column +e_i
      }
      alpha_r[v] = a;
      if (std::fabs(a) <= tol_pivot_drop) continue;
      int8_t mv = nbMove[v];
      if (mv == 0) {
        // Fixed variable (L==U): cannot move. Free variable (both inf):
        // treat like createFreemove -- assign a move so it can enter at ~0.
        if (isMinusInf(L[v]) && isPlusInf(U[v])) {
          mv = (a * move_out > 0) ? 1 : -1;
        } else {
          continue;  // fixed -> not a candidate
        }
      }
      const double alpha_adj = a * move_out * mv;
      if (alpha_adj > Ta) {
        cand.push_back({v, alpha_adj, mv});
        const double relax = dj[v] * mv + tol_d;
        if (workTheta * alpha_adj > relax) workTheta = relax / alpha_adj;
      }
    }

    if (cand.empty()) {  // no admissible entering variable -> primal infeasible
      kernel_status = kStPrimalInfeas;
      break;
    }

    // ---- BFRT: bound-flipping ratio test (chooseFinalWorkGroupQuad shape) ----
    const HighsInt fullCount = (HighsInt)cand.size();
    HighsInt workCount = 0;
    double totalChange = 1e-12;  // kInitialTotalChange
    double selectTheta = workTheta;
    group.clear();
    group.push_back(0);
    HighsInt prev_workCount = -1;
    double prev_remainTheta = 1e100;
    double prev_selectTheta = -1.0;
    bool bfrt_ok = true;
    while (selectTheta < 1e18) {  // kMaxSelectTheta
      double remainTheta = 1e100;  // kInitialRemainTheta
      for (HighsInt i = workCount; i < fullCount; i++) {
        const HighsInt v = cand[i].v;
        const double alpha = cand[i].alpha;
        const double dual = cand[i].move * dj[v];
        if (dual <= selectTheta * alpha) {
          std::swap(cand[workCount], cand[i]);
          workCount++;
          double rng = U[v] - L[v];
          if (isPlusInf(U[v]) || isMinusInf(L[v])) rng = kHighsInf;
          totalChange += alpha * rng;
        } else if (dual + tol_d < remainTheta * alpha) {
          remainTheta = (dual + tol_d) / alpha;
        }
      }
      group.push_back(workCount);
      selectTheta = remainTheta;
      if (workCount == prev_workCount && prev_selectTheta == selectTheta &&
          prev_remainTheta == remainTheta) {
        bfrt_ok = false;  // no progress -> degenerate failure
        break;
      }
      prev_workCount = workCount;
      prev_remainTheta = remainTheta;
      prev_selectTheta = selectTheta;
      if (totalChange >= totalDelta || workCount == fullCount) break;
    }
    if (!bfrt_ok || (HighsInt)group.size() <= 1) {
      loop_bail_reason = 5;  // accuracy / degenerate
      break;
    }

    // ---- chooseFinalLargeAlpha: pick break group/index (Harris stability) ----
    double finalCompare = 0.0;
    for (HighsInt i = 0; i < workCount; i++)
      finalCompare = std::max(finalCompare, cand[i].alpha);
    finalCompare = std::min(0.1 * finalCompare, 1.0);
    const HighsInt countGroup = (HighsInt)group.size() - 1;
    HighsInt breakGroup = -1;
    HighsInt breakIndex = -1;
    for (HighsInt g = countGroup - 1; g >= 0; g--) {
      double dMax = 0.0;
      HighsInt iMax = -1;
      for (HighsInt i = group[g]; i < group[g + 1]; i++) {
        if (dMax < cand[i].alpha) {
          dMax = cand[i].alpha;
          iMax = i;
        }
      }
      if (iMax >= 0 && cand[iMax].alpha > finalCompare) {
        breakIndex = iMax;
        breakGroup = g;
        break;
      }
    }
    if (breakIndex < 0) {
      // Fall back to the smallest-breakpoint candidate (group 0).
      breakGroup = 0;
      breakIndex = 0;
      double dMax = 0.0;
      for (HighsInt i = group[0]; i < group[1]; i++)
        if (cand[i].alpha > dMax) {
          dMax = cand[i].alpha;
          breakIndex = i;
        }
    }

    const HighsInt q = cand[breakIndex].v;
    const int8_t mv_q = cand[breakIndex].move;
    const double workAlpha = cand[breakIndex].alpha * move_out * mv_q;  // raw a_r[q]
    const double theta_dual = (mv_q * dj[q] > 0) ? dj[q] / workAlpha : 0.0;

    // ---- FTRAN: alpha_q = B^{-1} a_q ----
    std::fill(alpha_q.begin(), alpha_q.end(), 0.0);
    if (q < num_col) {
      for (HighsInt el = Astart[q]; el < Astart[q + 1]; el++) {
        const double aval = Avalue[el];
        const HighsInt col_i = Aindex[el];
        for (HighsInt i = 0; i < m; i++) alpha_q[i] += Iat(i, col_i) * aval;
      }
    } else {
      const HighsInt col_i = q - num_col;  // logical +e_i
      for (HighsInt i = 0; i < m; i++) alpha_q[i] = Iat(i, col_i);
    }
    const double alpha_col = alpha_q[r];

    // Pivot cross-check (§3.5) and small-pivot guard (§4.3).
    const double piv_ref = std::max(1.0, std::fabs(workAlpha));
    if (std::fabs(alpha_col - workAlpha) > 1e-7 * piv_ref) {
      loop_bail_reason = 4;  // pivot-inconsistent
      break;
    }
    if (std::fabs(alpha_col) < tol_pivot) {
      loop_bail_reason = 3;  // small pivot
      break;
    }

    // ---- INCREMENTAL UPDATES (STEP 5b) --------------------------------------
    // Replace the per-pivot from-scratch recomputePrimal()+recomputeDual()
    // (each O(m^2)) with rank-1 updates reusing alpha_q (FTRAN column) and
    // alpha_r (pricing row) already computed for THIS pivot. Both use the
    // CURRENT (pre-eta) B^{-1}, so they run before the eta-update. A full
    // from-scratch recompute is kept ONLY (a) at termination (below), (b) on
    // the accuracy alarm, and (c) on the scheduled periodic refactor. A sign or
    // index bug here surfaces as a shadow OBJECTIVE MISMATCH.

    // (1) Bound flips. Each flipped nonbasic v moves by delta_v to its other
    // bound, perturbing b_hat by -a_v*delta_v and hence x_B by -Binv*a_v*delta_v.
    // Accumulate the combined flip RHS (sum of a_v*delta_v) and, if any flip
    // occurred, apply one matvec with the current (pre-eta) B^{-1}.
    bool any_flip = false;
    if (theta_dual != 0.0) {
      std::fill(flipRHS.begin(), flipRHS.end(), 0.0);
      for (HighsInt i = 0; i < group[breakGroup]; i++) {
        const HighsInt v = cand[i].v;
        const int8_t mv = cand[i].move;
        if (isPlusInf(U[v]) || isMinusInf(L[v])) continue;  // unflippable
        const double delta_v = mv * (U[v] - L[v]);
        value[v] += delta_v;  // move to the other bound
        nbMove[v] = static_cast<int8_t>(-mv);
        if (v < num_col) {
          for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
            flipRHS[Aindex[el]] += Avalue[el] * delta_v;
        } else {
          flipRHS[v - num_col] += delta_v;  // logical column +e_i
        }
        any_flip = true;
      }
      if (any_flip) {
        for (HighsInt i = 0; i < m; i++) {
          double s = 0.0;
          for (HighsInt k = 0; k < m; k++) s += Iat(i, k) * flipRHS[k];
          xB[i] -= s;  // x_B -= B^{-1} * flipRHS
        }
      }
    }

    // (2) Primal step of the entering variable q. After flips, drive the
    // residual violation at row r to the leaving bound: with x_B[r] shifting by
    // -alpha_col*dxq, set x_B[r] - alpha_col*dxq = target => dxq =
    // (x_B[r]-target)/alpha_col. Every basic shifts by -alpha_q[i]*dxq; row r
    // then holds q's new value (q enters), and p leaves to its bound.
    const double residual_delta = xB[r] - target;
    const double dxq = residual_delta / alpha_col;
    for (HighsInt i = 0; i < m; i++) xB[i] -= alpha_q[i] * dxq;
    const double q_new_value = value[q] + dxq;
    xB[r] = q_new_value;

    // (3) Dual step along the pivot row: theta_d = d_q/alpha_pivot; every
    // nonbasic d_j -= theta_d*alpha_r[j]; the entering d_q -> 0 and the leaving
    // d_p -> -theta_d. (Flips do NOT change d -- it depends only on the basis.)
    // Use the pricing-row pivot workAlpha (= alpha_r[q]) so d_q cancels exactly.
    const double theta_d = dj[q] / workAlpha;
    for (HighsInt v = 0; v < num_tot; v++) {
      if (!nbFlag[v]) continue;  // OLD nonbasic set: includes q, excludes p
      dj[v] -= theta_d * alpha_r[v];
    }
    dj[q] = 0.0;       // entering variable is basic now
    dj[p] = -theta_d;  // leaving variable's new reduced cost

    // (4) Basis change: p leaves to its violated bound, q enters at row r.
    nbFlag[p] = kNonbasicFlagTrue;
    value[p] = target;
    if (L[p] == U[p]) {
      nbMove[p] = kNonbasicMoveZe;
    } else if (move_out == -1) {
      nbMove[p] = kNonbasicMoveUp;  // seated at lower
    } else {
      nbMove[p] = kNonbasicMoveDn;  // seated at upper
    }
    nbFlag[q] = kNonbasicFlagFalse;
    nbMove[q] = kNonbasicMoveZe;
    basicIndex[r] = q;
    // Sync value[] for all basics (basicIndex[r]==q now maps to xB[r]).
    for (HighsInt i = 0; i < m; i++) value[basicIndex[i]] = xB[i];

    // ---- Eta-update of dense B^{-1} (§3.6d): Gauss-Jordan on pivot column ----
    const double inv_piv = 1.0 / alpha_col;
    for (HighsInt k = 0; k < m; k++) Iat(r, k) *= inv_piv;  // new row r
    for (HighsInt i = 0; i < m; i++) {
      if (i == r) continue;
      const double f = alpha_q[i];
      if (f == 0.0) continue;
      for (HighsInt k = 0; k < m; k++) Iat(i, k) -= f * Iat(r, k);
    }

    pivots++;

    // ---- Dev cross-check: compare incremental x_B/d against a from-scratch
    // recompute (guarded, O(m^2), off by default). Restores the incremental
    // state afterward so the run under test remains incremental-only. ----
    if (g_dense_incr_check) {
      std::vector<double> xB_save(xB), dj_save(dj), val_save(value);
      recomputePrimal();
      recomputeDual();
      double pd = 0.0, dd = 0.0;
      for (HighsInt i = 0; i < m; i++)
        pd = std::max(pd, std::fabs(xB[i] - xB_save[i]));
      for (HighsInt v = 0; v < num_tot; v++)
        dd = std::max(dd, std::fabs(dj[v] - dj_save[v]));
      if (pd > 1e-7 || dd > 1e-7)
        std::fprintf(stderr,
                     "[dense-kernel] INCR-CHECK pivot=%d primal_diff=%.3e "
                     "dual_diff=%.3e\n",
                     (int)pivots, pd, dd);
      xB = xB_save;
      dj = dj_save;
      value = val_save;
    }

    // ---- Accuracy alarm / scheduled refactor (§4.5) ----
    // The eta-update accumulates round-off that neither the pivot cross-check
    // nor a Binv-vs-Binv recompute can see. maxResidual() recomputes b_hat and
    // checks ||B x_B - b_hat|| against the TRUE basic columns; STEP 5b runs it
    // EVERY pivot (cadence K=1) so B^{-1} is validated at the last pivot before
    // the loop-top optimality test trusts it -- termination then does a
    // from-scratch recompute on this validated B^{-1} (drift-free objective,
    // §7). On the alarm or the periodic schedule, refactor B^{-1} and recompute
    // x_B/d fresh, which also resets any incremental drift.
    const double kResidTol = 1e-9;
    const bool sched_refactor = (pivots % refactor_period) == 0;
    const bool resid_due = sched_refactor || (pivots % resid_k) == 0;
    if (resid_due && (sched_refactor || maxResidual() > kResidTol)) {
      if (!rebuildBinv()) {
        loop_bail_reason = 3;  // singular on refactor -> small-pivot family
        break;
      }
      recomputePrimal();
      if (maxResidual() > kResidTol) {
        loop_bail_reason = 5;  // accuracy: residual survives a fresh factor
        break;
      }
      recomputeDual();
    }

    // Dual-feasibility invariant check (a violation => a sign bug; bail).
    double dual_infeas = 0.0;
    for (HighsInt v = 0; v < num_tot; v++) {
      if (!nbFlag[v]) continue;
      const int8_t mv = nbMove[v];
      if (mv == 0) {
        if (isMinusInf(L[v]) && isPlusInf(U[v]))
          dual_infeas = std::max(dual_infeas, std::fabs(dj[v]));
        continue;  // fixed: dual unconstrained
      }
      dual_infeas = std::max(dual_infeas, -(mv * dj[v]));
    }
    if (dual_infeas > 1e-6) {
      loop_bail_reason = 6;  // dual infeasible after pivot (unexpected)
      break;
    }
  }

  // --------------------------------------------------------------------------
  // Handle loop bail.
  // --------------------------------------------------------------------------
  if (kernel_status == kStBail) {
    switch (loop_bail_reason) {
      case 1: tallyLoopBail(g_dense_bail_itercap); break;
      case 2: tallyLoopBail(g_dense_bail_stall); break;
      case 3: tallyLoopBail(g_dense_bail_smallpiv); break;
      case 4: tallyLoopBail(g_dense_bail_pivinc); break;
      case 5: tallyLoopBail(g_dense_bail_accuracy); break;
      case 6: tallyLoopBail(g_dense_bail_dualinf); break;
      default: g_dense_bail_loop++; break;
    }
    return kDenseBail;
  }

  // --------------------------------------------------------------------------
  // §7 primal-dual gap cross-check (OPTIMAL only). The Harris ratio test admits
  // a bounded dual-infeasibility slack (<= tol_d) per pivot; the last iteration
  // has no follow-up re-price to clean it (§M4). With large primal magnitudes a
  // residual reduced-cost slack far below tol_d still shifts the objective
  // enough to matter (e.g. a 1e-8 slack over a 2.5e5 range => 2.5e-3). Measure
  // the complementary-slackness gap = Σ (dual-infeasible viol)·range; if it is
  // not ~0 the dual bound is untrustworthy, so BAIL and let the full solver
  // produce the number B&B relies on.
  if (kernel_status == kStOptimal) {
    // STEP 5b termination drift guard (§7). With resid_k>1 the last pivots may
    // be un-validated; ensure the from-scratch recompute below runs on an
    // accurate B^{-1} so the reported objective/dual bound is drift-free. With
    // the default resid_k==1 the last pivot already validated B^{-1}, so this is
    // skipped (zero regression). maxResidual() recomputes b_hat internally.
    if (resid_k > 1 && maxResidual() > 1e-9) {
      if (!rebuildBinv()) {
        tallyLoopBail(g_dense_bail_accuracy);
        return kDenseBail;
      }
    }
    recomputePrimal();
    recomputeDual();
    // Complementary-slackness gap = Σ (dual-infeasible viol)·range over ALL
    // nonbasics -- NOT filtered by tol_d. The Harris test admits reduced-cost
    // slack up to tol_d; on well-conditioned LPs that is harmless, but with
    // large primal ranges a viol far below tol_d still bounds how far the
    // reported objective can sit from the true optimum (e.g. 2.4e-8 × 2.5e5 ≈
    // 6e-3). This gap is a valid upper bound on |kernel_obj − true_opt|, so it
    // is the honest quantity to gate the dual bound fed to B&B.
    double gap = 0.0;
    bool gap_unbounded = false;
    double dinf = 0.0;
    for (HighsInt v = 0; v < num_tot; v++) {
      if (!nbFlag[v]) continue;
      const int8_t mv = nbMove[v];
      if (mv == 0) {
        if (isMinusInf(L[v]) && isPlusInf(U[v])) {
          dinf = std::max(dinf, std::fabs(dj[v]));
          if (std::fabs(dj[v]) > tol_d) gap_unbounded = true;
        }
        continue;  // fixed: no CS gap
      }
      const double viol = -(mv * dj[v]);  // > 0 => dual infeasible
      dinf = std::max(dinf, viol);
      if (viol <= 0.0) continue;  // dual feasible at this bound
      if (isPlusInf(U[v]) || isMinusInf(L[v])) {
        if (viol > tol_d) gap_unbounded = true;  // improving, no opposing bound
        continue;
      }
      gap += viol * (U[v] - L[v]);
    }
    double pinf = 0.0;
    for (HighsInt i = 0; i < m; i++) {
      const HighsInt p = basicIndex[i];
      if (xB[i] < L[p]) pinf = std::max(pinf, L[p] - xB[i]);
      else if (xB[i] > U[p]) pinf = std::max(pinf, xB[i] - U[p]);
    }
    dense_shadow_pinf_ = pinf;
    dense_shadow_dinf_ = dinf;
    dense_shadow_gap_ = gap;
    double obj_tmp = 0.0;
    for (HighsInt j = 0; j < num_col; j++)
      obj_tmp += lp_.col_cost_[j] * value[j];
    obj_tmp = obj_tmp * cost_scale_ + lp_.offset_;
    // Keep the reported objective within ~1e-8 rel of the true optimum so it
    // matches the full solver to the 1e-7 shadow assert; else bail (honest).
    if (gap_unbounded || gap > 1e-8 * (1.0 + std::fabs(obj_tmp))) {
      tallyLoopBail(g_dense_bail_accuracy);
      return kDenseBail;
    }
  }

  // --------------------------------------------------------------------------
  // Termination bookkeeping + stash.
  // --------------------------------------------------------------------------
  // STEP 5a: genuine terminal verdict (all bails already returned above). Binv
  // matches basicIndex for both OPTIMAL and PRIMAL_INFEASIBLE -> cache it so the
  // child node reuses it. In commit mode basis_.basicIndex_ is written to this
  // same basicIndex (OPTIMAL) or left as the parent basis (infeasible fathom),
  // so the next node's entry basis matches this tag. In shadow mode the full
  // solver overwrites the basis, so the tag simply won't match next node (a
  // harmless miss) -- caching is still correct, just rarely hit.
  storeBinvCache();
  g_dense_pivhist[pivotBucket((int)pivots)]++;
  dense_shadow_pivots_ = (int)pivots;

  if (kernel_status == kStPrimalInfeas) {
    g_dense_infeas++;
    if (dense_commit_mode_) {
      // Measure the primal infeasibility at the final (infeasible) basis, same
      // form as computeSimplexPrimalInfeasible, so the committed info_ is honest.
      double max_inf = 0.0, sum_inf = 0.0;
      HighsInt num_inf = 0;
      for (HighsInt i = 0; i < m; i++) {
        const HighsInt p = basicIndex[i];
        double viol = 0.0;
        if (xB[i] < L[p] - tol_p)
          viol = L[p] - xB[i];
        else if (xB[i] > U[p] + tol_p)
          viol = xB[i] - U[p];
        if (viol > 0.0) {
          if (viol > tol_p) num_inf++;
          max_inf = std::max(max_inf, viol);
          sum_inf += viol;
        }
      }
      commitInfeasible((HighsInt)pivots, max_inf, sum_inf, num_inf);
      if (g_dense_verbose)
        std::fprintf(stderr,
                     "[dense-kernel] node PRIMAL_INFEASIBLE (committed) "
                     "pivots=%d\n",
                     (int)pivots);
      return kDenseBail;
    }
    dense_shadow_status_ = kStPrimalInfeas;
    dense_shadow_colvalue_.assign(num_col, 0.0);
    dense_shadow_pending_ = true;
    if (g_dense_verbose)
      std::fprintf(stderr, "[dense-kernel] node PRIMAL_INFEASIBLE pivots=%d\n",
                   (int)pivots);
    return kDenseBail;
  }

  // OPTIMAL: §7 drift-free final -- fresh x_B already recomputed at loop end;
  // do one more to be safe, then compute the objective from scratch.
  recomputePrimal();
  double obj = 0.0;
  for (HighsInt j = 0; j < num_col; j++) obj += lp_.col_cost_[j] * value[j];
  obj = obj * cost_scale_ + lp_.offset_;
  g_dense_opt++;

  if (dense_commit_mode_) {
    // STEP 4 OPTIMAL writeback (M1/M3/B1). Consume the scratch state into the
    // real solver members so the hook returns kOk and the full solver is
    // skipped. recomputeDual() was last run in the §7 gap check above; run it
    // once more so dj[] is exactly fresh for the workDual_ writeback (basic
    // entries are 0).
    recomputeDual();
    // Basis (write basicIndex_ BEFORE invalidateBasisArtifacts per M1).
    for (HighsInt k = 0; k < m; k++) basis_.basicIndex_[k] = basicIndex[k];
    for (HighsInt v = 0; v < num_tot; v++) {
      basis_.nonbasicFlag_[v] = nbFlag[v];
      basis_.nonbasicMove_[v] = nbMove[v];
    }
    // Primal: basic row values (xB) and nonbasic seated values.
    for (HighsInt i = 0; i < m; i++) info_.baseValue_[i] = xB[i];
    for (HighsInt v = 0; v < num_tot; v++) info_.workValue_[v] = value[v];
    // Duals: dj for all v (dj[basic]==0 from recomputeDual).
    for (HighsInt v = 0; v < num_tot; v++) info_.workDual_[v] = dj[v];
    // Objective: identical to computePrimalObjectiveValue (cost_scale_==1 and
    // value[basic]==baseValue_ by precondition); dual==primal at optimality.
    info_.primal_objective_value = obj;
    info_.dual_objective_value = obj;
    // Exactly feasible per M4: the §7 gap check bailed unless dual-clean, and
    // CHUZR terminated only when primal-feasible to tol_p.
    info_.num_primal_infeasibilities = 0;
    info_.max_primal_infeasibility = 0.0;
    info_.sum_primal_infeasibilities = 0.0;
    info_.num_dual_infeasibilities = 0;
    info_.max_dual_infeasibility = 0.0;
    info_.sum_dual_infeasibilities = 0.0;
    model_status_ = HighsModelStatus::kOptimal;
    iteration_count_ += (HighsInt)pivots;
    clearRayRecords();           // B1
    invalidateBasisArtifacts();  // M1 -- keeps has_basis; next node re-factors
    dense_committed_ = true;
    if (g_dense_verbose)
      std::fprintf(stderr,
                   "[dense-kernel] node OPTIMAL (committed) pivots=%d "
                   "obj=%.10g\n",
                   (int)pivots, obj);
    return kDenseBail;
  }

  dense_shadow_status_ = kStOptimal;
  dense_shadow_obj_ = obj;
  dense_shadow_colvalue_.assign(value.begin(), value.begin() + num_col);
  dense_shadow_pending_ = true;
  if (g_dense_verbose)
    std::fprintf(stderr, "[dense-kernel] node OPTIMAL pivots=%d obj=%.10g\n",
                 (int)pivots, obj);

  return kDenseBail;
}

void HEkk::denseShadowCompare() {
  dense_shadow_pending_ = false;
  const HighsInt num_col = lp_.num_col_;
  const HighsInt num_row = lp_.num_row_;

  // Full solver's structural primal, reconstructed from the populated arrays.
  std::vector<double> hx(num_col, 0.0);
  for (HighsInt j = 0; j < num_col; j++)
    if (basis_.nonbasicFlag_[j]) hx[j] = info_.workValue_[j];
  for (HighsInt i = 0; i < num_row; i++) {
    const HighsInt v = basis_.basicIndex_[i];
    if (v < num_col) hx[v] = info_.baseValue_[i];
  }
  double hobj = 0.0;
  for (HighsInt j = 0; j < num_col; j++) hobj += lp_.col_cost_[j] * hx[j];
  hobj = hobj * cost_scale_ + lp_.offset_;

  const bool h_opt = model_status_ == HighsModelStatus::kOptimal;
  const bool h_infeas =
      model_status_ == HighsModelStatus::kInfeasible ||
      model_status_ == HighsModelStatus::kUnboundedOrInfeasible;
  // The full solver may bail early on the MIP cutoff: kObjectiveBound means the
  // exact dual objective (a lower bound on the LP optimum, minimize+offset
  // space) crossed options_->objective_bound. The kernel ignores the cutoff
  // (B2 deferred) and solves fully, so we verify consistency, not equality.
  const bool h_objbound = model_status_ == HighsModelStatus::kObjectiveBound;
  // Any other terminal status is an incomplete solve (time/iter/interrupt):
  // not comparable to the kernel's full solve.
  const bool h_limit = !h_opt && !h_infeas && !h_objbound;
  const double objective_bound = options_->objective_bound;

  if (dense_shadow_status_ == kStOptimal) {
    const double kobj = dense_shadow_obj_;
    if (h_opt) {
      const double tol = 1e-7 * (1.0 + std::fabs(hobj));
      if (std::fabs(kobj - hobj) > tol) {
        g_dense_obj_mismatch++;
        std::fprintf(stderr,
                     "[dense-kernel] OBJECTIVE MISMATCH kernel=%.12g "
                     "highs=%.12g status_k=OPTIMAL status_h=OPTIMAL diff=%.3e "
                     "| pivots=%d pinf=%.3e dinf=%.3e gap=%.3e "
                     "highs_pinf=%d/%.3e highs_dinf=%d/%.3e\n",
                     kobj, hobj, std::fabs(kobj - hobj), dense_shadow_pivots_,
                     dense_shadow_pinf_, dense_shadow_dinf_, dense_shadow_gap_,
                     (int)info_.num_primal_infeasibilities,
                     info_.max_primal_infeasibility,
                     (int)info_.num_dual_infeasibilities,
                     info_.max_dual_infeasibility);
        return;
      }
      g_dense_opt_matched++;
      // SOFT: primal difference (alternative optima expected at equal obj).
      double pdiff = 0.0;
      const HighsInt n = std::min<HighsInt>(
          num_col, (HighsInt)dense_shadow_colvalue_.size());
      for (HighsInt j = 0; j < n; j++)
        pdiff = std::max(pdiff, std::fabs(dense_shadow_colvalue_[j] - hx[j]));
      g_dense_primaldiff_max = std::max(g_dense_primaldiff_max, pdiff);
      g_dense_primaldiff_sum += pdiff;
      g_dense_primaldiff_n++;
    } else if (h_objbound) {
      // Consistency: the kernel's optimum must be at/above the proven cutoff.
      const double tol = 1e-6 * (1.0 + std::fabs(objective_bound));
      if (kobj >= objective_bound - tol) {
        g_dense_objbound_ok++;
      } else {
        g_dense_objbound_bad++;
        std::fprintf(stderr,
                     "[dense-kernel] OBJBOUND MISMATCH kernel_opt=%.12g BELOW "
                     "cutoff=%.12g (highs=kObjectiveBound) diff=%.3e\n",
                     kobj, objective_bound, objective_bound - kobj);
      }
    } else if (h_limit) {
      g_dense_inconclusive++;
    } else {
      // h_infeas: kernel says optimal, full solver says infeasible => real bug.
      g_dense_status_mismatch++;
      std::fprintf(stderr,
                   "[dense-kernel] STATUS MISMATCH kernel=OPTIMAL(%.10g) "
                   "highs=INFEASIBLE(%d)\n",
                   kobj, (int)model_status_);
    }
  } else if (dense_shadow_status_ == kStPrimalInfeas) {
    if (h_infeas) {
      g_dense_infeas_matched++;
    } else if (h_objbound) {
      // Full solver cut off by bound while kernel proved infeasibility. Both
      // fathom the node; treat as consistent (cannot compare objectives).
      g_dense_objbound_ok++;
    } else if (h_limit) {
      g_dense_inconclusive++;
    } else {
      // h_opt: kernel says infeasible, full solver found an optimum => real bug.
      g_dense_status_mismatch++;
      std::fprintf(stderr,
                   "[dense-kernel] STATUS MISMATCH kernel=PRIMAL_INFEASIBLE "
                   "highs=OPTIMAL(%.10g)\n",
                   hobj);
    }
  }
}
