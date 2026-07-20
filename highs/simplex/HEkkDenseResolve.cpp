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
 * STEP 1 (this file): scaffolding + convention proof only. The kernel builds a
 * dense basis matrix B from basis_.basicIndex_ and lp_.a_matrix_ (with logical
 * columns = +e_i, per HighsSparseMatrix::collectAj), inverts it densely, and
 * recomputes the basic primal values x_B = B^{-1} b_hat and the nonbasic reduced
 * costs d_v = c_v - a_v^T (B^{-T} c_B). It then SHADOW-ASSERTS these match the
 * arrays HiGHS already populated in initialiseForSolve (info_.baseValue_ and
 * info_.workDual_). It ALWAYS returns a bail code and never mutates any solver
 * state, so the existing full HEkk::solve path runs unchanged.
 *
 * This proves the sign/slack/seating conventions (design_review.md B3) with zero
 * risk before any pivot code (step 2) is written.
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "simplex/HEkk.h"

namespace {
// Step-1 return codes. Step 1 always returns kDenseBail so the caller falls
// through to the full solver.
constexpr int kDenseBail = 0;

// Verbose shadow logging (print an "OK" line per clean node) when set.
const bool g_dense_verbose = std::getenv("HBS_DENSE_KERNEL_VERBOSE") != nullptr;

// Aggregate shadow counters, dumped once at process exit.
long g_dense_fired = 0;      // predicate true + shadow run
long g_dense_mismatch = 0;   // nodes with any primal/dual mismatch
long g_dense_singular = 0;   // nodes bailed on singular B
bool g_dense_atexit_set = false;
}  // namespace

namespace {
// Predicate-rejection tally (diagnostic; dumped at exit alongside the shadow
// summary). Indexed by reason.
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
long g_dense_scaled_sub[4] = {0};  // is_scaled, in_scaled_space, has_scaling, cost_scale
long g_dense_hook_calls = 0;
long g_dense_applicable = 0;

void denseShadowSummary() {
  std::fprintf(stderr,
               "[dense-kernel] SUMMARY hook_calls=%ld applicable=%ld fired=%ld "
               "mismatch=%ld singular=%ld\n",
               g_dense_hook_calls, g_dense_applicable, g_dense_fired,
               g_dense_mismatch, g_dense_singular);
  std::fprintf(stderr,
               "[dense-kernel] REJECT no_basis=%ld optimal=%ld size=%ld "
               "scaled=%ld matrix=%ld dual_inf=%ld no_primal_inf=%ld "
               "perturbed=%ld\n",
               g_dense_reject[kRejNoBasis], g_dense_reject[kRejOptimal],
               g_dense_reject[kRejSize], g_dense_reject[kRejScaled],
               g_dense_reject[kRejMatrix], g_dense_reject[kRejDualInf],
               g_dense_reject[kRejNoPrimalInf], g_dense_reject[kRejPerturbed]);
  std::fprintf(stderr,
               "[dense-kernel] SCALED-SUB is_scaled=%ld in_scaled_space=%ld "
               "has_scaling=%ld cost_scale=%ld\n",
               g_dense_scaled_sub[0], g_dense_scaled_sub[1],
               g_dense_scaled_sub[2], g_dense_scaled_sub[3]);
}
}  // namespace

bool HEkk::denseKernelApplicable() const {
  if (!g_dense_atexit_set) {
    std::atexit(denseShadowSummary);
    g_dense_atexit_set = true;
  }
  g_dense_hook_calls++;
  // Warm, valid, factorized start (asserted just above the hook, but check).
  if (!status_.has_basis || !status_.has_invert ||
      !status_.initialised_for_solve) {
    g_dense_reject[kRejNoBasis]++;
    return false;
  }
  // Not already optimal (that path already returned at HEkk.cpp:1096).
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
  // Unscaled, single consistent space.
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

  const std::vector<HighsInt>& Astart = lp_.a_matrix_.start_;
  const std::vector<HighsInt>& Aindex = lp_.a_matrix_.index_;
  const std::vector<double>& Avalue = lp_.a_matrix_.value_;

  // --------------------------------------------------------------------------
  // (a) Build dense B, column-major: B[i + k*m] = entry (row i, basis-column k).
  //     Basis column k corresponds to basic variable v = basicIndex_[k]:
  //       v <  num_col : dense structural column v of A.
  //       v >= num_col : logical, +e_{v-num_col}  (Ā = [A | +I]).
  // --------------------------------------------------------------------------
  std::vector<double> B(static_cast<size_t>(m) * m, 0.0);
  for (HighsInt k = 0; k < m; k++) {
    const HighsInt v = basis_.basicIndex_[k];
    double* col = &B[static_cast<size_t>(k) * m];
    if (v < num_col) {
      for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
        col[Aindex[el]] += Avalue[el];
    } else {
      col[v - num_col] += 1.0;  // logical column +e_i
    }
  }

  // --------------------------------------------------------------------------
  // (b) Invert B densely by Gauss-Jordan with partial pivoting. Binv stored
  //     column-major as well: Binv[i + k*m] = (B^{-1})_{i,k}.
  // --------------------------------------------------------------------------
  std::vector<double> Binv(static_cast<size_t>(m) * m, 0.0);
  for (HighsInt i = 0; i < m; i++) Binv[i + static_cast<size_t>(i) * m] = 1.0;
  auto Bat = [&](HighsInt i, HighsInt k) -> double& {
    return B[i + static_cast<size_t>(k) * m];
  };
  auto Iat = [&](HighsInt i, HighsInt k) -> double& {
    return Binv[i + static_cast<size_t>(k) * m];
  };
  const double kPivotTol = 1e-9;
  std::vector<HighsInt> piv_row(m);
  for (HighsInt col = 0; col < m; col++) {
    // Find pivot: largest |B[row][col]| over row >= col.
    HighsInt best = col;
    double best_mag = std::fabs(Bat(col, col));
    for (HighsInt i = col + 1; i < m; i++) {
      const double mag = std::fabs(Bat(i, col));
      if (mag > best_mag) {
        best_mag = mag;
        best = i;
      }
    }
    if (best_mag < kPivotTol) {
      std::fprintf(stderr, "[dense-kernel] singular basis, bail (col=%d |piv|=%.3e)\n",
                   (int)col, best_mag);
      g_dense_singular++;
      return kDenseBail;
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

  // --------------------------------------------------------------------------
  // (c) Primal: b_hat = -Σ_{nonbasic v, workValue!=0} ā_v * workValue_[v].
  //     x_B = B^{-1} b_hat.  (Mirrors HEkk::computePrimal; note baseValue_ is
  //     -FTRAN(Σ ā_v workValue_v), i.e. exactly B^{-1} b_hat with the minus.)
  // --------------------------------------------------------------------------
  std::vector<double> b_hat(m, 0.0);
  HighsInt nnz_bhat = 0;
  for (HighsInt v = 0; v < num_tot; v++) {
    if (!basis_.nonbasicFlag_[v]) continue;
    const double xv = info_.workValue_[v];
    if (xv == 0.0) continue;
    if (v < num_col) {
      for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
        b_hat[Aindex[el]] -= Avalue[el] * xv;
    } else {
      b_hat[v - num_col] -= xv;  // logical column +e_i
    }
  }
  for (HighsInt i = 0; i < m; i++)
    if (b_hat[i] != 0.0) nnz_bhat++;

  std::vector<double> xB(m, 0.0);
  for (HighsInt i = 0; i < m; i++) {
    double s = 0.0;
    for (HighsInt k = 0; k < m; k++) s += Iat(i, k) * b_hat[k];
    xB[i] = s;
  }

  // --------------------------------------------------------------------------
  // (d) Dual: c_B[k] = workCost_[basicIndex_[k]] + workShift_[basicIndex_[k]].
  //     π = B^{-T} c_B  (π[k] = Σ_i Binv[i,k] * c_B[i]).
  //     d_v = (workCost_[v]+workShift_[v]) - ā_v^T π   for nonbasic v.
  // --------------------------------------------------------------------------
  std::vector<double> cB(m, 0.0);
  for (HighsInt k = 0; k < m; k++) {
    const HighsInt v = basis_.basicIndex_[k];
    cB[k] = info_.workCost_[v] + info_.workShift_[v];
  }
  std::vector<double> pi(m, 0.0);
  for (HighsInt k = 0; k < m; k++) {
    double s = 0.0;
    for (HighsInt i = 0; i < m; i++) s += Iat(i, k) * cB[i];
    pi[k] = s;
  }

  // --------------------------------------------------------------------------
  // (e) Shadow-assert vs HiGHS-populated arrays.
  // --------------------------------------------------------------------------
  const double kTol = 1e-6;

  HighsInt primal_bad = 0;
  double primal_worst = 0.0;
  HighsInt primal_worst_idx = -1;
  for (HighsInt i = 0; i < m; i++) {
    const double err = std::fabs(xB[i] - info_.baseValue_[i]);
    if (err > primal_worst) {
      primal_worst = err;
      primal_worst_idx = i;
    }
    if (err > kTol) {
      if (primal_bad == 0)
        std::fprintf(stderr,
                     "[dense-kernel] SHADOW MISMATCH primal: idx=%d kernel=%.10g "
                     "highs=%.10g\n",
                     (int)i, xB[i], info_.baseValue_[i]);
      primal_bad++;
    }
  }

  HighsInt dual_bad = 0;
  double dual_worst = 0.0;
  HighsInt dual_worst_idx = -1;
  for (HighsInt v = 0; v < num_tot; v++) {
    if (!basis_.nonbasicFlag_[v]) continue;  // skip basic (dual 0 by defn)
    double avpi;
    if (v < num_col) {
      double s = 0.0;
      for (HighsInt el = Astart[v]; el < Astart[v + 1]; el++)
        s += Avalue[el] * pi[Aindex[el]];
      avpi = s;
    } else {
      avpi = pi[v - num_col];  // logical column +e_i
    }
    const double dv = (info_.workCost_[v] + info_.workShift_[v]) - avpi;
    const double err = std::fabs(dv - info_.workDual_[v]);
    if (err > dual_worst) {
      dual_worst = err;
      dual_worst_idx = v;
    }
    if (err > kTol) {
      if (dual_bad == 0)
        std::fprintf(stderr,
                     "[dense-kernel] SHADOW MISMATCH dual: idx=%d kernel=%.10g "
                     "highs=%.10g\n",
                     (int)v, dv, info_.workDual_[v]);
      dual_bad++;
    }
  }

  if (primal_bad || dual_bad) {
    g_dense_mismatch++;
    std::fprintf(stderr,
                 "[dense-kernel] SHADOW MISMATCH m=%d nnz_bhat=%d primal n_bad=%d "
                 "worst=%.3e@%d dual n_bad=%d worst=%.3e@%d\n",
                 (int)m, (int)nnz_bhat, (int)primal_bad, primal_worst,
                 (int)primal_worst_idx, (int)dual_bad, dual_worst,
                 (int)dual_worst_idx);
  } else if (g_dense_verbose) {
    std::fprintf(stderr,
                 "[dense-kernel] shadow OK m=%d nnz_bhat=%d primal_worst=%.3e "
                 "dual_worst=%.3e\n",
                 (int)m, (int)nnz_bhat, primal_worst, dual_worst);
  }

  // STEP 1: never commit; always bail so the full solver runs.
  return kDenseBail;
}
