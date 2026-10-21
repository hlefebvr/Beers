// -----------------------------------------------------------------------------
/// @file
/// @brief  Slater-type aggregate dual bound for the KKT reformulation --
///         the whole HBS_SLATER pipeline (alpha aux LPs, the Charnes-Cooper
///         per-dual bound LPs, the coverability screen and the certificate
///         row), extracted out of the KktReformulation monolith as free
///         functions over an explicit Inputs view (the first of the two
///         seams review backlog par.7 names).
///
///         The caller owns two cache contracts the class used to satisfy
///         internally: Inputs::C_rows is the row-wise coupling cache
///         (KktReformulation::ensure_c_rows) and Inputs::D_rows the row-wise
///         D cache (build_d_rows) -- both are built by the forwarder, D_rows
///         eagerly even on the early "no bound" exits (an O(nnz(D)) copy,
///         accepted for the seam).
///
///         Status of the FEATURE itself: HBS_SLATER is opt-in and measured
///         NEGATIVE (slater-apply-300: geomean 1.275, 64 slower / 0 faster;
///         the per-LP deadline in Inputs::time_budget is what removed that
///         run's 29 setup SIGKILLs).  This extraction moves code, not the
///         verdict.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_SLATER_DUAL_BOUNDS_H
#define HIGHS_BILEVEL_SLATER_DUAL_BOUNDS_H 1

#include <chrono>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "Highs.h"

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/instance_data.h>
#include <bilevel/data/model_builder.h>
#include "lp_iface/LpSolverInterface.h"
#include <bilevel/data/sparse_vector.hpp>

namespace highs::bilevel::core::slater
{
  using Real         = double;
  using Index        = int;
  using Count        = int;
  using IntValue     = int;
  using RealVector   = std::vector<Real>;
  using IndexVector  = std::vector<Index>;
  using InstanceData = highs::bilevel::util::InstanceData;
  using SparseVector = highs::bilevel::util::SparseVector;
  using ModelBuilder = highs::bilevel::util::ModelBuilder;

  /// Everything the pipeline reads or writes outside its own locals.  The
  /// KKT model is the one mutable handle: committed dual upper bounds (and,
  /// under add_row, the certificate row) land on it.
  struct Inputs
  {
    Highs& model;
    const InstanceData& data;
    Index first_dual_var_idx;
    const std::vector<SparseVector>& C_rows;
    const std::vector<SparseVector>& D_rows;
    Real time_budget;   //< per-aux-LP deadline (the SIGKILL lesson); <= 0 none
  };

      // ---------------------------------------------------------------------
      // compute_slater_dual_bounds scaffolding: its three aux models (the
      // Charnes-Cooper model, the coverability screen, and the certificate-
      // row model) all mirror the dual column layout after
      // in.first_dual_var_idx -- ineq/eq LL rows, then lb duals, then ub
      // duals -- and used to carry three hand-synced copies of this
      // row-construction loop.  One shared builder now:
      //   * homogeneous (Charnes-Cooper, tag "cc"): the rhs is folded onto
      //     the scaling column t at aux_base (rhs 0), and target_rhs records
      //     the per-dual rhs-flip pattern (-1 ineq/ub row, +1 lb row, 0 for
      //     an equality row -- free dual, never targeted);
      //   * margin form (tags "sc"/"ct", target_rhs unused): the rhs stays,
      //     and each non-equality dual's row instead carries its own margin
      //     column at aux_base + <dual offset>.
      // Row names are "<tag>_{eq,le,lb,ub}_<pos-or-var>", exactly as the
      // three inline copies produced them.
      // ---------------------------------------------------------------------
      void
      add_slater_scaffold_rows(const Inputs& in, LpSolverInterface& m,
                               const std::string& tag,
                               Index aux_base, bool homogeneous,
                               const std::vector<SparseVector>& D_rows,
                               const RealVector& b_dense,
                               const RealVector& alpha,
                               std::vector<Real>* target_rhs);

      // Fresh HPR relaxation for the Slater aux LPs (alpha_i and phi_max).
      // The stationarity/dual constraints involve only dual variables, so
      // the (x, y)-projection of HPR + duals equals the plain HPR -- adding
      // the dual block would not change alpha_i or phi_max, only slow the
      // ~#rows objective flips.  Assembled by ModelBuilder on a Highs used
      // as a model only, then loaded into `hpr` (the caller's auxiliary
      // LP: presolve off so the objective flips warm-start from the
      // previous basis, primal simplex).  false when the HPR has a
      // quadratic objective (a QP, which the LP interface does not take)
      // or the load fails.  (profile: docs/misc.md)
      bool
      build_slater_hpr_lp(const Inputs& in, LpSolverInterface& hpr);

      // The Charnes-Cooper model for the per-dual Slater bound LPs (the
      // derivation lives at the call site): variables z (free on the LL
      // block) plus the scaling t, homogeneous scaffold rows, objective
      // min phi_max t - dl' z.  target_rhs receives the per-dual rhs-flip
      // pattern the solve loop then applies one dual at a time.
      void
      build_slater_cc_lp(const Inputs& in, LpSolverInterface& cc,
                       const std::vector<SparseVector>& D_rows,
                         const RealVector& b_dense, const RealVector& alpha,
                         Real phi_max,
                         std::vector<Real>& target_rhs);

      // The unscaled margin model for the coverability screen: all margins
      // as capped variables at slots num_primal_vars + i (cap 0 for the
      // never-targeted equality-row duals, 1 otherwise), maximized by the
      // caller's iterative loop.
      void
      build_slater_screen_lp(const Inputs& in, LpSolverInterface& screen,
                             Index n_duals,
                             const std::vector<SparseVector>& D_rows,
                             const RealVector& b_dense,
                             const RealVector& alpha,
                             const std::vector<Real>& target_rhs);

      // The certificate-row model: margin variables cs_i capped at
      // n_max / bound_i (0 where no CC bound exists), objective maximizing
      // normalized margins, plus the numerator budget row
      // dl' y_hat >= phi_max - n_max that keeps the row's rhs in scale.
      void
      build_slater_cert_lp(const Inputs& in, LpSolverInterface& cert,
                           Index n_duals,
                           const std::vector<SparseVector>& D_rows,
                           const RealVector& b_dense, const RealVector& alpha,
                           const RealVector& cc_bound, Real n_max,
                           Real phi_max);

      // ---------------------------------------------------------------------
      // Slater-type aggregate dual bound.
      //
      // The stored dl is normalized to the MAX convention (data factory:
      // dl = -sense * coeffs), so the lower level is  max dl'y  s.t.
      // C x + D y <=/= b, lb <= y <= ub, and stationarity reads
      // D'lambda - mu_lb + mu_ub = dl with lambda, mu >= 0.
      //
      // For any KKT point, lambda is a dual-optimal solution of the lower
      // level at its x, so for any y_hat that is primal-feasible for LL(x)
      // the complementary-slackness identity gives
      //   phi(x) - dl' y_hat = sum_i lambda_i slack_i(y_hat)
      //                        + sum_j mu_j (bound slacks of y_hat),
      // with every term nonnegative.  A single y_hat that keeps margin
      // sigma > 0 in every LL inequality and every dual-carrying variable
      // bound, robustly over all x in the HPR, therefore certifies
      //   sum(lambda) + sum(mu)  <=  (phi_max - dl' y_hat) / sigma =: Lambda,
      // where phi_max upper-bounds the LL objective over the HPR.  Lambda is
      // then a valid upper bound for EVERY inequality-row dual and bound
      // dual individually.  Equality rows have free duals, are not in
      // complementarity pairs, and must carry no x term (their residual at a
      // fixed y_hat would not vanish for all x); otherwise no bound exists.
      //
      // Robustification: alpha_i = max C_i x over the HPR (aux LPs), so
      //   D_i y_hat <= b_i - alpha_i - sigma  implies  slack_i >= sigma
      // for every feasible x.  Returns the bound (infinity() if none) and,
      // when apply is true, tightens the dual column upper bounds.
      // ---------------------------------------------------------------------
      Real
      compute(const Inputs& in, bool apply, bool add_row, Count threads);
}  // namespace highs::bilevel::core::slater

#endif  // HIGHS_BILEVEL_SLATER_DUAL_BOUNDS_H
