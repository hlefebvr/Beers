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

#ifndef HIGHS_BILEVEL_SLATER_DUAL_BOUNDS_CCT
#define HIGHS_BILEVEL_SLATER_DUAL_BOUNDS_CCT 1

#include <chrono>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "Highs.h"

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/model_builder.hpp>
#include <bilevel/data/sparse_vector.hpp>

namespace highs::bilevel::core::slater
{
  using Real         = double;
  using Index        = int;
  using Count        = int;
  using IntValue     = int;
  using RealVector   = std::vector<Real>;
  using IndexVector  = std::vector<Index>;
  using InstanceData = highs::bilevel::util::InstanceData<Real, Index, Count>;
  using SparseVector = highs::bilevel::util::SparseVector<Real, Index, Count>;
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
      add_slater_scaffold_rows(const Inputs& in, Highs& m, const std::string& tag,
                               Index aux_base, bool homogeneous,
                               const std::vector<SparseVector>& D_rows,
                               const RealVector& b_dense,
                               const RealVector& alpha,
                               std::vector<Real>* target_rhs)
      {
        Index dual_off = 0;
        for (Index pos = 0; pos < in.data.ll_num_primal_constraints; ++pos)
          {
            Index cstr = in.data.ul_num_primal_constraints + pos;
            SparseVector row = D_rows[pos];
            if (::highs::bilevel::util::hgs_constr_sense(in.model, cstr) == ::highs::bilevel::util::hgs_equal())
              {
                if (homogeneous) row.add_entry(aux_base, -b_dense[pos]);
                ::highs::bilevel::util::hgs_add_constr(m, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_equal(),
                             homogeneous ? Real(0.0) : b_dense[pos],
                             tag + "_eq_" + std::to_string(pos));
              }
            else
              {
                if (homogeneous)
                  row.add_entry(aux_base, -(b_dense[pos] - alpha[pos]));
                else
                  row.add_entry(aux_base + pos, Real(1.0));
                ::highs::bilevel::util::hgs_add_constr(m, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_less_equal(),
                             homogeneous ? Real(0.0) : b_dense[pos] - alpha[pos],
                             tag + "_le_" + std::to_string(pos));
                if (target_rhs) (*target_rhs)[pos] = Real(-1.0);
              }
            ++dual_off;
          }
        for (Index var_idx : in.data.ll_var_with_lb_idxs)
          {
            SparseVector row;
            row.add_entry(var_idx, Real(1.0));
            if (homogeneous)
              row.add_entry(aux_base, -::highs::bilevel::util::hgs_lb(in.model, var_idx));
            else
              row.add_entry(aux_base + dual_off, Real(-1.0));
            ::highs::bilevel::util::hgs_add_constr(m, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_greater_equal(),
                         homogeneous ? Real(0.0)
                                     : ::highs::bilevel::util::hgs_lb(in.model, var_idx),
                         tag + "_lb_" + std::to_string(var_idx));
            if (target_rhs) (*target_rhs)[dual_off] = Real(1.0);
            ++dual_off;
          }
        for (Index var_idx : in.data.ll_var_with_ub_idxs)
          {
            SparseVector row;
            row.add_entry(var_idx, Real(1.0));
            if (homogeneous)
              row.add_entry(aux_base, -::highs::bilevel::util::hgs_ub(in.model, var_idx));
            else
              row.add_entry(aux_base + dual_off, Real(1.0));
            ::highs::bilevel::util::hgs_add_constr(m, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_less_equal(),
                         homogeneous ? Real(0.0)
                                     : ::highs::bilevel::util::hgs_ub(in.model, var_idx),
                         tag + "_ub_" + std::to_string(var_idx));
            if (target_rhs) (*target_rhs)[dual_off] = Real(-1.0);
            ++dual_off;
          }
      }

      // Fresh HPR relaxation for the Slater aux LPs (alpha_i and phi_max).
      // The stationarity/dual constraints involve only dual variables, so
      // the (x, y)-projection of HPR + duals equals the plain HPR -- adding
      // the dual block would not change alpha_i or phi_max, only slow the
      // ~#rows objective flips.  Presolve off so the objective flips
      // warm-start from the previous basis.  (profile: docs/misc.md)
      void
      build_slater_hpr_lp(const Inputs& in, Highs& hpr, Count threads)
      {
        // Deadline + threads + silence via the shared aux-LP preamble; the
        // deadline is what keeps this pipeline safe (slater-apply-300 lost
        // 29 of 434 instances to setup SIGKILLs when it had none), and the
        // thread match is required by the one global scheduler (configure()).
        // Presolve off: objective flips warm-start from the previous basis.
        ::highs::bilevel::util::hgs_aux_lp(hpr, IntValue(threads),
                                           /*presolve_off=*/true,
                                           std::max(Real(0), in.time_budget));
        // objective flips keep the previous basis primal-feasible: primal
        // simplex hot-starts, dual simplex would restart cold every flip
        ::highs::bilevel::util::hgs_set_int_option(hpr, "simplex_strategy", 4);
        ModelBuilder::hpr(hpr, in.data);
        // batched: the per-column setter is O(num_col) inside HiGHS
        ::highs::bilevel::util::hgs_vtype_range(
            hpr, Index(0), in.data.num_primal_vars - 1,
            ::highs::bilevel::util::hgs_continuous());
        ::highs::bilevel::util::hgs_update(hpr);
      }

      // The Charnes-Cooper model for the per-dual Slater bound LPs (the
      // derivation lives at the call site): variables z (free on the LL
      // block) plus the scaling t, homogeneous scaffold rows, objective
      // min phi_max t - dl' z.  target_rhs receives the per-dual rhs-flip
      // pattern the solve loop then applies one dual at a time.
      void
      build_slater_cc_lp(const Inputs& in, Highs& cc,
                       const std::vector<SparseVector>& D_rows,
                         const RealVector& b_dense, const RealVector& alpha,
                         Real phi_max, Count threads,
                         std::vector<Real>& target_rhs)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        // Shared aux-LP preamble: deadline (the SIGKILL lesson), thread
        // match, silent; presolve off so each rhs flip warm-starts from the
        // previous basis instead of re-running presolve.
        ::highs::bilevel::util::hgs_aux_lp(cc, IntValue(threads),
                                           /*presolve_off=*/true,
                                           std::max(Real(0), in.time_budget));
        for (Index v = 0; v < in.data.num_primal_vars; ++v)
          ::highs::bilevel::util::hgs_add_var(cc, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                    "z_" + std::to_string(v));
        for (Index v = in.data.ul_num_primal_vars;
             v < in.data.ul_num_primal_vars + in.data.ll_num_primal_vars; ++v)
          {
            ::highs::bilevel::util::hgs_lb(cc, v, -inf);
            ::highs::bilevel::util::hgs_ub(cc, v, inf);
          }
        const Index t_idx = in.data.num_primal_vars;
        ::highs::bilevel::util::hgs_add_var(cc, 0.0, Real(1e10), 0.0, ::highs::bilevel::util::hgs_continuous(), "t");
        add_slater_scaffold_rows(in, cc, "cc", t_idx, /*homogeneous=*/true,
                                 D_rows, b_dense, alpha, &target_rhs);
        ::highs::bilevel::util::hgs_update(cc);
        RealVector c(::highs::bilevel::util::hgs_num_vars(cc), Real(0.0));
        for (Count p = 0; p < in.data.dl.num_nonzeros(); ++p)
          c[in.data.dl.index(p)] = -in.data.dl.value(p);
        c[t_idx] = phi_max;
        ::highs::bilevel::util::hgs_obj_coeffs(cc, c);
        ::highs::bilevel::util::hgs_model_sense(cc, ::highs::bilevel::util::hgs_minimize());
      }

      // The unscaled margin model for the coverability screen: all margins
      // as capped variables at slots num_primal_vars + i (cap 0 for the
      // never-targeted equality-row duals, 1 otherwise), maximized by the
      // caller's iterative loop.
      void
      build_slater_screen_lp(const Inputs& in, Highs& screen, Index n_duals,
                             const std::vector<SparseVector>& D_rows,
                             const RealVector& b_dense,
                             const RealVector& alpha,
                             const std::vector<Real>& target_rhs,
                             Count threads)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        // Shared aux-LP preamble (deadline, thread match, silent); presolve
        // stays ON for this one-shot screen LP.
        ::highs::bilevel::util::hgs_aux_lp(screen, IntValue(threads),
                                           /*presolve_off=*/false,
                                           std::max(Real(0), in.time_budget));
        for (Index v = 0; v < in.data.num_primal_vars; ++v)
          ::highs::bilevel::util::hgs_add_var(screen, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                        "yh_" + std::to_string(v));
        for (Index v = in.data.ul_num_primal_vars;
             v < in.data.ul_num_primal_vars + in.data.ll_num_primal_vars; ++v)
          {
            ::highs::bilevel::util::hgs_lb(screen, v, -inf);
            ::highs::bilevel::util::hgs_ub(screen, v, inf);
          }
        // one capped margin variable per (non-equality) dual, at the slot
        // num_primal_vars + i
        const Index sig_base = in.data.num_primal_vars;
        for (Index i = 0; i < n_duals; ++i)
          ::highs::bilevel::util::hgs_add_var(screen, 0.0, target_rhs[i] == Real(0.0) ? 0.0 : 1.0, 0.0,
                        ::highs::bilevel::util::hgs_continuous(), "sig_" + std::to_string(i));
        add_slater_scaffold_rows(in, screen, "sc", sig_base, /*homogeneous=*/false,
                                 D_rows, b_dense, alpha, nullptr);
        ::highs::bilevel::util::hgs_update(screen);
        ::highs::bilevel::util::hgs_model_sense(screen, ::highs::bilevel::util::hgs_maximize());
      }

      // The certificate-row model: margin variables cs_i capped at
      // n_max / bound_i (0 where no CC bound exists), objective maximizing
      // normalized margins, plus the numerator budget row
      // dl' y_hat >= phi_max - n_max that keeps the row's rhs in scale.
      void
      build_slater_cert_lp(const Inputs& in, Highs& cert, Index n_duals,
                           const std::vector<SparseVector>& D_rows,
                           const RealVector& b_dense, const RealVector& alpha,
                           const RealVector& cc_bound, Real n_max,
                           Real phi_max, Count threads)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        ::highs::bilevel::util::hgs_aux_lp(cert, IntValue(threads),
                                           /*presolve_off=*/false);
        for (Index v = 0; v < in.data.num_primal_vars; ++v)
          ::highs::bilevel::util::hgs_add_var(cert, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                      "yc_" + std::to_string(v));
        for (Index v = in.data.ul_num_primal_vars;
             v < in.data.ul_num_primal_vars + in.data.ll_num_primal_vars;
             ++v)
          {
            ::highs::bilevel::util::hgs_lb(cert, v, -inf);
            ::highs::bilevel::util::hgs_ub(cert, v, inf);
          }
        const Index csig_base = in.data.num_primal_vars;
        for (Index i = 0; i < n_duals; ++i)
          {
            Real cap = Real(0.0);
            if (cc_bound[i] < inf && cc_bound[i] > Real(0.0))
              cap = n_max / cc_bound[i];
            ::highs::bilevel::util::hgs_add_var(cert, 0.0, cap,
                        cap > Real(0.0) ? Real(1.0) / cap : Real(0.0),
                        ::highs::bilevel::util::hgs_continuous(), "cs_" + std::to_string(i));
          }
        add_slater_scaffold_rows(in, cert, "ct", csig_base, /*homogeneous=*/false,
                                 D_rows, b_dense, alpha, nullptr);
        // numerator budget: dl' y_hat >= phi_max - n_max
        {
          SparseVector row;
          for (Count q = 0; q < in.data.dl.num_nonzeros(); ++q)
            row.add_entry(in.data.dl.index(q), in.data.dl.value(q));
          ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_greater_equal(), phi_max - n_max,
                         "ct_numer");
        }
        ::highs::bilevel::util::hgs_update(cert);
        ::highs::bilevel::util::hgs_model_sense(cert, ::highs::bilevel::util::hgs_maximize());
      }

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
      compute(const Inputs& in, bool apply, bool add_row, Count threads)
      {
        const auto slater_t0 = std::chrono::steady_clock::now();
        Count slater_lps = 0;
        const Real inf = ::highs::bilevel::util::hgs_infinity();

        // Equality LL rows with x entries defeat a single robust y_hat.
        std::vector<char> row_has_x(in.data.ll_num_primal_constraints, 0);
        for (Count p = 0; p < in.data.C.num_nonzeros(); ++p)
          row_has_x[in.data.C.row(p) - in.data.ul_num_primal_constraints] = 1;
        for (Index pos = 0; pos < in.data.ll_num_primal_constraints; ++pos)
          {
            Index cstr = in.data.ul_num_primal_constraints + pos;
            if (::highs::bilevel::util::hgs_constr_sense(in.model, cstr) == ::highs::bilevel::util::hgs_equal() && row_has_x[pos])
              {
                std::cout << "[slater] no bound: LL equality row with x term\n";
                return inf;
              }
          }

        // Fresh HPR relaxation for the aux LPs (alpha_i and phi_max):
        // build_slater_hpr_lp.
        Highs hpr;
        build_slater_hpr_lp(in, hpr, threads);

        // Per-row worst case of the x part over the HPR.
        const std::vector<SparseVector>& C_rows = in.C_rows;

        const auto t_alpha0 = std::chrono::steady_clock::now();
        // Sparse objective flips: zero the previous objective's few entries
        // and set the new ones instead of paying num_col changeColCost calls
        // per solve (dense flips dominated the alpha phase; docs/misc.md).
        ::highs::bilevel::util::hgs_model_sense(hpr, ::highs::bilevel::util::hgs_maximize());
        // ModelBuilder::hpr loads the UL objective; clear it once so the
        // sparse flips below start from an all-zero objective.
        ::highs::bilevel::util::hgs_obj_coeffs(hpr, RealVector(::highs::bilevel::util::hgs_num_vars(hpr), Real(0.0)));
        SparseVector hpr_prev_obj;
        auto hprMaxSparse = [&](const SparseVector& obj) -> Real {
          for (Count q = 0; q < hpr_prev_obj.num_nonzeros(); ++q)
            ::highs::bilevel::util::hgs_obj_coeff(hpr, hpr_prev_obj.index(q), Real(0.0));
          for (Count q = 0; q < obj.num_nonzeros(); ++q)
            ::highs::bilevel::util::hgs_obj_coeff(hpr, obj.index(q), obj.value(q));
          hpr_prev_obj = obj;
          ++slater_lps;
          ::highs::bilevel::util::hgs_optimize(hpr);
          MIPSolverExitCode st = ::highs::bilevel::util::hgs_status(hpr);
          if (st == MIPSolverExitCode::OPTIMAL) return ::highs::bilevel::util::hgs_obj_val(hpr);
          return inf;  // unbounded or numerical trouble: no certificate
        };

        // alpha_i = max C_i x.  BOX BY DEFAULT since 2026-09-11: interval
        // arithmetic over the x box, O(nnz) and no LP.  HBS_SLATER_ALPHA_LP=1
        // opts into the exact LP over the HPR instead -- one solve per LL row.
        //
        // The default was the LP.  It was flipped because the LP pipeline had
        // no deadline and was the dominant cost: slater-apply-300 lost 29
        // instances to setup SIGKILLs.  The box is looser -- it lost ALL
        // coverage on miblp/bmilplib, whose x boxes are wide -- so the exact
        // LP stays available for anyone who wants the tighter bound.
        //
        // Note the fallback direction: the LP is the FALLBACK, not the box.
        // `a` starts at inf, the box branch fills it, and the LP runs only if
        // the box came back infinite (an unbounded column in this row).  The
        // comment that used to sit here claimed the reverse.
        const bool alpha_lp_exact =
          ::highs::bilevel::util::hbs_env_on("HBS_SLATER_ALPHA_LP", false);
        RealVector alpha(in.data.ll_num_primal_constraints, Real(0.0));
        for (Index pos = 0; pos < in.data.ll_num_primal_constraints; ++pos)
          {
            if (C_rows[pos].num_nonzeros() == 0) continue;
            Real a = inf;
            if (!alpha_lp_exact)
              {
                Real box = Real(0.0);
                for (Count q = 0; q < C_rows[pos].num_nonzeros(); ++q)
                  {
                    const Index j = C_rows[pos].index(q);
                    const Real cij = C_rows[pos].value(q);
                    const Real bnd =
                      cij > 0 ? ::highs::bilevel::util::hgs_ub(in.model, j) : ::highs::bilevel::util::hgs_lb(in.model, j);
                    if (bnd >= inf || bnd <= -inf) { box = inf; break; }
                    box += cij * bnd;
                  }
                a = box;
              }
            if (a >= inf) a = hprMaxSparse(C_rows[pos]);
            if (a >= inf)
              {
                std::cout << "[slater] no bound: C_i x unbounded over HPR "
                          << "(LL row " << pos << ")\n";
                return inf;
              }
            alpha[pos] = a;
          }

        const Real t_alpha = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t_alpha0).count();
        // phi_max = max dl' y over the HPR.
        Real phi_max = hprMaxSparse(in.data.dl);
        if (phi_max >= inf)
          {
            std::cout << "[slater] no bound: dl'y unbounded above over HPR\n";
            return inf;
          }

        // Per-dual optimal Slater bound via Charnes-Cooper (one small LP per
        // dual; cost profile: docs/misc.md).  For a target dual i:
        //   bound_i = min (phi_max - dl' y_hat) / sigma_i
        // over y_hat robust-feasible with margin sigma_i > 0 in row/bound i.
        // With t = 1/sigma_i and z = y_hat/sigma_i this is the LP
        //   min  phi_max t - dl' z
        //   s.t. D_k z - (b_k - alpha_k) t <= -[k == i]   (ineq rows)
        //        D_k z -  b_k          t  = 0             (eq rows)
        //        z_j  -  lb_j t >= +[lb dual j == i]
        //        z_j  -  ub_j t <= -[ub dual j == i]
        // The margin target appears only in one row's rhs, so a single model
        // is reused across all duals with one rhs flip per solve.  A UNIFORM
        // robust margin does not exist for interdiction structure (zero width
        // at x_j = 1): those per-dual LPs are infeasible, duals stay unbounded.
        const std::vector<SparseVector>& D_rows = in.D_rows;
        RealVector b_dense(in.data.ll_num_primal_constraints, Real(0.0));
        for (Count p = 0; p < in.data.b.num_nonzeros(); ++p)
          {
            Index pos = in.data.b.index(p) - in.data.ul_num_primal_constraints;
            if (pos < in.data.ll_num_primal_constraints)
              b_dense[pos] = in.data.b.value(p);
          }

        // Row layout of the scaled model mirrors the dual column layout
        // after in.first_dual_var_idx: ineq/eq LL rows, then lb, then ub.
        const Index n_duals = in.data.num_ll_duals();
        std::vector<Real> target_rhs(n_duals, Real(0.0));
        const Index t_idx = in.data.num_primal_vars;
        Highs cc;
        build_slater_cc_lp(in, cc, D_rows, b_dense, alpha, phi_max, threads,
                           target_rhs);

        // Coverability screen: an UNCOVERABLE dual costs a full phase-1
        // infeasibility proof in the CC loop (dominant on instances with
        // many; docs/misc.md).  Screen with the unscaled margin model, all
        // margins as capped variables: iteratively maximize the margin sum
        // over the not yet proven duals; positives are coverable, and once
        // the maximum drops to ~0 the rest are proven uncoverable by one
        // certificate (no false negatives).
        std::vector<char> coverable(n_duals, 0);
        Count screen_lps = 0;
        const auto t_screen0 = std::chrono::steady_clock::now();
        {
          Highs screen;
          build_slater_screen_lp(in, screen, n_duals, D_rows, b_dense, alpha,
                                 target_rhs, threads);
          const Index sig_base = in.data.num_primal_vars;

          std::vector<char> open_(n_duals, 0);
          Count n_open = 0;
          for (Index i = 0; i < n_duals; ++i)
            if (target_rhs[i] != Real(0.0)) { open_[i] = 1; ++n_open; }
          RealVector sc(::highs::bilevel::util::hgs_num_vars(screen), Real(0.0));
          while (n_open > 0)
            {
              for (Index i = 0; i < n_duals; ++i)
                sc[sig_base + i] = open_[i] ? Real(1.0) : Real(0.0);
              ::highs::bilevel::util::hgs_obj_coeffs(screen, sc);
              ++screen_lps;
              ++slater_lps;
              ::highs::bilevel::util::hgs_optimize(screen);
              if (::highs::bilevel::util::hgs_status(screen) != MIPSolverExitCode::OPTIMAL) break;
              if (::highs::bilevel::util::hgs_obj_val(screen) <= Real(1e-9)) break;  // rest uncoverable
              Count newly = 0;
              for (Index i = 0; i < n_duals; ++i)
                if (open_[i] && ::highs::bilevel::util::hgs_x(screen, sig_base + i) > Real(1e-9))
                  {
                    coverable[i] = 1;
                    open_[i] = 0;
                    ++newly;
                    --n_open;
                  }
              if (newly == 0) break;  // defensive; cannot happen with obj > 0
            }
        }

        const Real t_screen = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t_screen0).count();
        const auto t_cc0 = std::chrono::steady_clock::now();
        Count covered = 0, applied = 0, tightened = 0;
        Real best_bound = inf, worst_bound = Real(0.0);
        RealVector cc_bound(n_duals, inf);   // per-dual CC bound
        RealVector cc_numer(n_duals, inf);   // its numerator N_i = bound_i / t_i
        for (Index i = 0; i < n_duals; ++i)
          {
            if (target_rhs[i] == Real(0.0)) continue;  // equality-row dual
            if (!coverable[i]) continue;  // screened: CC would be infeasible
            ::highs::bilevel::util::hgs_rhs(cc, i, target_rhs[i]);
            ++slater_lps;
            ::highs::bilevel::util::hgs_optimize(cc);
            const bool ok = ::highs::bilevel::util::hgs_status(cc) == MIPSolverExitCode::OPTIMAL;
            Real bound_i = ok ? std::max(::highs::bilevel::util::hgs_obj_val(cc), Real(1e-3)) : inf;
            ::highs::bilevel::util::hgs_rhs(cc, i, Real(0.0));
            if (!ok) continue;  // no robust margin for this dual
            cc_bound[i] = bound_i;
            const Real t_i = ::highs::bilevel::util::hgs_x(cc, t_idx);
            if (t_i > Real(1e-12)) cc_numer[i] = bound_i / t_i;
            ++covered;
            best_bound = std::min(best_bound, bound_i);
            worst_bound = std::max(worst_bound, bound_i);
            // Apply with small relative headroom (still valid: a relaxed
            // valid bound is valid).  An EXACTLY tight cap can sit at a
            // value the stationarity rows force, which propagation then
            // pins with bad consequences.  (incident: docs/misc.md)
            {
              // Outward safety margin, NOT a tuning parameter: an exactly
              // tight cap can sit at a value the stationarity rows force,
              // which propagation then pins with bad consequences.  A factor
              // < 1 would tighten below the certified value and be unsound,
              // so this is fixed rather than settable -- HBS_SLATER_RELAX was
              // deleted 2026-09-11.
              bound_i *= Real(1.0 + 1e-4);
            }
            if (apply)
              {
                const Index dual_idx = in.first_dual_var_idx + i;
                ++applied;
                if (::highs::bilevel::util::hgs_ub(in.model, dual_idx) > bound_i)
                  {
                    ::highs::bilevel::util::hgs_ub(in.model, dual_idx, bound_i);
                    ++tightened;
                  }
              }
          }
        // Certificate row (add_row): one point y_hat with margins for MANY
        // covered duals simultaneously yields the valid model row
        //   sum_i sigma_i lambda_i  <=  phi_max - dl' y_hat.
        // Individually each implied bound N/sigma_i is weaker than the CC
        // bound (already applied), but the row COUPLES the duals: node-local
        // lower bounds on some lambdas (from stationarity propagation after
        // branching) tighten the others' upper bounds through HiGHS's
        // existing row propagation -- node-local Slater tightening with no
        // per-node LPs.  Balancing: margins are capped at
        // target_i = N_max / bound_i (the margin that would reproduce the
        // individual bound at numerator budget N_max = 2 max_i N_i), the
        // objective maximizes normalized margins, and dl' y_hat >= phi_max
        // - N_max keeps the numerator in scale (the unconstrained max-margin
        // point had N ~ 2e10).
        Count row_nnz = 0;
        if (add_row && covered > 0)
          {
            Real n_max = Real(0.0);
            for (Index i = 0; i < n_duals; ++i)
              if (cc_numer[i] < inf) n_max = std::max(n_max, cc_numer[i]);
            n_max *= Real(2.0);

            Highs cert;
            build_slater_cert_lp(in, cert, n_duals, D_rows, b_dense, alpha,
                                 cc_bound, n_max, phi_max, threads);
            const Index csig_base = in.data.num_primal_vars;
            ++slater_lps;
            ::highs::bilevel::util::hgs_optimize(cert);
            if (::highs::bilevel::util::hgs_status(cert) == MIPSolverExitCode::OPTIMAL)
              {
                Real dl_yhat = Real(0.0);
                for (Count q = 0; q < in.data.dl.num_nonzeros(); ++q)
                  dl_yhat += in.data.dl.value(q) * ::highs::bilevel::util::hgs_x(cert, in.data.dl.index(q));
                const Real numer = phi_max - dl_yhat;
                SparseVector cert_row;
                for (Index i = 0; i < n_duals; ++i)
                  {
                    const Real sig = ::highs::bilevel::util::hgs_x(cert, csig_base + i);
                    if (sig > Real(1e-9))
                      cert_row.add_entry(in.first_dual_var_idx + i, sig);
                  }
                row_nnz = cert_row.num_nonzeros();
                if (row_nnz >= 2 && numer > Real(0.0) && numer < inf)
                  {
                    ::highs::bilevel::util::hgs_add_constr(in.model, cert_row.num_nonzeros(),
                                      cert_row.indices(), cert_row.values(),
                                      ::highs::bilevel::util::hgs_less_equal(), numer,
                                      "slater_cert_row");
                    ::highs::bilevel::util::hgs_update(in.model);
                  }
                else
                  row_nnz = 0;
              }
          }

        // Structure-specific "exists" bounds for interdiction-type duals
        // (disabled -- see below).  For a single-y-variable LL row
        // c'x + d y_j <= b, d > 0, whose dual lambda_r pairs against y_j's
        // lower-bound dual mu_lb_j, an optimal dual with
        // min(lambda_r, mu_lb_j) = 0 exists for EVERY x (the shift
        // (delta/d, delta) is stationarity-preserving and optimality-
        // neutral).  With mu_lb_j = 0, y_j's stationarity gives
        //   d lambda_r = dl_j - sum_{r' != r} D_{r',j} lambda_{r'} - mu_ub_j
        // whose interval max needs finite ubs only for NEGATIVE-coefficient
        // duals.  Sound model restriction (unlike the heuristic -I lever).
        // Skips y_j touched by equality rows (free duals); exists-bounds
        // never feed each other (no circularity).  DISABLED since
        // 2026-09-11: valid but slows the plain complementarity B&B, and its
        // intended consumer was -R, which no longer exists.
        // HBS_SLATER_EXISTS went with it.  The derivation is kept because it
        // is the expensive part and a future consumer would want it.
        // (measurements: docs/lambda_bound_tightening.md)
        Count exists_tightened = 0;
        const bool exists_enabled = false;
        if (apply && exists_enabled)
          {
            // var -> (row pos, coeff) incidence of D, and per-var dl
            std::map<Index, std::vector<std::pair<Index, Real> > > var_rows;
            for (Count q = 0; q < in.data.D.num_nonzeros(); ++q)
              var_rows[in.data.D.col(q)].push_back(
                {in.data.D.row(q) - in.data.ul_num_primal_constraints,
                 in.data.D.value(q)});
            std::map<Index, Real> dl_of;
            for (Count q = 0; q < in.data.dl.num_nonzeros(); ++q)
              dl_of[in.data.dl.index(q)] = in.data.dl.value(q);
            // var -> lb-dual offset
            std::map<Index, Index> lb_dual_of;
            {
              Index off = in.data.ll_num_primal_constraints;
              for (Index var_idx : in.data.ll_var_with_lb_idxs)
                lb_dual_of[var_idx] = off++;
            }

            for (const auto& vr : var_rows)
              {
                const Index y_j = vr.first;
                // equality rows touching y_j have free duals: no bound
                bool has_eq = false;
                for (const auto& rc : vr.second)
                  if (::highs::bilevel::util::hgs_constr_sense(in.model, in.data.ul_num_primal_constraints +
                                          rc.first) == ::highs::bilevel::util::hgs_equal())
                    has_eq = true;
                if (has_eq) continue;
                const auto lbit = lb_dual_of.find(y_j);
                if (lbit == lb_dual_of.end()) continue;  // no lb dual partner

                const Real dl_j =
                  dl_of.count(y_j) ? dl_of[y_j] : Real(0.0);
                for (const auto& rc : vr.second)
                  {
                    if (D_rows[rc.first].num_nonzeros() != 1) continue;
                    const Real d = rc.second;
                    if (d <= Real(0.0)) continue;  // v1: lb-partner pattern
                    // interval max of dl_j - sum_{r' != r} D lambda - mu_ub
                    Real ub_rhs = dl_j;
                    bool ok = true;
                    for (const auto& rc2 : vr.second)
                      {
                        if (rc2.first == rc.first) continue;
                        if (rc2.second < Real(0.0))
                          {
                            const Real u =
                              ::highs::bilevel::util::hgs_ub(in.model, in.first_dual_var_idx + rc2.first);
                            if (u >= inf) { ok = false; break; }
                            ub_rhs -= rc2.second * u;
                          }
                        // positive coefficient: lambda >= 0 contributes <= 0
                      }
                    if (!ok) continue;
                    const Real new_ub =
                      std::max(Real(0.0), ub_rhs / d) * (Real(1.0) + 1e-4);
                    const Index dual_idx = in.first_dual_var_idx + rc.first;
                    if (::highs::bilevel::util::hgs_ub(in.model, dual_idx) > new_ub)
                      {
                        ::highs::bilevel::util::hgs_ub(in.model, dual_idx, new_ub);
                        ++exists_tightened;
                      }
                  }
              }
            if (exists_tightened > 0) ::highs::bilevel::util::hgs_update(in.model);
          }

        if (apply) ::highs::bilevel::util::hgs_update(in.model);

        if (covered == 0)
          {
            std::cout << "[slater] no bound: no dual admits a robust "
                      << "positive margin\n";
            return inf;
          }
        const Real slater_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - slater_t0).count();
        std::cout << "[slater] phi_max=" << phi_max << " covered=" << covered
                  << "/" << n_duals << " bounds in [" << best_bound << ", "
                  << worst_bound << "]"
                  << (apply ? " tightened=" + std::to_string(tightened) +
                                "/" + std::to_string(applied)
                            : std::string(" (report only)"))
                  << (add_row ? " cert-row nnz=" + std::to_string(row_nnz)
                              : std::string(""))
                  << (exists_tightened
                        ? " exists-bounds=" + std::to_string(exists_tightened)
                        : std::string(""))
                  << " (" << screen_lps << " screen + "
                  << (slater_lps - screen_lps) << " aux LPs, " << slater_secs
                  << "s: alpha " << t_alpha << "s, screen " << t_screen
                  << "s, cc "
                  << std::chrono::duration<Real>(
                       std::chrono::steady_clock::now() - t_cc0).count()
                  << "s)\n";
        return worst_bound;
      }
}  // namespace highs::bilevel::core::slater

#endif  // HIGHS_BILEVEL_SLATER_DUAL_BOUNDS_CCT
