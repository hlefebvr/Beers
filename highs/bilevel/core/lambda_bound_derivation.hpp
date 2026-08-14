// -----------------------------------------------------------------------------
/// @file
/// @brief  Closed-form upper bounds on LL row duals (lambda), derived from the
///         instance data alone -- no LPs, no structural fingerprint, no
///         benchmark-family knowledge.
///
///         Only the SINGLETON leader-coupled rows are handled: a row r that
///         carries at least one leader column (a C entry) and exactly ONE
///         follower column j -- then lambda_r appears in exactly one
///         stationarity constraint.
///
///         Convention (the negation of what ModelBuilder::
///         ll_stationarity_constraints builds):
///
///             sum_r D_rj * lambda_r  +  lambda_ub_j  -  lambda_lb_j  =  dl_j
///
///         with lambda_r >= 0 for '<=' rows (free for '=' rows), and
///         lambda_lb_j, lambda_ub_j >= 0. dl is in the MAXIMIZE convention.
///
///         RULE: for a '<=' singleton row r with entry (j, a), a > 0, SOME
///         optimal follower dual satisfies  lambda_r <= M_r := dl_j / a  for
///         EVERY leader x in the box -- so M_r is imposable as a hard column
///         bound over the whole tree.  Guards, each load-bearing:
///           * singleton |D_r| == 1;
///           * every OTHER row containing j has D_r'j >= 0;
///           * dl_j >= 0;
///           * rhs_eff_r >= 0 over the whole leader box, and lb_j == 0;
///           * the lambda_lb_j column exists.
///         Per-row guards, not per-family verdicts.
///         (proof, trap families + validation:
///         docs/lambda_bound_tightening.md)
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_LAMBDA_BOUND_DERIVATION_CCT
#define HIGHS_BILEVEL_LAMBDA_BOUND_DERIVATION_CCT 1

#include <cmath>
#include <vector>

#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>

namespace highs::bilevel
{
  namespace core
  {
    namespace lambda_bounds
    {
      using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;

      struct Result
      {
        // Per LL row (local 0-based index): the derived upper bound on
        // lambda_r, or -1 where the rule does not apply. Never negative
        // otherwise -- a zero bound is meaningful (it pins the dual to 0).
        std::vector<double> bound;
        int coupled_rows   = 0;  // rows carrying a leader column
        int singleton_rows = 0;  // of those, exactly one follower column
        int derived        = 0;  // of those, all guards passed
      };

      // Derive the bounds. Reads only `data` plus the follower/leader column
      // bounds; solves nothing. `data.constraint_sense` is indexed in the
      // GLOBAL row space (UL rows first), matching instance_data.
      inline Result
      derive(const InstanceData& data)
      {
        using Real  = double;
        using Index = int;
        using Count = int;

        const Real eps  = Real(1e-9);
        const Index ul  = data.ul_num_primal_constraints;
        const Index n   = data.ll_num_primal_constraints;

        Result res;
        res.bound.assign(n < 0 ? 0 : n, Real(-1));
        if (n <= 0) return res;

        // Dense LL objective (MAXIMIZE convention) over primal columns.
        std::vector<Real> dl(data.num_primal_vars, Real(0));
        for (Count p = 0; p < data.dl.num_nonzeros(); ++p)
          if (data.dl.index(p) < data.num_primal_vars)
            dl[data.dl.index(p)] = data.dl.value(p);

        // Per-row follower entries, and per-column the number of rows in which
        // it appears with a NEGATIVE coefficient (the forcing-step guard).
        std::vector<Count> row_nnz(n, 0);
        std::vector<Index> row_col(n, Index(-1));
        std::vector<Real>  row_coeff(n, Real(0));
        std::vector<Count> col_neg(data.num_primal_vars, 0);
        for (Count p = 0; p < data.D.num_nonzeros(); ++p)
          {
            const Index r = data.D.row(p) - ul;
            if (r < 0 || r >= n) continue;
            const Index c = data.D.col(p);
            const Real  v = data.D.value(p);
            ++row_nnz[r];
            row_col[r]   = c;
            row_coeff[r] = v;
            if (c >= 0 && c < data.num_primal_vars && v < -eps) ++col_neg[c];
          }

        // Per-row rhs, and the worst case of the leader term C_r . x over the
        // leader BOX (max, since we need b_r - C_r.x >= 0 to hold everywhere).
        std::vector<Real> rhs(n, Real(0));
        for (Count p = 0; p < data.b.num_nonzeros(); ++p)
          {
            const Index r = data.b.index(p) - ul;
            if (r >= 0 && r < n) rhs[r] = data.b.value(p);
          }
        std::vector<Real> cx_max(n, Real(0));
        std::vector<char> has_C(n, 0);
        bool cx_unbounded_any = false;
        std::vector<char> cx_unbounded(n, 0);
        for (Count p = 0; p < data.C.num_nonzeros(); ++p)
          {
            const Index r = data.C.row(p) - ul;
            if (r < 0 || r >= n) continue;
            has_C[r] = 1;
            const Index c = data.C.col(p);
            const Real  v = data.C.value(p);
            const Real  lo = data.primal_vars.lb(c);
            const Real  hi = data.primal_vars.ub(c);
            const Real  contrib = std::max(v * lo, v * hi);
            if (!(contrib < ::highs::bilevel::util::hgs_infinity()))
              { cx_unbounded[r] = 1; cx_unbounded_any = true; continue; }
            cx_max[r] += contrib;
          }
        (void) cx_unbounded_any;

        // Which follower columns own an lb dual, and with what lb. The
        // objective step needs lb_j == 0, and the compensation needs the
        // lambda_lb_j column to EXIST (every LL var with a finite lb has one;
        // see InstanceLoader).
        std::vector<char> has_lb_dual(data.num_primal_vars, 0);
        for (Index j : data.ll_var_with_lb_idxs)
          if (j >= 0 && j < data.num_primal_vars) has_lb_dual[j] = 1;

        for (Index r = 0; r < n; ++r)
          {
            if (!has_C[r]) continue;               // not leader-coupled
            ++res.coupled_rows;
            if (row_nnz[r] != 1) continue;         // not a singleton row
            ++res.singleton_rows;

            // '<=' only: an equality row's dual is free, so there is no
            // "lower it" direction to argue about.
            if (data.constraint_sense[ul + r] !=
                ::highs::bilevel::util::hgs_less_equal())
              continue;

            const Index j = row_col[r];
            const Real  a = row_coeff[r];
            if (j < 0 || j >= data.num_primal_vars) continue;
            if (a <= eps) continue;                // need a > 0
            if (dl[j] < -eps) continue;            // need dl_j >= 0
            if (col_neg[j] != 0) continue;         // j must appear >= 0 elsewhere
            if (!has_lb_dual[j]) continue;         // need the lambda_lb_j column
            if (std::abs(data.primal_vars.lb(j)) > eps) continue;  // need lb_j == 0
            if (cx_unbounded[r]) continue;         // leader term not box-bounded
            if (rhs[r] - cx_max[r] < -eps) continue;  // need rhs_eff_r >= 0 always

            res.bound[r] = dl[j] / a;
            ++res.derived;
          }
        return res;
      }

    }  // namespace lambda_bounds
  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_LAMBDA_BOUND_DERIVATION_CCT
