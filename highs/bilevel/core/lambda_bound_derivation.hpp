// -----------------------------------------------------------------------------
/// @file
/// @brief  Closed-form upper bounds on LL row duals (lambda), derived from the
///         instance data alone -- no LPs, no structural fingerprint, no
///         benchmark-family knowledge.
///
///         Only the SINGLETON leader-coupled rows are handled: a row r that
///         carries at least one leader column (a C entry) and exactly ONE
///         follower column j. For those, lambda_r appears in exactly one
///         stationarity constraint -- j's -- and that locality is what makes a
///         closed form possible.
///
///         Convention (ModelBuilder::ll_stationarity_constraints, which builds
///         the row with coefficients -D and rhs -dl, i.e. the negation of what
///         is written here):
///
///             sum_r D_rj * lambda_r  +  lambda_ub_j  -  lambda_lb_j  =  dl_j
///
///         with lambda_r >= 0 for '<=' rows (free for '=' rows), and
///         lambda_lb_j, lambda_ub_j >= 0. dl is in the MAXIMIZE convention.
///
///         THE ARGUMENT. Let row r be leader-coupled with D_r = {(j, a)},
///         a > 0, sense '<='. Suppose some optimal dual has
///         lambda_r > dl_j / a. Then a*lambda_r > dl_j, so stationarity for j
///         forces lambda_lb_j >= a*lambda_r - dl_j > 0 PROVIDED every other
///         term on the left is >= 0 -- that is, provided dl_j >= 0 and every
///         other row containing j has D_r'j >= 0. Now lower lambda_r to
///         dl_j / a and lower lambda_lb_j by a*delta: stationarity for j is
///         preserved, lambda_lb_j stays >= 0, and no other stationarity
///         constraint mentions lambda_r (the row is a singleton). The dual
///         objective changes by
///             -rhs_eff_r * delta  +  lb_j * a * delta
///         where rhs_eff_r = b_r - C_r . x. With lb_j = 0 and rhs_eff_r >= 0
///         that is <= 0, so the modified solution is feasible and no worse --
///         still optimal. Hence SOME optimal dual satisfies
///
///             lambda_r  <=  M_r := dl_j / a
///
///         for EVERY leader assignment x in the box, which is exactly the
///         property needed to impose M_r as a hard column bound over the whole
///         branch-and-bound tree: no (x, y) loses its KKT certificate, so no
///         bilevel-feasible point is cut off. Complementary slackness is not an
///         obstacle -- it holds for every optimal dual paired with an optimal
///         primal, including the modified one.
///
///         WHY THE GUARDS ARE NOT OPTIONAL. Each condition below is load-
///         bearing, and two well-known families are traps that violate exactly
///         one of them (measured, see the table):
///           * singleton (|D_r| == 1): otherwise lambda_r sits in several
///             stationarity constraints and lowering it breaks a sibling's.
///             (bcpins' rows are arity-2 -- no closed form, only Slater.)
///           * every OTHER row containing j has D_r'j >= 0: inter-fire's a_v
///             appears at -1 in the gate rows, so the forcing step fails. It
///             is a singleton row and the rule still must NOT fire -- that
///             family needs the reachability bound instead.
///           * dl_j >= 0: assignment-interdiction has dl in [-19, -1].
///           * rhs_eff_r >= 0 over the whole leader box, and lb_j == 0:
///             otherwise the objective step can go the wrong way
///             (generalized-interdiction's big-M rows).
///
///         NOTE ON PARTIAL FIRING. Declining a FAMILY is not the same as
///         declining every row in it. On inter-fire the rule fires on exactly
///         the isolated single-node components -- those a_v sit in no gate row,
///         so they have no negative coefficient and the argument does apply --
///         and it yields M_v = dl_v = 1, which is precisely what the
///         reachability bound |R(v)| gives for a singleton component. The
///         earlier negative control failed because it capped ALL 24 coupled
///         rows at dl_j/a; guarded, it caps only the 3 that qualify. Per-row
///         guards, not per-family verdicts.
///
///         Validated by random-leader sampling against the follower primal
///         (see the probe methodology in check/bilevel/TestSdBound.cpp): the
///         rule fires and is TIGHT on multidimensional-knapsack (halving M
///         breaks 9 of 10 samples), fires on knapsack-interdiction kp /
///         inter-kp / cclw, and correctly DECLINES on inter-fire,
///         assignment-interdiction and generalized-interdiction.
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
