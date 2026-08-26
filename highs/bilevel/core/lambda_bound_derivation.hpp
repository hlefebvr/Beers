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
///           * no OTHER row containing j carries a FREE dual -- i.e. none is
///             an equality IN THE ORIGINAL INSTANCE.  D_r'j >= 0 bounds the
///             forcing step's sum from below only when the lambda_r' it
///             multiplies is itself >= 0, and only '<='-sense rows get a
///             sign-constrained dual column.  Rows that LL PRESOLVE flipped
///             to '=' do not disqualify: their flip certificate makes the
///             '<=' and '=' feasible sets coincide, so the original
///             non-negative dual stays admissible and may be the one chosen;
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
#include <bilevel/data/ll_row_view.hpp>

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
        // Of the singleton rows, those declined ONLY because the follower
        // column also sits in an original-instance equality row (free dual).
        int declined_free_dual = 0;
      };

      // Derive the bounds. Reads only `data` plus the follower/leader column
      // bounds; solves nothing. `data.constraint_sense` is indexed in the
      // GLOBAL row space (UL rows first), matching instance_data.
      // `col_eq_mark` (optional, per GLOBAL primal column) is
      // LLPresolve::eq_row_column_marks(): 1 where a row that is '=' IN THE
      // INSTANCE touches the column (genuinely free dual, disqualifying), 2
      // where only rows LL presolve flipped to '=' do (those keep their
      // original non-negative dual as an admissible representative, so they
      // are NOT disqualifying).  Passing nullptr recomputes the binary form
      // locally, which treats every '=' row as an original equality --
      // correct, just weaker.
      inline Result
      derive(const InstanceData& data,
             const std::vector<char>* col_eq_mark = nullptr)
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

        // Per-row D/C entries + dense rhs via the shared LL row view.
        const ::highs::bilevel::util::LLRowView view =
          ::highs::bilevel::util::build_ll_row_view(data);
        const std::vector<Real>& rhs = view.rhs;

        // Per-row follower entries, and per-column the number of rows in which
        // it appears with a NEGATIVE coefficient (the forcing-step guard).
        std::vector<Count> row_nnz(n, 0);
        std::vector<Index> row_col(n, Index(-1));
        std::vector<Real>  row_coeff(n, Real(0));
        std::vector<Count> col_neg(data.num_primal_vars, 0);
        for (Index r = 0; r < n; ++r)
          for (const auto& e : view.D[r])
            {
              const Index c = e.first;
              const Real  v = e.second;
              ++row_nnz[r];
              row_col[r]   = c;
              row_coeff[r] = v;
              if (c >= 0 && c < data.num_primal_vars && v < -eps) ++col_neg[c];
            }

        // Follower columns that sit in a row whose dual is genuinely FREE:
        // '=' in `data` and NOT one of LL presolve's flips.  These are the
        // columns for which "every other D_r'j >= 0" fails to imply
        // "sum_{r' != r} D_r'j lambda_r' >= 0", which is the inequality the
        // forcing step needs.  ('<=' rows own a [0, inf) dual column;
        // ModelBuilder::ll_dual_variables_for_primal_constraints gives only
        // '=' rows a free one, and nothing later writes an LL row dual's lb.)
        // Mark 1 only -- see the parameter contract above.
        std::vector<char> local_mark;
        if (!col_eq_mark)
          {
            local_mark.assign(data.num_primal_vars, 0);
            for (Index r = 0; r < n; ++r)
              {
                if (data.constraint_sense[ul + r] !=
                    ::highs::bilevel::util::hgs_equal())
                  continue;
                for (const auto& e : view.D[r])
                  if (e.first >= 0 && e.first < data.num_primal_vars)
                    local_mark[e.first] = 1;
              }
            col_eq_mark = &local_mark;
          }
        auto free_dual = [&](Index c) {
          return c >= 0 && c < (Index) col_eq_mark->size() &&
                 (*col_eq_mark)[c] == 1;
        };

        // The worst case of the leader term C_r . x over the leader BOX
        // (max, since we need b_r - C_r.x >= 0 to hold everywhere).
        std::vector<Real> cx_max(n, Real(0));
        std::vector<char> has_C(n, 0);
        std::vector<char> cx_unbounded(n, 0);
        for (Index r = 0; r < n; ++r)
          for (const auto& e : view.C[r])
            {
              has_C[r] = 1;
              const Index c = e.first;
              const Real  v = e.second;
              const Real  lo = data.primal_vars.lb(c);
              const Real  hi = data.primal_vars.ub(c);
              const Real  contrib = std::max(v * lo, v * hi);
              if (!(contrib < ::highs::bilevel::util::hgs_infinity()))
                { cx_unbounded[r] = 1; continue; }
              cx_max[r] += contrib;
            }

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
            // LAST, so the counter measures the bounds actually GIVEN UP:
            // j must appear elsewhere with a dual that is >= 0, not merely
            // with a coefficient that is.
            if (free_dual(j))
              {
                ++res.declined_free_dual;
                continue;
              }

            res.bound[r] = dl[j] / a;
            ++res.derived;
          }
        return res;
      }

    }  // namespace lambda_bounds
  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_LAMBDA_BOUND_DERIVATION_CCT
