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
///
///         JOINT VALIDITY (#182).  The step that lowers lambda_r and
///         lambda_lb_j applies to EVERY optimal dual and only lowers duals,
///         so it composes with any other upper bound that some optimal dual
///         meets: start from that dual, then lower.  Several rows on the same
///         column compose the same way.
///         (proof, trap families + validation:
///         docs/lambda_bound_tightening.md)
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_LAMBDA_BOUND_DERIVATION_H
#define BEERS_LAMBDA_BOUND_DERIVATION_H 1

#include <cmath>
#include <vector>

#include <beers/data/highs_model_ops.h>
#include <beers/data/instance_data.h>
#include <beers/data/ll_row_view.hpp>

namespace beers
{
  namespace core
  {
    namespace lambda_bounds
    {
      using InstanceData = beers::util::InstanceData;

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
      Result
      derive(const InstanceData& data,
             const std::vector<char>* col_eq_mark = nullptr);

    }  // namespace lambda_bounds
  }  // namespace core
}  // namespace beers

#endif  // BEERS_LAMBDA_BOUND_DERIVATION_H
