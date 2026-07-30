// -----------------------------------------------------------------------------
/// @file
/// @brief  Supervalid interdiction inequalities, derived from instance data
///         alone -- no benchmark-family knowledge, no structural fingerprint.
///
///         THE INEQUALITY. Take any leader assignment y* and let a* be an
///         optimal follower response to it. Let
///             S = { v : a*_v > 0 }        (the "survivors")
///         and let p(v) be the leader column that caps follower column v. The
///         inequality is
///
///             sum_{v in S}  y_{p(v)}  >=  1
///
///         "any future interdiction must hit at least one survivor".
///
///         This is NOT a no-good cut. A no-good over n binaries removes one of
///         2^n points and is worthless here (n is 22..79 on the instances this
///         targets). This removes the entire family of assignments disjoint
///         from S, which is exponentially large.
///
///         WHY IT HOLDS. Let y' be any leader assignment with y'_{p(v)} = 0
///         for every v in S. Then a* is STILL FEASIBLE at y':
///           * a cap row of a survivor (a*_v > 0) reads
///             a_v * a*_v + C_r . y' <= b_r; its only leader column is
///             p(v), which y' sets to 0, so the row reduces to
///             a_v * a*_v <= b_r, which held at y*;
///           * a cap row of a non-survivor (a*_v = 0) reduces to
///             C_r . y' <= b_r, which condition (S3) guarantees for EVERY y'
///             in the leader box;
///           * every other lower-level row carries no leader column at all,
///             so it is unaffected by the change from y* to y'.
///         The follower maximizes, so phi(y') >= (value of a*) = phi(y*).
///         With the zero-sum certificate the leader MINIMIZES phi, hence no y'
///         disjoint from S can beat y*.
///
///         SUPERVALID, NOT VALID -- AND THE TRAP THAT COMES WITH IT. The
///         inequality can cut off genuinely feasible, even optimal, leader
///         assignments. It is justified only relative to a solution of value
///         phi(y*) being available. Worse, it removes y* ITSELF in the normal
///         case: a sensible interdiction does not spend budget on nodes that
///         survive it, so y* is typically disjoint from S and is cut by its
///         own inequality. THE CALLER MUST THEREFORE HAND phi(y*)'s SOLUTION
///         TO THE SOLVER AS AN INCUMBENT (mip_start_) BEFORE OR WITH THE CUT.
///         Adding these inequalities without that handoff can lose the optimum
///         outright. This is exactly why Baggio et al.'s AD.py records
///         Y_best/value_best before appending its cut.
///
///         SAFETY CONDITIONS (all checked by detect(); any failure => ok=false):
///          (S1) zero-sum: the leader's objective is a positive multiple of the
///               follower's, so minimizing the leader objective == minimizing
///               phi. Checked by the caller via
///               InstanceData::zero_sum_interdiction_certificate().
///          (S2) every leader-coupled row is a CAP row: exactly one follower
///               column (coefficient > 0) and exactly one leader column
///               (coefficient > 0), sense '<='. Multiple leader columns would
///               break the "y' sets it to 0" step; multiple follower columns
///               would break the per-survivor argument.
///          (S3) a non-survivor's cap row must stay satisfiable for EVERY
///               leader assignment in the box: b_r - max_{y in box} C_r . y >= 0.
///          (S4) each follower column is capped by at most one row, and each
///               leader column caps at most one follower column, so p(.) is a
///               well-defined injection. (Without it, "hit a survivor" no
///               longer corresponds to a single column per survivor.)
///          (S5) the leader columns involved are binary.
///
///         Note what is NOT required: acyclicity, a follower budget row, any
///         particular graph structure, or a bound on the dual multipliers. The
///         argument is purely about which rows a leader column can touch, so
///         it applies to any interdiction instance whose coupling is
///         cap-shaped -- gated-network, knapsack-interdiction and
///         multidimensional-knapsack all qualify structurally.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_SUPERVALID_INTERDICTION_CUTS_CCT
#define HIGHS_BILEVEL_SUPERVALID_INTERDICTION_CUTS_CCT 1

#include <cmath>
#include <vector>

#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>

namespace highs::bilevel
{
  namespace core
  {
    namespace supervalid
    {
      using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;

      struct Certificate
      {
        using Index = int;

        bool ok = false;
        // Parallel arrays, one entry per detected cap row.
        std::vector<Index> cap_row;       // LL row index (local, 0-based)
        std::vector<Index> follower_col;  // the capped follower column v
        std::vector<Index> leader_col;    // p(v), the leader column capping it
        int coupled_rows = 0;             // rows carrying any leader column
      };

      // Structural detection of the safety conditions (S2)-(S5). (S1) is the
      // caller's zero-sum certificate. Solves nothing; reads instance data and
      // the column bounds only.
      inline Certificate
      detect(const InstanceData& data)
      {
        using Real  = double;
        using Index = int;
        using Count = int;

        const Real eps = Real(1e-9);
        const Index ul = data.ul_num_primal_constraints;
        const Index n  = data.ll_num_primal_constraints;

        Certificate cert;
        if (n <= 0) return cert;

        // Per-row follower entries.
        std::vector<Count> d_nnz(n, 0);
        std::vector<Index> d_col(n, Index(-1));
        std::vector<Real>  d_val(n, Real(0));
        for (Count p = 0; p < data.D.num_nonzeros(); ++p)
          {
            const Index r = data.D.row(p) - ul;
            if (r < 0 || r >= n) continue;
            ++d_nnz[r];
            d_col[r] = data.D.col(p);
            d_val[r] = data.D.value(p);
          }

        // Per-row leader entries, plus the worst case of C_r . y over the box.
        std::vector<Count> c_nnz(n, 0);
        std::vector<Index> c_col(n, Index(-1));
        std::vector<Real>  c_val(n, Real(0));
        std::vector<Real>  cx_max(n, Real(0));
        std::vector<char>  cx_inf(n, 0);
        for (Count p = 0; p < data.C.num_nonzeros(); ++p)
          {
            const Index r = data.C.row(p) - ul;
            if (r < 0 || r >= n) continue;
            const Index c = data.C.col(p);
            const Real  v = data.C.value(p);
            ++c_nnz[r];
            c_col[r] = c;
            c_val[r] = v;
            const Real contrib = std::max(v * data.primal_vars.lb(c),
                                          v * data.primal_vars.ub(c));
            if (!(contrib < ::highs::bilevel::util::hgs_infinity()))
              cx_inf[r] = 1;
            else
              cx_max[r] += contrib;
          }

        std::vector<Real> rhs(n, Real(0));
        for (Count p = 0; p < data.b.num_nonzeros(); ++p)
          {
            const Index r = data.b.index(p) - ul;
            if (r >= 0 && r < n) rhs[r] = data.b.value(p);
          }

        // Injectivity bookkeeping for (S4).
        std::vector<Count> times_capped(data.num_primal_vars, 0);
        std::vector<Count> times_caps(data.num_primal_vars, 0);

        for (Index r = 0; r < n; ++r)
          {
            if (c_nnz[r] == 0) continue;   // not leader-coupled: unaffected
            ++cert.coupled_rows;

            // (S2) exactly one follower and one leader column, both positive,
            // sense '<='.
            if (c_nnz[r] != 1 || d_nnz[r] != 1) return Certificate();
            if (data.constraint_sense[ul + r] !=
                ::highs::bilevel::util::hgs_less_equal())
              return Certificate();
            const Index v = d_col[r];
            const Index y = c_col[r];
            if (v < 0 || y < 0) return Certificate();
            if (d_val[r] <= eps || c_val[r] <= eps) return Certificate();

            // (S3) a non-survivor's row must hold for every y in the box.
            if (cx_inf[r] || rhs[r] - cx_max[r] < -eps) return Certificate();

            // (S5) the leader column must be binary.
            if (std::abs(data.primal_vars.lb(y)) > eps ||
                std::abs(data.primal_vars.ub(y) - Real(1)) > eps)
              return Certificate();

            ++times_capped[v];
            ++times_caps[y];
            cert.cap_row.push_back(r);
            cert.follower_col.push_back(v);
            cert.leader_col.push_back(y);
          }

        if (cert.cap_row.empty()) return cert;   // nothing to cut on

        // (S4) p(.) must be a well-defined injection.
        for (std::size_t i = 0; i < cert.cap_row.size(); ++i)
          if (times_capped[cert.follower_col[i]] != 1 ||
              times_caps[cert.leader_col[i]] != 1)
            return Certificate();

        cert.ok = true;
        return cert;
      }

      // The inequality itself, in the model's column space: a list of leader
      // columns with coefficient 1 and a >= 1 right-hand side.
      struct Cut
      {
        std::vector<int>    idx;   // leader columns y_{p(v)}, v in S
        std::vector<double> val;   // all 1.0
        double              rhs = 1.0;
      };

      // Build the cut from a bilevel-feasible solution.
      //
      // `sol` must be indexed in the KKT model's column space and must be a
      // point at which the follower is OPTIMAL -- an accepted incumbent, not a
      // fractional node LP point. The survivor set is read off it directly:
      //     S = { v : sol[v] > tol }.
      // Feasible-but-suboptimal follower values give the WRONG S and an
      // invalid cut, which is why the caller must gate on bilevel feasibility.
      //
      // Returns false and leaves `out` untouched when no cut exists:
      //   * S empty -- every capped follower column is at zero, so the
      //     inequality would read 0 >= 1 and would cut off everything. This is
      //     not a degenerate corner to ignore: it is what a fully-interdicted
      //     follower looks like, and emitting there would be catastrophic.
      //   * the certificate did not detect.
      inline bool
      build_cut(const Certificate& cert, const std::vector<double>& sol,
                double tol, Cut& out)
      {
        if (!cert.ok) return false;
        Cut c;
        for (std::size_t i = 0; i < cert.follower_col.size(); ++i)
          {
            const int v = cert.follower_col[i];
            if (v < 0 || v >= (int) sol.size()) return false;
            if (sol[v] > tol)
              {
                c.idx.push_back(cert.leader_col[i]);
                c.val.push_back(1.0);
              }
          }
        if (c.idx.empty()) return false;   // 0 >= 1 -- never emit
        out = c;
        return true;
      }

    }  // namespace supervalid
  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_SUPERVALID_INTERDICTION_CUTS_CCT
