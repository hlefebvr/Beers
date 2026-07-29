// -----------------------------------------------------------------------------
/// @file
/// @brief  Structural fingerprint for the "conflict graph" bilevel shape:
///         follower node-selection columns x_i (weight w_i > 0 in the
///         MAX-convention LL objective) tied pairwise by conflict rows of
///         two kinds:
///           leader-gated  x_i + x_j + w_e <= K      (w_e a leader column)
///           fixed         x_i + x_j <= K - 1         (no leader column)
///         with x_i in [0,1], w_e in [0,1]. At w_e = 1 a leader-gated row
///         tightens to the real pairwise conflict x_i + x_j <= K-1; at
///         w_e = 0 it is vacuous. Fixed rows are permanent conflicts the
///         leader has no say over (verified: BOBILib's "bcpins" variant is
///         a MIX of both kinds -- not every pair is interdictable, only a
///         budget-limited subset). This is NOT the same shape as
///         "plusbcpins"/"normalClique", which use the OPPOSITE sign
///         convention (leader var RELAXES rather than tightens) and
///         variable-arity rows; those are deliberately left undetected
///         here rather than risk a sign error, and fall back to standard
///         complementarity-based branch-and-cut.
///
///         Named for the STRUCTURE it detects, not for the "bcpins"
///         benchmark name.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_CONFLICT_GRAPH_STRUCTURE_CCT
#define HIGHS_BILEVEL_CONFLICT_GRAPH_STRUCTURE_CCT 1

#include <cmath>
#include <vector>

#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/highs_model_ops.hpp>

namespace highs::bilevel
{
  namespace core
  {
    namespace conflict_graph
    {
      using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;

      // Detected structure: one entry per matched conflict row (both
      // leader-gated and fixed). linking_var[i] == -1 for a fixed row (no
      // McCormick term needed there -- see add_exact_sd_row()'s consumer).
      struct Consensus
      {
        using Index = int;

        bool ok = false;
        std::vector<Index> row;          // LL row index of the conflict row
        std::vector<Index> linking_var;  // leader column w_e, or -1 if fixed
        std::vector<Index> follower_a;   // follower column x_i
        std::vector<Index> follower_b;   // follower column x_j
        double K = 0.0;                  // common leader-gated RHS (fixed rows: K-1)
      };

      // Strict structural detection; on any mismatch returns ok = false.
      // Every LL row touching a follower column with positive LL-objective
      // weight must be one of the two shapes above (unit coefficients, K
      // constant across all leader-gated rows, fixed rows at exactly
      // K - 1) -- anything else (including the opposite-sign "relax"
      // convention or variable-arity rows) rejects the structure rather
      // than risk misreading it.
      inline Consensus
      detect(Highs& model, const InstanceData& data)
      {
        using Real  = double;
        using Index = int;
        using Count = int;

        Consensus S;
        const Real eps = Real(1e-9);
        const Index n_ll   = data.ll_num_primal_constraints;
        const Index ul_row = data.ul_num_primal_constraints;
        if (n_ll == 0) return S;

        std::vector<Real> dl(data.num_primal_vars, Real(0));
        for (Count p = 0; p < data.dl.num_nonzeros(); ++p)
          if (data.dl.index(p) < data.num_primal_vars)
            dl[data.dl.index(p)] = data.dl.value(p);

        std::vector<std::vector<std::pair<Index, Real>>> Dr(n_ll), Cr(n_ll);
        for (Count p = 0; p < data.D.num_nonzeros(); ++p)
          Dr[data.D.row(p) - ul_row].push_back({data.D.col(p), data.D.value(p)});
        for (Count p = 0; p < data.C.num_nonzeros(); ++p)
          Cr[data.C.row(p) - ul_row].push_back({data.C.col(p), data.C.value(p)});
        std::vector<Real> rhs(n_ll, Real(0));
        for (Count p = 0; p < data.b.num_nonzeros(); ++p)
          {
            const Index pos = data.b.index(p) - ul_row;
            if (pos < n_ll) rhs[pos] = data.b.value(p);
          }

        bool have_K = false;
        Real K = Real(0);
        for (Index r = 0; r < n_ll; ++r)
          {
            if (Dr[r].size() != 2) continue;  // not a pairwise conflict row
            bool weighted_pair = true;
            for (const auto& e : Dr[r])
              if (dl[e.first] <= eps) { weighted_pair = false; break; }
            if (!weighted_pair) continue;  // unrelated LL row: harmless

            // Candidate conflict row: exactly 2 D-entries (both positive-
            // weight, unit coeff), sense <=, and either 0 or 1 C-entries
            // (unit coeff if present). Anything else rejects outright --
            // a row that HALF-matches (e.g. wrong coefficient, or 2+
            // leader columns) is not "harmless", it means this detector's
            // shape assumption is wrong for this instance.
            if (::highs::bilevel::util::hgs_constr_sense(model, ul_row + r) !=
                ::highs::bilevel::util::hgs_less_equal())
              return S;
            for (const auto& e : Dr[r])
              {
                if (std::abs(e.second - Real(1)) > eps) return S;
                if (::highs::bilevel::util::hgs_lb(model, e.first) < -eps ||
                    ::highs::bilevel::util::hgs_lb(model, e.first) > eps ||
                    std::abs(::highs::bilevel::util::hgs_ub(model, e.first) - Real(1)) > eps)
                  return S;
              }
            if (Cr[r].size() > 1) return S;

            Index w = Index(-1);
            if (Cr[r].size() == 1)
              {
                if (std::abs(Cr[r][0].second - Real(1)) > eps) return S;
                w = Cr[r][0].first;
                if (::highs::bilevel::util::hgs_lb(model, w) < -eps ||
                    ::highs::bilevel::util::hgs_ub(model, w) > Real(1) + eps)
                  return S;
                if (!have_K) { K = rhs[r]; have_K = true; }
                else if (std::abs(rhs[r] - K) > eps) return S;
              }
            else
              {
                // Fixed row: must match K - 1 for whichever K the
                // leader-gated rows use; checked in a second pass below
                // once K is known (leader-gated rows may be discovered
                // after this one).
              }

            S.row.push_back(r);
            S.linking_var.push_back(w);
            S.follower_a.push_back(Dr[r][0].first);
            S.follower_b.push_back(Dr[r][1].first);
          }

        if (S.row.empty()) return S;
        if (!have_K || K < Real(2) - eps) return S;
        // Second pass: every FIXED row's rhs must equal K - 1 exactly (it
        // was accepted above without checking against K, since K might not
        // have been known yet at that point in the scan).
        for (std::size_t i = 0; i < S.row.size(); ++i)
          if (S.linking_var[i] < 0 && std::abs(rhs[S.row[i]] - (K - Real(1))) > eps)
            return S;

        // Third pass -- COMPLETENESS. The consumer (KktReformulation::
        // build_sd_row_spec()) emits dual terms only for MATCHED rows, and
        // primal terms only for their follower columns. So an unmatched row
        // with nonzero rhs understates the SD row's dual side, and a
        // positively-weighted follower column outside the matched rows
        // understates its primal side. Either way the row stops enforcing
        // follower optimality -- and since HBS_SD_EXACT drops complementarity
        // registration entirely, nothing else would enforce it, so the leader
        // could claim a follower response it cannot actually force. Reject
        // instead, exactly as gated_network::detect() does for the rows it
        // cannot classify. (Rows skipped above were previously waved through
        // as "unrelated LL row: harmless", which held only while no row was
        // ever built from this fingerprint.)
        {
          std::vector<char> matched(n_ll, 0);
          for (Index r : S.row) matched[r] = 1;
          for (Index r = 0; r < n_ll; ++r)
            if (!matched[r]) return S;

          std::vector<char> covered(data.num_primal_vars, 0);
          for (std::size_t i = 0; i < S.row.size(); ++i)
            {
              covered[S.follower_a[i]] = 1;
              covered[S.follower_b[i]] = 1;
            }
          for (Index c = 0; c < data.num_primal_vars; ++c)
            if (dl[c] > eps && !covered[c]) return S;
        }

        S.K = double(K);
        S.ok = true;
        return S;
      }

    }  // namespace conflict_graph
  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_CONFLICT_GRAPH_STRUCTURE_CCT
