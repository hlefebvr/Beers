// -----------------------------------------------------------------------------
/// @file
/// @brief  The pure leaves of the SD-exact machinery, extracted out of the
///         KktReformulation monolith (the second seam review backlog par.7
///         names -- SCOPE NOTE: the backlog's ~540-line estimate covered
///         add_exact_sd_row and the mode plumbing too, but those have since
///         grown stateful couplings (lambda oracle, capbound links, the
///         u_sd/link maps, both presolve objects) and STAY on the class;
///         what extracts cleanly is exactly what is pure):
///
///          - leader_binarization_certified(model, data, S): the structural
///            certificate that the leader polytope projected to the linking
///            vars is integral (box + laminar unit-cardinality rows).  Every
///            leg has a wrong-answer counterexample in
///            check/bilevel/TestSdCertRefusal.cpp.
///          - SdRowSpec + build_sd_row_spec(data, S): the family-shaped
///            description of the exact strong-duality row.
///
///         Both take the gated-network Consensus by const ref; the class's
///         consensus() cache stays where the cache lives.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_SD_EXACT_ROW_CCT
#define HIGHS_BILEVEL_SD_EXACT_ROW_CCT 1

#include <cmath>
#include <vector>

#include "Highs.h"

#include <bilevel/core/gated_network_structure.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/sparse_vector.hpp>

namespace highs::bilevel::core::sd_exact
{
  using Real         = double;
  using Index        = int;
  using Count        = int;
  using RealVector   = std::vector<Real>;
  using IndexVector  = std::vector<Index>;
  using InstanceData = highs::bilevel::util::InstanceData<Real, Index, Count>;

      // Certificate that binarizing the linking leader vars is sound
      // (HBS_SD_EXACT gates on this; the structure report reuses it as its
      // budget_polytope_integral input). The implied-binary theorem needs
      // the leader polytope PROJECTED TO THE LINKING VARS to be INTEGRAL;
      // the class certified here is box + a laminar family of
      // unit-coefficient cardinality rows with integral rhs (nested budgets
      // included), totally unimodular, hence integral vertices.  Checks
      // every leg of that claim: coverage, exact [0,1] boxes, the
      // laminar/unit/integral-rhs shape of every UL row touching a linking
      // var, and Phi integral with Phi <= n.  PURELY STRUCTURAL, by design:
      // declared variable types in data are never consulted.
      // Each guard has a concrete counterexample: see
      // check/bilevel/TestSdCertRefusal.cpp and docs/sd_capacity_bound.md.
      inline bool
      leader_binarization_certified(const Highs& model,
                                    const InstanceData& data,
                                    const gated_network::Consensus& S)
      {
        if (!S.ok) return false;
        const Real eps = Real(1e-9);

        // Coverage: the certificate must speak for every column
        // binarize_linking_vars() will touch. A linking var that is no
        // node's cap partner (a_v + y <= 1 against an a_v in [0,1]) is
        // invisible to the fingerprint, so nothing proves it binary at
        // the vertex -- refuse rather than binarize it uncertified.
        // (With full coverage, find_leader_budget_row's `want` below is
        // exactly the linking set, so the Phi row prices ALL of them.)
        std::set<Index> cap_partners;
        for (std::size_t v = 0; v < S.node_y.size(); ++v)
          if (S.node_cap_row[v] >= 0 && S.node_y[v] >= 0)
            cap_partners.insert(Index(S.node_y[v]));
        std::set<Index> linking(data.linking_vars_idxs.begin(),
                                data.linking_vars_idxs.end());
        for (Index y : linking)
          if (!cap_partners.count(y)) return false;

        // Exact [0,1] boxes. detect()'s cap-partner check only requires
        // the box to sit INSIDE [-eps, 1+eps] (that is all the strategy-
        // cut shield argument needs), so a linking var with box [0.4, 1]
        // reaches here -- and nothing about such a var is implied binary;
        // binarizing it manufactures bounds like [1, 0.4] and a false
        // "Infeasible". The vertex argument needs lb == 0 and ub == 1
        // exactly. Read from model, the snapshot detect() fingerprinted.
        for (Index y : linking)
          {
            if (std::abs(::highs::bilevel::util::hgs_lb(model, y)) > eps)
              return false;
            if (std::abs(::highs::bilevel::util::hgs_ub(model, y) - Real(1)) > eps)
              return false;
          }

        // Leader-polytope integrality over the WHOLE UL block on the
        // linking vars (TU by the laminar-family argument; with integral
        // rhs the vertices are integral): every UL row touching a linking
        // var must
        //   * carry ONLY linking vars,
        //   * have unit-magnitude, uniform-sign coefficients,
        //   * have an integral rhs,
        // and the row supports must form a LAMINAR family (pairwise nested
        // or disjoint; conservative, never wrong).  Coefficient and rhs
        // checks are EXACT (==), not eps-tolerant, on purpose -- data.A/a
        // come straight from the MPS parse; an eps window is unsound in
        // aggregate.  The [0,1] box check above keeps its eps.
        // (full essay + counterexamples: docs/sd_capacity_bound.md)
        {
          std::map<Index, std::set<Index>> support;
          std::map<Index, Real> row_sign;
          for (Count p = 0; p < data.A.num_nonzeros(); ++p)
            if (data.A.value(p) != Real(0) && linking.count(data.A.col(p)))
              support[data.A.row(p)];  // mark as touching
          for (Count p = 0; p < data.A.num_nonzeros(); ++p)
            {
              const Real v = data.A.value(p);
              if (v == Real(0)) continue;
              auto it = support.find(data.A.row(p));
              if (it == support.end()) continue;
              // only linking vars, unit magnitude (exact), uniform sign
              if (!linking.count(data.A.col(p))) return false;
              if (std::abs(v) != Real(1)) return false;
              Real& s = row_sign[it->first];
              if (s == Real(0)) s = (v > Real(0)) ? Real(1) : Real(-1);
              else if (s * v < Real(0)) return false;
              it->second.insert(data.A.col(p));
            }
            // no follower vars in a touching row (B is UL x follower; the
            // zero-sum certificate checks B empty globally, but this
            // certificate must stand on its own for report_structure)
          for (Count p = 0; p < data.B.num_nonzeros(); ++p)
            if (data.B.value(p) != Real(0) && support.count(data.B.row(p)))
              return false;
          // exactly integral rhs per touching row (missing sparse entry = 0)
          std::map<Index, Real> rhs;
          for (Count p = 0; p < data.a.num_nonzeros(); ++p)
            rhs[data.a.index(p)] = data.a.value(p);
          for (const auto& kv : support)
            {
              const auto it = rhs.find(kv.first);
              const Real b = (it == rhs.end()) ? Real(0) : it->second;
              if (b != std::round(b)) return false;
            }
          // laminar supports: pairwise disjoint or nested
          for (auto i = support.begin(); i != support.end(); ++i)
            for (auto j = std::next(i); j != support.end(); ++j)
              {
                const std::set<Index>& a = i->second;
                const std::set<Index>& b = j->second;
                const std::set<Index>& small = a.size() <= b.size() ? a : b;
                const std::set<Index>& big   = a.size() <= b.size() ? b : a;
                Count inside = 0;
                for (Index c : small) inside += Count(big.count(c));
                if (inside != 0 && inside != Count(small.size()))
                  return false;
              }
        }

        // Phi guards: Phi is the LEADER's own cardinality budget (sum y <=
        // Phi, a UL row) via find_leader_budget_row -- NOT Consensus::budget,
        // which is the FOLLOWER's resource budget (Lambda); the two are
        // unrelated.  Phi must be INTEGRAL ({0<=y<=1, sum y <= 0.5} has
        // vertices like (0.5,0,0)) and Phi <= n (vertex-certifying).
        const double Phi = gated_network::find_leader_budget_row(data, S);
        if (Phi < 0.0) return false;
        if (Phi != std::round(Phi)) return false;
        return Phi <= data.num_linking_variables;
      }

      // ---------------------------------------------------------------------
      // Family-agnostic description of an exact-SD row: what varies between
      // structural families is DATA (which rows get a McCormick term, what
      // direct dual coefficient each row contributes, whether a follower-
      // side budget term exists, which follower vars to sum), not the row-
      // building MATH itself -- add_exact_sd_row() below is the single
      // shared builder; a build_sd_row_spec() overload turns a family's
      // Consensus into this common shape. gated-network is currently the
      // only such family, so the direct_coeff and linking_var < 0 paths are
      // presently unexercised; they are kept because they cost two lines in
      // the builder and make it total over any spec a future family emits.
      //   - follower_cols/follower_weights: sum_v w_v*a_v, one entry per
      //     DISTINCT follower var that appears in at least one linked row
      //     (weight = its LL objective coefficient).
      //   - rows: one entry per LL row contributing a dual term. direct_coeff
      //     is the coefficient on h_row that does NOT need McCormick (0 for
      //     gated-network's cap rows, since K=1 makes it vanish).
      //     linking_var is the leader column whose McCormick term ALSO
      //     contributes h_row's (1-x)-shaped part, or -1 if the row has no
      //     leader var at all -- direct_coeff-only in that case.
      //   - budget_row: LL row index of a follower-side cardinality budget
      //     (gated-network's Lambda), or -1 if the family has none.
      // ---------------------------------------------------------------------
      struct SdRowSpec
      {
        IndexVector follower_cols;
        RealVector  follower_weights;
        struct LinkedRow { Index row; Real direct_coeff; Index linking_var; };
        std::vector<LinkedRow> rows;
        Index budget_row = -1;
        // False when the spec cannot describe the whole lower level (see
        // build_sd_row_spec()'s completeness check). Callers must NOT build
        // a row from an ok == false spec.
        bool ok = true;
      };

      inline SdRowSpec
      build_sd_row_spec(const InstanceData& data,
                        const gated_network::Consensus& S)
      {
        SdRowSpec spec;
        const Real eps = Real(1e-9);
        spec.budget_row = S.budget_row;
        // EVERY node contributes w_v*a_v to the primal side, including one
        // with no cap row. The dual side carries a term per CAP row, so
        // dropping an uncapped node's weight from the primal sum alone would
        // make the row demand more than duality gives -- at the true follower
        // optimum sum_{capped} w*a is strictly below the full dual objective,
        // so the row would cut off the bilevel optimum. Only capped nodes
        // additionally get a dual/McCormick term.
        for (Index v = 0; v < (Index) S.node_col.size(); ++v)
          {
            spec.follower_cols.push_back(S.node_col[v]);
            spec.follower_weights.push_back(S.node_w[v]);
            const int r = S.node_cap_row[v];
            if (r >= 0) spec.rows.push_back({Index(r), Real(0), S.node_y[v]});
          }

        // Completeness -- the same requirement conflict_graph::detect()
        // enforces, checked here because gated_network::detect() accepts
        // instances with LL rows it never classified ("unrelated LL row:
        // harmless"). For the row to characterise follower optimality, the
        // primal side must cover every objective-carrying follower column,
        // and every LL row left out of the dual side must contribute
        // identically zero -- rhs 0 AND no leader coupling, which is exactly
        // what the edge rows are. Anything else and the row silently stops
        // enforcing optimality, with complementarity dropped and nothing
        // else to fall back on.
        {
          std::vector<Real> dl(data.num_primal_vars, Real(0));
          for (Count p = 0; p < data.dl.num_nonzeros(); ++p)
            if (data.dl.index(p) < data.num_primal_vars)
              dl[data.dl.index(p)] = data.dl.value(p);
          std::vector<char> covered(data.num_primal_vars, 0);
          for (Index c : spec.follower_cols) covered[c] = 1;
          for (Index c = 0; c < data.num_primal_vars; ++c)
            if (std::abs(dl[c]) > eps && !covered[c]) { spec.ok = false; return spec; }

          const Index ul_row = data.ul_num_primal_constraints;
          const Index n_ll   = data.ll_num_primal_constraints;
          std::vector<char> accounted(n_ll, 0);
          if (spec.budget_row >= 0) accounted[spec.budget_row] = 1;
          for (const auto& rt : spec.rows) accounted[rt.row] = 1;
          std::vector<Real> rhs(n_ll, Real(0));
          for (Count p = 0; p < data.b.num_nonzeros(); ++p)
            {
              const Index pos = data.b.index(p) - ul_row;
              if (pos >= 0 && pos < n_ll) rhs[pos] = data.b.value(p);
            }
          std::vector<char> has_C(n_ll, 0);
          for (Count p = 0; p < data.C.num_nonzeros(); ++p)
            {
              const Index pos = data.C.row(p) - ul_row;
              if (pos >= 0 && pos < n_ll) has_C[pos] = 1;
            }
          for (Index r = 0; r < n_ll; ++r)
            if (!accounted[r] && (std::abs(rhs[r]) > eps || has_C[r]))
              { spec.ok = false; return spec; }
        }
        return spec;
      }
}  // namespace highs::bilevel::core::sd_exact

#endif  // HIGHS_BILEVEL_SD_EXACT_ROW_CCT
