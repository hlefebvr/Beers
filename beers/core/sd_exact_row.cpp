// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the exact strong-duality row helpers (see
///         sd_exact_row.h): the linking-binarity sources, the network facts,
///         leader_binarization_certified and
///         gated_network_covers_lower_level.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/sd_exact_row.h>

namespace beers::core::sd_exact
{
bool
leader_binarization_certified(const Highs& model,
                                    const InstanceData& data,
                                    const gated_network::Consensus& S)
      {
        if (!S.ok) return false;
        const Real eps = Real(1e-9);

        // Coverage: the certificate must speak for every linking column,
        // since the implied source answers for all of them. A linking var that is no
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
            if (std::abs(::beers::util::hgs_lb(model, y)) > eps)
              return false;
            if (std::abs(::beers::util::hgs_ub(model, y) - Real(1)) > eps)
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

bool
gated_network_covers_lower_level(const InstanceData& data,
                                 const gated_network::Consensus& S)
      {
        if (!S.ok) return false;
        const Real eps = Real(1e-9);
        // gated_network::detect() accepts instances with LL rows it never
        // classified ("unrelated LL row: harmless").  The dual bounds of
        // the fingerprint are proven for the network alone: every
        // objective-carrying follower column must be a node column, and
        // every LL row that is neither the budget row nor a capacity row
        // must have rhs 0 AND no leader coupling, which is exactly what the
        // edge rows are.
        //
        // Which consumer needs which leg (docs/sd_capacity_bound.md):
        //   * no leader entry in a follower row outside the network: the
        //     implied binarity (linking_binarity).  Such a row makes follower
        //     feasibility depend on the leader point, and the vertex argument
        //     is lost (ctest beers_synth_sdcover_llrow_*).  The capacity
        //     proof uses it too: in step (iv) it keeps the rhs of those rows
        //     at 0 for every leader point, and in (C2) it keeps leader
        //     columns out of the strong-duality row.
        //   * objective only on node columns, and rhs 0: the capacity
        //     step (iv) (publish_capbound_links).  The rows outside the
        //     network form a separate block whose optimal dual value must
        //     be its primal value 0: rhs 0 makes its dual objective term
        //     vanish, and no objective outside the node columns makes its
        //     primal value 0.  The implied binarity does not need these two
        //     legs (the follower value stays concave in the leader, and a
        //     row without leader entry does not move with it); it takes
        //     them because the predicate is shared, which only refuses more.
        std::vector<Real> dl(data.num_primal_vars, Real(0));
        for (Count p = 0; p < data.dl.num_nonzeros(); ++p)
          if (data.dl.index(p) < data.num_primal_vars)
            dl[data.dl.index(p)] = data.dl.value(p);
        std::vector<char> covered(data.num_primal_vars, 0);
        for (Index c : S.node_col) covered[c] = 1;
        for (Index c = 0; c < data.num_primal_vars; ++c)
          if (std::abs(dl[c]) > eps && !covered[c]) return false;

        const Index ul_row = data.ul_num_primal_constraints;
        const Index n_ll   = data.ll_num_primal_constraints;
        std::vector<char> accounted(n_ll, 0);
        if (S.budget_row >= 0) accounted[S.budget_row] = 1;
        for (const int r : S.node_cap_row)
          if (r >= 0) accounted[r] = 1;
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
            return false;
        return true;
      }

NetworkFacts
network_facts(const InstanceData& data, const gated_network::Consensus& S)
      {
        NetworkFacts net;
        net.fingerprint = S.ok;
        net.covers_lower_level = gated_network_covers_lower_level(data, S);
        const auto zs = data.zero_sum_interdiction_certificate();
        net.zero_sum = zs.ok;
        net.zero_sum_ratio = double(zs.ratio);
        return net;
      }

LinkingBinarity
linking_binarity(const Highs& model, const InstanceData& data,
                 const gated_network::Consensus& S, const NetworkFacts& net)
      {
        LinkingBinarity out;
        const std::size_t n = data.linking_vars_idxs.size();
        out.is_binary.assign(n, 0);
        out.declare_binary.assign(n, 0);
        // Declared, per column.
        bool all_declared = n > 0;
        for (std::size_t k = 0; k < n; ++k)
          {
            const Index j = data.linking_vars_idxs[k];
            const bool declared =
              ::beers::util::hgs_vtype(model, j) !=
                ::beers::util::hgs_continuous() &&
              ::beers::util::hgs_lb(model, j) >= Real(0) &&
              ::beers::util::hgs_ub(model, j) <= Real(1);
            out.is_binary[k] = declared;
            all_declared = all_declared && declared;
          }
        out.label = "declared-binary";
        if (all_declared || n == 0) return out;
        // Implied, for the whole block or not at all.
        if (net.zero_sum && net.covers_lower_level &&
            leader_binarization_certified(model, data, S))
          {
            for (std::size_t k = 0; k < n; ++k)
              {
                out.declare_binary[k] = !out.is_binary[k];
                out.is_binary[k] = 1;
              }
            out.label = "implied-binary";
          }
        return out;
      }

}  // namespace beers::core::sd_exact
