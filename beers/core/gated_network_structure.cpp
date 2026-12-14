// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the gated-network structure detection (see
///         gated_network_structure.h): detect(), reachability_bounds() and the
///         two find_leader_budget_row() overloads.  The Consensus/Edge/EdgeRow
///         structs stay in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/gated_network_structure.h>

namespace beers
{
  namespace core
  {
    namespace gated_network
    {
Consensus
detect(const Highs& model, const InstanceData& data)
      {
        using Real  = double;
        using Index = int;
        using Count = int;

        Consensus S;
        const Real eps = Real(1e-9);
        const Index n_ll   = data.ll_num_primal_constraints;
        const Index ul_row = data.ul_num_primal_constraints;
        if (n_ll == 0) return S;

        // Dense LL objective (MAX convention) over primal columns.
        std::vector<Real> dl(data.num_primal_vars, Real(0));
        for (Count p = 0; p < data.dl.num_nonzeros(); ++p)
          if (data.dl.index(p) < data.num_primal_vars)
            dl[data.dl.index(p)] = data.dl.value(p);

        // Per-LL-row D and C entries and rhs (shared LL row view).
        const ::beers::util::LLRowView view =
          ::beers::util::build_ll_row_view(data);
        const auto& Dr  = view.D;
        const auto& Cr  = view.C;
        const auto& rhs = view.rhs;

        // Pass 1: edge rows  a_i - a_j - x_g <= 0.  The two negative
        // columns are told apart by the LL objective: the tail carries
        // weight (> 0) like the head, the gate carries none.
        struct EdgeRow { Index head, tail, gate; };
        std::vector<EdgeRow> edge_rows;
        std::vector<char> row_kind(n_ll, 0);  // 1 edge, 2 cap, 3 budget
        for (Index r = 0; r < n_ll; ++r)
          {
            if (!Cr[r].empty() || Dr[r].size() != 3) continue;
            if (::beers::util::hgs_constr_sense(model, ul_row + r) != ::beers::util::hgs_less_equal()) continue;
            if (std::abs(rhs[r]) > eps) continue;
            Index head = Index(-1), tail = Index(-1), gate = Index(-1);
            bool shape = true;
            for (const auto& e : Dr[r])
              {
                if (std::abs(e.second - Real(1)) <= eps &&
                    head == Index(-1) && dl[e.first] > eps)
                  head = e.first;
                else if (std::abs(e.second + Real(1)) <= eps &&
                         dl[e.first] > eps && tail == Index(-1))
                  tail = e.first;
                else if (std::abs(e.second + Real(1)) <= eps &&
                         std::abs(dl[e.first]) <= eps && gate == Index(-1))
                  gate = e.first;
                else
                  shape = false;
              }
            if (!shape || head == Index(-1) || tail == Index(-1) ||
                gate == Index(-1))
              continue;
            row_kind[r] = 1;
            edge_rows.push_back({head, tail, gate});
          }
        if (edge_rows.empty()) return S;

        // Node and gate column sets.
        std::map<Index, int> node_id;
        std::vector<char> is_gate(data.num_primal_vars, 0);
        for (const auto& er : edge_rows)
          {
            if (node_id.find(er.head) == node_id.end())
              node_id[er.head] = int(node_id.size());
            if (node_id.find(er.tail) == node_id.end())
              node_id[er.tail] = int(node_id.size());
            is_gate[er.gate] = 1;
          }
        for (const auto& kv : node_id)
          if (is_gate[kv.first]) return S;  // column both node and gate

        // Adopt isolated influence columns: positive-weight [0,1] LL
        // columns outside the edge structure whose every LL row membership
        // is cap-shaped (a + y <= 1).  They are their own zero-gate
        // components (the follower keeps them at 1 - y(v) for free);
        // discovering nodes only through edge rows would silently weaken
        // every cut by their weight.
        {
          std::vector<std::vector<Index>> col_rows(data.num_primal_vars);
          for (Index r = 0; r < n_ll; ++r)
            for (const auto& e : Dr[r])
              col_rows[e.first].push_back(r);
          for (Index c = 0; c < data.num_primal_vars; ++c)
            {
              if (node_id.count(c) || is_gate[c]) continue;
              if (dl[c] <= eps) continue;
              if (::beers::util::hgs_lb(model, c) < -eps || ::beers::util::hgs_lb(model, c) > eps ||
                  std::abs(::beers::util::hgs_ub(model, c) - Real(1)) > eps)
                continue;
              bool caps_only = true;
              for (Index r : col_rows[c])
                {
                  if (row_kind[r] != 0 || Dr[r].size() != 1 ||
                      Cr[r].size() != 1 ||
                      std::abs(Dr[r][0].second - Real(1)) > eps ||
                      std::abs(Cr[r][0].second - Real(1)) > eps ||
                      std::abs(rhs[r] - Real(1)) > eps ||
                      ::beers::util::hgs_constr_sense(model, ul_row + r) != ::beers::util::hgs_less_equal())
                    {
                      caps_only = false;
                      break;
                    }
                }
              if (caps_only)
                node_id[c] = int(node_id.size());
            }
        }

        const int n = int(node_id.size());
        S.node_col.resize(n);
        S.node_w.resize(n);
        S.node_y.assign(n, Index(-1));
        S.node_cap_row.assign(n, Index(-1));
        for (const auto& kv : node_id)
          {
            // a_v in [0,1] with positive LL weight
            if (::beers::util::hgs_lb(model, kv.first) < -eps ||
                ::beers::util::hgs_lb(model, kv.first) > eps ||
                std::abs(::beers::util::hgs_ub(model, kv.first) - Real(1)) > eps)
              return S;
            S.node_col[kv.second] = kv.first;
            S.node_w[kv.second]   = dl[kv.first];
          }
        for (Index c = 0; c < data.num_primal_vars; ++c)
          if (is_gate[c])
            {
              // gates in [0, >= 1], no LL objective weight (checked above)
              if (::beers::util::hgs_lb(model, c) < -eps || ::beers::util::hgs_lb(model, c) > eps ||
                  ::beers::util::hgs_ub(model, c) < Real(1) - eps)
                return S;
            }

        // Pass 2: classify every remaining LL row touching a node or gate
        // column; anything unmatched rejects the structure.
        Index budget_row = Index(-1);
        for (Index r = 0; r < n_ll; ++r)
          {
            if (row_kind[r] == 1) continue;
            bool touches = false;
            for (const auto& e : Dr[r])
              if (node_id.count(e.first) || is_gate[e.first])
                touches = true;
            if (!touches) continue;  // unrelated LL row: harmless
            if (::beers::util::hgs_constr_sense(model, ul_row + r) != ::beers::util::hgs_less_equal())
              return S;
            // cap row  a_v + y_p <= 1 ?
            if (Dr[r].size() == 1 && Cr[r].size() == 1 &&
                std::abs(Dr[r][0].second - Real(1)) <= eps &&
                std::abs(Cr[r][0].second - Real(1)) <= eps &&
                std::abs(rhs[r] - Real(1)) <= eps &&
                node_id.count(Dr[r][0].first))
              {
                const Index y = Cr[r][0].first;
                if (::beers::util::hgs_lb(model, y) < -eps || ::beers::util::hgs_ub(model, y) > Real(1) + eps)
                  return S;
                const int v = node_id[Dr[r][0].first];
                if (S.node_y[v] != Index(-1)) return S;  // two caps
                S.node_y[v] = y;
                S.node_cap_row[v] = r;
                row_kind[r] = 2;
                continue;
              }
            // budget row  sum of gates (+ possibly idle columns) <= LAM ?
            //
            // An IDLE column c (a non-node, non-gate follower column in
            // the row) is accepted only if it is dominated by c = 0:
            // lb(c) = 0, dl(c) <= 0 (MAX convention: never attractive) and
            // the budget row is its only LL row.  The strategy-value cuts
            // and the other consumers assume that every one of the
            // floor(LAM) units is available to gates; an idle column with
            // lb > 0, a positive weight or a further LL row (one that can
            // force it up, e.g. through a leader column) can take budget
            // units away from the gates at a follower optimum, and the cut
            // then removes bilevel-feasible points (issue #181; ctests
            // beers_synth_gatebud_*).  Under the three conditions, setting
            // c = 0 in any follower point keeps it feasible (c sits in no
            // other LL row, and lowering it only frees budget) and does
            // not lower the follower objective, so the shield point of
            // every region packing of cost <= floor(LAM) is feasible with
            // c = 0 and the minorant argument (docs/sd_capacity_bound.md)
            // holds.  UL rows containing c do not matter: the minorant
            // uses only follower optimality, and every bilevel-feasible
            // point carries a follower-optimal response.
            if (Cr[r].empty() && rhs[r] > Real(1) - eps &&
                budget_row == Index(-1))
              {
                std::vector<int> ll_rows_of_col;  // only for idle columns
                bool unit = true;
                for (const auto& e : Dr[r])
                  {
                    if (std::abs(e.second - Real(1)) > eps) unit = false;
                    if (node_id.count(e.first)) unit = false;
                    if (!unit || is_gate[e.first]) continue;
                    const Index c = e.first;
                    if (std::abs(::beers::util::hgs_lb(model, c)) > eps ||
                        dl[c] > eps)
                      {
                        unit = false;
                        continue;
                      }
                    if (ll_rows_of_col.empty())
                      {
                        ll_rows_of_col.assign(data.num_primal_vars, 0);
                        for (Index q = 0; q < n_ll; ++q)
                          for (const auto& f : Dr[q])
                            ++ll_rows_of_col[f.first];
                      }
                    if (ll_rows_of_col[c] != 1) unit = false;
                  }
                if (unit)
                  {
                    budget_row = r;
                    row_kind[r] = 3;
                    continue;
                  }
              }
            return S;
          }
        if (budget_row == Index(-1)) return S;
        // every gate must be priced by the budget row
        {
          std::vector<char> in_budget(data.num_primal_vars, 0);
          for (const auto& e : Dr[budget_row]) in_budget[e.first] = 1;
          for (Index c = 0; c < data.num_primal_vars; ++c)
            if (is_gate[c] && !in_budget[c]) return S;
        }
        S.budget = int(std::min(Real(64), std::floor(rhs[budget_row] + eps)));
        S.budget_row = budget_row;

        // Undirected support edges; one row per direction at most.
        std::map<std::pair<int, int>, int> edge_of;
        for (const auto& er : edge_rows)
          {
            const int h = node_id[er.head], t = node_id[er.tail];
            if (h == t) return S;
            const auto key = std::make_pair(std::min(h, t), std::max(h, t));
            auto it = edge_of.find(key);
            if (it == edge_of.end())
              {
                edge_of[key] = int(S.edges.size());
                Consensus::Edge e;
                e.u = key.first;
                e.v = key.second;
                S.edges.push_back(e);
                it = edge_of.find(key);
              }
            auto& e = S.edges[it->second];
            if (h == e.u)
              {
                if (e.into_u) return S;  // duplicate direction
                e.into_u = true;
              }
            else
              {
                if (e.into_v) return S;
                e.into_v = true;
              }
          }

        // Components and per-component acyclicity.
        S.adj.assign(n, {});
        for (int i = 0; i < int(S.edges.size()); ++i)
          {
            S.adj[S.edges[i].u].push_back({S.edges[i].v, i});
            S.adj[S.edges[i].v].push_back({S.edges[i].u, i});
          }
        S.comp.assign(n, -1);
        std::vector<int> comp_nodes, comp_edges;
        for (int s = 0; s < n; ++s)
          {
            if (S.comp[s] != -1) continue;
            const int c = S.num_comps++;
            comp_nodes.push_back(0);
            comp_edges.push_back(0);
            std::vector<int> stack{s};
            S.comp[s] = c;
            while (!stack.empty())
              {
                const int u = stack.back();
                stack.pop_back();
                ++comp_nodes[c];
                comp_edges[c] += int(S.adj[u].size());
                for (const auto& nb : S.adj[u])
                  if (S.comp[nb.first] == -1)
                    {
                      S.comp[nb.first] = c;
                      stack.push_back(nb.first);
                    }
              }
          }
        S.comp_is_tree.resize(S.num_comps);
        for (int c = 0; c < S.num_comps; ++c)
          S.comp_is_tree[c] = (comp_edges[c] / 2 == comp_nodes[c] - 1);

        S.ok = true;
        return S;
      }

std::vector<double>
reachability_bounds(const Consensus& S)
      {
        const int n = int(S.node_col.size());
        std::vector<double> M(n, 0.0);
        for (int s = 0; s < n; ++s)
          {
            std::vector<char> seen(n, 0);
            std::vector<int> stack{s};
            seen[s] = 1;
            double weight = 0.0;
            while (!stack.empty())
              {
                const int u = stack.back();
                stack.pop_back();
                weight += (u < int(S.node_w.size())) ? S.node_w[u] : 1.0;
                for (const auto& nb : S.adj[u])
                  {
                    const int w = nb.first;
                    if (seen[w]) continue;
                    const Consensus::Edge& e = S.edges[nb.second];
                    // Directed arc tail -> head: into_u true means the head
                    // is e.u (arc e.v -> e.u); into_v true means the head is
                    // e.v (arc e.u -> e.v). Traverse u -> w only if an arc
                    // points INTO w.
                    const bool arc_into_w = (w == e.u) ? e.into_u : e.into_v;
                    if (!arc_into_w) continue;
                    seen[w] = 1;
                    stack.push_back(w);
                  }
              }
            M[s] = weight;  // includes v's own weight
          }
        return M;
      }

double
find_leader_budget_row(const InstanceData& data, const std::set<int>& want)
      {
        using Real  = double;
        using Index = int;

        if (want.empty()) return Real(-1);

        std::vector<std::vector<std::pair<Index, Real>>> A_rows(
            data.ul_num_primal_constraints);
        for (int p = 0; p < data.A.num_nonzeros(); ++p)
          A_rows[data.A.row(p)].push_back({data.A.col(p), data.A.value(p)});
        std::vector<Real> a_rhs(data.ul_num_primal_constraints, Real(0));
        for (int p = 0; p < data.a.num_nonzeros(); ++p)
          if (data.a.index(p) < data.ul_num_primal_constraints)
            a_rhs[data.a.index(p)] = data.a.value(p);

        const Real eps = Real(1e-9);
        for (Index r = 0; r < data.ul_num_primal_constraints; ++r)
          {
            if (A_rows[r].empty()) continue;
            if (data.constraint_sense[r] != ::beers::util::hgs_greater_equal())
              continue;
            if (A_rows[r].size() != want.size()) continue;
            std::set<Index> cols;
            bool unit = true;
            for (const auto& e : A_rows[r])
              {
                if (std::abs(e.second + Real(1)) > eps) { unit = false; break; }
                cols.insert(e.first);
              }
            if (!unit || cols != want) continue;
            return -a_rhs[r];
          }
        return Real(-1);
      }

double
find_leader_budget_row(const InstanceData& data, const Consensus& S)
      {
        std::set<int> want;
        for (int v = 0; v < (int) S.node_y.size(); ++v)
          if (S.node_cap_row[v] >= 0 && S.node_y[v] >= 0) want.insert(S.node_y[v]);
        return find_leader_budget_row(data, want);
      }

    } // namespace gated_network
  } // namespace core
} // namespace beers
