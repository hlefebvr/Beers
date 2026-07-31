// -----------------------------------------------------------------------------
/// @file
/// @brief  Structural fingerprint for the "gated network" bilevel shape (the
///         KNP tree-*/rndgraph* family): follower "influence" columns a_v
///         tied together by directed gate rows, cap rows against a leader
///         column, and a single follower-side cardinality budget row.
///
///         Extracted out of strategy_cuts.hpp (which now only holds the
///         tree-DP cut-SEPARATION logic that consumes this fingerprint) so
///         it can be reused as a general-purpose detector: HBS_SD_CUT/
///         HBS_BRANCH_LINKING_FIRST/HBS_SD_EXACT all need this same
///         structural information but have nothing to do with strategy
///         cuts specifically. Named for the STRUCTURE it detects (a gated
///         network), not for any one benchmark family's instance names.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_GATED_NETWORK_STRUCTURE_CCT
#define HIGHS_BILEVEL_GATED_NETWORK_STRUCTURE_CCT 1

#include <cmath>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/highs_model_ops.hpp>

namespace highs::bilevel
{
  namespace core
  {
    namespace gated_network
    {
      using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;
      // -----------------------------------------------------------------
      // Detected structure.  The lower level owns "influence" columns a_v
      // (weight w_v > 0 in the MAX-convention LL objective) and "gate"
      // columns x (weight 0), tied together by
      //   edge rows    a_i - a_j - x_g <= 0          (C-empty, rhs 0)
      //   cap rows     a_v + y_p <= 1                (y_p a leader column)
      //   budget row   sum of gates <= LAM           (single, all coeffs 1)
      // with a_v in [0,1], gates in [0,>=1], y_p in [0,1].  Every LL row
      // touching an a- or gate column must be one of the three shapes; the
      // undirected support graph of the edge rows must be a forest for
      // gated subtree regions (whole components need no gate and are used
      // on cyclic components too).
      //
      // Why the HPR bound is weak here: all rows only UPPER-bound a, so
      // the relaxation plays an LL-suboptimal a (typically 0).  Lower-level
      // optimality yields linear minorants of the follower value function:
      // the follower can always shield a region R whose entering edge rows
      // are covered by gates (a one-boundary-edge subtree costs one unit
      // gate at the head of its entering row; a whole component costs
      // none), which keeps a_v >= 1 - y(R) on R feasible.  Hence for
      // disjoint regions R_i with total gate cost <= floor(LAM), at EVERY
      // bilevel-feasible point
      //   sum_v w_v a_v  >=  sum_i W(R_i) (1 - sum_{v in R_i} y_{p(v)}),
      // W(R) = sum_{v in R} w_v.  (Constructive feasibility of the shield
      // point a = 1 - y(R_i) on R_i, 0 elsewhere, x = gates; uses
      // y_p <= 1.  Other LL columns keep their actual values -- no matched
      // row mixes them with a/gate columns.)
      // -----------------------------------------------------------------
      struct Consensus
      {
        using Real  = double;
        using Index = int;

        struct Edge
        {
          int  u, v;          // node ids (undirected support edge)
          bool into_u = false; // an edge row with head u, tail v exists
          bool into_v = false;
        };

        bool  ok     = false;
        int   budget = 0;                 // floor(gate budget rhs)
        Index budget_row = Index(-1);     // LL row index (local, 0-based) of the budget row
        std::vector<Index> node_col;      // model column of a_v
        std::vector<Real>  node_w;        // LL objective weight w_v > 0
        std::vector<Index> node_y;        // leader cap partner, -1 if none
        std::vector<Index> node_cap_row;  // LL row index of the cap row, -1 if none
        std::vector<Edge>  edges;
        std::vector<std::vector<std::pair<int, int>>> adj; // (nbr, edge id)
        std::vector<int>   comp;          // component id per node
        std::vector<char>  comp_is_tree;  // per component
        int num_comps = 0;
      };

      // Strict structural detection; on any mismatch returns ok = false.
      // Bounds and senses are read from `model`, which must contain the
      // primal rows/columns with the instance-data indexing (the HPR).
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

        // Dense LL objective (MAX convention) over primal columns.
        std::vector<Real> dl(data.num_primal_vars, Real(0));
        for (Count p = 0; p < data.dl.num_nonzeros(); ++p)
          if (data.dl.index(p) < data.num_primal_vars)
            dl[data.dl.index(p)] = data.dl.value(p);

        // Per-LL-row D and C entries and rhs.
        std::vector<std::vector<std::pair<Index, Real>>> Dr(n_ll), Cr(n_ll);
        for (Count p = 0; p < data.D.num_nonzeros(); ++p)
          Dr[data.D.row(p) - ul_row].push_back({data.D.col(p),
                                                data.D.value(p)});
        for (Count p = 0; p < data.C.num_nonzeros(); ++p)
          Cr[data.C.row(p) - ul_row].push_back({data.C.col(p),
                                                data.C.value(p)});
        std::vector<Real> rhs(n_ll, Real(0));
        for (Count p = 0; p < data.b.num_nonzeros(); ++p)
          {
            const Index pos = data.b.index(p) - ul_row;
            if (pos < n_ll) rhs[pos] = data.b.value(p);
          }

        // Pass 1: edge rows  a_i - a_j - x_g <= 0.  The two negative
        // columns are told apart by the LL objective: the tail carries
        // weight (> 0) like the head, the gate carries none.
        struct EdgeRow { Index head, tail, gate; };
        std::vector<EdgeRow> edge_rows;
        std::vector<char> row_kind(n_ll, 0);  // 1 edge, 2 cap, 3 budget
        for (Index r = 0; r < n_ll; ++r)
          {
            if (!Cr[r].empty() || Dr[r].size() != 3) continue;
            if (::highs::bilevel::util::hgs_constr_sense(model, ul_row + r) != ::highs::bilevel::util::hgs_less_equal()) continue;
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
              if (::highs::bilevel::util::hgs_lb(model, c) < -eps || ::highs::bilevel::util::hgs_lb(model, c) > eps ||
                  std::abs(::highs::bilevel::util::hgs_ub(model, c) - Real(1)) > eps)
                continue;
              bool caps_only = true;
              for (Index r : col_rows[c])
                {
                  if (row_kind[r] != 0 || Dr[r].size() != 1 ||
                      Cr[r].size() != 1 ||
                      std::abs(Dr[r][0].second - Real(1)) > eps ||
                      std::abs(Cr[r][0].second - Real(1)) > eps ||
                      std::abs(rhs[r] - Real(1)) > eps ||
                      ::highs::bilevel::util::hgs_constr_sense(model, ul_row + r) != ::highs::bilevel::util::hgs_less_equal())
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
            if (::highs::bilevel::util::hgs_lb(model, kv.first) < -eps ||
                ::highs::bilevel::util::hgs_lb(model, kv.first) > eps ||
                std::abs(::highs::bilevel::util::hgs_ub(model, kv.first) - Real(1)) > eps)
              return S;
            S.node_col[kv.second] = kv.first;
            S.node_w[kv.second]   = dl[kv.first];
          }
        for (Index c = 0; c < data.num_primal_vars; ++c)
          if (is_gate[c])
            {
              // gates in [0, >= 1], no LL objective weight (checked above)
              if (::highs::bilevel::util::hgs_lb(model, c) < -eps || ::highs::bilevel::util::hgs_lb(model, c) > eps ||
                  ::highs::bilevel::util::hgs_ub(model, c) < Real(1) - eps)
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
            if (::highs::bilevel::util::hgs_constr_sense(model, ul_row + r) != ::highs::bilevel::util::hgs_less_equal())
              return S;
            // cap row  a_v + y_p <= 1 ?
            if (Dr[r].size() == 1 && Cr[r].size() == 1 &&
                std::abs(Dr[r][0].second - Real(1)) <= eps &&
                std::abs(Cr[r][0].second - Real(1)) <= eps &&
                std::abs(rhs[r] - Real(1)) <= eps &&
                node_id.count(Dr[r][0].first))
              {
                const Index y = Cr[r][0].first;
                if (::highs::bilevel::util::hgs_lb(model, y) < -eps || ::highs::bilevel::util::hgs_ub(model, y) > Real(1) + eps)
                  return S;
                const int v = node_id[Dr[r][0].first];
                if (S.node_y[v] != Index(-1)) return S;  // two caps
                S.node_y[v] = y;
                S.node_cap_row[v] = r;
                row_kind[r] = 2;
                continue;
              }
            // budget row  sum of gates (+ possibly idle columns) <= LAM ?
            if (Cr[r].empty() && rhs[r] > Real(1) - eps)
              {
                bool unit = true;
                for (const auto& e : Dr[r])
                  {
                    if (std::abs(e.second - Real(1)) > eps) unit = false;
                    if (node_id.count(e.first)) unit = false;
                  }
                if (unit && budget_row == Index(-1))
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
        if (S.budget < 0) return S;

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

      // -----------------------------------------------------------------
      // Analytic dual bound for the cap-row multiplier h_v (lambda of the
      // row a_v + y_p <= 1): M_v = W(R(v)) = sum of the OBJECTIVE WEIGHTS
      // over R(v), the forward-reachable set of v (including v) over the
      // DIRECTED arc graph induced by the edge rows (a_head <= a_tail +
      // x_gate, i.e. the directed arc runs tail -> head).
      //
      // WEIGHTS, NOT A COUNT. The domination argument below charges the
      // OBJECTIVE loss sum_{w in R(v)} w_w, and detect() accepts any
      // dl[c] > eps as a node weight (there is no w == 1 check). Returning
      // a plain |R(v)| therefore UNDER-estimates M_v on any instance
      // carrying a weight above 1, and an under-estimated M_v silently cuts
      // off bilevel-feasible points through the McCormick row in
      // add_exact_sd_row(). Every inter-fire instance shipped today has
      // w == 1, which is why a count happened to be correct; that is a
      // property of the current benchmark set, not of the derivation.
      //
      // Validity: h_v <= M corresponds to a primal elastic s_v >= 0 on the
      // relaxed cap row a_v <= 1 - y_v + s_v with an M*s_v penalty in a
      // dualized objective. Any solution with s_v > 0 is weakly dominated by
      // setting s_v = 0 and instead reducing every a_w with w in R(v) by
      // min(a_w, s_v): each such w only ever upper-bounds itself via edges
      // whose tail is reachable from v (that is what "reachable" means
      // here), so shrinking a_v (and everything it feeds forward into) by
      // s_v never violates an edge row a_w <= a_{tail(w)} + x_gate for
      // tail(w) in R(v), and cap/budget rows only upper-bound a_w, never
      // require it to be large. The reduction touches exactly R(v), so the
      // penalty is dominated by M_v = W(R(v)) (worst case every reachable
      // node loses a full unit of its own weight) -- hence M_v = W(R(v)) is
      // a valid upper bound on h_v at SOME optimal dual solution, for every
      // y in the tree.
      // -----------------------------------------------------------------
      inline std::vector<double>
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

      // -----------------------------------------------------------------
      // Locate the leader's own "budget" (cardinality) row sum y <= Phi in
      // the UL block (data.A/data.a) whose column set is exactly `want`:
      // sense >= (UL rows are canonically stored as Ax+By>=a, so the
      // original "<=" row is normalized to unit-magnitude NEGATIVE
      // coefficients and rhs = -Phi -- see instance_data.hpp:44-48). This is
      // the brief's Section 0 {0<=y<=1, sum y<=Phi} budget polytope -- a UL
      // constraint, disjoint from any LL-side "follower budget row"
      // (Consensus::budget_row) a particular structural detector may also
      // find. Returns Phi >= 0 on success, -1 if no matching row exists
      // (callers must refuse rather than guess).
      // -----------------------------------------------------------------
      inline double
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
            if (data.constraint_sense[r] != ::highs::bilevel::util::hgs_greater_equal())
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

      // Convenience overload for gated_network::Consensus: builds `want`
      // from the cap-row-carrying nodes' leader partners (S.node_y) and
      // delegates. Used by KktReformulation::leader_binarization_certified()
      // for the "Phi <= n" guard (Consensus::budget is NOT Phi -- that is
      // the FOLLOWER's own budget row, an unrelated quantity) and by
      // check/bilevel/TestSdBound.cpp's brute-force-adjacent sampling.
      inline double
      find_leader_budget_row(const InstanceData& data, const Consensus& S)
      {
        std::set<int> want;
        for (int v = 0; v < (int) S.node_y.size(); ++v)
          if (S.node_cap_row[v] >= 0 && S.node_y[v] >= 0) want.insert(S.node_y[v]);
        return find_leader_budget_row(data, want);
      }

    }  // namespace gated_network
  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_GATED_NETWORK_STRUCTURE_CCT
