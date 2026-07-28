// -----------------------------------------------------------------------------
/// @file
/// @brief  Strategy-value root cuts for consensus-interdiction structure
///         (KNP tree-* family): linear minorants of the follower value
///         function, separated by exact tree DP -- no LPs.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_STRATEGY_CUTS_CCT
#define HIGHS_BILEVEL_STRATEGY_CUTS_CCT 1

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/highs_model_ops.hpp>

namespace highs::bilevel
{
  namespace core
  {
    namespace strategy_cuts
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
      // row a_v + y_p <= 1): M_v = |R(v)|, R(v) = the forward-reachable set
      // of v (including v) over the DIRECTED arc graph induced by the edge
      // rows (a_head <= a_tail + x_gate, i.e. the directed arc runs
      // tail -> head).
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
      // penalty is dominated by M_v = |R(v)| (worst case every reachable
      // node loses a full unit) -- hence M_v = |R(v)| is a valid upper bound
      // on h_v at SOME optimal dual solution, for every y in the tree.
      // -----------------------------------------------------------------
      inline std::vector<int>
      analytic_interfire_bounds(const Consensus& S)
      {
        const int n = int(S.node_col.size());
        std::vector<int> M(n, 0);
        for (int s = 0; s < n; ++s)
          {
            std::vector<char> seen(n, 0);
            std::vector<int> stack{s};
            seen[s] = 1;
            int count = 0;
            while (!stack.empty())
              {
                const int u = stack.back();
                stack.pop_back();
                ++count;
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
            M[s] = count;  // includes v itself
          }
        return M;
      }

      // -----------------------------------------------------------------
      // Locate the single leader "budget" (cardinality) row sum y <= Phi in
      // the UL block (data.A/data.a): sense >= (UL rows are canonically
      // stored as Ax+By>=a, so the original "<=" row is normalized to
      // unit-magnitude NEGATIVE coefficients and rhs = -Phi -- see
      // instance_data.hpp:44-48), and its column set EXACTLY the distinct
      // leader columns used as cap partners in the detected structure
      // (S.node_y). This is the brief's Section 0 {0<=y<=1, sum y<=Phi}
      // budget polytope -- a UL constraint, disjoint from the LL "follower
      // budget row" (Consensus::budget_row, dual = p) detect() already
      // finds. Returns Phi >= 0 on success, -1 if no matching row exists
      // (callers must refuse rather than guess). Note: add_exact_sd_row()
      // does NOT need this -- the leader's own budget row is already part
      // of model_ via the existing HPR, so the exact SD row only needs the
      // follower's OWN budget (Consensus::budget_row/Lambda). Used by
      // KktReformulation::leader_binarization_certified() for the actual
      // "Phi <= n" guard (Consensus::budget is NOT Phi -- see that
      // function's comment) and by check/bilevel/TestSdBound.cpp's
      // brute-force-adjacent sampling to know how many leader vars can be
      // set to 1.
      // -----------------------------------------------------------------
      inline double
      find_leader_budget_row(const InstanceData& data, const Consensus& S)
      {
        using Real  = double;
        using Index = int;

        std::set<Index> want;
        for (Index v = 0; v < (Index) S.node_y.size(); ++v)
          if (S.node_cap_row[v] >= 0 && S.node_y[v] >= 0) want.insert(S.node_y[v]);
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

      // -----------------------------------------------------------------
      // Exact separation: best disjoint region packing within the gate
      // budget, against the current leader point (yhat per node = value of
      // its cap partner).  Tree DP per component (branch = subtree below a
      // vertex; its cost is 1 if an edge row enters it from its parent,
      // else 0; the root branch = whole component at cost 0), then a
      // knapsack across components.  Cyclic components contribute only the
      // whole-component region.
      // -----------------------------------------------------------------
      inline std::pair<double, std::vector<std::vector<int>>>
      separate(const Consensus& S, const std::vector<double>& yhat)
      {
        using Real = double;
        struct Cell
        {
          Real val = Real(0);
          std::vector<std::vector<int>> regs;
        };
        const int n = int(S.node_col.size());
        const int B = S.budget;
        auto knap_combine = [B](std::vector<Cell>& cur,
                                const std::vector<Cell>& add)
        {
          std::vector<Cell> nxt(B + 1);
          for (int j = 0; j <= B; ++j)
            for (int jc = 0; jc <= j; ++jc)
              {
                const Real v = cur[j - jc].val + add[jc].val;
                if (v > nxt[j].val + Real(1e-12))
                  {
                    nxt[j].val  = v;
                    nxt[j].regs = cur[j - jc].regs;
                    nxt[j].regs.insert(nxt[j].regs.end(),
                                       add[jc].regs.begin(),
                                       add[jc].regs.end());
                  }
              }
          cur = std::move(nxt);
        };

        std::vector<std::vector<int>> comp_members(S.num_comps);
        for (int v = 0; v < n; ++v)
          comp_members[S.comp[v]].push_back(v);

        std::vector<Cell> total(B + 1);
        for (int c = 0; c < S.num_comps; ++c)
          {
            const auto& members = comp_members[c];
            std::vector<Cell> best(B + 1);
            Real w_comp = Real(0), y_comp = Real(0), wsum = Real(0);
            for (int v : members)
              {
                wsum   += S.node_w[v];
                y_comp += yhat[v];
              }
            w_comp = wsum * (Real(1) - y_comp);
            if (S.comp_is_tree[c] && members.size() > 1)
              {
                // rooted orientation
                const int root = members[0];
                std::vector<int> order{root}, parent(n, -1), pedge(n, -1);
                std::vector<char> seen(n, 0);
                seen[root] = 1;
                for (std::size_t q = 0; q < order.size(); ++q)
                  {
                    const int u = order[q];
                    for (const auto& nb : S.adj[u])
                      if (!seen[nb.first])
                        {
                          seen[nb.first]  = 1;
                          parent[nb.first] = u;
                          pedge[nb.first]  = nb.second;
                          order.push_back(nb.first);
                        }
                  }
                std::vector<std::vector<Cell>> h(n);
                std::vector<Real> wsub(n), ysub(n);
                std::vector<std::vector<int>> sub(n);
                for (auto it = order.rbegin(); it != order.rend(); ++it)
                  {
                    const int u = *it;
                    wsub[u] = S.node_w[u];
                    ysub[u] = yhat[u];
                    sub[u]  = {u};
                    std::vector<Cell> cur(B + 1);
                    for (const auto& nb : S.adj[u])
                      if (parent[nb.first] == u)
                        {
                          const int ch = nb.first;
                          wsub[u] += wsub[ch];
                          ysub[u] += ysub[ch];
                          sub[u].insert(sub[u].end(), sub[ch].begin(),
                                        sub[ch].end());
                          knap_combine(cur, h[ch]);
                          h[ch].clear();
                        }
                    // branch option: shield subtree(u); entering row from
                    // the parent side costs one gate if present
                    int cost = 0;
                    if (parent[u] != -1)
                      {
                        const auto& e = S.edges[pedge[u]];
                        const bool enters = (e.u == u) ? e.into_u : e.into_v;
                        cost = enters ? 1 : 0;
                      }
                    const Real bval = wsub[u] * (Real(1) - ysub[u]);
                    for (int j = cost; j <= B; ++j)
                      if (bval > cur[j].val + Real(1e-12))
                        {
                          cur[j].val  = bval;
                          cur[j].regs = {sub[u]};
                        }
                    h[u] = std::move(cur);
                  }
                best = std::move(h[root]);
              }
            else if (w_comp > Real(1e-12))
              for (int j = 0; j <= B; ++j)
                {
                  best[j].val  = w_comp;
                  best[j].regs = {members};
                }
            knap_combine(total, best);
          }
        return {total[B].val, total[B].regs};
      }

      // -----------------------------------------------------------------
      // Diagnostic: maximum violation of the strategy-value cut family at a
      // given full solution `sol` (indexed over the primal columns).  Runs the
      // exact separator against the point and returns best_minorant - current,
      // i.e. > 0 iff some family cut is violated there (so re-separating at
      // that point would tighten).  `structured` reports whether the family
      // applies to the instance at all.
      // -----------------------------------------------------------------
      inline double
      family_cut_violation(Highs& model,
                           const InstanceData& data,
                           const std::vector<double>& sol,
                           bool& structured)
      {
        using Real  = double;
        using Index = int;
        auto S = detect(model, data);
        structured = S.ok;
        if (!S.ok) return Real(0);
        const int n = int(S.node_col.size());
        std::vector<Real> yhat(n, Real(0));
        Real cur = Real(0);
        for (int v = 0; v < n; ++v)
          {
            if (S.node_y[v] != Index(-1) &&
                Index(sol.size()) > S.node_y[v])
              yhat[v] = sol[S.node_y[v]];
            if (Index(sol.size()) > S.node_col[v])
              cur += S.node_w[v] * sol[S.node_col[v]];
          }
        const auto sep = separate(S, yhat);
        return sep.first - cur;
      }

      // -----------------------------------------------------------------
      // Graph-general separation for CYCLIC components.  The tree DP only
      // yields the whole-component region on a cyclic component (a sub-
      // region's boundary is a multi-edge cut, not a single edge, so the
      // knapsack cannot cost it).  Here we ENUMERATE, per cyclic component,
      // every region with entering-cut <= gate budget and score each by the
      // exact minorant W(R)(1 - sum_{v in R} yhat_v).
      //
      // Only SMALL regions (|R| <= 3) or NEAR-WHOLE regions (exclude <= 3)
      // can have entering-cut <= budget (measured: mid-size needs a large
      // multi-edge cut), so brute size-<=3 included AND excluded subsets --
      // O(N^3), non-connected allowed -- cover the entire cut<=budget set.
      // Each region gives an INDEPENDENTLY valid minorant (shielding R is one
      // feasible follower strategy costing cut(R) <= budget gates), so the
      // Kelley loop adds every violated one (order-independent closure).
      // This replaces a per-round HiGHS MIP whose cost was fixed per-run()
      // overhead, not search; the enumerated closure is deterministic and
      // dominates the MIP's greedy bound (it also covers non-connected regions
      // the MIP found but a connected-only enumeration would miss).
      // -----------------------------------------------------------------
      inline std::vector<std::vector<int>>
      build_cyclic_candidates(const Consensus& S)
      {
        std::vector<std::vector<int>> cands;
        const int n = int(S.node_col.size());
        const int B = S.budget;
        std::vector<std::pair<int, int>> de;   // (tail, head): edge enters head
        for (const auto& e : S.edges)
          {
            if (e.into_u) de.push_back({e.v, e.u});
            if (e.into_v) de.push_back({e.u, e.v});
          }
        std::vector<char> inR(n, 0);
        for (int c = 0; c < S.num_comps; ++c)
          {
            if (S.comp_is_tree[c]) continue;
            std::vector<int> nd;
            for (int v = 0; v < n; ++v)
              if (S.comp[v] == c) nd.push_back(v);
            const int N = int(nd.size());
            if (N <= 1) continue;
            std::vector<std::pair<int, int>> cde;   // edges of this component
            for (const auto& e : de)
              if (S.comp[e.first] == c) cde.push_back(e);
            auto cut_in = [&](const std::vector<int>& R) -> int
            {
              for (int v : R) inR[v] = 1;
              int k = 0;
              for (const auto& e : cde)
                if (inR[e.second] && !inR[e.first]) ++k;
              for (int v : R) inR[v] = 0;
              return k;
            };
            auto add_if = [&](std::vector<int> R)
            {
              if (R.empty() || int(R.size()) == N) return;
              if (cut_in(R) <= B) cands.push_back(std::move(R));
            };
            // included subsets of size 1,2,3 (non-connected allowed)
            for (int i = 0; i < N; ++i)
              {
                add_if({nd[i]});
                for (int j = i + 1; j < N; ++j)
                  {
                    add_if({nd[i], nd[j]});
                    for (int k = j + 1; k < N; ++k)
                      add_if({nd[i], nd[j], nd[k]});
                  }
              }
            // excluded subsets of size 1,2,3  ->  R = component \ S
            std::vector<char> inS(n, 0);
            auto excl = [&](std::initializer_list<int> Sset)
            {
              for (int v : Sset) inS[v] = 1;
              std::vector<int> R; R.reserve(N);
              for (int v : nd) if (!inS[v]) R.push_back(v);
              for (int v : Sset) inS[v] = 0;
              add_if(std::move(R));
            };
            for (int i = 0; i < N; ++i)
              {
                excl({nd[i]});
                for (int j = i + 1; j < N; ++j)
                  {
                    excl({nd[i], nd[j]});
                    for (int k = j + 1; k < N; ++k)
                      excl({nd[i], nd[j], nd[k]});
                  }
              }
          }
        return cands;
      }

      // -----------------------------------------------------------------
      // Kelley root closure.  `kel` is a fresh HPR LP (integrality
      // relaxed, presolve off) used to equilibrate the cut family;
      // every separated cut is also added to `target` (the B&B model).
      // Returns the number of cuts added.
      // -----------------------------------------------------------------
      inline int
      add_root_cuts(Highs& target, Highs& kel,
                    const InstanceData& data,
                    double time_cap)
      {
        using Real  = double;
        using Index = int;
        using Count = int;
        using SparseVector = highs::bilevel::util::SparseVector<double, int, int>;

        const auto t0 = std::chrono::steady_clock::now();
        auto S = detect(kel, data);
        if (!S.ok) return Count(0);
        const int n = int(S.node_col.size());
        int n_tree = 0;
        for (int c = 0; c < S.num_comps; ++c)
          if (S.comp_is_tree[c]) ++n_tree;
        std::cout << "[strat-cuts] consensus structure: " << n << " nodes, "
                  << S.edges.size() << " edges, " << S.num_comps
                  << " components (" << n_tree << " trees), gate budget "
                  << S.budget << "\n";

        // Graph-general cyclic sub-region cuts: enumerate all cut<=budget
        // regions once; add each violated one across Kelley rounds (closure).
        const auto cyc_cands = build_cyclic_candidates(S);
        std::vector<char> cyc_used(cyc_cands.size(), 0);

        Count n_cuts = 0;
        Real bound0 = Real(0), bound = Real(0);
        const int max_iter = 400;
        for (int it = 0; it < max_iter; ++it)
          {
            ::highs::bilevel::util::hgs_optimize(kel);
            if (::highs::bilevel::util::hgs_status(kel) != MIPSolverExitCode::OPTIMAL)
              {
                std::cout << "[strat-cuts] kelley LP not optimal; stop\n";
                break;
              }
            bound = ::highs::bilevel::util::hgs_obj_val(kel);
            if (it == 0) bound0 = bound;
            std::vector<Real> yhat(n, Real(0));
            Real cur = Real(0);
            for (int v = 0; v < n; ++v)
              {
                if (S.node_y[v] != Index(-1))
                  yhat[v] = ::highs::bilevel::util::hgs_x(kel, S.node_y[v]);
                cur += S.node_w[v] * ::highs::bilevel::util::hgs_x(kel, S.node_col[v]);
              }
            const auto sep = separate(S, yhat);

            // Emit one cut for a set of regions R_i:
            //   sum_v w_v a_v + sum_i W_i y(R_i) >= sum_i W_i
            auto emit = [&](const std::vector<std::vector<int>>& regs)
            {
              std::map<Index, Real> coef;
              Real cut_rhs = Real(0);
              for (int v = 0; v < n; ++v)
                coef[S.node_col[v]] += S.node_w[v];
              for (const auto& reg : regs)
                {
                  Real W = Real(0);
                  for (int v : reg) W += S.node_w[v];
                  cut_rhs += W;
                  for (int v : reg)
                    if (S.node_y[v] != Index(-1))
                      coef[S.node_y[v]] += W;
                }
              SparseVector row;
              for (const auto& kv : coef)
                row.add_entry(kv.first, kv.second);
              const std::string cname = "strat_cut_" + std::to_string(n_cuts);
              ::highs::bilevel::util::hgs_add_constr(kel, row.num_nonzeros(), row.indices(), row.values(),
                            ::highs::bilevel::util::hgs_greater_equal(), cut_rhs, cname);
              ::highs::bilevel::util::hgs_add_constr(target, row.num_nonzeros(), row.indices(), row.values(),
                               ::highs::bilevel::util::hgs_greater_equal(), cut_rhs, cname);
              ++n_cuts;
            };

            bool any = false;
            // (a) tree-DP packing (tree components + whole cyclic components)
            if (sep.first - cur >
                Real(1e-6) * std::max(Real(1), std::abs(sep.first)))
              { emit(sep.second); any = true; }
            // (b) graph-general enumerated cut<=budget sub-regions (closure:
            //     add every violated, still-unused region)
            for (std::size_t ci = 0; ci < cyc_cands.size(); ++ci)
              {
                if (cyc_used[ci]) continue;
                const auto& R = cyc_cands[ci];
                Real W = Real(0), yR = Real(0);
                for (int v : R) { W += S.node_w[v]; yR += yhat[v]; }
                if (W * (Real(1) - yR) - cur > Real(1e-6) * std::max(Real(1), W))
                  { emit({R}); cyc_used[ci] = 1; any = true; }
              }
            if (!any) break;
            const Real elapsed = std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count();
            if (elapsed > time_cap)
              {
                std::cout << "[strat-cuts] time cap hit\n";
                break;
              }
          }
        if (n_cuts > 0) ::highs::bilevel::util::hgs_update(target);
        const Real elapsed = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        std::cout << "[strat-cuts] root bound " << bound0 << " -> " << bound
                  << " with " << n_cuts << " cuts (" << elapsed << "s)\n";
        return n_cuts;
      }

    } // namespace strategy_cuts
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_STRATEGY_CUTS_CCT
