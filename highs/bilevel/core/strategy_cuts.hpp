// -----------------------------------------------------------------------------
/// @file
/// @brief  Strategy-value root cuts for the gated-network structure (KNP
///         tree-* family): linear minorants of the follower value function,
///         separated by exact tree DP -- no LPs.
///
///         The structural fingerprint (Consensus/detect/reachability_bounds/
///         find_leader_budget_row) this used to define locally now lives in
///         gated_network_structure.hpp -- it's a general-purpose detector
///         consumed by unrelated features (HBS_SD_EXACT), not just these
///         cuts.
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
#include <utility>
#include <vector>

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/core/gated_network_structure.hpp>

namespace highs::bilevel
{
  namespace core
  {
    namespace strategy_cuts
    {
      using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;
      using Consensus = ::highs::bilevel::core::gated_network::Consensus;
      using ::highs::bilevel::core::gated_network::detect;
      using ::highs::bilevel::core::gated_network::reachability_bounds;
      using ::highs::bilevel::core::gated_network::find_leader_budget_row;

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
          // Argmin first on the VALUES (same scan order and strict 1e-12
          // improvement as before, so ties break identically), then build
          // each region list once -- the old form deep-copied the
          // vector-of-vectors on every improving (j, jc) pair.
          std::vector<Cell> nxt(B + 1);
          std::vector<int> best_jc(B + 1, -1);   // -1: keep the empty cell
          for (int j = 0; j <= B; ++j)
            for (int jc = 0; jc <= j; ++jc)
              {
                const Real v = cur[j - jc].val + add[jc].val;
                if (v > nxt[j].val + Real(1e-12))
                  {
                    nxt[j].val = v;
                    best_jc[j] = jc;
                  }
              }
          for (int j = 0; j <= B; ++j)
            if (best_jc[j] >= 0)
              {
                const int jc = best_jc[j];
                nxt[j].regs = cur[j - jc].regs;
                nxt[j].regs.insert(nxt[j].regs.end(),
                                   add[jc].regs.begin(),
                                   add[jc].regs.end());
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
      // (why this replaced the per-round HiGHS MIP: docs/sd_capacity_bound.md)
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
        if (::highs::bilevel::util::hbs_verbose())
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
                if (::highs::bilevel::util::hbs_verbose())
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
                if (::highs::bilevel::util::hbs_verbose())
                  std::cout << "[strat-cuts] time cap hit\n";
                break;
              }
          }
        if (n_cuts > 0) ::highs::bilevel::util::hgs_update(target);
        const Real elapsed = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (::highs::bilevel::util::hbs_verbose())
          std::cout << "[strat-cuts] root bound " << bound0 << " -> " << bound
                    << " with " << n_cuts << " cuts (" << elapsed << "s)\n";
        return n_cuts;
      }

    } // namespace strategy_cuts
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_STRATEGY_CUTS_CCT
