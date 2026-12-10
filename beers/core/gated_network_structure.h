// -----------------------------------------------------------------------------
/// @file
/// @brief  Structural fingerprint for the "gated network" bilevel shape (the
///         KNP tree-*/rndgraph* family): follower "influence" columns a_v
///         tied together by directed gate rows, cap rows against a leader
///         column, and a single follower-side cardinality budget row.
///
///         Extracted out of strategy_cuts.hpp (which now only holds the
///         tree-DP cut-SEPARATION logic that consumes this fingerprint) so
///         it can be reused as a general-purpose detector: bilevel_sd_exact_row
///         needs this same structural information but has nothing to do
///         with strategy cuts specifically. Named for
///         the STRUCTURE it detects (a gated network), not for any one
///         benchmark family's instance names.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_GATED_NETWORK_STRUCTURE_H
#define BEERS_GATED_NETWORK_STRUCTURE_H 1

#include <cmath>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include <beers/data/instance_data.h>
#include <beers/data/highs_model_ops.h>
#include <beers/data/ll_row_view.hpp>

namespace beers
{
  namespace core
  {
    namespace gated_network
    {
      using InstanceData = beers::util::InstanceData;
      // -----------------------------------------------------------------
      // Detected structure.  The lower level owns "influence" columns a_v
      // (weight w_v > 0 in the MAX-convention LL objective) and "gate"
      // columns x (weight 0), tied together by
      //   edge rows    a_i - a_j - x_g <= 0          (C-empty, rhs 0)
      //   cap rows     a_v + y_p <= 1                (y_p a leader column)
      //   budget row   sum of gates <= LAM           (single, all coeffs 1)
      // with a_v in [0,1], gates in [0,>=1], y_p in [0,1].  The budget row
      // may also hold idle columns (neither node nor gate) that are
      // dominated by 0: lb 0, LL weight <= 0, no other LL row (issue #181;
      // see detect()).  Every LL row
      // touching an a- or gate column must be one of the three shapes; the
      // undirected support graph of the edge rows must be a forest for
      // gated subtree regions (whole components need no gate and are used
      // on cyclic components too).
      //
      // Lower-level optimality yields linear minorants of the follower
      // value function: for disjoint gated regions R_i with total gate
      // cost <= floor(LAM), at EVERY bilevel-feasible point
      //   sum_v w_v a_v  >=  sum_i W(R_i) (1 - sum_{v in R_i} y_{p(v)}),
      // W(R) = sum_{v in R} w_v.
      // (why the HPR bound is weak + constructive shield-point proof:
      // docs/sd_capacity_bound.md)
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
      Consensus
      detect(Highs& model, const InstanceData& data);

      // -----------------------------------------------------------------
      // Analytic dual bound for the cap-row multiplier h_v (lambda of the
      // row a_v + y_p <= 1): M_v = W(R(v)) = sum of the OBJECTIVE WEIGHTS
      // over R(v), the forward-reachable set of v (including v) over the
      // DIRECTED arc graph induced by the edge rows (a_head <= a_tail +
      // x_gate, i.e. the directed arc runs tail -> head).
      //
      // WEIGHTS, NOT A COUNT: the domination argument charges the OBJECTIVE
      // loss sum_{w in R(v)} w_w, and detect() accepts any dl[c] > eps as a
      // node weight.  A plain |R(v)| UNDER-estimates M_v on any instance
      // carrying a weight above 1, and an under-estimated M_v silently cuts
      // off bilevel-feasible points through the McCormick rows of
      // KktReformulation::enable_sd_exact_mode().
      //
      // M_v = W(R(v)) is a valid upper bound on h_v at SOME optimal dual
      // solution, for every y in the tree -- for ALL v AT ONCE (the
      // domination shrinks a on the union of the reachable sets), and also
      // on the follower LP without the bounds C1.d drops, which is what lets
      // it combine with C1.d, the closed form and the capacity bound (#182).
      // (domination proof: docs/sd_capacity_bound.md)
      // -----------------------------------------------------------------
      std::vector<double>
      reachability_bounds(const Consensus& S);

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
      double
      find_leader_budget_row(const InstanceData& data, const std::set<int>& want);

      // Convenience overload for gated_network::Consensus: builds `want`
      // from the cap-row-carrying nodes' leader partners (S.node_y) and
      // delegates. Used by KktReformulation::leader_binarization_certified()
      // for the "Phi <= n" guard (Consensus::budget is NOT Phi -- that is
      // the FOLLOWER's own budget row, an unrelated quantity) and by
      // beers/check/TestSdBound.cpp's brute-force-adjacent sampling.
      double
      find_leader_budget_row(const InstanceData& data, const Consensus& S);

    }  // namespace gated_network
  }  // namespace core
}  // namespace beers

#endif  // BEERS_GATED_NETWORK_STRUCTURE_H
