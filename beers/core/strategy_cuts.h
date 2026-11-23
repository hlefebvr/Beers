// -----------------------------------------------------------------------------
/// @file
/// @brief  Strategy-value root cuts for the gated-network structure (KNP
///         tree-* family): linear minorants of the follower value function,
///         separated by exact tree DP -- no LPs.
///
///         The structural fingerprint (Consensus/detect/reachability_bounds/
///         find_leader_budget_row) this used to define locally now lives in
///         gated_network_structure.hpp -- it's a general-purpose detector
///         consumed by unrelated features (bilevel_sd_exact_row), not just these
///         cuts.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_STRATEGY_CUTS_H
#define BEERS_STRATEGY_CUTS_H 1

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

#include <beers/data/mip_solver_exit_codes.hpp>
#include <beers/data/sparse_vector.hpp>
#include <beers/data/instance_data.h>
#include <beers/data/highs_model_ops.h>
#include <beers/core/gated_network_structure.h>
#include <beers/core/feature_controls.h>

namespace beers
{
  namespace core
  {
    namespace strategy_cuts
    {
      using InstanceData = beers::util::InstanceData;
      using Consensus = ::beers::core::gated_network::Consensus;
      using ::beers::core::gated_network::detect;
      using ::beers::core::gated_network::reachability_bounds;
      using ::beers::core::gated_network::find_leader_budget_row;

      // -----------------------------------------------------------------
      // Exact separation: best disjoint region packing within the gate
      // budget, against the current leader point (yhat per node = value of
      // its cap partner).  Tree DP per component (branch = subtree below a
      // vertex; its cost is 1 if an edge row enters it from its parent,
      // else 0; the root branch = whole component at cost 0), then a
      // knapsack across components.  Cyclic components contribute only the
      // whole-component region.
      // -----------------------------------------------------------------
      std::pair<double, std::vector<std::vector<int>>>
      separate(const Consensus& S, const std::vector<double>& yhat);

      // -----------------------------------------------------------------
      // Diagnostic: maximum violation of the strategy-value cut family at a
      // given full solution `sol` (indexed over the primal columns).  Runs the
      // exact separator against the point and returns best_minorant - current,
      // i.e. > 0 iff some family cut is violated there (so re-separating at
      // that point would tighten).  `structured` reports whether the family
      // applies to the instance at all.
      // -----------------------------------------------------------------
      double
      family_cut_violation(Highs& model,
                           const InstanceData& data,
                           const std::vector<double>& sol,
                           bool& structured);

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
      std::vector<std::vector<int>>
      build_cyclic_candidates(const Consensus& S);

      // -----------------------------------------------------------------
      // Kelley root closure.  `hpr` is a fresh HPR model (integrality
      // relaxed), used for the structure detection and loaded into the
      // closure's LP (an auxiliary LP on the LP interface, presolve off,
      // `threads` as configured; the node-LP engine answers it under
      // bilevel_node_lp_strategy_cut_lps of `controls`) once the structure
      // matches; that LP equilibrates the cut family, and every separated
      // cut is also added to `target` (the B&B model).  Returns the number
      // of cuts added.
      // -----------------------------------------------------------------
      int
      add_root_cuts(Highs& target, Highs& hpr,
                    const InstanceData& data,
                    const FeatureControlFields& controls,
                    double time_cap, int threads, double wall_cap = kHighsInf);

    } // namespace strategy_cuts
  } // namespace core
} // namespace beers

#endif // BEERS_STRATEGY_CUTS_H
