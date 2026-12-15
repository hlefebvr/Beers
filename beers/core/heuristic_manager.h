// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicManager: every piece of ROOT/NODE heuristic state the KKT
///         solve carries.  KktHeuristics is a stateless behaviour view, so
///         this struct owns all of it, in parts:
///           budget    the time/effort budget accounting (heuristic_budget.h)
///           latches   the one-shot latches: which engines are on, which
///                     have run, the node kill switch (heuristic_latches.h)
///           results   the root heuristics table (heuristic_results.h)
///           padm, greedy, rounding, dvs, user
///                     the state of one engine each
///                     (heuristic_engine_state.h)
///         and next to them the run's heuristic options, resolved once
///         (heuristic_options.h), and the instance facts every engine reads
///         (effective bounds, leader twins, root dual bound).
///
///         The heuristics remain KKT-SPECIFIC by nature, not by accident:
///         every candidate is a KKT-space vector [x, y | lambda, mu] in the
///         reformulation's exact column layout, injection goes through the
///         KKT MIP's acceptance gate, and greedy must package duals onto
///         the model's C1.d representatives.  Generic MIP heuristics live
///         inside HiGHS itself.
///
///         SolverHeuristics (solver_heuristics.h) owns one HeuristicManager
///         (`heur_`) and re-exports the nested types (PadmRootOptions,
///         HeurResult).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_MANAGER_H
#define BEERS_HEURISTIC_MANAGER_H 1

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <deque>
#include <exception>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/BeersObjectLp.h"

#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/core/dual_vertex_search.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>
#include <beers/util/det_effort.hpp>
#include <beers/util/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/padm/padm_heuristic.h>
#include <beers/padm/padm_reformulation.h>

namespace beers { namespace core {

  struct HeuristicManager
  {
    using Real        = double;
    using Index       = int;
    using Count       = int;
    using RealVector  = std::vector<Real>;
    using InstanceData =
      beers::util::InstanceData;
    using PadmProblem =
      beers::padm_heuristic::PadmReformulation;
    using GreedyHeuristic = greedy::BilevelGreedy;

      // The run's heuristic options, resolved once by
      // SolverHeuristics::setup_root_heuristics (heuristic_options.h).
      HeuristicOptions options;
      using PadmRootOptions = ::beers::core::PadmRootOptions;

      // Decide which root engines run and under what gates, from the
      // instance's coupling shape and the PADM options.  Call once, before
      // the first hook fire.  Every value it writes is this struct's own
      // state; the reformulation only supplies the instance.
      void
      configure_root_engines(const InstanceData& data,
                             const PadmRootOptions& opts,
                             const FeatureControlFields& features);
      // EFFECTIVE KKT bounds: model_'s column bounds intersected with the
      // presolved boxes the MIP core publishes through the hook
      // (HighsCallbackOutput::effective_col_lower/upper), adopted once, at
      // the first call that carries them (KktHeuristics::adopt_effective_bounds).
      // Empty until then; every reader falls back to model_.
      RealVector eff_lb_, eff_ub_;
      // Leader/follower twin classes of the KKT model, found once by
      // KktHeuristics::leader_lift: per class the leader and the follower
      // columns of one identical KKT column.  Empty on a model without twins.
      bool leader_twins_found_ = false;
      std::vector<std::vector<int>> twin_leaders_, twin_followers_;

      // Root dual bound as of the root-heuristic callback: a candidate that
      // attains it is optimal, so the remaining root heuristics are skipped.
      Real root_dual_bound_ = Real(1e300);

      HeuristicBudget  budget;
      HeuristicLatches latches;
      HeuristicResults results;
      using HeurResult = HeuristicResults::HeurResult;

      PadmState          padm;
      GreedyState        greedy;
      RoundingState      rounding;
      DvsState           dvs;
      UserHeuristicState user;

      // Whether a run that starts now has a point in hand, for the
      // heuristics report: during a root pass the pass's own have_point()
      // (results.pass_has_point_), otherwise the same test on the tree's
      // incumbent `primal_bound` alone (within kHeuristicPointGap of the root
      // dual bound; no bound: any incumbent).
      bool point_in_hand(Real primal_bound) const;

      // What the built-in node heuristics have charged so far: node PADM's
      // cumulative node pool units (effort seconds under
      // BEERS_DETERMINISTIC, wall seconds otherwise), the only built-in node
      // heuristic.
      Real node_heur_wall() const
      { return padm.padm_node_.secs; }

      int  sc_diag_nodes_ = 0;             // strat-cut diagnostic node counter
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_MANAGER_H
