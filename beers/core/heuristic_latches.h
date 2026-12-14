// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicLatches: the one-shot state that decides whether a KKT
///         heuristic runs, where it concerns the root pass as a whole or
///         switches an engine on or off: which engines are switched on,
///         whether the root pass has had its shot and from which point, and
///         the node kill switch that latches the built-in node heuristics
///         off.  A latch that concerns one engine only is held by that
///         engine's state (heuristic_engine_state.h).  One member of
///         HeuristicManager (`latches`).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_LATCHES_H
#define BEERS_HEURISTIC_LATCHES_H 1

#include <algorithm>
#include <string>
#include <unordered_set>
#include <vector>

#include <beers/util/env_flag.hpp>

namespace beers { namespace core {
  struct HeuristicLatches
  {
      using Real       = double;
      using Count      = int;
      using RealVector = std::vector<Real>;

      bool heur_root_done_ = false;             // root portfolio ran AND returned
      // Set BEFORE the portfolio pass, so it means "the portfolio has had
      // its shot", success or not.  sepa_round_heuristics gates on this and
      // not on heur_root_done_: the lane only has to wait its turn, and
      // tying it to completion turns a thrown portfolio into a silently
      // disabled lane for the rest of the solve.
      bool heur_root_attempted_ = false;
      // The (original-space) root point the portfolio pass ran from.  The
      // end-of-root call point re-runs the portfolio only when the point
      // MOVED -- once per SEED, not once per solve (see
      // root_done_heuristics) -- and while no incumbent exists.
      RealVector heur_root_seed_;
      // Pair-side faces the per-separation-round lane has already tried
      // (decode_key of the published point): a stalling loop that keeps
      // re-publishing the same face never pays twice.
      std::unordered_set<std::string> sepa_round_sigmas_;

      // bilevel_root_heuristics: false switches the built-in ROOT
      // engines off (RootHeuristicPass engines, the sepa-round lane, the
      // kRootDone re-run and DVS-nopoint).  Node heuristics are unaffected.
      bool builtin_root_ = true;
      // Greedy follower-response heuristic (root, peer of PADM).  HiGHS owns
      // the incumbent; greedy proposes through the same user-solution channel.
      bool greedy_enabled_ = false;
      // LP-point rounding heuristic (side-fix + polish), peer of PADM and
      // greedy.
      bool rounding_enabled_ = false;
      // Did the last root heuristic pass produce a point (data_out at the
      // end-of-root call is the ENTRY snapshot and does not show a point
      // that pass injected)?  Read by the bilevel_dvs_no_point lane.
      bool last_pass_found_ = false;

      // Shared hard-stop for ALL node heuristics (padm/round-node): after
      // node_heur_dry_max_ CONSECUTIVE Dive callbacks in which at least one
      // node heuristic actually ran but NONE improved the incumbent, latch
      // them all off for the rest of the solve.  Conservative: never fires
      // before a run has had its chance.  BEERS_NODE_HEUR_DRY_MAX=0 opts out.
      // (motivating measurement: docs/heuristics.md)
      bool  node_heur_off_ = false;             // latched off for the solve
      Count node_heur_dry_streak_ = Count(0);   // consecutive dry Dive passes
      bool  node_heur_ran_this_call_ = false;   // any heuristic ran this call
      bool  node_heur_improved_this_call_ = false;  // any injected this call
      Count node_heur_dry_max_ = Count(std::max(
          0, ::beers::util::beers_env_int("BEERS_NODE_HEUR_DRY_MAX", 8)));
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_LATCHES_H
