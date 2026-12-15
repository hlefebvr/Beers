// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicReport: what the KKT heuristics print -- the root
///         heuristics table, the per-engine attribution lines, the display
///         names and tree-table source letters of the engine rows, the
///         heuristics report of the solving report (-V), and the
///         strategy-cut diagnostic.  It reads the results table and the
///         tallies (heuristic_results.h) and, for the report's pool
///         check and letters, the root pool's charge, node PADM's cadence
///         and the registered user heuristics.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_REPORT_H
#define BEERS_HEURISTIC_REPORT_H 1

#include <cstddef>
#include <deque>
#include <string>

#include "Highs.h"
#include "beers/mip/MipHeuristicHook.h"

#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_reformulation.h>

namespace beers
{
  namespace core
  {
    class HeuristicReport
    {
    public:
      using Real      = KktReformulation::Real;
      using Dimension = KktReformulation::Dimension;
      using UserHeuristic = UserHeuristicState::UserHeuristic;

      // `padm_node`: node PADM's cadence (its cumulative node pool charge);
      // `user_heuristics`: the registered user heuristics (their table
      // letters); `sc_diag_nodes`: the strategy-cut diagnostic's node count.
      HeuristicReport(const KktView& v, HeuristicResults& results,
                      const HeuristicBudget& budget,
                      const NodeCadence& padm_node,
                      const std::deque<UserHeuristic>& user_heuristics,
                      int& sc_diag_nodes)
        : v_(v), results_(results), budget_(budget), padm_node_(padm_node),
          user_heuristics_(user_heuristics), sc_diag_nodes_(sc_diag_nodes)
      {}

      // Diagnostic (BEERS_STRATCUT_DIAG): report the strategy-value family cut
      // violation at the LP solution the fork publishes (KKT root LP, then a
      // capped number of node LPs).  violation > 0 at a point means a family
      // cut is violated there -- i.e. re-separating the family at that point
      // (dynamically / at nodes) would tighten the bound; ~0 everywhere means
      // the family is at its closure and a richer family is needed.
      void
      stratcut_diag(const char* where, const HighsCallbackOutput* data_out);

      // ---- per-engine attribution (BEERS_HEUR_ATTR) -------------------------
      //
      // BEERS_HEUR_INJECT_DEBUG answers "who won the injection".  That is one
      // line per PASS, and it cannot say what the engines that did NOT win
      // were worth -- which is exactly the question a diminishing-returns
      // rule has to answer before it can be written.  This is the same
      // channel widened to one line per ENGINE, so the two turn on together
      // (BEERS_HEUR_INJECT_DEBUG implies this) rather than becoming two knobs
      // for one measurement.
      //
      // Latched once per process: the chain re-reads nothing per fire.
      static bool
      attr_on();

      // One line per engine per instance, stderr, FIXED field order and a
      // fixed field count so a 400-instance sweep aggregates with one awk.
      // Never interleaves with the B&B table, which goes to cout.
      //
      //   [heur-attr] phase=P engine=E secs=S found=0|1 obj=O
      //               verdict=V entry=X best_before=B d_entry=DE d_best=DB
      //
      // Two reference points, because they answer different questions and
      // only one of them is in the brief:
      //   entry       the incumbent as the PASS started -- "did this engine
      //               beat what the solver already had", the brief's
      //               CREATED / IMPROVED split.
      //   best_before the best objective in hand when THIS engine started
      //               (entry, plus every earlier engine's find).  This is
      //               what makes `this engine re-derived an earlier one's
      //               answer` legible: d_best = 0 where d_entry says
      //               CREATED.  Without it every engine on tbfp-network
      //               reports CREATED 67.9797 and the waste is invisible.
      //
      // verdict is taken against ENTRY (the brief's definition):
      //   NONE       produced no point
      //   CREATED    produced a point and no incumbent existed at entry
      //   IMPROVED   strictly better than the entry incumbent
      //   DOMINATED  produced a point that does not beat the entry incumbent
      //
      // Undefined objectives print `inf`, never a sentinel magnitude.
      void
      emit_attribution(const char* phase, Real entry_bound, size_t from) const;

      void
      print_heuristics_table();

      /// Mechanism name for a heuristic's internal tag, for the log only
      /// (heuristic_report.cpp).  The tags themselves are an interface:
      /// knobs, docs and benchmark scripts key on them.
      static std::string display_heur_name(const std::string& tag);

      /// MipSolutionSource for a candidate's tag, so an accepted point shows
      /// its lane's letter in the tree table
      /// (heuristic_report.cpp).
      static int source_for_tag(const std::string& tag);

      // The heuristics report (-V), printed inside the solving report
      // (MipHeuristicHook::reportHeuristics): one row per engine of the
      // solve, the bilevel engines' tallies (HeuristicResults) and the MIP
      // solver's own engines (`mip`), with calls, effort booked, wall,
      // points, accepted points, the stop reasons and the runs that started
      // with a point in hand; then the solve's own work W, the final
      // incumbent's engine, the incumbents by source and the check that the
      // rows add up to what the root and node pools were charged.  Quiet
      // when nothing ran.  (docs/heuristics.md, "Heuristics report")
      void
      print_heuristics_report(const MipHeuristicReport& mip) const;

    private:
      const KktView v_;
      HeuristicResults& results_;
      const HeuristicBudget& budget_;
      const NodeCadence& padm_node_;
      const std::deque<UserHeuristic>& user_heuristics_;
      int& sc_diag_nodes_;
    }; // class HeuristicReport
  } // namespace core
} // namespace beers

#endif // BEERS_HEURISTIC_REPORT_H
