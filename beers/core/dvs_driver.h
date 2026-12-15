// -----------------------------------------------------------------------------
/// @file
/// @brief  DvsDriver: the dual-vertex search (dual_vertex_search.h) as a
///         KKT heuristic -- the seeded walk from the round's best point
///         and from a PADM lane point, the walks from the root LP point
///         (the root-LP lane and the no-point fallback), their budget, and
///         the fallback's own call at the end of the root.  It holds its
///         own engine state (DvsState), the shared budget, latches,
///         results, options and facts, the candidate injector and the
///         report (the fallback injects and prints its table itself).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_DVS_DRIVER_H
#define BEERS_DVS_DRIVER_H 1

#include <cstddef>
#include <limits>
#include <vector>

#include "Highs.h"

#include <beers/core/candidate_injector.h>
#include <beers/core/dual_vertex_search.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_report.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_reformulation.h>

namespace beers
{
  namespace core
  {
    class DvsDriver
    {
    public:
      using Real       = KktReformulation::Real;
      using Dimension  = KktReformulation::Dimension;
      using RealVector = KktReformulation::RealVector;

      DvsDriver(const KktView& v, DvsState& dvs, HeuristicBudget& budget,
                HeuristicLatches& latches, HeuristicResults& results,
                const HeuristicOptions& options, HeuristicFacts& facts,
                CandidateInjector& injector, HeuristicReport& report)
        : v_(v), dvs_(dvs), budget_(budget), latches_(latches),
          results_(results), options_(options), facts_(facts),
          injector_(injector), report_(report)
      {}

      // Dual-vertex search (bilevel_dvs_seeded, default on): pivot walk on the
      // follower's dual polyhedron from the best integral candidate among
      // cands[first..] whose objective is strictly below `beat`
      // (beers/core/dual_vertex_search.h).  Pushes a `tag` candidate and
      // a `row` table row ("[dvs-seeded]" / "dvs-seeded" from the chain,
      // "[dvs-lane]" / "dvs-lane" from a PADM lane point).
      void
      dvs_root(std::vector<HeurCandidate>& cands,
               const HighsCallbackOutput* data_out,
               std::size_t first = 0,
               Real beat = std::numeric_limits<Real>::infinity(),
               const char* tag = "[dvs-seeded]",
               const char* row = "dvs-seeded");
      // The root dual bound DVS may stop at (-inf when there is none).
      double dvs_stop_obj() const;
      // Deterministic-effort vs wall budget of a DVS call (det_effort()).
      void dvs_budget_mode(DualVertexSearch::Params& P,
                           const HighsCallbackOutput* data_out) const;
      // One DVS call on `z` (seeded when z_obj < inf, root-LP walk with the
      // feasibility phase otherwise): budget clamp, run, candidate `tag`,
      // heuristics-table `row`, cost line.  False when no budget was left.
      bool dvs_call(std::vector<HeurCandidate>& cands,
                    const HighsCallbackOutput* data_out,
                    DualVertexSearch::Params& P, const RealVector& z,
                    double z_obj, const char* tag, const char* row,
                    const char* src_tag = nullptr);
      // DVS seeded from the ROOT LP point instead of a feasible candidate
      // (min-gap vertex at the root LP = follower dual optimum at its
      // leader; elastic-gap feasibility phase when that pattern's pinned LP
      // is infeasible), so it can produce a first point.  row "dvs-rootlp":
      // bilevel_dvs_root_lp, a portfolio lane AHEAD of PADM; row "dvs-nopoint":
      // bilevel_dvs_no_point (end of root, or early after a lane whose cold
      // start ran out) with a large cap, start presolve and dual-start IPM,
      // when the root portfolio found nothing.  Once per solve.
      void
      dvs_nopoint(const HighsCallbackOutput* data_out,
                   HighsCallbackInput* data_in, bool after_pass);
      // The fallback's cap: dvs_nopoint_time, default
      // min(30, 0.1 * time limit).
      double dvs_nopoint_cap() const;
      // `seed`: the root point to walk from (null: heur_root_seed_).
      void
      dvs_from_rootlp(std::vector<HeurCandidate>& cands,
                 const HighsCallbackOutput* data_out,
                 double cap, bool presolve, bool ipm, const char* row,
                 const RealVector* seed = nullptr);


      // The effective bounds were adopted (KktHeuristics::
      // adopt_effective_bounds): a DVS instance built before is reset and
      // rebuilt on its next call with them.
      void
      adopt_effective_bounds();

    private:
      const KktView v_;
      DvsState& dvs_;
      HeuristicBudget& budget_;
      HeuristicLatches& latches_;
      HeuristicResults& results_;
      const HeuristicOptions& options_;
      HeuristicFacts& facts_;
      CandidateInjector& injector_;
      HeuristicReport& report_;
    }; // class DvsDriver
  } // namespace core
} // namespace beers

#endif // BEERS_DVS_DRIVER_H
