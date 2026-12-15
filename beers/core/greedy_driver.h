// -----------------------------------------------------------------------------
/// @file
/// @brief  GreedyDriver: the greedy follower-response completion and the
///         LP-point polish of its points -- the root runs, the
///         per-separation-round completion lane, the polish and the
///         rounding instance the polish and the lane's face dedup share.
///         It holds its own engine state (GreedyState, RoundingState), the
///         shared budget, latches, results, options and facts, and the
///         candidate injector for the KKT point assembly.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_GREEDY_DRIVER_H
#define BEERS_GREEDY_DRIVER_H 1

#include <vector>

#include "Highs.h"

#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_reformulation.h>

namespace beers
{
  namespace core
  {
    class GreedyDriver
    {
    public:
      using Real          = KktReformulation::Real;
      using Index         = KktReformulation::Index;
      using Dimension     = KktReformulation::Dimension;
      using RealVector    = KktReformulation::RealVector;

      GreedyDriver(const KktView& v, GreedyState& greedy,
                   RoundingState& rounding, HeuristicBudget& budget,
                   HeuristicLatches& latches, HeuristicResults& results,
                   const HeuristicOptions& options, HeuristicFacts& facts,
                   CandidateInjector& injector)
        : v_(v), greedy_(greedy), rounding_(rounding), budget_(budget),
          latches_(latches), results_(results), options_(options),
          facts_(facts), injector_(injector)
      {}

      // Greedy compute step (thread-safe: reads data_out and data_, solves
      // its own follower LP, writes only into GreedyState::engine; never
      // touches data_in or model_), so it runs on its own async thread.
      // Threshold is the host primal bound only; the final best-of decision
      // against PADM's injected objective happens in the inject step.
      bool
      greedy_compute_root(const HighsCallbackOutput* data_out);

      // Greedy candidate step (main thread, after the compute future):
      // record its result and package the point for the manager.  The duals
      // arrive in the KKT sign convention already -- extract_duals builds
      // them that way -- so nothing is resolved here.  (A strong-duality
      // sign-flip used to live here; deleted under backlog 4.3, where it is
      // shown it could only ever have produced an inadmissible lambda.)
      HeurCandidate
      greedy_candidate(bool found, const char* tag = "[greedy-root]",
                        const char* row = "greedy-root");


      // Polish every found candidate: assemble its full KKT vector, decode
      // sigma from it (argmin -- exact on a KKT-consistent point) and solve
      // LP(sigma); keep the best strict improvement over the incumbent
      // candidate set.  Main thread, after all compute futures.
      // Polish ONE candidate -- `src`, which the caller has just produced.
      //
      // This scanned the whole `cands` vector until 2026-09-19, because it
      // originally ran ONCE at the end of the chain, where scanning was the
      // only way to see everything.  Moving it ahead of PADM kept that shape
      // and then needed two pieces of scaffolding to constrain it: index
      // WINDOWS, so a later call would not re-polish an earlier call's
      // candidates, and a PRODUCER GATE, so it would not polish PADM's.
      // Both were artifacts of scanning a vector instead of being handed the
      // point to work on -- and the windows coupled correctness to push
      // ORDER, which is how padm-root landed in a window that never opened on
      // instances with no SD alternate seed, silently voiding an ablation.
      //
      // Called where a greedy candidate is built, on that candidate -- from
      // the primary completion and the alternate-seed completion.
      //
      // NOT from the sepa lane, which also builds [greedy-sepa] candidates
      // with producer == kGreedy and has never polished them.  That predates
      // this design and is left alone deliberately: the lane is load-bearing
      // on biella1_0_100 (deleting it cost 18x there) and wiring a polish
      // into a per-separation-round lane is a behaviour change that wants its
      // own measurement, not a drive-by.
      // PADM's are never passed, so there is nothing to gate; nothing is seen
      // twice, so there is nothing to window.
      //
      // `cands` is read ONLY for the improvement bar: keep the polish when it
      // strictly beats the best INTEGRAL candidate in hand (a fractional one
      // carries a relaxation-grade objective that would block recording the
      // feasible point the polish produces).
      HeurCandidate
      polish_candidate(const HeurCandidate& src,
                       const std::vector<HeurCandidate>& cands,
                       const HighsCallbackOutput* data_out,
                       const char* tag = "[round-cand]");


      // The completion lane of kRootSepaRound (KktHeuristics::
      // sepa_round_heuristics; Options::builtin_root_heuristics): its
      // candidate is appended to `cands`; true when the lane ran, and the
      // caller then runs the round's ONE inject_best.
      bool
      sepa_round_builtin(const HighsCallbackOutput* data_out,
                         std::vector<HeurCandidate>& cands);


      // Lazy construction of the shared rounding instance.
      void
      ensure_rounding();


      // The effective bounds were adopted (KktHeuristics::
      // adopt_effective_bounds): an existing rounding instance takes them
      // or is reset, the greedy engine's LPs are updated in place.  `log`:
      // the [eff-bounds] line.
      void
      adopt_effective_bounds(bool log);

      // Deterministic fingerprint of a point, for the [round2-diff]
      // diagnostic below: FNV-1a over the raw bit patterns, so "the same
      // point" means bit-identical and nothing weaker.
      static unsigned long long
      vec_fingerprint(const RealVector& v);

      // BEERS_ROUND2_DIFF: one line per rounding FIRE with the fingerprints of
      // its input and output, so fires can be compared without a debugger.
      // This is the diagnostic that produced the producer-attribution the
      // rounding-lane decisions were made on.  stderr.
      static bool
      round2_diff_on();


    private:
      const KktView v_;
      GreedyState& greedy_;
      RoundingState& rounding_;
      HeuristicBudget& budget_;
      HeuristicLatches& latches_;
      HeuristicResults& results_;
      const HeuristicOptions& options_;
      HeuristicFacts& facts_;
      CandidateInjector& injector_;
    }; // class GreedyDriver
  } // namespace core
} // namespace beers

#endif // BEERS_GREEDY_DRIVER_H
