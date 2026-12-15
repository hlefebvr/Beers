// -----------------------------------------------------------------------------
/// @file
/// @brief  HeurCandidate, a point a KKT heuristic engine produced, and
///         CandidateInjector, which puts candidates to the MIP side's
///         acceptance gate: the integrality pre-gate, one candidate at a
///         time (try_candidate) or the best accepted one of a round
///         (inject_best), and the assembly of a full KKT vector from a
///         (primal, dual) pair and back.  Every engine and the user
///         heuristics inject through it.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_CANDIDATE_INJECTOR_H
#define BEERS_CANDIDATE_INJECTOR_H 1

#include <vector>

#include "Highs.h"
#include "beers/mip/MipHeuristicHook.h"

#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_reformulation.h>

namespace beers
{
  namespace core
  {
    // A root-heuristic candidate as the manager sees it: each heuristic
    // computes in isolation (no data_in access) and returns one of these;
    // the manager compares objectives and performs the single injection.
    // Either (xy, duals) -- assembled/gated through inject_padm_point --
    // or a full original-space vector `full` handed to setSolution
    // verbatim (used by heuristics whose point already satisfies every
    // model row to LP tolerance, e.g. the rounding polish LP).
    struct HeurCandidate
    {
      using Real       = double;
      using RealVector = std::vector<Real>;

      /// WHO produced this point.  Set where the candidate is built, never
      /// inferred from `tag`.
      ///
      /// The polish lane's eligibility reads this field, not the display
      /// string: a new or renamed tag cannot silently change which
      /// candidates get polished, and a new producer is a compile-time
      /// decision.
      /// kUser: a user-registered heuristic (bilevel_heuristic.h).  Its
      /// points take part in the stop rules and the injection but NEVER
      /// seed a built-in engine (seed_improves, the polish bar and the DVS
      /// source all skip them).
      enum class Producer { kUnknown, kGreedy, kPadm, kRound, kUser };
      Producer producer = Producer::kUnknown;
      const char* tag = "";
      /// kUser only: the heuristic's tree-table letter.
      char letter = 0;
      bool found = false;
      Real obj = Real(1e300);
      Real secs = Real(0);
      /// Budget units the engine spent: under BEERS_DETERMINISTIC its
      /// deterministic work (simplex ticks at det_ticks_per_sec), wall
      /// seconds otherwise.  Set by padm_run_root only (the
      /// padm_nopoint_cap charge); 0 elsewhere.
      Real effort = Real(0);
      /// A root PADM lane that a wall limit (its safety net or the -t
      /// deadline) cut before its tick budget: its point depends on
      /// timing and is not offered (padm_run_lane, the lane join).
      bool wall_cut = false;
      /// Why the run ended (heuristics report); set by the PADM runs.
      MipHeuristicTally::Stop stop = MipHeuristicTally::kOwn;
      RealVector xy, duals, full;
      // Memo of the MIP side's acceptance verdict on this point (see
      // HighsCallbackInput::trySolution), so a candidate that the
      // bound short-circuit already put to the gate is not certified --
      // and its dual-repair LP not re-solved -- when the injection
      // comes round to it.
      enum class Cert { kUnknown, kRejected, kAccepted };
      Cert cert = Cert::kUnknown;
    };

    class CandidateInjector
    {
    public:
      using Real       = KktReformulation::Real;
      using Index      = KktReformulation::Index;
      using RealVector = KktReformulation::RealVector;

      CandidateInjector(const KktView& v, HeuristicResults& results)
        : v_(v), results_(results) {}

      // Hard cap on the certifications one root / sepa call of a user
      // heuristic buys at its end (both modes), and on the unexamined user
      // candidates one inject_best certifies.
      static constexpr int kUserMaxCertifications = 64;

      // A candidate is only worth OFFERING if it is integral on the KKT
      // model's integer columns (SD-exact binarized leader, MIP-LP integer
      // upper level): the certification gate rejects a fractional point, and
      // the dual re-derivation cannot save it (integrality is a primal
      // fault).  Checking it here just avoids paying for that verdict.
      // Duals are never integer, so a partial xy vector covers every integer
      // column it needs to.
      bool
      point_integral(const RealVector& v) const;

      bool
      candidate_integral(const HeurCandidate& c) const;

      // Hand one candidate to the MIP side's acceptance gate and record what
      // it said.  trySolution returns the REAL verdict -- the same
      // certification (feasibility, and the dual re-derivation that rescues a
      // point whose only fault is its dual block) that decides whether the
      // point becomes an incumbent -- and disarms a rejected point, so a no
      // here costs nothing and the next candidate still gets its chance.
      //
      // Note what this deliberately does NOT do: it never inspects the
      // candidate's bounds or rows itself to predict the answer.  Predicting
      // would throw away exactly the candidates the repair exists to rescue
      // (a heuristic that solves the follower on its own returns a dual that
      // need not respect this model's dual-side presolve pins, and is
      // accepted after re-derivation).  The one gate that IS applied up
      // front -- integrality, inside inject_padm_point -- is on the PRIMAL
      // side, which no repair can reach, so it cannot discard a rescuable
      // point.
      bool
      try_candidate(HeurCandidate& c, HighsCallbackInput* data_in);

      // Manager injection: try candidates best-objective-first until one is
      // ACCEPTED.  A candidate the gate turns down no longer consumes the
      // injection -- before trySolution existed, "recorded" was read as
      // "accepted", so the first candidate offered spent the slot even when
      // the MIP side went on to discard it, and every better candidate
      // behind it was lost with no signal back here.  Fractional candidates
      // are skipped up front (candidate_integral).  The injected lane is
      // recorded for the report table's "used" star, which now means the
      // point that was actually taken.
      void
      inject_best(std::vector<HeurCandidate>& cands,
                  HighsCallbackInput* data_in,
                  Real entry_bound = Real(1e300));

      // Shared injection tail: integrality gate, assembly, and the
      // user-solution handoff. Returns true when HiGHS ACCEPTED the
      // point (trySolution's verdict), false when it was turned down -- in
      // which case the point is disarmed and the caller may offer another.
      bool
      inject_padm_point(const RealVector& xy, const RealVector& duals,
                          HighsCallbackInput* data_in, const char* tag);

      // Assemble a full KKT-space point from a PADM (primal, dual) pair:
      // primal block and dual block are direct copies; the SD-exact
      // McCormick columns (if any) follow from their defining rows.
      /// Inverse of assemble_kkt_solution: recover (xy, duals) from a full
      /// KKT vector.  polish_candidate fills only `full`, and PADM's seed
      /// consumer (warmstart_1st) needs the split halves.
      void
      split_kkt_solution(const RealVector& full,
                         RealVector& xy, RealVector& duals) const;

      RealVector
      assemble_kkt_solution(const RealVector& xy, const RealVector& duals);

    private:
      const KktView v_;
      HeuristicResults& results_;
    }; // class CandidateInjector
  } // namespace core
} // namespace beers

#endif // BEERS_CANDIDATE_INJECTOR_H
