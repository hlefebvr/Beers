// Result statuses and unreliability reasons of the Beers LP dual simplex.
// Available under the MIT License; see LICENSE.
//
// Contract (beers_lp_design.md, section 1): Optimal, Cutoff (verified
// Lagrangian bound), Infeasible (verified Farkas ray), IterationLimit,
// TimeLimit and Interrupted are returned directly with a valid basis;
// Unreliable means "no answer" and carries a reason (the caller returns the
// request unanswered).
#ifndef BEERS_LP_DECLINE_H_
#define BEERS_LP_DECLINE_H_

namespace beers { namespace lp {

enum class Status : int {
  kNotSolved = 0,
  kOptimal,
  kCutoff,
  kInfeasible,
  kIterationLimit,
  kTimeLimit,
  kUnreliable,
  // Primal phase 2 only (cost edits): a verified improving ray with no
  // blocking bound from a verified primal feasible point, certified
  // in exact arithmetic (DualSimplex::primalRay); otherwise declined
  // as kUnprovenUnbounded.
  kUnbounded,
  // The request's interrupt flag was raised; the state is kept as at a
  // limit (valid basis, L(y) when finite).
  kInterrupted,
};

enum class Decline : int {
  kNone = 0,
  kAccuracy,                  // repeated alpha/pivot accuracy failure
  kDrift,                     // recompute drift too large
  kUnprovenInfeasible,        // no ratio candidate, ray not verified (certifiedInfeasible only)
  kPivotRejected,             // too many rows rejected for small pivots
  kDualInfeasibleAfterShift,  // shifts removed, dual infeasibility remains
  kStall,                     // second stall after local perturbation
  kNoFactor,                  // basis could not be factored
  kNoModel,                   // nothing loaded / dimension mismatch
  kUnprovenUnbounded,         // primal phase 2: unblocked ray not verified
  kBadEdit,                   // a non-finite cost edit
  kCount
};

// Restarts a solve takes by itself before it ends Unreliable
// (Config::recoverDeclines; beers_lp_design.md, section 7.2), in the order
// they are tried.
enum class Recovery : int {
  kNone = 0,
  kFreshBasis,  // the basis the declined attempt reached, installed afresh
  kEntryBasis,  // the basis the solve started from, installed afresh
  kStandalone,  // the start basis again, solved in the standalone configuration
  kCount
};

// What an Infeasible answer with a ray, or an Unbounded answer, stands on
// (Result::proof; beers_lp.md, sections 2.7 and 4.7).
//  - kCertified (Infeasible): the ray proves the LP infeasible with every
//    bound, row and column, relaxed by tolP (the certified Farkas test).
//    kCertified and kExact (Infeasible) need every entry of the ray on an
//    infinite side that the check ignored by its rounding bound to be
//    exactly zero; otherwise the same claim is kTolerance
//    (DualSimplex::farkasCheck).
//  - kExact: Infeasible: the ray proves the LP as given infeasible in exact
//    arithmetic, the whole rounding of its evaluation charged (the absolute
//    rule).  Unbounded: the primal ray is a ray of the LP as given in exact
//    arithmetic (the point is feasible within tolP).
//  - kTolerance: a test taken only after the recovery chain ended without
//    an answer (DualSimplex::recover).  Not a proof for the LP as given.
//    Infeasible: a leaving row with no ratio-test candidate from a fresh
//    factor, whose ray leans on infinite sides only through entries below
//    the candidate tolerance in sum, proves no point exists within a
//    radius of those sides.  Unbounded: the primal ray's row residues are
//    each within the rounding bound of evaluating that row in double
//    precision, so it is an exact ray of the LP with those rows'
//    coefficients changed by at most that bound, relative.
enum class ProofKind : int { kNone = 0, kCertified, kExact, kTolerance };
constexpr int kProofKindCount = int(ProofKind::kTolerance) + 1;

// Array widths of counters indexed by status / decline reason / recovery
// step.
constexpr int kStatusCount = int(Status::kInterrupted) + 1;
constexpr int kDeclineCount = int(Decline::kCount);
constexpr int kRecoveryCount = int(Recovery::kCount);

const char* statusName(Status status);
const char* declineName(Decline reason);
const char* recoveryName(Recovery step);
const char* proofName(ProofKind proof);

}}  // namespace beers::lp

#endif
