// Result statuses and unreliability reasons of the Beers LP dual simplex.
// Available under the MIT License; see LICENSE.
//
// Contract (beers_lp_design.md, section 1): Optimal, Cutoff (verified
// Lagrangian bound), Infeasible (verified Farkas ray), IterationLimit,
// TimeLimit and Interrupted are returned directly with a valid basis;
// Unreliable means "re-solve with the fallback" and carries a reason.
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

// Array widths of counters indexed by status / decline reason.
constexpr int kStatusCount = int(Status::kInterrupted) + 1;
constexpr int kDeclineCount = int(Decline::kCount);

const char* statusName(Status status);
const char* declineName(Decline reason);

}}  // namespace beers::lp

#endif
