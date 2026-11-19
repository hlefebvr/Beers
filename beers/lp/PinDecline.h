// Result statuses and unreliability reasons of the pinlp dual simplex.
// Available under the MIT License; see LICENSE.
//
// Contract (pin_engine_design.md, section 1): Optimal, Cutoff (verified
// Lagrangian bound),
// Infeasible (verified Farkas ray), IterationLimit and TimeLimit are
// returned directly with a valid dual-feasible basis; Unreliable means
// "re-solve with the fallback" and carries a reason.
#ifndef LP_IFACE_PIN_PIN_DECLINE_H_
#define LP_IFACE_PIN_PIN_DECLINE_H_

namespace beers { namespace lp {

enum class PinStatus : int {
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
};

enum class PinDecline : int {
  kNone = 0,
  kAccuracy,                  // repeated alpha/pivot accuracy failure
  kDrift,                     // recompute drift too large
  kUnprovenInfeasible,        // no ratio candidate, ray not verified (certifiedInfeasible only)
  kPivotRejected,             // too many rows rejected for small pivots
  kDualInfeasibleAfterShift,  // shifts removed, dual infeasibility remains
  kStall,                     // second stall after local perturbation
  kNoFactor,                  // basis could not be factored
  kNoModel,                   // nothing loaded / dimension mismatch
  kInterrupted,               // external interrupt flag
  kUnprovenUnbounded,         // primal phase 2: unblocked ray not verified
  kBadEdit,                   // a non-finite cost edit
  kCount
};

// Array widths of counters indexed by status / decline reason.
constexpr int kPinStatusCount = int(PinStatus::kUnbounded) + 1;
constexpr int kPinDeclineCount = int(PinDecline::kCount);

const char* pinStatusName(PinStatus status);
const char* pinDeclineName(PinDecline reason);

}}  // namespace beers::lp

#endif
