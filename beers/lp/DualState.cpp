// Available under the MIT License; see LICENSE.
#include "beers/lp/DualState.h"

#include <cstdlib>

#include "beers/lp/Decline.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"

namespace beers { namespace lp {

// Cycle counters off unless BEERS_LP_TIMERS is on (Timers.h).
std::atomic<bool> g_timers{envOn("BEERS_LP_TIMERS", false)};

void DualState::resize(int numCol, int numRow) {
  n = numCol;
  m = numRow;
  const size_t nm = size_t(n) + size_t(m);
  head.assign(size_t(m), -1);
  pos.assign(nm, -1);
  status.assign(nm, kVarLower);
  x.resize(0);
  x.resize(nm);
  d.resize(0);
  d.resize(nm);
  lower.resize(nm);
  upper.resize(nm);
  cost.resize(0);
  cost.resize(nm);
  w.resize(0);
  w.resize(size_t(m));
  infeasVal.resize(0);
  infeasVal.resize(size_t(m));
  infeasList.clear();
  inList.assign(size_t(m), 0);
  shifted.clear();
  wrongSign.clear();
  objective = 0;
  valid = false;
}

size_t DualState::bytes() const {
  return heapBytes(head) + heapBytes(pos) + heapBytes(status) + heapBytes(x) + heapBytes(d) + heapBytes(lower) +
         heapBytes(upper) + heapBytes(cost) + heapBytes(w) + heapBytes(infeasVal) + heapBytes(infeasList) +
         heapBytes(inList) + heapBytes(shifted) + heapBytes(wrongSign);
}

const char* statusName(Status status) {
  switch (status) {
    case Status::kNotSolved:
      return "not_solved";
    case Status::kOptimal:
      return "optimal";
    case Status::kCutoff:
      return "cutoff";
    case Status::kInfeasible:
      return "infeasible";
    case Status::kIterationLimit:
      return "iteration_limit";
    case Status::kTimeLimit:
      return "time_limit";
    case Status::kUnreliable:
      return "unreliable";
    case Status::kUnbounded:
      return "unbounded";
    case Status::kInterrupted:
      return "interrupted";
  }
  return "?";
}

const char* declineName(Decline reason) {
  switch (reason) {
    case Decline::kNone:
      return "none";
    case Decline::kAccuracy:
      return "accuracy";
    case Decline::kDrift:
      return "drift";
    case Decline::kUnprovenInfeasible:
      return "unproven_infeasible";
    case Decline::kPivotRejected:
      return "pivot_rejected";
    case Decline::kDualInfeasibleAfterShift:
      return "dual_infeasible_after_shift";
    case Decline::kStall:
      return "stall";
    case Decline::kNoFactor:
      return "no_factor";
    case Decline::kNoModel:
      return "no_model";
    case Decline::kUnprovenUnbounded:
      return "unproven_unbounded";
    case Decline::kBadEdit:
      return "bad_edit";
    case Decline::kCount:
      break;
  }
  return "?";
}

const char* recoveryName(Recovery step) {
  switch (step) {
    case Recovery::kNone:
      return "none";
    case Recovery::kFreshBasis:
      return "fresh_basis";
    case Recovery::kEntryBasis:
      return "entry_basis";
    case Recovery::kStandalone:
      return "standalone";
    case Recovery::kCount:
      break;
  }
  return "?";
}

const char* proofName(InfeasibleProof proof) {
  switch (proof) {
    case InfeasibleProof::kNone:
      return "none";
    case InfeasibleProof::kCertified:
      return "certified";
    case InfeasibleProof::kExact:
      return "exact";
    case InfeasibleProof::kTolerance:
      return "tolerance";
  }
  return "?";
}

}}  // namespace beers::lp
