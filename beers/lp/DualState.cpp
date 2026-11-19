// Available under the MIT License; see LICENSE.
#include "beers/lp/DualState.h"

#include <cstdlib>

#include "beers/lp/PinDecline.h"
#include "beers/lp/PinEnv.h"
#include "beers/lp/PinTimers.h"

namespace beers { namespace lp {

// Cycle counters off unless BEERS_PIN_TIMERS is on (PinTimers.h).
std::atomic<bool> g_pinTimers{pinEnvOn("BEERS_PIN_TIMERS", false)};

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

const char* pinStatusName(PinStatus status) {
  switch (status) {
    case PinStatus::kNotSolved:
      return "not_solved";
    case PinStatus::kOptimal:
      return "optimal";
    case PinStatus::kCutoff:
      return "cutoff";
    case PinStatus::kInfeasible:
      return "infeasible";
    case PinStatus::kIterationLimit:
      return "iteration_limit";
    case PinStatus::kTimeLimit:
      return "time_limit";
    case PinStatus::kUnreliable:
      return "unreliable";
    case PinStatus::kUnbounded:
      return "unbounded";
  }
  return "?";
}

const char* pinDeclineName(PinDecline reason) {
  switch (reason) {
    case PinDecline::kNone:
      return "none";
    case PinDecline::kAccuracy:
      return "accuracy";
    case PinDecline::kDrift:
      return "drift";
    case PinDecline::kUnprovenInfeasible:
      return "unproven_infeasible";
    case PinDecline::kPivotRejected:
      return "pivot_rejected";
    case PinDecline::kDualInfeasibleAfterShift:
      return "dual_infeasible_after_shift";
    case PinDecline::kStall:
      return "stall";
    case PinDecline::kNoFactor:
      return "no_factor";
    case PinDecline::kNoModel:
      return "no_model";
    case PinDecline::kInterrupted:
      return "interrupted";
    case PinDecline::kUnprovenUnbounded:
      return "unproven_unbounded";
    case PinDecline::kBadEdit:
      return "bad_edit";
    case PinDecline::kCount:
      break;
  }
  return "?";
}

}}  // namespace beers::lp
