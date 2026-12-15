// -----------------------------------------------------------------------------
/// @file
/// @brief  The decision-value gate of the complementarity probe pass
///         (beers::mip::probeValueVerdict) on hand-made re-solve outcomes:
///         when a base re-solve is LP-idle (Optimal, few iterations, the
///         checkpoint's objective), and how the informative-batch bit (4)
///         groups re-solves, withholds the verdict until the group's cascade
///         is known, and judges an LP-idle group moving.
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <cmath>

#include "beers/mip/ProbePass.h"
#include "catch.hpp"

using beers::mip::probeValueVerdict;
using beers::mip::ProbeValueVerdict;
using beers::mip::ProbeValueVerdictInput;

namespace {

constexpr int kStallBit = 1;
constexpr int kInformativeBit = 4;

// An LP-idle re-solve: Optimal after the idle iteration limit, at the
// checkpoint's objective.
ProbeValueVerdictInput idleResolve(int gate) {
  ProbeValueVerdictInput in;
  in.gate = gate;
  in.optimal = true;
  in.iterations = 3;
  in.idle_iterations = 3;
  in.objective = 7.25;
  in.base_objective = 7.25;
  in.group_lp_idle = true;
  in.group_closed = true;
  in.informative = false;
  in.moved_before = false;
  return in;
}

bool lpIdle(ProbeValueVerdictInput in) {
  in.gate = kStallBit;
  const ProbeValueVerdict v = probeValueVerdict(in);
  REQUIRE(v.verdict);
  return v.idle;
}

}  // namespace

// ---------------------------------------------------------------------------
// The LP-idle test of one re-solve (the verdict without bit 4).
// ---------------------------------------------------------------------------

TEST_CASE("idle-resolve-at-the-iteration-limit", "[probe_value_gate]") {
  CHECK(lpIdle(idleResolve(kStallBit)));
}

TEST_CASE("one-iteration-over-the-limit-moves", "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve(kStallBit);
  in.iterations = in.idle_iterations + 1;
  CHECK_FALSE(lpIdle(in));
}

TEST_CASE("zero-iteration-limit-takes-only-a-zero-iteration-resolve",
          "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve(kStallBit);
  in.idle_iterations = 0;
  in.iterations = 0;
  CHECK(lpIdle(in));
  in.iterations = 1;
  CHECK_FALSE(lpIdle(in));
}

TEST_CASE("resolve-not-optimal-moves", "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve(kStallBit);
  in.optimal = false;
  CHECK_FALSE(lpIdle(in));
}

TEST_CASE("objective-at-the-absolute-tolerance-is-idle",
          "[probe_value_gate]") {
  // |z| < 1: the tolerance is 1e-9; the boundary itself is idle.
  ProbeValueVerdictInput in = idleResolve(kStallBit);
  in.objective = 0.0;
  in.base_objective = 1e-9;
  CHECK(lpIdle(in));
  in.base_objective = -1e-9;
  CHECK(lpIdle(in));
  in.base_objective = std::nextafter(1e-9, 1.0);
  CHECK_FALSE(lpIdle(in));
}

TEST_CASE("objective-tolerance-has-a-floor-of-one", "[probe_value_gate]") {
  // At |z| = 0.5 a tolerance relative to |z| alone would be 0.5e-9.
  ProbeValueVerdictInput in = idleResolve(kStallBit);
  in.objective = 0.5;
  in.base_objective = 0.5 + 0.9e-9;
  CHECK(lpIdle(in));
  in.base_objective = 0.5 + 1.1e-9;
  CHECK_FALSE(lpIdle(in));
}

TEST_CASE("objective-tolerance-is-relative-to-the-objective",
          "[probe_value_gate]") {
  // At |z| = 1e6 the tolerance is 1e-3, for either sign of z.
  for (const double sign : {1.0, -1.0}) {
    ProbeValueVerdictInput in = idleResolve(kStallBit);
    in.objective = sign * 1e6;
    in.base_objective = sign * (1e6 - 0.9e-3);
    CHECK(lpIdle(in));
    in.base_objective = sign * (1e6 - 1.1e-3);
    CHECK_FALSE(lpIdle(in));
  }
}

// ---------------------------------------------------------------------------
// Without the informative-batch bit.
// ---------------------------------------------------------------------------

TEST_CASE("without-bit-4-every-resolve-is-judged-on-its-own",
          "[probe_value_gate]") {
  // An open group, an informative batch and an earlier moving batch do not
  // matter, and the group state passes through unchanged.
  for (const bool group_lp_idle : {true, false}) {
    ProbeValueVerdictInput in = idleResolve(kStallBit);
    in.group_closed = false;
    in.informative = true;
    in.moved_before = true;
    in.group_lp_idle = group_lp_idle;
    const ProbeValueVerdict v = probeValueVerdict(in);
    CHECK(v.verdict);
    CHECK(v.idle);
    CHECK(v.group_lp_idle == group_lp_idle);
    CHECK_FALSE(v.cascade_batch);
    CHECK_FALSE(v.disarmed);
  }
}

// ---------------------------------------------------------------------------
// With the informative-batch bit (the gate's bit set kProbeValueGate = 5).
// ---------------------------------------------------------------------------

TEST_CASE("open-group-withholds-the-verdict", "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve(kStallBit | kInformativeBit);
  in.group_closed = false;
  ProbeValueVerdict v = probeValueVerdict(in);
  CHECK_FALSE(v.verdict);
  CHECK(v.group_lp_idle);
  CHECK_FALSE(v.cascade_batch);
  CHECK_FALSE(v.disarmed);
  // A moving re-solve in the open group marks the group.
  in.iterations = in.idle_iterations + 1;
  v = probeValueVerdict(in);
  CHECK_FALSE(v.verdict);
  CHECK_FALSE(v.group_lp_idle);
}

TEST_CASE("closed-idle-uninformative-group-is-idle", "[probe_value_gate]") {
  const ProbeValueVerdict v =
      probeValueVerdict(idleResolve(kStallBit | kInformativeBit));
  CHECK(v.verdict);
  CHECK(v.idle);
  CHECK(v.group_lp_idle);
  CHECK_FALSE(v.cascade_batch);
  CHECK_FALSE(v.disarmed);
}

TEST_CASE("informative-idle-group-moves", "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve(kStallBit | kInformativeBit);
  in.informative = true;
  const ProbeValueVerdict v = probeValueVerdict(in);
  CHECK(v.verdict);
  CHECK_FALSE(v.idle);
  CHECK(v.cascade_batch);
  CHECK_FALSE(v.disarmed);
  CHECK(v.group_lp_idle);
}

TEST_CASE("idle-group-after-a-moving-batch-is-disarmed",
          "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve(kStallBit | kInformativeBit);
  in.moved_before = true;
  const ProbeValueVerdict v = probeValueVerdict(in);
  CHECK(v.verdict);
  CHECK_FALSE(v.idle);
  CHECK(v.disarmed);
  CHECK_FALSE(v.cascade_batch);
}

TEST_CASE("group-with-an-earlier-moving-resolve-moves",
          "[probe_value_gate]") {
  // The closing re-solve is idle, an earlier one of the group was not.
  ProbeValueVerdictInput in = idleResolve(kStallBit | kInformativeBit);
  in.group_lp_idle = false;
  in.informative = true;
  in.moved_before = true;
  const ProbeValueVerdict v = probeValueVerdict(in);
  CHECK(v.verdict);
  CHECK_FALSE(v.idle);
  CHECK_FALSE(v.cascade_batch);
  CHECK_FALSE(v.disarmed);
  CHECK(v.group_lp_idle);  // the next group starts idle
}

TEST_CASE("closing-resolve-that-moves-makes-the-group-move",
          "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve(kStallBit | kInformativeBit);
  in.optimal = false;
  in.informative = true;
  in.moved_before = true;
  const ProbeValueVerdict v = probeValueVerdict(in);
  CHECK(v.verdict);
  CHECK_FALSE(v.idle);
  CHECK_FALSE(v.cascade_batch);
  CHECK_FALSE(v.disarmed);
  CHECK(v.group_lp_idle);
}
