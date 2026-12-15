// -----------------------------------------------------------------------------
/// @file
/// @brief  The decision-value gate of the complementarity probe pass
///         (beers::mip::probeValueVerdict) on hand-made re-solve outcomes:
///         when a base re-solve is LP-idle (Optimal, few iterations, the
///         checkpoint's objective), and how the gate groups re-solves,
///         withholds the verdict until the group's cascade is known, and
///         judges an LP-idle group moving.
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <cmath>

#include "beers/mip/ProbePass.h"
#include "catch.hpp"

using beers::mip::probeValueVerdict;
using beers::mip::ProbeValueVerdict;
using beers::mip::ProbeValueVerdictInput;

namespace {

// An LP-idle re-solve that closes an uninformative group of a pass whose
// base has not moved: Optimal after the idle iteration limit, at the
// checkpoint's objective.
ProbeValueVerdictInput idleResolve() {
  ProbeValueVerdictInput in;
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

// The verdict on such a group is the re-solve's own LP-idle test.
bool lpIdle(ProbeValueVerdictInput in) {
  REQUIRE(in.group_lp_idle);
  REQUIRE(in.group_closed);
  REQUIRE_FALSE(in.informative);
  REQUIRE_FALSE(in.moved_before);
  const ProbeValueVerdict v = probeValueVerdict(in);
  REQUIRE(v.verdict);
  return v.idle;
}

}  // namespace

// ---------------------------------------------------------------------------
// The LP-idle test of one re-solve.
// ---------------------------------------------------------------------------

TEST_CASE("idle-resolve-at-the-iteration-limit", "[probe_value_gate]") {
  CHECK(lpIdle(idleResolve()));
}

TEST_CASE("one-iteration-over-the-limit-moves", "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve();
  in.iterations = in.idle_iterations + 1;
  CHECK_FALSE(lpIdle(in));
}

TEST_CASE("zero-iteration-limit-takes-only-a-zero-iteration-resolve",
          "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve();
  in.idle_iterations = 0;
  in.iterations = 0;
  CHECK(lpIdle(in));
  in.iterations = 1;
  CHECK_FALSE(lpIdle(in));
}

TEST_CASE("resolve-not-optimal-moves", "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve();
  in.optimal = false;
  CHECK_FALSE(lpIdle(in));
}

TEST_CASE("objective-at-the-absolute-tolerance-is-idle",
          "[probe_value_gate]") {
  // |z| < 1: the tolerance is 1e-9; the boundary itself is idle.
  ProbeValueVerdictInput in = idleResolve();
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
  ProbeValueVerdictInput in = idleResolve();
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
    ProbeValueVerdictInput in = idleResolve();
    in.objective = sign * 1e6;
    in.base_objective = sign * (1e6 - 0.9e-3);
    CHECK(lpIdle(in));
    in.base_objective = sign * (1e6 - 1.1e-3);
    CHECK_FALSE(lpIdle(in));
  }
}

// ---------------------------------------------------------------------------
// Groups of re-solves.
// ---------------------------------------------------------------------------

TEST_CASE("open-group-withholds-the-verdict", "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve();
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
      probeValueVerdict(idleResolve());
  CHECK(v.verdict);
  CHECK(v.idle);
  CHECK(v.group_lp_idle);
  CHECK_FALSE(v.cascade_batch);
  CHECK_FALSE(v.disarmed);
}

TEST_CASE("informative-idle-group-moves", "[probe_value_gate]") {
  ProbeValueVerdictInput in = idleResolve();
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
  ProbeValueVerdictInput in = idleResolve();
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
  ProbeValueVerdictInput in = idleResolve();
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
  ProbeValueVerdictInput in = idleResolve();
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
