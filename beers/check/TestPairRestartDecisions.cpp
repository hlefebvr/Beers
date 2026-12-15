// -----------------------------------------------------------------------------
/// @file
/// @brief  The restart decisions of models with complementarity pairs on
///         hand-made inputs: the gate of the incumbent-triggered restart
///         (beers::mip::incumbentTriggerDue) and the thresholds of the
///         incumbent cutoff check (cutoffCheckIntegersDecide,
///         cutoffCheckPairsDecide, cutoffCheckVerdict).
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <cmath>

#include "beers/mip/PairRestartState.h"
#include "catch.hpp"
#include "lp_data/HConst.h"

using beers::mip::CutoffCheckInput;
using beers::mip::cutoffCheckIntegersDecide;
using beers::mip::cutoffCheckPairsDecide;
using beers::mip::cutoffCheckVerdict;
using beers::mip::CutoffCheckVerdict;
using beers::mip::IncumbentTriggerInput;
using beers::mip::incumbentTriggerDue;

namespace {

// A pair model with integer columns under bilevel_mixed_pair_restarts whose
// rebuild came back unchanged, at the gap share exactly: the incumbent
// moved from 100 to 75 against a tree-start gap of 100.
IncumbentTriggerInput dueMixed() {
  IncumbentTriggerInput in;
  in.submip = false;
  in.mixed = true;
  in.pair_restarts = true;
  in.pure_pair = false;
  in.allow_restart = true;
  in.presolve_off = false;
  in.rebuild_stalled = true;
  in.incumbent_restarts = 0;
  in.ref_ub = 100.0;
  in.ref_lb = 0.0;
  in.upper_bound = 75.0;
  in.pruned_treeweight = 0.0;
  return in;
}

// The same tree on a pure-pair model under bilevel_pair_restarts.
IncumbentTriggerInput duePure() {
  IncumbentTriggerInput in = dueMixed();
  in.mixed = false;
  in.pure_pair = true;
  in.rebuild_stalled = false;
  return in;
}

// A check that counted 20 open pairs, one resolved, with probing on, a
// finite cutoff and budget left.
CutoffCheckInput probeCheck() {
  CutoffCheckInput in;
  in.open_pairs = 20;
  in.resolved_pairs = 1;
  in.root_probing = true;
  in.upper_limit = 50.0;
  in.probe_spent = 0.0;
  return in;
}

}  // namespace

// ---------------------------------------------------------------------------
// The incumbent trigger.
// ---------------------------------------------------------------------------

TEST_CASE("gap-share-boundary", "[pair_restart_decisions]") {
  // 0.25 of the tree-start gap closed is due; any less is not.
  for (IncumbentTriggerInput in : {dueMixed(), duePure()}) {
    CHECK(incumbentTriggerDue(in));
    in.upper_bound = std::nextafter(75.0, 100.0);
    CHECK_FALSE(incumbentTriggerDue(in));
  }
}

TEST_CASE("gap-share-is-relative-to-the-tree-start-gap",
          "[pair_restart_decisions]") {
  // Gap 4 (from -2 to 2): closing 1 is due, 0.9 is not.
  IncumbentTriggerInput in = dueMixed();
  in.ref_ub = 2.0;
  in.ref_lb = -2.0;
  in.upper_bound = 1.0;
  CHECK(incumbentTriggerDue(in));
  in.upper_bound = 1.1;
  CHECK_FALSE(incumbentTriggerDue(in));
}

TEST_CASE("sub-mip-is-never-due", "[pair_restart_decisions]") {
  for (IncumbentTriggerInput in : {dueMixed(), duePure()}) {
    in.submip = true;
    CHECK_FALSE(incumbentTriggerDue(in));
  }
}

TEST_CASE("pure-pair-model-needs-bilevel-pair-restarts",
          "[pair_restart_decisions]") {
  IncumbentTriggerInput in = duePure();
  in.pair_restarts = false;
  CHECK_FALSE(incumbentTriggerDue(in));
  // The mixed policy does not read bilevel_pair_restarts.
  in = dueMixed();
  in.pair_restarts = false;
  CHECK(incumbentTriggerDue(in));
}

TEST_CASE("model-neither-mixed-nor-pure-pair-is-never-due",
          "[pair_restart_decisions]") {
  IncumbentTriggerInput in = duePure();
  in.pure_pair = false;
  CHECK_FALSE(incumbentTriggerDue(in));
}

TEST_CASE("restarts-off-is-never-due", "[pair_restart_decisions]") {
  for (IncumbentTriggerInput in : {dueMixed(), duePure()}) {
    in.allow_restart = false;
    CHECK_FALSE(incumbentTriggerDue(in));
  }
}

TEST_CASE("presolve-off-is-never-due", "[pair_restart_decisions]") {
  for (IncumbentTriggerInput in : {dueMixed(), duePure()}) {
    in.presolve_off = true;
    CHECK_FALSE(incumbentTriggerDue(in));
  }
}

TEST_CASE("stalled-rebuild-stops-the-pure-pair-trigger-only",
          "[pair_restart_decisions]") {
  IncumbentTriggerInput in = duePure();
  in.rebuild_stalled = true;
  CHECK_FALSE(incumbentTriggerDue(in));
  in = dueMixed();
  REQUIRE(in.rebuild_stalled);
  CHECK(incumbentTriggerDue(in));
}

TEST_CASE("cap-of-two-incumbent-restarts", "[pair_restart_decisions]") {
  for (IncumbentTriggerInput in : {dueMixed(), duePure()}) {
    in.incumbent_restarts = 1;
    CHECK(incumbentTriggerDue(in));
    in.incumbent_restarts = 2;
    CHECK_FALSE(incumbentTriggerDue(in));
  }
}

TEST_CASE("no-incumbent-at-tree-start-is-never-due",
          "[pair_restart_decisions]") {
  for (IncumbentTriggerInput in : {dueMixed(), duePure()}) {
    in.ref_ub = kHighsInf;
    CHECK_FALSE(incumbentTriggerDue(in));
  }
}

TEST_CASE("pure-pair-tree-weight-limit-is-half", "[pair_restart_decisions]") {
  IncumbentTriggerInput in = duePure();
  in.pruned_treeweight = std::nextafter(0.5, 0.0);
  CHECK(incumbentTriggerDue(in));
  in.pruned_treeweight = 0.5;
  CHECK_FALSE(incumbentTriggerDue(in));
}

TEST_CASE("mixed-tree-weight-limit-is-a-tenth", "[pair_restart_decisions]") {
  IncumbentTriggerInput in = dueMixed();
  in.pruned_treeweight = std::nextafter(0.1, 0.0);
  CHECK(incumbentTriggerDue(in));
  in.pruned_treeweight = 0.1;
  CHECK_FALSE(incumbentTriggerDue(in));
}

TEST_CASE("tree-start-gap-must-be-positive", "[pair_restart_decisions]") {
  for (IncumbentTriggerInput in : {dueMixed(), duePure()}) {
    // Gap 0: any improvement would close the whole of it.
    in.ref_lb = in.ref_ub;
    CHECK_FALSE(incumbentTriggerDue(in));
    in.ref_lb = in.ref_ub + 10.0;
    CHECK_FALSE(incumbentTriggerDue(in));
  }
}

// ---------------------------------------------------------------------------
// The incumbent cutoff check.
// ---------------------------------------------------------------------------

TEST_CASE("integer-share-boundary", "[pair_restart_decisions]") {
  CHECK(cutoffCheckIntegersDecide(10.0));
  CHECK(cutoffCheckIntegersDecide(100.0));
  CHECK_FALSE(cutoffCheckIntegersDecide(std::nextafter(10.0, 0.0)));
  CHECK_FALSE(cutoffCheckIntegersDecide(0.0));
}

TEST_CASE("pair-share-boundary", "[pair_restart_decisions]") {
  // A tenth of the open pairs: 2 of 20, 1.5 of 15.
  CHECK(cutoffCheckPairsDecide(2, 20));
  CHECK_FALSE(cutoffCheckPairsDecide(1, 20));
  CHECK(cutoffCheckPairsDecide(2, 15));
  CHECK_FALSE(cutoffCheckPairsDecide(1, 15));
  CHECK(cutoffCheckPairsDecide(1, 1));
  CHECK_FALSE(cutoffCheckPairsDecide(0, 1));
}

TEST_CASE("resolved-share-decides-before-a-pass", "[pair_restart_decisions]") {
  CutoffCheckInput in = probeCheck();
  in.resolved_pairs = 2;
  CHECK(cutoffCheckVerdict(in) == CutoffCheckVerdict::kDecides);
  // Whatever the probe could do.
  in.root_probing = false;
  CHECK(cutoffCheckVerdict(in) == CutoffCheckVerdict::kDecides);
}

TEST_CASE("without-root-probing-the-check-keeps-the-tree",
          "[pair_restart_decisions]") {
  CutoffCheckInput in = probeCheck();
  in.root_probing = false;
  CHECK(cutoffCheckVerdict(in) == CutoffCheckVerdict::kUndecided);
}

TEST_CASE("without-a-cutoff-the-check-keeps-the-tree",
          "[pair_restart_decisions]") {
  CutoffCheckInput in = probeCheck();
  in.upper_limit = kHighsInf;
  CHECK(cutoffCheckVerdict(in) == CutoffCheckVerdict::kUndecided);
}

TEST_CASE("spent-probe-budget-lets-the-restart-go-ahead",
          "[pair_restart_decisions]") {
  // The budget is 5 (seconds or work units): the check cannot look and the
  // restart goes ahead as without the check.
  CutoffCheckInput in = probeCheck();
  in.probe_spent = 5.0;
  CHECK(cutoffCheckVerdict(in) == CutoffCheckVerdict::kDecides);
  in.probe_spent = std::nextafter(5.0, 0.0);
  CHECK(cutoffCheckVerdict(in) == CutoffCheckVerdict::kProbe);
}

TEST_CASE("budget-left-runs-the-probe-pass", "[pair_restart_decisions]") {
  CHECK(cutoffCheckVerdict(probeCheck()) == CutoffCheckVerdict::kProbe);
}
