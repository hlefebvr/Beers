// Tolerances and kernel parameters of the pinlp sparse dual simplex.
// Available under the MIT License; see LICENSE.
//
// See pin_engine_design.md, sections 3-6.  All tolerances are absolute and
// in original (unscaled) units.  The parameters are plain members so a test
// can override them on one solver instance.
#ifndef LP_IFACE_PIN_TOLERANCES_H_
#define LP_IFACE_PIN_TOLERANCES_H_

#include <cstdint>

namespace pinlp {

// "Touched, value cancelled" marker stored in an IndexedVector slot whose
// value became exactly zero while its index stays listed.
constexpr double kCancelled = 1e-300;

struct Tolerances {
  // Simplex.
  double primal = 1e-7;
  double dual = 1e-7;
  double candidate = 1e-9;
  double alphaConsistency = 1e-7;
  double weightMin = 1e-12;

  // Sparse numerical linear algebra.
  double drop = 1e-14;                // entries below are dropped (LU, etas, pack)
  double updatePivot = 1e-9;          // |eta_p| below refuses an update
  double pivotThreshold = 0.1;        // Markowitz threshold u
  double pivotThresholdRaised = 0.5;  // u after an accuracy failure
  double absPivotRelative = 1e-11;    // absPivotTol = this * max(1, max|A11|)
  int searchLimit = 4;                // Markowitz candidates examined
  double denseSwitch = 0.35;          // dense tail when nnzA > this * rA * cA
  int denseMinSize = 8;               // ... and the active block has >= 8 columns

  // Solve path choice.
  double hyperRhsDensity = 0.05;  // hyper-sparse only for rhs density below
  double hyperEnter = 0.10;       // enter hyper-sparse when predicted < this
  double hyperLeave = 0.15;       // leave hyper-sparse when predicted > this
  double predictorAlpha = 0.2;    // weight of the newest result density
  double dfsAbortFraction = 0.1;  // DFS aborts after this * nnz(view) edges

  // Indexed vectors switch to dense mode above this fill.
  double indexedFill = 0.3;

  // Eta file and refactor triggers.
  int maxUpdates = 64;
  double workTrigger = 2.0;  // E > workTrigger * (F + nnz(A[:,S]))
  // row-index pool > this * (F + m) forces a refactor
  double rowIndexPoolTrigger = 16.0;
  double rowIndexEtaFactor = 4.0;    // sparse eta BTRAN when E > this * m ...
  int rowIndexMinUpdates = 16;       // ... or t > this
  double rowIndexRhsDensity = 0.05;  // ... and the rhs density is below

  // Refactor policy (pin_engine_design.md, section 5): the update cap
  // maxUpdates, the work factor and the row-index pool trigger; drift is
  // measured and handled by fresh values from the current factor, never by
  // shortening epochs.  The cost rule (kappa (t S_t - P_t) >= R,
  // t >= refactorMinUpdates) only ends epochs extended past the cap
  // (below).
  // The update cap maxUpdates ends a Forrest-Tomlin or
  // full PFI epoch only once the cost rule is due (kappa (t S_t - P_t) >= R: the
  // update overhead of the epoch has paid a rebuild) or at
  // extendMaxUpdates.  The rule never ends an epoch before maxUpdates, so
  // it only lengthens epochs whose rebuild (R in work units) outweighs
  // their update overhead: large bases.  Compact PFI epochs keep the cap
  // (they pay expansion passes over the dirty positions that the eta work
  // does not count).  Env HBS_PIN_REFACTOR_EXTEND_MAX.
  int extendMaxUpdates = 256;
  // ... on epochs whose build part of R is at least this (work units,
  // ~2.5 cycles each: 3e6 ~ 3 ms).  Below it the cap stays: on mid-size
  // bases longer epochs mostly move the pivot path.  Env
  // HBS_PIN_REFACTOR_EXTEND_MIN.
  double extendMinBuild = 3e6;
  // Below extendMinBuild an FT or full PFI epoch still runs past the
  // cap while its update overhead stays small against its build part B
  // (the factor build alone: past the cap the engine recomputes x and d
  // every 64 iterations anyway, so a longer epoch saves B, not R):
  // kappa (t S_t - P_t) < min(1, extendRelative (t / maxUpdates)^2) B, on
  // epochs with B >= extendRelativeFloor.  At the cap this asks for an
  // overhead below B / 16, i.e. a break-even epoch of >= 256 updates under
  // linear eta growth.  The floor keeps small and mid-size LPs on the cap
  // (their builds stay below it); the rule pays on larger builds.
  double extendRelative = 1.0 / 16;
  double extendRelativeFloor = 2.5e5;
  int refactorMinUpdates = 4;
  double kappaAlpha = 0.1;  // EWMA weight of the newest sample
  // Unit weights of the build cost R in eta-work units (one unit = one eta
  // entry or slot visited in an eta pass, about 2.5 cycles).  Calibrated
  // once from the refactor / minor-build / recompute / verify cycle
  // counters of replay traces, then fixed: cycles per counted item / cycles
  // per unit; the Markowitz phase as pivots + Schur entries by least
  // squares.
  double refactorWeightEntry = 2.8;          // per Schur entry updated
  double refactorWeightPivot = 270.0;        // per Markowitz pivot
  double refactorWeightSingleton = 40.0;     // per singleton pivot
  double refactorWeightDensePivot = 410.0;   // per dense-tail pivot
  double refactorWeightInput = 10.5;         // per minor input entry (input, compaction, views)
  double refactorWeightRow = 20.0;           // per row (classification, epoch maps)
  double refactorWeightRecompute = 1.0;      // per recompute / verify entry ...
  double refactorWeightRecomputeRow = 52.0;  // ... plus per row (LS fit)
  // Test knobs (stress extremes): R is scaled by refactorCostScale (0: the
  // rule fires at every t >= refactorMinUpdates); kappa >= 0 overrides the
  // measured hit factor (0: never by the rule, epochs run to the cap).
  double refactorCostScale = 1.0;
  double refactorKappaOverride = -1.0;

  // Forrest-Tomlin epochs: refactor when the dead base
  // entries exceed ftDeadFraction (F + nnz(A[:,S])), a row-eta multiplier
  // exceeds ftMultLimit, or the running |det(M_t) / det(M_0)| leaves
  // [1 / ftDetRange, ftDetRange]; bordering growth max(32, k0 / 4).
  double ftDeadFraction = 0.5;
  // 1e4: FT eliminates without pivoting, and larger multipliers raised the
  // primal drift at refactor by orders of magnitude over PFI.
  double ftMultLimit = 1e4;
  double ftDetRange = 1e12;
  // Per-epoch mode selection: FT iff ratio >= ftEnterRatio and eta
  // share >= ftEnterShare; leave iff ratio < ftLeaveRatio or share <
  // ftLeaveShare; decided once >= ftAutoMinUpdates updates were seen.
  double ftEnterRatio = 8.0, ftEnterShare = 0.10;
  double ftLeaveRatio = 4.0, ftLeaveShare = 0.05;
  int ftAutoMinUpdates = 16;
  // Auto mode starts epochs in FT while undecided when the minor has
  // at least this many pivots (0: off); smaller minors stay sampled.  Env
  // HBS_PIN_FT_LARGE.
  int ftLargeMinor = 15000;
  // Weight of the newest epoch in the per-mode moving averages of ratio and
  // share that the rule compares (1: the previous epoch alone).
  double ftAutoAlpha = 0.25;
};

}  // namespace pinlp

#endif
