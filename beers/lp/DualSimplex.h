// Sparse dual simplex of Beers LP: resident engine with structure-aware warm
// solves and copy checkpoints.
// Available under the MIT License; see LICENSE.
//
// Design: beers_lp_design.md in the bilevel docs (sections 1, 6-11).
//
// Form: min c^T x + offset, A x - s = 0, bounds on x and on the
// row activities s; logical column of row i is -e_i, its reduced cost is
// the row dual y_i.  All internal data are in the power-of-two scaled space
// of LpData; tolerances are per variable (tolP / scale, tolD * scale)
// so that every check corresponds to 1e-7 in ORIGINAL units, and every
// export (values, duals, objective, Farkas ray, basis) is in original units.
//
// Objective sense: a maximize model is solved as min -c^T x - offset
// (LpData negates costs and offset at load).  The public boundary works
// in the caller's sense: cost edits and Request::cutoff come in it (the
// cutoff of a maximize model is met when the upper bound falls below
// it), and the objective, dualBound, row duals, reduced costs and
// colCost go out in it (negated at the export functions and in
// Result).  Values, the basis, the Farkas ray (a property of the rows and
// bounds only), the primal ray (a direction, improving in either sense),
// infeasibility magnitudes and the tableau queries carry no sign of the
// sense.  The internal state (state(), checkpoints and
// freshReducedCostRatio) stays in the minimisation sense.
//
// Entry points:
//  - load(model): immutable data, eligible partition, factor workspace.
//  - solveFromBasis(basis, request): cold start: install statuses, factor,
//    recompute x_B and d from scratch, exact DSE weights (unit weights when
//    requested), fix dual infeasibility
//    (flip boxed, shift the rest), iterate.
//  - solve(edits, request): warm start after bound edits (design section 10):
//    edited nonbasics move to the endpoint their d sign demands (one batched
//    FTRAN for all moves), basic edits only re-mark infeasibility; duals are
//    never reconstructed.  With no infeasibility the solve returns Optimal
//    without pricing (zero-pivot path).  edits.full diffs all bounds
//    against the state (used after a snapshot switch).
//  - cost edits: Edits::costs / colCost change the LP costs of the
//    state (applied before the bound edits): nonbasic d_j moves by the
//    change, basic changes move y (one BTRAN + PRICE).  With the edited
//    state primal feasible and dual infeasible the solve runs primal phase
//    2 (primalPhase2: maintained dual-infeasible candidate set, Devex
//    pricing, Harris ratio test with bound flips, lazy bound perturbation
//    against degeneracy) and ends through the dual loop's Optimal exit
//    (same verification); otherwise the dual path repairs the wrong signs
//    (flip boxed, cost-shift the rest).  Request::method overrides.
//  - Method::kPrimal (cold or warm): the primal simplex from any basis,
//    primal phase 1 (PrimalPhase1.cpp) from a primal infeasible state.
//  - checkpoint(cp) / activate(cp): copy of DualState + FactorMark.
//    activate restores the vectors exactly, truncates the eta file when the
//    mark is valid (else refactors the checkpoint's basis; values are kept
//    as copied), and applies the eligible-partition diff.
//
// Results: Result (status, reason, objective in original units incl.
// offset, iterations).  Cutoff claims use the exact Lagrangian bound with
// original costs, Infeasible claims a Farkas ray that proves the LP
// infeasible even with every bound relaxed by tolP, verified with a
// rigorous rounding margin; the ray is exported negated
// (w = -ybar).
#ifndef BEERS_LP_DUAL_SIMPLEX_H_
#define BEERS_LP_DUAL_SIMPLEX_H_

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <string>
#include <functional>
#include <vector>

#include "beers/lp/LpTypes.h"
#include "beers/lp/BasisFactor.h"
#include "beers/lp/DualState.h"
#include "beers/lp/ExactSign.h"
#include "beers/lp/IndexedVector.h"
#include "beers/lp/LpData.h"
#include "beers/lp/Config.h"
#include "beers/lp/Decline.h"
#include "beers/lp/RatioTest.h"
#include "beers/lp/Tolerances.h"

// Force-inline for the loop steps of DualSimplex::iterate (see there).
#if defined(__GNUC__) || defined(__clang__)
#define BEERS_LP_LOOP_STEP inline __attribute__((always_inline))
#elif defined(_MSC_VER)
#define BEERS_LP_LOOP_STEP __forceinline
#else
#define BEERS_LP_LOOP_STEP inline
#endif

namespace beers { namespace lp {

struct BoundEdit {
  LpIndex index;
  double lower;
  double upper;
};

// Cost edit of a structural column: its new cost, original units, the
// model's sense.
struct CostEdit {
  LpIndex index;
  double cost;
};

// Bound and cost edits since the last solve (original units).  full = true:
// the engine compares all bounds in the four arrays with its state instead.
// colCost != nullptr: the engine compares all n costs with its state (the
// cost analogue of full, after a snapshot switch) and ignores costs.  Cost
// edits are applied before the bound edits.
struct Edits {
  std::vector<BoundEdit> cols;
  std::vector<BoundEdit> rows;
  std::vector<CostEdit> costs;
  bool full = false;
  const double* colLower = nullptr;
  const double* colUpper = nullptr;
  const double* rowLower = nullptr;
  const double* rowUpper = nullptr;
  const double* colCost = nullptr;
  bool hasCostEdits() const { return !costs.empty() || colCost != nullptr; }
  void clear() {
    cols.clear();
    rows.clear();
    costs.clear();
    full = false;
    colLower = colUpper = rowLower = rowUpper = colCost = nullptr;
  }
};

// Simplex method at the entry of a solve.  kAuto: primal phase 2
// when the edited state is primal feasible and its cost edits left a
// wrong-signed reduced cost, else dual.  kDual: dual path always (cost-edit
// wrong signs repaired by flips / cost shifts).  kPrimal: the primal
// simplex from any state: primal phase 1 (PrimalPhase1.cpp) when the state
// is primal infeasible, then primal phase 2 whenever the state is dual
// infeasible (also without cost edits, e.g. a restored state); cold starts
// take the given basis or the slack basis.  kPrimalIfFeasible: primal
// phase 2 as kPrimal when the state is primal feasible, else the dual
// path as kAuto (a cold start needs a valid basis; without one it is
// kAuto).
enum class Method : uint8_t { kAuto = 0, kDual, kPrimal, kPrimalIfFeasible };

struct Request {
  // Objective cutoff incl. offset, in the model's sense (minimise: stop
  // once the lower bound exceeds it; maximise: once the upper bound falls
  // below it).  kLpInf = none in either sense.
  double cutoff = kLpInf;
  LpCount iterationLimit = kLpCountInf;  // per solve
  double timeLimit = kLpInf;             // seconds per solve
  // Iteration solve work (the units of BasisFactor::iterationWork) this
  // solve may spend: the solve ends at the first iteration that starts
  // with at least this much spent, as at an iteration limit
  // (Result::workStop).  The stop is deterministic: it reads no clock.
  double workLimit = kLpInf;
  const std::atomic<bool>* interrupt = nullptr;
  Method method = Method::kAuto;
  // The Optimal exit measures the dual infeasibility for the caller
  // (Result::dualInfeasibility); false: the caller reads no measure.
  bool measureDual = true;
  // The entry perturbation (Config::entryPerturb) also when this solve
  // enters from a basis (solveFromBasis), as Config::perturbColdSolves does
  // for every solve: for a caller whose cold entry continues a warm
  // sequence of solves rather than restoring another node's state.
  bool perturbColdEntry = false;
  // A solve of an engine with the approximate weight update
  // (Config::weightUpdate 2) that reaches this many iterations of the dual
  // loop continues with the exact dual steepest-edge update (the tau
  // FTRAN) to its end, from exact weights seeded at its current basis.  At
  // 0 the whole solve runs the exact update from the weights it enters
  // with (no seeding: a start from a basis has just seeded them).  The
  // approximate update is the cheaper one per iteration and prices well
  // over the few hundred pivots of a warm re-solve; over a cold start or a
  // long solve its weights lose the edge norms and the solve takes a
  // multiple of the exact rule's iterations.  The next solve starts with
  // the approximate update again, from the weights this one leaves.
  LpCount exactWeightsAfter = kLpCountInf;
  // A poll of the caller's own interrupt protocol, called once per
  // iteration at the iteration's limit checks (dual loop, primal phase 1
  // and phase 2) with the iterations of this solve so far: true ends the
  // solve as Interrupted at that check, as the interrupt flag does.
  // nullptr: no poll.  The engine's own work counters (BasisFactor::
  // iterationWork) are current when it is called.
  bool (*poll)(void* data, LpCount iterations) = nullptr;
  void* pollData = nullptr;
};

// objective (original units, offset included, in the model's sense; the
// text below is written for minimisation, a maximize model exports the
// negated values: bounds are upper bounds, Infeasible is -inf, Unbounded
// +inf, a missing bound +inf) by status:
//  - Optimal: c^T x + offset recomputed from the verified point; a bound
//    up to the tolerances (objectiveIsBound = true).
//  - Cutoff: the verified Lagrangian bound L(y) > cutoff, shift-free;
//    objectiveIsBound = true, dualBound = objective.
//  - IterationLimit / TimeLimit: L(y) of the current basis (fresh y, the
//    ORIGINAL costs, shifts charged) when finite: objectiveIsBound = true,
//    dualBound = objective.  When some selected bound is infinite there is
//    no bound: objective = -inf, objectiveIsBound = false.  The shifted
//    incremental objective is never exported.
//  - Infeasible: +inf (objectiveIsBound = true).
//  - Unbounded (primal phase 2 only): -inf (objectiveIsBound = false); the
//    point is verified primal feasible and the ray improving and unblocked,
//    in exact arithmetic (primalRay exports it).
//  - Interrupted: as IterationLimit / TimeLimit.
//  - Unreliable / NotSolved: not meaningful (objectiveIsBound = false).
// A tree may use objective as the node's dual bound iff objectiveIsBound.
// At Cutoff and at limits with objectiveIsBound, colDual / rowDual export
// the duals of that bound: rowDual = y, colDual = c_j - y^T a_j with the
// original costs (nonzero on basic shifted variables), so that
// L(y) = offset + sum_j min(d_j l_j, d_j u_j) + sum_i min(y_i rl_i, y_i ru_i)
// holds for the exported values.
struct Result {
  Status status = Status::kNotSolved;
  Decline reason = Decline::kNone;
  double objective = kLpInf;  // see above
  bool objectiveIsBound = false;
  double dualBound = -kLpInf;  // L(y) when computed (Cutoff, limits)
  LpCount iterations = 0;
  bool zeroPivot = false;  // returned without pricing
  bool hasRay = false;
  double seconds = 0;
  // Optimal exits measured by the exit scan: the largest wrong-sign
  // reduced cost of a nonbasic (non-fixed) variable, original units (the
  // dual part of infeasibilities() on the returned state); -1 not measured.
  double dualInfeasibility = -1;
  // IterationLimit only: the engine's own cap ended the solve (50 (n + m)
  // + 10000 iterations of the dual loop, or of one primal phase-2 run),
  // not Request::iterationLimit.  The basis is valid as at any limit.
  bool internalCap = false;
  // IterationLimit only: Request::workLimit ended the solve, not its
  // iteration limit.  The basis is valid as at any limit.
  bool workStop = false;
  // The solve was answered by a restart after its first attempt declined
  // (Config::recoverDeclines): the step that answered and the reason of
  // the first attempt.  iterations counts every attempt.
  Recovery recovery = Recovery::kNone;
  Decline recoveredFrom = Decline::kNone;
  // Infeasible with a ray (hasRay), or Unbounded: what the ray proves
  // (ProofKind); kNone otherwise.  A tolerance claim (kTolerance) answers
  // a solve the recovery chain left without an answer; recovery is then
  // kStandalone.  An Infeasible claim of any rule whose ray needed an
  // infinite-side entry ignored by its rounding bound is kTolerance as well
  // (a label only: the claim is the same).
  ProofKind proof = ProofKind::kNone;
  // The recovery chain's restart through a pivot small only in the scaled
  // LP (DualSimplex::recover): 0 not run, 1 run without answering, 2 its
  // attempt answered the solve.
  int8_t smallPivotRestart = 0;
};

// kCarry: the DSE weights of variables that stay basic are carried
// from the live state (unit for the others, unit without a live state);
// never seeded exactly.
enum class WeightMode { kExactIfSmall = 0, kExact, kUnit, kCarry };

// Indices of the Counters arrays.  Counters::cycles: rdtsc per kernel.
enum KernelCycle : int {
  kCycRefactor = 0,  // refactor + recompute
  kCycChuzr,
  kCycBtran,  // BTRAN e_r
  kCycPrice,
  kCycRatio,       // ratio test
  kCycFtran,       // FTRAN a_q
  kCycTau,         // FTRAN tau
  kCycVerify,      // Optimal verification
  kCycEta,         // eta append
  kCycWeightSeed,  // DSE weight seeding
  kKernelCycleCount
};
// Counters::extraCycles: rdtsc outside the kernels (nested scopes count in
// both).
enum ExtraCycle : int {
  kXRemoveShifts = 0,
  kXPerturbAtEntry,
  kXPrimalCleanup,
  kXFixDualInfeasibility,
  kXFinish,
  kXActivate,
  kXCheckpoint,
  kXWarmEntry,  // warm-solve entry (edits, before iterate)
  kXColdEntry,  // cold-solve entry
  kXCleanupWrongSign,
  kXCutoffProven,
  kXFarkasProven,
  kXFlipFtran,
  kXUpdates,  // dual / primal / weight updates
  kXMarks,    // infeasibility marks + clears
  kXTiePerturb,
  kXRefactorFactor,  // refactorAndRecompute parts: factor, x_B, d,
  kXRefactorX,       // objective + marks
  kXRefactorD,
  kXRefactorObjective,
  kExtraCycleCount
};
// Counters::primalCycles: primal phase 2.
enum PrimalCycle : int {
  kPrimPricing = 0,
  kPrimFtran,       // FTRAN a_q
  kPrimRatio,       // ratio test
  kPrimBtranPrice,  // BTRAN e_r + PRICE
  kPrimTau,         // FTRAN tau
  kPrimUpdate,      // updates + eta
  kPrimCostEntry,   // cost-edit entry
  kPrimalCycleCount
};
// Counters::passCycles: per-solve pass anatomy.
enum PassCycle : int {
  kPassInstallRefactor = 0,  // install refactor + recompute
  kPassInstallEligible,      // install eligible partition
  kPassInstallWeights,
  kPassInstallDualRepair,
  kPassExchangeSolves,
  kPassExchangeFinish,  // exchange finish (recompute)
  kPassCutoffScreen,
  kPassEntryPerturbPrice,  // entry-perturbation BTRAN + PRICE
  kPassShiftRemovalPrice,  // shift-removal BTRAN + PRICE
  kPassFullVerify,
  kPassRefactorDuals,  // refactor d recompute (iterate only)
  kPassSpare,
  kPassCycleCount
};

struct Counters {
  int64_t solves = 0;
  int64_t coldSolves = 0;
  int64_t warmSolves = 0;
  int64_t zeroPivotSolves = 0;
  int64_t iterations = 0;
  int64_t boundFlips = 0;  // BFRT flips
  int64_t refactors = 0;
  int64_t refactorReasons[kRefactorReasonCount] = {};  // by RefactorReason
  int64_t accuracyFailures = 0;
  int64_t rejectedRows = 0;
  // Recovery restarts (Config::recoverDeclines) by step and by the
  // reason of the solve's first attempt: tried, answered (any status but
  // Unreliable), and the iterations of the restarts by step.
  int64_t recoveryTried[kRecoveryCount][kDeclineCount] = {};
  int64_t recoveryAnswered[kRecoveryCount][kDeclineCount] = {};
  int64_t recoveryIterations[kRecoveryCount] = {};
  int64_t rejectRefactors = 0;  // standalone: rejected rows retried from a fresh factor
  // The tolerance claim (DualSimplex::recover): solves the chain left
  // Unreliable that were answered Infeasible by a no-candidate row of the
  // standalone step whose ray passed the tolerance test (Result::proof
  // kTolerance, or kExact for a ray without an entry on an unbounded side
  // that the certified rule had refused).
  int64_t toleranceClaims = 0;
  // Restarts of the chain from the basis that pivots in an entry below
  // the candidate tolerance only in the scaled LP (noteSmallPivotStart),
  // and the solves they answered (also counted in recoveryAnswered under
  // step 3, whose result they report).
  int64_t smallPivotStarts = 0;
  int64_t smallPivotAnswered = 0;
  // Of the answered ones with a tolerance claim pending, those whose
  // point was proven only after the solve with tightened rows
  // (smallPivotRefutes).
  int64_t smallPivotTightened = 0;
  // Of the tolerance candidates, those that passed only with the small
  // multipliers of rows with a finite side kept (toleranceCandidate's second
  // pass), and those that passed only after rows of B^{-1} moved the
  // unbounded mass (toleranceMix).
  int64_t toleranceUndropped = 0;
  int64_t toleranceMixed = 0;
  // Answers with a proof (Result::proof) by kind: [0] Infeasible with a
  // ray, [1] Unbounded; indexed by ProofKind.
  int64_t proofs[2][kProofKindCount] = {};
  // Of those, the Infeasible answers reported kTolerance only because an
  // infinite-side entry was ignored by its rounding bound without being
  // exactly zero (certified or exact otherwise; farkasCheck).
  int64_t roundingSkipProofs = 0;
  int64_t costShifts = 0;
  int64_t shiftsEdit = 0;        // releases whose d sign wants an infinite side
  int64_t shiftsInstall = 0;     // dual infeasible at install / recompute
  int64_t shiftsRatio = 0;       // wrong-sign entering reduced cost
  int64_t shiftsPassed = 0;      // standalone: small-pivot candidates the step passed
  int64_t cleanupFlips = 0;      // boxed wrong-sign duals flipped at optimality
  int64_t boxedScans = 0;        // Optimal-exit boxed wrong-sign scans
  int64_t boxedScanHits = 0;     // scans that found an impact wrong sign
  int64_t boxedScanFlips = 0;    // flips made from those scans
  uint64_t boxedScanCycles = 0;  // scan cycles (excluding the flips)
  int64_t farkasRepairs = 0;      // ray entries cancelled through a row (farkasRepairColumn)
  int64_t unprovenRows = 0;      // rows rejected with a failing ray (certified rule only)
  // Infeasible claims by the absolute rule whose ray failed the
  // tolP-relaxed Farkas test (the claims the certified rule declines), and
  // finite failing rays the absolute rule refused too (violation or gap
  // within the row's tolerance, or a gap not resolved beyond rounding):
  // those rows are rejected as unproven.
  int64_t absoluteClaims = 0;
  int64_t absoluteRefused = 0;
  int64_t primalCleanups = 0;    // primal phase-2 runs after shift removal
  int64_t primalIterations = 0;
  // Cost edits and primal phase 2: edited columns (basic ones move y:
  // one BTRAN + PRICE per solve), solves with edits, phase-2 runs (entry /
  // cleanup after shift removal), their iterations and bound flips,
  // candidate set rebuilds (O(n + m) scans), zero steps, bound
  // perturbations placed and solves that removed some, unbounded claims.
  int64_t costEditSolves = 0;
  int64_t primalEntries = 0;
  int64_t primalColdInfeasible = 0;  // cold primal starts (kPrimal) whose installed vertex was infeasible
  // Primal phase 1: runs, iterations (also in primalIterations), full
  // recomputes of the phase-1 duals and Infeasible claims with a verified
  // ray.
  int64_t primalPhase1Runs = 0;
  int64_t primalPhase1Iterations = 0;
  int64_t primalPhase1Recomputes = 0;
  int64_t primalPhase1Infeasible = 0;
  int64_t primalRuns = 0;
  int64_t primalPhase2Iterations = 0;
  int64_t primalFlips = 0;
  int64_t primalRebuilds = 0;
  int64_t boundPerturbations = 0;
  int64_t unboundedClaims = 0;
  // Zero-cost recession rays: unblocked primal directions whose
  // cleaned ray costs nothing (the entering wrong sign is rounding noise of
  // y ~ 1e6-1e7): duals recomputed with iterative refinement (dualRefines),
  // exempted when still wrong-signed within tolD (rayExempts).
  int64_t rayExempts = 0;
  int64_t dualRefines = 0;
  // rdtsc cycles of primal phase 2 (PrimalCycle).
  uint64_t primalCycles[kPrimalCycleCount] = {};
  // Iteration anatomy: dual iterations with a zero dual step (dual
  // degenerate), with a zero primal step (primal degenerate), with at
  // least one BFRT flip; boxed columns moved by the entry perturbation's
  // dual-feasibility repair.
  int64_t tauSwitches = 0;  // cold solves switched to the approximate DSE update
  int64_t dualDegenerate = 0;
  int64_t primalDegenerate = 0;
  int64_t flipIterations = 0;
  int64_t perturbRepairShifts = 0;  // wrong signs after the entry perturbation shifted
  int64_t shiftRemovals = 0;
  int64_t sideFlipsAtStart = 0;  // boxed dual-infeasible nonbasics moved
  // Dual phase 1 by artificial bounds: bounds placed and solves that
  // placed any.
  int64_t artificialBounds = 0;
  int64_t artificialSolves = 0;
  // Auxiliary-problem dual phase 1 (dualPhase1 = 2): runs, iterations,
  // variables still dual infeasible at its end (shifted), and wrong signs
  // that triggered a run.
  int64_t phase1Runs = 0;
  int64_t phase1Iterations = 0;
  int64_t phase1Leftovers = 0;
  int64_t phase1FreeBoxRuns = 0;  // auxiliary phase-1 runs with every free column boxed
  int64_t phase1Resumes = 0;      // warm solves that resumed a phase 1 cut by the previous limit
  int64_t phase1Triggers = 0;
  // Wrong signs after a basis repair (singular columns replaced by
  // logicals) that were shifted instead of starting phase 1.
  int64_t repairShifts = 0;
  int64_t phase1ShiftSamples = 0;  // adaptive: solves measured on the shift path
  int64_t phase1Samples = 0;       // ... on the phase-1 path
  int64_t stalls = 0;
  int64_t perturbations = 0;
  int64_t tiePerturbations = 0;     // lazily perturbed tied candidates
  int64_t tiePinnedSkips = 0;       // ladder iterations skipped as pinned (tieStepPinned)
  int64_t tiePinnedLargeTies = 0;   // pins overruled (tiePinnedMaxFree)
  int64_t tieLadderIterations = 0;  // dual iterations with the tie ladder active
  int64_t tieLadderSolves = 0;      // solves in which the tie ladder engaged
  int64_t tieLadderGated = 0;       // solves run without it (tiePerturbedMinInfeas)
  int64_t perturbFreeAborts = 0;    // entry perturbations dropped (free column turned infeasible)
  int64_t perturbFreeSkips = 0;     // solves left unperturbed by the sticky free-column rule
  int64_t entryPerturbations = 0;   // solves perturbed at entry
  int64_t entryShifts = 0;          // ... columns shifted
  int64_t primalRefines = 0;        // refinePrimal steps that moved x_B
  int64_t cutoffChecks = 0;
  int64_t cutoffNoClaim = 0;      // ... L(y) not finite (infinite side)
  int64_t cutoffBelow = 0;        // ... finite L(y) at or below the cutoff
  int64_t cutoffClaims = 0;       // ... L(y) above the cutoff (Cutoff claims)
  int64_t cutoffPasses = 0;       // full L(y) passes (fresh y + d~ over all columns)
  int64_t cutoffPredicted = 0;    // full checks skipped by the failure estimate
  int64_t cutoffRefines = 0;      // ... whose unrefined y had no finite bound (refined)
  int64_t cutoffScreens = 0;      // cheap screens of the maintained bound
  int64_t cutoffScreenSkips = 0;  // ... that skipped the full check
  int64_t infeasibleChecks = 0;
  int64_t edits = 0;
  int64_t checkpoints = 0;
  int64_t activations = 0;
  int64_t activationRefactors = 0;
  int64_t freshChecks = 0;           // fresh x_B / d recomputations before Optimal
  int64_t weightSeeds = 0;
  // Solves that switched to the exact weight update
  // (Request::exactWeightsAfter).
  int64_t exactWeightSwitches = 0;
  int64_t priceRowsAscending = 0;  // dense-rho PRICE taken row-wise (bitwise column result)
  int64_t verifications = 0;       // Optimal verifications from fresh values
  int64_t verifyFailures = 0;      // ... that failed (refactor / Drift decline)
  int64_t verifyRefines = 0;       // solves that took refined duals after a second failure
  int64_t coldExchanges = 0;      // cold restores done by eta exchanges
  int64_t crashSwaps = 0;         // logicals replaced by the singleton crash at slack starts
  // rdtsc cycles per kernel (KernelCycle).
  uint64_t cycles[kKernelCycleCount] = {};
  // rdtsc cycles outside the kernels (ExtraCycle).
  uint64_t extraCycles[kExtraCycleCount] = {};
  // Row events: deleted
  // rows whose slack was nonbasic (one exchange each; refactor retries,
  // failures), refactors because a block slack (row appended after the
  // epoch) was chosen to leave, layouts the factor could not serve,
  // checkpoint activations across row sets (reconciliations) with the rows
  // they appended and dropped, and DSE weight BTRANs of appended rows.
  int64_t activeDeletes = 0;
  int64_t blockRefactors = 0, compactionRefactors = 0;
  int64_t reconciles = 0, reconcileAppends = 0, reconcileDrops = 0, reconcileActive = 0;
  // Per-solve pass anatomy, rdtsc (PassCycle).
  uint64_t passCycles[kPassCycleCount] = {};
  double maxDrift = 0;
  double maxDualDrift = 0;  // in units of the dual tolerance
};
static_assert(kKernelCycleCount == 10 && kExtraCycleCount == 20 && kPrimalCycleCount == 7 && kPassCycleCount == 12,
              "the report lines print these widths");

// Test hook: with the cross-check on, every incremental
// verification that answers (verifyIncremental) is followed by the full
// pass on the same state; the state, the verification base and the
// counters are restored afterwards, so the solve continues exactly as an
// unchecked one.  Totals over all engines of the process: comparisons,
// "unsound" (incremental accepted, full pass rejected) and "conservative"
// (incremental rejected, full pass accepted).  Off in the solver.
struct VerifyCrossCheckTotals {
  int64_t checks = 0, unsound = 0, conservative = 0;
};
void setVerifyCrossCheck(bool on);
VerifyCrossCheckTotals verifyCrossCheckTotals();

class DualSimplex {
 public:
  DualSimplex();

  // Loads the LP (bounds of the model become the current bounds; either
  // sense).  Bumps the generation; previous checkpoints become foreign.
  bool load(const LpModel& model, std::string* why = nullptr);
  // The same load on the table another engine built from the same model
  // (its data(), taken before any row event): the table is shared, not
  // copied, and everything else is set up as by load(model).  The table
  // must hold the model's matrix, costs, sense and offset as they are now;
  // colLower / colUpper are the model's current column bounds (original
  // units), which a load reads for its count of free columns.  The solver
  // state's bounds start as the table's: the first solve passes the
  // current ones in full (solveFromBasis with bounds, or Edits::full).
  bool load(const LpData& data, const double* colLower, const double* colUpper);
  bool loaded() const { return loaded_; }
  int numCol() const { return n_; }
  int numRow() const { return m_; }
  bool maximize() const { return maximize_; }
  uint64_t generation() const { return generation_; }
  // A number of this engine unique in the process (distinct engines never
  // share one, unlike their addresses over time).
  uint64_t serial() const { return serial_; }

  // Cold start from statuses (LpBasis col/row status; an invalid basis
  // means the slack basis).  bounds (optional) are installed first without
  // any pin algebra (the basis is rebuilt anyway).  request.method kPrimal
  // (any basis, also the slack basis) and kPrimalIfFeasible (a valid
  // basis): the install keeps every reduced-cost sign; when the installed
  // vertex is primal feasible, primal phase 2 runs from it and the dual
  // loop finishes (as a warm primal entry); otherwise kPrimal runs primal
  // phase 1 first, kPrimalIfFeasible the dual repair and loop as for any
  // cold start.
  Result solveFromBasis(const LpBasis& basis, const Request& request,
                           WeightMode weights = WeightMode::kExactIfSmall, const Edits* bounds = nullptr);
  // Installs a basis without iterating (factor, recompute, weights, dual
  // feasibility fix).  false: not factorable.
  bool installBasis(const LpBasis& basis, WeightMode weights, bool fixDual = true);
  // Warm solve after bound edits.
  Result solve(const Edits& edits, const Request& request);

  // Checkpoints.
  void checkpoint(Checkpoint& cp);
  bool activate(const Checkpoint& cp);
  // out = the full state of cp (checkpoints are lean, see DualState.h:
  // bounds and costs rebuilt against this model).
  void expandCheckpoint(const Checkpoint& cp, DualState& out) const;

  // ---- Row events (design section 10) ----
  // Appends k rows at the end (ORIGINAL units, row-wise: entries
  // [start[a], start[a + 1]) of index / value, bounds lower / upper).  The
  // new slacks are basic with value = row activity, y = 0, DSE weight
  // 1 + ||B^{-T} n_i||^2 (one BTRAN per row); values, duals and the other
  // weights are unchanged; no refactor (the factor eliminates the new
  // rows outside its epoch, see BasisFactor).  false: invalid data, nothing
  // changed.
  bool appendRows(int k, const double* lower, const double* upper, const LpIndex* start, const LpIndex* index,
                  const double* value);
  // Deletes the rows i with del[i] != 0 (order of the rest kept).  A
  // deleted row whose slack is nonbasic is first made basic by one exchange
  // on the current factor; then the rows and their basic slacks are
  // removed from the state and the LP (the factor keeps them as ghosts
  // until its next refactor).  Values of the remaining variables, duals
  // (unless a removed basic slack carried a cost shift) and weights are
  // unchanged.  false: an active row could not be exchanged; the state is
  // then invalid (the next solve needs a basis) but the LP is updated.
  bool deleteRows(const uint8_t* del);
  // Version of the live LP's row set (checkpoints of another version are
  // reconciled at activation).
  uint64_t layoutVersion() const { return lp_.version(); }
  // Statuses of a checkpoint mapped onto the live rows by row id (rows
  // appended since: basic; rows deleted since: dropped), native-style
  // (kBasic, kLower, kUpper, kZero), for a cold start when activation fails.
  void checkpointBasis(const Checkpoint& cp, LpBasis& out) const;
  // Reduced cost of v recomputed from the logical duals of s (structural
  // costs of the loaded LP, logical cost shifts ignored) in units of tolD_v,
  // in the minimisation sense:
  // what the edit path's freshReducedCost gives v when an edit unfixes it
  // (Engine::wrongSignedUnfixes).
  double freshReducedCostRatio(const DualState& s, int v) const {
    double dj = v >= n_ ? s.d[size_t(v)] : lp_.cost()[v];
    if (v < n_) {
      const int32_t* const cs = lp_.colStart();
      const int32_t* const ri = lp_.rowIndex();
      const double* const cv = lp_.colValue();
      for (int32_t e = cs[v]; e < cs[v + 1]; ++e) dj -= s.d[size_t(n_ + ri[e])] * cv[e];
    }
    return dj / tolD_[size_t(v)];
  }
  // The variables (structurals, then logicals) whose bounds in s differ
  // from the given ones (original units, as Edits carry them): the bound
  // edits a solve of s at those bounds applies (Engine::boundDifferences).
  int64_t boundDifferences(const DualState& s, const double* colLower, const double* colUpper,
                           const double* rowLower, const double* rowUpper) const;

  // ---- exports (original units, the model's sense) ----
  bool hasState() const { return state_.valid; }
  double objective() const { return toCaller(lastObjective_); }
  // Lagrangian bound L(y) (original units, offset included) of the last
  // Cutoff claim or limit status (-inf when none; maximise: an upper
  // bound, +inf when none); see Result.
  double dualBound() const { return toCaller(lastDualBound_); }
  // True when colDual / rowDual currently export the duals of dualBound()
  // (after Cutoff / limits) instead of the basis duals.
  bool boundDualsExported() const { return exportBoundDuals_; }
  double colValue(int j) const;
  double rowValue(int i) const;
  double colDual(int j) const;  // reduced cost c_j - a_j^T y
  // Current LP cost of structural j (original units, cost edits applied,
  // shifts / perturbations excluded).
  double colCost(int j) const { return toCaller(baseCost_[size_t(j)] / scale_[size_t(j)]); }
  double rowDual(int i) const;  // y_i
  // One step of iterative refinement of the basic primal values after a
  // solve: the residual of every row (A x - s, structurals and logicals at
  // their current values) in long double, solved back through the current
  // factor, x_B corrected.  For an answer whose point is checked against
  // absolute tolerances in original units (an auxiliary LP's).  false
  // without a factor or a valid state, or when nothing moved.
  bool refinePrimal();
  void getColValues(std::vector<double>& out) const;
  void getRowValues(std::vector<double>& out) const;
  void getColDuals(std::vector<double>& out) const;
  void getRowDuals(std::vector<double>& out) const;
  void getBasis(LpBasis& basis) const;
  // Farkas multipliers w = -ybar of the last Infeasible result (sparse,
  // original row space).
  bool farkasRay(LpSparseVector& ray) const;
  // The same ray as its entries (distinct rows, ascending; value[a] is the
  // ray's entry on row index[a], value may hold more entries): false
  // without a ray.
  bool farkasRayEntries(const std::vector<int32_t>*& index, const std::vector<double>*& value) const {
    if (!hasRay_) return false;
    index = &rayIndex_;
    value = &rayValue_;
    return true;
  }
  // Primal ray of the last Unbounded result (dense, structurals, original
  // units): unblocked, improving (c^T r < 0 when minimising, > 0 when
  // maximising), A r towards infinite row bounds exactly (Result::proof
  // kExact) or up to residues within the rounding bound of their rows
  // (kTolerance; certifyRay).
  bool primalRay(std::vector<double>& ray) const;
  // Exports of ANY state of this LP (the live one or a checkpoint's), in
  // original units and the model's sense.  Reduced costs of fixed
  // structurals are computed fresh.
  // lp: the state's row set when it is not the live one (a checkpoint
  // taken before a row event: Checkpoint::lp); null = live rows.
  void exportColValues(const DualState& s, std::vector<double>& out) const;
  void exportRowValues(const DualState& s, std::vector<double>& out, const LpData* lp = nullptr) const;
  void exportColDuals(const DualState& s, std::vector<double>& out, const LpData* lp = nullptr) const;
  void exportRowDuals(const DualState& s, std::vector<double>& out, const LpData* lp = nullptr) const;
  double exportColDual(const DualState& s, int j, const LpData* lp = nullptr) const;
  double exportRowDual(const DualState& s, int i, const LpData* lp = nullptr) const;
  // Largest bound violation of a basic variable and largest wrong-sign
  // reduced cost of a nonbasic (non-fixed) variable, original units.
  void infeasibilities(const DualState& s, double& primal, double& dual) const;
  // The primal part of infeasibilities() alone.
  double primalInfeasibility(const DualState& s) const;
  // infeasibilities() of the live state right after the solve that returned
  // res: the dual part from res.dualInfeasibility when the exit measured it.
  void infeasibilitiesAfter(const Result& res, double& primal, double& dual) const {
    if (res.dualInfeasibility >= 0 && state_.valid) {
      primal = primalInfeasibility(state_);
      dual = res.dualInfeasibility;
      return;
    }
    infeasibilities(state_, primal, dual);
  }
  // Basis matrix queries on the LIVE state, original units, logical column
  // -e_i: row r of B^{-1} (m entries), row r of B^{-1} A (n
  // entries) and B^{-1} a_j by position (m entries).  false: no factored
  // state or index out of range.
  bool basisInverseRow(int r, double* out);
  bool basisTableauRow(int r, double* out);
  bool basisTableauColumn(int j, double* out);
  // A general basis solve on the LIVE state, original units, logical
  // column -e_i: out (by position) = B^{-1} rhs (rhs by row), or with
  // transpose out (by row) = B^{-T} rhs (rhs by position); m entries
  // each.  false: no factored state.
  bool basisSolve(const double* rhs, double* out, bool transpose);
  // Basis repair for deleted columns, on the LIVE state: for each basic
  // structural cols[a], rows[a] is the row whose logical can take the
  // column's basis position, the nonbasic logical with the largest entry
  // (scaled space) in that position's row of B^{-1}, one BTRAN per column;
  // a logical is given out once, ties go to the lower row.  Taking it keeps
  // the basis nonsingular when one column goes; for several, the refactor
  // of the next install replaces what is still dependent.  rows[a] = -1
  // for a nonbasic column or when that row of B^{-1} has no free logical.
  // The state is not changed.  false: no factored state.
  bool replacementLogicals(const int32_t* cols, int k, int32_t* rows);
  // Diagnostics: compares the live DSE weights with exact ones
  // (||e_r^T B^{-1}||^2 on the current factor, scaled space) over all rows
  // (infeasibleOnly: the rows CHUZR currently sees).  Ratios w/exact:
  // max and min, mean |log10 ratio|, rows off by more than 2x.  false: no
  // factored state.  Not for hot paths (one BTRAN per row).
  struct WeightAccuracy {
    int rows = 0, off2x = 0;
    double maxRatio = 0, minRatio = 0, meanAbsLog10 = 0;
  };
  bool weightAccuracy(bool infeasibleOnly, WeightAccuracy& out);
  const std::vector<int32_t>& basicHeader() const { return state_.head; }
  const DualState& state() const { return state_; }

  // The largest iteration solve work (BasisFactor::iterationWork units)
  // one iteration of the last solve spent between two work-limit checks: a
  // work-limited solve ends at the first iteration that starts with its
  // limit spent, so it can pass the limit by at most this much.
  double maxStepWork() const { return maxStepWork_; }
  const Counters& counters() const { return counters_; }
  Tolerances& tolerances() { return tol_; }
  // Changes the primal feasibility tolerance of the loaded LP in place.
  // Factor, basis, values, duals and weights stay; what was derived from
  // the old tolerance is rebuilt: the per-variable tolerances, the
  // infeasibility set of the current state (every basic value is tested
  // against the new tolerance) and the verification base (the next Optimal
  // claim runs the full pass).  The next solve then pivots out what the new
  // tolerance no longer admits, or answers without a pivot when nothing is
  // outside.  Checkpoints keep the set of the tolerance they were taken
  // under and rebuild it when activated under another one.  Before load()
  // this is tolerances().primal = tolerance.
  void setPrimalTolerance(double tolerance);
  const LpData& data() const { return lp_; }
  const BasisFactor& factor() const { return factor_; }

  // ---- Settings ----
  // The engine's settings (Config.h): a per-instance copy of
  // Config::defaults() (the BEERS_LP_* environment, parsed once per
  // process).  The adapter's lanes and the tests edit their engine's copy,
  // before load() for the settings that load() applies.
  Config& config() { return cfg_; }
  const Config& config() const { return cfg_; }

  // ---- Tests ----
  // Fault injection settings, read by the engine; the tests set them
  // through testHooks().
  struct TestFaults {
    // When >= 0, the next primal cleanup returns "primal infeasibility
    // appeared" after this many of its iterations, as if a numerical
    // infeasibility had shown up (one-shot).
    int primalCleanupAfter = -1;
    // When >= 0, replaces the engine's own iteration cap 50 (n + m) + 10000
    // (per solve in the dual loop, per run in primal phase 2).
    int64_t iterationCap = -1;
    // The next declineAttempts attempts (a solve's own attempt and each
    // recovery restart count one) end Unreliable with declineReason at the
    // first pass of the dual loop they reach after declineAfter of their
    // iterations.
    int declineAttempts = 0;
    Decline declineReason = Decline::kPivotRejected;
    LpCount declineAfter = 0;
  };
  // What only the tests use: the fault injection settings (by reference)
  // and the reads without a production caller.  A view of the engine; it
  // holds no state of its own.
  class TestHooks {
   public:
    explicit TestHooks(DualSimplex& ds)
        : faultPrimalCleanupAfter(ds.faults_.primalCleanupAfter),
          iterationCap(ds.faults_.iterationCap),
          declineAttempts(ds.faults_.declineAttempts),
          declineReason(ds.faults_.declineReason),
          declineAfter(ds.faults_.declineAfter),
          ds_(ds) {}
    int& faultPrimalCleanupAfter;
    int64_t& iterationCap;
    int& declineAttempts;
    Decline& declineReason;
    LpCount& declineAfter;
    // The eligible partition is consistent and matches the statuses.
    bool checkEligible() const { return ds_.checkEligible(); }
    const LpData& liveLp() const { return ds_.lp_; }
    void resetCounters() { ds_.counters_ = Counters(); }
    int64_t fixedRowwiseExports() const { return ds_.fixedRowwiseExports_; }
    // The dual exports multiply by 1 / scale (every scale a power of two
    // whose inverse is a double); else they divide.
    bool inverseScalesExact() const { return ds_.invScaleExact_; }

   private:
    DualSimplex& ds_;
  };
  TestHooks testHooks() { return TestHooks(*this); }

 private:
  Config cfg_;
  TestFaults faults_;
  // The eligible partition is consistent and matches the statuses.
  bool checkEligible() const;
  // Objective sense of the loaded model (see the header comment): the
  // engine minimises; the public boundary converts.
  bool maximize_ = false;
  double toCaller(double v) const { return maximize_ ? -v : v; }
  // Cost edits and the request in the minimisation sense (maximize: costs
  // and the cutoff negated, into the scratch members below; minimize: the
  // arguments themselves).
  const Edits& minEdits(const Edits& edits);
  Request minRequest(const Request& request) const;
  // Result in the caller's sense (objective and dualBound negated).
  Result callerResult(Result res) const;
  // The recovery chain of Config::recoverDeclines for a result that
  // ended Unreliable (minimisation sense); entry: entryStatus_ holds the
  // statuses the solve started from; given: the basis a cold solve was
  // started from (null for a warm solve).
  void recover(const Request& request, Result& res, bool entry, const LpBasis* given);
  // A recovery attempt as a standalone solve with the entry perturbation:
  // with on, the constructor sets Config::standalone and
  // Config::entryPerturb, and the destructor restores the caller's values
  // on every exit.  Both drop the perturbation magnitudes, which depend on
  // the standalone setting.  Without on it changes nothing.
  class StandaloneAttempt {
   public:
    StandaloneAttempt(DualSimplex& ds, bool on);
    ~StandaloneAttempt();
    StandaloneAttempt(const StandaloneAttempt&) = delete;
    StandaloneAttempt& operator=(const StandaloneAttempt&) = delete;

   private:
    DualSimplex& ds_;
    const bool on_;
    const bool keepStandalone_;
    const bool keepPerturb_;
  };
  static bool recoverable(Decline reason);
  bool primalFinish(const Request& request, Result& res, bool& done);
  // basis from a status array of n + m entries (as getBasis from the state).
  void basisFromStatus(const uint8_t* status, LpBasis& basis) const;
  std::vector<uint8_t> entryStatus_;
  LpBasis recoveryBasis_;
  // The crash basis of a dual start from the slack basis on an LP without
  // costs (singletonCrash) and its scratch.
  bool singletonCrash(LpBasis& out);
  LpBasis crashBasis_;
  std::vector<double> crashActivity_;
  std::vector<int32_t> crashPick_;
  Edits senseEdits_;
  std::vector<double> senseCost_;
  // The solves in the minimisation sense (solve / solveFromBasis convert
  // around them).
  Result solveMin(const Edits& edits, const Request& request);
  Result solveFromBasisMin(const LpBasis& basis, const Request& request, WeightMode weights, const Edits* bounds);
  static constexpr int kVerifyFullPeriod = 32;
  static constexpr double kVerifyFullFraction = 0.5;
  bool coldEntry_ = false;  // the running iterate() came from solveFromBasis
  // BEERS_LP_SOLVE_LOG: entry facts of the running solve
  bool logEntryCold_ = false;
  int logEntryInfeas_ = 0;
  int64_t logEntryShifts_ = 0;
  std::vector<int32_t> colNnz_;
  std::vector<std::pair<int, double>> tieShiftList_;  // fused ladder pass
  int64_t colNnzEntries_ = -1;
  bool tieStepPinned(double sign, double harrisF, double cand) const;
  bool tieLadderOff_ = false;  // the running solve qualifies (see above)
  // Position-indexed basic arrays (see posX_ below), gathered once an
  // update column is long enough; long exact-update columns take a single
  // update + mark pass.  Inside a carried run of ordinary iterations posX_
  // is the only store of the basic values (x[head[r]] stale, written back
  // by flushPositionX before anything else reads x), as the reference
  // solver keeps its basic values by position.
  // Setup / recompute.
  // Sizes every row-dimensioned member for the live LP (between
  // solves; scratch is reset, per-variable data of the structurals kept).
  void resizeRowArrays();
  // Moves the state onto `next` (rows mapped by newOfOld: old row -> new row
  // or -1; rows of next not hit are appended as basic slacks).  Every
  // dropped row's slack must be basic.  Positions keep their order, dropped
  // ones removed, appended ones at the end (the factor's live order).
  void relayout(const LpData& next, const std::vector<int32_t>& newOfOld);
  // Makes the slacks of the listed rows (nonbasic) basic, one exchange
  // each; leaving positions avoid the slacks of rows in `del` and block
  // positions.  false: no acceptable pivot (after one refactor).
  bool exchangeInSlacks(const std::vector<int32_t>& rows, const uint8_t* del);
  // Activation of a checkpoint taken on another row set (see activate).
  bool reconcileTo(const LpData& live);
  bool activateRows(const Checkpoint& cp);  // activate on the checkpoint's row set
  void buildEligibleFull();
  void setStatusFromBasis(const LpBasis& basis);
  // Exchange path: true when the live basis was turned into the basic
  // set of basis by at most kExchangeMax eta exchanges (head, pos and DSE
  // weights updated; statuses of the leaving variables not yet placed).
  // false: nothing usable (the caller installs by refactor; head may be
  // partially exchanged and is overwritten then).
  bool exchangeToBasis(const LpBasis& basis);
  // After exchangeToBasis: nonbasic statuses and values from basis,
  // x_B and d recomputed through the current factor, eligibility diff,
  // dual feasibility fix (as installBasis does after its refactor).
  void finishExchangeInstall(const LpBasis& basis);
  bool refactorAndRecompute(bool computeDuals);
  void recomputePrimal();
  void recomputeDuals(bool measureDrift = true);
  void computeExactWeights();
  void rebuildInfeasibility();
  void fixDualInfeasibility(bool allowShift);
  // fixDualInfeasibility restricted to the variables in cand: the same
  // repairs in the same (ascending) order when every violator is in cand.
  void fixDualInfeasibilityIn(const std::vector<int32_t>& cand, bool allowShift);
  void fixDualOne(int v, bool allowShift);
  void rebuildEligible();
  double freshReducedCost(int v) const { return freshReducedCost(state_, v); }
  double freshReducedCost(const DualState& s, int v) const;
  // The fixed columns' reduced costs of a column-dual export of s (live
  // rows) into fixedRc_, row-wise over the rows with y_i != 0 when the
  // fixed columns hold at least fixedRowwiseShare times those rows'
  // nonzeros; false (nothing done) otherwise.  Bit for bit
  // freshReducedCost: ascending rows give
  // every column its terms in CSC order (rowSortedColumns), and a skipped
  // term y_i a_ij with y_i = +-0 is a signed zero, which leaves a running
  // sum unchanged unless that sum is -0 -- only possible from c_j = -0
  // with nothing but +0 terms before, so such columns are summed
  // column-wise by the caller.
  bool exportFixedRowwise(const DualState& s) const;
  mutable std::vector<double> fixedRc_;
  mutable std::vector<int32_t> fixedRows_;
  mutable std::vector<double> fixedRowY_;
  mutable int64_t fixedRowwiseExports_ = 0;
  // Fixed columns' nonzeros of the last column-dual export of the live rows.
  mutable int64_t lastFixedNnz_ = 0;
  void placeNonbasic(int v);
  void addShift(int v, double amount, int64_t* source);
  // Dual infeasibility of a nonbasic v whose demanded side is infinite
  // (dual phase 1, see dualPhase1): cost shift when small, else an
  // artificial bound with the primal move added to g.
  void repairUnboxed(int v, double dj, int64_t* shiftSource, IndexedVector& g);
  // Mode 3: decides the solve's phase-1 choice for phase 1 when more than
  // kPhase1SwitchIters large wrong signs on infinite sides wait for a repair
  // (all nonbasics, or the candidates cand).
  void choosePhase1ByCount(const std::vector<int32_t>* cand);
  double shiftTarget(int v, uint8_t status);
  void placeArtificial(int v, bool wantUpper, IndexedVector& g);
  // Restores the true (infinite) bound of v; its status and value stay.
  void releaseArtificial(int v);
  // Releases every artificial bound.  move: a variable still at its
  // artificial bound moves to its true side (batched FTRAN) and is shifted
  // when wrong-signed; !move: bounds only (the state is reinstalled or
  // invalid anyway).
  void releaseAllArtificial(bool move);
  // Auxiliary phase 1 (dualPhase1 = 2).
  void startPhase1();
  // move: x_B recomputed for the true bounds (valid state); remaining
  // wrong signs are shifted.  !move: bounds only.
  void endPhase1(bool move);
  // Shifts every unboxed wrong-sign nonbasic beyond tolD.
  void shiftUnboxedWrongSigns();
  // True bounds of v (artificial sides read as infinite).
  double trueLower(int v) const {
    return artCount_ != 0 && artSide_[size_t(v)] == 2 ? -kLpInf : state_.lower[size_t(v)];
  }
  double trueUpper(int v) const {
    return artCount_ != 0 && artSide_[size_t(v)] == 1 ? kLpInf : state_.upper[size_t(v)];
  }
  bool cleanupWrongSign();
  // Collects every boxed nonbasic whose reduced cost is wrong-signed with
  // objective impact above kCleanupImpact into wrongSign (O(n + m)).
  bool collectBoxedWrongSign();
  // One pass over the nonbasic variables evaluating, on the same
  // state, collectBoxedWrongSign's block filter (boxed), unboxedWrongSign's
  // block filter without the ray exemptions (unboxed: a hit is confirmed by
  // unboxedWrongSign itself), fixDualInfeasibility's violation test
  // (plain), and the dual part of infeasibilities() (dual).  A clear
  // filter bit implies the function it stands for returns false; the
  // Optimal exits run that function only on a hit.
  struct ExitScan {
    bool boxed = false;
    bool unboxed = false;
    bool plain = false;
    bool measured = false;  // dual computed (measureDual_)
    double dual = 0;
  };
  void exitScan(ExitScan& out) const;
  // finish(kOptimal) right after exitScan with no state change in between:
  // exports out.dual with the result.
  void finishOptimalScanned(Result& res, const ExitScan& xs);
  bool measureDual_ = true;  // the current solve's request.measureDual
  bool exitScanned_ = false;
  bool exitScanMeasured_ = false;
  double exitScanDual_ = 0;
  bool exitScanPlain_ = false;
  // The last solve ended Optimal through the exit scan with no nonbasic
  // variable violating fixDualInfeasibility's test (ray exemptions
  // ignored); valid together with dualFeasibleKnown_.
  bool exitDualClean_ = false;
  std::vector<int32_t> fixCand_;
  bool boxedFlip();  // cleanupWrongSign, flips counted as boxedScanFlips
  // Cost edits: applies edits.costs / edits.colCost to the state
  // (base costs, current costs, d, objective, verification base); the
  // reduced costs that moved are collected as phase-2 candidates.  Returns
  // the number of columns changed.
  int applyCostEdits(const Edits& edits);
  // Sets the scaled base cost of structural j (raw: no d update), keeping
  // the edit list and the verification objective consistent.
  void setBaseCost(int j, double scaledCost);
  // Some collected candidate is wrong-signed (phase-2 tolerance rule).
  bool candidatesDualInfeasible();
  bool phase2Violated(int v) const;
  // Primal simplex phase 2 from a primal feasible basis until dual feasible.
  // Codes as primalCleanup plus 4 (unbounded, verified), 5 (unbounded, not
  // verified), 6 (time limit), 7 (interrupt) and 8 (the engine's iteration
  // cap of a run).
  int primalPhase2(const Request& request);
  // Primal phase 1 (PrimalPhase1.cpp) from a factored primal infeasible
  // state: minimises the sum of the basic variables' bound violations
  // beyond tolP (composite costs -1 / 0 / +1 per basic) with the
  // piecewise-linear ratio test.  Codes as primalPhase2 (0: primal
  // feasible, d recomputed for the LP costs; 1 Unreliable with
  // primalFailReason_; 3, 6, 7, 8 limits, the state left dual repaired)
  // plus 9: Infeasible, a verified Farkas ray (hasRay_).
  int primalPhase1(const Request& request);
  // The primal simplex of Method::kPrimal on a primal infeasible
  // installed state: phase 1, then phase 2 and the dual loop's finish.
  Result primalFromInfeasible(const Request& request, Result res);
  // The cleanup after shift removal: primalPhase2 in solves with cost
  // edits, else the Dantzig primalCleanup.
  int cleanupPrimal(const Request& request);
  // Ends the solve for a primal code (1 Unreliable(primalFailReason_), 3
  // IterationLimit, 4 Unbounded, 5 Unreliable(UnprovenUnbounded), 6
  // TimeLimit, 7 Interrupted, 8 IterationLimit with internalCap): true.
  // 0: false; 2: dual infeasibilities repaired (flip boxed, shift the
  // rest), false.
  bool endPrimal(int code, Result& res);
  Decline primalFailReason_ = Decline::kDualInfeasibleAfterShift;
  // Bound perturbation of the running phase 2: restores the true bounds;
  // nonbasics at a perturbed bound move back (one batched FTRAN), basics
  // are re-marked.
  void removeBoundPerturbation();
  // Unblocked improving ray of entering q (direction dir, alphaCol_ holds
  // B^{-1} a_q): verified in original units together with a fresh primal
  // feasibility check of the current point (unboundedPointFeasible).
  bool verifyUnbounded(int q, double dir);
  bool unboundedPointFeasible();
  // The ray's certificate (exact, or kept for the tolerance claim) and its
  // parts: the ray from a column B^{-1} a_q, its exact check (0 not a ray,
  // 1 exact, 2 residues within the rounding of their rows, 3 residues
  // beyond it), one refinement step of the column.
  bool certifyRay(int q, double dir);
  void rayFromColumn(int q, double dir, const IndexedVector& alpha, std::vector<int32_t>& support);
  int checkRay(int q, const std::vector<int32_t>& support);
  bool refineRayColumn(int q, IndexedVector& alpha);
  static constexpr int kMaxRayRefines = 2;  // refinement steps of B^{-1} a_q per certificate
  // Primal simplex phase 2 from a primal feasible basis until dual feasible
  // (after shift removal).  0 done, 1 numerical trouble, 2 primal
  // infeasibility appeared (back to the dual loop), 3 iteration limit.
  // Zero steps in a row after which primalCleanup hands over to
  // primalPhase2 (neos-4387871-tavua_0_100 -r lp-lp: a node LP's cleanup
  // reached the optimum's objective in under 100 pivots and circled the
  // degenerate vertex for 9.9k more, to the 10k iteration limit).
  static constexpr int kCleanupZeroRun = 50;
  int primalCleanup(const Request& request, bool boxedImpact = false);
  bool removeShifts();
  // Nonbasic reduced costs have the sign their status demands (tolD).
  bool dualFeasible() const;
  // An unboxed nonbasic wrong-signed beyond kUnboxedCleanupTol * tolD.
  bool unboxedWrongSign() const;
  // Optimality verification from fresh values: structural
  // values within bounds, row activities A x (recomputed from x) within the
  // row bounds, reduced costs c_j - y^T a_j recomputed from the row duals
  // with the signs their statuses demand, all at 1e-7 in original units;
  // resets the objective to c^T x.  O(nnz(A) + n + m).
  bool verifyOptimal();
  // Incremental form: after a fully verified Optimal, only what moved
  // since is rechecked: structurals whose value, bounds or status changed
  // (value deltas update a persistent A x), rows whose bounds changed or
  // whose activity moved, and every column meeting a row whose dual moved.
  // Unchanged columns keep their verified d_j (y on their rows did not
  // move) and unchanged rows their verified activity.  Returns -1 when the
  // dirty set is too large (caller runs the full pass).
  int verifyIncremental();
  bool verifyFullPass();
  void crossCheckVerify(bool incrementalOk);
  bool badCostEdit(const Edits& edits) const;
  void invalidateVerifyBase() {
    if (!verify_.baseValid) return;
    verify_.baseValid = false;
    for (int32_t v : verify_.dirtyVars) verify_.varFlag[size_t(v)] = 0;
    for (int32_t i : verify_.dirtyRows) verify_.rowFlag[size_t(i)] = 0;
    verify_.dirtyVars.clear();
    verify_.dirtyRows.clear();
  }
  // Records a variable whose value, bounds, status or reduced cost changed.
  void touchVar(int v) {
    if (verify_.baseValid && !verify_.varFlag[size_t(v)]) {
      verify_.varFlag[size_t(v)] = 1;
      verify_.dirtyVars.push_back(v);
    }
  }
  // Records a row whose dual y_i changed.
  void touchDualRow(int i) {
    if (verify_.baseValid && !verify_.rowFlag[size_t(i)]) {
      verify_.rowFlag[size_t(i)] = 1;
      verify_.dirtyRows.push_back(i);
    }
  }
  void touchPositions(const IndexedVector& byPosition) {
    if (!verify_.baseValid) return;
    const int32_t* const idx = byPosition.index();
    for (int a = 0, c = byPosition.count(); a < c; ++a) touchVar(state_.head[size_t(idx[a])]);
  }
  void applyBound(int v, double lo, double up, IndexedVector& g);
  void setBoundsRaw(const Edits& bounds);
  void applyColumnDelta(IndexedVector& g);
  void addColumnTo(int v, double scale, IndexedVector& g) const;

  // Iteration.
  Result iterate(const Request& request, Result result);
  // ---- iterate()'s steps ----
  // One pass of the dual loop ends the solve (kReturn: finish() ran),
  // starts the next pass (kContinue) or goes on to the next step (kNext).
  enum class LoopStep { kNext, kContinue, kReturn };
  // The state of one iterate() call that outlives a pass: the request and
  // result, the iteration caps and the stall window, the retry and
  // rejection marks, and the shift-removal implication of the last pass.
  struct IterLoop {
    IterLoop(const Request& q, Result& r) : req(q), res(r) {}
    const Request& req;
    Result& res;
    int nm = 0;
    int64_t hardCap = 0;
    int window = 0;
    int64_t windowStart = 0;
    double windowObj = 0;
    double windowInfeas = kLpInf;
    bool infeasRetried = false;
    int absoluteRetries = 0;  // fresh-factor retries for the absolute rule after the first
    // Last resort (lastResort_): the unproven rows queued for CHUZR right
    // after a refactor, each to be met with a fresh factor.
    std::vector<int32_t> recheckRows;
    bool recheckDone = false;
    bool unprovenRejected = false;
    int pivotRejections = 0;
    // Standalone solves: solveIterations_ when the rejection marks were
    // last cleared (-1: never); a clear needs a pivot since.
    int64_t rejectClearAt = -1;
    // The previous pass ended with a shift removal that found no dual
    // infeasibility; this pass's final dualFeasible() is implied while
    // nothing changed d or a status in between (see optimalityExit).
    bool afterCleanRemoval = false;
    bool removalHolds = false;
    const double* colNorm2 = nullptr;
  };
  // One dual iteration: leaving row r (variable p, infeasibility delta,
  // its sign, exact weight wr), the ratio-test tolerances and the tie
  // ladder, entering q with pivot acr, the dual step and the primal step.
  struct Pivot {
    int r = -1, p = -1, q = -1;
    double delta = 0, sign = 0, wr = 0;
    double candTol = 0, harrisF = 0;
    bool ties = false;
    double acr = 0;
    bool exactUpdate = false;
    double thetaD = 0, logThetaP = 0;
  };
  // The steps are inlined into iterate() (BEERS_LP_LOOP_STEP): as separate
  // functions each iteration passed its state through IterLoop / Pivot in
  // memory, +0.6-0.9 % of a run on ic97 / sento1 (2026-11-13).  Defined, and
  // called only, in DualSimplex.cpp.
  BEERS_LP_LOOP_STEP void iterateEntry(const Request& req);
  BEERS_LP_LOOP_STEP LoopStep passChecks(IterLoop& L);
  BEERS_LP_LOOP_STEP LoopStep chooseRow(IterLoop& L, Pivot& P);
  bool recheckRejected(IterLoop& L);
  BEERS_LP_LOOP_STEP LoopStep optimalityExit(IterLoop& L);
  BEERS_LP_LOOP_STEP void prepareRow(Pivot& P);
  BEERS_LP_LOOP_STEP void tieLadder(Pivot& P);
  BEERS_LP_LOOP_STEP LoopStep chooseColumn(IterLoop& L, Pivot& P);
  BEERS_LP_LOOP_STEP LoopStep ftranColumn(IterLoop& L, Pivot& P);
  BEERS_LP_LOOP_STEP void prepareUpdate(Pivot& P);
  BEERS_LP_LOOP_STEP void flipBounds();
  BEERS_LP_LOOP_STEP void updateIterate(IterLoop& L, Pivot& P);
  BEERS_LP_LOOP_STEP void changeBasis(const Pivot& P);
  BEERS_LP_LOOP_STEP LoopStep checkStall(IterLoop& L);
  // ---- primalPhase2()'s steps (LoopStep: kReturn ends the run) ----
  // The state of one primal phase 2 run: the request, the iteration cap,
  // the weight rule, the zero-step count, the ray retry and the run's
  // code (see primalPhase2) with the unbounded candidate.
  struct PrimalLoop {
    explicit PrimalLoop(const Request& q) : req(q) {}
    const Request& req;
    int nm = 0;
    const double* colNorm2 = nullptr;
    bool exactWeights = false;
    int64_t maxIter = 0;
    int64_t runIt = 0;
    int zeroSteps = 0;
    bool unboundedRetried = false;
    int code = -1;
    int unboundedQ = -1;
    double unboundedDir = 0;
  };
  // One primal iteration: entering q moving in direction dir, the blocking
  // position r (-1: none) at step theta, its pivot acr, leaving p, the exact
  // weight wr of row r.
  struct PrimalPivot {
    int q = -1, r = -1, p = -1;
    double dir = 0, theta = 0, acr = 0, wr = 0;
  };
  void primalAddCand(int v);
  void primalRebuild();
  void primalClearRejected();
  double primalWeight(int v) const;
  void primalSetWeight(int v, double w);
  LoopStep primalChecks(PrimalLoop& L);
  LoopStep primalPrice(PrimalLoop& L, PrimalPivot& P);
  void primalRatio(PrimalLoop& L, PrimalPivot& P);
  LoopStep primalFlipOrRay(PrimalLoop& L, PrimalPivot& P);
  LoopStep primalPivotRow(PrimalLoop& L, PrimalPivot& P);
  void primalUpdate(PrimalLoop& L, const PrimalPivot& P);
  void primalEndIteration(PrimalLoop& L, const PrimalPivot& P);
  int primalExit(PrimalLoop& L);
  // ---- primalPhase1()'s parts (PrimalPhase1.cpp) ----
  // Phase-1 cost of a basic value: -1 below lower - tolP, +1 above upper +
  // tolP, else 0.
  int8_t phase1Sign(int v) const;
  // Recomputes p1Sign_ for every position; returns the infeasible count.
  int phase1Signs();
  // The phase-1 reduced costs p1D_ of the nonbasics from y1 = B^-T c1_B
  // (one BTRAN + PRICE).
  void phase1Duals();
  // The ratio test of entering q (alphaCol_ = B^{-1} a_q, direction dir,
  // phase-1 slope slope0 < 0): r = -1 (flip of q or no block), else the
  // leaving position, its step theta and the side it leaves at.
  void phase1Ratio(int q, double dir, double slope0, bool perturb, int& r, double& theta, bool& leaveUpper);
  // Ends the run at a code: perturbation removed, x objective and the LP
  // duals recomputed; a limit code also repairs the duals for the dual
  // loop.
  int phase1Exit(int code);
  // The verified Farkas ray of a phase-1 optimum with infeasibility left.
  bool phase1Certify();
  std::vector<double> p1D_;     // n + m: phase-1 reduced costs (nonbasic)
  std::vector<int8_t> p1Sign_;  // m: phase-1 cost by basis position
  std::vector<double> p1Target_;
  struct Phase1Break {
    double theta;  // exact step to the violated bound
    double rate;   // |dir alpha_i|
    double relax;  // step to the violated bound plus its tolerance
    int32_t pos;
  };
  std::vector<Phase1Break> p1Breaks_;
  void perturbAtEntry(bool repair = true);
  // Gathers posX_ .. posCost_ from head (posValid_ afterwards).
  void gatherPositionArrays();
  int selectLeavingRow();
  void price(const IndexedVector& rho);
  // Row-wise PRICE of a per-solve rho weighted by row lengths; false
  // (nothing done) when its rows hold more than kRowwiseDualFraction of A.
  bool priceRows(const IndexedVector& rho);
  std::vector<int32_t> rowList_;  // priceRows scratch
  bool priceRowsCheaper(const IndexedVector& rho) const;
  bool cutoffProven(double cutoff);
  // True when the O(n + m) estimate of L(y) from the screen value and
  // the maintained reduced costs is below the cutoff with a margin (the
  // full check is then skipped and backs off as a failed one).
  bool cutoffPredictedBelow(double screen, double cutoff);
  static constexpr double kCutoffPredictFuzz = 0.05;
  // L(y) with fresh y (current costs) and original costs in d~; false
  // (bound = -inf) when a selected bound is infinite.  Leaves y and d~ in
  // bound_.y / bound_.d (scaled).
  bool lagrangianBound(double& bound);
  bool lagrangianBoundFrom(bool baseCosts, double& bound);
  // L(y) of y = bound_.y (BTRAN result for the basic costs yc, refined or
  // not): logical rows, clean-up, d~ and the bound.  stopAtNoClaim: return
  // as soon as the claim fails (bound_.d is then incomplete).
  bool lagrangianBoundOfY(const double* yc, bool stopAtNoClaim, double& bound);
  // Cutoff screen: c^T x with the original costs at the current point, the
  // y0 Lagrangian bound before its wrong-sign and relaxed-bound charges (an
  // upper estimate, no matrix pass).  Only a filter: claims are made by the
  // full check (design section 9.4).
  double cutoffScreen();
  // The cutoff trigger (iterate): screen / full check with geometric
  // back-off; true = Cutoff proven.  atShiftRemoval: the check before the
  // shifts are removed (no cadence, one per iteration).
  bool cutoffTrigger(double cutoff, bool atShiftRemoval);
  // Iterative refinement of a dense row-space solution y of y^T B = target
  // (target by basis position), steps rounds.
  void refineRowSolution(double* y, const double* target, int steps);
  // Farkas test of the leaving row r: fixes the multiplier vector ybar,
  // fills rayIndex_ / rayValue_ (kept unless kVoid) and sets hasRay_ for
  // kProven only.  kProven: infeasible with every bound relaxed by tolP;
  // kMargin: a finite ray failing that relaxed test; kVoid: the ray leans
  // on an infinite side beyond rounding (no certificate of any kind).
  enum class Farkas { kProven, kMargin, kVoid };
  Farkas farkasTest(int r, double sign);
  // The check of farkasTest on the multiplier vector in rayDense_ (scaled
  // rows; the caller fills it, clears rho_ and refines): keeps, filters and
  // certifies it as described there.  p: the variable whose logical entry
  // is kept although basic (the leaving one; -1 none), sign its direction
  // (diagnostics only); keepPos (by basis position, may be null): further
  // basic logicals whose entries are kept (primal phase 1: the infeasible
  // basic logicals, whose multipliers are their phase-1 costs).  A
  // column that voids the vector by a residue is first cancelled through
  // one of its rows (farkasRepairColumn), and the repaired vector checked.
  // relativeDrop false: the nonbasic logical entries below kFarkasDropRel *
  // max|ybar| that pair with a finite bound are kept (the vector as given,
  // up to the entries the check must drop); farkas_.relativeDrops tells
  // whether the last check dropped any such entry.
  Farkas farkasCheck(int p, double sign, const int8_t* keepPos, bool relativeDrop = true);
  // Cancels z_j of a voiding column through one of its rows (see the
  // definition); at most kFarkasRepairs per check.
  bool farkasRepairColumn(int j, double zj);
  static constexpr int kFarkasRepairs = 4;
  // What the last farkasCheck left and the scratch of the checks.
  struct FarkasScratch {
    // The last check dropped a nonbasic logical entry by the relative rule.
    bool relativeDrops = false;
    // Of the last finite farkasTest ray, in scaled units of the leaving
    // variable: gap = -M, the violation left with every column at its best
    // true bound as computed, and gapError = errM, the bound on the
    // rounding of that value (the exact gap is at least gap - gapError).
    double gap = 0;
    double gapError = 0;
    // The tolerance test (toleranceCandidate): farkasCheck with tolerant
    // drops the logical entries that point at an infinite row side and sums
    // |z_j| over the structurals on an infinite side into infMass instead
    // of voiding the vector.
    bool tolerant = false;
    double infMass = 0;
    // The last farkasCheck ignored an entry on an infinite side by its
    // rounding bound tau_j whose exact value is not zero, or charged an
    // entry within tau_j against its finite side whose exact sign points at
    // the infinite one (see there): a proof on that vector is a tolerance
    // proof (Result::proof).  Decided only for a finite vector whose label
    // a rule reads; false otherwise.
    bool roundingSkip = false;
    // The structurals the last farkasCheck pass ignored on an infinite side.
    std::vector<int32_t> ignored;
    // The structurals it charged within tau_j against a finite side whose
    // other side is infinite: j for z_j > 0, ~j for z_j < 0.
    std::vector<int32_t> signUnsure;
    ExactSum exactSum;  // farkasExactSign's expansion
    // The nonbasic variables that carried the last tolerance test's
    // unbounded mass (structurals on an infinite side above tau_j, logicals
    // dropped for an infinite row side).
    std::vector<int32_t> massVars;
    // toleranceMix scratch.
    std::vector<double> mixY, mixTarget, mixMatrix, mixTryY, mixTryTarget, mixBestY, mixBestTarget;
    std::vector<uint8_t> mixEligible, mixRowDone;
    std::vector<std::pair<int, double>> mixProposals;
    std::vector<int> mixProposalEnd;
    std::vector<std::pair<double, int>> mixOrder;
    std::vector<std::pair<int, int>> mixPivots;
  } farkas_;
  // proofKind_ is kTolerance by farkas_.roundingSkip alone.
  bool proofSkipLabel_ = false;
  // The exact sign of z_j = ybar^T a_j (rayDense_): -1, 0, 1, or 2 when
  // it could not be determined (ExactSum::sign).
  int farkasExactSign(int j);
  // tolRayY_ holds the standalone step's multiplier vector of the row
  // under test (scaled rows, as farkasTest fixed it; a vector the
  // tolerance test refuses after the relative drop of farkasCheck is
  // tested once more without it).  tolClaim_ keeps the best candidate of
  // the step (largest radius), claimed in recover() when the chain has no
  // answer.
  std::vector<double> tolRayY_;
  struct ToleranceClaim {
    bool valid = false;
    double radius = 0;  // kLpInf: no unbounded entry (an exact proof)
    bool roundingSkip = false;  // farkas_.roundingSkip of its check
    bool extra = false;         // not the default vector (toleranceCandidate)
    std::vector<int32_t> index;
    std::vector<double> value;
  } tolClaim_;
  void toleranceCandidate(int p, double sign);
  // The standalone step's restart basis (noteSmallPivotStart, recover()).
  struct {
    bool valid = false;
    std::vector<uint8_t> status;
  } smallPivotStart_;
  void noteSmallPivotStart(int p, double sign);
  // The basis step 3 reached, kept across that restart for the claim.
  std::vector<uint8_t> claimStatus_;
  // The restart is running (recover()): it records no restart basis and
  // no tolerance candidate.
  bool smallPivotRestart_ = false;
  bool smallPivotRefutes(const std::function<Request()>& attemptRequest, Result& next, LpCount& used);
  bool pointWithinTolerance(const double* rowLower, const double* rowUpper);
  std::vector<double> refuteRowLower_, refuteRowUpper_;
  bool toleranceTest(int p, double sign, bool relativeDrop, double& gap, double& err, double& mu);
  int toleranceMix(int p, double sign, std::vector<double>& y, std::vector<double>& target, double& gap,
                   double& err, double& mu);
  static constexpr int kToleranceMixVars = 8;
  static constexpr int kToleranceMixRounds = 4;
  static constexpr int kToleranceMixTrials = 8;
  static constexpr double kToleranceMixPivot = 1e-9;
  // What the next Infeasible answer with a ray or Unbounded answer stands
  // on (Result::proof).
  ProofKind proofKind_ = ProofKind::kNone;
  // The largest share of the gap the rounding bound may take for a claim
  // by the absolute rule (chooseColumn).
  static constexpr double kAbsoluteRoundingShare = 1e-6;
  void finish(Result& result, Status status, Decline reason);
  double scaledObjectiveToOriginal() const;

  // Data.
  // The part of a load after lp_ holds the table; freeColumns: the model's
  // structural columns without a finite bound.
  bool finishLoad(int freeColumns);
  bool loaded_ = false;
  int n_ = 0, m_ = 0;
  uint64_t generation_ = 0;
  uint64_t serial_ = 0;
  // checkpoint() stamps, per instance (a stamp is only compared with
  // the export cache of this workspace, Workspace::exportStamp), so
  // engines on different threads share no counter.
  uint64_t checkpointStamps_ = 0;
  LpData lp_;
  EligibleRows elig_;
  BasisFactor factor_;
  Tolerances tol_;
  DualState state_;
  DualState expandScratch_;            // activation of lean checkpoints
  std::vector<uint8_t> activateDiff_;  // n + m: activation's per-variable diff flags
  // Incremental bound / cost difference lists of lean checkpoints.
  // When diffValid_, diffBound* / diffCost* are the difference lists of
  // the live state's bounds and costs against the loaded model (table
  // diffVersion_) as of the last checkpoint or activation, and diffDirty_
  // lists every variable a bound or cost writer touched since
  // (noteBoundCost).  A variable outside diffDirty_ has the bits the lists
  // say (its listed entry, or the model's), so the next checkpoint's
  // lists are the old lists with the dirty variables re-compared: exactly
  // the lists of the full O(n + m) scan, in the same ascending order.
  // Cost shifts and entry perturbations are not noted: their removal
  // writes the base cost back, so a shift from a cost with the base's bits
  // changes nothing once undone; a shift from other bits is noted, and
  // shifts outstanding at a checkpoint or activation are re-compared then
  // and noted for the next one.  Wholesale writers (load, phase 1, cold
  // full bounds, row events) drop the lists; the next checkpoint scans in
  // full and keeps its lists.
  std::vector<int32_t> diffDirty_;
  std::vector<uint8_t> diffFlag_;  // n + m: member of diffDirty_
  std::vector<int32_t> diffBoundIdx_, diffCostIdx_;
  std::vector<double> diffBoundLower_, diffBoundUpper_, diffCostValue_;
  bool diffValid_ = false;
  uint64_t diffVersion_ = 0;  // lp_.version() the lists refer to
  void noteBoundCost(int v) {
    if (diffValid_ && !diffFlag_[size_t(v)]) {
      diffFlag_[size_t(v)] = 1;
      diffDirty_.push_back(v);
    }
  }
  void clearDiffDirty() {
    for (int32_t v : diffDirty_) diffFlag_[size_t(v)] = 0;
    diffDirty_.clear();
  }
  void dropDiffLists() {
    if (!diffValid_) return;
    clearDiffDirty();
    diffValid_ = false;
  }
  // The lists of checkpoint cp become the live state's (after cp was
  // written from it, or installed into it).
  void keepDiffLists(const Checkpoint& cp);
  RatioTest ratio_;
  // n + m scaled LP costs (logicals 0): the loaded model's, changed by cost
  // edits (state: checkpointed as a diff list, restored by activate).
  std::vector<double> baseCost_;
  std::vector<uint8_t> costEdited_;    // n: base cost may differ from the model's
  std::vector<int32_t> costEditList_;  // columns flagged in costEdited_
  // Primal phase 2: candidate set (list + flags, n + m), the rejected
  // candidates, the ratio test scratch, the Devex weights, whether the list
  // is complete, and the bound perturbation of the running phase 2.
  struct PrimalState {
    std::vector<int32_t> cand;
    std::vector<uint8_t> inCand;
    // Entering candidates whose ratio-test pivot was below 1e-7, skipped
    // until the next basis change of the run (then the run declines only
    // when every candidate is rejected).
    std::vector<uint8_t> rej;
    std::vector<int32_t> rejList;
    std::vector<int32_t> ratioPos;  // primal ratio test candidates
    std::vector<double> ratioT, ratioRate;
    std::vector<double> ratioTol;    // signed primal tolerance per candidate
    std::vector<int32_t> ratioPert;  // candidates the lazy perturbation moves
    bool branchFree = false;         // the next scan runs the branch-free form
    uint32_t scans = 0;              // scans since load (every 16th re-measures)
    std::vector<double> weight;
    std::vector<uint32_t> weightStamp;  // weight valid iff stamp == weightRun
    uint32_t weightRun = 0;
    bool candComplete = false;
    // Bound perturbation of the running phase 2: variable, side (1 lower,
    // 2 upper), true bound; flags (n + m).
    std::vector<int32_t> boundVar;
    std::vector<uint8_t> boundSide;
    std::vector<double> boundTrue;
    std::vector<uint8_t> boundFlag;
    // Sizing for nm = n + m variables (load and row events): no candidates,
    // no rejections, unit weights under a fresh reference, no perturbation.
    void resize(int nm) {
      cand.clear();
      inCand.assign(size_t(nm), 0);
      candComplete = false;
      rej.assign(size_t(nm), 0);
      rejList.clear();
      weight.assign(size_t(nm), 1.0);
      weightStamp.assign(size_t(nm), 0u);
      weightRun = 0;
      boundVar.clear();
      boundSide.clear();
      boundTrue.clear();
      boundFlag.assign(size_t(nm), 0);
    }
  } primal_;
  // A new Devex reference framework for a primal run: the stamps of every
  // earlier run go stale (cleared when the run counter wraps).
  void restampDevexReference() {
    if (++primal_.weightRun == 0) {
      std::fill(primal_.weightStamp.begin(), primal_.weightStamp.end(), 0u);
      primal_.weightRun = 1;
    }
  }
  // The dual loop's DSE weight update is exact (Config::weightUpdate).
  bool exactWeightUpdate() const { return cfg_.weightUpdate == 1; }
  // Primal iterations update the DSE weights exactly
  // (Config::primalExactWeights; -1 follows the dual loop's update).
  bool primalExactWeightsRule() const {
    return cfg_.primalExactWeights > 0 || (cfg_.primalExactWeights < 0 && exactWeightUpdate() && !tauOff_);
  }
  // The iteration cap of a dual solve or a primal run over nm = n + m
  // variables: 50 nm + 10000, or TestFaults::iterationCap when that is set.
  int64_t iterationCap(int nm) const {
    return faults_.iterationCap >= 0 ? faults_.iterationCap : 50 * int64_t(nm) + 10000;
  }
  // Whether the state was dual feasible before this solve's edits (an
  // Optimal finish), whether this solve carried cost edits.
  bool dualFeasibleKnown_ = false;
  bool costEditSolve_ = false;
  bool primalPhase2Ran_ = false;   // in this solve
  std::vector<double> scale_;     // n + m positionScale (power of two)
  std::vector<double> invScale_;  // 1 / scale_ (exact when invScaleExact_)
  bool invScaleExact_ = false;
  void refreshInverseScales();
  std::vector<double> tolP_, tolD_;  // n + m scaled tolerances
  // The primal tolerances this LP was solved under since load() (the load's
  // first) and the index of the current one (Checkpoint::toleranceIndex).
  std::vector<double> primalTolerances_;
  uint32_t toleranceIndex_ = 0;
  // The infeasibility set and what verified the current state follow the
  // current primal tolerance (setPrimalTolerance, activation of a
  // checkpoint taken under another tolerance).
  void primalToleranceMoved();
  // The basic values, bounds, primal tolerances and costs by basis
  // position (posX_[r] == x[head[r]] etc.), as the reference solver keeps
  // its basic arrays, so the update loop and the infeasibility marks of
  // long update columns read contiguous position arrays instead of five
  // n + m arrays through head.  Inside a carried run posX_ is the only
  // store of the basic values (xStale_; flushPositionX writes them back to
  // x before anything else reads x).  Valid only across consecutive
  // ordinary dual iterations
  // of one solve (posCarry_): any refactor, repair, cleanup or other
  // non-pivot step in between drops it, and the next long column gathers
  // it afresh (O(m)).
  DoubleArray posX_, posLower_, posUpper_, posTolP_, posCost_;
  bool posValid_ = false;
  bool posCarry_ = false;
  bool xStale_ = false;  // x[head[r]] behind posX_[r]
  void flushPositionX() {
    if (!xStale_) return;
    const int32_t* const h = state_.head.data();
    double* const x = state_.x.data();
    const double* const b = posX_.data();
    for (int r = 0; r < m_; ++r) x[h[r]] = b[r];
    xStale_ = false;
  }
  // Scratch.
  IndexedVector rowRhs_;                                       // dim m: unit vector / cost vector by position
  IndexedVector rho_;                                          // dim m: BTRAN result by row
  IndexedVector alphaRow_;                                     // dim n + m
  IndexedVector alphaCol_;                                     // dim m by position
  IndexedVector tau_;                                          // dim m by position
  IndexedVector colRhs_;                                       // dim m by row (flip / edit columns)
  IndexedVector flipCol_;                                      // dim m by position
  std::vector<double> denseRow_;                               // m scratch
  std::vector<double> rayDense_;                               // m scratch (ray under check), zero between uses
  std::vector<double> refineScratch_;                          // m scratch (refinement residual by position)
  std::vector<double> actScratch_, actAbsScratch_, yScratch_;  // m scratch (verification)
  std::vector<int32_t> rowNnz_;                                // m: entries per row
  // Incremental verification base (valid after a successful full pass):
  // A x and sum |a_ij x_j| per row, structural values and c^T x at the last
  // verification, update counts per row since the full pass.
  struct VerifyState {
    bool baseValid = false;
    int sinceFull = 0;
    std::vector<double> act, actAbs, x;
    std::vector<int32_t> upd;
    double obj = 0, objC = 0;
    std::vector<uint8_t> varFlag, rowFlag, colStamp, actRow;
    std::vector<int32_t> dirtyVars, dirtyRows, cols, rows;
    // Verified reduced costs d_j^v (structurals), the full pass's rounding
    // allowance at their last fresh computation, the charged drift of the
    // delta updates since, and the verified row duals y^v.
    std::vector<double> d, dAllow, dErr, y;
    std::vector<int32_t> deltaCols;
    // Sizing at load (n columns, m rows): no base, every array zero.
    void reset(int n, int m) {
      const size_t nm = size_t(n) + size_t(m);
      baseValid = false;
      sinceFull = 0;
      dirtyVars.clear();
      dirtyRows.clear();
      act.assign(size_t(m), 0.0);
      actAbs.assign(size_t(m), 0.0);
      upd.assign(size_t(m), 0);
      x.assign(size_t(n), 0.0);
      varFlag.assign(nm, 0);
      rowFlag.assign(size_t(m), 0);
      colStamp.assign(size_t(n), 0);
      actRow.assign(size_t(m), 0);
      d.assign(size_t(n), 0.0);
      dAllow.assign(size_t(n), 0.0);
      dErr.assign(size_t(n), 0.0);
      y.assign(size_t(m), 0.0);
    }
    // Sizing after a row event (the base is already invalid): the row and
    // variable arrays for m rows; the column arrays keep their n entries.
    void resizeRows(int n, int m) {
      const size_t nm = size_t(n) + size_t(m);
      sinceFull = 0;
      act.assign(size_t(m), 0.0);
      actAbs.assign(size_t(m), 0.0);
      upd.assign(size_t(m), 0);
      varFlag.assign(nm, 0);
      rowFlag.assign(size_t(m), 0);
      actRow.assign(size_t(m), 0);
      y.assign(size_t(m), 0.0);
    }
  } verify_;
  std::vector<uint8_t> rejected_;  // m: rows rejected in this solve
  std::vector<int32_t> rejectedList_;
  std::vector<int32_t> refactorScratch_;
  std::vector<uint8_t> targetBasic_;  // n + m scratch (exchange path)
  std::vector<uint8_t> eligFlags_;    // n scratch (rebuildEligible)
  std::vector<int32_t> eligDiff_;     // changed columns (rebuildEligible diff)
  std::vector<int32_t> enterList_, leavePos_;
  std::vector<int32_t> shiftedScratch_;
  std::vector<double> carriedWeight_;  // n + m, 0 = none (carried DSE weights)
  std::vector<double> shiftAmountScratch_;
  // Artificial bounds (dual phase 1): side per variable (0 none, 1 upper,
  // 2 lower; the true bound on that side is infinite), the list of placed
  // ones, the number still active, and M of the running solve (0 = not yet
  // computed).
  std::vector<uint8_t> artSide_;
  std::vector<int32_t> artList_;
  int artCount_ = 0;
  double artM_ = 0;
  // Adaptive phase 1 (dualPhase1 = 3): choice of the running solve (-1
  // undecided, 0 shifts, 1 phase 1), primal iterations at its start, EWMA
  // of the cleanup iterations of shift-path solves, their samples, and
  // decisions taken (exploration counter).
  int solvePhase1Choice_ = -1;
  int64_t primalIters0_ = 0;
  double shiftCleanupEwma_ = 0;
  int64_t shiftSamples_ = 0;
  int64_t phase1Choices_ = 0;
  bool needPhase1_ = false;    // a wrong sign was left for the aux phase 1
  bool phase1Active_ = false;  // the aux phase 1 bounds are installed
  bool phase1Resume_ = false;  // phase 1 resumes at the next warm solve
  // The last factorization repaired a singular basis: the dual repair that
  // follows it shifts every wrong sign (repairUnboxed).  Cleared at the
  // start of every solve.
  bool basisRepaired_ = false;
  // Effective kUnboxedCleanupTol of the loaded LP.
  double unboxedTol() const {
    return cfg_.phase1LargeRows > 0 && m_ >= cfg_.phase1LargeRows
               ? kUnboxedCleanupTolLarge
               : kUnboxedCleanupTol;
  }
  std::vector<double> p1Lower_, p1Upper_;  // n + m: true bounds during it
  // Per solve.
  int itersSinceRefactor_ = 0;
  // Iterations since x/d were last recomputed from a factor,
  // last measured relative drift (max of primal and dual).
  int itersSinceFresh_ = 0;
  double lastPrimalDrift_ = 0, lastDualDrift_ = 0;
  bool updateCapDue() const {
    if (itersSinceRefactor_ < tol_.maxUpdates) return false;
    // FT / full PFI epochs past the cap end when the cost rule is due.
    return !factor_.extendPastCap(itersSinceRefactor_);
  }
  // x_B, d and the objective from the current factor (no refactor);
  // returns the measured relative drift (cost mode).
  double freshFromCurrentFactor();
  int epochUpdates_ = 0;  // updates of the epoch the last refactor ended
  int cleanupRounds_ = 0;
  int polishRounds_ = 0;
  int freshRounds_ = 0;
  int unboxedRounds_ = 0;
  bool primalDrifted_ = false;
  double verifyObjErr_ = 0;  // objective error measured by the last verification
  bool polishing_ = false;
  int accuracyFailuresThisSolve_ = 0;
  // Shift removals (and final dual checks) of this solve that left dual
  // infeasibility; the solve declines at the fourth.
  int shiftRounds_ = 0;
  // The recovery chain's standalone step (recover) runs, with its last
  // resorts: a dual row whose ratio-test candidates are all below the pivot
  // threshold pivots on the largest one from a fresh factor (chooseColumn);
  // the unproven rows are met once more from a fresh factor before the
  // solve declines (recheckRejected); in the primal ratio tests (cleanup,
  // phase 2) entries below the pivot tolerance do not block.
  bool lastResort_ = false;
  bool smallPivotTaken_ = false;  // that pivot is the current one (ftranColumn)
  // The Harris tolerance, in units of tolD, of the ratio tests after the
  // first of them (tieLadder).
  static constexpr double kHarrisAfterFailedRemoval = 1e-6;
  // The Harris tolerance factor of a standalone solve (tieLadder).
  static constexpr double kHarrisStandalone = 0.5;
  // Zero-cost ray exemptions.  A nonbasic q whose primal direction
  // (alphaCol_ = B^{-1} a_q) is unblocked, a recession direction (residual
  // checked) and costs nothing up to 1e-9 relative / kRayZeroFraction tolD_q
  // has its wrong-signed d_q certified as noise: for the rest of the solve
  // |d_q| <= rayExemptTol_[q] = tolD_q counts as dual
  // feasible in every predicate (dualFeasible, unboxedWrongSign, shift
  // removal, repairs, phase-2 pricing, verification).  Since the refined
  // dual recompute (noiseRay) came first, exemptions are only granted for
  // |d_q| <= tolD_q, i.e. the exported duals stay within the 1e-7 contract.
  std::vector<double> rayExemptTol_;
  std::vector<int32_t> rayExemptList_;
  // 0 not a ray (blocked / residual), 1 strictly improving, 2 zero-cost.
  int rayCertificate(int q, double dir);
  bool exemptRay(int q, double dir);
  // An entering candidate of the primal cleanup or primal phase 2 whose
  // direction has no pivot at or above the pivot tolerance (blocked only
  // by |alpha| < 1e-7, or unblocked once those are dropped): when its wrong
  // sign is within tolD -- flagged only by the unboxed rule's tighter
  // threshold, so the point is dual feasible at the solver's tolerance --
  // it is exempted for the rest of the solve, as a zero-cost ray is, and
  // the caller goes on; false: beyond tolD (the caller declines).
  bool exemptSmallPivot(int q);
  int noiseRay(int q, double dir);
  void refineDuals();
  int dualRefineSteps_ = 0;
  int noiseRefines_ = 0;
  // Set by the second failed Optimal verification of a solve, for the rest
  // of the solve: every fresh y takes two refinement steps
  // (recomputeDuals).  The verification recomputes the reduced costs of
  // the basic columns from y and holds them to tolD plus the rounding of
  // that sum.  With large costs the residual of an unrefined y = B^{-T}
  // c_B exceeds that for every factor of the basis, so the refactor after
  // the first failure fails the same check again.  The refined y is held
  // to the unchanged verification; a third failure declines (drift).
  bool refineFreshDuals_ = false;
  std::vector<double> yRefine_, refineTarget_;
  void clearRayExempt() {
    for (int32_t v : rayExemptList_) rayExemptTol_[size_t(v)] = 0;
    rayExemptList_.clear();
  }
  bool rayExempt(int v, double dj) const {
    return !rayExemptList_.empty() && std::fabs(dj) <= rayExemptTol_[size_t(v)];
  }
  int verifyFailuresThisSolve_ = 0;
  int stallCount_ = 0;
  // The primal finishes of this solve (primalFinish), at most
  // kPrimalFinishes.
  static constexpr int kPrimalFinishes = 10;
  int primalFinishesThisSolve_ = 0;
  // This solve runs the exact weight update (Request::exactWeightsAfter).
  bool exactWeightsSolve_ = false;
  double shiftObjective_ = 0;
  // The entry perturbation's magnitude bounds and its per-column cache.
  struct PerturbCache {
    // Magnitude bounds (load; Koberstein eq. 6.39-6.40).
    double xiMin = 0, xiMax = 0;
    // Per structural, |xi_j| of the entry perturbation (perturbMagEntry; 0:
    // not perturbable by cost); the sign is applied at use.  Rebuilt when a
    // parameter of the formula or the matrix changes; a column entry when
    // its base cost changes.
    std::vector<double> mag;
    bool valid = false;
    double key[2] = {0, 0};  // xi_max, multiplier of the cache
    bool every = false;      // the cache holds every structural (standalone / perturbCosted)
    uint64_t seed = 0;       // Config::seed of the cache
    int64_t nnz = -1;
    // The structurals with mag != 0 in ascending order (the entry
    // perturbation visits only these; shiftOf is 0 elsewhere).
    std::vector<int32_t> cand;
    bool candValid = false;
  } perturb_;
  void perturbMagEntry(int j);
  // Polish check: the last successful verification followed a polish
  // check that found no basic beyond kPolishFraction * tolP (polishClean_),
  // so the next check needs only the basics changed since (verify_.dirtyVars).
  // polishCheckClean_ hands the result of this pass's check to the
  // verification right after it (consumed there).
  bool polishClean_ = false;
  bool polishCheckClean_ = false;
  void perturbMagRefresh();
  int degenerateSteps_ = 0;
  bool tieLadderEngaged_ = false;
  // The entry perturbation waits for the end of a pending dual phase 1.
  bool perturbAfterPhase1_ = false;
  // The solve started from the slack basis (solveFromBasis without a
  // basis); false for warm solves.
  bool slackStart_ = false;
  // The cold solve's switch from the exact to the approximate DSE update
  // (noteTauDensity): switched, the running tau and other densities, the
  // costly iterations.
  bool tauOff_ = false;
  double tauDens_ = 0, otherDens_ = 0;
  int64_t costlyTau_ = 0;
  static constexpr double kTauAverage = 0.05;
  static constexpr double kTauMinDensity = 0.01;
  static constexpr double kTauDenseRatio = 31.6227766;  // sqrt(1000)
  static constexpr double kTauCostlyShare = 0.05;
  static constexpr double kTauMinShare = 0.1;
  void noteTauDensity();
  void resetTauSwitch();
  bool perturbFreeAborted_ = false;     // this solve's entry perturbation was dropped
  bool perturbFreeSticky_ = false;      // a per-solve drop happened in this LP (mode 4)
  bool perturbFreeStructural_ = false;  // free-column density rule holds (modes 4, 5)
  int numFreeColumns_ = 0;
  int64_t solveIterations_ = 0;
  // Request::workLimit as a stop on the factor's cumulative iteration work
  // (kLpInf: none), set at solve entry; a recovery restart keeps the stop
  // of the solve's first attempt.
  double workStop_ = kLpInf;
  bool workDue() const { return workStop_ < kLpInf && factor_.iterationWork() >= workStop_; }
  // The work limit's check at an iteration start: also records the work of
  // the iteration that ended there (maxStepWork).
  bool stepWorkDue() {
    const double w = factor_.iterationWork();
    maxStepWork_ = std::max(maxStepWork_, w - stepWork0_);
    stepWork0_ = w;
    return workDue();
  }
  double stepWork0_ = 0, maxStepWork_ = 0;
  // Marks an iteration-limit result that the work stop ended.
  Result workMarked(Result res, const Request& request) const {
    if (res.status == Status::kIterationLimit && !res.internalCap && res.iterations < request.iterationLimit && workDue())
      res.workStop = true;
    return res;
  }
  // Last result (exports).
  double lastObjective_ = kLpInf;
  double lastDualBound_ = -kLpInf;
  bool exportBoundDuals_ = false;
  // The Lagrangian bound and the cutoff check: the vectors of the last
  // L(y), the memory of the last full check, the cost list of the screen
  // and the check cadence.
  struct BoundState {
    std::vector<double> y;        // m scaled y of the last L(y)
    std::vector<double> d;        // n scaled d~ (original costs) of the last L(y)
    std::vector<double> yRaw;     // the unrefined y of a cutoff check
    std::vector<double> y0, d0;   // the y0 bound's vectors while the y' bound runs
    double lastCheck = -kLpInf;   // L(y) of the last full check (-inf: no claim)
    double proofCharge = 0;       // screen less L(y) at the last finite full check
    double target = kLpInf;       // cutoff of the running check (early accept)
    std::vector<int32_t> costNz;  // variables with a nonzero original cost (screen)
    bool costNzDirty = true;
    int64_t lastCutoffCheck = -1000000;
    int64_t nextCutoffAt = 0;  // first iteration of the next screen / check
    int cutoffBackoff = 1;     // ... current back-off after failed full checks (iterations)
    // Sizing at load (n columns, m rows).
    void reset(int n, int m) {
      costNzDirty = true;
      y.assign(size_t(m), 0.0);
      d.assign(size_t(n), 0.0);
      y0.assign(size_t(m), 0.0);
      yRaw.assign(size_t(m), 0.0);
      d0.assign(size_t(n), 0.0);
    }
    // Sizing after a row event: the row vectors for m rows.
    void resizeRows(int m) {
      y.assign(size_t(m), 0.0);
      y0.assign(size_t(m), 0.0);
      yRaw.assign(size_t(m), 0.0);
      costNzDirty = true;
    }
  } bound_;
  std::vector<double> dRowScratch_, magRowScratch_;  // n: row-wise reduced costs
  std::vector<long double> dlRowScratch_;            // n: row-wise L(y) sums
  std::vector<double> zeroCost_;                     // n zeros (row-wise Farkas sums)
  bool denseA_ = false;                              // nnz(A) >= kDenseRatio (n + m)
  double rowwiseFraction() const { return denseA_ ? kRowwiseDualFraction : 0.0; }
  std::vector<int32_t> rayIndex_;
  std::vector<double> rayValue_;
  bool hasRay_ = false;
  std::vector<double> primalRay_;  // n (certifyRay)
  bool hasPrimalRay_ = false;
  // An attempt of the running solve ended Unreliable(kUnprovenUnbounded)
  // at a ray that passed only the tolerance test (certifyRay): the ray
  // (original units) and the basis it was found at, for recover()'s claim
  // after the chain.  Cleared at every solve entry.
  bool toleranceRay_ = false;
  std::vector<double> toleranceRayValue_;
  LpBasis toleranceRayBasis_;
  struct RayTerm {
    int32_t row;
    double a, r;
  };
  std::vector<RayTerm> rayTerms_;   // certifyRay scratch: terms by row
  std::vector<int32_t> raySupport_;  // certifyRay scratch: the ray's structurals
  IndexedVector rayAlpha_, rayRhs_, rayDelta_;  // certifyRay scratch (m)
  Counters counters_;
  uint64_t rng_ = 0x2545F4914F6CDD1Dull;
  // Random factor u in [0, 1) of the repair margin (shiftTarget), the tie
  // ladder and the stall perturbation: the next draw of rng_ (v and
  // purpose name the use).
  double drawUniform(int v, uint64_t purpose);
  std::chrono::steady_clock::time_point solveStart_;
};

}}  // namespace beers::lp

#endif
