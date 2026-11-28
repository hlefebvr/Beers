// Available under the MIT License; see LICENSE.
// The settings of one DualSimplex: the defaults below, which are the
// engine's constants, with the few BEERS_LP_* variables of the environment
// (Env: BEERS_LP_PERTURB_MAX_ROWS and the diagnostics), parsed once per
// process into Config::defaults(), which every engine copies at
// construction (DualSimplex::config()).  The adapter's lanes and the tests
// edit their engine's copy; no engine reads the environment after
// construction.
#ifndef BEERS_LP_CONFIG_H_
#define BEERS_LP_CONFIG_H_

#include <cstdint>
#include <cstdio>
#include <vector>

#include "beers/lp/BasisFactor.h"

namespace beers { namespace lp {

struct Config {
  // Cold restores (solveFromBasis on a live state) whose basic set differs
  // from the live one by at most exchangeMax exchanges replace the basics
  // through eta updates on the current factor, carrying the DSE weights
  // through the exchanges, instead of refactor + seeding.
  bool exchangeRestore = true;
  // Dual edge weights: exact DSE update (tau FTRAN per iteration) or the
  // Devex-style max rule w_i = max(w_i, (alpha_i / alpha_r)^2 w_r) without
  // the tau FTRAN (the chosen row's weight is recomputed exactly as
  // ||rho||^2 either way).  0 auto: approximate when m > approxWeightRows
  // (where weights are seeded as unit), 1 exact, 2 approximate.
  int weightUpdate = 1;
  // PRICE: at rho density >= 10% (the column-wise regime) take the
  // ascending row-wise pass when its work (eligible lengths of the rho rows
  // plus O(n + m)) is below priceRowsShare times the column pass's.  Bitwise
  // the same alphaRow as the column pass (both are test setters).
  bool priceAscendingRows = true;
  double priceRowsShare = 0.7;
  // Column-dual export: the fixed columns are summed row-wise over the
  // rows with y_i != 0 when the fixed columns hold at least
  // fixedRowwiseShare times those rows' nonzeros (exportFixedRowwise; tests
  // set 0 to take it always).  Bitwise the column-wise sums.
  double fixedRowwiseShare = 2.0;
  // ... tried only when the last export's fixed columns held at least
  // fixedRowwiseTry m nonzeros (tests set 0).
  double fixedRowwiseTry = 4.0;
  // kExactIfSmall seeds exact DSE weights at every size (exact seeds paid at
  // every measured size).
  int approxWeightRows = 2000;
  // Cold restores without exact seeding: a variable basic before and after
  // keeps its current DSE weight (by variable), new basics start at 1,
  // instead of all-unit weights.
  // Exact DSE seeding: 0 automatic (blocked BTRANs when the unit BTRANs
  // run dense, else unit BTRANs; deterministic), 1 blocked, 2 unit.
  int seedMode = 0;
  int exchangeMax = 16;
  // Compaction refactor after a row deletion once the factor's
  // ghost rows exceed max(ghostRefactorMin, ghostRefactorShare * m).
  double ghostRefactorShare = 0.1;
  int ghostRefactorMin = 8;
  // Eta representation: 0 full (position-indexed PFI etas),
  // 1 compact (structural-only etas keyed by variable), 2 auto (compact
  // for epochs whose A21 block holds >= 60% of the basic columns' entries,
  // see EtaMode::kAuto, and only on engines without the exact-DSE tau
  // FTRAN: the lambda-cleanup lane).  Applies from the next load().
  // The engine always runs auto; 0 / 1 are test setters (the row-event
  // tests' eta configurations), as is ftMode (Forrest-Tomlin per epoch:
  // auto in the engine, kOn / kOff forced by the tests).
  int compactEtas = 2;
  FtMode ftMode = FtMode::kAuto;
  // Ratio-test tie-break below tiePinnedMinRows rows: the seeded hash
  // within 10 % of the largest |ahat|; false (a test setter): the largest
  // |ahat|, lowest index on equal values.
  bool tieBreak = true;
  // Dual drift (|d - d_fresh| at each refactor) is measured net of the
  // recompute's rounding bound and relative (driftRelative), logged and
  // handed to the fresh-values rule; it is never a refactor trigger.
  // Net drift is relative to tolD_j + driftRelative |d_j|: drift of about
  // 1e-13 relative on large reduced costs is rounding no ratio-test or sign
  // decision can see.
  double driftRelative = 1e-9;
  bool driftLog = false;        // BEERS_LP_DRIFT_LOG: one stderr line per refactor
  bool debugObjective = false;  // tests: compare incremental vs exact objective
  int stallWindowMin = 50;
  // Degeneracy (design section 7): after PRICE, each ratio-test
  // candidate whose reduced cost is tied at zero (|d_j| <= tolD_j) and not
  // yet shifted gets a seeded cost shift xi_j = (1 + u) * perturbScale *
  // tolD_j in its feasible direction (lazy, local perturbation; scale 100
  // = 1e-5 in original units).  Shifts
  // are removed before any Optimal (removeShifts + primal cleanup);
  // Cutoff and Farkas certificates do not depend on them.
  // Entry perturbation (see perturbAtEntry / perturbMagEntry): when a
  // solve enters the pivoting loop, structurals get a cost perturbation
  // after Koberstein (2005), section 6.3.1, as a cost shift (persistent per
  // column, seeded); removed at optimality with every shift; certificates
  // use the original costs.  When / what to perturb (warm solves only,
  // zero-cost structurals, LPs below perturbMaxRows, free-column rule) are
  // this engine's own measured choices, not part of that recipe.
  // Zero-cost structurals only (the dual block of a KKT model), which brings
  // the pair-tree node counts into the native solver's range.  Sign +1 when
  // the lower bound is finite, -1 otherwise (towards the finite lower bound:
  // at optimality the perturbed objective picks the optimal-face vertex with
  // least multiplier mass); magnitudes in the costs as stored.  The
  // measured-negative variants are in solver_options.md, Removed options.
  // entryPerturb is set programmatically only: off on the cleanup lane's
  // LPs below its row gate (BeersLpCleanupLane) and on workspaces of models
  // outside the pair-tree route (BeersLpRoute), off or on in the tests;
  // entryPerturbMultiplier is a test setter.
  bool entryPerturb = true;
  double entryPerturbMultiplier = 1.0;
  // The caller's random seed.  0 keeps the engine's fixed sequences; any
  // other value salts every random choice of the engine with a hash of it:
  // the entry perturbation's magnitudes (mu_j of perturbMagEntry), the
  // ratio test's tie-break and the draws of the repair margin, the tie
  // ladder and the stall perturbation.  Read at load (the draws) and at
  // every solve (the rest); set before load.
  uint64_t seed = 0;
  // Entry perturbation also on cold solves (solveFromBasis: restores by
  // refactor or exchange, epochs).  Off by default: the perturbation
  // doubled the cold-restore iterations without changing the node counts.
  // The cleanup lane sets it on its LPs with at least kLanePerturbRows
  // (1000) rows.
  bool perturbColdSolves = false;
  // No entry perturbation on LPs with at least perturbMaxRows rows
  // (BEERS_LP_PERTURB_MAX_ROWS; 0 = no limit): on large LPs it multiplies
  // the warm iterations without a node-count gain, which is found on small
  // LPs only.
  int perturbMaxRows = 5000;
  // The entry perturbation of a standalone engine (every structural, also
  // the costed ones, with its single-entry exemption on LPs of at least
  // perturbMaxRows rows, and no size gate) without the rest of the
  // standalone configuration.  Set programmatically only, for one solve:
  // the cold route's solve of an auxiliary LP from the slack basis on the
  // workspace (BeersLpRoute::solveOnce).
  bool perturbCosted = false;
  // Free-column rule (perturbFreeAbort 5; 4 and 0 stay as the programmatic
  // settings the cleanup lane and the tests use).
  // 4 = no entry perturbation and no tie ladder in a solve where the
  // perturbation would turn a nonbasic free column dual infeasible (the
  // reference solver's outcome: found-free -> phase 1 unbounded ->
  // perturbation removed), after the first such solve the LP runs without
  // entry perturbation and tie ladder (sticky until the next load), and
  // an LP whose free structurals are at least perturbFreeShare of its
  // columns and at least perturbFreeMin is unperturbed from the load on
  // (the reference solver runs such LPs unperturbed: found-free -> phase 1
  // unbounded -> cleanup);
  // 5 (default) = only the structural rule of 4 (the per-solve check moved
  // whole-solver trees above the reference range).
  int perturbFreeAbort = 5;
  double perturbFreeShare = 0.025;
  int perturbFreeMin = 100;
  // Dual phase 1 for nonbasic variables whose reduced cost
  // demands an infinite side (cold restores of bases from other nodes,
  // releases): wrong signs up to phase1ShiftLimit * tolD_j are cost-shifted;
  // larger ones get an ARTIFICIAL finite bound on the demanded side,
  // at distance M = phase1Box * max(1, max_v |x_v|) (scaled units) from the
  // opposite bound (0 for free columns), and the variable moves there (one
  // batched FTRAN).  The basis is then dual feasible for the boxed LP and
  // the ordinary dual simplex (Harris + BFRT) runs on it.  An artificial
  // bound is released as soon as its variable enters the basis or flips to
  // its true side; the remaining ones are released when CHUZR finds no
  // infeasible row (variable moved to its true side, cost shift if its
  // reduced cost is wrong-signed beyond tolD, counted as
  // artificialAtBound).  Certificates always use the TRUE bounds: L(y)
  // selects an infinite bound (no claim) for a variable whose fresh d~
  // points at an artificial side, and a Farkas ray that leans on an
  // artificial bound is not certified (all artificial bounds are then
  // released and the loop continues).  No state with artificial bounds is
  // ever returned (finish releases them) or checkpointed.  Shifting every
  // such wrong sign instead runs the dual on distorted costs and leaves a
  // long primal cleanup.  0: cost shifts only (a test setter: the tests
  // that exercise the shift path);
  // 2: auxiliary-problem phase 1 instead of artificial bounds on the
  // original LP: the subproblem approach (Fourer 1994; Koberstein 2005,
  // section 4.2.1, problem 4.7): boxed and fixed [0, 0] (not eligible),
  // lower-only [0, 1], upper-only [-1, 0], free [-F, F] with F =
  // phase1FreeBound (Koberstein's free-variable weight 1e4, eq. 4.8, which
  // favours pivoting free variables into the basis); a free nonbasic with
  // |d| <= tolD stays free; the dual simplex runs on that LP (no cutoff or infeasibility
  // claim: it is feasible at x = 0), minimising the total dual
  // infeasibility; at its optimum the true bounds come back, nonbasics
  // move to the side their d demands (still wrong-signed: cost shift) and
  // the ordinary dual phase 2 continues from a dual-feasible basis with
  // valid L(y) at every check.
  // 3 (DEFAULT): adaptive, per LP, for the solves that meet a large wrong
  // sign.  Neither path wins everywhere: the shift path is expensive
  // exactly when the shifted columns stay nonbasic and the primal cleanup
  // has to move them after shift removal; a phase-1 run costs a few
  // iterations plus a different phase-2 start.  The engine keeps an EWMA
  // of the primal-cleanup iterations of shift-path solves; above
  // phase1SwitchIters (after 8 samples) such solves run phase 1 instead,
  // except every 16th, which keeps measuring the shift path.  A start
  // from the slack basis takes phase 1 (its wrong signs are the LP's own
  // costs, not the edits the adaptive choice measures).
  // The engine always runs 3; 0 and 2 are test setters.
  int dualPhase1 = 3;
  // The phase-1 side of mode 3 below phase1LargeRows: the artificial
  // box (mode 1) instead of the auxiliary problem (mode 2).  Set by the
  // adapter's pair-tree node workspace: there the wrong signs that reach a
  // phase 1 are a few unfixed columns, which the box finishes in fewer
  // iterations than the auxiliary problem, the cost shifts and the primal
  // cleanup.  The cleanup lane keeps the auxiliary problem.
  bool phase1ArtificialBox = false;
  double phase1SwitchIters = 16.0;
  double phase1ShiftLimit = 100.0;
  double phase1Box = 1000.0;
  // phase1LargeRows: on LPs with at least this many rows
  // the adaptive mode 3 runs the auxiliary phase 1 (mode 2) on every large
  // wrong sign (0 = off).  The adaptive choice learns from the primal
  // cleanup after shift-path solves, which capped probe sides never reach,
  // so on their own it never switches there.
  // phase1FreeBox: the auxiliary phase 1 boxes every
  // nonbasic free column to [-F, F] (phase1FreeBound, as problem 4.7 boxes
  // every free variable), also those with |d| <= tolD (placed at -F when
  // d >= 0, at F otherwise) (1 = every LP, 2 = LPs with at least
  // phase1LargeRows rows, 0 = off).  The free columns at +-F make the
  // rows they meet primal infeasible in the auxiliary LP, so CHUZR leaves
  // on those (low DSE weight, sparse BTRAN) and the free columns enter.
  // Without the box the d = 0 free columns sit at 0 and the auxiliary LP
  // leaves on dense rows.  Default on LPs with m >= 10000, with the phase-1
  // resume below.
  int phase1LargeRows = 10000;
  int phase1FreeBox = 2;
  // F of the auxiliary phase 1 free box.
  double phase1FreeBound = 1e4;
  // On LPs with at least phase1LargeRows rows, when an iteration / time
  // limit cuts a solve's phase 1 (its leftover wrong signs are cost-shifted
  // at the exit), the next warm solve on that state removes every shift and
  // repairs afresh, so phase 1 runs again, as the reference solver
  // re-enters its dual phase 1.  Installs, restores and loads drop the mark
  // (phase1Resume_).
  // The Harris ratio-test tolerance ramps 0.5 -> 0.99 tolD over the first
  // 100 updates after a refactor (a standalone solve keeps 0.5 tolD).
  // Wrong-signed reduced costs created by the entry perturbation (basic
  // perturbed costs move y, hence every d_j) are repaired by cost shifts
  // only, as the reference solver does after its perturbation (it forces
  // phase 2 and never flips a boxed variable there): a flip moved a boxed
  // column across its whole range.
  // Those perturbation-repair shifts land at d = (1 + u) shiftMarginScale
  // tolD on the feasible side instead of exactly 0, so the repairs do not
  // manufacture exact dual-degenerate ties (shiftTarget).
  double shiftMarginScale = 0.1;
  double perturbScale = 100.0;
  // Tie-ladder scale on the LPs the size gate leaves without entry
  // perturbation (m >= perturbMaxRows; <= 0 = perturbScale), default 30.  There the ladder is the only perturbation
  // and 100 tolD shifts reorder real reduced costs.
  double perturbScaleLarge = 30;
  // tiePerturbedMinInfeas, default 10: no tie ladder in a
  // solve that took the entry perturbation with at least this many primal
  // infeasibilities at entry (node switches, large bound diffs); the ladder
  // stays in every other solve (cold entries, LPs past the size gate,
  // perturbed solves entering near-feasible).  In the large-diff solves the
  // ladder's 100 tolD shifts on the logicals the zero-cost entry
  // perturbation leaves tied outweigh it and slow those solves down; the
  // near-feasible solves need the ladder.  0 = ladder in every solve; a
  // huge value has the same effect.
  int tiePerturbedMinInfeas = 10;
  // tiePinnedGate, tiePinnedMinRows: no tie ladder in an
  // iteration whose dual step is pinned at zero by a candidate the ladder
  // does not shift (tieStepPinned: a free column at d_j = 0, or an
  // infinite-range candidate wrong-signed beyond the Harris slack), on LPs
  // with at least tiePinnedMinRows rows (0 = all).  There the ladder cannot
  // make the step positive; it only took the shifted (mostly sparse)
  // candidates out of the Harris group, so the entering column came from
  // the free / previously shifted rest (the reference solver takes zero
  // dual steps there as well).  Default on at m >= 20000: smaller LPs whose
  // warm solves need the ladder lose with it.
  bool tiePinnedGate = true;
  int tiePinnedMinRows = 20000;
  // tiePinnedMaxFree: a pin skips the ladder only when at most this many
  // free columns pin the step (-1: always).  With many tied free columns at
  // d = 0 the ladder restricts the Harris group to them, a free column
  // enters and stays basic; skipping the ladder there kept them nonbasic
  // and pinning.  Default 32.
  int tiePinnedMaxFree = 32;
  // tieBreakLarge: ratio-test tie-break on LPs with at least
  // tiePinnedMinRows rows (0 = every LP):
  // -1 as on smaller LPs (tieBreak), 0 the largest |ahat| (lowest index on
  // equal values), 1 the
  // seeded hash within 10% (the small-LP default), 2 the fewest
  // column entries within 10% of the largest |ahat|, hash on equal counts
  // (a column with few entries tends to give a sparse alpha column).
  // Default 2, with the pinned gate.
  int tieBreakLarge = 2;
  // Perturb only after this many zero dual steps (degenerate pivots) in the
  // solve: short solves then never pay the perturbation and its removal.
  int perturbAfterDegenerate = 3;
  // Shift removal updates d (nonbasic: own d_j; basic: BTRAN of dc_B +
  // PRICE) instead of recomputing the duals.
  // Objective impact |d_j| * range_j above which a boxed wrong-sign dual is
  // flipped at optimality (relative to max(1, |objective|)).
  double cleanupImpact = 1e-9;
  // Optimal exit scan of EVERY boxed nonbasic (structurals and logicals)
  // for a wrong-signed reduced cost with impact above cleanupImpact (flipped,
  // the dual loop finishes).  The verification hands only structurals to the
  // flip cleanup, and primal phase 2 stops at tolD on boxed variables, so a
  // ranged row at a bound with |y_i| < tolD on the wrong side would
  // survive with an objective above the optimum (an unsafe node bound).
  // Runs at every Optimal / zero-pivot exit.
  // After shift removal, unboxed nonbasics wrong-signed beyond this
  // fraction of tolD are repaired by the primal cleanup (their error is
  // unbounded in objective terms).
  double unboxedCleanupTol = 0.01;
  // unboxedCleanupTolLarge: the same fraction on LPs with at least
  // phase1LargeRows rows (0 = unboxedCleanupTol).  The phase-1 paths there
  // (auxiliary phase 1 with the free box) can reach a vertex whose only
  // defect is an unboxed row logical wrong-signed inside 0.01 tolD, yet
  // above the optimum; 0.001 sends it to the primal cleanup.
  double unboxedCleanupTolLarge = 0.001;
  // Infeasibility rule (no environment knob; set by the consumer).  false
  // (node LPs): the native solver's absolute rule -- after the artificial
  // bounds are released and a fresh factor retried, a leaving row with no
  // ratio-test candidate whose violation of its true bounds and whose
  // ray's gap both exceed tolP (absolute, not scaled by the ray's norm;
  // in the leaving variable's original and scaled units)
  // proves the LP infeasible; its ray is exported whether or not it passes
  // the tolP-relaxed Farkas test, and the ray's consumers check it
  // themselves (DualSimplex::chooseColumn).  true (the lambda-cleanup
  // lane): only a ray passing the tolP-relaxed test proves; a failing row
  // is rejected and, with no other row resolving, the solve ends
  // Unreliable(kUnprovenInfeasible).  The lane's Infeasible answers are
  // subtree prunes rather than node-LP statuses, and its unproven declines
  // are rare, so it keeps the certified rule at no measurable cost.  With
  // recoverDeclines and toleranceClaim, what either rule leaves unproven
  // may still be answered by the recovery chain's tolerance claim.
  bool certifiedInfeasible = false;
  // The engine answers the LP on its own: no fallback solver re-solves a
  // declined solve (a cold LP solved to the end, as the replay driver's
  // cold configuration does).  The node route and the cleanup lane leave it
  // off: there a decline costs one native re-solve, so the engine gives up
  // early.  With it on, the dual loop recovers where it would otherwise
  // decline (beers_lp_design.md, sections 6 and 7).
  bool standalone = false;
  // A solve that would end Unreliable restarts by itself first (no
  // environment knob; set by the consumer, the node route).  For a
  // rejected pivot, for dual infeasibility left after the shift removal
  // and for a stall: from the basis it reached, then from the basis it
  // started from, each installed afresh.  Then, for every reason, from
  // its start basis once more as a standalone solve with the entry
  // perturbation (DualSimplex::recover; beers_lp_design.md, section 7.2).
  // Off, such a solve ends Unreliable at once.
  bool recoverDeclines = false;
  // With recoverDeclines: a solve the chain leaves Unreliable is answered
  // Infeasible by the tolerance claim when its standalone step met a
  // leaving row that passes the tolerance test (DualSimplex::recover;
  // beers_lp.md, section 4.7), or Unbounded when one of its attempts ended
  // at a ray whose row residues are within the rounding bound of their
  // rows (beers_lp.md, section 2.7).  The lambda-cleanup lane clears it for
  // its solves at the lane's own primal tolerance and sets it for the
  // re-solve at the standard one.
  bool toleranceClaim = true;
  // Farkas ray conditioning (the check itself is exact for the chosen
  // vector, so these only affect how often a ray is certified):
  // one refinement step of ybar on the basic columns, and ray entries
  // below farkasDropRel * max|ybar| (scaled) set to zero.
  int farkasRefineSteps = 1;
  int boundRefineSteps = 1;  // same for y of the Lagrangian bound
  // Cutoff claims and limit bounds use L(y) of the LP with every bound
  // relaxed by tolP (see lagrangianBound); false = the exact-LP bound
  // (used internally where the exact bound is needed).
  bool relaxedBound = true;
  // Cutoff trigger: every full check is gated by cutoffScreen() >
  // cutoff + margin; the screen runs every iteration, failed full checks
  // back off geometrically up to cutoffBackoffCap.
  double cutoffScreenMargin = 1e-9;  // relative to 1 + |cutoff|
  int cutoffBackoffCap = 32;         // failed full checks
  // Install moves only the columns whose eligibility changed when
  // their entries times this cost stay below nnz(A) (else full partition
  // build); <= 0 always builds.
  double eligDiffCost = 3.0;
  // L(y) tries y from the original basic costs first, then the shifted-cost
  // y.  It cleans y before computing d~: entries below
  // boundDropRel * max |y| and entries pointing at an infinite row side
  // are set to 0 (any y gives a valid bound).
  double boundDropRel = 1e-14;
  double farkasDropRel = 1e-12;
  // Optimal verification: incremental after a fully verified Optimal;
  // the full pass runs after any refactor / recompute / restore, when the
  // dirty work exceeds kVerifyFullFraction * (2 nnz(A) + n + m) (the full
  // pass's work), and on every
  // kVerifyFullPeriod-th verification.
  bool incrementalVerify = true;
  // Activations (restore by tag) keep the incremental verification base,
  // marking what differs between the live state and the checkpoint dirty.
  // Primal polish before Optimal: basics violating a bound by more
  // than polishFraction * tolP are pivoted out (at most 2 rounds per
  // solve); 1 disables it.
  double polishFraction = 0.01;
  // Fresh x_B and duals before Optimal: when the last
  // measured drift exceeds 1, after 64 iterations without fresh values, or
  // once a refactor recompute measured primal drift above
  // freshPrimalDrift (relative) on this LP.  The threshold separates
  // defective drift (1e-4 and above) from rounding (1e-6 and below), which
  // would only cost extra full verifications.
  double freshPrimalDrift = 1e-5;
  // Verification-measured objective error sum_i |y_i| |(A x)_i - s_i|
  // over rows at a bound, relative to max(1, |objective|), above which the
  // Optimal exit takes fresh values (<= 0 off).
  double freshObjError = 1e-8;
  // Full reduced-cost passes (d recompute, L(y), verification) run
  // row-wise over the rows with y_i != 0 when those hold at most this
  // fraction of nnz(A) (<= 0 always column-wise).
  double rowwiseDualFraction = 0.3;
  // The dense-A passes (row-wise reduced costs, PRICE and Farkas sums,
  // the eligible-partition diff at install, the verification estimate) are
  // used only when nnz(A) >= denseRatio (n + m) (0 = always): on sparse LPs their gain is small and their different rounding
  // and partition order only move the pivot path.
  double denseRatio = 32.0;
  // Incremental verification of the duals by row-wise delta updates of
  // the verified d_j (work = lengths of the rows whose dual moved) instead
  // of recomputing every column meeting them; a column whose charged
  // update drift exceeds deltaDriftFraction * tolD_j is recomputed fresh.
  double deltaDriftFraction = 0.01;
  // Primal phase 2.  Pricing: 1 Devex reference weights (the
  // engine's), 0 Dantzig (|d_j| / tolD_j; a test setter: the fuzz and the
  // captured cost-edit regressions); both over the maintained candidate set.
  int primalPricing = 1;
  // DSE weight update in primal iterations: exact (one tau FTRAN each, so
  // a following dual solve starts from exact weights) or the max rule (no
  // tau FTRAN, as weightUpdate = 2).  -1 (default) follows the dual
  // loop's update (exact iff weightUpdate == 1, or 0 with m <=
  // approxWeightRows): the lambda-cleanup lane runs approximate weights, so
  // its primal iterations skip the tau FTRAN too; 1 exact, 0 approximate
  // (forced: test setters, as primalPricing).
  int primalExactWeights = -1;
  // Lazy bound perturbation against primal degeneracy: after
  // primalPerturbAfter zero steps in a run, degenerate blockers get their
  // blocking bound moved outward by (1 + u) primalPerturbScale tolP_v;
  // removed before every exit of the run (false: a test setter).
  bool primalPerturb = true;
  int primalPerturbAfter = 3;
  double primalPerturbScale = 100.0;
  // Certify zero-cost unblocked rays as noise (false: a test setter).
  bool rayExemptOn = true;
  double rayZeroFraction = 0.1;
  int maxNoiseRefines = 2;  // refined dual recomputes per solve before exempting

  FILE* itLog = nullptr;  // BEERS_LP_ITLOG (diagnostic)

  // Diagnostics (BEERS_LP_ITLOG, _ITLOG_VARS, _SOLVE_LOG, _PERTURB_LOG):
  // the shared iteration log and its watched variables, the per-solve log,
  // the entry-perturbation bounds line at load.
  std::vector<int> itLogVars;
  FILE* solveLog = nullptr;
  bool perturbLog = false;

  // The defaults with the environment's settings (first call parses).
  static const Config& defaults();
};

}}  // namespace beers::lp

#endif
