# Determinism

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

## Current contract (2026-11-20)

Budget units and execution scheduling are independent. `BEERS_DETERMINISTIC=1`
(default) selects LP work budgets at every thread count; `=0` explicitly
selects wall budgets. Neither setting overrides the requested number of threads.
This applies both to the standalone driver and library callers, including raw
thread-option overrides.

A one-thread run with work budgets uses a serial algorithm schedule and reports
`Deterministic yes`. At `-j >= 2`, the existing parallel phases are enabled and
work budgets remain on by default, but the banner reports `Deterministic no`.
Worker completion and incumbent injection order can change the search trajectory;
tick budgets do not make parallel execution repeatable. `--serial-tree` only
serializes the tree, so it does not establish determinism for a multithreaded run:
the tree search is serial, but the parallel root phases still run and can
change the trajectory.  (From 2026-11-23 to 2026-11-27 a model with
complementarity pairs and integer columns got that serial tree by default at
`-j >= 2`; issue #82, [parallel_tree_search.md](parallel_tree_search.md).)
Where a tree restart fires in the asynchronous tree depends on timing too.
Ordinary HiGHS outside the bilevel driver keeps its existing options and behavior.

For a fixed backend, build, seed and settings, single-thread work/node-limited
runs are repeatable before the **global hard wall deadline** binds. Global truncation
can occur at different points under different load. No cross-backend tree,
work-unit or wall-performance equivalence is claimed. External heuristic
callbacks must themselves be deterministic and cooperate with the supplied
budget/deadline services; arbitrary wall-dependent user code is outside this
contract.

The HiGHS backend's work unit is the HEkk tick.
`BEERS_TICKS_PER_SEC` remains the policy conversion from a nominal budget to work
units.

Nominal budgets are independent of measured preparation time. Preparation
reduces only the global hard wall allowance. Greedy, rounding, root/node pools,
PADM rescue, DVS, CLNS, strategy closure and probe-pass admission use work
rather than phase wall reads. Native work may omit parts of an LP solve; the
capability contract distinguishes this from counting all work. On the HiGHS
backend the auxiliary LPs (`make_aux_lp`) also book their PRICE / CHUZC /
CHUZR scans, their LP presolve and postsolve, and their model loads, and a
work stop bounds the presolve too (2026-11-16, "Auxiliary-LP clock" below);
PADM's block solves book their presolve and postsolve in PADM's own measure
(2026-11-16); the node-LP route and the λ-cleanup lane book the synthetic ticks
only. Follower
recession checking charges deterministic structural admission (1 + 8 times
follower columns, rows, matrix/objective entries) and caps the remaining LP
work; structural exhaustion is inconclusive, never a certificate. Its scans
and exact verification also retain the global deadline. User service and
callback admissions charge a fixed 5000 policy work units so zero-pivot calls
still advance their accounts.

The optional Slater pipeline, which refused deterministic mode, was removed on
2026-10-25. The historical wall-pool compromise and relative wall safety caps
below have been superseded by this user-requested repeatability policy.
They remain measurement history, not current exceptions to the contract.

Match jobs, threads, limits and membership when measuring performance, using
the evaluation repository's benchmark skill. This architectural change carries
no performance claim.

## The solve's own work (issue #461, 2026-12-15)

W is the solve's own work so far with every heuristic's work excluded, in LP
work units (`BeersObjectLp::effort()`, the simplex ticks; `BEERS_TICKS_PER_SEC`
of them make one effort second). It is the reference of the heuristic ledger
that follows #461; today it is only computed and reported (the solving
report's `Work` row, its parts under `-V`), and no decision reads it. The
budgets' clock `heur_clock()` still reads `HighsCallbackOutput::synthetic_ticks`,
the master joint LP alone (`HighsMipSolverData::setCallbackDataOut`).

**How it is booked.** An LP that counts as the solve's own work has a work
account (`BeersObjectLp::setWorkAccount`); at the end of each solve and before
each model load it adds the growth of its `effort()` since its last booking
(`BeersObjectLp.cpp`, `bookWork`). Nothing is added per simplex iteration, and
a read of W sums a handful of doubles (`HighsMipSolverData::solveWork`,
`beers/mip/MipSolverDataWork.cpp`). A new LP and an LP copy start without an
account, so an LP is in W only where its owner attaches it; the LP copies of
the heuristics never are.

**Inventory of the work booked today** (by file and function; line numbers
drift):

| Work | Where it is booked | Unit | Deterministic at `-j 1` | In W |
|---|---|---|---|---|
| Joint LP of the master worker: root LP, separation re-solves, strong branching, node LPs, lambda-probe re-solves | `lps[0]`, attached in the `HighsMipSolverData` constructor; its effort is also `synthetic_ticks` (`HighsMipSolverData::setCallbackDataOut`) and the `-V` row `Synthetic ticks` | ticks | yes | yes, `joint` |
| Joint LPs of the other tree workers | `TreeSearchDriver::createNewWorkers` | ticks | (`-j >= 2` only) | yes, `joint` |
| Face LPs | `HighsLpRelaxation` face lane (`LpRelaxationFace.cpp`, where `face_lp_` is created); report-only `stats.ticks` there | ticks | yes | yes, `face` |
| Node lambda clean-up LPs | `DefaultNodeRelaxation::branchingDuals` (attach), `buildWorkerLp` (`LambdaCleanup.cpp`); the lane's report-only `stats_.ticks` (`BeersLpCleanupLane.cpp`) | ticks | yes | yes, `cleanup` |
| Leaf lambda completions (relaxations without joint duals) | `HighsSearch::completeLeafLambda` | ticks | yes | yes, `completion` |
| Fallback node LPs (unsolved node, recovery evaluation) | `HighsSearch::branch`'s fresh-LP fallback for an unsolved node, `HighsSearch::recoverWithJointRelaxation` | ticks | yes | yes, `joint` |
| Recovery IPM of an iteration-limited LP | `HighsLpRelaxation::run`'s IPM recovery | ticks: IPX and crossover book none, so this share of `joint` is the simplex work after them only | yes | yes, `joint` (simplex part) |
| Complementarity probe LPs (serial, restart check, sniff copies, parallel side workers) | `compl_probe_.lp` where it is created (`MipSolverDataProbe.cpp`), the side workers' tallies added after their join (`complementarityRootProbe`), the sniff copy in `probePass`; the probe's admission meter `compl_probe_.total_effort` (`complementarityRootProbe`, the restart check in `MipSolverDataRestart.cpp`) adds propagation work, deterministic mode only | ticks | yes | yes, `probe` |
| Strong-duality root block LPs (first LP, EF, plain optimum) | `addSdRootAggregateModelRows`; `sd_first_lp_ticks` / `root_seed_ticks_` (`MipSolverDataRoot.cpp`) feed `firstlp_ticks_` | ticks | yes | yes, `sd_root` |
| Root LP race lanes | `HighsLpRelaxation::raceLp` (lane threads), added after the join by `runRootRace` and `addSdRootAggregateModelRows` | ticks: IPX and crossover book none, so `root_race` is the lanes' simplex work only (a simplex lane, the LP that finishes a crossover basis) | (raced at `-j >= 2`; the winner depends on timing) | yes, `root_race` (simplex part) |
| Completion (greedy) | `BilevelGreedy::ticks_used` | auxiliary clock | yes | no (heuristic) |
| Polish | `BilevelRounding::effort_used` | auxiliary clock | yes | no |
| PADM blocks | the block clock (`padm_block.cpp`, `BeersLpWorkClock::kBlock`) | block measure | yes | no |
| DVS | its work model (`DualVertexSearch::effort`) | model | yes | no |
| CLNS | its work model (`HighsPrimalHeuristics::complementarityLns`, `clns_effort_`) | model | yes | no |
| User heuristics and their services | their accounts, `kUserCertFixedTicks` (`kkt_heuristics_user.cpp`) | ticks + fixed | when the callback is | no |
| Root lambda overlay | its clean-up worker's ticks and the repair LP's (`HighsMipSolverData::rootLambdaOverlay`) | ticks, booked nowhere | yes | no |
| Stock dives (RENS/RINS dives, CLNS's search) on LP copies | the dive route's `dive_work_charged` (`BeersLpRoute.cpp`) | ticks | yes | no |
| Guessed-cutoff and stock sub-MIPs | `MipCounters::guessed_cutoff_lp_iterations_`, `heuristic_lp_iterations` | LP iterations | yes | no |
| Repair LPs of the acceptance gate | `repair_ticks_` (`HighsMipSolverData::transformNewIntegerFeasibleSolution`) | ticks | yes | no |

**What the IPX rows leave out.** At `-j >= 2` each IPX lane of the root LP
race runs beside the dual simplex for the whole race, so the work W omits is
of the order of the root LP's joint work per lane (ex10_0_100 at `-j 3`: an
IPX lane of 16 IPM and 7845 crossover iterations beside a dual simplex of
37.5 effort-s, `root_race` 0). For a work-relative budget this matters only
at the root at `-j >= 2`; at `-j 1` no lane runs.

**Units in both modes.** W is LP work in ticks under `BEERS_DETERMINISTIC=1`
and under `=0` alike: the report prints it divided by `BEERS_TICKS_PER_SEC`,
in effort seconds, in both modes. Wall mode does not turn W into wall
seconds; only the heuristics' own charges change unit there (the Heuristics
table's `budget-s` column, heuristics.md, "Heuristics report").

**What W does not cover, and why.** MIP presolve and the separators' own work
(cut generation, aggregation, tableau rows outside a solve) book no work
anywhere, so there is nothing to add; the LP re-solves between separation
rounds are in `joint`. Domain propagation counts its own units
(`HighsDomain::getPropWork`, `getScanWork`) that no calibration ties to ticks;
W stays LP work. The repair LPs of the acceptance gate and the user-solution
dual repair serve whichever producer offered the point, heuristics above all,
and stay out. The bilevel presolve's LPs run before the MIP solve (W starts
there). The relaxation verdict LP of `decideUnboundedOrInfeasible` runs after
the search. A node relaxation without a joint LP (none in the tree; the
interface's `cumulativeWork()`) is not added: such a relaxation's LPs book
nothing unless it attaches them.

**One solve per `Solver`.** W starts at zero with each MIP solve (its accounts
live in the MIP solver's data). The heuristics report's tallies and the root
pool's running total `heur_charged_total_` live in `SolverHeuristics`, as
long as the `Solver`, like the rest of the heuristic budget state (the node
pools, the latches); none of it is reset between two `Solver::solve` calls on
one object, so a second solve would add to the first one's rows.

**When the workers' work becomes visible.** The master worker's tally and the
solving thread's accounts are current at every read. The other tree workers'
tallies are copied at sync points (`HighsMipSolverData::syncSolveWork`): at
each pause of the asynchronous tree, before the deferred node heuristics run
(`AsyncTreeSearch::pauseAndSync`), at its end (`AsyncTreeSearch::finish`), at
the end of each round of the parallel round loop (`TreeSearchDriver::runTask`),
and before workers are destroyed (their tallies retire,
`TreeSearchDriver::destroyOldWorkers`). Under `-V` the Work rows split the
tree workers' part into master, others (as of the last sync point) and
retired. The probe's side
workers and the race lanes are added after their join. At `-j 1` there are no
other workers, so W at a read is exact and repeatable for a fixed build, seed
and settings, before the global wall deadline binds; at `-j >= 2` it is what
the last sync point saw, which is as reproducible as the search (not).

`beers_unit_solve_work` checks the booking of one LP, that `copyFrom` keeps
the target's account, that the master joint LP books exactly its effort into W
and that a copied relaxation books nothing. `beers_work_report` checks W > 0,
the root's W no larger than the end's, W's joint part against the master LP's
own counter (`Synthetic ticks`) at `-j 1`, two `-j 1` runs printing the same W,
and at `-j 2` on a restarting asynchronous tree that the destroyed workers'
work is in W.

# Staged: determinism / effort accounting (from source comments)

## Why wall-clock budgets are irreproducible (from det_effort.hpp, file header)

Heuristic effort in this solver is budgeted in wall clock: pools measured in
seconds, a warm-up gate on running_time, and per-run deadlines checked
against steady_clock. That makes the whole solve irreproducible, because
machine speed decides how often a heuristic runs and how much it does per
run, and every such run can move the incumbent and re-shape the tree.
Deterministic mode keeps all of those budgets and constants but denominates
them in WORK rather than time.

## Unit choice measurement: ticks vs LP iterations (from det_effort.hpp, file header)

Unit choice is measured, not assumed. Over 8 instances spanning 100..1800
rows the candidate units tracked wall time as:

    LP iterations / s    max/min 39.5x   (CV 0.65)
    synthetic ticks / s  max/min  3.0x   (CV 0.40)

so ticks (HFactor's count_pivot\*20 + count_entry\*10, i.e. work rather than
events) are about 13x the better proxy. A raw iteration count fails because
a 1800-row LP grinds through iterations ~35x slower than a 100-row one. The
residual 3x spread is a documented tolerance: a budget calibrated to T
seconds lands within roughly that factor of T.

## BEERS_DETERMINISTIC default-flip measurement (from det_effort.hpp, det_effort())

Flipped to default ON after measuring it on the full curated set (434
instances, TL 300, -j 1, four images on a per-instance barrier): the same
binary with the flag toggled solved 250 instances either way -- none gained,
none lost -- at -0.7% geomean time and -0.3% geomean nodes. So
reproducibility here is free, not a trade.

KNOWN LIMITATION: the conversion constants are calibrated on the machine
that measured them. A budget is a fixed amount of WORK, so on slower
hardware it takes proportionally more wall clock -- i.e. a larger share of a
wall-clock time limit than it was tuned for. A truncate-only wall-clock cap
(one that may shorten a budget but never extend it, leaving runs
reproducible wherever it does not bite) is the intended follow-up; it is
deliberately NOT bundled with det_effort because it would change behaviour
on the reference machine too and wants its own validation.

## PADM hard wall-stop bug history (from padm/default_terminator.hpp, terminate())

The wall-clock check used to be the `else` branch of the tick check, so a
tick budget disabled it entirely and PADM could run unbounded in wall time
(the tick<->seconds constants are calibrated on one machine, see
util/det_effort.hpp, so a tick budget systematically overshoots wall time
wherever that calibration is optimistic). Two failures came from that:

- neos-3754224-navua_0_100 reported "Time limit reached" at Timing 396.63
  against -t 300 and was SIGKILLed by the benchmark harness's time-limit +
  120s grace;
- neos-3754480-nidda_0_100 threw out of the node heuristic -- ticks remained
  while the wall budget was spent, so the loop ran on and handed solve_1st a
  ~0 time limit, which HiGHS aborts at iteration 0 with model status kNotset
  => HighsStatus::kError.

The fix is the truncate-only wall cap det_effort.hpp names as the intended
follow-up: it may only SHORTEN a budget, so runs stay reproducible wherever
it does not bite, and where it does bite the alternative was violating the
caller's time limit.
# Staged from kkt_reformulation.h -> determinism.md

## Why deterministic mode replaces (not drops) the node-PADM time limit (from kkt_reformulation.h, padm_run_node)

max_iteration(20) bounds the alternations, but the time limit is frequently the binding stop: simply removing it cost interdiction45-3 +24% time and +72% nodes. Deterministic mode therefore replaces it with an equivalent budget -- the same seconds converted to synthetic ticks, which is what PADM then stops on.

## PADM block solves: PRICE/CHUZC/CHUZR scan work (2026-11-10)

Native ticks count factor solves only; PRICE and CHUZC are free, so a wide PADM block was almost uncharged: nw04-0.100000's 1st block (37 rows, 87482 columns, 724k nonzeros) charged 2950 ticks per primal iteration against 1.65 ms of wall (Mac), and with the node-LP engine of PR #49 (switched on, PR #49 only) one node-PADM run let a block LP run 109618 iterations (165 s wall, charged 0.33 s).

**Measure.** HEkk keeps a third monotone counter, `cumulative_scan_work_` (`Highs::cumulativeScanWork()`), of the matrix and vector entries the simplex kernels visit, charged once per kernel call from counts the call already holds (no timer, no per-entry increment):

- PRICE (`tableauRowPrice`, `fullPrice`, the PRICE in `computeDual`, the phase-1 feasibility-change PRICE, the dual exact-bound checks and the sliced PRICE, summed after the join): column-wise every matrix entry plus two passes over the columns; row-wise the support rows' entries (partition prefix) plus support and result counts (`HEkk::priceScanWork`).
- Dual simplex: CHUZR (the infeasibility list, or every row), CHUZC pack/possible/final (pack and work counts), the dual update (pack count), the primal and edge-weight update (2 x column count).
- Primal simplex: the full CHUZC scan (nonbasic free set plus every variable; it also runs as the check of hyper-sparse CHUZC), CHUZR (2 x column count), the update (column count + 3 x (row_ap + row_ep counts)), computePrimal (one pass over the variables).

The counter feeds no reinversion decision and no existing budget: `cumulativeSyntheticTick()` and the build ticks are unchanged, so plain HiGHS and every other tick consumer (MIP effort measures, LP backend work stops, lambda probe, DVS, polish, greedy, cleanup, the CPLEX conversion) behave bitwise as before (9 MIPLIB/netlib models, `threads=1`: identical status, objective, nodes, LP iterations and synthetic ticks). Only PADM reads it: the block work (`HighsLpBackend::blockWorkOf`, the `HighsLpWork::kBlock` accounting of a block on the LP interface) = update + build / 64 + 0.25 x scan (since 2026-11-16 plus 26 x presolve units + 0.73 x postsolve units, "PADM block presolve and postsolve" below), in `PadmReformulation::synthetic_ticks()` and in the per-solve clamp alike.

**Calibration (0.25 policy ticks per entry).** Every PADM block solve of seven instances (nw04-0.1, nursesched-sprint02, mod010-0.5, cap6000-0.9, OR10x500-0.50_2-50, interKP-300-100-2-2, neos-1337307; a 48-core machine, `-t 120`, `BEERS_PADM_SUBSOLVE_TRACE`):

| block | m x n | scan / factor | ns per entry | work/wall, factor only | work/wall, w = 0.25 |
|---|---|---|---|---|---|
| nw04 1st | 37 x 87482 | 568 | 1.23 (pure scan) | 1.4e6 | 2.05e8 |
| mod010 1st | 147 x 2655 | 1.9 | ~1.9 | 2.0e8 | 2.9e8 |
| sprint02 1st | 3523 x 10250 | 2.5 | ~2.0 | 1.3e8 | 2.1e8 |
| OR10x500 1st | 511 x 1000 | 1.1 | ~1.3 | 3.8e8 | 4.5e8 |
| typical 2nd blocks | | 0.08-0.5 | | 3.3e7-5.6e8 | +2-13 % |

At the policy rate (`det_ticks_per_sec()` = 2.1e8) the scan-bound nw04 block costs 0.26 ticks per entry; the development-machine figures in T1 and the PR #53 policy bisect give 0.28 (nw04) and 0.31 (sprint02). Over all blocks the work/wall log-sd falls from 1.71 (factor only) to 0.91 and is flat for 0.25-0.5. One constant, 0.25, is used (`kPolicyTicksPerScanEntry`). Ordinary blocks get +2-50 % (scan/factor 0.1-1.9 x 0.25); the sprint02 root 1st block is charged 2.3e8 per wall second, about its measured Mac wall equivalent, below its probe clamp.

**Effect** (pin-node-lp report on the honest PADM tick measure, 2026-11-10; seeds 0-4, both launch orders, same L3 group, `-t 300`). The clamp now stops the wide nw04 block (largest single node-PADM solve 15 s instead of 28 s; PADM block wall per 300 s run 18-28 s instead of 20-71 s, against a 6 s node pool), and the honest charge moves the two instances whose PADM success relied on uncharged work: nursesched-sprint02's root first-alternation probe clamp (0.25 x cap, 7.85e8) now interrupts the 1st block (15450 iterations here, 4.1 s with the 2nd block; base passes with 11 % to spare only because the factor measure counts 4.9e8 of its 8.3e8), so B&B is 5.2x the branch before (8 of 10 runs worse), and nw04's 300 s gap is 1.13x (2 of 5 seeds lose the 16595.3 incumbent that the over-budget node runs found). mod010, cap6000, OR10x500 and interKP are unchanged (nodes 1.000-1.002, same primal on 10/10). Diagnostics with the existing knobs (same binary): `BEERS_PADM_PROBE=0.4` restores the branch-before result on sprint02 exactly (nodes 1/1/286/1/176 on seeds 0-4, B&B 0.195x of the honest default) and leaves OR10x500 and interKP identical; the node heuristic pool raised from 2 % to 5 % of the B&B time limit recovers nw04 only partly (gap 0.95x, 1 of 5 seeds). nw04's honest-default gap also varies across panels for the same binary and seed (seed 2: 1.42 vs 1.93), so its cost is 1.13-1.5x. **Probe resized (second round, 2026-11-11).** The root probe fraction was 0.25 of the PADM cap while scan work was free; with the scan-charged measure it is **0.4** (`padm_root_options`). Panel (`-t 300`, seeds 0-4, both launch orders, same binary, `BEERS_PADM_PROBE` 0.25/0.33/0.4/0.5): sprint02 nodes per seed 767/45/632/1/289 at 0.25, 1/45/286/1/176 at 0.33, 1/1/286/1/176 at 0.4 and 0.5 (= the branch before). On every espresso instance whose root probe fires (`-t 60` trace screen: air04-0.1, co-100, irp, mushroom-best, neos-950242, nexp-150-20-8-5, nursesched-medium-hint03, supportcase6; plus neos-5104907-jarama) 0.4 keeps every incumbent; B&B 0.98-1.01, nodes 0.97-1.01. The dead runs pay more root-PADM wall: air04 2.3 -> 3.8 s, co-100 2.0 -> 3.0 s, nursesched-medium 2.5 -> 3.8 s, supportcase6 3.5 -> 5.5 s; jarama, mushroom and neos-950242 are unchanged (their probe binds below the fraction or the ceiling). The 10 s ceiling stays. The node pool stays at 2 %: nw04's gap cost is accepted (measured_negatives.md).

The T1 per-iteration floor (2026-10-19, max(factor work, iterations x 0.5 x nnz(A))) that preceded this was dropped by the PR #53 policy bisect (2026-11-10) because a fixed per-nonzero charge overcharged ordinary blocks (sprint02's 211k-nonzero 1st block: 5.75e8 charged against 3.4e8 wall-equivalent); see measured_negatives.md.

## Flat nominal pool charge: dead end (from kkt_reformulation.h, padm_run_node)

A flat nominal charge per node-PADM run was tried first and was badly wrong: real node-PADM runs cost ~5e-4 s, so charging 1 s each drained the 15 s pool after a handful of runs (10 runs -> 6) and changed the search far more than the nondeterminism it was meant to remove. ticks_used() is measured, proportional to real cost, and reproducible.

## Deterministic effort accounting rationale (from kkt_reformulation.h, heur_clock / det-effort block; duplicates det_effort.hpp)

Node-heuristic admission is normally driven by the wall clock, which makes the whole solve irreproducible: how often a heuristic gets to run depends on machine speed, each run can change the incumbent, and the tree diverges from there. Measured: with ASLR disabled, a pinned CPU and an idle machine, 2AP05-1 still explored 2-3 distinct trees; disabling the node PADM heuristic made it bit-reproducible.

In deterministic mode the same budgets are driven by cumulative simplex WORK -- HighsCallbackOutput::synthetic_ticks, i.e. HFactor's count_pivot*20 + count_entry*10 -- converted to second-equivalents so every existing constant keeps its meaning. Work, not iteration count, because per-iteration cost varies hugely with model size. Measured over 8 instances spanning 100..1800 rows:

    LP iterations/s   max/min 39.5x   (CV 0.65)
    synthetic ticks/s max/min  3.0x   (CV 0.40)

so ticks track wall time about 13x better. The residual 3x is a documented tolerance, not exactness: a budget calibrated to T seconds is T within roughly that factor across model classes.

With the independent engine as the simplex solver (the default, `bilevel_simplex_solver=beers-lp`; `bilevel_simplex_solver=highs` selects the built-in HiGHS simplex instead) the pair-tree node LPs are solved by the own engine (`beers_lp.md`), which adds its own work to the same clock in native tick units (M4f, `M4f-seam-log.md`). Over 13 recorded node-LP traces the engine's charge is 0.46-2.43 of native's ticks on the same records. Native's tick counts only update (eta) work and hyper-sparse reach, so it is no exact work measure either: over those traces native ticks per native second range 18x (cap6000 3.6e7/s .. OR30 6.6e8/s). The earlier charge (iterations x native ticks per iteration of the adapter's own native solves, the former `rate` charge mode, removed 2026-10-25) was 0.03-1.3 and left node PADM unclamped on neos-1337307_0_100.

**Wall calibration of the engine's charge (2026-11-15).** On the same tree and box the clamped charge ran 1.03-2.41x native's ticks per wall second on the λ-probe's 13 cells (median 1.70; 0.70 pg5_34_50_50 .. 3.86 h80x6320d, whose tick floor bound on 99 % of its charges, 17.6 cap6000 whose native node LPs run at 1.1e7 ticks/s): the work units match native's ticks per iteration, but the engine runs those iterations 1.3-2.1x faster. The charge is now scaled by the constant `kBeersLpTickScale` (0.59 = 1 / 1.70, `lp_iface/BeersLpEditLog.h`) after the clamp, so one engine tick costs about the wall of one native tick on the median tree (OR and general30 cells 0.95-1.06x after the scale). The residual per-family spread is native's: no deterministic engine counter (the work-unit parts, PRICE entries, BFRT flips, refactor fill, solves, iterations, m x iterations, (m + n) x solves, subsets of up to four) predicts native's per-cell rate (leave-one-out 6.1x over 28 cells), so the factor is one constant. Native routes are unchanged by construction (engine off: identical trees). The λ-cleanup lane's charge (same work units, no clamp) stays unscaled: against the cleanup lane switched off on the same binary its rate is 0.72-1.01x native's on the OR30x100 / sento1 / OR30x250 / nursesched trees and 1.27-1.70x on cmflsp50 / air05-0.5 / co-100 (geomean 1.03 over 10 cells), because there the work units cover only 0.26-0.52 of native's ticks per iteration, which cancels the lane's 2.8-3.4x per-iteration speed; the scale would move six of the ten cells to 0.4-0.6x.

**Tick-clock leftovers (2026-11-15).** The engine charge has no floor any more: the former floor (0.7 x the adapter's native ticks per iteration) held h80x6320d at 2.29x native's ticks per wall second and is removed (1.14x without it; panel B&B 0.999 over 20 cells, trees identical on 19). The cap (1.5x the same unit, before the scale) stays as a constant: without it co-100 / supportcase6 would run 1.85x / 3.39x native's rate. cap6000-0.9 stays at 12x: its native node LPs take 206 us per LP at 1.41 iterations per LP, per-call overhead that native's clock does not count, and its PRICE / CHUZC / CHUZR entries (`cumulativeScanWork`, 10127 per iteration) cover about 16 s of native's 194 s node-LP wall at PADM's 1.23 ns per entry; adding them to the native clock at PADM's weight 0.25 would bring cap6000 only to 4.2x and lower every other cell's engine / native rate (geomean 0.996 -> 0.868 over 28 cells, OFF arm's ticks 2.6x on cap6000 itself), so the native clock is unchanged. The λ-cleanup lane keeps its charge (iteration classes only, unscaled); charging its flip / other / install solves with the scale would move it to 0.81x.

A wall-calibrated engine model (the tick calibration) and a separate gate clock for the probe's gates (the tick split) were measured negative / neutral and removed in the first pruning pass (2026-10-25); see [measured negatives](measured_negatives.md#wall-calibrated-work-clock-for-the-heuristics-2026-10-24).

# Auxiliary-LP stops and budget sizing (issue #27, 2026-10-17)

**Merged into the LP-interface tree (#25, 2026-10-18).**  #27's fixes were
written against the raw `Highs` polish of the bilevel branch (PR #31).  In
this tree the polish is an auxiliary LP behind the solver-neutral
LP interface of that time (since 2026-11-26 an LP on its own solver
object), so they apply to it on every simplex solver:

- every `LpSolveRequest` limit is relative to that solve (the HiGHS backends
  offset `time_limit` by the instance's run clock and restore it), so the
  lifetime-budget bug cannot recur on any persistent auxiliary LP;
- under `BEERS_DETERMINISTIC` each polish solve stops on the backend's work
  units (`work_deadline` = the polish LP's current `effort()` + max(1, the
  fire's remaining effort x `BEERS_TICKS_PER_SEC`)), not on a callback on a
  concrete `Highs`;
- one wall deadline per FIRE (`BilevelRounding::run`'s `wall_left`, from
  `HeuristicBudget::wall_left`) is shared by all its solves; in deterministic
  mode it is the `-t` wall left only, because the current contract above
  supersedes the relative `kHeurWallFactor` nets (#30 removed them from DVS,
  the user services and the PADM lanes in deterministic mode; #31's
  max(1, 5 x cap) + 0.05 s polish net was therefore not ported);
- `build_polish()` clears its bookkeeping before a rebuild;
- the no-point DVS cap reads `nominal_time_limit`; deterministic mode already
  keeps `bnb_time_limit` nominal (`set_budget_after_preparation`), so the
  change only matters in wall mode there.

The subsections below are #31's record as written for the raw-`Highs`
branch.  Where they describe a deterministic-mode wall net or a budget sized
from the wall-reduced `bnb_time_limit`, they hold in this tree only for wall
mode (`BEERS_DETERMINISTIC=0`).

## Contract (as of #31, raw-`Highs` polish)

Under `BEERS_DETERMINISTIC` an auxiliary LP that can run into its budget stops
on WORK: a `kCallbackSimplexInterrupt` callback compares the model's
`cumulativeSyntheticTick()` with a per-solve stop tick.  Its `time_limit` is
only a wall safety net, and every site clamps that net to the `-t` wall left
(`HeuristicBudget::wall_left`).  The nets are NOT uniform (in this tree:
the relative parts apply in wall mode only, see above):

| Site | Wall net under `BEERS_DETERMINISTIC` |
|---|---|
| DVS (`dvs_budget_mode`, `DualVertexSearch::run_lp`) | per call: min(`-t` left, max(1, kHeurWallFactor x cap) + 0.05 s) |
| user dual completion (`user_complete_duals`) | per solve: min(`-t` deadline left, max(1, kHeurWallFactor x budget) + 0.05 s) |
| user follower response | per call: min(`-t` left, max(1, kHeurWallFactor x cap) + 0.05 s) |
| PADM (`padm_run_root`) | max(1, `-t` left): the `-t` deadline only, floored at 1 s, no factor x cap; every LP block solve is tick-clamped at 1x the remaining budget since 2026-11-15 (see "Root-PADM work budget") |
| node PADM (`padm_run_node`) | per run: min(`-t` left, max(1, kHeurWallFactor x F x budget) + 0.05 s), F = the block-solve clamp factor (1 with an incumbent or a MIP 1st block, 5 otherwise); see "Node-PADM work budget" |
| PADM lane (`padm_run_lane`; default on at `-j` >= 2, `bilevel_padm_lanes=on`) | min(max(1, `-t` left), max(1, kLaneWallFactor x time_cap) - time spent since the lane's t0); kLaneWallFactor = 2 (`kkt_heuristics.h`) |
| greedy follower LP (`BilevelGreedy::solve_time_limit`) | the `-t` deadline only (no factor x cap) |
| rounding polish (`BilevelRounding::run`, #27) | per FIRE: min(`-t` left, max(1, kHeurWallFactor x cap) + 0.05 s), shared by its solves |
| LP presolve of an auxiliary LP (HiGHS backend, since 2026-11-16) | none needed: the presolve's work is counted and stops on the request's work stop (`Highs::setPresolveWorkLimit`); the site's net above still applies |

`kHeurWallFactor` is 5 (`root_primal.hpp`).  The polish only joined this
contract with #27: before, its LP stopped on a wall limit, and
neos-933966_0_100's first polish ended at 8,282 or 8,368 iterations
depending on the run; its first version of the net (commit 3e3a5913d3) was
per solve and ignored the `-t` wall left, which b15881cfed corrected.

`Highs::time_limit` is read against the instance's CUMULATIVE run clock.
Every model that persists across solves must offset it by `getRunTime()`;
the polish wrote an absolute cap, which made one fire's cap a budget over
all fires together (#27).  Behind the LP interface the HiGHS backends do this
offset for every request.

## Size effort budgets from deterministic quantities only

`HeuristicBudget::bnb_time_limit` is `-t` minus the WALL preparation time
(`set_heuristic_time_budget`), so any budget sized from it moves with machine
load in its last digits.  That is invisible until a heuristic runs to the
cap: then the stop tick of its last LP moves with it.  mine-90-10_50_50 at
`-j 1 -t 60` showed exactly that in the no-point DVS fallback (lp_iters
82,068-82,084, `result=time-nofeas`); the wall safety net never bound.
`dvs_nopoint_cap()` reads `HeuristicBudget::nominal_time_limit`, the `-t`
as given, and `beers_dvs_nopoint_repro` repeats that run three times.

Still sized from `bnb_time_limit` (effort budgets that can carry load-dependent
digits when they bind exactly; in this tree wall mode only, since
deterministic mode keeps `bnb_time_limit` nominal and charges the pool in
work):

- `bnb_time_left()`, and so every `heur_budget()` clamp near the end of the
  effort budget;
- PADM's root/alt tick cap, `heur_pool_left()` (`padm_run_root`): what is
  left of the soft root pool, which the engines ahead of PADM draw down in
  their effort under `BEERS_DETERMINISTIC` and in WALL seconds in wall mode
  (`greedy_candidate`, `padm_run_root`), so in wall mode the cap carries
  their wall time -- the accepted cost of the 2026-09-19 decision recorded
  at `charge_heur_spent` in `heuristic_budget.h`;
- the PADM lane cap, `heur_pool_` = max(2, 0.05 x `bnb_time_limit`)
  (`BEERS_HEUR_POOL_FRAC`; the lane launch): the pass-entry pool, never drawn
  down, whose load-dependent digits come from the wall-reduced
  `bnb_time_limit` itself;
- the greedy completion's uncapped budget; `user_call_cap()`'s 0.05 default;
  the node-heuristic pools.

A budget is sized against one clock. When the clock changes, a cap keeps
its meaning only if it is rescaled by what the change does to the work it
caps, measured once, as one constant: never per instance, never to rescue
one cell. The 2026-11-16 pool study did that for the auxiliary-LP clock
("Auxiliary-LP clock" below). Census of the root heuristics, 326 campaign cells, seed 0,
clock without vs with the auxiliary-LP clock (pin-node-lp report on the heuristic pools on the honest clock):

| what the auxiliary-LP clock adds | where it binds a decision | honest / old booked, median per run |
|---|---|---|
| scans on the polish LP (presolve off) | the polish cap: air04_0_100 and irp_0_100 cut at 5.0 work-s (old measure 4.61 / 4.64) | polish 1.086 (189 runs, p10 1.038, p90 1.150) |
| presolve on the follower LP | nowhere: the completion is uncapped and the pool is read only between engines | completion 8.0 (171 runs) |
| scans on DVS's LPs | bmilplib_360_3's DVS walk (DVS's own work model, see "Known remaining wall stops") | DVS 1.146 (190 runs) |

So the polish cap is 5 x 1.086 effort seconds (`kPolishScanRatio`,
`polish_candidate`), and nothing else moved: the root chain pool decided
no root differently on any of the 326 cells, and node PADM is charged in
PADM's own measure, which the auxiliary-LP clock did not touch (air05-0.5 and air03-0.1 node
PADM runs identical on 10 of 10 paired runs). One global factor on all the
pools (the median 1.150 over every auxiliary run, or 8.1 over the runs that
presolve) was measured and rejected: it hands the polish more than it had
before (nw04-0.1's polish now runs to an unused 38489 on 5 of 5 seeds, root
heuristics 15.0 -> 17.0 s) and moves pools whose decisions the clock never
moved.

## Expected behaviour change of the det polish clamp (#27)

A polish that runs into its cap now stops after cap x `BEERS_TICKS_PER_SEC`
ticks (5 effort seconds = 1.05e9 ticks at the defaults) instead of 5 wall
seconds.  Ticks match wall seconds only on the machine that calibrated
`BEERS_TICKS_PER_SEC`, and per model class only within the ~3x tolerance
above, so the polish's wall time and iteration count change wherever it
reaches its cap.  Measured on a development machine (loaded; `-t 120`, root polish):

| Instance | Before (wall stop) | After (tick stop) |
|---|---|---|
| eilA101-2_0_100 | 5.13 s | 1.79 s, 1,151 iterations |
| nw04-0.500000 | 5.15 s | 2.0 s, 1,812 iterations |
| tbfp-network_0_100 | 5.15 s | 3.1 s, 4,682 iterations |
| s250r10_0_100 | 5.6 s | 3.1 s, 16,944 iterations |
| square41_0_100 | 6.0-6.7 s | 5.6 s, 405 iterations |
| neos-933966_0_100 | 5.07 s (8,282-8,368 it.) + alt 0.05 s (0 it.) | 5.97 s (9,030 it.) + alt 4.04 s (9,379 it.) |

No status, incumbent or bound changed on these runs; neos-933966's alt
polish runs at all only because of the per-solve time-limit fix.

One incumbent was lost on the reference machine (Linux x86-64, the lungo run of PR #31,
`-t 300`): nursesched-medium-hint03_0_100.  The old wall-stopped root polish
(4.7 s in the archived run) found 43609.13 in both default-arm runs and in an
older studies run; the tick-stopped polish ends earlier on that machine and
finds nothing, so the time-limit incumbent is 44254.53.  The dual bound is
43317 in both arms.  Accepted (user decision, 2026-10-17) as the price of a
deterministic polish: the old result depended on how much LP work fit into
5 wall seconds on the machine at hand.

## Known remaining wall stops

In wall mode (`BEERS_DETERMINISTIC=0`) a DVS call whose work model
underestimates its LPs by more than `kHeurWallFactor` still ends on the
wall net, max(1, 5 x cap) + 0.05 s (archived `-t 300` logs:
`DVS (no point)` 150.05 s on neos-5049753-cuanza_50_50, i.e. exactly
5 x 30 + 0.05), and is load-dependent there by construction.  In
deterministic mode, the default, that net is not applied
(`dvs_budget_mode`): a DVS call stops on its work model's cap or on the
`-t` deadline only, and CLNS checks only the `-t` deadline
(`complementarityLns`).  A mis-rated work model therefore overruns its cap
in wall time without bound: the 434 campaign of 2026-12-14 shows
`DVS (no point)` running 217 s on kasavu_50_50, 187 s on cuanza_50_50 and
141 s on cygnet_50_50 against a 30 effort-s cap (#461; checked against the
code 2026-12-15).

The owner decided on 2026-11-16 (root greedy completion study, re-measured
under the honest auxiliary-LP clock) to keep the root Completion uncapped as the documented exception
to the pool: a pool clamp bounds it but costs square47, jarama and
supportcase12 their only incumbent on every seed.

Work an auxiliary LP's backend does not count runs outside every tick
clamp. Until 2026-11-16 the HiGHS backend's effort was HEkk's synthetic ticks
only: on square47_0_100 the root greedy completion is one follower LP that
presolve reduces to empty, 0 iterations, 0 ticks, 17-33 s of wall at
`-t 300` (completion-budget census). The auxiliary-LP clock counts presolve, postsolve and scans on the
auxiliary LPs ("Auxiliary-LP clock" below), and its follow-up their model loads and
PADM's block presolves. Still uncounted: the per-iteration simplex overhead
the ticks miss on some LPs (neos-5049753-cuanza's follower LP books 1.1e8 work
units per wall second with the scan term, a third of the census median).

DVS prices its LPs with its own fitted model (`dual_vertex_search.cpp`:
kTick x the LP's effort + per-solve size + iterations x rows + presolved
size), fitted when the effort was ticks only. Since 2026-11-16 the effort also
carries the scans, which the fit's per-solve and per-iteration terms had
absorbed: DVS booked a median 1.108x the tick-only work per call (191 root
DVS calls, 2026-11-16 census). The auxiliary-LP clock follow-up refitted kTick 0.26 -> 0.23 ("Auxiliary-LP
clock", "DVS tick weight"). DVS's own model loads stay outside its work
model (its fit was a wall fit of whole calls, builds included).

# Node-PADM work budget inside block solves (2026-10-19)

## Symptom

On the #24 lever arm (two λ-cleanup LP levers since removed: the
simplex-variant choice and the path basis, both on), neos-1337307_0_100 at `-t 300 -j 1 -r
lp-lp` dropped from 9494 to 202 nodes: 287.8 s of node heuristics in two
node-PADM runs. The levers only moved the tree to a node where node PADM is
expensive. The budget should have stopped those runs.

## Cause

Three things together:

1. Under the 2026-10-17 contract, node PADM's wall limit in deterministic mode
   is the global deadline. Before that it was the run's budget in seconds.
2. The run's tick budget was checked only between ADM block solves
   (`DefaultTerminator`). Node PADM did not tick-clamp its block solves
   (`clamp_every_solve`), so a single solve could run until the deadline.
3. HEkk synthetic ticks count FTRAN/BTRAN/DSE updates only. The expensive
   1st-block solve was a primal simplex that refactorized every ~3.4
   iterations (`kRebuildReasonPossiblySingularBasis` caused 102468 of the
   run's 102654 primal PADM rebuilds). On a development machine it ran 296k iterations in 86 s, 42 s of it in
   INVERT. That solve produced 4.0e8 ticks, i.e. 2 s of policy work, and
   7.6e11 HFactor build ticks that nothing counted. On a 48-core machine the second
   run took 164 s and was charged 3.3 s. Its 14.7 s tick budget would have
   lasted about 750 s, so the per-solve clamp alone does not fix the case.

## Fix

- HEkk keeps a separate `cumulative_build_synthetic_tick_` (the sum of
  `HFactor::build_synthetic_tick` over factorizations). PADM's work measure
  (`PadmReformulation::synthetic_ticks()`, and the per-solve clamp of
  `PadmBlock::solve`) adds it divided by `kBuildTicksPerPolicyTick = 64`. The
  existing HEkk tick counter and every other budget are unchanged.
- In deterministic mode node PADM tick-clamps every LP block solve
  (`clamp_every_solve`) at `Options::clamp_factor()` x the run's remaining
  budget. The factor depends on whether the search holds an incumbent: the
  MIP's primal bound at the node callback, which is deterministic in serial
  deterministic mode.
  - With an incumbent: factor 1. PADM's point is only an improvement
    candidate, so the budget binds inside the solve.
  - Without one: `kNodePadmSafetyClampFactor = 5`. PADM's point is worth
    finishing, and normal block solves finish exactly as they would
    without a clamp. A PADM block LP is a penalty subproblem, not the node
    relaxation, so a hard PADM LP does not mean the tree's LPs are hard.
    On neos-1337307 the node LPs were normal while the PADM 1st block spent
    42 s of 86 s refactorizing in a possibly-singular-basis loop. The
    safety clamp only stops such runaways.
  - A MIP 1st block (`-r mip-lp` with integer leader columns, or the exact
    strong-duality rows) gets factor 1 with or without an incumbent (issue
    #428): a MIP block solve reaches any budget it is given, so a safety
    margin there is five budgets per run, not a runaway stop
    ([heuristics.md](heuristics.md), "PADM with MIP blocks").
- PADM's two block models are raw `Highs` instances (not behind the LP
  interface) that persist across solves and node-PADM runs, so their
  per-solve `time_limit` is offset by `getRunTime()` ("Auxiliary-LP stops"
  above; ported from #34). Without it, once a model's block solves added up
  to the per-call budget, every later solve was refused near iteration 0
  (#34 measured node-PADM runs ending `limit=wall` after 0.03-0.08 s on
  `bilevel`).
- Wall mode (`BEERS_DETERMINISTIC=0`) is unchanged: wall time limit = the run
  budget, no tick clamp. The root lanes keep factor 1. The serial root path
  kept no per-solve clamp until 2026-11-15, which gave it factor 1 too (see
  "Root-PADM work budget").

The conversion 64 is measured. The eight node-PADM instances with measurable
INVERT time (OR10x250-0.50_1, air03-0.1, h80x6320d, l152lav-0.5,
mod010-0.5, nw04-0.1, pb6, neos-1337307; Apple M-series) gave 0.7-2.0e10
build ticks per second of INVERT time. `det_ticks_per_sec()` is 2.1e8
policy ticks per second. So 64 charges the neos solve 57 policy-seconds for
86 s of wall. Ordinary runs have about equal build and update ticks (HiGHS
reinverts when the two balance), so the factor adds ~1.5% to their
measured work.

The safety factor 5 is measured too. Over every node-PADM block solve in
the ten-instance A/B below (`-t 120`), no single solve used more than 0.066
of the run's remaining budget (h80x6320d; most stay below 0.007). So 5 is
about 75x above any normal solve. On the lever reproducer with the node
pool raised from 2 % to 5 % of the B&B time limit so the pathological run
happens (`-t 300`; the fraction is now fixed at 0.02, `kNodeHeurPoolFrac`), the 1x clamp stopped that solve after 13.8 s of wall. Forcing
the 5x safety clamp stopped it after 76.5 s (charged 43 s, 4.97x its
budget). Before the fix it ran to the deadline.

## Effect

- **Lever reproducer** (Mac, `-t 300`, default pool). Node PADM ran once,
  charged 6.3 s of work in 8.9 s of wall, with no clamp hit. The counted
  INVERT work exhausted the 2% node-heuristic pool, so the pathological
  second run never started. B&B reached 18354 nodes (202 before).
- **ctest `beers_node_padm_work_budget`** (`check_node_padm_budget.py`) runs
  neos-1337307_0_100 with `BEERS_TICKS_PER_SEC=1e6` in two configurations:
  - Default, with an incumbent. Before the fix the first run used 4.0e7
    ticks of a 1e6 budget; after it, 1.0006e6.
  - No incumbent: root heuristics, HiGHS heuristics and λ-cleanup off.
    Before the fix the first run used 2.14e7; after it, 5.0035e6, inside
    the 5x safety clamp.
- **`-t 120` A/B against the pre-fix #25 tip** (9c4c290ec4) on ten
  instances. Every node-PADM run had an incumbent, so only the 1x clamp
  applied. It fired on irp_0_100 (one run) and neos-1337307_0_100 (one run
  at its full 6 s budget instead of 8 short runs).
  - Incumbent events agree at identical node numbers on all ten instances.
  - Final incumbents match except l152lav-0.5. There the fixed run, slowed
    by trace output, missed the prefix's node-21317 improvement before the
    deadline.
  - Node counts differ only by deadline truncation.
  - Root PADM on neos-1337307 now ends at its tick limit. Trees that reach
    INVERT-heavy PADM LPs change by design.

- **ctest `beers_node_padm_load_independent`** (from #34) runs
  neos-1337307_0_100 with forced node PADM (`bilevel_dual_cleanup=off
  bilevel_padm_node=on BEERS_NODE_HEUR_START=0`, root and HiGHS heuristics off) at
  the default rate twice, once with every core busy: the node-PADM runs, their
  work and the tree must agree. Linux x86-64 does not reach the INVERT-heavy
  solve in those 100 nodes, so there it is a plain reproducibility check.

## Remaining gaps

> **Internal relaxation.** `mip-lp` (`-r mip-lp`) here is internal and experimental: since
> 2026-11-26 (issue #105) it runs only with `BEERS_ALLOW_MIP_LP=1`
> ([solver_options.md](solver_options.md#diagnostics-and-internal-transport)). The
> runs of it recorded in this file predate the switch; to repeat one, set it.

- Only PADM counts INVERT work. The other tick-stopped auxiliary LPs (DVS,
  rounding polish, greedy follower LPs, user dual completion,
  lambda-cleanup, root-primal workers, the tree's own work clocks) still
  read `cumulativeSyntheticTick()` alone, deliberately: adding the term
  would move every one of their budgets, and none has shown a
  refactorization-heavy solve. #34 measured it with a temporary per-site
  instrument (build ticks / 64 against update ticks, per solve; 16
  instances, `-t 60 -j 1 lp-lp`, Mac, on `bilevel`): the INVERT share of
  DVS, greedy, rounding polish and the lambda-cleanup / SD-aggregation
  auxiliary LPs is 0.3-3% of their work, and no single solve reaches 0.13x.
  The tree LP's share is 1.4-4.3% (ic97_potential 11%). Only PADM's 1st
  block on neos-1337307_0_100 is heavy: 8 of 24 solves, up to 327x.
- PRICE/CHUZC work was not counted either (nw04-0.100000, 87k columns: 24 s
  of node-PADM wall for 1 s charged at `-t 120`). PADM counts it since 2026-11-10
  ("PADM block solves: PRICE/CHUZC/CHUZR scan work" above); the other
  tick-stopped auxiliary LPs still read `cumulativeSyntheticTick()` alone.
- A MIP 1st block (`mip-lp` with certified integrality) could not be
  tick-clamped then. Since issue #104 its clamp is read at the MIP solver's
  limit checks, and since issue #428 it binds inside the block's LPs as an
  LP iteration limit ([heuristics.md](heuristics.md), "PADM with MIP
  blocks").

# Root-PADM work budget inside block solves (2026-11-15)

## Symptom

neos-1337307_0_100 at `-t 300 -j 1 -r lp-lp`, seeds 1 and 2 (a 48-core machine):
root PADM ran 298 s of the 300 s and the log said `heuristic budget 15s
spent (179.1s)`. The search never left the root. Seeds 0, 3 and 4 finish their
block solves; seed 4 spends 7 s twice in the same loop. Archived round logs
show the overrun in every build back to at least 2026-11-11.

## Cause

The node-PADM fix above left the serial root path (padm-root, padm-alt)
without a per-solve clamp. Its wall limit in deterministic mode is the `-t`
deadline, and the terminator reads the tick budget only between block
solves. After the fourth penalty update the 1st block's costs reach
7e6-2e10. The primal re-solve then stays at objective
2.0129192591e11 with 300-700 dual infeasibilities for the whole solve.

Census counters in `HEkkPrimal` on seed 1 (`r132/tables/anatomy.md`):

| phase | wall | counted work | work per wall second |
|---|---|---|---|
| INVERT, 188967 refactorizations | 180 s (60 %) | build/64 3.3e10 | 1.8e8 |
| rest of rebuild | 61 s (21 %) | none | 0 |
| iterate, 433221 pivots in 901090 calls | 56 s (19 %) | 0.25 x scan + update 3.2e9 | 5.7e7 |
| whole solve | 297 s | 3.6e10 | 1.2e8 (0.58 x 2.1e8) |

All but one of the 188968 rebuilds are `kRebuildReasonPossiblySingularBasis`,
one refactorization per 2.3 pivots. This is the same loop that the
node-PADM fix found on this instance.

The work measure itself is not the problem. The solve was charged 178
policy seconds, 12 times its budget. The INVERT term charges the
refactorizations at about the policy rate. What is missed is the rebuild's
other passes and the failed iterations: 0.58 of the wall overall. A clamp is
enough. A per-rebuild charge would be a model of native overhead, which
the 2026-10-24 tick calibration and the 2026-10-25 pruning pass measured
negative as a wall-fitted clock.

## Fix

In deterministic mode `padm_run_root` sets `clamp_every_solve`. Every LP
block solve of padm-root, padm-alt and their stall rescues is tick-clamped
at 1x the run's remaining budget, as on the lanes. A solve that finishes
inside the budget finishes exactly as before. Only a solve that crosses the
budget is cut, and that run was over budget anyway. A safety factor (node
PADM's 5x without an incumbent) is not used: the root budget is the soft
pool's remainder, or the larger no-point cap, which is already the
generosity for a run without a point. A 2x screen on the same seeds stopped
at 28-29 s of work (47-50 s of wall) with the same incumbent and the same
300 s gap as 1x. Wall mode is unchanged. A MIP 1st block could not be
clamped then; it is since issues #104 and #428 ([heuristics.md](heuristics.md),
"PADM with MIP blocks").

## Effect

Panel of 2026-11-15, `-t 300 -j 1`, seeds 0-4, paired base `d4dfe1b55` vs fix, 14
cells (neos-1337307, cap6000-0.9, nursesched-medium, h80x6320d, pg5_34,
OR30x100-0.50_5, sento1-50, nw04-0.1, square47, s250r10, opm2-z10-s4,
neos-933966, supportcase6, co-100; node caps as in the campaign panels):

- The clamp binds on 2 of 70 runs, neos-1337307 seeds 1 and 2. There root
  PADM spends 15.0 s of work in 23.9 / 23.1 s of wall instead of 298 s. B&B
  then runs 47043 / 28532 nodes, and the 300 s gap goes from 0.92 % to
  0.862 / 0.874 %, with the same incumbent -201272.
- On the other 68 runs the root PADM debug lines are identical. On 65 runs
  the tree is identical (nodes, LP iterations, ticks, bounds). The
  differences on square47, s250r10 and opm2 are deadline truncation of
  time-limited runs. Controls B&B geomean 0.999. h80x6320d (1.007 on 5 of
  5 seeds) and cap6000 (1.008) have identical trees. Builds with
  `-falign-functions=64 -falign-loops=32` put them at 1.003 / 1.006,
  against a same-binary floor of 0.998 / 1.006 (cap6000 seeds
  0.991-1.027): code layout, not work.
- ctest `beers_padm_root_work_budget` (`check_node_padm_budget.py root`):
  neos-1337307 seed 1, `-t 120`, one node. The root run must end within one
  block-solve step of its tick limit. With the fix it uses 1.2593e9 of
  1.2592e9. Without the fix, root heuristics take 118.7 s of the 120 s.

**Since 2026-11-16 the stall itself is gone on this instance.** A
PADM run without a point now stops when its iterate ignores three penalty
updates instead of jumping to the maximum penalty (heuristics.md, "PADM
penalty stall"), so the 1st-block re-solve at costs 1.6e10 that the 2026-11-15 fix
clamped no longer happens: neos-1337307_0_100 seeds 1 and 2 spend 1.1 s
of root PADM, not 15 work-s. The clamp stays as the bound for any other
block solve that crosses the budget; `beers_padm_root_work_budget` now
provokes it with a tiny policy rate (`BEERS_TICKS_PER_SEC=1000000`, progress
probe disarmed) on neos-1337307_0_100 seed 1.  It also checks the stall
stop, on neos-1337307_0_100 seed 1 with the standard backend, where the root
run without a point stalls, and the alternate-seed run.  The alternate seed
exists only where an aggregated row is appended, so those checks run on
OR10x100-0.50_10.dat-50 at seed 3.

**Since the PADM (alt) decoupling (2026-11-16) every stalled run stops**, with or without a
point, and PADM (alt) starts from the main run's state after its first
ADM iteration instead of its end state (heuristics.md, "PADM (alt) warm
start"). Both are deterministic: the stop reads the iterate, the record is
taken at a fixed iteration count. The test's trigger is unchanged: the
neos-1337307 seed-1 root runs hold no point when they stall.

# Auxiliary-LP clock: presolve, postsolve and scans (2026-11-16)

## Symptom

The auxiliary LPs (greedy completion, DVS, polish, strategy cuts, the user
dual completion: everything `make_aux_lp` builds) are clamped and pooled in
their backend's `effort()`, which on HiGHS was HEkk's synthetic ticks: the
FTRAN / BTRAN / DSE update work only. Census (seed 0, `-t 300`, 3 jobs on
one L3 group; pin-node-lp report on the auxiliary-LP clock):

| phase | booked before | wall where it mattered |
|---|---|---|
| LP presolve | 0 | square47 completion 17.8 s, square41 5.4 + 1.4 s, supportcase12 0.9 + 2.2 s, jarama 1.0 s |
| postsolve | 0 | 0.02-0.15 s per solve |
| PRICE / CHUZC / CHUZR | 0 | square47 / square41 follower LP without presolve: 7.6 / 10 s of 8.4 / 11 s |
| simplex updates | ticks | 0.3-3.0 wall s per booked work-s over the census cells |
| model load | 0 (booked since the follow-up, "Model load" below) | 0.55-0.77 s (square41 / square47 polish) |

## Fix

- HiGHS counts presolve work (`Highs::cumulativePresolveWork`): per LP
  presolve run the matrix edits (every link / unlink of an entry into
  presolve's row and column structures, the loading included), the incoming
  nonzeros and 4 per row and column. Postsolve
  (`cumulativePostsolveWork`): the reductions undone, the 8-byte words of
  reduction data read back and the nonzeros of the row-activity recompute.
  Counted, never timed; no HiGHS decision reads them.
- `BeersLpWorkClock::kAuxiliary` (`BeersObjectLp::setWorkClock`, set by `make_aux_lp`): `effort()` adds
  0.36 ticks per scan entry (`Highs::cumulativeScanWork`, the PADM scan-work counter of 2026-11-10),
  39 per presolve unit and 0.85 per postsolve unit
  (`kAuxTicksPerScanEntry`, `kAuxTicksPerPresolveWork`,
  `kAuxTicksPerPostsolveWork`). A request with a work stop hands the
  presolve what is left of it (`Highs::setPresolveWorkLimit`); the
  presolve stops at its next limit check past it, as the reduction limit
  stops it, and the partially reduced LP then stops on work in the simplex.
- Unmarked instances (the MIP's node-LP route, the λ-cleanup lane, the setup
  LPs created elsewhere) keep the synthetic ticks: the 2026-11-15 tick-clock follow-up rejected a PRICE
  term on the node route because it moved every node budget.
- ctest `beers_aux_lp_work` (`TestAuxLpWork.cpp`): an LP that presolve
  reduces to empty books its presolve and postsolve on a marked instance and
  only its ticks on an unmarked one; a work limit inside the presolve stops
  it (status work limit, a quarter of its edits done); without presolve the
  scans are booked.

## Calibration

The method of the 2026-11-15 tick rescale: each new term is priced at the rate the auxiliary simplex
ticks already book, the median over the census cells, 3.6e8 ticks per wall
second (8 cells, 0.74e8-6.9e8; the policy conversion `BEERS_TICKS_PER_SEC`
stays 2.1e8).

- Presolve: 109 ns per unit, median of the 9 auxiliary presolves (0.71-1.97x
  of it; 27 LP presolves of all kinds 0.38-1.79x). Without the 4 per row
  and column the spread is 0.68-2.86x. The entries the row / column
  accessors hand out were measured first and rejected: 0.05-96 ns per entry.
  -> 3.6e8 x 109e-9 = 39.
- Postsolve: 2.35 ns per unit (2.0-4.3 over 8 solves) -> 0.85.
- Scans: square41 / square47's follower LP without presolve
  (the follower presolve switched off): 0.95 / 1.09 ns per entry after the booked
  ticks at the median rate -> 0.34 / 0.39, geometric mean 0.36 (PADM's 0.25
  is priced at the policy rate). On the default runs the term adds 2-40 %.

## Effect

Panel P1 (2026-11-16), `-t 300 -j 1`, seeds 0-4, paired base `817a93496` vs fix,
18 cells (90 pairs; 6 jobs on one L3 group):

- No decision moved: the root Heuristics tables are identical on 89 of 90
  runs (supportcase12 seed 3: CLNS skipped at the root deadline) and the
  primal bound is equal on 90 of 90. Trees identical on all 65 control runs
  (the 13 cells that leave the root), B&B geomean 0.9995; the 25 runs on the
  five root-bound cells are deadline-truncated.
- The completion's booked work now tracks its wall: square47 0 -> 15.6
  work-s (21.8-35.6 s of wall under the panel's load, 17.8 s in the census),
  square41 0 -> 10.3 (8.3-12.6 s), cuanza 22-151 -> 37-193 work-s
  (wall per work-s 1.42-3.20 -> 1.11-1.99), nursesched-medium 1.46-1.76 ->
  0.69-0.76. jarama stays at 0.25-0.29 wall s per work-s: its follower LP's
  simplex ticks run 3.5x the policy rate, which this change does not touch.
- No pool needed a new constant on these cells: the chain's stop rule only
  reads the pool between engines, and on these cells the completion either
  has no good-enough point or is the last engine that matters.
- The pool study found the cap that did: the polish's. Over the 326 campaign cells the
  scan term cut two root polishes at the 5 work-s cap (air04_0_100, its
  root incumbent on 5 of 5 seeds; irp_0_100), so the cap is now 5 x 1.086,
  the polish's median honest / old ratio ("Size effort budgets from
  deterministic quantities only" above).

## Model load (2026-11-16)

Every load into an auxiliary LP (`passModel` of a whole model, `addRows`,
`addCols`, `clone`) now books `kAuxTicksPerLoadEntry` = 15 ticks per
nonzero, row and column handed over plus `kAuxTicksPerLoadCall` = 980 per
call (`BeersObjectLp::noteLoad`, `loadWork()`). A load happens between
solves, so no solve's own work changes; a budget sees it where its
baseline predates the load:

- the polish (its first fire's baseline is 0, before the lazy build);
- the root completion: `BilevelGreedy` builds the follower LP in its
  constructor, the HPR and dual-selection LPs lazily in a run, all outside
  the per-solve windows its tick count read; under a tick budget the first
  `run()` books the follower LP's load and each lazy build its own
  (`charge_build`);
- strategy cuts (the Kelley loop's cut rows, read through `effort()`).

DVS reads only its solve windows (left: its wall-fitted model covers whole
calls), and the user dual completion's single build is outside its fixed
admission charge.

**Census** (2026-11-16, seed 0, census arm = tip plus print-only lines; 32 cells
on 3 CPUs plus 190 root-only DVS cells; `r139/tables/census-load.md`,
`load-fit.md`): wall of each auxiliary LP's build (the site's model copy
plus the backend loads) against its size. Fitted on the 178 builds of at
least 2 ms, relative-error weighted:

| term | fit | ticks at 3.6e8 per wall s |
|---|---|---|
| per nonzero, row and column loaded | 41.45 ns | 15 |
| per load / addRows / addCols call | 2.715 us | 980 |

Predicted / wall median 1.01 (p10 0.82, p90 1.09, 0.35-1.50). The large
builds are the completion's follower LP (one `addRows` / `addCols` per
row and column: jarama 2.27 s, supportcase12 2.47 s, square47 1.78 s,
cuanza 1.56 s, square41 1.03 s) and the polish (square47 1.01 s,
supportcase12 0.64 s, square41 0.50 s, jarama 0.44 s; 6-15 % of the
polish's solve wall where it solves). Per-call cost dominates the
completion's builds (jarama 836k calls), entries the polish's.

**Effect** (P1, base `810a345dd` vs load, 9 cells x seeds 0-4, paired on
CPUs 6-11): root Heuristics tables identical 45 of 45, primal bounds equal
45 of 45, trees identical on all 20 control runs (nw04, air03, cap6000,
nursesched-medium; B&B geomean 1.003). The completion's booked work rises
by its load (square47 15.64 -> 18.34 work-s, jarama +4.1, supportcase12
+4.9, cuanza +1.2-4.6, nw04 0.43 -> 0.89); census build wall per booked
load work-s 0.53-0.71 (0.42-1.30 on cuanza, whose lazy builds vary by
seed).

## PADM block presolve and postsolve (2026-11-16)

PADM's blocks are outside `make_aux_lp` (a continuous linear block is an
LP on its own solver object from `make_lp_from` with `BeersLpWorkClock::kBlock`, a MIP block a raw `Highs`
model); their measure
is the block work (`BeersObjectLp::blockWorkOf`, formerly `padm_work`; since
2026-11-10: update + build / 64 + 0.25 x scan entries, priced at
the policy rate), read by `synthetic_ticks()` (the root and node run
budgets) and by the per-solve clamp. A block's cold first solve presolves,
and none of it was counted: nw04-0.1's 1st block spends 0.46 s of its
0.96 s in presolve; the clamped 2nd blocks of square47 / jarama /
supportcase12 / square41 spend 3.3 / 1.7 / 2.5 / 1.5 s there. The block work
now adds 26 policy ticks per presolve unit and 0.73 per postsolve unit
(`kPolicyTicksPerPresolveWork`, `kPolicyTicksPerPostsolveWork`; the auxiliary-LP
clock's units), and a clamped block hands its presolve the clamp as a presolve
work limit (`Highs::setPresolveWorkLimit`, reset on disarm). Census: the
68 presolving PADM block solves (all cold first solves) cost 126 ns per
presolve unit (p10 85, p90 226) and 3.5 ns per postsolve unit (48 solves;
p10 2.6, p90 5.4), i.e. 26 and 0.73 at 2.1e8 (`r139/tables/census-padm.md`).
The node-LP route is untouched.

**Effect.** P2 (load vs load + this, 12 root-PADM cells x seeds 0-4,
`-t 300`, campaign node caps): trees identical 60 of 60, PADM rows and
primal bounds identical 60 of 60, B&B geomean 0.998; root PADM work moves
by the presolves only (nw04 15.27 -> 15.53 work-s in 12.2-12.5 s of
wall). P2b (the five root-bound cells, root only, seeds 0-4): Heuristics
tables and primal bounds identical 25 of 25; root PADM still ends at its
10 work-s, now in less wall because the clamped 2nd block's presolve stops
on work (square47 11.2-14.0 -> 8.9-11.2 s, square41 6.8-9.0 -> 6.2-8.0 s,
supportcase12 19.2-21.0 -> 18.0-18.6 s, jarama 17.6-46.4 -> 16.5-39.9 s).
jarama stays outside 2x (1.6-4.0 wall s per work-s): its block simplex
books HEkk ticks below the policy rate, the per-iteration overhead listed
under "Known remaining wall stops".

## DVS tick weight (2026-11-16)

DVS's work model was fitted against the synthetic ticks. The scan term
the auxiliary-LP clock added to every auxiliary LP's effort double-counts inside it: over the
191 root DVS calls of the 2026-11-16 census (`r139/tables/census-dvs.md`) the
honest booking runs a median 1.108x the tick-only one (p10 1.033, p90
1.150). `kTick` 0.26 -> 0.23 centres it back: the all-call median of
honest / tick-only is 1.00 at 0.227, and the tick-only median booked work
per wall second on calls over 50 ms (0.921) returns at 0.231. On the 86
root calls that take the same path in both arms the new booking is 0.924x
the old honest one (p10 0.867, p90 1.000).

**Effect.** Root census (190 campaign cells with a DVS row, seed 0, root
only): one root decision moves, 2AP05-16's DVS (seeded) walk runs on
(its dry window is in work units) to -37 instead of -34.94. P3 (23 DVS
cells x seeds 0-4): Heuristics tables identical on 110 of 115 runs, the
other five are 2AP05-16, which finds -37 (its optimum) at the root on 5 of
5 seeds (B&B 0.845); the other 22 cells' trees are identical on 110 of
110; B&B geomean 0.993 over the 90 runs with B&B above 0.05 s.

# PADM work measure: factor work and pricing floor (2026-10-22, superseded)

**Superseded by the honest PADM tick measure (2026-11-10).** The pricing floor
below was dropped (the PR #53 policy bisect, measured_negatives.md) and
replaced by the counted PRICE/CHUZC/CHUZR
scan work, "PADM block solves: PRICE/CHUZC/CHUZR scan work" above: today
every LP block solve is charged update + build / 64 + 0.25 x scan entries
(+ 26 x presolve + 0.73 x postsolve units since 2026-11-16),
by the clamp callback and by `synthetic_ticks()` alike, `charge_solve` is
the print-only `trace_solve`, and the pricing floor's ticks-per-nonzero setting no longer exists.
The section is kept as the record of the floor's design.

Until 2026-11-10, PADM charged every LP block solve ONE quantity, used both by the
clamp callback (`arm_tick_clamp`, read at every simplex iteration) and by
`synthetic_ticks()` after the solve (`charge_solve`):

    work = max(update ticks + build ticks / 64,
               iterations x ticks_per_nz x nnz(A))

The first term is the factor work of the previous section (FTRAN/BTRAN/DSE
updates plus INVERT). The second is a pricing floor: native ticks leave PRICE
and CHUZC free, and on a wide block with a tiny basis they are nearly all of
an iteration. nw04-0.100000's node-PADM 1st block (37 rows, 87482 columns,
724k nonzeros) charged 2950 ticks per primal iteration against 1.65 ms of
wall (3.5e5 ticks at the 2.1e8/s policy rate); one node-PADM run with a
14.5 s budget ran a 109618-iteration LP for 165 s and was charged 0.33 s.
With the node-LP engine on that one run cost 64% of the B&B wall and left 1025
nodes against 3056 with native node LPs. Over the PADM blocks of 16
instances wall per iteration measured 0.47-1.55 ticks per nonzero wherever
the matrix term dominates; the default 0.5 is the conservative end
(feature branch T1, c9b89b8bb3, 2026-10-19: nw04 `-t 300` 3571 / 4843 nodes
native / Beers LP, before 3056-3240 / 971-1025; node-PADM effort/wall 1.0-1.3;
trees unchanged on drayage, neos-1337307, cap6000, xuLarge1000-1,
bmilplib_410, general30 and interKP).

Why the maximum, not the sum: the floor was calibrated against the whole
wall of an iteration, factor solves included, so adding it to the factor
work would charge those twice wherever it binds. Where the factor work binds
(an INVERT-heavy solve) the floor adds nothing, and the build work is charged
in full. The T1 floor was max(native update ticks, floor); merged onto the
INVERT accounting it takes the factor work as its first term, so neither
mechanism replaces the other (neos-1337307_0_100 at `-t 60`, Linux: one
1st-block solve 3.76e8 build / 64 against a 1.42e8 floor and 4.9e6 update
ticks, stopped by the 1x clamp at its budget; ns1688347, mine-90 and
bmilplib_110 have 7-9 pricing-bound solves each).

Iteration scope: the callback reads `simplex_iteration_count` from
`HEkk::bailout`, and `charge_solve` reads `getInfo().simplex_iteration_count`
after the run. Both are the per-run counter (`Highs::run` zeroes it at entry),
on the persistent block models too, so the floor never accumulates over
earlier solves. The clamp stops within one iteration (or one refactorization)
of its cap, and the callback's last reading equals the booked charge when
the solve ends on an iteration boundary.

Unchanged: the clamp policy (node PADM clamps every solve only in
deterministic mode, 1x with an incumbent and 5x without; root lanes 1x;
serial root unclamped until 2026-11-15, now 1x), the cumulative-clock `time_limit` offset, and wall
mode (no tick clamp; the measure is still what `ticks_used()` reports and
what the root lanes' tick budget reads). Still uncharged by the floor: a MIP
1st block (its iterations run on internal LPs with other matrices, which the
outer model can neither see nor clamp; only its factor work at the outer
level is counted) and barrier iterations (crossover's simplex iterations are
not in `simplex_iteration_count`). Some primal solves have a per-iteration
cost the nonzero count does not explain (neos-1337307_0_100: one block LP at
531 us/iteration against 128 us normally).

`ticks_per_nz` = 0 restored the factor-work measure alone (the setting
went with the floor on 2026-11-10).

A floor from the simplex's counted PRICE / sweep work (the 2026-10-24 tick
calibration's floor model) tracked wall better but added nothing at seed-panel
scale and was removed in the first pruning pass (2026-10-25); see
[measured negatives](measured_negatives.md#tick-calibration-engine-work-model-and-padm-floor-2026-10-24).
`BEERS_PADM_SUBSOLVE_TRACE` prints one `[padm-sub]` line per LP block solve
(update, build and scan terms, the charge, the callback's last reading, the
clamp, the per-call time limit and the run clock at its start; on a block
the engine answered, `engine_max_step`, the largest charge of one engine
iteration: the engine stops at the first iteration that starts with its work
limit spent, so it can pass a clamp by up to that much).
ctest (current measure): `beers_padm_work_measure` (deterministic; every
traced solve obeys the formula, callback and charge agree,
`synthetic_ticks()` grows by the charge, per-solve iteration counts; an
INVERT-bound solve must occur; on OR10x500-0.50_6.dat-0), `beers_padm_scan_work` (mod010-0.500000: a
pricing-dominated solve is charged its scan work, and a clamp between the
factor work and the full work stops the root 1st block) and `beers_padm_work_wall` (wall mode with and
without an incumbent: no clamp, same measure, no block solve stops on its
time limit before that limit elapsed in its own wall time);
`beers_node_padm_work_budget` checks the same measure in its two clamped runs.

# PADM: partial minimum without the confirming alternation (issue #448, 2026-12-14)

The PADM loop declares a partial minimum without the confirming alternation once the 1st
block's next costs equal its last ones ([heuristics](heuristics.md), "Partial minimum without
the confirming alternation"). The decision compares the 1st block's costs exactly, built from
the 2nd block's point and the penalty, never a clock, so it is deterministic. A counted
confirmation solves nothing and charges no work: every budget the run reads is reached later or
not at all, which is how trees can change.
