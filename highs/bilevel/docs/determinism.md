# Determinism

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

## Current measurement contract

`HBS_DETERMINISTIC` defaults on. The historical passages below explain the
budget conversion and its fixes; they do not promise load-independent
benchmarks. Wall limits, safety caps, residual heuristic wall budgets and
parallel search can alter outcomes. Match jobs, solver threads, limits and
instance sets; keep the box free of competing work. Use the evaluation
repository's benchmark skill for repeats and measurement interpretation.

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

## HBS_DETERMINISTIC default-flip measurement (from det_effort.hpp, det_effort())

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
core/det_effort.hpp, so a tick budget systematically overshoots wall time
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

## Flat nominal pool charge: dead end (from kkt_reformulation.h, padm_run_node)

A flat nominal charge per node-PADM run was tried first and was badly wrong: real node-PADM runs cost ~5e-4 s, so charging 1 s each drained the 15 s pool after a handful of runs (10 runs -> 6) and changed the search far more than the nondeterminism it was meant to remove. ticks_used() is measured, proportional to real cost, and reproducible.

## Deterministic effort accounting rationale (from kkt_reformulation.h, heur_clock / det-effort block; duplicates det_effort.hpp)

Node-heuristic admission is normally driven by the wall clock, which makes the whole solve irreproducible: how often a heuristic gets to run depends on machine speed, each run can change the incumbent, and the tree diverges from there. Measured: with ASLR disabled, a pinned CPU and an idle machine, 2AP05-1 still explored 2-3 distinct trees; disabling the node PADM heuristic made it bit-reproducible.

In deterministic mode the same budgets are driven by cumulative simplex WORK -- HighsCallbackOutput::synthetic_ticks, i.e. HFactor's count_pivot*20 + count_entry*10 -- converted to second-equivalents so every existing constant keeps its meaning. Work, not iteration count, because per-iteration cost varies hugely with model size. Measured over 8 instances spanning 100..1800 rows:

    LP iterations/s   max/min 39.5x   (CV 0.65)
    synthetic ticks/s max/min  3.0x   (CV 0.40)

so ticks track wall time about 13x better. The residual 3x is a documented tolerance, not exactness: a budget calibrated to T seconds is T within roughly that factor across model classes.

# Auxiliary-LP stops and budget sizing (issue #27, 2026-10-17)

## Contract

Under `HBS_DETERMINISTIC` an auxiliary LP that can run into its budget stops
on WORK: a `kCallbackSimplexInterrupt` callback compares the model's
`cumulativeSyntheticTick()` with a per-solve stop tick.  Its `time_limit` is
only a wall safety net, and every site clamps that net to the `-t` wall left
(`HeuristicManager::wall_left`).  The nets are NOT uniform:

| Site | Wall net under `HBS_DETERMINISTIC` |
|---|---|
| DVS (`dvs_budget_mode`, `DualVertexSearch::run_lp`) | per call: min(`-t` left, max(1, kHeurWallFactor x cap) + 0.05 s) |
| user dual completion (`user_complete_duals`) | per solve: min(`-t` deadline left, max(1, kHeurWallFactor x budget) + 0.05 s) |
| user follower response | per call: min(`-t` left, max(1, kHeurWallFactor x cap) + 0.05 s) |
| PADM (`padm_run_root`) | max(1, `-t` left): the `-t` deadline only, floored at 1 s, no factor x cap |
| node PADM (`padm_run_node`) | per run: min(`-t` left, max(1, kHeurWallFactor x F x budget) + 0.05 s), F = the block-solve clamp factor (1 with an incumbent, 5 without); see "Node-PADM work budget" |
| PADM lane (`padm_run_lane`; default on at `-j` >= 2, `HBS_PADM_LANES=1`) | min(max(1, `-t` left), max(1, kLaneWallFactor x time_cap) - time spent since the lane's t0); kLaneWallFactor = 2 (`kkt_heuristics.h`) |
| greedy follower LP (`BilevelGreedy::give_budget`) | the `-t` deadline only (no factor x cap) |
| rounding polish (`BilevelRounding::run`, #27) | per FIRE: min(`-t` left, max(1, kHeurWallFactor x cap) + 0.05 s), shared by its solves |

`kHeurWallFactor` is 5 (`root_primal.hpp`).  The polish only joined this
contract with #27: before, its LP stopped on a wall limit, and
neos-933966_0_100's first polish ended at 8,282 or 8,368 iterations
depending on the run; its first version of the net (commit 3e3a5913d3) was
per solve and ignored the `-t` wall left, which b15881cfed corrected.

`Highs::time_limit` is read against the instance's CUMULATIVE run clock.
Every model that persists across solves must offset it by `getRunTime()`;
the polish wrote an absolute cap, which made one fire's cap a budget over
all fires together (#27).

## Size effort budgets from deterministic quantities only

`padm_opts_.bnb_time_limit` is `-t` minus the WALL preparation time
(`set_heuristic_time_budget`), so any budget sized from it moves with machine
load in its last digits.  That is invisible until a heuristic runs to the
cap: then the stop tick of its last LP moves with it.  mine-90-10_50_50 at
`-j 1 -t 60` showed exactly that in the no-point DVS fallback (lp_iters
82,068-82,084, `result=time-nofeas`); the wall safety net never bound.
`dvs_nopoint_cap()` now reads `padm_opts_.nominal_time_limit`, the `-t` as
given, and `hbs_dvs_nopoint_repro` repeats that run three times.

Still sized from `bnb_time_limit` (effort budgets that can carry load-dependent
digits when they bind exactly):

- `bnb_time_left()`, and so every `heur_budget()` clamp near the end of the
  effort budget;
- PADM's root/alt tick cap, `heur_pool_left()` (`padm_run_root`): what is
  left of the soft root pool, which is drawn down in WALL seconds by the
  engines ahead of PADM, so the cap carries their wall time -- the accepted
  cost of the 2026-09-19 decision recorded at `charge_heur_spent` in
  `kkt_heuristics.cpp`;
- the PADM lane cap, `heur_pool_` = max(2, 0.05 x `bnb_time_limit`)
  (`HBS_HEUR_POOL_FRAC`; the lane launch): the pass-entry pool, never drawn
  down, whose load-dependent digits come from the wall-reduced
  `bnb_time_limit` itself;
- the same two caps' `0.1 x bnb_time_limit` fallback, reached only when
  `heur_pool_` is 0, i.e. `HBS_HEUR_POOL_FRAC <= 0` AND `HBS_HEUR_POOL_K <= 0`
  (`heur_pool_size`; with FRAC <= 0 alone the legacy root-work pool, at least
  2 s, applies);
- the greedy completion's uncapped budget; `user_call_cap()`'s 0.05 default;
  the node-heuristic pools.

## Expected behaviour change of the det polish clamp (#27)

A polish that runs into its cap now stops after cap x `HBS_TICKS_PER_SEC`
ticks (5 effort seconds = 1.05e9 ticks at the defaults) instead of 5 wall
seconds.  Ticks match wall seconds only on the machine that calibrated
`HBS_TICKS_PER_SEC`, and per model class only within the ~3x tolerance
above, so the polish's wall time and iteration count change wherever it
reaches its cap.  Measured on the Mac (loaded; `-t 120`, root polish):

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

One incumbent was lost on motherbase (Linux x86-64, the lungo run of PR #31,
`-t 300`): nursesched-medium-hint03_0_100.  The old wall-stopped root polish
(4.7 s in the archived run) found 43609.13 in both default-arm runs and in an
older studies run; the tick-stopped polish ends earlier on that machine and
finds nothing, so the time-limit incumbent is 44254.53.  The dual bound is
43317 in both arms.  Accepted (user decision, 2026-10-17) as the price of a
deterministic polish: the old result depended on how much LP work fit into
5 wall seconds on the machine at hand.

## Known remaining wall stops

A DVS call whose work model underestimates its LPs by more than
`kHeurWallFactor` still ends on the wall net (archived `-t 300` logs:
`DVS (no point)` 150.05 s on neos-5049753-cuanza_50_50, i.e. exactly
5 x 30 + 0.05), and is load-dependent there by construction.

# Node-PADM work budget (2026-10-19, ported from #33)

#33 fixed this on `feat/lp-solver-interface` (#25); this is the part that
applies to `bilevel`'s direct-HiGHS PADM.  The difference: `bilevel` kept a
per-run wall cap on node PADM (#25 replaced it with the global deadline in
deterministic mode, which let one run reach the deadline), so here the
symptom was not a hang but a load-dependent stop and an undercharged pool.

## Cause

1. HEkk synthetic ticks count FTRAN/BTRAN/DSE updates only. A node-PADM
   1st block on neos-1337307_0_100 is a primal simplex that refactorizes
   every ~3.4 iterations (`kRebuildReasonPossiblySingularBasis` caused
   102468 of 102654 rebuilds in #33's trace): 86 s of wall, 42 s of it in
   INVERT, for 4.0e8 ticks (2 s of policy work) and 7.6e11 uncounted HFactor
   build ticks.
2. Node PADM checked its tick budget only between block solves, and its
   wall cap was the budget itself, truncated to whole seconds. So in
   deterministic mode such a run never reached its tick budget: the wall cap
   ended it, and how much work it did depended on machine speed and load.
   The pool was charged the ticks: on neos-1337307 (forced node PADM,
   `HBS_LAMBDA_CLEANUP=0 HBS_PADM_NODE=1 HBS_NODE_HEUR_START=0`, root and
   HiGHS heuristics off, `-j 1`) the second run ran its 2 s of wall and was
   charged 0.19 s.
3. PADM's block models persist across solves and node-PADM runs, and HiGHS
   reads `time_limit` against a model's CUMULATIVE run clock (see "Auxiliary-
   LP stops" above). PADM passed the bare per-solve limit, so once the block
   solves on a model added up to the run's wall budget, every later solve was
   refused near iteration 0: in the same run, node-PADM runs 3-8 each ended
   `limit=wall` after 0.03-0.08 s. The limit is now offset by `getRunTime()`.

## Fix

- HEkk keeps a separate `cumulative_build_synthetic_tick_` (the sum of
  `HFactor::build_synthetic_tick` over factorizations,
  `Highs::cumulativeBuildSyntheticTick()`). PADM's work measure
  (`PadmReformulation::synthetic_ticks()`, and the clamp in
  `arm_tick_clamp`) adds it divided by `kBuildTicksPerPolicyTick = 64`. The
  existing HEkk tick counter and every other budget are unchanged.
- In deterministic mode node PADM tick-clamps every LP block solve
  (`clamp_every_solve`) at `Options::clamp_factor()` x the run's remaining
  budget. The factor depends on whether the search holds an incumbent (the
  MIP's primal bound at the node callback, deterministic in serial
  deterministic mode):
  - with an incumbent: 1. PADM's point is only an improvement candidate, so
    the budget binds inside the solve;
  - without one: `kNodePadmSafetyClampFactor = 5`. Normal block solves
    finish exactly as on the unclamped serial root path (`options.hpp`); a
    PADM block LP is a penalty subproblem, not the node relaxation, so a hard
    PADM LP does not mean the tree's LPs are hard. The safety clamp only
    stops runaways.
- The per-run wall cap stays, as a safety net past the most work the clamp
  allows: min(`-t` left, max(1, `kHeurWallFactor` x F x budget) + 0.05 s),
  the DVS/rounding net with the clamp factor F. It fires only when the tick
  calibration mis-rates the run's work by more than 5x (or on a MIP 1st
  block, which cannot be tick-clamped).
- Wall mode (`HBS_DETERMINISTIC=0`) keeps the budget as its wall limit and
  no tick clamp. The root lanes keep factor 1, the serial root path no
  per-solve clamp. Acceptance and certification are unchanged.

`64` and `5` are #33's measurements (Apple M-series): eight node-PADM
instances gave 0.7-2.0e10 build ticks per second of INVERT time against
`det_ticks_per_sec()` = 2.1e8, so 64 charges the neos solve 57
policy-seconds for 86 s of wall and adds ~1.5% to ordinary runs (HiGHS
reinverts when build and update ticks balance). Over every node-PADM block
solve in #33's ten-instance A/B no single solve used more than 0.066 of the
run's remaining budget, so 5 is ~75x above any normal solve.

## Effect

- neos-1337307_0_100, forced node PADM as above, default rate, 100 nodes:
  run 2 now ends `limit=ticks` with one clamp hit, charged 2.25 s for 2.8 s
  of wall (before: `limit=wall`, 0.19 s for 2.0 s), and the charge exhausts
  the 2% node pool, so the six further near-empty runs no longer happen.
- `hbs_node_padm_load_independent` runs that case twice, once with every
  core busy: identical node-PADM runs, work and tree. Before (macOS arm64),
  the runs ended on the wall cap and differed in their work, iteration
  counts and the number of runs (6 idle vs 8 busy). Linux x86-64 (CI) does
  not reach the INVERT-heavy solve in those 100 nodes (its runs end on
  their own, deterministic before and after), so there the case only checks
  reproducibility.
- `hbs_node_padm_work_budget` (`HBS_TICKS_PER_SEC=1e6`): with an incumbent
  the first run used 4.0e7 ticks of a 1e6 budget before and 1.0006e6 after;
  without one (`--no-builtin-root-heur`, HiGHS heuristics and
  lambda-cleanup off, `HBS_PADM_NODE=1 HBS_NODE_HEUR_START=0`) 1.7e7 before
  and 5.02e6 after, inside the 5x safety clamp.

- `-t 120 -j 1 lp-lp` A/B against `bilevel` (Mac; OR10x250-0.50_1.dat-50,
  pb6.dat-50, air03-0.1, h80x6320d_0_100, ic97_potential_0_100, irp_0_100,
  l152lav-0.5, mod010-0.5, neos-1337307_0_100, nw04-0.1). Every node-PADM
  run had an incumbent, so only the 1x clamp applied; it fired on irp (one
  run, charged 6.0 s instead of 8.2 s) and neos-1337307 (one run charged
  6.0 s for 5.0 s of wall, instead of eight runs charged 1.2 s for 5.1 s,
  four of them wall-stopped). Final incumbents and incumbent events are
  identical on 9 of 10; node counts differ only by deadline truncation.
  nw04-0.1 is the exception, see the next section.

## Remaining gaps

- Only PADM counts INVERT work. The other tick-stopped auxiliary LPs (DVS,
  rounding polish, greedy follower LPs, user dual completion,
  lambda-cleanup, root-primal workers, the tree's own work clocks) still
  read `cumulativeSyntheticTick()` alone. They are left unchanged
  deliberately: adding the term would move every one of their budgets, and
  none of them has shown a refactorization-heavy solve. Measured with a
  temporary per-site instrument (build ticks / 64 against update ticks,
  per solve; 16 instances: the ten of the A/B below plus neos-933966,
  s250r10, tbfp-network, eilA101-2, mine-90-10_50_50, square41; `-t 60
  -j 1 lp-lp`, Mac): the INVERT share of DVS, greedy, rounding polish and
  the lambda-cleanup / SD-aggregation auxiliary LPs is 0.3-3% of their
  work, and no single solve of theirs reaches 0.13x (a solve "heavy" when
  build/64 > update: none). The tree LP's share is 1.4-4.3% (ic97_potential
  11%). Only PADM's 1st block on neos-1337307_0_100 is heavy: 8 of 24
  solves, up to 327x. Each of those sites has a wall net that would catch
  one, load-dependently (the DVS case under "Known remaining wall stops");
  the counter is there for whichever site needs it next.
- Work outside FTRAN/BTRAN/DSE/INVERT (PRICE/CHUZC, PADM's own model
  updates) is not counted either. nw04-0.100000 (87k columns) is the case:
  its node-PADM runs cost up to 13 s of wall for 0.2 s charged. Before the
  `getRunTime()` offset (above) the cumulative-clock refusals happened to
  cut those runs short (3.4 s of node heuristics in a `-t 120` run); now
  they run to completion, 27.6 s, and the run no longer reaches the node
  where the lambda overlay found 17981.33 (time-limit incumbent 18460,
  deterministic). #25 has the same behaviour (#33: ~25 s per ~1 s
  charged).
- A MIP 1st block (`mip-lp` with certified integrality) cannot be
  tick-clamped; only the wall net bounds it.
- The node-heuristic pools are still sized from `bnb_time_limit` ("Size
  effort budgets from deterministic quantities only" above), so a run that
  stops on its budget moves with load in its last digits (~1e-3 relative
  under full load on the Mac); its alternations and the tree do not.
