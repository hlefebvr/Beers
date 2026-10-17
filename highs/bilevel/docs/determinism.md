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
only the safety net, `max(1, kHeurWallFactor x cap) + 0.05` s for a single
engine (`root_primal.hpp`), further clamped to the `-t` wall left where the
caller knows it.  Sites: DVS (`DualVertexSearch::run_lp`), the greedy
follower LP (`BilevelGreedy::optimize`), PADM, the user dual completion, and
the rounding polish (`BilevelRounding::polish_solve`, since #27; before, the
polish LP stopped on its wall limit, and neos-933966_0_100's first polish
ended at 8,282 or 8,368 iterations depending on the run).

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
digits when they bind exactly): `bnb_time_left()` and so every
`heur_budget()` clamp near the end of the effort budget; the PADM caps'
`0.1 x bnb_time_limit` fallback (only with `HBS_HEUR_POOL_FRAC=0`); the
greedy completion's uncapped budget; `user_call_cap()`'s 0.05 default; the
node-heuristic pools.  The soft root pool (`heur_pool_size`) is WALL by
design (see `HBS_HEUR_POOL_FRAC` in solver_options.md).

## Known remaining wall stops

A DVS call whose work model underestimates its LPs by more than
`kHeurWallFactor` still ends on the wall net (archived `-t 300` logs:
`DVS (no point)` 150.05 s on neos-5049753-cuanza_50_50, i.e. exactly
5 x 30 + 0.05), and is load-dependent there by construction.
