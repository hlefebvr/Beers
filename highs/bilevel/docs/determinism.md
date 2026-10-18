# Determinism

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

## Current contract (2026-10-17)

`HBS_DETERMINISTIC=1` (default) makes the bilevel driver use a serial algorithm
schedule, including when `-j`, `--parallel-tree` or raw thread/parallel options
request parallel work. The banner reports the effective single thread. Wall
mode (`=0`) retains the existing parallel paths. Ordinary HiGHS outside the
bilevel driver keeps its existing options and behavior.

For a fixed backend, build, seed and settings, work/node-limited runs are
repeatable before the **global hard wall deadline** binds. Global truncation
can occur at different points under different load. No cross-backend tree,
work-unit or wall-performance equivalence is claimed. External heuristic
callbacks must themselves be deterministic and cooperate with the supplied
budget/deadline services; arbitrary wall-dependent user code is outside this
contract.

The specialized backend keeps its existing HEkk work units; CPLEX keeps its
existing deterministic-time conversion. Pristine upstream uses the explicitly
uncalibrated public-API proxy described in [upstream_highs_backend.md](upstream_highs_backend.md).
`HBS_TICKS_PER_SEC` remains the policy conversion from a nominal budget to work
units; its historical calibration does not apply to the new upstream proxy.

Nominal budgets are independent of measured preparation time. Preparation
reduces only the global hard wall allowance. Greedy, rounding, root/node pools,
PADM rescue, DVS, CLNS, strategy closure and probe-pass admission use work
rather than phase wall reads. Native work may omit parts of an LP solve; the
capability contract distinguishes this from counting all work. Follower
recession checking charges deterministic structural admission (1 + 8 times
follower columns, rows, matrix/objective entries) and caps the remaining LP
work; structural exhaustion is inconclusive, never a certificate. Its scans
and exact verification also retain the global deadline. User service and
callback admissions charge a fixed 5000 policy work units so zero-pivot calls
still advance their accounts.

The optional Slater pipeline currently refuses deterministic mode with an
explicit error; use `HBS_DETERMINISTIC=0` for that experimental wall-budget
pipeline. The historical wall-pool compromise and relative wall safety caps
below have been superseded by this user-requested repeatability policy.
They remain measurement history, not current exceptions to the contract.

Match jobs, threads, limits and membership when measuring performance, using
the evaluation repository's benchmark skill. This architectural change carries
no performance claim.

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
