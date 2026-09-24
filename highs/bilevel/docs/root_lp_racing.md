# Root LP racing (branch `root-lp-racing`, 2026-09-23/24)

## Why

Root LP time is 13.8 % of the curated 434's wall (3672 of 26,612 s at
TL 300) and concentrated: nine instances spend the whole limit in the root
LP, about twenty more 20-140 s.  No single algorithm wins even half of the
heaviest ten, and the winner is not predictable from size or structure, so
a race picks it per instance without a rule.  The block-split / reorder
alternative (`root_relaxation_first.md`) does not replace this: under IPM
the dual block costs nothing, and the MIP-presolved primal block is a much
stronger and harder LP than the raw HPR, so the root LP the MIP actually
faces is the one to race.

**Benchmark on dumped root LPs is only valid with LP presolve ON.**  The
relaxation's first root solve runs with presolve on (`evaluateRootNode`),
and on ex10_0_100's root LP IPX costs 28.5 s with presolve and 137 s
without -- 12,626 crossover pushes against 55,254.  Dump timings taken with
`--presolve off` rank the algorithms differently and must not be used.

## Where and how

`HighsLpRelaxation::run`, at the main MIP's first basis-less root solve.
The check sits ahead of the node-resolve fast lane, because the root's
first solve also arrives through `resolveLp` with that flag armed.

1. **Gate** (`rootRaceEligible`): pair model, main MIP (no sub-MIP, no side
   thread), first root solve, no basis, `threads >= 2`, `HBS_ROOT_RACE` on,
   LP within `HBS_ROOT_RACE_MAX_NNZ`.  j = 1 and plain MIPs never enter, so
   their behaviour is byte-identical to today.  `-V` prints the reason
   when the race is skipped.
2. **Grace**: dual simplex runs alone on `lpsolver` for
   `HBS_ROOT_RACE_GRACE` seconds (static 1.0 s; wall clock, hence
   nondeterministic -- to become ticks).  Roughly 400 of the 434 curated
   roots finish inside it and pay nothing.
3. **Lanes**: private copies of the LP, one `Highs` each on its own thread,
   **inheriting `lpsolver`'s entire option state** (`passOptions`) and
   overriding only solver, threads/parallel, crossover, output and the
   remaining wall clock.  Hand-picked lane options silently measure a
   different solver -- LP presolve above all.  Order ipx, hipo; HiPO takes
   the spare threads and `parallel=on` (under `choose` it goes serial on
   these models).  So j = 2 is dual+IPX, j = 3 dual+IPX+HiPO (1 thread),
   j >= 4 gives HiPO the rest.  Dual simplex continues from its grace basis
   on the main thread.
4. **Finish**: first lane at Optimal with a valid basis wins (CAS); dual
   wins if it terminates first.  Losers stop through the simplex / IPM
   interrupt callbacks, which also fire when the MIP's own deadline passes,
   so the race cannot outlive `time_limit`.  All lanes are joined before
   shared state is touched.
5. **Install**: the winner's basis goes into `lpsolver` and is re-solved
   warm (0 iterations in every observed case), the iteration-limit IPM
   fallback's pattern, so the relaxation's state is consistent and the
   usual status handling applies.  A lane that is not Optimal is never
   trusted; an unavailable HiPO (no extras library) or a failing one just
   drops out.

Knobs: `HBS_ROOT_RACE` (default on at j >= 2), `HBS_ROOT_RACE_GRACE`
(1.0 s), `HBS_ROOT_RACE_LANES` (default `ipx,hipo`; `primal` exists and is
**not** in the default set, see below), `HBS_ROOT_RACE_MAX_NNZ` (50e6, so
no copies of a 1.4M-row model on a 16 GB box).

## Log

Default output, three places:

```
Configuration
  Root LP            Dual simplex, IPX, HiPO        # j = 1: Dual simplex
...
6.46s / 7.51s total

Start concurrent root relaxation                    # j = 1: Start root relaxation

Root
  Relaxation         -0.171097 (41 HiPO iterations, 45.21s)
```

The Configuration row lists the methods that race at this `-j` (one lane
per spare thread, HiPO only when it is available in the build).  The
"Start" line opens the Root block before the root LP, so a long root solve
is announced while it runs and its time is charged to the Root block, not
to Single-level Reformulation.  It says "concurrent" when the race is
armed; a root that dual simplex finishes inside the grace still shows
"dual simplex" in the Relaxation row.  That row names the method whose
answer was used; for an IPM winner the count is its IPM iterations
(crossover is in the `-V` trace).  `-V` adds the per-lane trace between
the two:

```
[root-race] lane dual: Interrupted by user, 49311 iterations, 42.44s after the 1.00s grace
[root-race] lane ipx (1 thread): Interrupted by user, 52 IPM + 0 crossover iterations, 42.45s
[root-race] lane hipo (2 threads): Optimal, 41 IPM + 2936 crossover iterations, 42.43s  <- winner
[root-race] winner hipo installed: warm re-solve Optimal, 0 iterations; race total 44.10s
```

## Two small root changes on the same branch

* **Probe with the relaxation's settings.**  The SD root aggregate gate's
  plain-LP probe ran in a default `Highs`.  The relaxation's option block is
  now `HighsLpRelaxation::applyRelaxationSolverOptions` and the probe uses
  it.
* **Seed the root LP on vacuous gates.**  On a VACUOUS verdict the plain
  optimum already satisfies the appended corner rows, so the probe's basis,
  extended with those rows basic, seeds the first root LP
  (`seedRootLpFromVacuousProbe`; `HBS_SD_VACUOUS_SEED=0` disables).  EF
  cases never seed: warm-starting across the EF row was measured harmful
  (`root_relaxation_first.md`).
* **Root LP timing row.**  It subtracted the *total* probe and redcost
  times from `root_lp_time_`, but `complementarityRootProbe` also runs from
  `addIncumbent`, outside that clock.  On neos-848589_0_100 the row printed
  0.00 while the root LP took minutes.  Only the passes that ran inside
  `evaluateRootLp` are subtracted now (`*_in_lp_` counters).

## Measurements

4-core dev box under other load; TL 300 s (n3seq24 250 s, opm2 200 s);
`-j N`; baseline = origin/bilevel.

**j = 1 identity** -- objective, dual bound and node count equal on every
instance:

| instance | nodes base / new | total base / new | note |
|---|---|---|---|
| interKP-500-100-4-3 | 9796 / 9796 | 9.16 / 7.98 | EF gate |
| xuLarge800-2 | 151 / 151 | 9.33 / 7.89 | vacuous, seeded |
| 2AP05-1 | 21937 / 21937 | 1.94 / 1.85 | EF gate |
| interdiction40-7 | 1 / 1 | 0.01 / 0.01 | EF gate |
| n3seq24_0_100 | 1 / 1 | 168.25 / 162.14 | LP-free template |
| opm2-z10-s4_0_100 | 91 / 122 | 201.6 / 202.7 | vacuous, seeded: root LP **12.50 -> 0.09 s** |

opm2 is the seeding case: the root LP cost collapses, the run then explores
a different root vertex and more nodes inside the same limit.

**The race** -- root LP seconds, winner in brackets:

| instance | base j1 | j2 | j3 | j4 |
|---|---|---|---|---|
| ex10_0_100 | 85.4 | **54.5** (ipx) | 66.4 (ipx) | 69.0 (ipx) |
| n3seq24_0_100 | 137.4 | **57.5** (ipx) | 64.9 (ipx) | 67.3 (ipx) |
| netdiversion_0_100 | 215.6 | 148.1 (ipx) | 219.9 (ipx) | **155.7** (ipx) |
| s100_0_100 | 291.7 | 46.6 (ipx) | 48.1 (ipx) | **43.5** (hipo) |
| neos-848589_0_100 | 293.1 | **23.8** (ipx) | 27.1 (ipx) | 27.6 (ipx) |

Two of these change the outcome, not just the clock: at j = 1 s100 and
neos-848589 spend the whole limit in the root LP and report no primal bound
(0 nodes); with the race they reach 9-17 and 430-585 nodes and a finite
incumbent.  n3seq24 solves to optimality 2.4x faster end to end (143.9 s ->
63.8 s at j = 2).

**More lanes are not better.**  IPX wins ex10, n3seq24, netdiversion and
neos-848589 at every j, and adding the HiPO lane costs 15-25 % there
(ex10 54.5 -> 66.4 -> 69.0) because the lanes contend for memory bandwidth
on these LPs.  Only s100 is won by HiPO, and only at j = 4.  On this
hardware j = 2 (dual + IPX) is the best setting on four of the five; the
HiPO lane pays for itself on one.

**Cancellation latency** (from the `-V` trace): dual and IPX stop
within 0.02 s of a win; HiPO within ~0.9 s, one factorisation step.  The
winner's warm re-solve was 0 iterations in every run.

## What did not work / open

* **Primal simplex is out as a lane.**  On the dumped root LPs it stalls in
  phase 1 (ex10: 70k phase-1 infeasibilities at the start, still 11.6k
  after 400 s; neos-631710_50_50 385 s against dual's 120 s).  The lane
  exists (`HBS_ROOT_RACE_LANES=...,primal`) and costs nothing, but it is
  not in the default set.
* **HiPO fails outright on some instances**: netdiversion returns "Solve
  error" after 45 s.  It drops out and IPX wins, which is the intended
  behaviour, but a HiPO-only lane set would be unsafe.
* **Root separation still overruns the time limit** (pre-existing,
  `review_backlog_2026_09.md` 11.1), and the race makes it *more* visible:
  with the root LP no longer eating the whole budget, separation now gets
  to run and the totals land at 305-362 s against a 300 s limit.  The root
  LP itself always finished inside the limit.
* **One outlier not reproduced**: a netdiversion j = 2 run reported both
  lanes hitting their own time limits only after 477 s and finished at
  483 s.  It coincided with a machine-wide memory-pressure episode; the
  re-run takes 148.1 s.  The deadline watchdog now bounds the race by the
  MIP clock regardless, but it was not exercised in any clean run.
* **The grace period is wall-clock**, so racing runs are not reproducible
  in the way `-j 1` runs are.  Ticks would fix this and are the natural
  next step before any default-on decision.
