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

Three LPs are raced, through one routine (`HighsLpRelaxation::raceLp`),
in this order and never overlapping (each race joins its lanes before it
returns):

1. the strong-duality root block's first LP (the presolved model with the
   corner rows, solved on its own LP object in `HighsSdRootAggregate.cpp`),
   the only root LP solved from scratch;
2. the block's extended formulation (EF), solved cold on its own LP object
   with its own presolve, when the test at the first LP's optimum calls
   for it;
3. the main MIP's first root solve (`HighsLpRelaxation::run`).  The root
   check sits ahead of the node-resolve fast lane, because the root's
   first solve also arrives through `resolveLp` with that flag armed.

Each arms on its own gate, below.  A lane's win on a block LP installs the
lane's basis on that LP's own object and re-solves it warm there
(`sdBlockLpRaceAnswer`), so its values and duals are those of a simplex
optimum on that object: the first LP's basis seeds the root, and the EF's
duals are aggregated into the aggregated row.  A different optimal basis of
the EF gives different duals, so at two or more threads the aggregated row
can differ between runs, as everything downstream of a race.  A dual that
reaches its optimum after a lane's win keeps its answer.  The first LP's
answer carries the dual's work and the re-solve's, and both are credited to
the root with its basis; the EF's are only logged.  The EF counts only a
clean (no-warning) solve or re-solve as solved, as without a race.

The steps of a race:

1. **Gate.**  Shared by all three LPs (`raceGateReason`): `bilevel_root_lp_race`
   on, no IPM requested (`mip_lp_solver`), main MIP (no sub-MIP), not
   after a restart, a pair model, `threads >= 2`, LP within 50e6 nonzeros.
   The main root (`rootRaceEligible`) adds: no side thread, the first root
   solve, and for a root seeded from the first LP's basis, rows appended
   after the first LP (the aggregated row).  Such a root starts its dual
   simplex warm, and the lanes start cold after the grace only if that warm
   solve outlives it.  A seeded root without rows after the first LP is
   the first LP itself (0 iterations), whose race already ran: it is not
   raced again ("root is the first LP").  The first LP and the EF
   (`blockLpRaceEligible`) use the shared gate as it is.  j = 1 and plain
   MIPs never enter any of the races.  (j = 1 is still not byte-identical to the pre-branch solver: the
   two root changes below apply at every thread count.)  `-V` prints the reason
   when the race is skipped, and `racing ...` when it arms.
2. **Grace**: dual simplex runs on the caller's LP object (the
   relaxation's `lpsolver`, or the first LP's or the EF's own object)
   exactly once,
   start to finish; a launcher thread starts the lanes after a
   grace of 1.0 s (static; wall clock, hence nondeterministic -- to become
   ticks) if it is still running.  Roughly 400 of the 434 curated roots
   finish inside it and pay only the LP copy the lanes would have used.
   The dual is never stopped and re-entered: that was the first design,
   and a re-entered dual can be crippled -- supportcase19_50_50 ran ~93
   iterations/s after the restart against ~5,400/s uninterrupted, and hit
   the time limit on an LP that plain dual solves in 73 s.
3. **Lanes**: one `LpSolverInterface` of the relaxation's backend per lane,
   from the factory, each on its own thread, configured with the
   relaxation's own `LpSettings` (LP presolve above all: hand-picked lane
   options silently measure a different solver) and, on HiGHS, the same
   `applyRelaxationTuning`; a lane overrides only its method, threads,
   output and the remaining wall clock.  HiGHS lanes: ipx, hipo (the
   barrier solver is chosen with `HighsLpBackend::setBarrierSolver`); HiPO
   takes the spare threads and `parallel=on` (under `choose` it goes serial
   on these models), so j = 2 is dual+IPX, j = 3 dual+IPX+HiPO (1 thread),
   j >= 4 gives HiPO the rest.  The LP is copied (`getModel`) before the
   dual starts -- during a simplex solve HiGHS moves the incumbent LP into
   the solver, so it cannot be copied from another thread -- and each lane
   loads it on its own thread after the grace.
4. **Finish**: first lane at Optimal with a valid basis wins (CAS); dual
   wins if it terminates first.  With the Beers LP engine as the simplex
   solver (`bilevel_simplex_solver=beers-lp`) a barrier lane runs no simplex clean-up of
   its own (`LpSolveRequest::crossover_cleanup` off,
   `Highs::setIpmBasisCleanup`): when the KKT check after postsolve does
   not confirm its crossover basis optimal, an engine instance on the
   lane's thread finishes the solve from that basis under the hints of the
   root LP's re-solves, so the lane wins only once the engine has an
   optimal basis (`+ <n> engine iterations` in the lane's `-V` line).
   Without the engine the lane's own simplex clean-up finishes it.
   Losers stop through the request's
   interrupt flag, which the launcher thread also raises when the MIP's own
   deadline passes.  A lane stops only where it polls, though: HiGHS LP
   presolve and HiPO's analyse / factorisation steps never do, so the
   joining thread can wait for one such step past a lane win, a dual
   finish or the deadline.  A lane that has not reached them yet checks the
   stop flag first and skips them.  All lanes are joined before shared
   state is touched.
5. **Install**: the winner's basis goes into `lpsolver` (for the first LP:
   into the first LP's own object) and is re-solved warm (0 iterations in
   every observed case), the iteration-limit IPM fallback's pattern, so
   the LP's state is consistent and the usual status handling applies.
   For the first LP the dual's discarded iterations, the winner's pivots
   and the warm re-solve are credited to the root with its basis.  The
   first LP's `-V` race lines read `[root-race] first LP: ...`.  A lane that is not Optimal is never
   trusted; an unavailable HiPO (no extras library) or a failing one just
   drops out.

Switch: `bilevel_root_lp_race` (default on at j >= 2).  Constants: the grace
(1.0 s), the lanes (`ipx,hipo`; the primal-simplex lane was removed, see
below) and the size limit (50e6 nonzeros, so no copies of a 1.4M-row
model on a 16 GB box).

## Log

Default output, two places:

```
Configuration
  Root LP            Dual simplex, IPX, HiPO        # j = 1: Dual simplex
...
6.80s / 7.73s total

Root
  Relaxation         -0.171097 (41 HiPO iterations, 47.55s, thereof IPM 44.04s, crossover 0.87s)
```

The Configuration row lists the methods that race at this `-j` (one lane
per spare thread, HiPO only when it is available in the build).  The Root
block opens before the root LP, so its time is charged to Root and not to
Single-level Reformulation.  The Relaxation row names the method whose
answer was used; an IPM winner reports its IPM iterations and splits its
wall time into IPM and crossover in the same row.  The split comes from the
lane's IPM interrupt callback: IPX and HiPO pass the iteration number only
from IPM iterations (crossover and IPX's inner linear solves pass -1), so
the last numbered callback marks the end of IPM.  Exact for HiPO (it makes
a numbered call as it hands over to crossover); for IPX the final IPM
iteration runs after its last numbered call and is counted as crossover
(the interrupted ipx lane above: "0 crossover iterations (0.45s)").

On an interactive terminal the Relaxation row is live while the root LP
runs, redrawn in place every 100 ms after 0.5 s:

```
  Relaxation         ⠴ Concurrent Dual Simplex, IPX, and HiPO  48s
```

(`Dual Simplex  12s` without a race.)  It is erased as soon as the
simplex solve returns, before `run()` can log a status warning, and the
final row takes its place.  Piped or redirected output -- every benchmark
log -- never gets it (`log_styled()`), nor does `-V`, whose per-lane trace
prints between the title and the row:

```
[root-race] lane dual: Interrupted by user, 49442 iterations, 44.30s (lanes from 1.00s)
[root-race] lane ipx (1 thread): Interrupted by user, 53 IPM (42.86s) + 0 crossover iterations (0.45s), 43.31s
[root-race] lane hipo (2 threads): Optimal, 41 IPM (42.44s) + 2936 crossover iterations (0.84s), 43.28s  <- winner
[root-race] winner hipo installed: warm re-solve Optimal, 0 iterations; race total 45.07s
```

The same live row (`util::LiveRow`, `beers/data/log_layout.hpp`) covers
the other long silent stretches of the Root block, each with the row's own
label; one row draws at a time, a nested one stays silent:

```
  Heuristics         ⠴ PADM running  23s
  Heuristics         ⠴ Polish running · 2 done, best -0.1174136655  80s
  Compl. probe       ⠴ probing 342151 complementarity pairs  9s
```

The heuristics row reads a locked progress record in `HeurManager`
(engines mark themselves running for their scope; `record_heur_result` is
the only way into `heur_results_`) and stops before the injection, whose
incumbent can start a probe.  The table itself still prints once, after
every engine is back: its star is decided last.

## Two small root changes on the same branch

Both apply at **every** thread count, j = 1 included, so j = 1 runs on
SD-gated pair models are not byte-identical to earlier baselines: the probe
solves differently (tolerances, scaling, pricing, seed), which can move the
vacuity margin and the probe vertex, and a vacuous gate turns the first root
LP into a warm solve.  Kept on purpose (review 2026-09-25); j = 1 is to be
re-measured rather than compared against pre-branch runs.

* **Probe with the relaxation's settings.**  The SD root aggregate gate's
  plain-LP probe ran in a default `Highs`.  The relaxation's option block is
  now shared with the probe: `HighsLpRelaxation::relaxationSettings` (log,
  seed, tolerances; any backend) plus `applyRelaxationTuning` (HiGHS
  simplex tuning), on the probe's own solver object
  ([simplex_interface.md](simplex_interface.md#lps-on-their-solver-objects)).
* **Seed the root LP from the strong-duality block's first LP.**  The
  block solves its first LP with the corner rows, and its basis seeds the
  first root solve (`seedRootLpFromFirstLp`,
  [sd_architecture.md](sd_architecture.md#the-order-at-the-root)).  Where
  the block appends an aggregated row, that row enters basic and the root
  is a warm dual simplex re-solve across it.
* **Root LP timing row.**  It subtracted the *total* probe and redcost
  times from `root_lp_time_`, but `complementarityRootProbe` also runs from
  `addIncumbent`, outside that clock.  On neos-848589_0_100 the row printed
  0.00 while the root LP took minutes.  Only the passes that ran inside
  `evaluateRootLp` are subtracted now (`*_in_lp_` counters).

## Measurements

4-core dev box under other load; TL 300 s (n3seq24 250 s, opm2 200 s);
`-j N`; baseline = origin/bilevel.

**j = 1 outcome** -- objective, dual bound and node count equal on every
instance measured here (the same outcome, not a byte-identical run; see
"Two small root changes" below):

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
  after 400 s; neos-631710_50_50 385 s against dual's 120 s).  It was
  never in the default set and was removed in the 2026-09 cleanup.
* **HiPO fails outright on some instances**: netdiversion returns "Solve
  error" after 45 s.  It drops out and IPX wins, which is the intended
  behaviour, but a HiPO-only lane set would be unsafe.
* **Root separation still overruns the time limit** (pre-existing; see
  `measured_negatives.md`), and the race makes it *more* visible:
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
