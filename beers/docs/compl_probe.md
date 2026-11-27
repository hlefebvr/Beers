# Compl probe

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Complementarity probe — narratives moved from highs/mip (staging)

## Probe-LP cost perturbation is load-bearing (from HighsMipSolverData.cpp, complementarityProbeSeedLp)

Cost perturbation stays ON for probe LPs -- it is LOAD-BEARING, not just
anti-cycling: on degenerate dense-KKT probes the PERTURBED dual objective
crossing the cutoff is what triggers the objective-bound bailout (whose exact
Lagrangian check then confirms soundly). Measured on xuLarge800-2:
perturbation off never trips the bailout, every forced solve grinds to the
1000-iteration cap (348 evals, 9 fixings, 212s, instance times out);
perturbation on + the first-crossing exact check exits refuted solves in
~37ms (800 evals, 274 fixings, 21.5s, instance solves in ~100s).
It is always on; the switch that turned it off was removed 2026-09-17.

## Futility-budget calibration (from HighsMipSolverData.cpp, probePass)

Default 30 effort-seconds, set by calibration (2026-08-06): the tick rate
spreads ~9x between a dense probe LP (xuLarge800-2, 825k nz in 1k rows: 10
effort-secs ~ 1.1 wall-s) and the median, and xu's FIRST fixing lands at
11.19 effort-secs -- a 10s budget was a near-miss kill there. 30 gives it
2.7x headroom (bmilplib_410_8's first fixing: 1.47) while still cutting the
futile neos pass at ~23 wall-s (was 272s).

Not tuned to short runs: at -t 600 on neos a tighter PADM cutoff DOES
eventually make single-side refutations appear -- but the first one at 530
effort-secs into the pass, and the ungated run spends 558s (93% of the
budget) on 39 fixings that leave the dual bound at 0 with the tree at ZERO
nodes, while the gated run's tree finds a strictly better incumbent (2.757
vs 2.786). The depth-2 full-commit certificate shows why the bound cannot
move there: forcing ALL lambda=0 sides at once still yields objective 0, so
the dual half of probing is structurally dead on that instance and the
s-side refutation power lives only in higher-order combinations single-pair
probing cannot harvest.

## Futility gate: objective-quality signals are dead ends (from HighsMipSolverData.cpp, probePass/futileAbort)

WALL-based on purpose; objective-quality signals were tried first and are
family-dependent dead ends (measured, 2026-08-06):

* neos-4300652-rahue_0_100 (futile): 272s pass, 2080 forced solves at 131ms
  each on a 106k-row LP, ZERO refutations, max forced objective flat at ~5%
  of the base->cutoff gap. The count-based stall limit (2% of 104k pairs) is
  wall-blind and let it run.
* bmilplib_410_8 (productive): max forced objective at only 15.7% of the gap
  after 64 evals -- but still climbing, and the pass finds 169 fixings (a
  "low coverage" abort loses them; the probe-decisive tree is 3 nodes with
  fixings vs 251+ without).
* xuLarge800-2 (productive): max forced objective at 0.0% of the gap after
  66 evals -- the value order front-loads pairs whose forcing does not move
  the LP at all -- yet the full 800-eval pass finds 274 fixings in 4.3s
  (refuting solves exit via the objective limit and never register a
  below-cutoff objective, so coverage stays blind to imminent refutations).

The discriminating fact is per-eval COST: the productive passes above
complete in 1.0s / 4.3s total, while the futile pass burns the default
budget many times over before its first (never-arriving) fixing. A
decision-less pass that has already spent 2x the documented cumulative probe
budget (the cumulative probe time budget, 5s) is not going to pay for itself.

Note what that budget does and does not do. The cumulative budget (5 s,
now a constant in `complementarityRootProbe`) is an **entry gate**: `complementarityProbe` refuses to *start* a pass once the
cumulative probe time already spent reaches it, but a pass that has started
runs to its own yield-stall, bounded only by the global `-t`. That is why a
5 s budget can produce an 8.7 s pass. Capping the running pass is a
one-line change (`probe_deadline = min(time_limit, probe_t0 + remaining)`)
and it was implemented and measured: xuLarge800-4 -37 % to -48 %
(cap 2 s / 1 s) and xuLarge600-10 -16 to -18 %, but interKP
**+16 to +22 %**. The reason is the yield profile above read in reverse --
interKP's fixings are strongly back-loaded (3 in the first 190 evaluations,
269 across the full 1190), so a truncated pass throws away almost all of the
yield and lands in a pathological middle where node LPs cost 2.2x the
iterations per node of either extreme (260 it/node capped, vs 116 for the
full pass and 120 with no probing at all). The cap is therefore deliberately
**not** applied; the futile-pass problem needs a yield-based abort, not a
clock.

## Root-closed skip: never probe for a tree that will not exist

`complementarityRootProbe` is launched from two sites, `addIncumbent` and
`evaluateRootLp`. Both are now guarded by `lower_bound <= optimality_limit`.

The whole product of a probe pass is complementarity pair fixings, and those
serve the tree. Once `lower_bound > optimality_limit` the bound certifies the
current incumbent optimal and the search is over -- in `evaluateRootLp` that
prune is literally the next statement block. A pass launched at that moment
cannot change any outcome; it can only spend time.

Measured on `bab2_0_100`, where the root LP bound lands exactly on the optimum
and the repair LP supplies the matching incumbent, so the probe is triggered
from the `addIncumbent` path: the pass ran **86.4 s** of forced solves, 97.5 %
of it in 65 dual-side LPs that hit the 1000-iteration cap and returned no bound
at all (`z = -inf`), immediately before the prune fired. Total run
175.98 s -> 53.2 s with this guard and the PADM rescue fix
(`docs/heuristics.md`), against CPLEX's 76.3 s on the same instance -- 1 node,
52859 LP iterations and both bounds unchanged.

Note this is NOT the futility gate misfiring. The pass is front-loaded (first
decision at eval 2, 0.91 effort-seconds), so the futility gate correctly judges
it productive; it is productive by its own metric and useless by the one that
matters. Nor is a yield-based abort the answer: a cap-out abort, which cuts
the dual side after k consecutive information-free solves, discriminates
perfectly (65/66 dual solves here vs 4/595 on `interKP-500-100-4-3`) and still
costs 169.6 s -> 300 s, because those dead dual solves are the pass's only
termination signal -- kill them and the primal side keeps deciding to the time
limit.

Verified no-change elsewhere: objectives identical and node counts bit-identical
on 2AP05-1, weish10.dat-100, sorrell3_0_100, rndgraph-80_3-3-3_002,
general20-30-20-20-20-1, xuLarge800-4, xuLarge600-10, interKP-500-100-4-3,
interdiction40-2 and neos-873061_50_50; the guard never fires outside `bab*` in
an 11-instance scan.

## Primal witness cache: what it skips (from HighsMipSolverData.cpp, probePass)

The full-optimality "prove obj<cutoff then discard" solve was the measured
78-88% cost sink of a probe pass; a witnessed side skips it at a
vector-compare cost.

## Frozen-base probing measurements (from HighsMipSolverData.cpp, probePass)

The O(n+m) rewind cuts the measured ~47 chained iters/probe toward the
~19-iter restore floor without the ~m^2 LU copy that made getIterate-restore
a net loss. Mode 1 (rewind after every solve) is a measured LOSS: from-base
re-solves cost ~2x the pivots of chaining on the far solves; mode 2 rewinds
only after refuted evals, whose objective-limit exit leaves the basis at a
cutoff-crossing vertex -- a poor warm start -- and keeps chaining locality
for the rest.

Re-anchor at the tightened base before probing: restoring to the stale
anchor first would pivot through the entire accumulated cascade (measured:
iterations halved but wall flat -- the drift cost just moved into the
re-anchor solves). After a decision the current basis is typically the
just-solved opposite side, which IS the new base optimum, so the chained
re-anchor solve is near-free. Rewinding to a stale anchor after a decision
was a measured blow-up: 35 -> 70 iters/solve.

## Per-eval propagation measurements (from HighsMipSolverData.cpp, probePass/evalSide)

On LP-decided regimes per-eval propagation delivers neither propagation
refutations nor stronger bounds, yet costs ~37% of the pass wall (dense-KKT
FBBT ~31ms/eval). Cross-family sweep (18 instances, 10 families): prop
refuted 0 EVERYWHERE; adaptive (mode 2) never lost a decision, cut xu probe
walls 11-34%, and under the root time budget scans further -- on
xuLarge900-1/1000-9 it found 88/135 MORE fixings and turned a 900-1 timeout
into a solve. Mode 1 is the pre-2026-07 behavior.

## Decision-cascade propagation measurements (from HighsMipSolverData.cpp, probePass/applyDecision)

The dense-KKT fixpoint after each applied decision was measured at 52% of
the xu pass wall (24.4s of 46.5s on xuLarge1000-1: 349 decisions x ~70ms
FBBT); batching (every 8th decision, `kProbeDecPropBatch`) removes that without losing decisions.

## Z-history re-sweep ordering (from HighsMipSolverData.cpp, backgroundProbeLoop)

(Code removed 2026-09-29 with the background side-probe; see
`solver_options.md`, "Removed options".)

Re-sweeps previously reused the stale spawn-time value order -- measured
waste on xu800-2: follow-up sweeps of 588 evals/11 finds, then 252/0 twice.

## Serial-first probing decision (from HighsMipSolverData.cpp, complementarityRootProbe)

Default since 2026-07-17, measured across 14 instances / all families at
j1/j2. Rationale: the first-crossing + decision-batching levers collapsed the blocking
pass cost that motivated bg-only probing (xu800 212s -> 13s), while bg-only
probing let the tree start un-fixed and inflated it on every probe-decisive
instance (bmilplib_410_8 3 -> 185 nodes, general20-9 187 -> 550, xu600 21
-> 215, xu800 194 -> 432 + ~28% wall, xu1000 95 -> 288); serial-first
matched or beat bg-only wall on 12/14 and even sharpened xu800 to the exact
optimum. Serial-first is unconditional; the bg-only mode and its
switch were removed 2026-09-29.

## Serial probe deadline (from HighsMipSolverData.cpp, complementarityRootProbe)

Without the absolute deadline, a pass on a large pairs model ran to its
yield-stall regardless of -t: observed 355s under a 300s limit on
neos-4300652-rahue_0_100.

## The yield-stall limit needs an upper bound too: `kStallMax` (from HighsMipSolverData.cpp, complProbeStallLimit)

`stall_limit = max(kStallMin, kStallFrac x total_pairs)` **grows with the
model while the wall budget does not**, so on a large-pair model the abort
becomes unreachable and never fires: `nw04-0.100000` has 17496 pairs => limit
350, and the pass could only afford 345 consecutive misses in the 53.7s it had
before the global deadline. The whole yield-stall mechanism was therefore
inert exactly where it was needed most. An upper bound (now the
constant `kStallMax` = 160 in `complProbeStallLimit`, beside `kStallMin` = 80
and `kStallFrac` = 0.02) bounds the fraction term:
`max(kStallMin, min(kStallMax, kStallFrac x pairs))`.

The cap is an **arithmetic no-op below `kStallMax/kStallFrac` pairs** (8000 at the
defaults) -- the expression is unchanged there -- and in practice it is inert
on far more than that, because most passes never accumulate even `kStallMin`
consecutive misses.

### Stall-cap sweep on nw04-0.100000 (`-t 60`, `-j 1`, 17496 pairs, base limit 349)

| stall cap | probe wall | tree nodes | dual bound | primal |
|---|---|---|---|---|
| 0 (off) | 52.38 s | 0 | 16310.667 | 40768 |
| 80 | 15.37 | 538 | 16310.667 | 38349.238 |
| 100 | 18.53 | 499 | 16310.667 | 38349.238 |
| 120 | 21.37 | 452 | 16310.667 | 38349.238 |
| **160** | **27.32** | 429 | 16310.667 | 38349.238 |
| 200 | 33.56 | 312 | 16310.667 | 38349.238 |
| 250 | 40.52 | 141 | 16310.667 | 38349.238 |
| 300 | 48.88 | 11 | 16310.667 | 38349.238 |
| 350 | 53.76 | 0 | 16310.667 | 38349.238 |

Probe wall is monotone in the stall cap and **the dual bound is identical at every
value**: nw04's 4 fixings all land in the first ~20 evaluations, so everything
after them is dead tail.

### Why the default is 160 and not 80: the nursesched cliff

The whole population where the stall cap can bite was enumerated: every curated
instance whose `.aux` pair proxy exceeds 3000 (200 of 434) was run at `-t 30`
with the cap disabled, and **41 of them actually enter a probe pass with an
uncapped limit above the floor**. Those 41 were then A/B'd at `-t 60`, `-j 1`,
pinned executable + `libhighs.so` per arm.

A flat 80 looks better on almost all of them -- roughly twice the probe-wall
saving of 160 (`nw04-0.100000` 53.8 -> 27.8 (160) -> 15.4 s (80),
`neos-5188808-nattai_0_100` 18.0 -> 2.6 -> 1.1, `comp07-2idx_0_100`
19.4 -> 15.2 -> 4.3, `neos-4722843-widden_0_100` 51.1 -> 32.4 -> 25.2), no
dual-bound loss anywhere, and strictly MORE fixings on `co-100_0_100`
(115 -> 571) and `cmflsp50-24-8-8_0_100` (605 -> 704) because the per-side
adaptive abort revives on a refutation, so a tighter limit re-orders which
side keeps the budget rather than simply truncating it.

**One instance refutes it.** `nursesched-sprint02_0_100`, 11040 pairs,
uncapped limit 215, `-t 60`, two reps at load ~1, fully reproducible:

| stall cap | status | wall | probe | fixings | nodes |
|---|---|---|---|---|---|
| 0 (off) / base | Optimal | 45.7 s | 19.6 | 934 | 365 |
| 80 | **TIMEOUT** | 60 | 3.8 | 844 | 1025 |
| 100 | **TIMEOUT** | 60 | 4.2 | 844 | 1024 |
| 120 | **TIMEOUT** | 60 | 5.5 | 844 | 998 |
| **160** | Optimal | **37.4** | 11.3 | 933 | 365 |
| 200 | Optimal | 44.3 | 18.3 | 934 | 365 |

The last 90 of its 934 fixings arrive after a dead stretch longer than 120
misses and they are what closes the tree. At 160 the instance is not merely
kept, it is **8.4s faster than uncapped** -- the cap removes the dead tail
after the last fixing without cutting into the yield. So the tolerated dead
tail must not collapse to the floor, and 160 is the measured knee: the
smallest tested value that keeps every instance the uncapped default keeps.

Two further measured notes:

* `neos-3024952-loue_0_100` loses dual bound at `-t 60`: 27332 (base) ->
  26674 at **both** 160 and 80, identical fixing counts (63). Tree steering,
  not lost probe yield; it does not discriminate between cap values.
* An apparent stall-cap-80 regression on `nw04-0.500000` (probe 16.7 -> 28.9 s,
  LP iterations 10176 -> 176) was a **load artifact** -- the box hit load
  11.4 during that run. It did not reproduce at load ~1 (16.53 / 16.49 /
  16.47 s for base / 160 / 80). Retracted.

The aggregate effect over the full 434-instance curated set is **not
measured**.

### Run-to-run nondeterminism on deadline-truncated passes

`probe_deadline` is the global `-t` in wall clock, so on an instance whose
pass is cut off by the deadline the pass ends at a load-dependent point and
the run is not reproducible even arm-against-itself. Measured on
`nw04-0.500000` (base, two reps: 10176 vs 10426 LP iterations) and
`neos-4300652-rahue_0_100` (base: 425 vs 456 nodes). Pre-existing, unrelated
to the stall cap -- but it means those instances cannot carry an identity claim.

## Cumulative probe budget is a dead end (from HighsMipSolverData.cpp, runSetup)

A cumulative (never-reset) budget was tried to avoid the mid-eval restart
granting a full second probe pass (eil33 -j1: 5s spent twice = 10s under
restart=0). It must NOT be done: the post-restart probe pass is load-bearing
-- it drives the root complementarity separation to a fixpoint. Skipping it
leaves the LP at a degenerate vertex where root separation grinds all
maxSepaRounds without lifting the bound (eil33 -j2 with parallel probing:
root never converges). The per-setup reset is gated on compl_probe_rearm_:
the eil33 case is a CHANGED rebuild, so its re-arm is preserved.

## Parallel root pass: re-measured 2026-09-22

The 2026-07-17 verdict ("net-neutral-to-loss, bandwidth-bound: xu800-2
serial 13.0 s, k=2 14.4 s, k=4 17.5 s") measured a defect, not bandwidth.
The fan-out sliced only the COLUMN pairs and left every row pair to worker
0; on the xu / interKP / bmilplib families the row pins are the only
refutation source, so the pass was structurally serial plus overhead
(kp500: 266 decisions on worker 0, 0 on the side worker; xu1000: 347 / 0;
pass wall unchanged, `[probe-enter]` trace).

Fixed in three steps (commits 3947ac829a, 024cc31991), each measured:

1. Slice both families round-robin (`ProbePassConfig::row_order`).
2. Workers lose decisions the serial pass finds unless (a) the effort-clock
   gates (tail / futility abort) are off for them -- a worker's LP is
   re-optimised after every drained peer decision, so its futile stretches
   accrue real effort and the gates fired mid-slice (xu1000 k=4 seed 2:
   193 of 349 fixings, tree 372 nodes instead of 100); (b) the per-solve
   iteration cap is scaled by k -- the same re-optimisation pushes the
   open-side solves past the serial cap (open p90 200 vs 42) and a
   limited-out solve returns no bound (238 of 349 with gates off, 349 at
   4x the cap, same wall); (c) the descending fallback is gated on the
   worker's OWN yield, not on "no peer decision seen" -- on air04 the
   fallback supplies 59 of the 69 serial decisions and every worker
   skipped it.
3. Drain cadence (peer decisions applied every 32 evals / only at loop
   entry instead of every eval): slower everywhere, and without mid-pass
   drains the tail timers starve.  Kept per eval.

Result, 4-core dev box under external load (load 5-7; absolute numbers
pessimistic), `-j 4` with the parallel tree on (serial-first root probe, k probe
workers), seeds 1/2, probe seconds serial -> k=2 -> k=4, decisions:

| instance | serial | k=2 | k=4 | decisions serial / k=4 |
|---|---|---|---|---|
| kp500 | 1.00 / 1.00 | 0.80 / 0.78 | 0.55 / 0.47 | 266 / 271 |
| or10x250 | 0.92 / 1.04 | 0.71 / 0.68 | 0.49 / 0.49 | 49 / 49 |
| bmilp410 | 0.59 / 0.74 | 0.80 / 0.82 | 0.44 / 0.50 | 148 / 163-168 |
| xu800 | 2.81 / 2.61 | 2.75 / 2.86 | 2.54 / 2.71 | 274 / 274 |
| xu1000 | 5.26 / 5.24 | 5.23 / 5.44 | 4.85 / 4.95 | 349 / 349 |
| air04 | 2.50 / 2.51 | 2.72 / 2.67 | 2.82 / 2.77 | 69 / 134-136 |

Small-LP families (kp500 3.5k nz, or10x250) scale ~2x on 4 workers with
identical decisions.  The xu LPs (1.8M nz, 1800 rows) are the one place
the old bandwidth story is true: per-LP-eval wall rises 1.4x at k=2 and
2x at k=4 (7.3 -> 10.4 -> 14.4 ms on xu1000) and the pass gains ~5 %.
air04 gains no time but finds twice the decisions (each worker runs the
fallback under its own 5 effort-second budget); tree size within seed
noise.  k=2 is a loss on bmilp410 (the two slices finish out of step).

k=3 (same day): kp500 0.58/0.58, or10x250 0.60/0.58, bmilp410 0.57/0.56,
xu800 2.50/2.64, xu1000 4.63/4.74, air04 2.63/2.67.

### Side workers never touch shared MIP state (issue #125)

Worker 0 runs on the main thread; workers 1..k-1 run on `std::thread`s,
each on a private domain (detached from the pools) and an LP copy in
side-thread mode (`HighsLpRelaxation::setSideThreadMode`).

**The LPs a side worker solves on.**  Its own copy of the main probe LP,
and the pre-sniff copy probePass makes of it (`sniff_lp`).  Nothing else in
probePass or its callees constructs a `HighsLpRelaxation`.  The copy
constructor carries side-thread mode and the proof context (baseline domain
and cutoff): a copy of a side-thread LP is made and solved on that thread.
The pre-sniff copy of a side LP gets its own private profiler.  Binding a
profiler to a Highs object re-initializes it against that object's timer,
so neither the worker's nor the MIP's shared profiler can serve it.

**Rules for a side-thread LP.**
- Dual proofs fold against the pristine baseline.  They skip the clique
  extraction: `extractCliquesFromCut` tightens the live global domain and
  edits the clique table.
- No shared profiler: the `isSubMip`/`setSubMip` block and every
  `solveCall` are skipped.  The profiler's per-thread slots are indexed by
  the scheduler's thread number, which is 0 on every side thread and on the
  main thread.
- No incumbent writes.  The worker's own probe LP never runs the
  fractionality scan.  The pre-sniff copy scans against the baseline and
  buffers its roundable points.

**Deferred shared writes, all workers.**  While the workers run, no LP of
the pass writes shared state, worker 0's included
(`setDeferredSharedWrites`).  The side workers read the clique table
(implications in propagation, substitutions in the pre-sniff's rounding
scan) and `upper_limit` (objective propagation).  An incumbent added
mid-pass would propagate the global domain and re-enter
`complementarityRootProbe`.  So every pass LP:
- buffers its incumbent candidates per worker.  After the decisions are
  applied, the main thread hands them to `addIncumbent` (rounded points) or
  `trySolution` (unbounded-LP points).  If the pass proves that no improving
  solution exists, they are dropped: none can improve the incumbent.
- skips the clique extraction of its proofs.  After the join, the main
  thread runs it on the harvested proofs (the refutation proofs, at most
  256).  The serial pass extracts from every proof as it is built.
  Extraction from the other proofs of a parallel pass is lost.

**What the side workers still read that the main thread could write.**
Nothing, during the pass:
- The clique table, the implications, `upper_limit`, the incumbent and the
  live global domain have no writer while the pass runs: worker 0 defers,
  and the main thread is worker 0.
- The model, options, `integral_cols`, locks, the objective function and
  the symmetries are set up before the pass and constant during it.
- `mipsolver.timer_.read()` reads the run clock, which is only started and
  stopped outside the pass.
- The decision bus is the one deliberate channel (mutex and atomics).

**Guard.**  `ProbeSideThreadScope` marks a side worker's thread for its
lifetime.  `probeSideThreadNote` at the shared-state entry points
(`extractCliquesFromCut`, a bound change on the global domain,
`addIncumbent`, `trySolution`, `complementarityRootProbe`, the shared
profiler) counts every access made on such a thread, and asserts in a
Debug build.  `BEERS_PROBE_TRACE` prints the per-pass count in the
`[probe-par] ... decisions merged` line, together with the side-worker
proofs and the deferred solutions.  It also prints the first accesses by
name.  ctest `beers_bmilplib_410_8_{lplp,miplp}_j4_probe_side_threads_highs_bnb`
require the count to be 0 while the formerly racing paths run.

**History.**  Until 2026-11-27 the side workers' proofs ran the clique
extraction, guarded only by `parallelLockActive()`, which concerns the tree
workers and is false during the root probe.  The pre-sniff copy also lost
side-thread mode, because the copy constructor did not carry it.  It then
behaved as a main-thread LP on the side thread: it extracted cliques,
called `addIncumbent` (with its domain propagation and the nested probe
pass), and wrote the shared profiler.

Under `-r mip-lp` (binary columns) the table was rewritten from several
threads at once.  eilB101_0_100 at `-j 4` died with heap corruption in
`HighsCliqueTable::removeClique`/`addClique`, called from a side worker.
eil has no incumbent at the first root, so its first parallel pass is the
one after a restart: the crash looked restart-specific, but it is not.

Under `-r lp-lp` there is no clique write and no rounding candidate (no
integer columns), but the pre-sniff copies on the side threads did write
the shared profiler.  With the copy constructor's propagation removed, the
guard counts 51 such accesses on bmilplib_410_8 at `-j 4`.

### Why it scales weakly (`[probe-iters]` trace, seed 1)

Not bandwidth on the small LPs: pass wall tracks LP iterations, and the
per-worker iteration load is 0.72x serial at k=2 and 0.41x at k=4 on
kp500 (ideal 0.5 / 0.25).  Two components:

* **Lost cascade.**  The serial pass skips 68 % of the sides on xu800
  (568 solves for 1794 sides) and 52 % on kp500, mostly pairs already
  pinned by the propagation of EARLIER decisions.  A worker in a k-slice
  reaches each pair at 1/k of the serial progress, so fewer decisions
  exist yet, fewer pairs are skipped (50 % on xu800 k=4: 328 solves for
  650 sides, 1312 solves in total vs 568) and the remaining solves run
  on a looser LP.  This is the inherent sequential dependency of probing
  with propagation; the tree has none (nodes are independent), which is
  why the same LPs give the tree 3x.
* **Re-optimisation after drained decisions.**  ~25 % of each worker's
  iterations (kp500 k=2: 6.7-7.7k of 28k) are the first solve after a
  peer decision, ~100 iterations vs ~48 for other solves, and every
  worker pays it.  Batching the drains does not help (measured above):
  the tightening pays back more than the re-optimisation costs.

On xu the LP wall per worker is FLAT at 2.38 s for k=0/2/4 while solves
per worker fall 568 -> 408 -> 328 and iterations rise 5.7k -> 11k ->
11.7k: the per-solve cost (4.2 -> 5.9 -> 7.3 ms at 10-35 iterations per
solve) is the O(nnz) primal/dual recomputation on the 1.8M-nz matrix,
which IS bandwidth-sensitive under concurrent workers, times a solve
count that only halves.  Both effects together give ~1.05x.

Still opt-in (default 0).  Decisions are identical or a superset on every
run, so default-on at `-j >= 2` is a 434-sweep away, not a correctness
question; the wall gain is bounded by the probe's share of the solve,
which is largest exactly on the xu class where it does not scale.

## Mid-search probe passes: instance-dependent sign (from HighsMipSolverData.cpp, bilevel_root_probing bitmask)

(Bits 3/4 removed 2026-09-29 together with the background side-probe; see
`solver_options.md`, "Removed options".)

Mid-search passes (bit 3) are opt-in: their cutoff-valid decisions reshape
the tree with instance-dependent sign (interdiction40-7 bound 48->58 at 60s,
interdiction40-9 48->35, both reproducible).

## Leverage-promoted branching candidates (from HighsMipSolverData.cpp, complementarityRootProbe / HighsComplementarityBranching.cpp, complBranchPromote)

**The gap.** `HighsSearch::complementarityBranch` only considers pairs the
node LP *violates* (`pairval.violation <= feastol` -> `continue`). On a KKT
model the highest-leverage dichotomy is routinely one the LP *satisfies*: its
dual sits at 0 in the LP optimum, so the pair scores zero violation, yet
pinning that dual's upper bound to 0 is exactly what unlocks the stationarity
FBBT cascade.

**mushroom-best_50_50 / _0_100** (bilevel feature selection, 8124 `error_i` in
the leader objective, the follower owning 4230 of them at LL cost -1, optimum
4230.000005) is the extreme case. The KKT chain is three
single-infinite-contribution FBBT steps on stationarity equalities:

```
R(total_error)     : -lam_8579 + mu_lb(tot) - mu_ub(tot)              =  0
R(total_error_pos) : -lam_8577 + lam_8579 + mu_lb(pos) - mu_ub(pos)   =  0
R(error_j)         :  lam_8577 + mu_lb(e_j) - mu_ub(e_j)              = -1
```

`mu_ub(tot)=0 => lam_8579>=0 => lam_8577>=0 => mu_ub(e_j)>=1 > 0`, and the
[prop-r2] rule then pins `error_j = 1` for all 3305 pos-side errors (the neg
analogue gives the other 925; 3305+925 = 4230). Both cascades are *healthy* on
tip -- the INFINITY-REMOVAL MARK in `HighsDomain::updateActivityLbChange` is
what made them fire; `BEERS_COMPL_PROP_VERBOSE` shows `calls=3 changes=925` and
`calls=7 changes=5159` inside the probe's own domain.

What was missing was the *branch*. At depth 0 the two aggregate pairs measure
`primal=3916 dual=0 viol=0` and `primal=4208 dual=0 viol=0` -- filtered out --
while the solver branched on `error_j` pairs of residual 1, one per node, for
815 consecutive depths. Forcing the two aggregate pairs collapses the tree from
**2231 nodes to 5**.

**The fix.** `probePass` already evaluates BOTH sides of every pair (that is
how `improving_lb` is built), so the two-sided value `min(zA, zB)` is free.
`complementarityRootProbe` keeps the pairs whose `min(zA, zB)` reaches
`complrootlpobj + BEERS_BRANCH_LEVERAGE_FRAC * root_gap` (default 0.3), best
first, capped at `bilevel_leverage_branching` (default 8), in
`compl_leverage_pairs_`. `selectBranchingCandidate` branches on the first one
still open in the node.

**Why min and not the one-sided degradation.** The first implementation ranked
by `compl_force0_degradation_` (the dual-zero child's LP jump). On mushroom
that promotes the *wrong* pairs: 4230 of the `error_j` pairs report a 4208
dual-side jump while their sibling child stays at the root value, so the branch
guarantees nothing and the tree stayed at 2233 nodes. With `min(zA, zB)`
exactly **1** pair is promoted (min-z 3305) and the tree is 5 nodes.

**Safety.** Priority only, never correctness: a complementarity pair is a valid
dichotomy whether or not the LP violates it, both children are still required
to strictly tighten the local domain (the same guard the violated loop
applies), and the promotion only ever *reorders* a decision the ordinary loop
already made (`best_lam == -1` -> skip), so a node with no violated pair still
falls through to the all-fixed prune. Each promoted pair is rejected in both of
its own children, so at most 8 (`kLeverageMax`) promoted branchings occur per root-to-leaf
path. `compl_leverage_pairs_` holds indices into the current epoch's pair list
and is cleared in `runSetup` (a restart remaps them).

**Measured** (`-t 300 -j 1`, tip bb78631e6, idle box):

| instance | base | leverage |
|---|---|---|
| mushroom-best_50_50 | 2231 nodes, 31.3s (B&B 15.3s) | 5 nodes, 16.4s (B&B 0.54s) |
| mushroom-best_0_100 | 2231 nodes, 30.4s (B&B 15.3s) | 5 nodes, 15.8s (B&B 0.70s) |

Objective 4230.00001268 in every arm. The residual on both is now the
complementarity probe itself (13.9s of the 16.4s) -- a separate front.
CPLEX/sos1_kkt solves these in 1.6s / 2.2s.

**60-instance curated control** (`levctl-60`, synchronized 2-arm, `-t 300 -j 1
--jobs 2`): soundness clean, **0 objective mismatches** against
`rootdefault-300`, 47 solved in both arms, **0 gained / 0 lost**, geomean time
+0.9%, geomean nodes +2.0%. Only 9 of 60 instances change node count at all;
the +2.0% is carried by two sub-second cases (`xuLarge600-10` 11->27 nodes at an
unchanged 5.9s, `general30-30-30-20-20-4` 168->219 at 0.1s) against wins on
`neos-2978193-inde_50_50` (4912->4450, 90.4->83.4s) and two other general30
variants.

**Do not confuse this with the FBBT fix that preceded it.** The INFINITY-REMOVAL
MARK in `HighsDomain::updateActivityLbChange` (in since 2026-09-06) is what
makes the cascade fire at all: switching it off (a switch since removed) on
the same binary took mushroom-best_50_50 from 5 nodes/16.4s to a **300s TIMEOUT
at 47793 nodes**. Project notes predating that fix describe mushroom as timing
out -- they are stale.

## Where a probe pass's time goes (2026-09-11 pass, `BEERS_PROBE_TRACE`)

Every pass measured is 98-100 % forced-LP solves; propagation, changeBound,
backtrack+flush and decision cascades are together <= 2 % (the pre-2026-07
53 % non-LP share is gone).  So the only levers left are (a) how many LP
solves a pass makes and (b) what each one costs.  `-t 120 -j 1`, idle box:

| instance | probe / total | LP solves | it/solve | refuted it/solve | open it/solve | dead tail |
|---|---|---|---|---|---|---|
| mushroom-best_50_50 | 13.5 / 15.9 s | 640 | 67 | (0 refuted) | 67 (p99 356, max 1000) | **100 %** (1 decision at eval 2) |
| nw04-0.100000 | 31.4 s (run times out) | 343 | 108 | 66 | 108 (p99 1000) | **82 %** (4 decisions by eval 46) |
| nursesched-sprint02 | 11.5 / 92.7 s | 930 | 45 | 40 | 46 (p99 1000) | 51 % |
| xuLarge1000-1 | 9.9 / 19.8 s | 640 | 64 | 47 | 86 | 0 % |
| xuLarge800-2 | 5.1 / 11.8 s | 560 | 49 | 29 | 67 | 0 % |
| interKP-500-100-4-3 | 1.5 / 8.6 s | 759 | 75 | 35 | 97 | 0 % |
| bmilplib_410_8 | 1.4 / 2.2 s | 617 | 16 | 10 | 18 | 0 % |
| co-100_0_100 | 100 / 120 s | 51 | 899 | -- | 1000 (every solve caps out) | 1 % |

"Dead tail" = LP wall spent after the pass's last decision.  Three distinct
pathologies, each with a distinct lever:

1. **Dead tail** (mushroom, nw04, half of nursesched).  The yield-stall
   counts MISSES and is blind to their cost; 160 misses per side is 2 s on
   nursesched and 29 s on nw04.  Lever: the tail abort -- abort once the
   effort since the last decision exceeds `max(kProbeTailMin, kProbeTailFrac x
   effort spent up to that decision)`, in the futility gate's deterministic
   effort units (now the constants `kProbeTailMin` = 2 and `kProbeTailFrac` =
   1.0).  A minimum of 2 and a fraction of 1 fires on
   exactly the two dead-tail instances of the 7-set and is bit-identical
   (same solves, same iterations) on the other five:

   | instance | base | tail (2, 1.0) | tail (2, 0.5) |
   |---|---|---|---|
   | mushroom-best_50_50 | probe 17.3 s, total 21.2 s, 5 nodes | **probe 2.0 s, total 4.9 s, 5 nodes**, leverage pair kept | probe 2.7 s, 5 nodes |
   | nw04-0.100000 | 343 solves, 37066 it | 258 solves, 31866 it, same dual bound | 148 solves, 26067 it, same dual bound |
   | nursesched-sprint02 | 933 fixings, 1096 nodes, 92.7 s Optimal | identical | **844 fixings** (the documented cliff), 94.3 s |

   A tail fraction of 0.5 reproduces the nursesched cliff the stall-cap sweep found,
   so 1.0 is the tested setting.  (Loaded-box walls above; the solve/iteration
   columns are deterministic.)

   Regression sweep, 16 further instances with probe passes (`-t 120 -j 1`,
   base vs a tail minimum of 2 and fraction 1): the abort fires on ONE of them (eil33-2_0_100:
   467 -> 445 solves, same 2257 fixings, same 51 nodes, Optimal both) and
   every other instance has identical solves, iterations and fixings.
   Across all 23 instances measured it never removed a fixing.

2. **Cap-out grinding** (co-100_0_100: 26k rows, 3.0M nz).  Every forced
   solve hits the 1000-iteration cap, ~2 s each, returns `kError` -> z=-inf,
   and the pass burns 100 s of a 120 s run while all 50 of its decisions
   come from propagation.  Lever: the cap-out pause -- after k consecutive
   cap-outs that together burnt at least 2 effort-seconds, PAUSE the LP for
   8 evals (propagation-only); a retry that caps again doubles the pause, a
   converging retry resets it.  Sound (the LP only supplies bounds).  A
   companion parameter set the per-solve iteration cap of every probe LP
   (serial, parallel workers, background copy; 1000 at the time).  All three
   are constants now: `kProbeCapout` = 3, `kProbeCapoutSecs` = 2 and
   `kProbeIterLimit` = 200 (see below).

   Measured on co-100 at `-t 120`: base pass 100.6 s, 101 evals, 50 fixings,
   0 tree nodes; the pause with k = 3 fires at eval 15, the pass then scans
   all 46512 evals propagation-only in 34 s and finds **17959 fixings**.  The
   LP was not merely wasting time there -- it was preventing the pass from
   reaching the pairs propagation alone decides.  (The instance still times
   out: its node LPs are the residual.  Of the 34 s, 16 s is propagation and
   14 s is backtracking the per-eval cascades -- the price of
   per-eval propagation on a model where every force cascades.)  A first cut
   also required "no LP bound anywhere in the pass" before disarming, which
   co-100's 0-iteration no-op sides defeated; consecutive cap-outs plus the
   2-second effort floor is the rule.

   **Unresolved: nw04-0.100000 refutes every form tried.**  Its first 8
   pairs in value order all cap out (0.9 s each -- the cap-outs are NOT cheap
   there either, so the effort floor does not separate it from
   co-100), and its 4 LP refutations come from the pairs immediately after
   them.  A permanent switch-off loses all 4; the exponential-backoff pause
   (8, 16, 32, ... evals, reset by a converging retry) still loses all 4
   because every retry lands on another capping pair and the refuting pairs
   fall inside the pauses; nursesched, mushroom and the rest of the 7-set
   are untouched by the thresholded version.  nw04's dual bound is the same
   with or without those fixings (the stall-cap table above already
   showed that), so the loss is measured-harmless on this instance, but a
   trigger that skips exactly the informative pairs of one instance is not
   a default.  A pause keyed on the *pass* budget (only when capping solves
   have burnt a large share of it) or a retry from the base basis instead
   of the capped mid-iteration basis are the next things to try.

   Implementation trap: while paused, an eval must still flush the LP if it
   holds un-flushed state (the last capped eval's force, or a decision).  The
   first cut cleared the change lists unconditionally, so every retry solved
   a wrongly restricted LP; `lp_dirty` guards the skip now, and an
   adapt-aborted side (no flush of its own) leaves dirty lists in place for
   the next flush rather than dropping them.

   Review pass (2026-09-11, `/code-review high`): besides the two traps
   above it found that `kOptimal` from `resolveLp` can describe a REPAIRED
   point (clamped/rounded `col_value`, raw `objective`), so a witness is
   harvested only when the raw solve's own infeasibility measures are within
   tolerance; that a non-exact witness with `base_lb = -inf` must not seed a
   zero-degradation pseudocost; that the per-solve iteration cap has to reach the
   background LP copy too; and that the row loop's tail window must be its
   own (datum = effort at its entry), not the column loop's total.

3. **Walk-back solves** (all instances, 16-44 % of LP solves).  For a pair
   with one member already at its bound in the base optimum, that side's
   forced LP is a no-op -- it re-derives the base optimum after the sibling
   side's solve walked away from it -- yet costs 5-77 iterations.  Lever:
   the base-optimum witness -- keep the base optimum as a primal witness; a side
   it satisfies has `z == base objective` exactly (feasible for the forced LP
   + the forced LP is a restriction), so the skip is decision- AND
   z-lossless.  Two subtleties the first cut got wrong: evalSide's
   propagation includes the complementarity rules, which are NOT implied by
   the LP relaxation, so (i) the witness must also satisfy every bound the
   eval's propagation derived (else the LP could still refute the side) and
   (ii) a solution harvested from a propagated eval is only an upper bound on
   the new base optimum (`wit_exact` tracks this; non-exact hits report the
   last provable base bound, since z feeds `improving_lb`).  The unsound
   first cut took mushroom from 5 to 1257 nodes; the fixed one keeps 5.

   Measured (fixed version): solves -42..-50 %, but LP iterations only
   -0.7..-13 % -- the skipped solves were the cheap ones, and the remaining
   solves chain from farther vertices.  Probe wall -8..-17 % on
   xuLarge800-2 / xuLarge1000-1 / bmilplib_410_8 / interKP; identical
   decisions everywhere.  It is NOT path-neutral: refuting solves start from
   different bases, so the harvested dual proofs differ (nursesched: 118
   proofs -> 31 vs 26 global tightenings) and the tree path moves
   (nursesched 1096 -> 1326 nodes, 92.7 s -> timeout at 120 s in a single
   run).  One instance, one seed -- inside the documented noise floor -- but
   it means the witness needs the 434-instance benchmark before it can be
   default-on, whereas the tail abort does not perturb anything it does not
   fire on.

Not levers: iteration caps below 1000 for the "open" solves (refuted solves
cross as late as 624 iterations on nursesched, 377 on interKP -- a cap that
saves the p99=1000 open solves loses refutations), and the LP fixed cost per
solve (rebuild / computeDual / bound-change API) -- at 45-108 iterations per
solve the pivots dominate.

## Yield curves and scan order (2026-09-14, `[probe-yield]`)

`[probe-yield]` (under `BEERS_PROBE_TRACE`) records one point per decision:
evals, deterministic effort and LP wall so far.  Over 20 instances that run
a pass (`-t 120 -j 1`, this machine) the curves split into two populations:

| shape | instances | 50 % of fixings in by | dead tail |
|---|---|---|---|
| back-loaded | xuLarge800-4 / 1000-1 / 600-10 / 800-2, bmilplib_410_8, interKP, eil33 | 76-97 % of the effort | 0-1 % |
| front-loaded | nursesched (12 %), nw04-0.1 (35 %), neos-3024952-loue (0 %), mushroom (0 %) | | 58-100 % |

In the default largest-|value|-first order the refuting pairs of the whole
xu / bmilplib / interKP group come LAST: nothing is in hand at 25 % of the
effort.  That is why truncating those passes hurt (interKP, stall-cap
notes above) -- the remedy there is to move the yield forward, not to cut
the pass; the tail abort is the remedy for the other population.

### Scan-order experiment (10 probe-heavy instances)

0 = default (largest |value| first), 1 = smallest first, 2 = root reduced-cost
score first, 3 = interleaved from both ends.  Fixings / probe LP iterations:

| instance | 0 (default) | 1 (ascending) | 2 (redcost) | 3 (interleave) |
|---|---|---|---|---|
| xuLarge1000-1 | 349 / 41204 | 349 / **7510** | = default | 349 / 36039 |
| xuLarge800-2 | 274 / 27245 | 274 / **5078** | = default | 274 / 23135 |
| xuLarge600-10 | 211 / 17577 | 211 / **3465** | = default | 211 / 14800 |
| xuLarge800-4 | 47 / 18436 | **299** / 3654 | = default | 299 / 23783 |
| bmilplib_410_8 | 170 / 9649 | 148 / 4953 | = default | 148 / 8200 |
| interKP-500-100-4-3 | 270 / 56910 | 268 / 51161 | = default | 269 / 52225 |
| eil33-2_0_100 | 2256 / 7751 | **0** / 0 | 2257 / 11015 | 2257 / 11527 |
| nursesched-sprint02 | 933 / 41764 | **0** / 34734 | 1278 / 54183 | 844 / 39618 |
| neos-2978193-inde | 5259 / 15570 | 7896 / 13616 | **0** / 5049 (timeout) | 7230 / 40132 |
| general20-30-20-20-20-1 | 31 / 1953 | 27 / 1691 | 32 / 2041 | 35 / 1922 |

* **Ascending order is a 5-6x LP-iteration win on the entire xu family at
  identical fixings** (probe wall roughly halved, xuLarge800-4 also finds
  6x the fixings): small-value pairs refute in a few pivots and their
  decisions cascade early.
* **Ascending order collapses to zero fixings on eil33 and nursesched.**
  eil33 shows the mechanism exactly: 180 solves, 0 iterations in total --
  the small-value pairs are no-ops at the base optimum, every no-op counts
  as a miss, and the per-side stall (`kStallMax` 160) aborts both sides
  before the productive pairs.  This is what the historical choice of the
  descending order protected against (eil33 was its motivating case).
* The reduced-cost score ties to zero on basic columns, so it degenerates to
  the default order on the xu group, and it collapses neos-2978193 (0
  fixings, timeout).  Interleaving never collapses anywhere but keeps most
  of the default order's cost on xu.

### Not counting witness-skipped sides as misses

With the base-optimum witness on, a no-op side is a witness hit; not
counting such hits as misses stops it from feeding the stall counters.
Ascending order + witness + no miss count restores eil33 (2256 fixings, 87 solves, probe 1.53 -> 0.86 s)
but not nursesched (8 fixings: its refuting pairs are the LARGE-value ones,
and 160 genuine LP misses still arrive first), and it gives back most of
the xu iteration win (xuLarge1000-1 7510 -> 31599, xuLarge800-2 5078 ->
20308): with the no-op walk-back solves skipped, each real solve chains from
the previous real optimum instead of the base, and on ascending order the
walk-back to base is the cheaper warm start.  (Consistent with, not
contradicting, the frozen-base finding above: that measured far solves in
descending order.)

### Fixings versus tree effort, what the data says so far

nursesched under the six configurations: 933 fixings -> 1096 nodes / 74 s,
0 -> 31 nodes / 10 s, 8 -> 257 / 29 s, 1278 -> 28 / 19 s, 844 -> 1535 / 90 s.
No monotone relation -- this tree sits in the documented noise floor, so the
data neither shows fixings helping nor hurting there.  On the xu group the
fixing set is identical across orders and so is the tree (100 / 151 / 25
nodes), i.e. the order only changes the price.  On neos-2978193 losing the
fixings (order 2) turns a 47 s solve into a timeout, and on xuLarge800-4
the extra 252 fixings do nothing to a 1-node tree.  The value of a fixing is
instance-shaped; the truncated-tree experiment (rerun the tree with the
pass cut at points along the yield curve) remains the way to measure it.

**No single order dominates.**  The robust candidate to test next is a
two-phase scan: ascending with witness hits not counted as misses until the stall would
fire with no decision, then the descending remainder; measure on the
41-instance probe population with fixings, iterations and yield curves.

### Adaptive and hybrid orders (modes 4-6, 2026-09-14): all measured negative

| instance | 0 default | 1 ascending | 4 two-cursor | 5 asc + no-op rule + fallback | 6 asc non-trivial first |
|---|---|---|---|---|---|
| xuLarge1000-1 | 349 / 41204 | 349 / **7510** | 349 / 38965 | 349 / 32770 | 349 / 32487 |
| xuLarge800-2 | 274 / 27245 | 274 / **5078** | 274 / 26386 | 274 / 19663 | 274 / 18976 |
| xuLarge600-10 | 211 / 17577 | 211 / **3465** | 211 / 17025 | 211 / 13593 | 211 / 13541 |
| eil33-2 | 2256 / 7751 | 0 / 0 | 2257 / 21527 | 2256 / 7928 (6842 solves) | 2256 / 7324 |
| nursesched | 933 / 41764 | 0 / 34734 | 933 / 49352 | 1943 / 148889 | 0 / 37166 |
| neos-2978193 | 5259 / 15570 | 7896 / 13616 | 6212 / 46381 | 7912 / 26702 | 5967 / 48902 |

(fixings / probe LP iterations)

* **Mode 4** (two cursors from both ends, pick by recent decisions per
  iteration): drifts to the expensive large end everywhere.  The yield is
  not at the small end but in the MIDDLE of the value range; the smallest
  pairs are no-ops that earn the low cursor no score.
* **Mode 5** (ascending, 0-iteration solves not counted as misses,
  descending fallback if the ascending phase decided nothing): restores
  eil33 but removes the stall's natural exit, so the scan runs on into the
  expensive region (xu 4x more iterations than mode 1; nursesched 3.5x the
  default after the fallback).
* **Mode 6** (ascending over pairs with at least one non-trivial side at
  the root optimum, trivial pairs last): restores eil33 at a cheaper pass
  than the default (1.08 vs 1.53 s), still 0 fixings on nursesched, and
  loses most of the xu win.

**What the xu win actually is.**  Modes 1 and 6 scan the SAME 560 pairs and
find the SAME 274 fixings on xuLarge800-2; mode 1 needs 5078 pivots, mode 6
18976, the default 27245.  The difference is warm-start locality only: in
mode 1 the no-op pairs interleaved with the real ones re-anchor the LP at
the base optimum for free, so every real solve starts from the base and
moves a small distance; remove the no-ops (mode 6) or skip their solves
(base-optimum witness, mode 1w: 20308) and each real solve chains from the previous
forced vertex instead.  So the lever is "ascending order + re-anchoring at
the base between pairs", which is the frozen-base rewind that measured as a
LOSS in 2026-07 -- measured then in DESCENDING order, where every solve is a
far move.  Untested and the most promising next step: ascending order with
an explicit base re-solve between pairs, or the anchor-restore machinery
revived under ascending order.  nursesched is the counterexample to keep in
the set: its refuting pairs are the large-value ones and no ascending
variant reaches them before the stall.

### What the ascending win really is, and modes 7 / 8 (2026-09-14)

On xuLarge800-2 the COLUMN loop decides nothing in either order: it stalls
after 80 pairs (stall limit 80) with zero decisions, and all 274 fixings
are ROW pins found by the row loop afterwards (first decision at eval 162 =
the first row pair, in both orders).  The "5x" is that the 80 wasted column
pairs are cheap no-ops in ascending order (~0 pivots) instead of the 80
most expensive pairs in descending order (22k pivots).  The whole xu group
behaves this way, and it is why every hybrid that re-scanned the column
pairs descending (modes 4-6, the first cut of mode 7) gave the win back.

* **Mode 7**: ascending column loop, then the row loop, then -- only if the
  pass as a whole decided fewer than a fallback fraction
  (0.02, now `kFallbackFrac`) of the column pairs it evaluated -- the unscanned column
  remainder in descending order with fresh stall counters.
* **Mode 8**: default order, row loop FIRST.

| instance | 0 default | 7 | 8 |
|---|---|---|---|
| xuLarge1000-1 | 349 / 41204 | 349 / **7510** | 369 / 17978 |
| xuLarge800-2 | 274 / 27245 | 274 / **5078** | 285 / 14868 |
| xuLarge600-10 | 211 / 17577 | 211 / **3465** | 252 / 10337 |
| xuLarge800-4 | 47 / 18436 | **299** / 3654 | 334 / 5000 |
| bmilplib_410_8 | 170 / 9649 | 148 / 4953 | 300 / 4139 |
| interKP-500-100-4-3 | 270 / 56910 | 268 / 51161 | 268 / 49285, tree **timeout** (85682 nodes vs 9788) |
| eil33-2 | 2256 / 7751 | 2256 / 7470 (fallback) | 2256 / 7751 |
| nursesched | 933 / 41764 | **1943 / 143256** (fallback) | 933 / 41795 |
| neos-2978193-inde | 5259 / 15570 | 7896 / 13616 | 5259 / 15570 |

(fixings / probe LP iterations)

Mode 7 keeps the full ascending win on every xu instance, bmilplib,
interKP and neos-2978193, repairs eil33 at the default's cost (the
ascending phase is 90 free no-op pairs), and has one regression: on
nursesched the fallback's descending scan finds 2x the fixings but keeps
finding them, so it runs 3.5x the default's LP iterations (probe 10 -> 39 s,
total 74 -> 81 s, tree 1096 -> 776 nodes).  Mode 8 finds more fixings on xu
at 2-3x mode 7's cost and its different fixing SET sent interKP's tree from
9788 nodes to a 120 s timeout -- single seed, but disqualifying as a
default candidate.

**Candidate configuration: scan mode 7 with the tail abort at
minimum 2, fraction 1.**  Base-vs-candidate over all 23 instances with a
probe pass follows below.

### The candidate configuration (2026-09-14): scan mode 12 with the tail abort

Mode 12 = (a) pre-sniff the top 4 pairs (now `kPresniffLen`) of the default
order on a PRIVATE copy of the probe LP with per-eval propagation forced
(keeps the leverage pairs evaluated -- their two-sided value needs the
cascade, which the adaptive per-eval propagation switches off after 50 evals -- without
touching the main LP's warm-start state: mode 9's sniff on the main LP cost
xuLarge800-2 16.7k pivots instead of 5.6k, and restoring the basis (mode
11) did not recover it), then (b) the ascending column scan, (c) the row
loop, (d) a descending rescan of the unscanned column pairs only if (b)+(c)
decided fewer than 0.02 (`kFallbackFrac`) of the column pairs evaluated,
bounded by `max(5 effort-secs, 1.0 x effort spent before it)`
(`kFallbackMinSecs`, `kFallbackEffortFrac`) -- unbounded, the
fallback on nursesched found 1943 fixings at 3x the default's pivots and
+20 % total wall; bounded it finds 845 and the run is 28 % faster than the
default.  Plus the tail abort.

Base vs candidate, all 23 instances with a probe pass, same pinned binary,
`-t 120 -j 1`, this machine, sequential, single run each:

```
instance                   st            total b/c     probe b/c     nodes b/c     fix b/c      LPit b/c fb tl primal-match
2AP05-1                    Opt/Opt    1.89/   1.87   0.00/  0.00  21937/ 21937     0/    0    239/   239  0  0 yes
bab2_0_100                 Opt/Opt   31.65/  30.59   0.00/  0.00      1/     1     0/    0      0/     0  0  0 yes
bmilplib_410_8             Opt/Opt    2.74/   1.53   1.59/  0.82      2/     5   170/  148   9649/  5237  0  0 yes
cmflsp50-24-8-8_0_100      Tim/Tim  120.05/ 120.01  10.54/ 14.87    360/   363     0/    2  27282/ 45778  2  1 NO 54825895.4869|55342575.6726
co-100_0_100               Tim/Tim  120.09/ 123.26 108.77/  9.62      0/     5    65/    9  60696/  9501  1  2 yes
eil33-2_0_100              Opt/Opt    4.36/   4.72   1.60/  1.88     51/    51  2257/ 2259  13875/ 16884  2  1 yes
general20-30-20-20-20-1    Opt/Opt    0.06/   0.06   0.02/  0.02    108/   108    31/   33   1953/  1792  0  0 yes
interKP-500-100-4-3        Opt/Opt    9.40/   8.95   1.49/  1.34   9788/  9792   270/  268  56910/ 51962  0  0 yes
interdiction55-10          Opt/Opt    0.01/   0.01   0.00/  0.00      1/     1     0/    0      0/     0  0  0 yes
mushroom-best_50_50        Opt/Opt   14.83/   4.24  12.46/  1.83      5/     5     1/    1  43142/  8094  1  2 yes
neos-2978193-inde_50_50    Opt/Opt   49.39/  53.16  10.79/ 13.55   4450/  4759  5259/ 7896  15570/ 18270  0  0 yes
neos-3024952-loue_0_100    Tim/Tim  120.00/ 120.00   1.32/  1.64  10149/  9810    63/   63  15935/ 16631  1  0 yes
neos-4722843-widden_0_100  Tim/Tim  120.01/ 120.02  13.21/  7.47    450/   442     0/   30   5597/  4822  1  1 NO 11862.218378|2196.01321225
neos-5188808-nattai_0_100  Tim/Tim  120.02/ 120.01   2.55/  3.40   2797/  3682     0/    0   1586/  1890  1  0 yes
nursesched-sprint02_0_100  Opt/Opt   74.62/  53.84  10.62/  3.52   1096/   889   933/  845  41764/ 15987  1  1 yes
nw04-0.100000              Tim/Tim  120.00/ 120.24  30.18/  4.13    985/  1072     4/    0  37066/ 14298  1  0 NO 34478|28474
nw04-0.500000              Tim/Tim  129.43/ 134.74  17.21/ 10.89      4/     6     0/    0  15433/ 12151  1  0 yes
sorrell3_0_100             Opt/Opt    2.29/   1.65   0.00/  0.00      1/     1     0/    0      0/     0  0  0 yes
weish10.dat-100            Opt/Opt    0.02/   0.02   0.01/  0.01      1/     1    23/   23    506/   464  0  0 yes
xuLarge1000-1              Opt/Opt   22.51/  16.51  11.53/  5.32    100/   100   349/  349  41204/  8086  0  0 yes
xuLarge600-10              Opt/Opt    7.69/   3.86   4.58/  1.74     25/    12   263/  219  25368/  5336  0  0 yes
xuLarge800-2               Opt/Opt   11.23/  10.14   4.83/  2.63    151/   151   274/  274  27245/  5632  0  0 yes
xuLarge800-4               Opt/Opt    9.55/   6.10   7.09/  3.41      1/     2    47/  299  18436/  4278  0  0 yes

geomean total-time ratio cand/base over 13 solved-by-both (>0.5s): 0.736
geomean probe-time ratio over 17 instances with probe>0.5s: 0.521
```

* **Geomean total time 0.736** over the 13 instances both arms solve (and
  take > 0.5 s); geomean probe time 0.521 over the 17 with a pass > 0.5 s.
* Every solved instance stays solved with the same objective; no solved
  instance is lost.  Wins: mushroom 3.5x, xuLarge600-10 2.0x, bmilplib 1.8x,
  xuLarge800-4 1.6x, nursesched 1.4x, xuLarge1000-1 1.4x, sorrell 1.4x,
  xuLarge800-2 1.1x, interKP 1.05x.
* Regressions among the solved: neos-2978193-inde +8 % (7896 fixings vs
  5259, probe +2.8 s, tree +7 % nodes) and eil33-2 +8 % (+0.36 s: the
  ascending phase plus fallback costs 3k more pivots than the default's
  direct scan).
* The time-limited instances are noise-floor territory (different fixing
  sets, different incumbents): co-100's probe drops from 109 s to 9.6 s and
  the tree finally runs (0 -> 5 nodes) but still times out; nw04-0.1 loses
  its 4 harmless fixings and 26 s of probe; widden finds a much better
  incumbent (2196 vs 11862), cmflsp a slightly worse one.

This is a same-machine, single-seed, 23-instance result.  Before the
default changes it needs the curated 434-set run (`--arm` synchronized,
pinned binaries) and, for the tree effects, the seed/instance aggregation
the noise-floor notes demand.

### Second wave (2026-09-14/15): propagation sweep, per-base reduced-cost fixing, sibling witness

Three options on top of the mode-12 candidate, all off at the time:

* Propagation sweep (option 1) -- classic probing first: propagate both sides of
  every column and row pair with no LP, largest values first, harvesting
  the free refutations and cascades before any LP work.  Bounded three
  ways, all deterministic: an evaluation cap (50000), a yield stall (1000
  evals without a decision) and a work budget (5e8 units of
  `HighsDomain::getPropWork`, a new meter counting rows propagated, matrix
  entries touched by activity updates and pairs scanned by the
  complementarity propagator; 70-240 M units/s on this machine).  A
  wall-clock cap was tried first and withdrawn: it made the sweep's
  decision set load-dependent.  (The three bounds are constants now:
  `kPropsweepEvals` = 50000, `kPropsweepStall` = 400, `kPropsweepWork` = 5e8.)
* Per-base reduced-cost fixing (option 2) -- reduced-cost fixing from the duals of every new
  base optimum (the decided side's own genuine optimum, or side A's
  stash), column and row pairs.  nursesched alone: 1022 fixings with 3 LP
  refutations.
* Sibling witness (option 3) -- side A's optimum witnesses side B of the same
  pair; B's LP is skipped.  **REMOVED 2026-09-16**: the `sib` column below
  is 0 on every row of this table -- the witness never hit once, here or on
  the 91-instance probe-heavy population.  Its condition (A's optimum
  already satisfies B's force *and* B's propagated bounds) is subsumed by
  the base-optimum witness that runs immediately after it.

Base = default, cand = mode 12 + tail abort, +1+2 = cand + sweep + redcost,
+3 adds the sibling witness.  23 instances, same binary, `-t 120 -j 1`:

```
instance                   st            total b/c     probe b/c     nodes b/c     fix b/c      LPit b/c     sw/rc/sib primal-match
bmilplib_410_8             Opt/Opt    1.53/   1.37   0.82/  0.73      5/     5   148/  148   5237/  5237     0/   0/  0 yes
cmflsp50-24-8-8_0_100      Tim/Tim  120.01/ 120.01  14.87/  5.24    363/   507     2/    5  45778/ 17906     3/   0/  0 NO 55342575.6726|55210893.4475
co-100_0_100               Tim/Tim  123.26/ 135.59   9.62/  8.00      5/     5     9/ 4976   9501/  6000  4976/   0/  0 yes
eil33-2_0_100              Opt/Opt    4.72/   4.94   1.88/  2.19     51/    51  2259/ 2260  16884/ 17887  2190/   8/  0 yes
interKP-500-100-4-3        Opt/Opt    8.95/   8.09   1.34/  1.29   9792/  9792   268/  268  51962/ 51948     0/   0/  0 yes
mushroom-best_50_50        Opt/Opt    4.24/   5.01   1.83/  2.49      5/     5     1/    1   8094/  8094     1/   0/  0 yes
neos-2978193-inde_50_50    Opt/Opt   53.16/  38.75  13.55/  1.88   4759/  4857  7896/ 5779  18270/  6934  5779/   0/  0 yes
neos-3024952-loue_0_100    Tim/Tim  120.00/ 120.01   1.64/  1.69   9810/ 10425    63/   63  16631/ 18178    63/   0/  0 yes
neos-4722843-widden_0_100  Tim/Tim  120.02/ 120.01   7.47/ 10.06    442/   460    30/  162   4822/  5002   162/   0/  0 NO 2196.01321225|3030.93305551
neos-5188808-nattai_0_100  Tim/Tim  120.01/ 120.00   3.40/  3.18   3682/  3840     0/    0   1890/  1890     0/   0/  0 yes
nursesched-sprint02_0_100  Opt/Opt   53.84/  11.74   3.52/  2.90    889/   149   845/ 1014  15987/ 10542   823/ 188/  0 yes
nw04-0.100000              Tim/Tim  120.24/ 120.31   4.13/ 10.07   1072/  1060     0/    0  14298/ 14298     0/   0/  0 yes
nw04-0.500000              Tim/Tim  134.74/ 121.32  10.89/ 17.07      6/     4     0/    0  12151/ 12151     0/   0/  0 yes
xuLarge1000-1              Opt/Opt   16.51/  15.74   5.32/  5.87    100/   100   349/  349   8086/  8086     0/   0/  0 yes
xuLarge600-10              Opt/Opt    3.86/   3.87   1.74/  1.93     12/    32   219/  228   5336/  5314     0/   0/  0 yes
xuLarge800-2               Opt/Opt   10.14/   9.56   2.63/  2.95    151/   151   274/  274   5632/  5632     0/   0/  0 yes
xuLarge800-4               Opt/Opt    6.10/   5.77   3.41/  3.34      2/     2   299/  299   4278/  4278     0/   0/  0 yes

geomean total-time ratio cand/base over 13 solved-by-both (>0.5s): 0.845
geomean probe-time ratio over 17 instances with probe>0.5s: 0.932
```

* **Options 1+2: geomean total 0.845 of the candidate, 0.622 of the
  default; probe 0.932 / 0.486.**  nursesched 53.8 -> 11.7 s (823 sweep
  fixings + 188 reduced-cost fixings, 149 nodes), neos-2978193 53.2 ->
  38.8 s (all 5779 fixings from the sweep, probe LP pivots 18k -> 7k).
  On the xu family, bmilplib and interKP both options are inert (no
  propagation refutations, basic duals) and cost 0.1-0.5 s of sweep.
  Regressions among the solved: mushroom +0.8 s, eil33 +0.2 s -- the sweep
  itself.  On the time-limited instances the sweep finds 4976 fixings on
  co-100 in 3.5 s and 162 on widden in 2.7 s; nw04-0.1 pays 6 s for a
  1000-eval stall run at 3.6 ms per propagation.
* **Option 3 is neutral** (+3 vs +1+2: total 0.989, probe 1.002).  It skips
  50-320 B-side solves per instance, but the pivots do not move -- the same
  finding as the base-optimum witness: the skipped solves are the cheap
  walk-backs and the rest chain from farther vertices.  Opt-in only.

**Mushroom and the root cut loop.**  In the first sweep version the sweep's
extra decisions cascaded into 400 fixings that lifted the root LP bound from
0 to 3305 of 4230; root cut separation then ran to its cap of 2*sqrt(pairs)
= 221 rounds (73 s) where the 5-node tree needs 0.5 s.  `BEERS_SEP_TRACE`
(new, diagnostic) shows why no stall fires: the bound creeps by about 1 per
round every round, so neither the direction stall nor the bound stall (k
rounds WITHOUT improvement) triggers.  A relative-progress exit (rounds
needed to close the gap at the observed rate versus the cap) is the
separation-loop fix; it is not attempted here.  The final sweep (value
order, stall, work budget) happens not to find those decisions, so the
current numbers do not show the effect -- it is latent.

**Row-pair propagation scanned every row pair on every call** (found by the
work-meter calibration: 99.8 % of widden's sweep).  FIXED 2026-09-15 with a
row-pair dirty set mirroring the column pairs' -- see
docs/propagation_hardening.md, "Row-pair dirty set" (widden sweep 3.55 s ->
0.16 s, trajectories bit-identical).

**Recommended configuration: scan mode 12, the tail abort (2, 1), the
propagation sweep and the per-base reduced-cost fixing** -- 0.62
of the default's total time on the 13 solved instances of this set, no
solved instance lost, same objectives.  Still single-machine, single-seed,
23 instances; the branch is 14 commits behind origin/bilevel (SD remap /
lower-level presolve changes, nothing in the probe), so the 434-set run
must follow a rebase and a fresh base arm.

### Verification on the merged tree (2026-09-15): 54 instances, origin/bilevel 6dff23982 merged

Branch merged with origin/bilevel (clean, no conflicts; the 16 bilevel/SD
ctests pass).  Base (default) vs the recommended configuration
(scan mode 12, the tail abort (2, 1), the propagation sweep and the
per-base reduced-cost fixing) on the 23 probe-heavy
instances plus 32 seeded from the curated 434 (seed 20260915; supportcase12
dropped -- 1.76M columns, the candidate run was killed for memory on this
16 GB machine), same pinned binary, `-t 120 -j 1`, single run each:

```
instance                   st            total b/c     probe b/c     nodes b/c     fix b/c      LPit b/c     sw/rc/sib primal-match
2AP05-1                    Opt/Opt    1.98/   1.82   0.00/  0.00  21937/ 21937     0/    0    239/   233     0/   0/  0 yes
2AP05-17                   Opt/Opt    0.58/   0.58   0.01/  0.01   7387/  7387     0/    0    399/   418     0/   0/  0 yes
2AP05-19                   Opt/Opt    1.90/   1.86   0.00/  0.00  23209/ 23209     0/    0    175/   180     0/   0/  0 yes
2AP05-7                    Opt/Opt    0.70/   0.73   0.00/  0.01   9517/  9517     0/    0    311/   333     0/   0/  0 yes
K5020W20.KNP               Opt/Opt    0.01/   0.01   0.00/  0.00      1/     1     7/    9    145/   114     3/   2/  0 yes
OR5x250-0.25_7.dat-100     Opt/Opt    0.72/   0.58   0.45/  0.30    424/   456    96/   93  23340/ 10861    18/   0/  0 yes
OR5x250-0.50_9.dat-50      Opt/Opt    2.32/   2.31   0.65/  0.66   3493/  3493   114/  114  34248/ 34573     0/   0/  0 yes
T1-10-1                    Opt/Opt    0.01/   0.01   0.00/  0.00      1/     1     0/    0      5/     5     0/   0/  0 yes
atlanta-ip_0_100           Opt/Opt    7.95/   7.93   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
bab2_0_100                 Opt/Opt   27.50/  27.71   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
bmilplib_210_2             Opt/Opt    0.36/   0.34   0.13/  0.12     33/    33    68/   68   3567/  2612     0/   0/  0 yes
bmilplib_360_4             Opt/Opt    1.65/   1.56   0.93/  0.85     36/    44   169/  170  12275/  8202     0/   0/  0 yes
bmilplib_410_8             Opt/Opt    1.82/   1.37   1.29/  0.73      2/     5   170/  148   9649/  5237     0/   0/  0 yes
cmflsp50-24-8-8_0_100      Tim/Tim  120.12/ 120.27   7.15/  9.57    551/   550     0/ 1176  27282/ 30226     3/   0/  0 NO 54825895.4869|55210893.4475
co-100_0_100               Tim/Tim  120.06/ 132.82 109.67/  7.79      0/     5    79/ 4976  74606/  6000  4976/   0/  0 yes
drayage-25-23_0_100        Tim/Tim  120.00/ 120.00  14.45/ 14.81   1693/  1692     0/    0  73772/ 78108     0/   0/  0 yes
eil33-2_0_100              Opt/Opt    4.21/   4.82   1.51/  2.15     51/    51  2257/ 2260  13875/ 17887  2190/   8/  0 yes
ex10_0_100                 Opt/Opt   54.02/  54.50   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
general20-30-20-20-20-1    Opt/Opt    0.06/   0.06   0.02/  0.02    108/   108    31/   33   1953/  1792     1/   0/  0 yes
general20-30-20-20-20-4    Opt/Opt    0.07/   0.07   0.02/  0.02    132/   143    22/   19   1721/  1900     0/   0/  0 yes
general30-30-10-20-20-9    Opt/Opt    0.09/   0.10   0.02/  0.03    261/   261    22/   28   2060/  2111     1/   0/  0 yes
general30-30-30-20-20-2    Opt/Opt    0.20/   0.19   0.05/  0.04    615/   615     6/    5   3979/  3734     0/   0/  0 yes
interKP-100-100-5-3        Opt/Opt    0.14/   0.15   0.03/  0.04    732/   734    49/   49   2310/  2409     2/   0/  0 yes
interKP-500-100-4-3        Opt/Opt    8.18/   8.19   1.45/  1.42   9788/  9792   270/  268  56910/ 51948     0/   0/  0 yes
interdiction40-9           Opt/Opt    0.01/   0.01   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
interdiction55-10          Opt/Opt    0.01/   0.01   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
mine-166-5_50_50           Tim/Tim  120.00/ 120.00   0.00/  0.00  23836/ 23817     0/    0      0/     0     0/   0/  0 yes
mitre-0.500000             Tim/Tim  120.00/ 120.00   2.33/  2.96  11305/ 12348   313/  315  14527/ 19795   231/   0/  0 yes
mushroom-best_50_50        Opt/Opt   15.50/   4.58  13.05/  2.14      5/     5     1/    1  43142/  8094     1/   0/  0 yes
neos-2978193-inde_50_50    Opt/Opt   43.66/  38.43   7.22/  1.90   4912/  4857  5259/ 5779  15570/  6934  5779/   0/  0 yes
neos-3024952-loue_0_100    Tim/Tim  120.00/ 120.01   1.27/  1.62  10856/ 10464    63/   63  15935/ 18178    63/   0/  0 yes
neos-3024952-loue_50_50    Inf/Inf    0.02/   0.02   0.00/  0.00      0/     0     0/    0      0/     0     0/   0/  0 yes
neos-4722843-widden_0_100  Tim/Tim  120.01/ 120.01  12.18/  8.72    470/   506     0/  162   5597/  5002   162/   0/  0 NO 2196.01321225|2455.0877944
neos-5188808-nattai_0_100  Tim/Tim  120.01/ 120.00   2.12/  3.09   4019/  3940     0/    0   1586/  1890     0/   0/  0 yes
neos-827175_0_100          Opt/Opt    0.53/   0.54   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
neos-950242_0_100          Opt/Opt   44.78/  48.17   1.63/  5.21    458/   419     0/    0   1172/  9763     0/   0/  0 yes
nursesched-sprint02_0_100  Opt/Opt   69.76/  11.41   9.97/  2.85   1096/   149   933/ 1014  41764/ 11154   823/ 189/  0 yes
nw04-0.100000              Tim/Tim  120.01/ 120.69  28.74/ 10.27    982/  1067     4/    0  37066/ 14298     0/   0/  0 NO 34478|28474
nw04-0.500000              Tim/Tim  124.37/ 127.07  14.53/ 18.29      5/     5     0/    0  15433/ 12151     0/   0/  0 yes
plusBCPIns_8_7_9           Opt/Opt    0.86/   0.66   0.01/  0.01   9905/  8115     2/    2    828/   560     0/   0/  0 yes
ran14x18-disj-8_50_50      Inf/Inf    0.01/   0.01   0.00/  0.00      0/     0     0/    0      0/     0     0/   0/  0 yes
reblock115_0_100           Tim/Tim  120.00/ 120.01   8.23/  1.28  29983/ 31388     8/    5 100825/ 17857     4/   0/  0 yes
seymour-0.500000           Opt/Opt    0.10/   0.10   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
snp-02-004-104_0_100       Inf/Inf    1.51/   1.42   0.00/  0.00      0/     0     0/    0      0/     0     0/   0/  0 yes
sorrell3_0_100             Opt/Opt    1.41/   1.37   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
sorrell3_50_50             Opt/Opt    0.90/   0.90   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
sp98ar_50_50               Opt/Opt    1.11/   1.07   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
stein45-0.500000           Opt/Opt    0.01/   0.01   0.00/  0.00      1/     1     0/    0      0/     0     0/   0/  0 yes
weish10.dat-100            Opt/Opt    0.02/   0.02   0.01/  0.01      1/     1    23/   26    506/   356     5/   4/  0 yes
xuLarge1000-1              Opt/Opt   20.81/  15.89  10.65/  5.70    100/   100   349/  349  41204/  8086     0/   0/  0 yes
xuLarge1000-6              Opt/Opt   17.47/  10.47  11.68/  5.07     29/    29   360/  360  38447/  5572     0/   0/  0 yes
xuLarge600-10              Opt/Opt    5.97/   3.72   4.15/  1.84     11/    16   263/  228  25368/  5314     0/   0/  0 yes
xuLarge800-2               Opt/Opt   10.56/   8.63   4.71/  2.79    151/   151   274/  274  27245/  5632     0/   0/  0 yes
xuLarge800-4               Opt/Opt    8.44/   5.73   6.19/  3.29      1/     2    47/  299  18436/  4278     0/   0/  0 yes

geomean total-time ratio cand/base over 27 solved-by-both (>0.5s): 0.809
geomean probe-time ratio over 24 instances with probe>0.5s: 0.621
```

* **Geomean total time 0.809 over the 27 instances both arms solve (and
  take > 0.5 s), geomean probe time 0.621 over the 24 with a pass.**  This
  set deliberately includes instances with no probe pass at all (ratio ~1);
  on the 13-instance probe-heavy subset the ratio is 0.62.  No solved
  instance lost, identical objectives on every solved instance.
* Largest wins: nursesched 70 -> 11 s, mushroom 15 -> 4.5 s, xuLarge1000-6
  17.5 -> 10.5 s, xuLarge1000-1 20.8 -> 15.9 s, neos-2978193 41.5 -> 38.4 s,
  bmilplib_410_8 1.8 -> 1.4 s, OR5x250-0.25_7 0.72 -> 0.58 s.
* Regressions among the solved: neos-950242 44.8 -> 48.2 s (nothing refutes;
  the ascending scan finds nothing and the descending fallback re-does the
  default's stall run inside its 5-effort-second floor) and eil33 4.2 ->
  4.8 s (sweep + fallback overhead).
* **Defect found by the wider set and fixed:** bmilplib_360_4 went 36 ->
  1647 nodes (1.6 -> 5.0 s) with the same fixings because the leverage
  promotion compared min(zA, zB) with the PASS-START root objective; after
  early decisions lift the base every open pair clears that threshold and 8
  bogus pairs were promoted.  The value is now measured against the current
  base (from the decided side's genuine optimum).  After the fix: 44 nodes,
  1.56 s; mushroom's promotion unchanged (5 nodes).

### Futile-probe overhead (item 4, 2026-09-15)

Two bounded wastes on instances where nothing refutes: the descending
fallback ran its whole 5-effort-second floor for zero decisions after the
ascending phase's own futile stall run (neos-950242: probe 1.6 s default ->
5.2 s), and the sweep's 1000-eval yield stall cost 6 s on nw04-0.1 at 3.6 ms
per propagation.  A futility limit on the fallback (2 effort-secs, now
`kFallbackFutileSecs`) stops a fallback that has decided nothing by then --
eil33's and nursesched's fallbacks decide within their first pairs -- and
the sweep's yield stall drops to 400 evals (now `kPropsweepStall`).  Measured on the nine affected instances: neos-950242 probe
5.2 -> 3.2 s, nw04-0.1 probe 10.3 -> 5.7 s, every other instance identical
in fixings, nodes and LP iterations (co-100's deadline-truncated pass
4976 -> 4986 fixings).  The residual on neos-950242 (+1.5 s over the
default, 3 %) is the ascending phase's stall run itself.

### Options 4 and 5 (2026-09-15): measured NEUTRAL on 91 instances, then REMOVED

An adaptive iteration cap (cap open solves at 2x the longest refuting
solve once 10 refutations were seen, floor 100) and a sibling skip
(side B propagation-only when side A refuted), each on top of the
recommended configuration, 23 instances, same binary:

| arm vs recommended | probe time (17) | total time (13 solved) | pivots changed on |
|---|---|---|---|
| + iteration cap | 1.028 | 1.11 (wall noise; trajectories identical except interKP) | interKP only: 51948 -> 41404, fixings 268 -> 265 |
| + skip sibling | 1.012 | 1.03 | interKP -2 %, eil33 -0.4 %, nothing else |
| + both | 0.998 | 1.02 | as above |

The cap binds almost nowhere: with the ascending scan the open solves are
already short, and where it binds (interKP, 67 solves) it trades three
late refutations for 20 % of that pass's pivots and no wall change.  The
sibling solves it would skip are the cheap "new base" solves, so skipping
them saves ~1 % of pivots while removing the optimum that option 1's
reduced-cost fixing and the witness read.

**Confirmed and closed on the 91-instance probe-heavy population**
(`probeheavy-opt45`, both options on together, barrier-paired, `-t 300`):
geomean probe 0.983, total 1.009, LP-iterations 1.002; 46 = 46 optimal,
**0 status differences, 0 objective disagreements**; faster > 5 % on 1
instance, slower > 5 % on 4, net +2.8 s.

The wider set overturned one claim of the 23-instance table. "Trajectories
identical except interKP" was a sample-size artifact: **the trajectory
changes on 48 of 91 instances.** That is the expected consequence of
the sibling skip — side B's exact optimum is exactly what option 1's reduced-cost
fixing consumes, so the fixing set shifts and the tree follows. The spread
is two-sided and wide (air04-0.1 21.75 -> 16.16 s at 922 -> 425 nodes;
interKP-400-100-8-3 10.21 -> 17.32 s at 12931 -> 15415 nodes), and it
averages to zero.

A lever with a zero mean, a +-30-70 % per-instance spread and no gating
signal cannot become a default, so **both options were removed** along with
the sibling witness, whose hit counter read 0 on every instance of the
23-instance table -- it never fired once. Removal verified behaviourally:
objective, dual bound, node count and LP iterations identical on
xuLarge600-10, eil33-2_0_100, mushroom-best_50_50, interKP-400-100-8-3, and
byte-identical logs on bmilplib_410_8.

### Cap-out pause: measured on 434, now DEFAULT 3

The lever survived from 2026-09-11 to 2026-09-16 on an anecdote: it was
**never set in any of the 171 runs recorded in `runs.db`**, and its only
evidence was the co-100 / nw04 narrative in section 2 above.

Measured at last on 2026-09-16 (`probe-knobsweep`, arm `capout3` = the pause at k = 3
on top of the recommended configuration, 91 probe-heavy instances,
barrier-paired against that configuration):

| population | probe time | total time | outcome |
|---|---|---|---|
| 46 solved | 1.003 | 1.002 | 45/46 trajectories identical -- it does essentially nothing |
| 45 timed out | 0.914 | n/a | exit gap **4 better / 3 worse**, means within 0.02 of 43.7 |

It does cut real probe work on a handful of hard instances --
neos-4763324-toguru 34.69 -> 16.57 s (-52 %), drayage-25-23 18.77 -> 4.19 s
(-78 %), cmflsp50 9.23 -> 5.77 s -- but all four are instances it does not
solve, and the exit gaps move by 0.00-0.01:

```
instance                        probe            exit gap
neos-4763324-toguru_0_100   34.69 -> 16.57    87.53 -> 87.53
drayage-25-23_0_100         18.77 ->  4.19    94.06 -> 94.05
neos-933966_0_100           20.22 -> 16.60     0.62 ->  0.62
cmflsp50-24-8-8_0_100        9.23 ->  5.77     1.05 ->  1.05
```

**A measurement trap worth recording.**  The probe geomean of 0.914 quoted
for the TL group was computed over instances filtered on `rec` probe >=
0.5 s, and looked like an 8.6 % win.  The UNFILTERED absolute total over all
45 TL instances runs the other way: 387.2 s -> 396.4 s, i.e. 9.2 s WORSE,
because two instances that ran no probe pass under `rec` gained one under
`capout3` (+11.8 s, +38.9 s) and the filter excluded exactly those.
Filtering on the baseline arm's value is filtering on the outcome -- the
trap [[measurement-traps-2026-09]] already names, reached from a new
direction.

**Verdict: default 3** (2026-09-17).  The 434-instance arm
`probe-capout-300` vs `probe-iter200-300`, same binary with the pause the only
difference:

| criterion | result |
|---|---|
| cut probe time | 647 s -> 393 s (-39.2%); on the 19 instances where it fires, -69% |
| solved instances unaffected | 0 status flips, 0 objective disagreements, geomean total 0.9998, **no instance moves > 2 s** |
| TL exit gap same or better | 5 better / 3 worse, no demonstrable regression |

The three "worse" all fail to survive scrutiny: `p0548-0.5` is +0.01;
`drayage-25-23`'s +1.30 does not reproduce -- paired ALTERNATING reps on an
idle box give gap 92.75 in every run of both arms (pause off: 92.75/92.75
at 7599/7581 nodes, probe 11.94/11.85 s; pause on: 92.75 at 3522 nodes,
probe 1.75 s), i.e. an 85 % probe cut at an identical gap.  It was also
inside the +-1.47 noise floor measured from a same-config repeat
(`probe-knobsweep` rec vs `probe-iterlimit` rec: 30 of 35 TL gaps identical,
max |d| 1.47).  And `nw04-0.100000`'s +22.03 is not a
pause effect at all -- `pauses=0` there and the probe pass is byte-identical
between arms.  nw04 is BISTABLE: it settles at either ~1.3 % or ~21.2 %
depending on whether the node PADM run returns 20718 or 20021, and that
choice is amplified from a ~2e-4 difference in accumulated ticks.  It joins
[[lottery-instances-and-jobs3-noise]].

**Accepted cost, recorded deliberately.**  Traced on all 19 instances where
the pause fires, it costs decisions on exactly ONE:

```
neos-686190_0_100   LP refutations 369 -> 17   fixings 1364 -> 1015   probe 94.9s -> 8.3s
```

Pausing the LP converts would-be LP refutations into propagation-only evals;
propagation refutations are untouched (981 -> 981) and the 349 lost fixings
are the difference.  Its exit gap nevertheless IMPROVED, 3.44 -> 2.35.  On
the other 12 firing instances `decided` is bit-identical while probe time
falls 69 % -- e.g. co-100_0_100 keeps all 4986 decisions, nursesched-sprint02
all 822, cmflsp50 3/3.  A finer gate (pause only while the LP is
unproductive) was considered and declined: it would protect one instance
whose outcome already improved, at the cost of new code, new knobs and
another 434-instance run.

### Probe iteration limit 1000 -> 200 (2026-09-16)

The limit is now the constant `kProbeIterLimit` = 200.

`probe-iterlimit`: 91 probe-heavy instances, 5 arms (1000/600/300/200/100),
barrier-paired, `-t 120`.

| arm | probe (46 solved) | total (46 solved) | traj identical | TL gap better/worse |
|---|---|---|---|---|
| 1000 (was default) | 1.000 | 1.000 | 46/46 | -- |
| 600 | 1.005 | 0.981 | 41/46 | 4 / 5 |
| 300 | 0.971 | 0.978 | 33/46 | 8 / 4 |
| **200 (new default)** | **0.947** | **0.959** | 29/46 | 9 / 6 |
| 100 | 0.848 | 1.034 | 20/46 | 8 / 6 |

**200 is a genuine optimum on total time**, and the turn-up at 100 is the
mechanism showing itself: a capped solve returns no bound, so cutting too
hard loses fixings and the tree pays more than the probe saves.

**The gap story does not hold.** An earlier single run (`probe-knobsweep`)
put `300` at 8-better/2-worse on exit gap; the replication here returns
8-better/**4**-worse, and every level sits at ~8-9 better against 4-6 worse
with mean gaps within 0.3 of 44.4.  The default was changed on the time
result, not the gap result.

Both numbers are measured on the probe-heavy subset, where every instance
runs a probe pass.  Roughly half the curated 434 never does (see the family
note in `solver_options.md`), so the aggregate effect is expected to be
much smaller -- exactly as the recommended configuration itself diluted from
a 0.68 probe ratio to a flat 352 = 352.

### Branch cleanup (2026-09-17): only the shipping path survives

With scan mode 12 as the default, modes 0-11 and the base-optimum witness
were deleted: `HighsMipSolverData.cpp` 8386 -> 7938 lines (-488/+40).

Removed, each with its measurement kept above: scan orders 0-11 (the
two-cursor scan 4, the mode-5 in-loop fallback, the mode-8 rows-first
sequencing, the mode-9 sniff state machine and its sniff-length and sniff-iteration
knobs, the mode-10 epilogue) and the base-optimum witness and its miss-count
switch with the whole witness store (`harvestWitnessFrom`,
`witnessFeasibleForEval`, `verifyWitness` and their counters).  The witness had
a documented win on eil33 (probe 1.53 -> 0.86 s) but was never set in any of
the 171 recorded runs, and the two-phase scan that would have resolved its
tension with the xu family was never built.

The scan is now unconditionally: ascending `order`, pre-sniff of the top
`kPresniffLen` (4) pairs on a private LP copy, columns then rows, then the
descending fallback when the ascending phase decided fewer than
`kFallbackFrac` (0.02) of what it scanned.

Verified bit-identical to the pre-cleanup binary -- objective, dual bound,
node count and LP iterations -- on xuLarge600-10, xuLarge1000-8,
eil33-2_0_100, mushroom-best_50_50, bmilplib_410_8, interKP-400-100-8-3,
nursesched-sprint02_0_100, neos-2978193-inde_50_50, OR5x250-0.50_9.dat-50,
general20-30-20-20-20-1, K5020W20.KNP and weish10.dat-100.  ctest 43/43.

### Branch cleanup 2 (2026-09-17): never-varied knobs become constants

Removed, per the no-tombstone policy (rows dropped from solver_options.md
and env_knob_audit.md; the measurements stay in this file):

* The trace-only "base-witnessed sides" diagnostic in `[probe-lp]`
  (`dbg_base_col`, `dbg_free_*`): it measured the base-optimum witness,
  which no longer exists.
* Default-on A/B switches never set in any recorded run, now the default
  behaviour unconditionally: cost perturbation (stays on -- load-bearing
  for the objective-bound bailout), the futility budget (30 effort-secs,
  `kProbeFutilitySecs`), per-eval propagation (the adaptive policy only:
  propagate for 50 warm-up evals, keep it if it refuted), the decision
  cascade (batch every 8th decision, `kProbeDecPropBatch`), the per-side
  explore-then-commit stall (the alternative pass-wide `stallCheck` path is
  deleted), and the improving-solution bound and the dual proofs (both
  by-products always harvested).
* Parameters of the shipping levers never varied: the tail fraction (1.0),
  the cap-out effort floor (2), the sweep's yield stall (400), the fallback
  fraction (0.02), the fallback floor (5) and effort fraction (1.0), and the
  fallback futility limit (2) -- all `constexpr k*` now, each with its
  measurement in the comment.  Kept as knobs at the time: the tail floor,
  the cap-out count, the iteration limit, the propagation sweep and its work
  budget, the per-base reduced-cost fixing (the levers and the two
  parameters that were swept), and the `-j >= 2` family (streaming, z-order,
  background, serial and parallel probing), which is reviewed separately
  with the parallel work.  Later clean-ups fixed all of them in the code
  too (`kProbeTailMin` = 2, `kProbeCapout` = 3, `kProbeIterLimit` = 200,
  `kPropsweepWork` = 5e8, the sweep always on) or removed them with the
  background probe; the per-base reduced-cost fixing is part of bit 1 of
  `bilevel_reduced_cost_tightening`, and the parallel pass is
  `bilevel_parallel_root_probe`.
* Bit 0 of the root-probe mode mask (review backlog 3.12) now gates the
  column loop, its pre-sniff, its fallback and its share of the propagation
  sweep, so mode 2 is row pins only, as documented.  (Since 2026-11-19 the
  probe is one switch, `bilevel_root_probing`; its mode tests are deleted.)

Verified bit-identical (objective, dual bound, nodes, LP iterations) against
the pre-cleanup binary on the same 12 instances as cleanup 1; ctest passes.

### Pre-sniff copy runs at 1000 iterations, not the probe iteration limit (2026-09-17)

The iteration limit of 200 (default since 2026-09-16) reached the pre-sniff copy
through the LP copy constructor.  The sniff exists to measure the top
pairs' two-sided value for the leverage promotion, which needs both sides
solved to optimality; at 200 mushroom's aggregate pair capped out, lost its
promotion and the tree went 5 -> 1257 nodes (7.2 -> 11.0 s).  The copy now
runs at `kPresniffIterLimit` (1000, the historical cap): mushroom 4.5 s /
5 nodes again, the other 13 instances of the cleanup check bit-identical
(the sniff's four pairs were within 200 iterations everywhere else).

### Iteration limit 200 and the reduced-cost fixing: a recorded interaction (2026-09-17)

The per-base reduced-cost fixing reads the duals of the decided side's own
solve and needs a genuine optimum.  With the pass cap at 200 that solve
caps out wherever it needs more, and the fixing silently finds nothing
there.  nursesched-sprint02 on the current head:

| probe iteration limit | reduced-cost fixings | LP refutations | fixings | nodes | total |
|---|---|---|---|---|---|
| 1000 | 189 | 2 | 1014 | 149 | 11.9 s |
| 200 (default) | 0 | 0 | 823 | 2335 | 110 s |

Tried and withdrawn: re-solving the new base once at 1000 iterations
whenever the decided side's solve was not a genuine optimum, so the fixing
keeps its duals.  It restores the fixings (nursesched 90 s / 2015 nodes --
better, but the tree is still an order of magnitude off the 1000-cap run,
which is this instance's documented chaos) and costs a full re-solve per
capped decision: neos-2978193-inde probe 1.8 -> 15.6 s, total 40.9 -> 54.5 s.
Not shipped.  The 200 default stands on its 434-instance aggregate
(-3.7 %); nursesched's +100 s is inside that aggregate.  A cheaper variant
(re-solve every k-th capped decision, or only when the fixing pass has
been productive on this instance) is the candidate if the interaction is
worth chasing; the instance itself is in the noise-floor list.

### Root-separation creep: absent on the 434 set (2026-09-17)

Grep of `Root cut separation: N rounds` over the 434-instance arms
`dualpin-300` (base) and `probe-capout-300` (shipped configuration): the
most rounds any instance runs is 73 (lotsize_0_100, 0.34 s), then 63
(three interKP-500 instances, ~1.1 s); every instance above 40 rounds
finishes separation in under 1.2 s.  The mushroom pattern -- hundreds of
rounds at +1 objective per round -- occurs nowhere; it was produced only by
the first sweep version's extra decisions and is latent, not live.  Total
root-separation time is 312 s over the 227 instances that run a pass; the
seven above 5 s are 3-5 rounds on giant LPs (neos-5049753-cuanza_50_50
145 s in 3 rounds at 444k rows; supportcase12 83 s in 5 rounds at 1.76M
columns; co-100 32 s), all time-limited instances, identical between the
two arms.  That is per-round LP re-solve cost, not creep.  A
relative-progress exit is therefore not built; the per-round trace
`BEERS_SEP_TRACE` stays for the day it is.

### Root cuts: the branch's fixings change what the ROOT separator finds

Found while explaining interKP regressions in `probe-tip-300` (2026-09-17).
Node separation is OFF by default (`-C root`), so this is the ROOT
separator only.  More fixings leave more violated complementarity structure
at the root optimum, so the separator produces more cuts, and those cut rows
are then carried by every node LP for the rest of the tree.

Across the curated 434 (`probe-tip-300` vs `dualpin-300`) root cuts change
on 42 instances (25 more, 17 fewer); the total in the LP model goes
4473 -> 4668.  **Over those 42 the interaction is NET HARMFUL: -52.4 s of
wins on 18 instances against +83.5 s of losses on 13, net +31.1 s.**  The
sign does go both ways, but the losses outweigh the wins by about 1.6x:

| | instance | cuts | time |
|---|---|---|---|
| loss | interKP-500-100-2-4 | 0 -> 60 | 0.33 -> 2.26 s |
| loss | interKP-300-100-2-2 | 33 -> 72 | 5.32 -> 19.13 s |
| loss | interKP-500-100-4-2 | 6 -> 63 | 12.03 -> 41.26 s |
| loss | interKP-500-100-1-6 | 0 -> 64 | 0.24 -> 0.73 s |
| loss | OR10x500-0.75_10.dat-50 | 0 -> 10 | 0.44 -> 1.09 s |
| win | nursesched-sprint02_0_100 | 1 -> 10 | 39.18 -> 10.73 s |
| win | interKP-500-100-3-1 | 73 -> 120 | 35.91 -> 24.34 s |
| win | xuLarge800-4 | 0 -> 5 | 8.57 -> 6.19 s |

(The eight rows above are the largest movers, not the whole set; the totals
to quote are the 42-instance figures above.  An earlier revision of this
section claimed "roughly -77 s of wins against +76 s of losses" and
concluded the interaction roughly cancelled -- that was ARITHMETICALLY
WRONG: the three listed wins total -42.40 s, and over all 42 changed-cut
instances the losses exceed the wins by 1.6x.)

**This is still a cut SELECTION problem rather than evidence that cuts are
bad** -- nursesched-sprint02 gains 28.45 s from 9 extra cuts -- but the
selection is currently getting it wrong more often than right on this set,
so the front is worth real work rather than being merely a curiosity.

Mechanism, on interKP-500-100-4-2.  The 63 cuts do their job: the root bound
improves from 4139.08 to 4277.60 against an optimum of 4862.61, i.e. root
gap 14.9 % -> 12.0 %.  But the 63 extra rows are in the LP for the whole
tree, so LP iterations go 45507 -> 283795 at an essentially unchanged tree
(11142 -> 12054 nodes) and wall time 12.03 -> 41.26 s.  Confirmed causal:
`-C none` restores 11.27 s / 45574 iterations **while the probe still runs
at full cost** (probe time 1.61 s either way), so the probe pass is not the
expense -- its output is.  Direct separation cost is negligible (0.01 ->
1.15 s); the cost is downstream.

Aging does not reclaim these.  `HighsComplementarityCuts` adds through
`cutpool.addCut`, so the full pool machinery applies (duplicate rejection,
`agelim_`, the `softlimit_` pressure loop, `performAging()` from
`HighsSeparation.cpp:428` and three sites in `HighsSearch`).  But a cut
sitting in the LP has age -1 and is only removed by retraction
(`HighsCutPool.cpp:192`), so a cut that keeps BINDING is never aged out --
precisely the expensive case.

Not a probe defect and out of scope for this branch: the open question is
whether cut selection should weigh a cut's STANDING cost (rows carried by
every subsequent node LP) and not only its violation and age.
interKP-500-100-4-2 is a clean reproducer and nursesched-sprint02 is the
control where the same mechanism is strongly positive.  A dedicated branch
is the right place (owner decision 2026-09-17).

# Backlog

Carried over from the extension list of the former `architecture_flow.html`
(issue #106); not built or measured.

- **Refuted sides' dual proofs as global cuts.** A refuted side's dual proof
  is valid for every improving solution. Today the probe harvests these
  proofs and applies each once as FBBT against the global domain
  (`HighsMipSolverData::applyProbeProofFBBT`); the rows themselves never
  reach the cut pool. The other half of the original item, a root lower
  bound from the probe's side LPs, is built: the improving-solution bound
  (`compl_probe_improving_lb_`) is folded into every
  `HighsMipSolverData::updateLowerBound`.
