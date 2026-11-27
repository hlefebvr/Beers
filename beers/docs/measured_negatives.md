# Measured negatives: what was tried, and what it measured

**Read this before proposing an improvement.** Several obvious-looking ideas in this solver
are already-measured losses, and a few are measured *unsound*. Each entry below says what was
tried, what it measured, and why — so the next person can disagree with the evidence rather
than rediscover it.

This file is deliberately not a plan or a work list. It records closed questions. Per-flag
negatives with their measurements live in [`solver_options.md`](solver_options.md), marked
**NEGATIVE** in the evidence column; the subsystem docs carry the positive design history.

A note on what "measured" means here: a time-limited incumbent is sensitive
to wall budget and machine load. Matched-budget gap/bound progress can be
reported descriptively, but differing timeout incumbents are not objective
disagreements or proof of a code regression. See
[Measurement methodology](#measurement-methodology) at the end — ignoring it has produced
false conclusions in both directions, including entries that had to be withdrawn from this
very file's predecessors.

---

## 1. Approaches measured and rejected

### The pure-pair incumbent restart in the asynchronous tree (2026-11-27)

**Decision: not enabled.**  Issue #82 gave the asynchronous parallel tree
the stock huge-tree restart; the pure-pair incumbent trigger
(`bilevel_pair_restarts`) stays serial-tree only, so a pure-pair model (every
`-r lp-lp` model with pairs) at `-j >= 2` still never restarts.

The prototype checked the trigger, with its serial constants, after every
round of the asynchronous tree's single-worker pre-phase and at every pause
of the fanned-out tree (a buffered solution always brings a pause, and the
trigger's only input is the accepted incumbent).  Panel on motherbase, one
solver process at a time, `-r lp-lp -t 300`, `-j 2` and `-j 4`, seeds 1-3,
`origin/main` 9e4f19843b against the prototype, on the six instances whose
`-j 1` run restarts through the trigger at 60 s:

| instance | where it fired | effect against `main` |
|---|---|---|
| l152lav-0.500000 | 2 of 6 runs | solved 1/3 vs 0/3 (`-j 2`), 2/3 vs 1/3 (`-j 4`; one of the two solved without a restart) |
| eilB101_0_100 | 2 of 6 | all solved; median 17.8 vs 14.4 s (`-j 2`), 11.1 vs 13.1 s (`-j 4`) |
| cmflsp50-24-8-8_0_100 | 6 of 6, twice each, all in the pre-phase | time limit everywhere; `-j 2` dual bound median 54650907 vs 54657454 (minimization: worse), `-j 4` equal; primal equal |
| drayage-25-23_0_100 | 6 of 6, at pauses | time limit everywhere; primal 174783 vs 161495 in 2 of 6 runs, otherwise equal; dual equal (the root bound) |
| nw04-0.100000 | 2 of 6 | time limit everywhere; one `-j 4` run ended at primal 17725.6 vs 16595.3 |
| mod010-0.500000 | 1 of 6 | time limit everywhere (one `-j 4` prototype run solved, without a restart) |

On eight `-r lp-lp` controls without restarts at `-j 1` (2AP05-6, enigma-0.5,
OR10x250-0.50_2, OR5x500-0.50_7, interKP-500-100-4-3, general20-20-20-20-20-8,
xuLarge500-4, OR10x100-0.50_10) it never fired and the runs matched `main`
within seed noise.  Two more solves on l152lav against three runs that ended
with a worse incumbent is no consistent benefit; the serial certification
(five time-limit instances at `-j 1`, restart_policy.md) does not carry over
to the asynchronous tree on this evidence.  Logs: motherbase
`~/run/issue82-scratch/panel`.

### Re-deriving SD rows at MIP restarts (2026-11-23)

**Decision: keep the existing one-shot policy.** Re-derivation produced real
wins, but neither the unconditional nor the guarded experiment established
a sufficiently consistent overall benefit to justify changing the default.
This is a performance decision, not a claim that re-derived rows are invalid
or that a different trigger cannot help.

The [baseline](https://github.com/thkleinert/Beers/commit/b69da30ecdec8a3d38052a9e91537c5f33fb61d6)
was PR #75: existing SD rows remain
model rows across restart presolve, and a skipped initial derivation can be
retried. Both experimental arms kept those rows. The
[unconditional arm](https://github.com/thkleinert/Beers/commit/e708fe25ec027069af5152ed3b3ce1b833ae89fc)
re-derived on every restart; the
[guarded arm](https://github.com/thkleinert/Beers/commit/99892e71662431429b152a6c2cc981c6c35498a0)
skipped a repeat when the rebuilt
model and postsolve reduction count were unchanged, or when a successful
plain-LP probe found the SD block satisfied at its optimum. The latter gate
does not imply that corner rows are redundant elsewhere in the tree. The
guarded arm also left repeat derivation off when `bilevel_sd_root_ef=off`.

On motherbase, the three arms ran sequentially on the curated 434, seeds
0–2, `-r mip-lp -j 1 -t 60 -V`, with three jobs. Executables and libraries
were pinned separately. Four instances in every arm and seed were externally
stopped at 180 seconds without a solver report; all four stopped before any
repeat derivation. Excluding those 12 paired instance-seed runs leaves 1,290
eligible pairs. Internal agreement is not independent proof of correctness:
the reported optima and finite primal/dual bounds showed no contradictions
between arms at 0.02% relative tolerance.

| Compared with baseline | Guarded | Unconditional |
| --- | ---: | ---: |
| Solved runs (optimal or infeasible) | 611 → 612 | 611 → 614 |
| Gained / lost solves | 7 / 6 | 10 / 7 |
| Common-solved shifted geometric mean, shift 1 | 2.297 → 2.263 s (605 runs) | 2.280 → 2.172 s (604 runs) |
| Common-solved shifted geometric mean, shift 10 | 4.263 → 4.201 s (605 runs) | 4.222 → 4.045 s (604 runs) |

The guarded arm's 645 common timeouts had a higher final dual bound in 115
runs, a lower bound in 160, and equal bounds in 370 (absolute tolerance
`1e-6`). These are time-limited progress measurements, not paired proof
outcomes. The guarded arm ran with higher system load: median logged
start/end load 4.43 vs 3.14, and 90th percentile 5.67 vs 3.66. Its small
aggregate time difference is therefore not conclusive. Three of its seven
gained runs are the three seeds of `K5050W15.KNP`; across the other
instances it gained four runs and lost six.

The effect can be substantial in either direction. On `K5050W15.KNP`, the
guarded arm solved all three seeds in under a second while the baseline hit
60 seconds on all three. On `interKP-400-100-5-5` seed 0, the baseline
solved in 9.77 seconds and 5,830 nodes; both re-derivation arms hit 60
seconds after more than 70,000 nodes. The other two seeds solved in both
arms. A [first-restart-only prototype](https://github.com/thkleinert/Beers/commit/fd28dbbab20c55c63a85cb1fb67a7c3b5c092fe3)
solved that seed in 8,920 nodes. On the 155-instance espresso subset and
three seeds, it gained four runs and lost three against the baseline; the
common-solved shift-1 mean was 7.814 → 7.879 seconds over 159 runs. Nine
paired runs were externally stopped. Selection and timing details are in
the retained campaign logs.

A quiet-mode check used the espresso subset plus nine outcome-selected
diagnostic instances, one seed, the same limit and concurrency. On the 152
eligible espresso instances, the guarded arm had one extra reported solve
and no losses; common-solved shifted means were 8.006 → 7.535 seconds at
shift 1 (52 instances). That apparent gain was `supportcase19_50_50`, which
the baseline also reported infeasible at 90 seconds; neither run delivered
SD rows or reached a restart. The quiet candidate also had lower median load
(4.07 vs 4.37), so this single-seed check does not settle the default choice.
The nine selected extras are diagnostic, not a representative sample.

Raw logs, pins, exact commands and analysis are retained on motherbase in
`/home/tkleinert/issue76-curated434-60s-3seeds-20261121`,
`/home/tkleinert/issue76-vacuity-full434`,
`/home/tkleinert/issue76-first-restart-study`,
`/home/tkleinert/issue76-vacuity-study`, and
`/home/tkleinert/issue76-quiet-check`. The prototype and its tests remain
experimental; they are not solver defaults.

### Auxiliary-LP clock leftovers: what the follow-up measured and did not ship (2026-11-16)

Report: pin-node-lp report on the auxiliary-LP clock leftovers (census: 32 cells + 190 root-only DVS
cells, seed 0; panels P1-P4 `-t 300 -j 1`, seeds 0-4, metalgearray CPUs
6-11).

- *A load term priced on the backend's own load wall* (`passModel`,
  `addRows`, `addCols`: 11-33 ns per entry on whole-model loads): the
  backend calls are 0.48 of the build wall in total (median 0.44 per
  build); the rest is the site's model copy and row assembly, which runs
  as uncounted as the load. The shipped term is fitted on the whole build.
- *An entries-only load term* (one constant, no per-call charge): 43.3 ns
  per entry, but predicted / wall median 0.45, p10 0.03 (0.03-1.56). The
  completion's follower LP is built one `addRows` / `addCols` per row and
  column (jarama 836k calls), so the per-call cost dominates it. Shipped:
  41.45 ns per entry + 2.715 us per call (median 1.01, p10 0.82, p90 1.09).
- *DVS's and the user dual completion's builds stay unbooked.* DVS reads
  only its solve windows and its model was a wall fit of whole calls
  (builds included); the user dual completion's single build sits outside
  its fixed 5000-unit admission. Neither was among the large builds
  (207 DVS builds in the census: at most 0.076 s, xuLarge1000).
- *DVS's presolve term double-counts on a presolved start* (kPresolve x
  size plus, since the auxiliary-LP clock, the presolve in the LP effort): one of 191 root
  calls (satellites2-40, +5.7 % booked, 1.85 work-s for 0.36 s of wall
  either way). Left as is.
- *jarama's root PADM stays outside 2x* (1.6-4.0 wall s per work-s after
  the presolve term): the rest is the block simplex's tick rate, open item 4
  of the auxiliary-LP clock report.

### Pools on the honest auxiliary-LP clock: what was measured and not shipped (2026-11-16)

Report: pin-node-lp report on the heuristic pools on the honest auxiliary-LP clock. Shipped: the polish cap rescaled by
the polish's own median honest / old ratio, 5 x 1.086 (heuristics.md, "The
polish cap on the honest clock"). Measured and left:

- *One global factor on the auxiliary pools* (root chain pool, polish cap,
  node PADM pool). The factor the brief named, the median honest / old
  ratio over the root census runs whose auxiliary LPs presolve, is 8.1: it
  is the uncapped greedy completion's presolve (0 ticks before the auxiliary-LP clock), not
  a pool's. Over every auxiliary run the median is 1.150, and that arm
  (P2, 17 cells x seeds 0-4) recovers air04_0_100 on 5 of 5 seeds with no
  incumbent worse, but it over-restores: the polish gets 15 % where its
  own LPs lost 8.6 %, so nw04-0.1's polish now runs to an unused 38489 on
  5 of 5 seeds (PADM's 18934 is the root point; root heuristics 15.0 ->
  17.0 s), and the root chain and node pools move although the clock
  moved none of their decisions (0 of 326 root census cells; node PADM is
  charged in PADM's own measure). Rejected.
- *Pricing instead of pools.* The presolve units on the air LPs are not
  mis-priced: 104-233 ns per unit (air03 / air04 / air05 completions)
  against the 113.5 ns median of 53 auxiliary presolves (p10 63, p90 206).
  The term that cut the polishes is the scan term (the polish never
  presolves), and on the polish LPs the ticks already run 4.1e8 per wall
  second, above the 3.6e8 median the scans are priced at.
- *What the campaign `b840ff0ce` attributed to the auxiliary-LP clock but is not.* air05-0.5
  (node PADM runs 2 -> 1, final 27965 -> 28009) and air03-0.1 (node PADM
  run 13 385324 -> 385334, final 383375 -> 384670): without vs with the auxiliary-LP clock on
  the same tip, seeds 0-4, node PADM runs, their work and every incumbent
  are identical (10 of 10 runs). Node PADM's block LPs are raw `Highs`
  outside the auxiliary clock. The moves are the 2026-11-16 penalty-stall stop: `817a93496`
  (before that stop and the incremental memory tally) vs the tip before the auxiliary-LP clock, seeds 0-1, reproduces both
  campaign results on seed 0, and the first node PADM run that differs
  closes 11 ADM iterations instead of 13 (air05) and 13 instead of 15
  (air03) with the same budget.

### Auxiliary-LP clock: what was measured and not shipped (2026-11-16)

Report: pin-node-lp report on the auxiliary-LP clock. The shipped part (presolve, postsolve
and scan terms on `make_aux_lp`'s LPs) is in determinism.md, "Auxiliary-LP
clock". Measured and left:

- *Presolve priced by the entries its accessors hand out* (`rowsize` /
  `colsize` per `getRowVector` / `getColumnVector` call): 0.05-96 ns per
  entry over 27 LP presolves (square41's dual LP 3.1e10 "entries" in 1.4 s,
  square41's follower LP 2.1e8 in 5.4 s). Loops leave the slices early, so
  the count is no work measure. The link / unlink edit count gives 92-584 ns
  per unit (with nonzeros and 4 per row and column) and is what shipped.
- *The completion clamp on the honest clock* (the completion-budget study's `b321782cb`, re-measured
  on top of the auxiliary-LP clock, P4: square47 / square41 / jarama / supportcase12 / cuanza,
  seeds 0-4): the clamp now bounds square47 (its follower presolve stops at
  the 15 work-s pool, 21-30 s of wall), and square47 then loses its only
  incumbent (645.154) on 5 of 5 seeds, on top of jarama and supportcase12
  (5 of 5 each, as in the completion-budget study). square41's completion (10.3 work-s) fits the
  pool and is untouched; cuanza has no point in either arm. Owner decision;
  not on the branch.
- *jarama's completion stays outside 2x*: 0.25-0.29 wall s per booked
  work-s in both arms. Its follower LP (186616 iterations) books HEkk
  update ticks at 3.5x the policy rate; the terms added here move it by
  4 %. The simplex tick unit is shared with the node route and was not
  touched (2026-11-15 tick-clock follow-up).
- *PADM's own block presolves* (raw `Highs`, the 2026-11-10 scan-charged measure) were still
  uncounted: 0.44 s of a 0.93 s first block on nw04-0.1. PADM's measure is
  priced at the policy rate, the auxiliary clock at the census median, so
  one presolve constant would not serve both. Superseded by the auxiliary-LP clock follow-up: PADM
  books them with its own constant (26 policy ticks per presolve unit).

### Root completion: a pool clamp costs two only incumbents; the follower presolve is uncounted (2026-11-16)

Report: pin-node-lp report on the root greedy completion and the heuristic pool. Panel `-t 300 -j 1 -r lp-lp`, seeds 0-4,
paired (metalgearray, CPUs 0-5), base `a3fc440b8` against the greedy
completion tick-clamped at what is left of the 15 s root pool (the 2026-11-15 root-PADM
rule applied to `greedy_compute_root`).

- *The pool clamp* binds on 3 of 15 cells, every seed, and costs the only
  incumbent on two of them:
  - neos-5104907-jarama_0_100: the follower LP needs 186616 iterations,
    booked 99.7 work-s in 26-27 s of wall (the HEkk clock runs 3.75x the
    policy rate there). Cut at 15 work-s (5 s of wall) it yields nothing;
    the run ends without a primal on 5 of 5 seeds (base 54500.88-54725.36,
    gap 98.83 %).
  - supportcase12_0_100: the follower LP takes 1.4 s, the dual-selection
    LP 69488 iterations (70.9 work-s, 85-139 s of wall). Cut, the
    unselected duals violate 864-951 effective dual bounds and the point is
    rejected; no primal on 5 of 5 seeds (base -2321.75 to -2365.84, gap
    222-228 %).
  - neos-5049753-cuanza_0_100: no point in either arm; the completion's
    wall falls from 56-217 s to 49-53 s, then PADM and DVS (no point) spend
    it, so the chain stays at 54-84 s.
  - The 12 other cells take identical decisions; the clamp never binds.
- *A larger no-point allowance* (the 45 s no-point cap PADM has,
  `padm_nopoint_cap` in `root_primal.hpp`): not built; jarama needs 99.7 and supportcase12 70.9 work-s, so 45 keeps
  neither. A budget that keeps both is a third of `-t 300`.
- *Square47 is outside any tick clamp* (until the auxiliary-LP clock, which counts the presolve and the scans; see the entry above). square47_0_100's (and
  square41_0_100's) completion is one follower LP that HiGHS presolve
  reduces to empty (61591 x 95030, 27.3M nonzeros; 18 s in the first
  presolve pass): 0 simplex iterations, 0 ticks booked, 17-33 s of wall.
  With presolve switched off for that first solve (seeds 0 and 2; the
  switch is removed, the first follower solve always presolves) the same
  point costs 3562 / 5511 iterations, 1.4 / 3.1 work-s booked in 8.5 / 23 s
  of wall: the aux-LP clock leaves PRICE out (PADM counts it since 2026-11-10), so
  that LP is undercounted 6-7x. The census over the other completion cells
  (booked / wall s): bab2 0.18 / 1.09, co-100 0.0015 / 0.76, s250r10 1.25 /
  7.56, supportcase6 0.11 / 1.21, nursesched-medium 0.39 / 0.61, opm2 0.50 /
  0.70, neos-933966 0.01-0.18 / 0.14-0.22.

### PADM (alt) start states not shipped (2026-11-16)

Report: pin-node-lp report on decoupling PADM (alt) from the main run's end state. What shipped: PADM (alt) starts
from the main root run's bases after its first ADM iteration, and every
stalled PADM run stops (heuristics.md, "PADM (alt) warm start"). Root
census, 134 cells where PADM (alt) runs, against the inherited end state:

- **The state at the main run's start** (cold on a fresh instance):
  PADM (alt) wall 27.6 s against 12.2 s summed over the 134 cells (seed 0),
  five cells move, OR30x250-0.25_9.dat-0 worse (49537 vs 49236).
- **The state at the main run's last new point**: 9 of 670 cell-seeds
  move. OR30x250 worse on 3 of seeds 0-4 (+0.06 / +0.2 / +0.8 %), but
  better on 7 of 10 seeds; OR30x100-0.50_7.dat-50 worse on 2 and better on
  2 of 5 (27204 / 28827 swap). The shipped first-iteration start never
  loses OR30x100_7 (better on 4 of 10) and is neutral on OR30x250 over 10
  seeds (mean 48759 vs 48760).
- **The rule "PADM (alt) kept on 4 of 5 seeds on every cell" is not
  reachable on OR30x250**: reinstalling the main run's own end basis (only
  a fresh factorisation, no other change) already moves its point on 5 of
  10 seeds, worse on 2 of seeds 0-4.
- Stopping every stalled run without decoupling first is the penalty-stall study's
  "unconditional stop" below.

### PADM penalty stall: cost scaling, a dual re-solve, an unconditional stop (2026-11-16)

Report: pin-node-lp report on the PADM penalty stall. What shipped: a PADM run without a
point of its own stops when its iterate ignores three penalty updates,
instead of jumping to the maximum penalty (heuristics.md, "PADM penalty
stall"). Three other levers were screened on neos-1337307_0_100 seeds 0-4,
whose 1st-block re-solve at mu = 1e6 (costs 1.57e10) refactored every 2.3
pivots until the clamp on seeds 1 and 2:

- **Dual simplex for the 1st block after the jump** (temporary screen knob):
  worse. Seeds 1 and 2 still spend the whole 15 s pool, and seed 3, which
  finished its post-jump solve in 1.5 s under the primal simplex, now also
  runs to the clamp (root PADM 3.5 -> 7.0 s, `limit=ticks`). The noise is in
  the reduced costs of the unscaled LP, which the dual simplex sees too.
- **Capping the cost ratio** max |c| / max(1, max |c_F|) at R = 16 or 1024 by
  an exact power-of-2 division of the 1st-block objective (temporary screen
  knob): fixes neos (root PADM 0.9-1.1 s on all five seeds, the
  alternate-seed run then finds -201272, 300 s gap equal or better), but
  changes every post-jump solve, including those of runs that hold a point.
  The persistent instance then hands the alternate-seed run a different
  warm basis: OR30x250-0.25_9.dat-0's PADM (alt) point is worse on seeds 1,
  2 and 3 (49280 / 48827 / 49070 vs 48486 / 48486 / 48373). Fails the
  rule that no cell's PADM incumbents are worse on more than one seed of
  five. Root rows over 326 cells (seed 0) are identical to the
  unconditional stop below.
- **Stopping every stalled run** (with or without a point): the same
  OR30x250 losses, for the same reason (root rows identical to the cost
  cap on all 326 cells, seed 0). Panel (12 cells, seeds 0-4): B&B geomean
  0.997 with neos, OR30x250 0.962 at the node cap but its PADM (alt) point
  worse on 3 of 5 seeds. Keeping the jump for runs with a point leaves
  those runs bitwise and keeps the neos fix. Superseded by the PADM (alt) decoupling, which
  decoupled PADM (alt) from the main run's end state and then shipped the
  stop for every stalled run (entry above).

### Root-PADM clamp: a 2x safety factor, a per-rebuild charge (2026-11-15)

Report: pin-node-lp report on the root PADM budget overrun on neos-1337307. The fix tick-clamps every serial
root PADM block solve at 1x the remaining budget (determinism.md,
"Root-PADM work budget").

- *2x safety factor instead of 1x* (node PADM uses 5x without an
  incumbent): on neos-1337307_0_100 seeds 1 and 2 it stopped at 28-29
  work-s against the 15 s pool, which is 47-50 s of wall instead of 24-26 s.
  Incumbent (-201272) and 300 s gap (0.862 / 0.876 %) were the same as at
  1x. It buys nothing and doubles the overrun.
- *Charging the uncounted rebuild passes*: not built. On the runaway solve
  INVERT is charged at about the policy rate (1.8e8 per wall s). The rest
  of each rebuild (61 s, 21 % of the wall) and the failed iterations are
  what the clock misses, 0.58 of the wall overall. A per-rebuild term is a
  model of native overhead fitted to wall, which the 2026-10-24 tick calibration and the
  2026-10-25 pruning pass measured negative. Even kept inside PADM's measure it would move every PADM
  budget: node runs, lanes and the probe. With the clamp the overrun is 1.6-1.75x in wall and 1.0x in
  work.

### λ-probe work unit: row entries without a pair weight, and gate-constant variants (2026-11-15)

On 2026-11-15 the probe's `getPropWork` unit was replaced by `HighsDomain::getScanWork`
(shipped: row entries plus 7 entries per complementarity pair examined,
`kWorkPerTick` 0.4). Measured on the way, 19 cells x seeds 0-4 (screens
0-2), paired inside one L3 group, `-t 300`, the node caps of the 2026-11-14 B&B anatomy, against the
base after the 2026-11-15 tick rescale:
- **Row entries alone** (no pair weight; `kWorkPerTick` 0.3 = that unit's
  native median, survivor 750, explore 1.4): B&B 1.005 over all cells but two
  seed-robust losses. h80x6320d 1.033 (5 / 5, same trees): its deep
  cascades are mostly complementarity pair propagation (53 ns per pair
  examined vs 7.9 per entry, the 2026-11-15 fit of the probe's phase wall on 12
  cells), so the unit put them at a third of their wall weight, and the
  deep gate's cheap clause -- on h80x a regulator: deep work sits AT
  `kDeepShare` x `kWorkPerTick` x ticks -- admitted 63 % more deep probes
  (0 deep refutations). OR10x500-0.50_2 1.076 (4 / 5): the converted
  survivor threshold left it costly on ~50 % of the evaluations instead of
  99 %. Wall per unit spread over 12 cells: getPropWork 3.2x, entries 3.2x,
  entries + 7 x pair 2.1x.
- **Entries with `kWorkPerTick` 0.2** (decision-preserving instead of the
  measured rate), screen: h80x 1.007 (fixed), OR10x500 1.027, sento1 1.035.
- **A survivor threshold matched by mean share** sits on OR30x100's mode in
  either unit (getPropWork 128 = its mean; scan unit 940-1020 vs 980), so
  the skip flips on and off 12-24k times per run there; the shipped 700 sits
  in a gap of the per-run means (OR30x100 0.87-0.91).
- **A prefix cap on gated evaluations** would drop all of h80x6320d's
  gated refutations (positions 1024-4096 of ~1440 candidates); the shipped
  cap rotates its window instead. Under h80x's 33000-node cap the rotating
  cap still costs gap at the cap (0.914 -> 0.929 %, refutations 808 -> 94),
  but at 300 s without the cap the gap is better (0.648 -> 0.627 %, 5 / 5).
Data: pin-node-lp report on the λ-probe's work unit (2026-11-15).

### λ-probe shallow round: survivor memo, candidate history, per-evaluation budget (2026-11-14)

Census (seed 0, 18 cells, print-only instrument, trees identical to the
base on 17 / 17 completed cells): in WALL the probe is not shallow-bound.
Timed phases of a probe on the OR / sento / pb6 / general30 / lseu cells:
apply 0-2 %, first propagation round 11-26 %, deep continuation 55-70 %,
undo 16-20 %; the candidate scan is 0.4-1 %. The deep-gate study's work-unit split
(shallow round + scan 53-77 %) books the undo of the deep cascade outside
`deep_work` and does not count row-scan entries. Deep survivors carry
90-94 % of the probe wall on OR30x100 / OR5x100 / sento / pb6, deep
refutations 24-67 % on the OR10x / OR5x 0.50 cells.
- Survivor memo (skip a candidate whose last probe survived at an ancestor
  when no stack entry since touches a row of its recorded cascade and the
  cutoff is unchanged; replay the recorded work into the gates): the exact
  repeats are 30 % of the probe wall on OR30x100, 14-15 % on OR5x100,
  9-14 % on sento / pb6 / general30 / lseu, 0-4 % on the other OR cells
  (ceiling ~0.96 OR B&B geomean on the deep-gate study's 13 OR cells); in shadow mode on
  the base tree 0 of 1.24M predictions flipped. Screen vs the base build
  (seeds 0-1): OR 0.992 (same binary, knob off: 0.999), OR30x100
  0.914 / 0.931, sento 0.953, OR5x100 1.015-1.018, lseu-0.9 1.125 (nodes
  1.20, tree lottery from the skipped probes' rounding residue), controls
  1.011. Below the 0.97 continuation bar not reached.
- Refutation history / per-evaluation budget: candidates with no refutation
  in their history carry 0.4-6 % of the probe wall on 8 of 10 OR cells, and
  pairs that never refute in the run 0-4 %; a per-evaluation work cap
  drops refutations in proportion to the wall it saves (cap 1 mean node LP:
  OR30x100 64-66 % of the wall, 62-69 % of the refutations), and ordering by
  history does not change that. Round-1 deduction counts do not separate
  deep refutations either (the 2026-10-24 finding holds for the shallow round).
Data: pin-node-lp report on the λ-probe shallow round census (2026-11-14).

### Branching

**The max-product rule is the baseline, not a shortcut.** Score `|s|·|λ|`, the complementarity
residual. `pseudocost`, `probe` (probe-seeded pseudocost) and `maxminviolation` all measured
*worse* on the interdiction/general family, by large margins on some instances, with rough
parity on bmilplib. `maxminviolation` discards magnitude and ties coarsely; pseudocost is a
poorly-matched signal for complementarity. All three are kept as opt-in knobs. The external
literature on pair branching (Yu–Mitchell–Pang; Fischer–Pfetsch, for SOS1) arrives at the same
product rule independently, and adds to it rather than replacing it.

**Pair strong branching: nodes down, wall-clock not.** Depth-gated strong branching over the
top-k residual-product candidates cuts nodes substantially (≈26% sgm on the full interdiction
set, up to 71% on individual instances, correctness clean) but costs ≈21% wall-clock, because
the benchmark solves sub-second and the trial LPs are pure overhead. The win comes from
single-child domain reduction on refuted sides, not from re-picking — strong branching mostly
*agrees* with max-product's ranking, which is a confirmation of the rule. On tree/rndgraph it
is null outright: dual bounds bit-identical with and without, in 8 of 8 runs. Separately, a
rerun on tree-heavy instances found node throughput down 3–10× for an exit gap equal or worse
on every instance. Kept opt-in (status since corrected: its knob, `HBS_PAIR_STRONG`, lived only
on the experiment branch and was never merged, `ec16f4241b`; the tree has no pair
strong-branching option). The one untried refinement is an *adaptive* trigger (fire when
the tree explodes or the gap stagnates) rather than a static depth gate.

**Anchored strong-branching trials: do not re-propose.** Reusing an anchor basis across trials
(probe-style) gives bit-identical trial gains and ≈26% fewer nodes, but no wall-clock win —
the per-trial cost is genuine simplex work plus a fixed per-solve setup, not restore cost — and
it exploded 2 of 49 trees because post-episode solver state legitimately differs (degenerate-
vertex drift). Two durable lessons: strong-branching trial overhead has no removable fixed
cost, and any change perturbing post-episode LP state risks tree blow-ups on plateau-
hypersensitive instances.

**Dual-degeneracy tie-breaks are family-specific.** Re-picking within a product-tie window by
tableau-row-norm-rescaled product measured negative at a wide tie window (nodes +7.3% sgm,
some instances +80%) and a wash at a narrow one, with one real family win on
knapsack-interdiction. A family-portfolio knob at best, gated off (no such knob is in the tree:
max-product breaks equal products by list order, test `compl-branching-product-tiebreak`). The related cloud-diameter
variant was not built, because this family split is itself evidence that geometric tie-breaks
do not generalize here.

**λ-cleanup share is the noise floor.** Varying it gives 10 better / 11 worse — not a lever.

**A cleanup weight of 1.1 on satisfied pairs is a trade, not a tie-break (PR #53 bisect and review; 1.1
kept, pg5 is its accepted cost).** The 2026-10-20 air04 / ic97 study weighted the pairs the node LP already satisfies 1.1
in the λ-cleanup objective so the min-gap residual lands on branching candidates (air04,
ic97). At 1.1 the cleanup accepts up to 10 % more total gap for that, cleaned points zero
fewer pairs, and on pg5_34_50_50 the 300 s gap is 1.10x that of weight 1 on 8/8 seeds
(100k-node dual bound -12388..-12400 vs -12361 on seeds 0-2). 1.01 restores pg5 (1.01, 7/8
seeds) and keeps the air04/air05-0.1 gains (0.54 / 0.65), but gives back ic97 (0.75 vs 0.58)
and nursesched-sprint02 (1.24 vs 0.87); 1.001 loses most of the ic97 gain, 1.03 already costs
pg5. The owner kept 1.1 (2026-11-10): the two settings trade one instance class for another
and 1.1 carries the campaign-scale measurement base (`lambda_cleanup.md`, the PR #53 bisect and
review reports).

### Probing and propagation

**The probe dual-side LP skip has no sound win under the SD block.** It was worth ~14–16% on
one family before the root-aggregated SD block became the default. The block's McCormick rows
are structural coupling rows and trip the skip's soundness gate on 100% of dual forces, so it
never fires; the knob and its diagnostics were deleted. One gotcha worth keeping if anything
like it is rebuilt: coupling can be a *model* row, so such a gate must scan all rows, not just
appended ones.

**LP-futility and cap-out probe rules cost time.** Measured +10% geomean. With the probe LP
switched off, the propagation-only remainder finds more fixings, the root LP lands on a
different vertex, and the root cut loop then grinds hundreds of rounds at the same bound. Both
rules are opt-in. (Status since changed: both are unconditional constants now in
`HighsMipSolverData.cpp`, `kProbeFutilitySecs` = 30 since `8dcbc408f0` and `kProbeCapout` = 3
since `717b82b359`; their later calibration
is in [compl_probe.md](compl_probe.md).) (The root separation loop running hundreds of rounds without moving the bound
is a real finding in its own right — see [Open cautions](#4-open-cautions).)

**Complementarity probing is sound but inert without finite λ bounds — and this is
structural.** The KKT reformulation decomposes into a primal block (x, y, s in the original
rows) and a dual block (λ in the stationarity rows), coupled *only* through the pair
disjunctions. Probing λ = 0 propagates only in the dual block and s = 0 only in the primal
block, so union commits need the pair-rule bridge; with every λ unbounded above, dual-block
interval arithmetic is starved. Probing fires (55 commits on one interdiction instance, the
first technique to fire there at all) without resolving pairs or improving solves. The unlock
is finite λ upper bounds, not a better probing rule.

**Choosing duals on the optimal face for reduced-cost fixing: zero opportunity (2026-09-17).**
The idea: pick the dual on the optimal face that maximises the open pair columns' reduced costs,
so the probe's reduced-cost fixing fires more. A census on xuLarge800-2,
bmilplib_410_8, interKP-400-100-8-3 and eil33 found no open pair side that is nonbasic with a
zero dual: every open side is either already satisfied by the LP point (no reduced-cost argument
exists for any dual) or basic. Dual columns carry zero cost, so the λ := 0 side is never
nonbasic at its far bound. Opportunity appeared only on nursesched-sprint02, weish10 and
K5020W20. The census instrument, `HBS_PROBE_RCDIAG`, lives on the unmerged branch
`probe-degenerate-redcost` (commit 5e2755840), not on main. Measure the opportunity before
building the mechanism.

**Node-LP block decomposition: rejected.** Warm dual simplex already reclaims the benefit, and
the block coupling anti-correlates with tree hardness.

### Presolve

**Piece-uniform dual presolve: rejected on structure, not on implementation.** The theory is
sound — dual reductions are LPCC-valid iff their certificate holds in every branch piece — and
it would let dual fixing, dominated columns and stuffing run instead of the blanket
`hasComplementarity()` gates. It is rejected because in the KKT reformulation the only
non-member columns are the leader's `x`, and on every benchmark family `x` appears in the
lower-level rows, whose duals must be treated as free. The certificates then essentially never
fire: a large audit surface for approximately zero payoff. Revisit only if instances with a
large decoupled leader-only block appear.

**Pinned dual columns: measured, then declined.** 15–20% of dual columns are dead, but fixed
columns are already presolve's cheapest reduction, so the change was not worth its complexity.

### Strong duality, cuts, and the −R block

**Reduced-cost fixing cannot rescue a vacuous −R block — closed negative, structurally.** Of
the instances where the coverage gate refuses the block, the overwhelming majority are blocked
by lower-level *equality*-row duals, which are created free (`[-inf, +inf]`). Reduced-cost
fixing cannot reach them for two independent reasons: equality rows are never registered as
row pairs, so the tightening never visits the column; and the tightening bails on an infinite
lower bound regardless. The gate is all-or-nothing, so one free dual sinks the block
permanently — one instance has 874 of 875 links reachable and dies on the one that is not.
`row_pairs` is *not* the SD-link set, and treating it as such is the trap here.

**Term-level mixed-selection overestimators: the structural verdict was wrong, and the cuts
still do not pay.** An early sweep concluded "mixable rows = 0 everywhere". A full-collection
sweep refutes that: interdiction is 100% diagonal, so mixing is impossible there in any bound
regime, but only ~5% of general-bilevel instances are diagonal and ~14% already have a
structurally mixable row in the shipped bound regime — rising to ~44% under Slater dual bounds,
because the real blocker is unbounded λ rather than structure. The instructive part is *why*
the first verdict was wrong: it undersampled and conflated two independent blockers (diagonal
C, which no bound regime fixes, and unbounded λ, which dual bounds do). The follow-up A/B
nonetheless found the mixed cuts do not pay off on the family that unlocks most. Worth knowing
if anything revisits the structure gate: HiGHS post-presolve reports all-bounded duals on a
set of instances where the reformulation-side gate still sees unbounded ones, so presolve
derives dual bounds the gate never imports.

**Slater-type aggregate dual bounds measured negative** on the curated set in both their apply
and certificate-row forms (the row form inert, identical on every common instance). The
measurement predates both a deadline fix and a later default change, so it is no longer a
measurement of current code — but it is the reason the mechanism is opt-in. (The mechanism has
since been deleted, `93a32d42ea`, 2026-11-08; `solver_options.md` lists it under Removed options.)

### Heuristics

**`mip-lp`-aware primal heuristics: not built (2026-11-27,
[issue #104](https://github.com/thkleinert/Beers/issues/104)).** The heuristics are written
for the `lp-lp` model; under the internal `-r mip-lp` they stay off when the leader has
integer columns. Measured from existing campaign logs (434 instances, `-r mip-lp -t 300 -j 1`,
build 30022cd76c, matched `lp-lp` reference): 213 unsolved, of which 63 ran the tree without an
incumbent and 8 found the first one after 150 s. An incumbent would not close them. The 38
instances without integer leader columns are a natural experiment (the `mip-lp` model is the
`lp-lp` model there): `lp-lp` with heuristics solves the same 19 as `mip-lp` without them.
60 of the 63 incumbent-less runs are MIPLIB-derived leaders with thousands of binaries, and for
9 of them the `lp-lp` optimum already lies above the run's dual bound. The 129 runs with an early
incumbent and a large gap sit in families `lp-lp` solves outright: the blocker there is the
tree that leader integrality adds. What did ship: the gate now keys on integer leader columns
instead of the mode, so a leader without them gets the `lp-lp` heuristics
([heuristics.md](heuristics.md#mip-lp-heuristics-issue-104)). Reopen if `mip-lp` becomes
user-facing; if seeding the 71 instances with the best known `mip-lp` primal as an objective
cutoff solves about 5 more; or if a later campaign shows well above 70 runs without an early
incumbent. If reopened, start with PADM in `MIP_LP` mode (its leader block becomes a MIP), then
integer-aware completion and rounding: on the incumbent-less runs, `lp-lp`'s first incumbent
came from completion in 22, PADM in 15 and dual vertex search in 9.

**The PADM improvement round is inert on interdiction, and raising the penalty cannot fix
it.** Across 277 root-PADM attempts on an assignment-interdiction family, every one did
exactly one improvement round and all but one exited on maximum penalty. The reason is
structural: the penalty multiplies "stay complementary with the *current* λ", so when the
alternation reaches a fixed point, jumping the penalty to its maximum cements the basin it is
meant to escape. Opening at penalty 1, 64 or 1000 returns the identical point. The only live
axis is the seed, and no seed dominates — flipping primal↔dual helped two instances markedly
and *hurt* a third. Local-improvement modes are inert here (the stall happens before locality
matters) and IPM initialization is uniformly much worse. Four further in-loop mechanisms were
measured at exactly zero. Anything built here must be funded from *idle* budget: attempts cost
milliseconds on the small family but seconds on large instances, where an unbounded restart
ladder added ~18% total wall-clock re-deriving the identical point.

**Greedy completion seeds: the all-lb corner is not a completion seed, and the cap is not
split.** The greedy completion (`bilevel_greedy.cpp`, `BilevelGreedy::run`) once tried two
ready seeds, the all-lb corner first and then the supplied leader (the root LP optimum), with
the cap split evenly over the seeds still to try. That cost incumbents. The corner is an
arbitrary point: nothing makes its follower LP feasible, so its half of the budget bought a
refutation of one leader, while the supplied leader comes from a solved LP over all the
primal rows, so a completion exists there by construction. On supportcase6_0_100,
eilA101-2_0_100 and tbfp-network_0_100 (no upper-level rows, so any follower-optimal y is
bilevel feasible and the completion cannot legitimately fail) the trace was one follower
INFEASIBLE (the corner) and then TIME_LIMIT (the supplied leader, starved by the split), and
all three solves ended with no incumbent. Putting the supplied leader first alone was inert
(every seed still timed out); giving each seed the whole remaining cap fixed the starvation
but doubled the worst case (neos-5049753-cuanza_0_100: greedy-root 42.4 s -> 84.4 s, still
nothing). Uncapping the follower solve is not an option either: without the per-solve budget
greedy ran past the solver time limit (cuanza and jarama still inside greedy at 400 s on a
`-t 300` run). Every argument for the corner was an argument for the deleted bound-move sweep,
whose hill climb started there; a completion is one follower LP with no moves. So the
completion has one seed, the supplied leader, with the whole cap; the HPR fallback seed
(`try_hpr_fallback`) is solved for and runs only when that seed found nothing.

**A per-iteration pricing floor on PADM block work loses on the native node-LP tree
(dropped in the PR #53 policy bisect).** T1 (2026-10-19) charged every PADM LP block solve max(factor work,
iterations x 0.5 x nnz(A)) because native ticks leave PRICE/CHUZC free and a wide block
(nw04-0.100000, 37 x 87482) ran 165 s on a 14.5 s node budget under the PR #49 node-LP engine (PR #49 only).
Shipped in PR #53 without the pin engine, the floor overcharged ordinary blocks: the
nursesched-sprint02_0_100 root PADM 1st block (211k nonzeros) costs 0.30 wall-ticks per
nonzero per iteration, the floor charged 0.5, the first-alternation probe clamp interrupted
the solve, root PADM lost the optimum it finds in base, and the run took 1375 nodes / 81 s
instead of 1 node / 0 s (seeds 0-2 8-81x; ALL minus the floor = base on every seed). On
nw04 the floor drained the node-PADM pool (2 successful runs instead of 18 on seed 0) and
the 300 s gap was 1.94 / 1.38 / 5.76x base on 3 of 5 seeds (ALL minus the floor 0.96x
geomean). It moved no OR, interKP or control result. A pricing charge must track wall
on wide blocks without exceeding it on ordinary ones; a fixed per-nonzero floor does not
(pin-node-lp report on the PR #53 policy bisect, 2026-11, docs/determinism.md).
Why the floor was wrong: it charged every iteration as if PRICE touched all of A at a
fixed 0.5 ticks per nonzero, but row-wise PRICE touches only the support rows, so a
hyper-sparse block was billed for work it never did, and the 0.5 itself is above the
measured 0.25-0.31 policy ticks per visited entry. The 2026-11-10 honest PADM tick measure replaced it with a count of the
entries PRICE, CHUZC and CHUZR actually visit (HEkk scan work, x 0.25); see
docs/determinism.md, "PADM block solves: PRICE/CHUZC/CHUZR scan work", and
the pin-node-lp report on the honest PADM tick measure (2026-11-10).

**The honest PADM measure costs nw04-0.100000 gap; accepted (2026-11-10).** With scan work charged,
node PADM on nw04 (37 x 87482 1st block) spends what its 2 % node pool (6 s at `-t 300`)
allows, 18-28 s of block wall per run instead of 20-71 s, and the clamp stops its largest
solve at 15 s. The over-budget node runs were what found the 16595.3 incumbent, so the 300 s
gap is 1.13x the branch before seed-paired (2 of 5 seeds lose it) and up to 1.5x across
panels: the same binary and seed gave 1.42 and 1.93 % on seed 2 in different panels (within
a panel both launch orders agree), so treat nw04 deltas below ~1.5x as noise. A 5 % node
heuristic pool recovered 1 of 5 seeds (gap 0.95x). The pool stays at 2 %
(`kNodeHeurPoolFrac`, `heuristic_manager.h`):
the cost is the budget binding as written, not a measurement error.

---

### Node LP matrix bookkeeping

**Universal canonical row identities slow short-row positioned updates.**
Local serial replay controls on 2026-10-15 (`76711277fc` versus
`ddf8a95d3a`, five alternating pairs) reduced xuLarge1000-1 restore
repartition time by about 30%, but increased OR30x250's warm positioned-update
time from 8.7 ms to 17.0 ms. The added dependent CSC-to-canonical lookup is
worth avoiding on short rows. Use canonical identities only for long-row
matrices; retain direct CSC identities otherwise. These loaded-Mac kernel
measurements do not establish an aggregate solver speedup. See the
[position-map contract](internal/node_lp_ar_position_update.md#row-local-map-identities).

**Rounding-changing warm re-solve persistence: removed as inert.** Two
default-off gates from the persistent-HEkk branch were measured seed-paired
on 2026-10-16 (set50: 50 curated-espresso instances stratified by family,
120 s, `-j 1`, seeds 1-3, each seed against a same-binary control, #20 stack
`e394cf995f`; campaign `highs-bilevel-evaluation/scratchpad/stack-eval-20261016/` (REPORT.md, an-set50-seeds.txt; motherbase `results/se16-s50-*`, unfinalized)).
Perturbed-dual reuse (reuse or update the previous final rebuild's
perturbed duals) gave a pooled time ratio of 1.001 with **identical trees on
40 of 40 solved instances in every seed** and time-limit node rates of
0.988-0.991; combined with the tree-only freeze guard (below) it was again
1.001 and
40/40 identical. It fires only while the random vectors stay frozen, and
the perturbed `computeDual()` it skips is already cheap after the ordered
row PRICE. The primal delta (one aggregate FTRAN for changed nonbasic
values) gave 0.997 (per seed 0.973 / 1.011 / 1.007) while changing about half
the trees; its pooled time-limit node-rate gain of 3.7% is drayage alone, an
instance whose totals drift between identical runs. Set-level seed noise is
about 5% and time-limit node rate +-1.5%, so neither is distinguishable from
noise. The local replay controls that motivated them (warm-group CPU 0.70-0.85
with all gates) did not survive into end-to-end time. Both gates, their
counters and the relative-tolerance checker lane were removed; trace V8-V10
keep their slots as reserved values. Do not re-propose without a mechanism
that also removes a real per-node cost on the current stack.

**Tree-only frozen-randvec guard: removed, never
default.** The default guards latch random-vector freezing off for the
resident node LP once its windowed mean re-solve iteration count exceeds 24;
the HEkk backstop also samples the root's cut-loop re-solves and so latched
during the root on 4 of 5 captured traces. The knob sampled only warm tree
node solves (excluding solves from a reinstalled basis) and switched the
backstop off for that solver, which kept the tree frozen on cap6000 and ic97.
It changes tie-breaking, so trees differ. set50 (2026-10-16, 50
curated-espresso instances, 120 s, `-j 1`, seeds 1-3, seed-paired against a
same-binary control; campaign
`highs-bilevel-evaluation/scratchpad/stack-eval-20261016/REPORT.md`): solved
time 1.001, pooled time-limit node rate 1.078, but driven by ic97 (+15-23% on
every seed), while neos-950242 was 5-16% slower on every seed (its warm
solves take ~100 iterations, so both arms latch; the knob latches after 16
tree solves instead of 10, and the extra frozen solves shift the trajectory).
tl43 (2026-10-16, 40 stratified time-limit instances with a tree from
`fbbt-dualfix2-300` plus the 3 set50 time-limit ones, 120 s, seeds 1-3;
`scratchpad/followup-20261016/REPORT.md`, PR #26): time-limit node rate 1.019
(per seed 1.075 / 0.994 / 0.990), 1.009 with an early-trip fix for the late
latch, and no newly solved instance. Gains appear only where the tree stays
frozen (ic97 1.18, cap6000 1.10), which is not distinguishable from seed
noise at set level. Removed on 2026-10-17 with its external-guard hook in
HEkk/Highs/`HighsLpBackend`; the default frozen-randvec feature and both
default guards are unchanged, and the node-LP trace keeps the knob's header
slot as reserved. Do not re-propose without a per-instance mechanism that
predicts where a frozen tree stays healthy.

### Driver-round costs on the MIP side (2026-11-14)

Shipped (bitwise, no knob): the global-bound deduction of
`HighsNodeQueue::pruneInfeasibleNodes` from one open node's sides with a
hold position per side (see `HighsNodeQueue::deduceGlobalBounds`;
pin-node-lp report on MIP-side driver costs). Measured and dropped:
**The finiteness pass of `HighsLpRelaxation::lpObjectiveSum` as a
vectorisable bit test** (or of exponent field + one over the columns, the
carry reaches the sign bit exactly for inf / NaN): bitwise, 2.3x cheaper in
situ (1.50 -> 0.66 cycles per column; 3.9x in a micro), but the pass is only
0.04-1.51 % of B&B (sp98ic 1.51, cap6000 0.60, nw04 0.52, h80x 0.44); paired
triple-synchronous panel (12 cells x seeds 0-4) 1.004 on the eight targets
(sp98ic 1.019 [1.000, 1.042], lseu 1.010, the rest 0.997-1.003), controls
1.001: under the 1.02 ship rule, which no form of the pass can reach
(removing it entirely is worth <= 1.5 % on one cell). The point was finite
in every one of 2.9M calls (no fallback to the full sum). The rest of the
call (cost-vector compare and the serial HighsCDouble sum over the
nonzero-cost columns, 49-87 % of the columns on sp98ic / nw04) is 2.5 % on
sp98ic and has to keep its order to stay bitwise.
**Visiting only the columns whose global bounds changed** in the prune
sweep (a dirty set from the domain stack, which `resetGlobalDomain` clears
between rounds, plus the columns of newly linked nodes): not built; the
sweep is <= 0.4 % of B&B on every census cell (nw04 0.52 s, nexp 0.29 s per
~110-135 s; the 2026-10-30 node-queue key study measured the related key-holding-column filter at 1.000).
**A release check for repeated column sides in `link_domchgs`** (the
deduction's fallback when a stack holds two changes of one side): about
0.7 % of sp98ic's samples in the link path (one sampled pair); stacks are reduced by
construction (0 repeated sides in 19 census runs, 12 cells plus the trees of the 2026-10-31 B&B anatomy), so it
is a debug assert.

**λ-cleanup per-call simplex choice and path-keyed bases: closed, never
default.** Two levers on the pair-branching cleanup LP: choosing primal
instead of dual simplex per warm solve (`CHOOSE_SIMPLEX`, with a structural
size guard: primal only if n+m < 3000 or nnz >= 1.9(n+m)), and restarting
from the basis stored for the current path prefix (`PATH_BASIS`, 16 MiB per
worker, deepest-first eviction). Both change the λ vertex and so the tree.
set50 (2026-10-16, pre-interface build, 120 s, `-j 1`, seeds 1-3, against a
same-binary control; `highs-bilevel-evaluation/scratchpad/followup-20261016/`):
both on gave solved time 0.985, time-limit node rate 1.22, cleanup 0.82x
ms/call and 0.75x iterations/call; espresso (1 seed) 1.003/1.011 with
time-limit node rate 1.07, and some trees moved a lot (air04 10.6 -> 20.3 s).
Lungo on the LP interface (2026-10-18, metalgearray, 264 instances, 300 s,
1 seed, re-port 422771f547 vs #25 c6e59b4ffd;
`scratchpad/pr25-pr24-lungo-20261018/reports/RESULTS.md`): 238 vs 239 solved
(ic97_potential_50_50 lost after its tree grew from 108k to over 519k nodes),
SGM 0.997/0.999, cleanup 0.88x ms/call and 0.82x iterations/call, time-limit
node rate 1.003 (1.13 without two outliers). kp/interKP cleanup LPs get
slower per call (1.12-1.18x), and the guard admits nursesched's 35k x 11k
cleanup LP, where primal costs 1.79x per call. Closed with PR #24 (commits
reachable via its PR ref). Do not re-propose without a guard that predicts
per-iteration primal cost and seed-paired evidence on solved time; cheaper
cleanup calls alone did not convert into solved-time gains.

**Omitting immutable primal-snapshot validation: mixed, not retained.** On
2026-10-17, `ad2d8955cd` removed repeated finite/numeric checks of immutable
primal snapshots on top of the zero-RHS snapshot saving (`c85cad3dc0`, PR #29).
The finite-publication invariant and bitwise input comparisons preserved the
reported search work, but the extra optimization did not consistently pay.
On metalgearray, 264 Lungo instances, 300 s, four single-threaded jobs pinned
to separate L3 domains, the combined candidate reduced common-solved SGM10
by only 0.20% versus unchanged PR #23; the simpler candidate reduced it by
0.44%. Both retained 239 optimal / 25 time-limit results and identical
nodes, LP iterations and synthetic ticks on all 239 common solves. These
subpercent single-sweep differences alone do not establish a stable ranking.
Seven rotating isolated repetitions on two OR5x500 instances, including one
on two CPUs, found the extra change about 0.67-0.75% slower than the simpler
candidate in median process CPU, despite earlier selected-case gains on
2AP and OR30x250. A 10% OR loss in the combined full sweep did not recur
in those controls; its cause remains unproven. Retain only the four-line
zero-RHS profitability guard and the original reuse validation. This is a
measured profitability decision, not a correctness rejection. Raw pins,
reports and scripts: evaluation `scratchpad/overnight-node-lp-20261017/`
(`PRIMAL_V2_ISOLATED.md`, `PRIMAL_OR_REPEATS.md`, `PRIMAL_V1_FULL.md` in
`reports/`). No option or default changed.

---

## 2. Unsound reductions — do not re-enable

**Forcing a row active from an implied λ bound.** Triggering on `implColLower[λ_i] > ε` and
pinning the row active (or fixing a column slack) turns *every* instance where it fires — the
whole bmilplib family and others — from `Optimal` into spurious `Infeasible`. `implColLower`
is an implied/soft bound, **not** a committed global lower bound on λ, so hard-fixing the
complementary side from it is invalid. The same defect applies to folding the outer
stationarity fixing in on the same certificate. A sound variant must gate on a committed hard
bound (`col_lower_[λ_i] > ε`) or on derived finite λ bounds — the former is safe but
essentially never fires without finite λ bounds, which is the same dependency as probing
above. The code was removed; the fresh-interval fixpoint rewrite supersedes it soundly.

There is a second lesson buried in this entry. An earlier note claimed the rule was
"empirically inert / byte-identical". That was wrong twice over: both test binaries
dynamically linked the same `libhighs.so`, so the two presolve versions were never actually
compared, and the check script treated `Infeasible` as a pass. Both traps are now in
[Measurement methodology](#measurement-methodology).

**A scale-aware margin on the column-pair rule-2 trigger: implemented, measured, reverted.**
Requiring `> feastol · max(1, 10·λ_scale)` instead of the bare `col_lower_[λ] > feastol`, to
match the row-pair rules, had a measured cost and no measured benefit (one instance +63%
nodes; the other movers were all time-limited runs, where repeated runs on a *single* binary
spread wider than the pre/post gap). The durable part of the finding is that the derivation
behind it is contested: the evidence says "symmetric with the row-pair rules" is probably the
wrong symmetry. Anyone revisiting this should settle the scaling direction first, rather than
re-implementing the same margin.

---

## 3. Premises measured false

These were reported as defects or refactors and did not survive checking. They are recorded so
they are not re-reported.

- **A `for_each_bound_dual(f)` combinator over "four hand-written lb/ub loops".** There are 53
  references across seven files, roughly 26 mirrored sites, and about half are not loops at
  all but index decodes, which no loop combinator can serve. Of the real loops, the bodies
  genuinely differ — different constraint senses, RHS signs, row tags and pair kinds — so one
  callback would force an `is_ub ? … : …` branch into every body. What *is* shared and
  error-prone is the dual-column layout `[λ_rows | λ_lb | λ_ub]`, hand-recomputed as offset
  arithmetic at each site; that, not the loops, is the thing worth a named abstraction.
- Several suspected desyncs, budget and guard defects were measured false on inspection
  against the tree: a flags/pairs desync in `shrinkProblem`, an integral shift on
  complementarity members, duplicate `(row, col)` entries, a tick budget armed only at
  iteration 0, a wall-clock clamp on every tick budget, a missing size guard on the violated-
  pair query, and a stored-conflict check said to skip its worst case. One refutation in this
  class was itself later found to be wrong — which is the strongest argument in this file for
  re-deriving from the tree rather than trusting any entry here, including this one.
- **"The λ-cleanup auxiliary LP loses its DSE weights after a primal solve."** An
  aux-branch measurement (dual simplex at about 89 µs per iteration after a primal or
  path-basis solve against 65 µs otherwise) suggested this. On the node-LP stack with the
  sparse fast lane (draft PR #19, 2026-10-15) a per-solve diagnostic on xuLarge1000-1,
  drayage-25-23_0_100, OR30x250-0.25_6.dat-50 and enigma-0.500000 found every warm aux solve
  to be dual simplex with steepest-edge weights present at entry, no top-level primal solve
  and no DSE-to-Devex switch; only the one or two cold logical-basis solves per run start
  without weights, where unit weights are exact. Primal iterations occur only as the dual's
  own cleanup. The observation belonged to the unmerged `CHOOSE_SIMPLEX`/`PATH_BASIS`
  experiment; there is nothing to carry. (On drayage each aux call does pay a second,
  unscaled cleanup solve of 34-56 iterations with about 1 ms of setup; removing it would
  change results, not just speed.)

---

## 4. Open cautions

Not closed, and worth knowing before building on the mechanisms they touch.

**Complementarity-substituted SD candidates once cut off a true optimum, and the cause was
never diagnosed.** On a row-pair pure-integer instance, a compl-substituted overestimator
candidate converged the solve to −245.5 against a true −285.8, even though every ingredient
checked out in isolation: the RHS matched the model, C+D reconstructed the rows exactly, the
indices were global, and the McCormick underestimator algebra is standard. The suspicion is
that pair/dual semantics on the *row-pair* reformulation differ from the `λ_i·r_i = 0`
assumption the substitution relies on. The code it was observed in is gone, but the live
root-aggregation template still carries compl-substituted overestimator forms — certified as a
whole, never root-caused against this record. **Anyone building a new compl-substituted
candidate for row-pair models should reproduce that instance first.**

**Root separation can run hundreds of rounds without moving the bound,** and can overrun the
time limit (totals landing past a 300 s limit while the root LP itself finished inside it).
Pre-existing, and more visible once the root LP stopped consuming the whole budget.

---

## Measurement methodology

Learned the hard way. Every rule here exists because breaking it produced a false conclusion
that someone then had to withdraw.

- **Use `beers/check/ab_compare.py`.** It classifies per instance: both `Optimal` → compare
  objectives, and a mismatch is real; both time-limited → **no verdict**, never counted as
  agreement; status differs → investigate self-variance before blaming the
  change. Matched-budget timeout bounds/gaps are descriptive progress, not
  objective agreement. Uncontrolled timeout comparisons produced two false
  regressions in a single day. Standard performance campaigns use one feature
  run against the latest recorded baseline in the evaluation repository.
- **Build the baseline in a separate git worktree, and verify with `ldd` that each binary
  resolves its own `libhighs.so.1`.** They are shared-linked, so two binaries can silently
  share one library and the comparison then measures nothing. This has happened.
- **Internal agreement is not evidence of correctness.** Ground truth comes from an
  independent external validator (a CPLEX SOS1-KKT formulation, continuous lower level, under
  `-r lp-lp`). A sweep against it found a wrong answer that every internal check passed. Note
  also that a checking script which treats `Infeasible` as a pass will certify an unsound
  reduction as inert.
- **Before believing a quiet result from any diagnostic, prove the instrument would have
  fired had the code been wrong.** Several confident conclusions here came from instruments
  that silently never fired. The same applies to the build: a suppressed CMake configure and a
  stale binary will both report a full green test suite for code that never compiled.
- **Interpret node counts with the stopping condition.** On time-limited
  runs they measure how far the run got before its wall deadline; match
  load/budgets and do not call them a load-independent tree-size effect.
  Completed trajectories can still vary with seeds and heuristic budget caps.

---

## Deliberate parks

Real in the source, with a stated reason for leaving them.

- **Concurrency.** Non-atomic timing globals raced by parallel workers, a process-wide node-
  profile singleton, and publish-order tie-breaks on the shared incumbent. Not reachable at
  the default `-j 1`; revisit if parallel search becomes the default. (One race in this group
  *was* fixed, because it was reachable whenever the parallel greedy/PADM overlap ran.)
- **Greedy determinism.** The greedy heuristic uses wall-clock budgets rather than
  deterministic effort, so the determinism switch does not actually make it deterministic.
  Parked because it could not be demonstrated to bite: greedy does not fire on the instances
  tried, and repeated runs were bit-identical.
