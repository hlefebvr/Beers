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
HBS_PROBE_PERTURB=0 disables it (experiments only).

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
budget (HIGHS_COMPL_PROBE_TIME, 5s) is not going to pay for itself.

Note what that budget does and does not do. `HIGHS_COMPL_PROBE_TIME` is an
**entry gate**: `complementarityProbe` refuses to *start* a pass once the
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
matters. Nor is a yield-based abort the answer: `HBS_PROBE_ITERCAP`, which cuts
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
vector-compare cost (HBS_PROBE_WITNESS).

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

## Per-eval propagation (HBS_PROBE_EVALPROP) measurements (from HighsMipSolverData.cpp, probePass/evalSide)

On LP-decided regimes per-eval propagation delivers neither propagation
refutations nor stronger bounds, yet costs ~37% of the pass wall (dense-KKT
FBBT ~31ms/eval). Cross-family sweep (18 instances, 10 families): prop
refuted 0 EVERYWHERE; adaptive (mode 2) never lost a decision, cut xu probe
walls 11-34%, and under the root time budget scans further -- on
xuLarge900-1/1000-9 it found 88/135 MORE fixings and turned a 900-1 timeout
into a solve. Mode 1 is the pre-2026-07 behavior.

## Decision-cascade propagation (HBS_PROBE_DECPROP) measurements (from HighsMipSolverData.cpp, probePass/applyDecision)

The dense-KKT fixpoint after each applied decision was measured at 52% of
the xu pass wall (24.4s of 46.5s on xuLarge1000-1: 349 decisions x ~70ms
FBBT); batching (default every 8th) removes that without losing decisions.

## Z-history re-sweep ordering (from HighsMipSolverData.cpp, backgroundProbeLoop)

Re-sweeps previously reused the stale spawn-time value order -- measured
waste on xu800-2: follow-up sweeps of 588 evals/11 finds, then 252/0 twice.

## Serial-first probing decision (from HighsMipSolverData.cpp, complementarityRootProbe)

Default since 2026-07-17, measured across 14 instances / all families at
j1/j2. Rationale: the first-crossing + DECPROP levers collapsed the blocking
pass cost that motivated bg-only probing (xu800 212s -> 13s), while bg-only
probing let the tree start un-fixed and inflated it on every probe-decisive
instance (bmilplib_410_8 3 -> 185 nodes, general20-9 187 -> 550, xu600 21
-> 215, xu800 194 -> 432 + ~28% wall, xu1000 95 -> 288); serial-first
matched or beat bg-only wall on 12/14 and even sharpened xu800 to the exact
optimum. HIGHS_COMPL_PROBE_SERIAL=0 restores bg-only probing (A/B); =1
forces serial (now redundant).

## Serial probe deadline (from HighsMipSolverData.cpp, complementarityRootProbe)

Without the absolute deadline, a pass on a large pairs model ran to its
yield-stall regardless of -t: observed 355s under a 300s limit on
neos-4300652-rahue_0_100.

## Cumulative probe budget is a dead end (from HighsMipSolverData.cpp, runSetup)

A cumulative (never-reset) budget was tried to avoid the mid-eval restart
granting a full second probe pass (eil33 -j1: 5s spent twice = 10s under
restart=0). It must NOT be done: the post-restart probe pass is load-bearing
-- it drives the root complementarity separation to a fixpoint. Skipping it
leaves the LP at a degenerate vertex where root separation grinds all
maxSepaRounds without lifting the bound (eil33 -j2 with parallel probing:
root never converges). The per-setup reset is gated on compl_probe_rearm_:
the eil33 case is a CHANGED rebuild, so its re-arm is preserved.

## Parallel root pass measurements (from HighsMipSolverData.cpp, complementarityRootProbe)

HIGHS_COMPL_PROBE_PAR measured NET-NEUTRAL-TO-LOSS on the 4-core dev box
(xu800-2 pass: serial 13.0s, k=2 14.4s, k=4 17.5s -- dense-KKT probe LPs
are memory-bandwidth-bound, so workers starve each other; decisions/results
identical, 274/274 merged). Opt-in for hardware whose bandwidth actually
scales with cores (multi-socket / wide memory); do not enable by default
without re-measuring there.

## Mid-search probe passes: instance-dependent sign (from HighsMipSolverData.cpp, HIGHS_COMPL_PROBE bitmask)

Mid-search passes (bit 3) are opt-in: their cutoff-valid decisions reshape
the tree with instance-dependent sign (interdiction40-7 bound 48->58 at 60s,
interdiction40-9 48->35, both reproducible).
