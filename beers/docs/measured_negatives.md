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

### Paced root PADM runs (2026-12-14, issue #448, PR #450)

**Rule tried.** Root PADM runs on a MIP 1st block may together have spent at most the work the
solve has done so far (synthetic ticks: presolve, root LP and everything after). A run that
reaches that mark pauses between two alternations and waits; every later callback (root
separation rounds, end of the root, dives) continues it up to the new mark and offers its
newest point when the callback's injection is free. The final form kept one paused run (a
second root pass or a restarted root continues it), charged every part like the first, and
paced on ticks in both modes; while a run waited, the lifted and alternate-seed runs were not
made and node PADM (same instance) waited. Code: branch `archive/padm-paced-root-v2`, measured
at its tip 2d36754ad2 (the pacing code of 7fcf57eecb on the repeat removal of #460).

**Headline** (`-r mip-lp -t 300 -j 1`, seed 0, 89-instance panel of #428 and #447; one paired
run base fd1a5f1736 against the repeat removal of #460 plus pacing, on an idle machine, the 59
instances solved in both arms): wall 0.866 (shift 10), bmilplib 0.444, xuLarge 0.846, general
0.991, interKP 1.005; root PADM charged 431 -> 315 effort seconds, node PADM 304 -> 235; time
to the first incumbent 2.9 -> 1.6 s. On the 30 runs unsolved in both arms (the same machine,
against the repeat removal alone) root PADM charged 589 -> 552 effort seconds: on hard
instances the work is deferred, not saved.

**Where the wall time goes** (paired against the repeat removal alone, block-solve traces;
seconds, change of total = root PADM + node PADM + rest):

| instance | total | root PADM | node PADM | rest | paced run ended |
|---|---|---|---|---|---|
| bmilplib_210_2 | -5.7 | -5.3 | 0 | -0.3 | paused |
| bmilplib_310_10 | -9.2 | -9.2 (1 alternation instead of 26) | 0 | +0.1 | paused |
| bmilplib_360_4 | -1.4 | +0.5 | -10.5 | +8.6 | paused, with a point |
| bmilplib_460_1 | -21.9 | -12.5 | -5.5 | -3.9 | paused |
| comp21-2idx_0_100 | -11.8 | -12.1 | 0 | +0.3 | paused |
| xuLarge500-4 | -32.3 | -9.9 | -20.4 | -2.0 | paused |
| xuLarge500-6 | -25.7 | -15.0 | -10.5 | -0.2 | paused |
| xuLarge700-9 | +4.1 | +0.2 | +4.3 | -0.5 | finished |
| general20-30-20-20-20-8 | +7.3 | 0 | +0.2 | +7.1 | finished |
| general30-30-30-20-20-4 | +21.1 | -0.1 | +0.5 | +20.6 | finished |
| plusBCPIns_15_9_4 | +11.2 | 0 | 0 | +11.2 | finished |
| interKP-200-100-3-2 | +3.3 | 0 | -0.1 | +3.3 | finished |

Over the 13 solved runs of that set: total -69 s = root PADM -71, node PADM -42, tree +44. The
gain comes from runs whose solve ends while the run is paused (its remaining alternations never
run): 25 of 60 solved panel runs end so (bmilplib, xuLarge500-4/-6, comp21, mine-90-10_50_50,
milp_30_30_30_2310_10_29, lseu-0.1, ...). About 40 % of it is a side effect: node PADM waits
while a run is paused, so on those runs it never runs at all. Later slices do not make cheaper
block solves (wall per block solve xuLarge500-4 2.55 vs 2.59 s, bmilplib_360_4 1.36 vs 1.40 s),
and the charge per wall second is the same in root and tree slices (0.59 vs 0.64); the charge
falls less than the wall because the solves not made are charged at 0.59-0.96 of their wall.

**What it cost.** On the 26 solved and 11 unsolved runs that pause and later finish, PADM's
points arrive later: general20-30-20-20-20-8 and general30-30-30-20-20-4 get their second point
in the first separation rounds instead of the root table (more nodes on 3 of 4 and 2 of 4 seeds
1-4, all solved); on K5050W12.KNP PADM no longer contributes (CLNS finds the optimum). Unsolved
runs, same machine: primal bound better on pg5_34 (-11 527 -> -12 262) and mine-90-10_0_100,
worse on exp-1-500-5-5 (+7.5 %), nw04-0.1 (17 882 -> 18 934), tbfp-network (64.42 -> 65.42) and
OR5x500-0.25_2 (+0.09 %). Under `-r lp-lp` the 72 exact-row networks (MIP 1st block) stay solved
with the same optima, 40 change their trees, time 1.004 (`rndgraph-*` 1.020, `tree-*` 0.939);
runs restarting from the tree `rndgraph-*` 8 -> 5, and rndgraph-50_1-3-3_002 restarts on none of
the seeds 0-9 (the test of the capacity-link remap at a tree restart lost its restart). The
literature preset has no MIP block under `-r lp-lp` and was unchanged (31 instances).

**Why not shipped.** It is a second behaviour for MIP blocks, not a parameter of one: root PADM
would run as one chain on LP blocks and as a split chain (paused runs, skipped lifted and
alternate-seed runs, waiting node PADM, lanes unpaced) on MIP blocks. Owner decision: the
budget question goes to issue #461.

### Cheaper and fewer PADM MIP block solves (2026-12-14, issue #448)

Issue #448 asked for the cost of root PADM on MIP blocks under `-r mip-lp` (1831 s over the 434
against 167 s before #420; bmilplib 4.06x, xuLarge 1.21x). A census of the block solves
(`-r mip-lp -t 300 -j 1`, seed 0, 14 instances, a temporary per-solve split of the block MIP's
wall time) found where a block solve goes: presolve 23-58 % (bmilplib 23-49 %, xuLarge500-4
54 %), separation 23-44 % (cvs16r128-89_50_50 78 %, 56 % of it mod-k), the root LP 2-6 %, the
tree 2-23 %; 2 to 15 root restarts per block solve, each a presolve and a root again
(xuLarge500-4 15.1, bmilplib_310_10 8.3). The charge per LP iteration books 0.49-0.84 of the
wall time on bmilplib and xuLarge and 1.5-2.0 on interKP, lseu and mine-90-10. Between two
solves of a block only the costs change (and the objective cut's right-hand side in an
improvement round); 4 to 14 of 11 to 30 block solves of a run repeat the previous solve
exactly; the partial minimum is now declared without them ([heuristics.md](heuristics.md),
"Partial minimum without the confirming alternation").
A run needs 9 to 11 alternations for its first point (penalty 16 or 32 at that point, from 1 in
doublings, two alternations per penalty); the improvement round after it starts again at 1.

Measured and not shipped:

- **Switch generic MIP machinery off in the block** (seed 0, 16 instances, before the repeat
  removal; one binary, the option set in the block): no restarts (`mip_allow_restart=false`)
  0.899 of the wall time, no presolve 0.866, no generic separators 0.848. Each changes which of
  a block's optima the solve returns, and with it the run: interKP-500-100-3-1 goes from 1 node
  to 17 (no restarts) and 108 (no separators, 69.7 -> 78.0 s), bmilplib_460_1 and _110_1 change
  their trees, mine-90-10_50_50 ends its PADM run after one block solve without presolve. The
  saving per solve (10-15 %) is smaller than the repeat removal's and comes with a different
  basin on every instance; not shipped.
- **Count presolve, restarts and separation in the work charge.** Not built: the MIP presolve
  inside a block solve counts no work (only the LP presolve of `Highs::run` does), and the
  separators count none, so it needs new counters in the MIP solver; and the charge is a fit
  that already ranges 0.49-2.0 of the wall time. Adding the presolve share would lift the
  under-charged bmilplib and xuLarge blocks and leave the over-charged ones where they are.
  Where the budget binds (xuLarge, limit `ticks`) it would shorten PADM; on bmilplib it binds
  nowhere (limit `none`).
- **Scale-aware opening penalty, on a seed panel** (the #433 candidate, on top of the repeat
  removal; one binary, seeds 1-4, 5 instances). Why it cuts alternations: the
  low open (penalty 1) needs about two alternations per doubling before the strong-duality term
  binds (first points at penalty 16-32 after 9-11 alternations); the scale-aware value
  (64 x the upper-level over the lower-level cost scale) starts there. The 89-instance panel
  at seed 0 (before the repeat removal): 59 of 89 solved in both arms (one flip each way),
  root PADM charged 1126 -> 933 effort seconds, bmilplib 0.670, but the primal bound at the
  limit is worse on 9 of the 11 unsolved runs that differ (nw04-0.1 17 352 -> 29 292,
  air03-0.9 778 028 -> 937 328, neos-686190 7 250 -> 13 739, tbfp-network loses its incumbent).
  On seeds 1-4 the one lottery instance turns: general30-20-10-20-20-9 is solved on 3 of 4
  seeds with the scale-aware open against 1 of 4. The losses do not: nw04-0.1 ends at
  24 122-37 622 instead of 17 166-18 178 on 4 of 4 seeds, air03-0.9 at 874 796-937 328 instead
  of 715 938-778 028 on 4 of 4, milp_30_30_30_2310_10_29 takes 9.2-15.7 s instead of 2.0 s on 4
  of 4 (PADM's point lost). The low open lets the 1st block move the leader towards its own
  objective before the penalty pulls it to a bilevel feasible point; the scale-aware open
  finds the point next to the root point. Not shipped.
- **Improvement round from the penalty of the point** (an improvement round opens at the
  penalty its run's best point was found at instead of 1): first points unchanged, 0.959 of the
  wall time on 10 instances, trees identical; root PADM 86.9 -> 80.8 s. Too small to carry a
  rule.

### Root PADM with a MIP block and a point in hand (2026-12-13, issue #428, PR #447)

The review of #433 proposed to skip a root PADM run whose 1st block is a MIP when the run starts
with a point in hand (from DVS or a completion), and to leave the improvement to node PADM;
a weaker form ran one block alternation only. Both were measured on the 64-instance `-r mip-lp`
panel of #433 plus 25 instances of the families the rule touches (cvs16r128, sorrell3,
reblock115, five more xuLarge, bmilplib_60_10, interKP, miblp, 2AP05, rndgraph, tree, T1, OR,
air03, plusBCPIns), `-t 300 -j 1`, seed 0, base 1e32dbb310, the three arms of an instance at
the same time on one L3 group of an idle machine.

| arm | solved | time on both solved (shift 10 s) | root PADM charged | node PADM charged |
|---|---|---|---|---|
| base | 59 of 89 | 1.000 | 1126 | 714 |
| skip with a point in hand | 59 | 1.002 | 1029 | 714 |
| one alternation with a point in hand | 59 | 0.991 | 1102 | 713 |

Why it does not pay:

- **The expensive runs are not runs with a point in hand.** The solver's point in hand
  (`RootHeuristicPass::have_point`) is a point within 50 % of the root dual bound. The DVS
  points of bmilplib_360_4/_460_1/_210_2 and of the xuLarge instances are further off, so their
  root PADM runs are no-point runs, which the allowance rule of #433 already governs; the rule
  does not touch them (their trees and PADM work are unchanged). It fires on bmilplib_160_1 and
  _210_8 (4.7 -> 0.4 s and 19.0 -> 2.7 s, the same on seeds 1-3), seymour1, sorrell3 (178.6 ->
  165.4 s), irp and eil33, none of which gains a better point.
- **Runs that start with a point are mostly cheap and productive.** In the 2026-12-12 campaign
  127 root PADM runs with a MIP block started with a point (any root candidate before PADM);
  81 improved it. Of the 79 that took at most 1 s, 71 improved it, often to the final optimum
  (interKP, 2AP05, interdiction, rndgraph); of the 39 that took over 5 s (745 s together), 7 did.
  LP blocks under `-r lp-lp` show the same split: 102 of 186 runs of at most 1 s improve, 3 of
  19 above 5 s (203 s). The yield follows the cost of the run, not the block type, so a rule on
  block type and a point in hand removes the productive runs with the waste.
- **What it costs.** interKP-500-100-3-1 1.15-2.1x on seeds 0-3 (70.0 -> 145.4 s at seed 0;
  PADM's root point is the optimum and closes the tree at node 1), interKP-300-100-2-1 and
  interKP-200-100-3-2 slower on most seeds, OR5x500-0.25_2.dat-100 115127 -> 115227 and
  tbfp-network_0_100 64.42 -> 65.42 at the limit. plusBCPIns_15_9_4 moves both ways across seeds.
  The one-alternation form keeps fewer of the losses (interKP-500 1.15-1.4x) and saves less.

A rule that skips expensive runs only would need a cost threshold, a constant without a
mechanism; not built.

### PADM budgets for MIP blocks (2026-12-13, issue #428)

Issue #428 shipped three rules that take the LP-block margins off PADM's MIP blocks
([heuristics.md](heuristics.md), "PADM with MIP blocks"). Four further candidates were
measured on the same 64-instance `-r mip-lp` panel (`-t 300 -j 1`, seed 0), each on top of the
first two rules (the clamp inside the block, node factor 1) or of all three. Charged PADM work is
deterministic; wall times on the development machine were taken under other users' load and
are not compared across batches.

- **No no-point allowance for MIP blocks** (a MIP-block root run gets the pool left from the
  start). Root PADM falls further (xuLarge500-4/-6 and -7: 15-17 instead of 17-45 effort
  seconds), but the points some runs find inside the allowance are lost: mine-90-10_0_100 ends
  at -3.68e8 instead of -3.80e8, neos-686190_0_100 at 13290 instead of 7250. The shipped rule
  ends the allowance at the first point and keeps both.
- **Scale-aware opening penalty for MIP blocks** (skip the low-open ramp, whose every doubling
  is a MIP solve). bmilplib and xuLarge root PADM halves (bmilplib_310_10 25 -> 6 s,
  xuLarge500-4 141 -> 57 s), but the basin changes everywhere: general30-20-10-20-20-9, one of
  the instances #420 newly solves, goes from 2.10M nodes (Optimal) to 3.32M (time limit),
  milp_30_30_30_2310_10_29 loses PADM's point (937 -> 12 310 nodes, 3 -> 27 s), nw04-0.1 ends at
  37 058 instead of 17 352. Rejected: a lottery, not a budget. Re-judged on seeds 1-4 in
  issue #448 (above): the general30-20-10-20-20-9 loss is the lottery (the scale-aware open
  solves it on 3 of 4 seeds, the low open on 1), but nw04-0.1, air03-0.9 and
  milp_30_30_30_2310_10_29 lose on every seed, so the rejection stands.
- **Stop a MIP-block run after 8 alternations without a point.** bmilplib root PADM falls by
  60 % (bmilplib_360_4 32.6 -> 9.9 effort seconds) with every #420 gain on its tree, but
  milp_30_30_30_2310_10_29 loses its point (found after 9 alternations; 937 -> 12 310 nodes), and
  the points of bmilplib and xuLarge500-4 come after 9 to 17 alternations, so the count decides
  which instances keep a point. Not shipped: the 8 is a dial, not a mechanism.
- **Cap the improvement rounds at 1x or 4x the work to the first point.** Saves about as much
  as the shipped rule (root 977 and 1111 against 926 effort seconds) but changes trees of the
  #420 gains (general20-30-20-20-20-8: 639 301 -> 683 848 nodes at both, general30-30-30-20-20-4 at 1x) and
  adds a ratio constant.

Not built: a charge that counts a block MIP's presolve, restarts and separation work. The charge
per LP iteration misses them (xuLarge500-4: eleven root restarts per block solve; cvs16r128-89:
40-50 % of a block's wall time in the mod-k separator), so the ordinary budgets bind late on
such blocks. Counting them needs work counters inside the MIP solver; switching the generic
separators off in PADM blocks would change every block's MIP and was not measured.

### Face-canonical point of the root LP as a root heuristics' seed (2026-12-12, issue #424)

The root heuristics (greedy completion, then PADM) read the root LP vertex, and which optimal
vertex the root LP returns depends on its pivot path. The minimiser of the branching rule's
generic face objective over the root LP's optimal face (`faceCanonicalPoint`) is independent
of that path, so it was tried as the seed on the twelve multidimensional knapsack interdiction
instances of #413 (`-r lp-lp`, seeds 0-4, root only), against the seed that ships, the optimum
of the plain LP (the presolved model without the strong-duality rows):

| seed of the first pass / of the second pass | mean gap of the root incumbent to the optimum | root incumbent optimal |
|---|---|---|
| root vertex / first LP vertex (the ports head) | 4.86 % | 10 of 60 |
| face point (dual-side objective) / first LP vertex | 4.91 % | 10 of 60 |
| root vertex / face point (dual-side objective) | 3.79 % | 9 of 60 |
| root vertex / face point (primal generic objective only) | 3.74 % | 9 of 60 |
| root vertex / plain LP optimum (ships) | 0.78 % | 40 of 60 |

The face point is a point of the same optimal face, with the same fractional leader decisions
the vertices have; independence from the pivot path alone does not give PADM a better basin.
The plain LP's optimum has none of the strong-duality rows, and PADM from it finds the optimum
at the root on eight of the twelve instances, on every seed.

### Root complementarity cuts taken back when the root loop leaves the bound unmoved (2026-12-07, issue #301)

The root intersection cuts (`bilevel_compl_root_cuts`, default on) win and lose on different
instances. A census on one binary (9e0ce0ca2e, 434 instances, 300 s, one thread, seed 0, cuts
on against `-o bilevel_compl_root_cuts=off`) sorts the 196 `-r lp-lp` instances whose trees
differ by what the cuts do to the tree's starting bound:

| what the cuts do | instances | time on / off (s) | shifted geomean off/on | nodes on/off | LP iterations per node on/off |
|---|---|---|---|---|---|
| close the root (lotsize_0_100, neos-3627168-kasai_0_100; mine-90-10_50_50 infeasible in the first round) | 3 | 4 / 608 | far above 1 | -- | -- |
| lift the bound | 49 | 2224 / 2182 | 0.988 | 0.83 | 1.17 |
| leave it unmoved, node LPs dearer | 53 | 6499 / 6516 | 0.968 | 0.84 | 1.25 |
| leave it unmoved, path only | 91 | 14041 / 14003 | 0.987 | 1.01 | 0.98 |

Under `-r mip-lp` the census (242 against 238 solved, off/on 1.043) shows the same unmoved
class paying in the tree: on its 87 instances with dearer node LPs the cuts halve the nodes
(0.44) and win 1.124 (weish11.dat-50 6.9 s against 124 s, plusBCPIns_15_9_4 3.6 s against 108
s, trento1_0_100 1.5 s against 47 s).

An unmoved bound is the dual degenerate case: an intersection cut cuts off the root vertex, the
re-solve moves to another vertex of the same optimal face, and the bound-stall exit ends the
loop after five such rounds (`rootSeparationLoopStep`). The cuts stay: the tight ones as LP
rows (`removeObsoleteRows` drops only basic rows), all of them in the global pool, from which
node separation rounds bring them back into node LPs and pool propagation uses them.

Seed panels (5 seeds, both arms, same binary) separate real effects from reseeds. Real wins:
the generalized-interdiction family (1.15 over its 45 instances; 1.51 on the nine largest
census wins, nodes 2-5x fewer on every seed), neos-4722843-widden_50_50 (1.50; with an unmoved
bound), mine-90-10_50_50 (4.9, the cuts prove infeasibility before the root's no-point DVS
runs), ic97_potential_0_100 (on 118 s and 4 of 5 solved, off 181 s and 3 of 5; the census loss
is seed 0's). Real losses: plusBCPIns_8_7_* (0.75 as a family), 2AP05-18 (0.59), lseu-0.900000
(0.61), enigma-0.500000 (0.80), all with an unmoved bound and 20-40 % more LP iterations per
node; interdiction40/45/55 (0.78, a few hundredths of a second each, with a moved bound).
Reseeds: nursesched-sprint02_0_100 (seed 0 loses 58 s against 15 s, seed 1 wins 13 s against 25
s; the cut vertex changes what CLNS finds) and mod010-0.500000 (off solves 1 of 5 seeds, on 0
of 5; with the cuts CLNS finds a better incumbent at the root, so the incumbent restart that
solves seed 0 without them never triggers).

**The gate measured.** When the root LP objective at the end of the root is no higher than
where the cut loop started (relative 1e-6, the bound-stall tolerance), the cuts the loop added
are retracted from the LP and the global pool before the tree starts (pool slot generations
tell them from earlier pool cuts). Two placements: at the end of the root, and right after the
loop, before the root heuristics, with the separator muted for the rest of the root. On every
`-r lp-lp` instance whose trees differ and that solves in under 120 s in either arm (121
instances), 5 seeds, against default-on (shifted geomean, shift 1 s): both placements 0.961;
604 = 604 solved (603 for the early placement); 0.80 against cuts off. By family: 2AP05 0.872,
enigma 0.649, lseu 0.746, plusBCPIns 0.844, general 1.000, interKP 0.987, lotsize and kasai
kept; but neos 1.064 (end placement) and eil 1.068 (early placement). The neos loss is
neos-950242_0_100: identical 47-node trees, 20.8 s against 16.0 s (slower on 4 of 5 seeds),
because the tree takes about 30 % more LP iterations without the unmoved cuts. On the 60
instances where it fires, the gate takes the time from 1.030 of the cuts-off arm to 0.992 and
LP iterations per node from 1.10 to 1.03 of it. Under `-r mip-lp` (end placement; 3 seeds, 96
instances whose trees differ and that solve in under 120 s in either arm): 1.018 against
default-on, 287 = 287 solved (cuts off 281), 0.92 against cuts off; 2AP05 0.871, lseu 0.513,
weish 0.817, but BCPIns 16.5 (one instance), interdiction 1.56 (interdiction40-2 loses its 3x
win from the cuts) and plusBCPIns 1.44 (plusBCPIns_15_9_4: 26 s with the cuts, 147 s with the
gate, 134 s without the cuts; the gate fires on every seed).

Why it does not ship: a cut that leaves the root bound unmoved can still make node LPs cheaper
(neos-950242_0_100), the tree smaller (interdiction40-2 under `-r mip-lp`), or the model a pair
restart rebuilds smaller (BCPIns_10_9_1.txt_trad.txt_K10: with the cuts in the pool the first
rebuild drops 9 of 345 nonzeros, without them it keeps all 345, and the tree grows from about
23 000 to 2.2 million nodes, geometric mean of 3 seeds). Nothing the root sees tells those
apart from cuts that only cost (2AP05, plusBCP, lseu, enigma under `-r lp-lp`), and the family
rule (no family above 1.05 on the seed panel) fails for both placements under `-r lp-lp` and
for the end placement under `-r mip-lp`.

Variants measured or ruled out alongside:

* **Retracting from the pool every loop cut that is slack at the final root LP** (the
  `-r lp-lp` panel, 3 seeds): 0.981 against default-on, but lotsize_0_100 469 nodes against 93
  (1.70x) and one solve fewer: the tree uses pool cuts that are slack at the root.
* **A stricter efficacy floor** was not run: efficacy measures the distance of the cut from the
  root vertex, and on a dual degenerate face a deep cut moves the vertex without moving the
  objective, so it cannot see the case the gate is about. A bound-stall exit after one round
  instead of five is measured in `boundstall-k1-300` (solver_options.md: it loses lotsize).

Data: report `compl-root-cut-gate-20261207.md` (pin-node-lp reports) and its directory.


### Guessed-cutoff allowance divided by the asynchronous tree's workers (2026-12-07, issue #278)

At `-j >= 2` the guessed-cutoff sub-MIP runs on worker 0 while its allowance is a tenth of the
LP work of all workers, so a call lasts about k/10 of the elapsed time, during which worker 0
holds no pause and nothing syncs (up to 134 s of calls in a 300 s run of interKP-400-100-4-3 at
`-j 4`). Dividing the allowance by the number of workers keeps the call's wall time at the
one-thread share. Measured against the shipped allowance under `-r mip-lp` on a 48-core machine
(report `guessed-cutoff-threads-20261207.md`):

* `-j 4`, 9 instances, seeds 0-7: 1.018 in shifted geometric mean, 72 = 72 solved; mod010-0.100000
  1.351 (hits 11 -> 5 in 15 calls), general20-20-20-20-20-8 1.219, K5050W15.KNP 0.854.
* `-j 8`, 4 instances, seeds 0-7: 1.053 against develop where the shipped allowance gives 1.010;
  weish11.dat-50 1.258 (hits 5 -> 1), mod010-0.100000 hits 13 -> 6.

Why it loses: the hits on mod010 and weish11.dat-50 come late in a full allowance (the
schedule's own finding at one thread), so a quarter or an eighth of it turns hits into misses,
and each miss divides the next allowance by four on top. The wall time it saves sits in calls
that miss anyway, and with the calls on worker 0 the other workers keep plunging through them.

### An incumbent restart for a point the candidate one-opt improves at the root (2026-12-07, issue #285)

With the candidate one-opt (heuristics.md) on, general20-30-10-20-20-7 (`-r mip-lp -j 1`) takes
1.56M-1.82M nodes on every seed; with the option off 0.74M-1.54M, and the incumbent trigger
(restart_policy.md) fires on 7 of 10 seeds. Two rules that would give the trigger a restart there
were built with temporary switches and measured on a 48-core machine against develop 2f7c12a2b5
(time: shifted geometric mean, shift 1 s, a time limit counted as 300 s).

general20-30-10-20-20-7, seeds 0-9:

| arm | fires | nodes | time ratio to develop |
|---|---|---|---|
| develop (one-opt on) | 0 of 10 | 1.56M-1.82M | 1.000 |
| one-opt off | 7 of 10 | 0.74M-1.54M | 0.607 |
| trigger reference = the tree-start incumbent's objective before the one-opt moved it | 0 of 10 | as develop | 1.000 |
| the same, without the tree-weight cap | 10 of 10 | 1.27M-1.80M | 0.931 |
| at the end of the first root, a restart whenever the cutoff check's test passes | 10 of 10 | 0.58M-1.80M | 0.881 |

* **The reference alone never fires.**  The first tree starts without an incumbent (the one-opt
  point is found at node 0 inside it), so it has no reference.  The second tree starts after the
  stock restart at node 1 205 with reference 400 097.96 and incumbent 300 061.96, but by its first
  check 0.37 of the tree weight is pruned (the incumbent cuts the 3- and 4-unit subtrees near the
  root), above the 0.1 cap for models with integer columns.
* **A restart under the better cutoff is not what is missing.**  Develop's three stock restarts
  (nodes 1 205, 2 992, 5 739) all run under 300 061.96.  Every restarted root's probe decides 26
  sides, under 400 059.60 and under 300 061.96 alike, and with the option off the rebuild after
  the incumbent trigger comes back unchanged.  The end-of-root check passes on 29 of 94 open pairs,
  all resolved in the global domain by the root's propagation and none by its probe pass under
  the cutoff: it fires for the reason a stock root restart fires, not for the incumbent.
* **What sets the tree size is when the first point below 300 000 arrives** (53 runs: the arms
  above and an objective-bound sweep).  Either a dive finds one within the first 33 000 nodes
  (8 runs, 0.58M-0.92M nodes in all; with the option off the dive right after the triggered
  restart, at node 3 341, on seeds 2, 5, 6 and 7, which share one trajectory), or it arrives
  once the dual bound has entered the 3-unit band, at 0.52M-1.62M, and the run ends 0.18M-0.23M
  nodes later (39 of 44 runs; 0.35M-0.56M in the other five).  Trigger seeds without the early
  dive (3, 4) still take 1.09M-1.13M.
* **The rest of the gap is the same sensitivity.**  The objective bounds 300 099 and 300 181 lie
  above the node-0 incumbent 300 061.96 and change only the first root (its probe runs under the
  bound): the first point below 300 000 arrives at node 9 401 and at 1.62M, the runs take 0.83M
  and 1.84M nodes against develop's 1.79M.  Seeds barely move these trees, so ten seeds sample
  few trajectories, and the 15-25 % between the one-opt runs and the option-off runs without the
  trigger is where in the bound's climb the point happens to arrive.
* **Wider check**, 13 instances where the incumbent trigger fires (eight generalized-interdiction
  instances, interdiction45-3, K5050W15.KNP, weish11.dat-50, interKP-400-100-4-4,
  plusBCPIns_15_9_4), seeds 0-2, `-t 300`, 39 cells, same solved counts in every arm:

| arm | fires | time ratio, all 39 | on the cells where it fires | largest swings |
|---|---|---|---|---|
| reference before the one-opt, no tree-weight cap | 15 | 0.985 | 0.954 (5 better, 2 worse by 5 %) | general30-30-20-20-20-8 0.75, general20-20-20-20-20-8 1.27 |
| restart at the end of the first root | 18 | 1.062 | 1.139 (7 better, 9 worse) | general20-30-10-20-20-8 1.70, weish11.dat-50 1.30 (seed 0: 29 213 -> 884 407 nodes), K5050W15.KNP 0.86 |

Neither rule brings the cutoff anything to decide; each redraws the trajectory.  The first is
the closer call, but it fires only on the seed-swing generalized-interdiction instances, wins and
loses there, and needs the tree-weight cap removed, which protects interdiction45-3.  The candidate
one-opt keeps general20-30-10-20-20-7 as its known cost.

### Guessed cutoff one unit step below the incumbent, and a unit-count neighbourhood (2026-12-06, issue #281)

On the generalized-interdiction family under `-r mip-lp` the objective counts relaxed leader rows
in units of 1e5 (one relaxing binary per leader row, coefficient -1e5, cost 1e5) plus a fine part
far below one unit. The tree waits for a point one unit below the incumbent; the guessed-cutoff
sub-MIP guesses halfway between bound and incumbent and finds it in 1 of 182 calls. Two
unit-aware variants were measured as full solves of modified instances (relaxing binaries
outside a kept set fixed to 0), seed 0, develop a70aae8bcd. That is what a sub-MIP restricted the
same way must search, with the whole solver's heuristics on its side:

| instance | kept relaxing binaries | objective bound | first point at the target count: node / LP iterations | whole solve: nodes |
|---|---|---|---|---|
| general20-20-20-20-20-8 | the optimum's one | none | 73 471 / 534 148 | 103 023 |
| general20-20-20-20-20-8 | the incumbent's two | one unit below the incumbent (100 086) | 81 179 / 534 321 | 133 650 |
| general20-30-20-20-20-8 | the optimum's two | none | 301 212 / 2.66M | 793 962 |
| general20-30-20-20-20-8 | the incumbent's three | one unit below the incumbent (200 152) | 198 081 / 1.41M | 977 098 |
| general20-30-20-20-20-8 | the incumbent's three | the optimum (199 920) | 338 697 / 2.26M | 412 238 |

develop itself reaches the target count at node 169 093 (1.03M iterations) and 767 577 (5.4M).
Even the most favourable neighbourhood needs half a million LP iterations, while the
guessed-cutoff schedule gives a call about 5 000 once calls miss, and every call misses on these
instances. The leader's interdiction pattern moves 9 to 14 binaries between the incumbents and
the point one unit lower, so no local neighbourhood of the incumbent holds it either. Neither
variant was built; the candidate one-opt (heuristics.md) works on the points the tree does find.

### Candidate one-opt restricted to a dominant cost class (2026-12-06, issue #281)

The candidate one-opt (heuristics.md) moves every costed integer column outside the pairs. A
restriction to the dominant cost class (taken from the largest cost magnitude down while a
magnitude exceeds the sum of all smaller ones: the 1e5 relaxing binaries of the
generalized-interdiction family, and no column on any other instance of the 434) was measured
against it on the same code, `-r mip-lp -j 1 -t 300`, seeds 0-9, nine generalized-interdiction
instances, against develop a70aae8bcd:

| set | develop solved | restricted: solved / ratio | unrestricted: solved / ratio |
|---|---|---|---|
| all nine (90 runs) | 81 | 84 / 0.891 | 84 / 0.938 |
| without general20-30-10-20-20-7 and general20-20-10-20-20-3 (70 runs) | 61 | 64 / 0.880 | 64 / 0.863 |
| general20-30-10-20-20-7 | 10 | 10 / 1.020 | 10 / 1.664 |

The restricted form wins only on general20-30-10-20-20-7, plus one seed of
general20-20-10-20-20-3 (236 -> 36 s; its other nine runs keep the trees without the step). On
general20-30-10-20-20-7 the unrestricted form moves a fine leader binary at node 0. The leader row
then holds without its relaxing binary, so the first 4-unit point 400 097.96 becomes 300 061.96, and
the tree starts with a 3-unit incumbent. The incumbent trigger needs an improvement of a quarter
of the tree-start gap and never fires (0 of 10 seeds). Without the step the first incumbent has 4
units, a 3-unit point comes at node 2 700-3 100, and the trigger fires on 7 of 10 seeds. Tree
size follows it: without the step 0.74M-1.13M nodes with the trigger, 1.38M-1.54M without, the
unrestricted form 1.56M-1.82M on every seed. All of these end on the optimum or within the gap,
and the optimum as objective bound from the start gives 0.46M-0.48M nodes. The incumbent restart
check (`restart_policy.md`) leaves these trees unchanged. Outside the family the unrestricted form moves points only on
cvs16r128-89 and weish11.dat-100. The restriction needs its own detection for no measured gain
elsewhere, so the shipped step is the unrestricted one and general20-30-10-20-20-7 is its known
cost.

### Incumbent restarts that the cutoff does not decide: the variants not shipped (2026-12-06, issue #271)

**Decision: the check of the incumbent's cutoff runs once a rebuild has come
back byte-identical and while the global domain has tightened fewer than a
tenth of the column bounds past the model's; a declined check keeps the
pass's column decisions (restart_policy.md).**  A 48-core machine, `-r mip-lp
-j 1 -t 300`, develop a70aae8bcd against each variant; time is the shifted
geometric mean, shift 1 s, a time limit counted as 300 s.

| variant | cells | solved develop -> variant | time ratio | where it lost |
|---|---|---|---|---|
| check at every trigger; a check that keeps the tree moves the trigger's reference to its incumbent | 75 | 71 -> 74 | 0.933 | weish11.dat-50 seed 1: 31 s -> time limit (the reference move left the next incumbents under a quarter of the gap until the tree weight passed 0.1) |
| check at every trigger; the next check waits for a better incumbent | 170 | 165 -> 169 | 1.007 | plusBCPIns_15_9_4 1.92 (8 seeds), plusBCPIns_8_7_1 1.39 (8), weish11.dat-50 1.20 (10) |
| the same check, only after an unchanged rebuild, keeping nothing on a decline | 211 | 204 -> 210 | 0.962 | weish11.dat-50 1.23 (20 seeds), plusBCPIns_8_9_8 1.12 (20) |

On top of the last row (five instances, 75 cells, develop 69 solved):

| variant | time ratio | where it lost |
|---|---|---|
| a declined check keeps nothing (the last row) | 0.916 | weish11.dat-50 1.22, plusBCPIns_8_9_8 1.12 |
| stale stall flag at any tightened column, without the decisions | 0.945 | weish11.dat-50 1.17; the plusBCPIns_15_9_4 win goes (1.00) |
| stale flag at any tightened column, with the decisions | 0.880 | interdiction45-3 10 -> 8 of 10 solved (0.71): the applied decisions tighten a column, the flag goes stale, and the null restart follows |
| close the tree on a proof, alone | 0.916 | never fired on the five instances |
| stale flag at a tenth of the columns, without the decisions | 0.893 | weish11.dat-50 1.09 |

* **Why the stall flag alone misleads.**  It records that one rebuild came
  back byte-identical; the global domain moves after it.  On weish11.dat-50
  at seed 11 a declined restart (8 of 82 open pairs) would have rebuilt
  with tighter bounds, and its root's 215 separation rounds lift the bound
  406.27 -> 425.46; the kept tree stays near 408 for 54 000 nodes.
* **Why checks before the stall flag lose.**  A restart that resolves few
  pairs still rebuilds a smaller model and re-runs the root under the
  better incumbent's cutoff.  plusBCPIns_15_9_4 (root bound 6, the optimum)
  restarts on 10 -> 9 and 9 -> 8 with 0 of 336 pairs resolved and ends
  after 27 000 nodes at seed 0; the kept tree needs 810 000.
* **No prediction without the probe.**  Reduced-cost fixing on the global
  domain, and each pair's two side bounds stored from the last root probe
  pass, see 1 of 63 pairs on K5050W15.KNP where the restarted root's probe
  decides 13 and closes the run.
* **No pair threshold separates the panel below a tenth.**  The
  interdiction45-3 checks resolve 0-2 of 66 open pairs (3 %, above the
  stock end-of-root restart rate of 2.5 %); the weish11.dat-50 checks 4-9 of
  72-82.  The pruned tree weight and the nodes since the tree start do not
  separate gains from losses either (interdiction45-3 gains at 3 900-21 800
  nodes, weish11.dat-50 loses at 1 800-8 100, plusBCPIns_15_9_4 both ways at
  100-1 200).

### Strong-duality box by a separate propagation, presolve range kept (2026-12-05, #261, #274)

**Decision: the MIP presolve uses the tree's bound range and derives the
bounds the strong-duality block needs; the block has no propagation of its
own.**  The alternative kept the NaN range of HiGHS 1.15.1 inside MIP
presolve (a continuous column with an infinite bound got no
capacity-threshold range)
and derived the block's rows over the presolved bounds tightened by one
propagation of the presolved rows on a private domain.  Against develop on
10 seeds, mip-lp:

| family | with the separate propagation | presolve-derived bounds |
|---|---|---|
| generalized interdiction (17) | 1.020, 157 solved | 1.087, 148 solved (develop 154) |
| generalized, without general30-20-10-20-20-7 | 1.027 | 0.997 |
| knapsack interdiction (20) | 0.915 | 0.948 |
| knapsack, without interKP-400-100-4-4 | 0.932 | 0.931 |

On lp-lp the presolve-derived bounds against it were 0.993 on knapsack
interdiction, 0.996 on mixed-integer, 0.997 on satellites, 0.999 on
pure-integer and 1.000 on clique interdiction.  On generalized interdiction
its trees equal those of the NaN range alone.  The one
instance that separates the two, general30-20-10-20-20-7 (4.35x), loses
through its first incumbent, not through the bounds:

- With the presolve-derived bounds the first tree finds a 5-unit incumbent
  (500064) instead of the alternative's 3-unit one (300039), on every
  seed.  The root CLNS reaches the 1-unit optimum only from that 3-unit
  point.  From the 5-unit point it finds nothing, also with a 2 000-node
  dry limit or with half the pairs unpinned.
- With the 3-unit point as a MIP start, the presolve-derived bounds solve
  in 133k-155k nodes on 10 seeds (the alternative: 141k-156k); with the
  optimal cutoff, 150k against 145k.
- The 36 bounds that differ, applied to the alternative's presolved model
  in any subset, leave its tree unchanged (143k-180k nodes).  What moves the
  first tree is presolve's structural reductions with the bounds: one row
  pair resolved with its row active, four columns substituted out, five rows
  removed.

The solve deficit (148 against 157) is two instances at the time limit,
general20-30-20-20-20-8 (1 of 10 against 7) and general30-30-30-20-20-5
(1 against 5).  With the optimal cutoff from the start both solve in
0.43M-0.49M nodes on 5 seeds, against 0.41M-0.49M and 0.43M-0.77M with
the separate propagation: they also lose when the optimum is found, not
in the bound.

The one-instance loss is a start-point dependence of the root CLNS, not a
consumer of the derived bounds.  The simpler model, one bound range
everywhere, is kept.  Data and runs:
`benchmarks/pin-node-lp-20261018/reports/ports-dual-bound-refinement-20261202.md`,
sections 13, 14 and 16.

### Free sides of continuous columns in the LP: the scopes not shipped (2026-12-02, #247)

**Decision: on a pair model the LP relaxation keeps the model's free
sides of pair duals and of continuous columns outside every pair; pair
primals keep the domain's derived bounds
(`HighsLpRelaxation::keepModelFreeSides`).**  The infinite bound range
derives bounds on free sides that are far from the LP point; in the LP
they box the column.  The model is the presolved model: bounds that the
MIP presolve derives are model bounds and enter the LP; the rule keeps
infinite only the sides that stay infinite after presolve. The rule holds until the first restart; from then on
the LP uses the domain's bounds, because a restart's presolve may rely on
any bound its model has. Three other scopes were measured against the
develop build of 2026-12-02 (10 seeds, `-t 300 -j 1`, shifted geometric
mean of the total time, shift 1 s):

| panel | pair duals only | every continuous column | every continuous column, probe LP on the pair-dual rule |
|---|---|---|---|
| knapsack interdiction, 37 interKP, lp-lp | 0.905 | 1.003 | 0.940 |
| satellites (6), lp-lp | 1.913 | 1.163 | 1.162 |
| satellites (6), literature | 1.060 | 1.026 | 0.977 |
| generalized interdiction (17), mip-lp | 1.069 | 1.005 | 1.058 |
| clique interdiction (12), lp-lp / literature | 1.001 / 1.001 | 1.001 / 1.002 | 1.000 / 1.002 |

The shipped rule against develop 6693c1832b (same panel form): lp-lp
knapsack interdiction 0.913, satellites 1.033, clique interdiction 1.001;
mip-lp interKP 0.996, the whole knapsack-interdiction family solved on the
434 1.001, clique interdiction 0.924, generalized interdiction 1.034.

- **Pair duals only** leaves the satellites root LP 1.4-3x slower: the far
  bounds there sit on primal continuous columns outside every pair, many of
  them free in the presolved model. On satellites1-25 the infinite range
  adds 257 bounds, 236 of them lower sides, on columns that had a bound on
  the other side. The shipped rule therefore keeps a free column's upper
  derived bound when both sides are derived. That choice is measured on
  these models, not derived from their structure.
- **Every continuous column** loses the whole knapsack-interdiction gain.
  The root complementarity probe solves its forced-side LPs on a copy of
  the root LP relaxation and needs the pair primals' derived upper bounds:
  without them both sides of a pair no longer price out at the cutoff
  (interKP-500-100-1-6, seed 0: probe 0.35 s, 343 sides decided, no root
  closure, 3 nodes; with them 0.06 s, closure, 1 node).
- **Every continuous column, with the probe's LP copy on the pair-dual
  rule** restores the probe, but the knapsack-interdiction trees then cost
  about 30 % more per node with the same node counts: the node LPs need
  the pair primals' bounds as well.
- **Shipped.** Pair primals keep their bounds everywhere, which makes the
  probe special case unnecessary: probe decisions and node counts are
  identical with and without it on the 37 interKP and 6 satellites
  instances (seed 0). The knapsack-interdiction and clique trees are the
  pair-dual rule's on every panel cell, and the λ-probe counters are
  bit-identical to it on the interKP and clique trees checked.

Under the literature preset (no root complementarity probe), the pair
primals' derived upper bounds in the root LP move its vertex: on
interKP-500-100-3-1 the root LP takes 534 instead of 563 iterations at the
same value, and the tree finds its optimum later on six of ten seeds
(2.06x develop over 10 seeds; with the pair primals' bounds left out of the
LP, 1.09x). Over the 37 interKP instances the shipped rule is 0.984 under
literature against 0.995 with the pair primals' bounds left out (against
the develop build of 2026-12-02; the literature preset restarts no pair
model, so the restart part of the rule does not act there), so the pair
primals keep their bounds there too.

satellites2-60-fs_50_50 under lp-lp is 1.5x develop: the DVS run from the
root LP point fails (about 3.3 s) before the run from the leader-lifted
root point finds the optimum. The DVS run from the lifted point comes
before the run without a point, which otherwise spends its cap there
first (3.2x).

### Restarted-root vertex: the variants not shipped (2026-11-30, issue #87)

**Decision: `bilevel_mixed_pair_restarts` ships the incumbent trigger alone
(restart_policy.md).  The restart hold and the other variants below do not
ship.**  Issue #87: on `-r mip-lp`, the tree after a restart depends on which
optimal vertex the restarted root returns.  The earlier round had already
measured a "fewest violated pairs" vertex at restarted roots as a reshuffle
(16 against 16 solved, report `restart-root-vertex.md`).  The measured
mechanism is the cutoff of the restarted root's complementarity probe, so
the candidates acted on that.

Screening ran on two prototype builds, switched by an environment variable:
the first three rows on one, the last two on the other; with the policy off
the two are node-identical.  Motherbase, `-r mip-lp -t 300 -j 1`, seeds 0-5
on interKP-400-100-4-4, interKP-400-100-5-5, K5050W15.KNP,
milp_30_30_30_2310_5_25, BCPIns_10_9_1.txt_trad.txt_K10 and
l152lav-0.500000.  Solved runs of 36:

| variant | solved | where it moved |
|---|---|---|
| off (develop) | 17 | -- |
| restart hold: no stock tree restart before an incumbent, alone | 19 | interKP-4-4 0 -> 2 of 6 |
| the tree's first incumbent after a restart without one triggers a restart | 19 | interKP-5-5 3 -> 5 |
| the incumbent trigger (gap share 0.25, cap 2, tree weight 0.5), not blocked by the stall flag, alone | 25 | interKP-4-4 0 -> 3, interKP-5-5 3 -> 6, K5050W15 2 -> 4 |
| restart hold + that trigger | 28 | interKP-4-4 0 -> 6, interKP-5-5 3 -> 6, K5050W15 2 -> 4 |

**The tree-weight cap.**  The hold + trigger version went to the full panel
(62 instances at seeds 0-5, plus seeds 6-17 on the targets).  There it lost
interdiction45-3, 16 -> 8 of 18 solved.  A tree-weight cap of 0.1 for these
models (shipped) gives 11 of 18 and leaves every other instance within noise
of the 0.5 cap.

**The restart hold, measured with the 0.1-cap trigger and dropped** (owner
decision 2026-11-30, because of its cost on late- and no-incumbent models).
The hold made a due stock tree restart wait until an incumbent existed; the
restart vote then started from zero.

* With the trigger it solves 483 of 504 paired runs, against 476 for the
  trigger alone and 447 off.  The gain is interKP-400-100-4-4 (18 against 11
  of 18) and milp_30 (sgeo 22.7 against 29.2 s).  Per-seed family ratio
  hold + trigger / trigger alone (shifted geometric mean, shift 1 s): 0.905-1.019
  (geometric mean 0.971).
* lectsched-5-obj_0_100, 18 seeds: sgeo 20.8 s off and 20.6 s with the
  trigger alone, but 32.2 s with the hold (1.55x).  Six seeds run 2.9-9x
  longer.  The model finds its first incumbent late, and its early restarts
  pay: on seed 7, restarts #1 and #2 shrink it (nnz 102064 -> 100808 ->
  100805), and the run solves in 24 s.  With the hold it waits from node
  1185 to about 220 s.
* Five `mip-lp` models that find no incumbent (seeds 0-2, PR-tip build
  0997d5644e, 300 s; all time-limited).  With the hold no run restarts:

| instance | off: restarts, incumbents, dual bound | hold + trigger: dual bound |
|---|---|---|
| exp-1-500-5-5_0_100 | 9 each; 2 of 3 seeds; 508807 / 519309 / 515106 | no incumbent; 431231 / 438278 / 449272 |
| p0548-0.500000 | 2-3; none; 18691 / 19599 / 19579 | 17164 / 17148 / 17132 |
| mine-90-10_0_100 | 3-5; 1 of 3 seeds; -792.62e6 / -792.84e6 / -792.63e6 | no incumbent; -792.53e6 / -792.57e6 / -792.56e6 |
| mitre-0.100000 | 3-4; none; 115118.8 / 115133.8 / 115133.8 | 115118.1 / 115133.8 / 115133.8 |
| nursesched-sprint02_0_100 | 3-4; none; 1090 on all | 1090 on all |

  The hold costs exp-1-500-5-5 its incumbents and 13-17 % of the dual bound,
  and p0548 8-12 %.  The trigger alone equals off on all five.

**Variants not run.**  A trigger that keeps the stall flag was not run: on
interKP-400-100-4-4 the decisive trigger comes after an "(unchanged)" rebuild
on 10 of 18 seeds (11 with the hold), so the flag would block it there.

**Not tried:**

* Several optimal vertices of the restarted root, pooled (issue candidate 2).
* A central point of the optimal face (candidate 3).
* A probe pass inside the tree, without a restart, once the cutoff improves.
  The probe runs only while the tree is empty.  This variant would let the
  trigger first ask whether the new cutoff decides anything, which is the
  case interdiction45-3 needs (at most 2 new sides, then a discarded tree).
* The issue's `-r lp-lp`-only cases.  On opm2-z10-s4 and drayage-25-23 the
  pure-pair incumbent restart resolves nothing; l152lav `-r lp-lp` was 5 of 6
  solved on develop, with times 192-281 s.

Logs: runs `issue87-scratch/{screen1,screen2,screen3,full,ext,tip,tri}` on the reference machine.

### The pure-pair incumbent restart in the asynchronous tree (2026-11-27)

**Decision: not enabled.**  Issue #82 gave the asynchronous parallel tree
the stock huge-tree restart; the pure-pair incumbent trigger
(`bilevel_pair_restarts`) stays serial-tree only, so a pure-pair model (every
`-r lp-lp` model with pairs) at `-j >= 2` still never restarts.

The prototype checked the trigger, with its serial constants, after every
round of the asynchronous tree's single-worker pre-phase and at every pause
of the fanned-out tree (a buffered solution always brings a pause, and the
trigger's only input is the accepted incumbent).  Panel on the reference machine, one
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
to the asynchronous tree on this evidence.  Logs: run
`issue82-scratch/panel` on the reference machine.

### Tree-node declines: last resorts of the recovery's standalone step (2026-11-24)

Report: `beers-lp-tree-declines.md` (pin-node-lp reports). Shipped: in the standalone step of
the recovery chain, a pivot below the pivot threshold from a fresh factor, the unproven rows met
again right after a refactor, primal ratio-test entries below the pivot tolerance passed over.
Measured and not shipped (replays of dumped declined requests, node configuration):

- *The small pivot in the primal cleanup* (the dual loop's rule applied to the cleanup's blocking
  row, |alpha| down to 1e-9 from a fresh factor): it answered the two general30-30-30-20-20-3
  reproducers at the standard solver's objective, but on four dumped λ-cleanup LPs of
  neos-3754480-nidda_0_100 replayed in the node configuration it ended a verified Optimal
  4e-4 relative below the standard solver's optimum (both standard arms agree). Passing the row
  over answers the same reproducers and keeps those four declined.
- *A fourth recovery step, the primal simplex from the reached basis* (composite phase 1, then
  phase 2), for every reason: 0 of 52 solves answered on the nidda dumps that reached it; the
  basis is phase-1 optimal at once (the reduced cost that would move the void column is 7.5e-10,
  below tolD) and phase 1's ray is the dual loop's.
- *The nidda unproven class is not an engine defect to fix by a rule*: the void entry is genuine.
  Exact rational arithmetic on the dumped basis gives z_j = 1.87e-10 (relative 9.6e-11) on a
  column with an infinite upper bound; columns 284 and 334 of that LP are parallel to 1e-10
  relative in three rows, so the rows can be met with both near 1e10. The standard solver calls
  these LPs Infeasible by its tolerances (or Unknown, 156 of 211 lp-lp dumps); a claim would
  need a tolerance-relaxed or box-bounded rule, not the exact one of `beers_lp.md` section 4.7.

### Engine stalls: a warm cost-edit block, a zero-cost LP, a large probe pass (2026-11-24)

Report: `beers-lp-stalls.md` (pin-node-lp reports). Shipped: dual phase 1 when a repair meets
more than 16 large wrong signs, the dual simplex for a cold solve from the slack basis whatever
the requested method, the singleton crash of a zero-cost LP's slack start. Measured and not
shipped (replays of the dumped requests):

- *The stall window restarted after every primal cleanup* (mushroom-best's warm PADM block LP,
  whose stall declines were measured across the cleanup's iterations): 68092 iterations against
  58094; the cost was the shift path, not the stall rule.
- *The primal simplex (composite phase 1) for the zero-cost dual selection LP* of
  s250r10_0_100 (reduced 129250 rows): 133631 phase-1 iterations at the 400 s limit,
  3 ms each (full pricing); the dual without the crash 610891 iterations, 873 s.
- *The entry perturbation for that LP despite the free-column rule* (3640 free columns):
  185645 iterations, 116 s without the crash; with the crash 13359 iterations, 13 s against
  13055, 18 s unperturbed. Not shipped: the crash alone is 3.7x the standard solver's speed
  there, and the free-column rule is what the trees measured. Variants of it: the single-entry
  columns perturbed too (time limit 300 s at 191k iterations: dense FTRANs), the magnitudes
  times 10 (time limit at 217k) and times 100 (283k iterations, 234 s); unperturbed without the
  tie ladder: time limit 400 s at 280k.
- *The approximate (max-rule) weight update on the probe sides* of opm2-z10-s4_0_100's second
  pass (163759 rows; the exact update's tau FTRAN is 30 % of the pass): two dumped sides that
  reach the cutoff in 134 and 122 iterations with the exact weights end at the 200-iteration cap
  without it.

### Cold route: the -r lp-lp losses of its 434 campaign (2026-11-23)

Report: `beers-lp-cold-losses.md` (pin-node-lp reports). Shipped: the engine's dual simplex for a
cold reduced LP without costs, the standalone entry perturbation for an auxiliary LP's slack
start, the root overlay from 4 effort s, one refinement step of an auxiliary LP's optimum.
Measured and not shipped, or not a fix:

- *The cold route's reduced root LP unperturbed* (trento1, biella1): the reduced solve takes
  2.0k / 2.4k iterations instead of 6.8k / 3.8k (the standard solver 1.9k / 1.4k) and trento1's
  root vertex is near-integral (1 fractional leader value against 407; the standard solver 0-3),
  but the root completion's point is still refused (row 0, magnitude 1e10: 3.8e-6 over 1e-6).
  The refusal is the follower LP's residual, not the vertex; the refinement fixes it. An
  unperturbed reduced solve would also undo the perturbation the trees report needed.
- *Reseeding the engine's perturbation* is not a fix but a measurement: trento1 accepts the
  root completion at 1 of 5 engine seeds before the refinement and 4 of 4 after (the standard
  solver 6 of 6); biella1 1 of 5 / 4 of 4 (the standard solver 1 of 6: a lottery there too).
- *Stage 4's root PADM Unbounded on nursesched-sprint02*: the 2nd block after a penalty update
  is unbounded on the double data (a ray with c^T r = -1.06e-7 over sum |c_j r_j| = 31, from
  cost noise of 2.6e-8 in the penalty-edited costs; A r = 0 exact on all 559 rows), where the
  standard solver ends Optimal 1073 from the previous basis. Not an engine error; raising the
  improvement threshold of rayCertificate to drop it would be tuning to one ray. The tip's PADM
  path no longer meets it. nursesched's root is a vertex lottery: 1 node at 5 of 7 engine seeds
  (the standard solver 4 of 6).
- *n3seq24_0_100 (a gain that shrank)*: stage 4's switch to the approximate DSE update fires
  on the reduced root (66k rows; tau share 34 % of the exact solve): 92k -> 144k iterations,
  89 -> 161 s in the replay (the run 100 -> 193 s; the standard solver 243 s). Not changed: the
  switch rule's alternatives are in the cold-solve entry below.
- enigma-0.5 and rndgraph-80_3-3-3_002: no mechanism beyond the vertex. enigma, engine seeds
  0-6: 17.3k-37.8k nodes (geometric mean 27.2k), the standard solver seeds 0-5: 20.8k-47.4k
  (26.9k); rndgraph, seeds 1-5: 977-1714 nodes against 1142-2207.

### Cold solves: Harris wrong signs, phase-1 order, weight switch (2026-11-23)

Report: pin-node-lp report on the engine's cold solves (`beers-lp-cold-kernel.md`); panel of
65 dumped cold LPs (root LPs, SD block LPs, heuristic and PADM first solves, cleanup first
solves; 1k-43k rows), `beers-lp-replay` from slack, iterations exact, seconds on a loaded
machine. Shipped: phase 1 for the wrong signs of a slack start, the entry perturbation after a
pending phase 1, a constant Harris tolerance (0.5 tolD) in standalone solves. Measured and not
shipped, all on the standalone (cold) configuration:

- *No cost shift of Harris wrong signs, ramp kept* (0.5 -> 0.99 tolD after each refactor):
  geometric-mean iterations 0.968 -> 0.932 of the built-in solver's behind the LP presolve,
  but ex9 and neos-934278 run to the 120 s limit (105k and 190k iterations against 14k and
  22k). The wrong signs made at 0.99 tolD give negative relaxed ratios once the ramp restarts
  at 0.5: zero steps.
- *Shifting only the Harris wrong signs beyond 0.5 tolD*: the neos-933966 SD block 34.7k
  iterations (constant tolerance: 16.1k), nexp 15.9k (14.5k).
- *A constant 0.99 tolD tolerance without shifts*: ex9 11.2k (good), but the neos-933966 SD
  block 74.5k and neos-934278 41.2k iterations behind presolve (0.5 tolD: 16.1k and 38.4k).
- *Repairing the wrong signs beyond 0.5 tolD at each refactor* (ramp kept, no per-iteration
  shift): neos-933966 63.0k, neos-934278 32.0k, ex9 11.2k iterations; between the variants
  above, not better than the constant 0.5 tolD.
- *The constant 0.5 tolD tolerance also on slack starts of the node workspace* (not
  standalone): geometric-mean seconds 0.820 -> 0.838 of the built-in solver's, ex9 still at
  the limit there (its cause there is not the ramp); not shipped.
- *Exact-to-approximate DSE switch of cold solves*, shipped with a costly-iteration gate and a
  unit-weight restart. Variants: a work-unit rule (tau FTRAN work above 3x the column and
  row solves' work) misses eilA101-2's heuristic LP (ratio 2.3) while switching LPs where tau
  is a small share of the time; the switch tested on every iteration instead of only on a
  costly one switched satellites2-40's root LP behind presolve after its tau density had
  fallen (16.7k -> 41.4k iterations, 2.7x the seconds); keeping the exact weights as the
  start of the max-rule update instead of unit weights sent the mushroom-best PADM block
  (node configuration) from 14.7k to 35.7k iterations (unit weights: 11.3k).
- *The tie ladder in every standalone solve* (also where the entry perturbation took effect): ex9
  root behind presolve to the 120 s limit (33.6k iterations against 10.5k), eilA101-2's polish LP
  40.5 -> 48.9 s. Shipped instead: standalone solves keep the ladder only where the free-column
  rule dropped the entry perturbation (neos-934278 root 38.4k -> 20.6k iterations).
- *A per-solve Harris ramp* (0.5 -> 0.99 tolD over the solve's first 100 iterations, never reset):
  the neos-933966 SD block behind presolve 57.2k iterations (constant 0.5 tolD: 16.1k).
- eilA101-2's polish LP pays 18 % with the constant tolerance at equal iterations: 2.5x the zero
  steps (6.6k -> 16.5k) and denser FTRANs (24 % -> 31 % of the time), 71 -> 108 cost-rule
  refactors; neither the per-solve ramp nor the ladder removes it.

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

On the reference machine, the three arms ran sequentially on the curated 434, seeds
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

Raw logs, pins, exact commands and analysis are retained on the reference machine
for the runs `issue76-curated434-60s-3seeds-20261121`, `issue76-vacuity-full434`,
`issue76-first-restart-study`, `issue76-vacuity-study` and `issue76-quiet-check`. The prototype and its tests remain
experimental; they are not solver defaults.

### Auxiliary-LP clock leftovers: what the follow-up measured and did not ship (2026-11-16)

Report: pin-node-lp report on the auxiliary-LP clock leftovers (census: 32 cells + 190 root-only DVS
cells, seed 0; panels P1-P4 `-t 300 -j 1`, seeds 0-4, CPUs 6-11 of a
48-core machine).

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
paired (a 48-core machine, CPUs 0-5), base `a3fc440b8` against the greedy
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

### Incremental kept-state tally: what it does not reach (2026-11-16)

Report: pin-node-lp report on the incremental memory tally. The sealed
kept-state sums shipped
(beers_lp.md, section 5.4, "Incremental kept tally"): bitwise on
120 / 120 pairs, but below the class-a target, so it ships as a structural
change that removes the per-recount walk, not as a speedup.

- *Target speedup.* B&B new / base on cap6000-0.9, pg5_34, OR5x100-0.25_5
  and lseu-0.5, seeds 0-4: 0.981 with default builds, 0.986 with
  layout-aligned builds (target 0.980); cap6000 0.973 / 0.977 is the only
  cell with a win on 4-5 of 5 seeds. The walk was 1.4-2.0 % of B&B
  (`mem_s`; census: 240-450 ns per kept state); on cap6000, pg5 and OR5x100
  B&B fell by 1.7-2.2x the recount wall saved (cache lines the walk no
  longer evicts), on lseu by less than it, which still leaves the four
  cells short of 2 %.
- *Set-based lean bytes.* The bytes the released kept states add depend
  on the map order when an object outside the cache (an old row-set table,
  a live engine's base checkpoint) is reached by a released and an
  unreleased state: lean-first and heavy-first counts differ on 3 of 1119
  cap6000 recounts, 0 elsewhere. The order rule (agree, or walk in map
  order) is required for bitwise trees.
- *Seal at keep time.* A state is kept while the live slot or the cache
  holds it, so it cannot be sealed before the next recount; every kept
  state is walked once. A first draft that put every sealed group in a hash
  map paid 1.4 us per seal on pg5 (recount wall 2.06 -> 2.01 s): groups of
  one now live in the entry.
- *Not attempted:* the sweep of dead keeps and the release scan, now the
  larger part of `memCheck` (sweep 0.04-0.85 s, release 0-0.70 s per
  run); an exact sweep needs holder-death notices from tags that may die on
  another thread.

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

### Engine tick clock: no clamp, a native PRICE term, a charged cleanup lane (2026-11-15)

Report: pin-node-lp report on the tick-clock follow-up. Census: seed 0, the
same binary with
the Beers LP engine and the HiGHS simplex (`bilevel_simplex_solver=highs`) (28 cells) or the cleanup lane off
(10 lane cells); rate = charged ticks per wall second of the node-LP (or
cleanup) solves over native's on the same cell. What shipped: the node
route's tick floor is deleted, its cap stays as a constant (`kBeersLpTickCap`,
beers_lp.md section 4.8). Three variants did not ship:

- **No clamp at all** (floor and cap gone, the raw charge x 0.59). The cap
  arms only on large-LP trees and clips 65-82 % of the raw charge on co-100
  and supportcase6; without it they run 1.85x / 3.39x native's ticks per
  wall second (0.64x / 0.61x capped), nursesched-medium 0.61x (0.49x capped,
  no floor). Panel (nursesched-medium cap 1550, co-100 cap 150, supportcase6
  cap 3, h80x6320d cap 33000; seeds 0-4, against the tip): B&B 0.997,
  trees identical on the first three, h80x 0.990 as with the cap (the cap
  never cuts there). Neutral in B&B because no tick budget binds on those
  trees, so the more honest clock (the cap) decides.
- **PRICE work on the native clock** (`cumulativeScanWork` x 0.25, PADM's
  weight, added to the adapter's native effort and to the clamp's native
  rate sample). Motive: cap6000-0.9's engine charge runs 12.2x native's
  ticks per wall second. But cap6000's native node LPs average 1.41
  iterations and 206 us per LP (engine 45 us): per-call overhead that no
  tick counts. Native's scan entries there (10127 per iteration, 1.3e10 in
  the run) cover about 16 s of its 194 s node-LP wall at PADM's 1.23 ns per
  entry. With the term cap6000 comes only to 4.2x, while every other
  cell's engine / native rate drops by 3-37 % (geomean 0.996 -> 0.868 over
  28 cells; OR families 4-13 %, xuLarge900-10 37 %); the weight that would make cap6000 agree (about
  1.5) puts the OR cells near 0.6x. Panel on cap6000 (cap 800000, seeds
  0-4): engine on, trees identical 5 / 5 (B&B 0.995); engine off (300 s
  limit), synthetic ticks 2.6x, λ-probe gate closes 3131 -> 11464 per run,
  nodes 0.980-1.017, gaps equal to 0.01 %. Not neutral elsewhere by
  construction (every native tick budget moves, plain MIP included), so the
  native clock stays as it is.
- **Charging the cleanup lane's uncounted solve classes** (flip solves,
  `kOther`, installs). They add 0.17-0.36 of the lane's charge in units
  (0.83 plus 0.72 installs on nursesched-medium) and take 6-14 % of its
  wall; the uncounted rest (PRICE, ratio test, updates, edit application)
  takes 35-59 % and the lane skips native's DSE tau FTRAN (approximate
  weights), which is where its units fall short of native's ticks per
  iteration. Counterfactual rates over the 10 lane cells (geomean, median):
  tip 1.03 / 0.96; 0.59 x (iteration + flip + other) 0.81 / 0.73 (OR30x100
  0.69-0.73, sento1 0.58); the same with installs 0.81; unscaled
  iteration + flip + other 1.26 / 1.20. Each moves the lane away from 1, so
  no panel was run and the lane's charge is unchanged.

### λ-probe constants against ic97_potential's seed spread (2026-11-15)

Campaign `b625180db` lost ic97_potential_0_100 (B&B 118 -> 148 s) and
ic97_potential_50_50 (fewer nodes at 300 s), and the seed panel put both on
the λ-probe work unit's probe constants (tip / 34249b18b 1.090 and 1.174,
worse on 3 of 5 seeds). The ic97 probe-constant study asked which of those
constants moves ic97 and whether one restored
constant removes the loss. Measured on the tip `b625180db`, seeds 0-4 (0-9
for `kWorkPerTick` 0.3), both arms of a pair at the same time inside one L3
group, `-r lp-lp -t 300 -j 1`:
- **The probe is the whole effect, and only one of its decisions moves.**
  With `bilevel_lambda_probing=off` the λ-probe work unit's arm and its base build identical
  trees (10 of 10 runs, nodes and LP iterations). With the probe on, the
  survivor skip never fires on ic97 (mean deep work per deep probe at most
  304 scan units against 700; at most 54 getPropWork units against the old
  128), the gated candidate cap never binds (18-30 candidates per gated
  evaluation against 256), and `kSurvivorMinDeepWork` 980 or no cap build
  trees identical to the tip (10 of 10). What moves is the deep gate's
  cheap clause on the node-LP engine route: on ic97 the paying clause
  almost never holds (refutations are 0.01-0.43 % of deep probes), so deep
  work runs against `kDeepShare` x `kWorkPerTick` x ticks, and ic97's deep
  cascades weigh 4.0-4.75x (median 4.5) their getPropWork in the scan unit
  where `kWorkPerTick` grew 4x. The declined deep probes roughly double
  (seed 0 2824 -> 6295; seed 3 2678 -> 5267 on an identical tree). On the
  native route the cheap clause never closes on ic97 (95-315 declines per
  run in both arms) and the trees stay identical or within time-limit
  noise (B&B 1.005 / 1.000).
- **The decision buys little and moves everything.** The probe costs 2-4 %
  of ic97's B&B and makes 0.004-0.06 refutations per probed evaluation.
  Against the tip with the λ-probe work unit's three code commits undone (engine route),
  the tip is 2.253 / 1.000 / 1.039 / 1.016 (identical tree) / 1.191 on
  0_100 and 1.000 / 1.000 / 1.413 / 0.296 / 1.000 on 50_50 (faster than
  its build before the λ-probe work unit; the 50_50 loss against the old tip arrives with
  the tick rescale, whose arm alone read 1.587). Probe off against probe
  on: 0_100 0.766 (off faster on 3 seeds, 0.400-1.171), 50_50 1.406 (off
  slower, up to 4.09x). Same-tree pairs on ic97 differ by up to 8 %
  (memory-bound).
- **No constant is one-directional on ic97.** Against the tip (candidate /
  tip, < 1 = candidate faster):

| candidate | ic97_0_100 gm (w / l > 2 %) | ic97_50_50 gm (w / l) | other 10 cells gm | 12 cells gm |
|---|---|---|---|---|
| `kWorkPerTick` 0.5 | 0.957 (2 / 1) | 1.254 (1 / 1; one seed 4.64x) | 0.992 | 1.009 |
| `kWorkPerTick` 0.3, seeds 0-4 | 0.843 (2 / 2) | 0.804 (2 / 0) | 0.991 | 0.961 |
| `kWorkPerTick` 0.3, seeds 5-9 | 0.947 (2 / 1) | 0.995 (2 / 1) | 0.991 | 0.988 |
| `kDeepExploreLps` 1.0 | 1.018 (0 / 2) | 0.968 (1 / 0) | 1.004 (OR30x100 1.009-1.034) | 1.002 |
| `kSurvivorMinDeepWork` 980, no cap | identical trees | identical trees | (λ-probe work unit, 2026-11-15: 700 vs 980 OR30x100 0.87-0.91, cap h80x 0.940) | |

`kWorkPerTick` 0.3 is not a fix either: against the old campaign tip it
still loses 0_100 on 3 of 5 seeds, and over ten seeds against the tip it
wins 4 and loses 3 there; the other ten cells sit at 0.991 with mixed seeds
(h80x 0.994). 0.4 stays the measured median rate. So ic97's probe decisions
trade 700-38000 refutations per run (cheap: 2-4 % of B&B) for a different
node order, and a seed's B&B time then moves 0.30-4.6x between arms under
any constant, the probe switched off included. No probe constant can be
judged on these two cells; the campaign watch stays a seed-spread watch.
Data: pin-node-lp report on ic97_potential under the λ-probe work-unit constants.

### Forrest-Tomlin epoch gate: the det-range trigger and a fill-read extension (2026-11-15)

Census (seed 0, the node caps of the 2026-11-14 B&B anatomy of the landing
tip, `-DBEERS_LP_R131_CENSUS` build): on
neos-1337307_0_100 9019 of the node route's 16358 FT refactors are the
FT stability limit, all of them the running |det(M_t) / det(M_0)| leaving
[1e-12, 1e12] (`Tolerances::ftDetRange`), at a mean epoch length of 30.5
updates; the multiplier, bordering and dead-entry limits fire 32 / 0 / 0
times. OR10x500-0.50_2 has 1665 det refactors at 22.7 updates; air03,
mod010, l152lav and neos-686190 end their FT epochs at the 64-update cap
(builds B 1.6-3.3e5, cap overhead kappa (t S_t - P_t) at 1/4-1 of B, so
the refactorisation-trigger study's B / 16 gate keeps them there). Two
candidates, each the same binary
with a temporary switch against the tip, seeds 0-4 paired, targets =
neos-1337307, interKP-500-100-3-1, air03-0.1, cmflsp50, mod010-0.5,
neos-686190, OR10x500-0.50_2, l152lav-0.5; controls OR30x100-0.50_5,
sento1.dat-50, cap6000-0.9, h80x6320d. Ship rule (c-mech): target B&B
geomean < 0.95, no cell worse on 4 of 5 seeds, controls within 1.03.

- **Det-range trigger off**: neos-1337307 node-route engine time 0.857
  (0.785-0.985, lower on 5 / 5 seeds with trees), cycles per iteration
  0.935, refactors 0.716; B&B 0.928 over seeds 0, 3, 4, 5, 6 (0.698 to
  1.206: the tree decides), OR10x500 engine 1.065 (cycles per iteration
  1.053: the trigger pays on its short FT epochs), cmflsp50 B&B 1.026
  (1 / 2), the other targets and the controls bitwise or within 1 %.
  Target geomean about 0.997.
- **FT epochs past the cap while their appended U entries (spikes + row
  etas) stay below 4 % of F + nnz(A[:,S])** (open item 2 of the engine mode
  choice study, its fill gate):
  neos-1337307 0.898 on its three seeds with trees, neos-686190 0.925
  (4 / 1), cmflsp50 0.988 (cycles per iteration 0.916, refactors 0.52),
  air03 0.981 (0.782 to 1.139), mod010 / l152lav 0.987, cap6000 control
  0.972; target geomean about 0.97 (0.962 counting neos-1337307's root-only
  seeds as 1.0).

Neither reaches 0.95; both stay unbuilt. neos-1337307 seeds 1 and 2 spend
the whole 300 s in the root PADM heuristic in every arm (also at the
Forrest-Tomlin U-solve round's base), so they carry no tree. Data: pin-node-lp
report on adapter copies and the FT epoch gate,
`r131/tables/p2*.md`, `s3*.md`, `ft-census.txt`.

### A cheaper unproven-infeasibility decline path (2026-11-15)

The relaxed Farkas rule (the strict Farkas study, 2026-11-10) declines about
3500 enigma-0.5 node LPs per
run; native then answers Infeasible 99 % of the time, and the decline path
(engine attempt, basis sync, native re-solve) is 22 % of enigma-0.5's B&B
and about 1 % of enigma-0.9's at the node cap of the 2026-11-14 B&B anatomy.
Two levers were named in the strict Farkas study:

- **Native re-solve from the engine's basis**: already in the tree.
  `BeersLpRoute::abandon()` hands the engine's final statuses to the native
  solver on every decline, and the native proof then takes 0.08 iterations
  per decline on enigma-0.5 and 0.17 on enigma-0.9. Without the sync
  (counterfactual, print-only) native needs 12.8 and 23.9 iterations and
  1.9-2.1x the wall per decline (sento1 82 iterations, 5x). There is
  nothing left to build.
- **A second ray before declining**, i.e. the ray of every row rejected at
  an earlier basis recomputed at the final one: sound and cheap, but it
  proves 1.3 % of enigma-0.5's unproven declines and 0.7 % of
  enigma-0.9's (0 on lseu-0.5 / -0.9 and sento1). More refinement steps on
  the same ray (4 instead of 1) prove none. Same binary with the retest off
  and on, seeds 0-4 paired inside one L3 group: enigma-0.5 1.003 / 1.000 /
  1.011 on the three seeds whose tree stayed, 0.772 and 0.975 on the two
  whose tree changed (the engine's ray replaces native's as the stored
  dual proof); enigma-0.9 0.990-1.006. Reverted.

Why nothing can work at the rule: by LP duality a ray passing the relaxed
test exists exactly when the node LP stays infeasible with every bound,
structural and row, relaxed by tolP. Solving that relaxed LP per decline
(fresh HiGHS, tolerance 1e-10) finds it **feasible** for 86 % of
enigma-0.5's unproven declines, 93 % of enigma-0.9's, 41 / 41 on lseu-0.9,
20 / 20 on lseu-0.5 and 18 / 20 on sento1. Their rays have row
violations of 0.01-0.1 but a tolP term sum |z_j| tolP of the same size
(ray norms around 1e6); native's own gate (gap > tolP, independent of the
ray's norm) accepts them.

**Note (2026-11-15, the absolute infeasibility rule): the owner reversed the
relaxed rule on the node
lanes.** The engine now claims by native's standard: an absolute violation
and ray gap above tolP, in original and scaled units, after the artificial
bounds are released and a fresh factor retried
([beers_lp.md 4.7](beers_lp.md#47-the-infeasibility-rule)). Why:
86-93 % of the declined LPs are tolerance-feasible, no ray can pass the
relaxed test on them, and native prunes them anyway, so the decline path
bought nothing. Pruning is unchanged against the decline path's reference
(native warm from the engine's basis): of 46457 new claims it disagrees on
4 (0.009 %); a cold native solve answers Optimal on 87 (0.19 %). All 91 are
infeasible in exact arithmetic and tolP-loosened feasible (the
epsilon-ambiguous residue). The λ-cleanup lane keeps the relaxed rule. On
enigma-0.5 the tree moves both ways (base / new B&B 0.979, 0.946, 1.165,
1.087, 1.419; per node 1.14-1.25x cheaper). The moves come from where the
solves after a claim start (a different engine state than after a
decline, so degenerate LPs end at another basis), not from the stored dual
proof as guessed above: no conflict cuts are generated on these pair
models, and suppressing the Infeasible proofs leaves the trees
bit-identical. The remaining decline cost is native's per-solve
fixed cost (90-150 us with no iteration) and the sync (30-50 us).
Data: pin-node-lp report on a cheaper unproven-infeasibility decline path.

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

### Code-layout remedies in the Release build (2026-11-15)

Same-code layout shifts (+16 / +32 / +48 / +64 bytes through an inert pad
object linked first) against the reference binary, 12 cells x seeds 0-3,
paired inside one L3 group of a 48-core machine: B&B moves by a median 1.3 % per
cell (max 3.9 %, sp97ar), while the same binary against itself moves 0.6 %
(max 4.2 %, again sp97ar). Every tree was identical. The large same-code
swings reported by earlier rounds (the 2026-11-14 B&B anatomy's anat-vs-base
-4.8 % on sp98ic, the Forrest-Tomlin U-solve round's sp98ic 0.853 on 3 / 3
seeds) were L3-group placement: the box's four
L3 domains (CPUs 0-5, 6-11, 12-17, 18-23) move one binary by up to 25 %
when one domain is loaded and another idle. Remedies, 4 layouts x seeds
0-4 within-group: `-falign-functions=64` on the library mean 1.0015 and
`.text` +2.2 %; `-falign-loops=32` on the Beers LP sources and `HighsDomain.cpp`
mean 1.0015 (it does fix the one confirmed mechanism, `IndexedVector::clear`'s
20-byte loop straddling a cache line at 16 mod 64, worth 0.2 % of
OR5x100). Section ordering needs gold or ld 2.43+ (the box has ld 2.34);
`-fno-semantic-interposition` is already set and nothing internal goes
through the PLT after `-Bsymbolic-functions`. Nothing shipped. Rule for
bitwise levers under 1.5 % per cell: 4-5 seeds, both arms at the same time
inside one L3 group, or in-situ cycle counters; sp97ar is not a timing
cell. Data: pin-node-lp report on code-layout noise in the Release build.

### Forrest-Tomlin U-solve kernel rework (2026-11-14)

A bitwise rework of the FT-epoch U solves (`MinorUpdate::solveU`,
`BasisFactor::solveColumnFt`) behind FTRAN and the DSE tau solve, lever 2
of the list of the 2026-11-14 B&B anatomy (15-25 % of samples on air05,
mod010, neos-1337307). The
kernel gain is real in isolation, but the B&B ceiling is about 1.01 and the
panel could not resolve it: its sp98ic 0.853 (3 / 3 seeds) ran the base on
CPUs 13 / 14 and the candidate on 9 / 10 and was L3 placement, not code
(the code-layout noise study). Not shipped; the branch `feat/pin-node-lp-r118`
keeps the kernels. Data: pin-node-lp report on the Forrest-Tomlin-epoch U
solve.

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

### Per-family work measure for the engine's tick charge (2026-11-15)

Report: pin-node-lp report on the tick rescale. Goal: an engine charge that
runs at native's ticks per wall second on every tree (the deep-gate study's
engine/native rate spread was
1.0-1.9x). Census (seed 0, 28 cells, engine on vs engine off, same
binary): unscaled rate 0.70 (pg5_34_50_50) .. 3.86 (h80x6320d) .. 17.6
(cap6000-0.9, native PRICE-bound at 1.1e7 ticks/s). **No deterministic
engine counter predicts native's per-cell rate**: least squares over every
subset of up to four of the work-unit parts (factor lines, etas, live eta
entries, result entries), PRICE entries (the row entries an iteration
touches), BFRT flip solves, refactor fill, solve calls, iterations, solves,
m x iterations and (m + n) x solves is at best 6.1x leave-one-out over the
28 cells. PRICE entries alone: 1.74x leave-one-out on the 13 probe cells.
The probe-only best (flips + m x iterations, 1.20x) is fitted to native's
quirks and fails off the panel. Shipped instead: one constant
(`kBeersLpTickScale` 0.59 = 1 / the probe-cell median), which leaves
sento1 / pb6 / interKP-500-100-4-1 at 0.55-0.70x and lseu-0.9 at 1.41x.

### λ-probe deep gate re-calibrated to the node-LP engine (2026-11-14)

Hypothesis (lever 1 of the 2026-11-14 B&B anatomy): the deep gate prices a
deep probe in node-LP ticks with `kWorkPerTick = 0.1` from native rates, the
OR phase-1 nearer-start study / the h80x parent-start repair made the
engine's OR node LPs 2-4x cheaper per node while the probe did not move,
so the gate would be 2-4x too generous. Census (seed 0, 22 cells, engine on
and off, `BEERS_LAMBDA_PROBE_STATS` with the new `[lambda-probe-lp]` line):
the engine's charged ticks run 1.0-1.9x faster per wall second than native
ticks on the same box (geomean 1.58 over the probe cells; OR 0.50 cells
1.55-1.86), native work per tick on OR is still 0.10-0.12 (the calibration
holds); the per-node drop is mostly fewer ticks per node LP, which the
gate's mean node LP already sees. And a deep refutation costs 0.1-1.0
mean node LPs of work on the OR 0.50 / sento / pb6 / general30 cells
(OR5x100 2.5), so the paying clause (8) holds under any calibration; deep
work is 23-47 % of the probe's work. Screen vs the base build (seeds 0-1,
`-t 300`, no caps), OR per-cell B&B geomean: engine ticks weighted 0.676 in
the deep gate 1.015, also in the yield gate 1.014, `kDeepLpsPerHit` 4
1.009, 2 1.005, 1 1.009. `kDeepLpsPerHit = 2` against the same binary,
seeds 0-4: OR 0.996, all 22 cells 0.995, OR30x100 0.96-0.99 (none
seed-robust), lseu-0.9 0.909 (tree lottery, range 0.62-1.11); the probe's
wall drops 20-30 % on OR5x100 / OR30x100 and the dropped refutations come
back as nodes (OR30x100 up to 1.10-1.15x at 1). Ship rule (OR < 0.95) not
reached; constants unchanged. Data: pin-node-lp report on the λ-probe deep
gate against the node-LP engine's cost.

### Call-path cost of the engine split (2026-11-13)

The adapter and engine structure refactor (bitwise) cost 0.9 % B&B. Recovered
bitwise in the timing recovery round (pin-node-lp report on recovering the
engine split's B&B cost):
- *Splitting a hot loop into out-of-line steps is not free.* `DualSimplex::iterate`
  as 13 functions passing the iteration's state through `IterLoop` / `Pivot` in memory
  cost +0.6-0.9 % of a run (PC sampler, ic97 and sento1); the structure
  refactor's 3-cell quickpairs
  could not resolve it. The steps are now forced inline (`BEERS_LP_LOOP_STEP`). The same
  split of `primalPhase2` and `MinorBuilder::run` measured nothing (cold enough).
- *Protected visibility does not link here.* `-fvisibility=protected` on the Beers LP and
  adapter sources fails with GNU ld 2.34 under LTO (`R_X86_64_PC32 against protected
  symbol ... HighsLpBackend::numCols`: speculative devirtualization takes the address).
  Hidden visibility cannot cover the hot calls either: the tests and tools import 75
  engine symbols, `IndexedVector::clear` and `BasisFactor::solveRow` among them. The
  working form is `-Bsymbolic-functions` on the library link (exports unchanged).
- *Unrelated hot code pays for layout shifts.* `HighsDomain::updateActivityUbChange`,
  byte-identical, moved from 0 to 32 mod 64 and took 8 % more samples on sento1 (a hot
  block now straddles a 64-byte line), about +0.8 % of that run. Nothing was changed
  for it: any edit that moves `.text` can move it back or elsewhere.

### Epoch overcapacity: what did not ship (2026-11-12)

Shipped: retired factor epochs pinned by checkpoints sleep at the memory
check, bitwise (see [beers_lp.md](beers_lp.md#34-checkpoints-and-epoch-sleep);
pin-node-lp report on retired factor epochs). Not kept:
- *The honest smaller tally for the bounds.* The kept-state byte bound binds on 9 of
  the 10 panel instances of the epoch sleep round (all but air05; sento1 5
  checks over 512 MB, pg5 314) and the
  cache byte bound on air05 (40 byte evictions) and mod010 (520), so a tally that shrinks
  with the sleeps moves trees. Measured as a note (bounds on the resident bytes, seed 0):
  sento1.dat-50 / pb6.dat-50 / OR30x100-0.50_9 nodes 152652 / 85737 / 362440 against
  152480 / 85601 / 367136, B&B 1.009 / 1.022 / 1.017, max RSS 626 / 389 / 723 MB against
  the tip's 585 / 531 / 727 (the budget fills with more kept states: pb6 releases 0 instead
  of 3744); the tip already serves every parent start there (8101 of 8101 on sento1).
  Nothing to gain on these three.
- *Sleeping at retirement* (every marked epoch when it stops being current, the first
  version): 52k sleeps and 47k wakes on sento1 against 11k / 6k at the memory check, sleep +
  wake 5.0 G cycles against 1.05 G at the same resident peak; B&B 1.019 sento1, 1.018 pb6.
- *Waking a reused epoch with its entries and zero-filled buffers* (the second version):
  the build resets the file, so the copy is wasted and the fill touches every page of the
  capacity again; B&B 1.011 / 1.012 sento1 seeds 0-1, 1.012 / 1.002 pb6 (now 0.994 / 1.006,
  1.004 / 0.995).
- *Premise measured false:* the kept-state budget study read h80x6320d's 263
  MB of cache as mostly eta-file
  overcapacity (347 KB capacity per epoch for 54 KB live). At its retained peak (seed 0) the
  78 epochs hold 158 MB, of which eta and row pools 10.7 MB (3.0 MB live); the rest is the
  minor LU (54 MB, 46 live), the m-sized row-list heads (11 MB) and the epoch maps. Sleeping
  frees 8 MB there (RSS 2402 -> 2359 MB on seed 0, within noise).
- *Not addressed:* the minor LU's capacity on reused epochs (sento1 27 MB for 20 live at the
  peak, h80x 54 / 46) and the m-sized row-list heads of the row index; both are rebuilt or
  needed by every build, so shrinking them costs a reallocation per reuse.

### Nearer-start repair on h80x6320d: what did not ship (2026-11-10)

Shipped: the parent start for queued pair-tree nodes, replacing the OR phase-1
nearer-start study's
scored nearer start (see [beers_lp.md](beers_lp.md#52-parent-start-for-queued-nodes);
pin-node-lp report on the h80x6320d nearer-start repair).
Screens: h80x6320d_0_100 at 300 s, seeds 0-2, gap % (old binary
0.70 / 0.69 / 0.70, tip with the nearer start 0.85 / 0.89 / 0.85), and
the 11 OR 0.50 cells at seed 0, B&B against the tip (the nearer start
off: 1.232).  **The nearer start accepted only when the chosen
checkpoint halves the wrong-signed unfixes**: 0.76 / 0.72 / 0.74, OR
1.021 -- most h80x moves came from the fixings-to-add term (225 -> 81
per move at 5.6 -> 4.1 wrong signs), but the halving ones still move the
basis on a degenerate face.  **Only when it reduces them**: 0.81 / 0.87
/ 0.82, OR 1.000.  **The parent start of the h80x repair attempt of
2026-11-01** (switch to a held parent also
when the start has no wrong sign and the parent is nearer, else the
nearer start): 0.74 / 0.74 / 0.79, OR 0.893; the same without the
scored fallback 0.68 / 0.68 / 0.67, OR 0.954 -- switching without a
wrong sign moves trees for nothing.  **Parent on a trigger, halving
nearer start as the fallback**: best on seeds 0-2 (0.646-0.652) and OR
0.841, but over ten seeds 0.643-0.790 with seeds 5 / 6 / 9 at 0.790 /
0.747 / 0.790 against old 0.726 / 0.721 / 0.721: h80x holds only ~230
parents (256 MB at 1.1 MB each), so ~1300 fallback moves per run remain,
and on the seeds with 14-16 dense root cut rows they lead into bases
whose rho rows are 6-7x denser (BEERS_LP_TIMERS seed 5, k cycles per
iteration BTRAN / PRICE / ratio / tau: no move 5.0 / 5.5 / 2.1 / 14.3,
nearer start 31.6 / 38.3 / 16.3 / 63.2, this fallback 28.2 / 34.2 /
14.3 / 54.1).  **Keeps taken only from the first trigger on** (so trees
without one hold nothing): parents of nodes queued before it are lost
(OR10x250-0.50_1 815 held of 1037), OR 0.949, h80x ten seeds 0.738 %;
not needed, since trees without a trigger are bitwise anyway once
**`setBasis` no longer serves tag misses from kept states**: that
restore fired 62-69 times per OR10x500 run and moved cap6000's tree
(LP iterations 429635 -> 429344), so it is gone.

### Parent-start preservation experiments (recovery, 2026-11-07)

**Count-only nearer-start thresholds 16 and 8:** rejected. Against retained
current binary references, threshold 16 recovered the ten-seed, 300-second
h80x gap component but lost the 11-cell OR preservation condition: all 110
OR pairs were common Optimal and candidate/current B&B shifted geometric
means were 1.0314/1.0198 (shifts 1/10). The separate threshold-8 four-cell
pilot lost 32 of 40 common-optimal pairs, with B&B 1.0625/1.0385. Five seeds
and both orders were used; threshold 16 used CPUs 3/4/5 and threshold 8 used
3/9/15, so their absolute wall times are not directly comparable. Historical
reference pins carry binary hashes and loader records, but the retained
`base` metadata of the code-layout stability round of 2026-11-01 does not
fully specify its dirty diff: these are matched
binary comparisons, not proof of an exact clean-source reference. Do not
infer acceptance from the threshold-16 h80x component or repeat a count-only
sweep as if the OR loss were unmeasured. Evidence paths here are local
paths under the session workspace's
(a machine-local report, not in the repository) directory, not repository links:
(a machine-local report, not in the repository) and (a machine-local report, not in the repository).

**Current-tip parent composite:** rejected for integration. A fresh clean
`50d1142f639f` reference and a matching Release/LAPACK candidate with the
retained parent policy, engine repair and basis-precedence fix used private
libraries and matching compiler flags. In the selected 100-run pilot (five
cases, five seeds, both orders), the 40 common-optimal OR pairs had
candidate/current B&B shift-1 ratio 0.8542, while ten cap6000 pairs at
150,000 nodes had 1.0343; both orders agreed. Cap incumbents matched, duals
matched on seeds 0–3 and improved slightly on seed 4, while candidate LP
iterations rose by 567,182 over the ten pairs. The selected OR gain does not
remove the repeated equal-final-quality cap losses or prove the full OR
family and the gain from before the OR phase-1 nearer-start study are preserved.


A 12-run same-binary diagnostic on cap seeds 0 and 3, CPU 3, both orders,
separated off, retained-state-only and full parent-start modes. Retain minus
off cost 0.34–0.56 seconds B&B; full minus retain cost 0.34–1.39 seconds.
Off/retain reported work, status, row, cache and workspace counters matched
apart from the intended retention fields, but no per-node identity trace was
captured. The first difference combines retained lifetimes, copy-on-write and
cache effects, not just map lookup; the second includes changed starts and
descendant work. Full added 21,034/168,356 LP iterations on seeds 0/3.
Main activation refactors rose by 269/312, while measured activation time
increased only about 0.02–0.03 seconds; this is not proof that direct
activation dominates the full loss. Timing scopes overlap, and retained-entry
peaks are not RSS. The bounded diagnostic neither justifies an arbitrary
family/count gate nor resolves h80x or ordinary-MIP memory costs. See
(a machine-local report, not in the repository) and
(a machine-local report, not in the repository)
in the session workspace.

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

**Face-canonical point selectors that look at picks or children (2026-10-21; code
removed 2026-10-23).** Deciding per solve between the LP vertex and the face-canonical point
(`branching_policies.md` section 7) by comparing the two points' picks failed. A one-level
LP lookahead (solve both children of each pick on a private LP copy, product of capped
bound gains) was **anti-correlated** with tree size: on the interKP losers the face picks
scored far higher (mean log ratio +2 to +15 over the first 40 differing nodes) while the
face tree was 7x larger; the default's picks pay through propagation, which an LP-only
lookahead cannot see. Counting violated pairs of both points over the first 20 default nodes
did not separate winners (OR5x500 0.94-1.05) from losers (interKP 1.00). Keeping the
λ-cleanup ranking with the face candidate set (the face strategy's former mode 2) cost interKP 1.47-1.52x
nodes. The shipped `auto` selector uses structural gates instead (coupled follower rows,
violated-pair ratio at the first branching). Report:
pin-node-lp report on the face-canonical selector.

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

**Free link duals: LP bounds, a level-1 RLT lift and a sign split all fail (2026-12-04).**
On the 434 at 300 s (`-r lp-lp`, campaign `p3-lplp-434-20261202`) the coverage gate refuses the
block on 64 instances, and these hold 37 of the 77 time limits. Three levers aimed at them were
measured on the prototype branch `feat/sd-dual-row-rlt` (2ce7729a46, not merged).

- *Bounds from the relaxation do not exist.* A census bounded every infinite side of every
  uncovered link by an LP over the plain relaxation of the presolved model (300 s per
  instance). All 170527 uncovered links lack the multiplier's upper bound, and in 60 of the 64
  instances every uncovered link has a multiplier that is free on both sides; the `C_p x` boxes
  are almost always finite. Of the links the budget reached, 20142 are unbounded in the
  relaxation and 203 get a bound. Per instance: 44 keep at least one unbounded link, 2 are fully
  covered (`neos-3754480-nidda`, both variants), 18 are undecided (LP too slow). Bound
  tightening on the relaxation therefore cannot open the gate.
- *A level-1 RLT lift of the dual system does not move the bound.* The lift adds
  `W_jk = d_k x_j` for every leader column of a link and every dual column, multiplies every
  dual row and dual bound by `(x_j - l_j)` and `(u_j - x_j)`, and writes the strong-duality row
  over `W`, so it needs no multiplier bound. On the unpresolved KKT relaxation the LP bound is
  unchanged on all three instances where the lift is small enough to solve: `enigma-0.5` and
  `enigma-0.9` (0 before and after), `exp-1-500-5-5_0_100` (28427.0484 before and after, with
  306460 lift columns and 263 s). On five further instances with at most 126 links the lift is
  too large, because the links carry 722 to 10156 leader columns: the link count is not the
  size measure.
- *Splitting a free dual into a complementary pair is harmful.* `lambda_p = pos - neg` with
  `pos, neg >= 0` and the pair `pos * neg = 0` gives each part the facet of a sign-constrained
  multiplier, so the gate opens and one corner row is appended. On 11 refused instances at
  300 s, one seed, no instance improves: three solved instances become time limits
  (`l152lav-0.5`, `neos-686190_0_100`, `neos-1109824_0_100`, the last one solved at the root
  without the split), `enigma-0.5` needs 100547 nodes instead of 37327, and the dual bound at
  the limit is lower on all five instances that time out in both arms (`enigma-0.9` at 120 s:
  0 against 3.73). The likely reason, not measured: each part has only the facet
  `z <= eU * pos`, whose slack `pos * (eU - e)` grows with the unbounded multiplier, so the row
  stays loose after the pair is branched while the new pairs add branching.

What is left for this class needs no multiplier bound at all, for example a minorant of the
follower value from a follower-feasible policy; that is not measured here.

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
measurement of current code — but it is the reason the mechanism was opt-in. (The mechanism has
since been deleted, `93a32d42ea`, 2026-11-08, listed with the third pruning pass in the section
below; `solver_options.md` lists it under Removed options.)

### Heuristics

**`mip-lp`-aware primal heuristics: not built (2026-11-27,
[issue #104](https://github.com/thkleinert/Beers/issues/104)); superseded 2026-12-12.** The issue
was reopened and the heuristics now run under `-r mip-lp` with integer leader columns
([heuristics.md](heuristics.md#mip-lp-heuristics-issue-104), which has the measurement: 34 against
32 solved on a 63-instance panel, time 0.952). The record of the first decision follows. The heuristics are written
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
Shipped in PR #53 without Beers LP, the floor overcharged ordinary blocks: the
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
measurements do not establish an aggregate solver speedup.

**Rounding-changing warm re-solve persistence: removed as inert.** Two
default-off gates from the persistent-HEkk branch were measured seed-paired
on 2026-10-16 (set50: 50 curated-espresso instances stratified by family,
120 s, `-j 1`, seeds 1-3, each seed against a same-binary control, #20 stack
`e394cf995f`; campaign `scratchpad/stack-eval-20261016/` of the evaluation repository (REPORT.md, an-set50-seeds.txt; runs `se16-s50-*` on the reference machine, unfinalized)).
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
`scratchpad/stack-eval-20261016/REPORT.md` of the evaluation repository): solved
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

### Beers LP node-LP degeneracy handling (2026-10-19)

Same-basis record comparison against the reference dual simplex
(`beers-lp-iter-cmp`, pin-node-lp report on the remaining node-LP iteration excess)
closed four candidate rules for the remaining iteration excess. **A
band-limited large-alpha fallback** (fall back only to flipped groups within
a fraction of the long step) and **a BFRT slope reserve** are neutral
(enigma, OR10x500, interKP-500 within 1-4%, both signs); the full fallback
stays +12% on OR10x500. **Reference-like candidate thresholds** (1e-9 / 3e-8
/ 1e-6 by updates) and a full-tolD Harris relaxation are neutral on air04 and
ns1688347. **An adaptive entry perturbation** for LPs above the size gate,
triggered by the share of zero dual steps, costs neos-933966 1.4-1.65x
iterations; there the tie ladder's magnitude (100 tolD) was the problem, not
missing perturbation. **Dropping the perturbation per solve when it turns a
nonbasic free column dual infeasible** (the reference solver's outcome on
air04/air05) is iteration-neutral on the other traces but, made sticky per
LP, changed enigma's whole-solver trees (26-33k -> 36-51k nodes, outside the
reference range); the shipped rule is structural (free-column density) only.
The fallback and the candidate-threshold arms reproduced HiGHS constants and
were removed on 2026-10-23 (audit item 4; `solver_options.md` Removed
options).

### Beers LP entry perturbation from the literature (A3, 2026-10-23)

(`A3-provenance-portability.md`.)
Replacing the HiGHS-derived entry perturbation by Koberstein's (2005,
section 6.3.1) as published is **negative on the pair trees**: its sign rule
(eq. 6.36, negative whenever the upper bound is finite) pushes big-M-boxed
KKT multipliers up and selects other optimal-face vertices, 14 instances x
seeds 0-4 B&B 1.32x (ic97 2.26, OR10x250 1.72, eilB101 1.65); the
status-aware variant 1.28x. With the lower-bound-first sign the column
density weights (eq. 6.37-6.38) still cost 1.13x (2AP05 1.17, OR10x250
1.12, eilB101 1.66). The shipped form (steps 1, 2, 4, lower-bound-first
sign) is 1.056x / 1.069x (perturbation seeds 0 / 1) against the removed
recipe at seed 0, whose own re-seeding moves it by 1.031x / 1.053x; the
cost concentrates in eilB101 (1.50x / 1.69x vs 1.19x / 1.41x from
re-seeding) and ic97 (time-limited at 3 of 5 seeds in both arms). Scaling
the magnitude by 0.1 (a perturbation multiplier of 0.1) was equal overall
(1.056x) with a different family profile.

### Native proof-noise verification: the strict variant (A4, 2026-10-23)

(`A4-native-gates-policy.md`.)
The native proof-noise check (unconditional since the landing cleanup, knob removed) re-assesses an infeasibility proof refuted only by noise on
basic infinite-bound columns from a once-refined ray. The first implementation required the
refined ray to pass the unmodified reference criterion (infinite-bound mass <= 1e-9
absolute). That is **too strict to be useful**: on enigma's native node LPs the proof entries
reach 7e7, and refinement cannot push the rounding below 2e-9..7e-9 absolute because the
products are rounded to double before the compensated sum, so 924 of 1030 noise-only proofs
were still refused although their gaps (400-2600) exceed the residual mass by ~1e11. The
shipped rule accepts a refined ray whose remaining basic noise mass is at most 1e-9 x its
gap, which certifies infeasibility for every point whose noise columns stay below 1e9 in
magnitude (`lp_groundwork.md` section 9). The rule before it (8ac723ae0, drop every
small basic entry and judge the rest) accepted invalid certificates in two hand-made cases
(a wrong ray on a feasible LP; noise on a large finite bound) and was replaced.

### Beers LP dual phase 1 on large LPs and the pinned gate (2026-10-21)

(pin-node-lp report on dual phase 1 on large LPs and leftovers.)
Measured and not shipped: **the auxiliary phase 1 forced on large LPs
without the free box** (free box 0: ptr-mushroom 0.25 s
like the shipped rule, but ptr-square47 unchanged: the d = 0 free columns
stay at 0 and the auxiliary LP leaves on dense rows, rho 1713 nonzeros per
iteration); **the free box on every LP** (free box 1 with
the forced auxiliary dual phase 1: fuzz seed 19 trial 644 Optimal 3.4e-6 relative
above the optimum at a KKT-clean vertex, an unboxed row wrong-signed by
5.8e-10 inside the 0.01 tolD unboxed-cleanup band; the shipped rule pairs
the box with 0.001 on large LPs); **shifting phase-1 leftovers at a limit
exit and continuing in phase 2** (the old exit: 3 of 7 ptr-square47 capped
sides Unreliable, pivot rejected three times on basic values up to 3e8);
**a tie-size limit for the pinned gate** (a maximum shift count
32-1024: neos-950242 31.8-32.7k replay iterations vs 30.1k for the shipped
free-count limit; at 128 co-100 root +3.3%, supportcase6 root +2.6%);
**free-count limits 16 / 40** (neos 27.4k / 29.0k but co-100 root 62.1k /
61.3k vs 60.6k at 32). The root-trace record 0 (88k / 32k iterations vs
the reference's 4.4k / 414) is not an engine gap: the reference ran that
record with presolve on; with presolve off it needs 87.0k / 37.0k
iterations, ours 70.0k / 32.3k.

### Beers LP dense pivot path on large LPs (2026-10-21)

(pin-node-lp report on the dense pivot path on large LPs.)
Measured and not shipped: **the tie ladder off on every LP with m >= 10k**
(ptr-supportcase6 halves, but mushroom root 1.6k -> 5.7k, neos-950242
30.1k -> 43.5k, drayage 68k -> 83k replay iterations); **the pinned gate on
every LP** (ns1688347 replay 10.1k -> 16.1k); **the largest-pivot
tie-break (mode 0) with the gate** (mushroom primal cleanup 128k
iterations, 44 s, Unreliable); **both from 10k rows** (mushroom root 1.6k
-> 5.2k); **only free columns pin** (neos-950242 36.3k); **Harris slack
for free candidates** (denser: 29.4k alpha nonzeros
per iteration on ptr-supportcase6); **the entry perturbation on large LPs,
also all-structural and on cold solves** (27.9-33.3k, no density gain);
**the large-alpha fallback** (unchanged); **auxiliary / artificial-bound
dual phase 1 on square47** (BTRAN rows 1090 -> 1653-1713 nonzeros: the
reference's phase-1 path leaves on sparse rows, ours does not follow it).

### Beers LP tie ladder and the probe route on ns1688347 (2026-10-21)

(pin-node-lp report on interKP-500-100-1-4 and ns1688347.)
The shipped rule turns the tie ladder off only in entry-perturbed solves
with at least 10 entry infeasibilities (`beers::lp::Config::tiePerturbedMinInfeas`).
**Off in every entry-perturbed solve** fixes interKP-500-100-1-4 too but
costs ns1688347's near-feasible tree warm solves 1.5x iterations (replay
10.7k -> 16.3k) and interKP-400-100-4-3's probe 45 capped sides. **A late
ladder** (after 10 / 30 / 100 zero steps instead of 3) keeps interKP-1-4's
slow mode; **a logicals-only ladder** keeps it as well. On ns1688347 the
ON root loss (probe 3.1 s vs OFF 1.0 s, seeds 0-9) is not an engine
per-iteration cost (49 vs 52 us per capped iteration): native's chained
sides cap out between evals 638 and 686 and the yield gate stops the pass at
686 of 1376 evals with 7 decisions, while the engine refutes sides there and
scans all 1376 (27-33 decisions, which leave the native-tree run identical
to OFF). **Floor the probe copy's tick charge from its parent's native
sample**, **probe restore modes chain / base / optimal**: no change to the
pass length.

### Adapter per-node costs (2026-10-25)

Shipped (bitwise, no knob): fixed statuses from the fresh dual export,
the nonzero-cost objective sum, recycled export buffers and the SSE2
activation flags (see [beers_lp.md](beers_lp.md#41-node-lane-pair-tree)).
Measured and dropped (pin-node-lp report on the adapter's per-node costs;
seed 0, rdtsc scopes on whole functions, two interleaved pairs per arm):
**Full checkpoints** (the lean checkpoint off, no expansion at
activation, no diff at snapshot): identical trees, B&B 0.996 on five
instances -- the bytes copied are not the cost.  **Inlined column-dual
export** (status / cost / d arrays read once, the fixed column's reduced
cost in the loop): bitwise, export time cap6000-0.9 -0.18 s, ic97 -0.04 s,
enigma-0.9 +0.05 s; not kept.  **SSE2 byte compare of the checkpoint's
bound / cost diff** (pairs equal to the model skipped): bitwise, snapshot
time +0.06 s on cap6000-0.9 and enigma-0.9 -- the diff is not bound by its
compares.  **Avoiding the copy-before-mutate snapshot of states no tree
node will request**: 56 % of the copies on cap6000-0.9 (61 % enigma-0.9,
43 % ic97) are never activated, a ceiling of 0.4-1.0 % of B&B; skipping
them needs basis lifetimes the backend does not see, and is not bitwise
anyway (an untagged `setBasis` can hit any cached entry by status hash);
not built.

### Adapter exports, checkpoint cache and enigma declines (2026-10-25)

Shipped (bitwise, no knob): the node resolve's deferred dual export and
the unshared-engine skip of the cache record scan (see
[beers_lp.md](beers_lp.md#41-node-lane-pair-tree)).
**Farkas check of rejected rows** (a pivot-rejected leaving row is first
offered to the Farkas check; sound, the check certifies the exported
multipliers against the true bounds in long arithmetic): the enigma-0.9
declines are `pivot_rejected` in the node lane (1098 of 1102 per 300 s
run), cost 0.2 % of the run (engine, native re-solve and next solve 0.66 s
of 300 s), and every rejected row a census offered to the check verified
(197 / 197). The rule cuts declines enigma-0.9 203 -> 7 and general30
125 -> 44 over five seeds at B&B 1.000 over 35 seed pairs (general20 0.972,
general30 0.984, enigma-0.5 1.022, enigma-0.9 1.007), statuses and primal
bounds identical: a robustness arm with nothing to win; code removed in the
first pruning pass. Measured and dropped (pin-node-lp report on adapter
exports, cache and enigma-0.9;
seed 0 rdtsc scopes keyed by caller, two interleaved pairs per arm):
**`std::deque` for the checkpoint cache's LRU order** (front erases move
the shorter side): bitwise; per 300k nodes on cap6000-0.9 the eviction
0.42 -> 0.36 s, but the class count 0.08 -> 0.14 s, the tag scan 0.017 ->
0.040 s and the hit 0.020 -> 0.041 s (enigma-0.9 the same pattern): a net
loss.  Most of the eviction is destroying the evicted engines
(checkpoint and factor-epoch frees), which no container choice removes.
**Two-pass column-dual export** (statuses first, the fixed columns'
reduced costs from a once-per-export y = d_logical - cost_logical when
their nonzeros outnumber the rows: one load per nonzero instead of two):
bitwise, export time cap6000-0.9 1.289 -> 1.286 s, ic97 0.488 -> 0.481,
enigma-0.9 0.471 -> 0.496; B&B 1.000-1.008 on five instances (the adapter
per-node cost round's
inlined variant measured the same way).  **Row duals alone for an owed
export** (`performAging` reads only the cut rows' duals): bitwise, B&B
0.995-1.013 on six instances -- the same nodes' `getBasis` and reduced-cost
fixing fill the column duals right after.  **Refactor interval in the
lambda-cleanup lane** (enigma-0.9, 33 % of B&B, 5.2 us per iteration on
an 89 x 199 LP): a refactor every 32 / 16 updates (`Tolerances::maxUpdates`),
a row-pool refactor trigger of 4 give 5.1-5.4 us per iteration on two seeds
(trees change): the eta file length is not the lane's cost.
**Avoiding the copy-before-mutate snapshots no node restores** (open item of
the adapter per-node cost round, 0.4-1.0 % of B&B): no bitwise form exists.
At every copy (the
child's solve overwrites the workspace) the parent's basis is still held by
the open sibling, so a lifetime token on `LpBasis` would still be alive;
whether the copy is ever restored depends on whether that sibling is
later pruned by bound -- a future event.  Not built.  **In-place
activation instead of the lean checkpoint's expansion** (0.43 s of 50 s on
cap6000-0.9): only the bounds, costs and positions would be saved (about
60 % of the expansion); a copy restricted to the flagged variables needs
bit-pattern flags (the verification flags compare values: +-0 differ in
bits only), a second compare pass; net ceiling about 0.3 %.  Not built.

### Applying and undoing probe deductions; node-queue bookkeeping (2026-10-25)

Shipped (bitwise, no knob): the empty-name-hash guard, the node queue's
per-value buckets and the degenerate-dual candidates before mutable duals
(see [beers_lp.md](beers_lp.md#9-mip-side-changes-shipped-with-the-engine)).
Measured and dropped (pin-node-lp report on probe apply / undo and the node queue;
seed 0, anatomy buckets in two pairs per arm, PC-sampling profiles split by
anatomy bucket): **Two-pass activity update for long columns** (all entries'
HighsCDouble products and sums first, then the checks and marks in entry
order, later entries restored from a save on an infeasible row): bitwise, but
OR10x500-0.50_10 apply +0.3 s and undo +0.4 s (of 10.4 / 5.3 s).  **Selecting
the moved side (minimal / maximal activity) by index instead of a branch on
the entry's sign** for finite bound moves: bitwise, apply -1 %, undo 0 on
OR10x500-0.50_10 / OR30x100-0.50_10 -- mispredictions are not the cost.
**Plain-double activities** (the question of trading HighsCDouble for double
with periodic exact recomputation), ceiling only with an unsound build that
updates `activity = double(activity) + double(base) * a`: apply 10.3 -> 9.3 s
and undo 5.3 -> 4.5 s on OR10x500-0.50_10 (1.8 % of B&B), 0.66 s of 55 s on
OR30x100-0.50_10 (1.2 %), and the trees already move (probe fingerprints
change) -- not worth a soundness argument for propagation that decides
probe refutations.  This also corrects the premise of the OR row-propagation
census of the λ-probe that the activity
updates are bound by their HighsCDouble arithmetic: the arithmetic is 10-15 %
of the update time; neither the instruction count (two-pass) nor the
branches (index select) move the rest, which leaves the per-entry loads and
stores of a row's state across its arrays (activities, infinity counts,
capacity, queue flags, model and node row bounds).  **Skipping updates that no scan
reads before the undo** (47 % of the forward entries on OR10x500-0.50_10, 29 %
on OR30x100-0.50_10): not bitwise -- the original leaves `(a + d) - d` in the
row's HighsCDouble, not `a`, and the infeasibility test and the marks read
every update -- and its ceiling is bounded by the plain-double one above plus
the per-entry bookkeeping a lazy scheme would replace by its own.  **Batching
a probe pass's apply / undo**: same argument (the sequence of HighsCDouble
operations per row is the result).  **A struct-of-row-state layout** (one
cache line per row for activities, counts, capacity, flags): measured in the
probe row-layout study
(below) -- 3.0-9.8 % of apply + undo, not built.

### Node-queue bound keys and the reduced domain stack (2026-10-30)

Shipped (bitwise, no knob): unordered per-column key sides and per-entry
domain-stack flags for the reduced stack (see
[beers_lp.md](beers_lp.md#9-mip-side-changes-shipped-with-the-engine)).
Measured and dropped (pin-node-lp report on the node queue's bound keys;
patches under `r62/scripts/`):
**One struct per column side** (keys, prune-end bound and extreme key in one
48-byte record instead of four parallel arrays, `l3-aos.patch`): bitwise;
5 instances x seeds 0-2 against the flat arrays B&B 0.994 with 3 wins / 2
losses beyond 2 % (neos-686190 1.023, mod010-0.5 0.968, cap6000-0.9 1.008) --
inside the noise; its ceiling is the whole link + unlink, 1-1.5 % of B&B
after the flat keys.
**Visiting only the columns that hold keys in the per-round prune** (a
bit per column with a key on either side, set on link, cleared with the
last key; both loops walk the set bits in column order; `l4-colhaskeys.patch`):
bitwise (50/50 trees, `mip-lp` and plain HiGHS identical), but B&B 1.000
against the flat keys in the same concurrent panel (3 wins / 7 losses beyond
2 %; neos-686190 0.993, nw04 0.993, cap6000-0.9 1.013, lseu-0.9 1.013): only
9-31 % of the column sides of the wide trees hold keys, yet the empty
columns' calls were already a load of two cached bounds.  Dropped.
Not built, ceilings measured: **caching `numNodesUp/Down(col, val)` per
driver round** -- the two-argument overloads have no callers, and the
one-argument ones are sizes (O(1)); **the clique table's sorted copies** --
0 calls on the ten instances (the probe apply/undo and node-queue round: its
range scan is empty for every
value); **a value-to-bucket hash for the discrete case** -- superseded: the
flat sides need no per-value lookup; **the queue's best-bound / estimate /
suboptimal trees** -- the only order-dependent structures (node selection),
link + unlink 0.1-0.8 us per node, <= 0.5 % of B&B; **prefetching the
next key's side in `unlink_domchgs`** (the swap-remove's back-pointer write
lands in another node's link vector, 2-3 cache misses per key: unlink is
1.2 % of neos-686190, 0.5 % of nw04 after the flat keys) -- ceiling under
the 2 % noise floor.

### Driver-round costs on the MIP side (2026-11-14)

Shipped (bitwise, no knob): the global-bound deduction of
`HighsNodeQueue::pruneInfeasibleNodes` from one open node's sides with a
hold position per side (see `HighsNodeQueue::deduceGlobalBounds` and
[beers_lp.md](beers_lp.md#9-mip-side-changes-shipped-with-the-engine);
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

### Row-state layout for the probe's activity updates (2026-10-31)

Measured, not built (pin-node-lp report on the λ-probe's row-state layout;
recorder `rec.patch`, replay `replay.cpp` under `r65/scripts/`).
The probe apply/undo and node-queue round / the 2026-10-30 B&B anatomy left
one candidate for the λ-probe's apply / undo: keep a row's
activity state (both HighsCDouble activities, both infinity counts, capacity
threshold, queue flag, model and node row bounds) in one record instead of
eight arrays, so that an entry of a long stationarity dual column touches one
or two cache lines instead of six to eight.  A recorder captured 78-200 real
probe passes per instance (row-state snapshot, every activity update with its
bound move, the scans' queue clears, capacity writes and renormalizations,
node row-bound changes; seed 0 of OR10x500-0.50_10.dat-50, OR5x500-0.50_3.dat-50,
OR5x250-0.25_2.dat-50, OR30x500-0.50_5.dat-0) and a stand-alone replay ran
HighsDomain's update loop and `markPropagate` over them with seven layouts
(48-, 64- and 128-byte records with different field sets), same arithmetic
in the same order: the end state of every pass hashed identical to the
solver's (556 / 556 passes, every layout).  **The state is cache-resident**:
509-1034 rows (40-82 KB of row state), 200-570 distinct rows per pass, and
evicting 256 MB before each pass changed nothing (cold = warm within 1-2 %).
**Best layout (128-byte record with every field): 0.85-0.90 of the current
loop's cycles in one build, 0.93-0.95 in two others** (adding layouts to the
binary or marking the update non-inline, as it is in the solver, moved the
records' advantage by 6-9 points: inlining, not layout).  The 64-byte
variants (activity quad + capacity + model bounds; + node bounds; + queue
flag) gave 0.88-0.98.  In the solver (rdtsc, corrected by the instrument's
own B&B overhead) apply + undo is 15-28 % of B&B and the replayed entry loop
53-63 % of it (the rest: objective propagation, `changeBound`,
`doChangeBound`, `backtrack`, complementarity marks), so the best record
saves 5.5-9.8 % of apply + undo (0.8-2.5 % of B&B) in the most favourable
build and 3.0-4.6 % with the non-inline update -- against the 25 % threshold set in the 2026-10-30 B&B anatomy.  Not built: a
change to every activity accessor in `HighsDomain` for a gain under the
panel noise.  This closes the probe apply/undo and node-queue round's premise
that the per-entry cost is the
multi-array row state: at 19-33 cycles per forward entry and 15-18 per undo
entry on L1 / L2-resident data, the loop is bound by its dependent
HighsCDouble updates, comparisons and the `markPropagate` call, not by where
the fields live.

### Per-call bookkeeping of the probe's apply / undo (2026-10-31)

Shipped (bitwise, no knob): the queue predicate inline in the activity
updates and evaluated moved side first, the per-call diet of the updates,
the per-column row-pair mark list and the skip of undo re-marks that are
still set (see
[lambda_probe_propagation.md](lambda_probe_propagation.md#per-call-bookkeeping-of-apply--undo-2026-10-31-bitwise-no-knob)).
Measured, not built (pin-node-lp report on the λ-probe's per-call bookkeeping;
census by a PC sampler on a `-g` build, components by inline chain; seed 0,
% of B&B on OR10x500-0.50_10 / OR5x250-0.25_2): **folding `doChangeBound`'s
column path into `changeBound` and `backtrack`** -- the component is
0.9 / 1.0 %, its function entry and exit 19-31 % of that (about 0.25 %);
**`changeBound` itself** (1.2 / 1.6 %) is the first load of the column's
bounds (the two bound tests hold about half of its samples, entry 13 %):
nothing to remove; **a probe-local skip of the node-queue key study's stack flags** (the
superseded bit set on the previous entry at push and cleared at pop, net
zero within a pass, read only when nodes are queued): 0.3 % on OR5x250;
**skipping `backtrack`'s `markPropagateCut` loop when the domain has no cut
or conflict pools** (the probe's domain has none): 0.06 / 0.1 %; **the
undo's changed-column test** (always set: 0 pushes on undo): < 0.1 %;
**caching the queue predicate between updates of a row** (it is re-evaluated
on every update, 40-418M calls per run): not monotone in general (the
capacity threshold and the scans' renormalizations move it), not built.
Panel (`P2`, base / A / A+B / A+B+C concurrent, 15 instances x seeds 0-4,
75/75 identical in every pair, on CPUs whose speed differed by up to 9 %):
every single step within +-1 % overall (the whole set: 0.998, OR 0.983;
on quieter CPUs with A2 added, P3: 0.988, OR 0.978);
mod010-0.5's +3.9 % in the C step is drift (whole-run samples of the two
codes: 121.1 vs 121.7 s, the domain's symbols differ by < 0.25 s, the rest
is unchanged Beers LP code).

### Row scans and candidate scan of the lambda probe (2026-10-31)

Shipped (bitwise, no knob): anchored scans of long one-infinity rows and
the open-pair candidate scan (see
[lambda_probe_propagation.md](lambda_probe_propagation.md#row-scans-of-the-large-kkt-models-and-the-candidate-scan-2026-10-31-bitwise-no-knob)).
Measured, not built (pin-node-lp report on the λ-probe's row scans;
counters `mkcnt68.py`, shadows `mkshadow68.py` / `mkshadow68b.py`, census
`mkcand68.py` / `mkopen68.py` under `r68/scripts/`):
**anchored scans of short rows** (the same path with the length threshold
at 8 instead of 1024, run as a shadow): the re-anchors, each a second
pass over the row, outnumber or rival the hits, and a hit on a short row
saves a few entries -- sp98ic 9.7M re-anchors for 855k hits, sp97ar 4.35M
for 116k, OR30x500-0.50_5 2.08M for 573k, general30 922k for 46k, sento1
1.32M for 1.85M; kept at 1024
(only sp98ic's 11405-entry row qualifies on the 19 instances tried);
**the anchored threshold for long rows with a no-infinity side** (the
entry loop stays, only the threshold would come from the anchor): the one
such row the probe scans (OR10x500-0.50_10's 1505-entry row, 6011 scans,
0.7 % of its probe entries) bounds it under 0.1 % of B&B;
**compact open-pair records** (pair fields copied next to the open list):
after the open-pair scan the candidate scan visits 7.9 % (sp98ic) / 13.6 %
(sp97ar) of the pairs, and its remaining time is the visited pairs'
loads (the `pairs[i]` line holds 48 % of it): at most 0.8 % of sp98ic's
B&B; **skipping pairs whose LP dual value was zero** (the bulk of the
visited pairs, 61-97M per run) -- the LP point changes at every node, no
exact rule; **memoising rescans with identical inputs**: rows whose
activities, infinity counts and side bounds equal their last scan's (a
necessary condition only) are 8.2 % (sp98ic), 19 % (sp97ar), 8.6 %
(h80x6320d), 0.1 % (OR10x500-0.50_10) of the dequeued rows, at most 0.3 %
of B&B (sp97ar); **skipping stale-capacity scans** (every scanned side's
slack above the fresh threshold: 27 % of OR10x500's scans, 28 % of its
entries) changes the stored threshold and with it later queue decisions
(the λ-probe propagation lever round's stale capacity cap, negative at
campaign scale);
**the tier-1 test** (`upperBoundChangeInfeasible`): 0.1-0.3 % of B&B.
The probe's redundant-row bookkeeping does not run (no samples).
Panels on this box: four arms launched together and rotated over seven
CPUs showed an arm-position effect of 3-6 % (the same binary in arm 0 vs
arm 2: 1.026 overall, sp97ar 1.10-1.17), which the per-CPU fit does not
remove; the probe row-scan round judged on same-L3 pairs (both launch orders,
`panel68pair.py`).

### Node-route primal cleanup after shift removal (2026-10-31)

Report: pin-node-lp report on the node route's primal cleanup.
Cause of the cleanups (census, OR5x500-0.50_3 seed 0: 350 of 3407 node
solves, 190 primal iterations each, 27 % of B&B): about 13 % of the warm
node solves enter the dual loop with a dual phase 1 pending (the adaptive
mode 3 chose phase 1 for wrong signs up to 1e8-1e10 tolD left by bound
edits that unfix columns); the entry perturbation's repair pass then
cost-shifts every wrong sign, those included, so the phase 1 finds nothing
to do, the dual runs on costs shifted by up to 7e9 tolD and the primal
cleanup after shift removal does the phase 1's work.  Two fixes, both
tree-changing, 5-seed paired both-orders panels against `a80ce2db4` on 13
OR cells + 6 controls (95 run pairs each), neither passing the ship rule
(OR geomean < 0.95, no seed-robust OR loss, no control > 1.03):
**the repair leaves the pending phase-1 wrong signs to the phase 1**
(`ed822689f`, branch `feat/pin-node-lp-r75-l1`): node cleanups 10x fewer
(OR10x500-0.50_2 918 -> 63), LP iterations 0.73-0.94, but the auxiliary
phase 1 costs most of it back: OR cells 0.970 (OR5x500 0.86-0.95,
OR10x500-0.50_8 1.135 5 / 5, OR10x250 1.04-1.08), mod010-0.5 1.119 (5 / 5
slower at its node cap); **the same plus the artificial box (mode 1)
instead of the auxiliary problem as mode 3's phase-1 side below
`phase1LargeRows`**: OR cells 0.924 (OR5x500 0.75-0.94, OR10x500-0.50_2
0.948), all 19 0.942, but seed-robust losses OR10x500-0.50_8 1.097 (5 / 5;
cold restores 128 -> 310, cold seconds 0.39 -> 2.53, warm cycles per
iteration 78k -> 112k), OR10x250-0.50_1 1.073, OR10x500-0.50_9 1.045 and
mod010-0.5 1.035 (gap mixed) -- not shipped; **the artificial box on the
warm edit path only** (install repairs keep the auxiliary phase 1; seed 0):
OR10x500-0.50_8 1.060, OR10x250-0.50_1 1.107, mod010 1.195.  Seed-0 single
runs of the M6a idea (the node cleanup through `primalPhase2`): Devex 0.90 /
0.93 / 0.97 / 0.99 (OR5x500-0.50_3 / OR10x500-0.50_2 / OR5x500-0.50_1 /
OR10x250-0.50_2), cleanup iterations -25 %; Dantzig over the candidate set
and no bound perturbation the same within noise; not panelled (a 0.75x cut
of a 12-28 % bucket, below the ship rule).  Entry perturbation off on
OR5x500-0.50_3 seed 0: 23 cleanups, B&B 0.77 at the same node count (one
seed; the perturbation's node gains elsewhere are M4b's, the small-LP
fixed-cost study / A3 / the third pruning pass
rejected its forms).  **CHUZC over a maintained violation list** in
`primalCleanup` (class a, `8e7457c87`, branch `feat/pin-node-lp-r75-c2`):
bitwise (57 / 57 paired runs seeds 0-2 both orders identical, 25 shadow
runs with a full-scan compare at every CHUZC: 1.69M calls, 0 mismatches,
`-r mip-lp` and plain HiGHS identical) but B&B 1.001 (OR cells 0.998-1.008,
controls 0.994-0.999): the cleanup's CHUZC was 15-17 % of the cleanup, and
noting the dense pivot row's columns costs what the scan did.

### Nearer start and the phase-1 side on pair-tree node LPs (2026-11-01)

(The h80x parent-start repair replaced the nearer start by the parent start;
see the entry of the h80x parent-start repair
above.)  Shipped: the nearer start and the artificial box as the node workspace's
adaptive phase-1 side (see [beers_lp.md](beers_lp.md#52-parent-start-for-queued-nodes);
pin-node-lp report on the OR phase-1 solves).
Measured and dropped (seed-0 single runs on 13 OR cells + 8 controls
against `d44dba5d1` unless stated): **start choice by the fixedness
Hamming distance** (variables fixed in one of start and node only):
geomean 0.880, OR10x500-0.50 0.75-0.87, but interKP-500-100-2-2 1.238
(LP iterations 1.27: its restores unfix 108 columns, 9 of 25k
wrong-signed, and the Hamming-nearer starts cost more), lseu 1.12,
cap6000 1.03, h80x LP iterations 1.08; **lexicographic (unfix,
then fixings to add)**: picks fixing-free ancestors with many fixings to
add, OR10x500-0.50_8 1.01, OR10x250-0.50_1 1.22, mod010 1.05; **the
wrong-sign score on every solve off the edit log** (not only when the
start leaves a phase 1): geomean 0.888 but lseu 1.68 (nodes 1.49),
cap6000 1.15 (38k starts moved), enigma 1.12; **moving cold restores as
well**: geomean 0.898 vs 0.895, OR10x500-0.50_9 0.93 vs 0.75, _2 0.58 vs
0.63, kept off (the cold restore installs the basis the tree asked for at
the node's own bounds).  A first prototype scanned every candidate on
every solve off the edit log at O(n + m) each: 4-6 G cycles on cap6000 /
enigma / h80x (55-60k such solves) for almost no moved starts; the
shipped form counts the start's wrong-signed unfixes first and scans only
then.  **The node-route primal cleanup study's L3 without the nearer start**
(re-censused): the phase-1
solves keep their cycles (OR10x500-0.50_8 53.7 vs 53.3 G: 254 iterations
at 114k cycles vs 372 at 75k; the box's ~119 artificial bounds per solve
make rho and the alpha rows 2.5x denser), its cold restores take 2x the
cycles even at equal count (OR10x500-0.50_2: 7.4 -> 14.4 G) and on
OR10x500-0.50_8 fewer tag misses find a hash match (cold restores 127 ->
310); mod010 moves through the cleanup lane (every lane solve runs a
phase 1; box vs auxiliary problem: same lane cycles, different trees),
hence the lane keeps the auxiliary problem.  **Keeping the unfixed
columns' reduced costs meaningful at the edit**: not possible; the fresh
reduced cost of an unfixed column is the true one of the start's basis,
so a different start is the only way around its phase 1.
**The nearer start alone** (panel P1, seeds 0-4 both orders): all 0.893,
OR cells 0.84, OR5x500-0.50_2 / _3 0.99 / 1.02 (the moved starts are
denser bases that need an activation refactor: OR5x500-0.50_9 refactor
cycles 0.33 -> 1.06 G, rho 140 -> 280 per iteration); with the artificial
box both reach 0.91 / 0.93.

### Lean checkpoint copies on large KKT node LPs (2026-10-31)

Shipped (bitwise, no knob): incremental difference lists and streamed large
copies (see [beers_lp.md](beers_lp.md#34-checkpoints-and-epoch-sleep)).
Measured and dropped (pin-node-lp report on node-LP checkpoint copies;
checkpoint cycles from `BEERS_LP_TIMERS`, seed 0, node caps):
**a candidate set instead of kept lists** (the dirty variables plus the
last lists' indices, every candidate re-compared against the model and the
set rebuilt at each checkpoint): bitwise, but 25 cycles per candidate in
random access -- sp98ic's checkpoint 43k + 15k cycles for the compare and
rebuild against 174k for the full scan, where the kept lists append whole
runs; **noting every cost shift as a write**: cap6000-0.9's checkpoints
0.69 -> 1.30 G cycles and mod010 1.16 -> 1.52 (entry perturbation shifts
every perturbed column at each solve and the sort of that list cost more
than the scan); **streaming every lean copy** (no size rule, before the shift
fix): cap6000-0.9 1.30 -> 1.43 G cycles, mod010 1.52 -> 1.37 (single runs):
nothing to gain on copies that are activated within a few nodes (cap6000
88 % of its copies) and that a streamed store sends to memory, so only
copies of at least 256 KB stream; **a delta of the state arrays
against a mirror of the previous copy** (no engine hooks; SSE2 compare,
changed entries saved and the mirror updated in place): the compare costs
1.7-2.9x the streamed copy it would replace (sp97ar 165k vs 93k cycles,
sp98ic 99k vs 56k, h80x6320d 134k vs 77k, nw04 667k vs 256k, neos-686190
107k vs 37k), although only 0.03-8 % of the entries change; **an undo log
of the state writes** (not built): bounded by the streamed copy, 1.4 % of
sp97ar's B&B and 1.3 % of sp98ic's, under 0.5 % elsewhere, against hooks at
about 140 writer sites of x, d, w, head and status in the kernels, a log
of 3357 entries per copy on sp97ar (the pivot row of d) and the chains'
materialisation at activations and snapshot exports; **dropping components
the restore never reads**: none -- activation reads head, status, x, d, w,
the lists and the bound / cost diffs.

### Fixed per-solve costs on large KKT node LPs (2026-10-30)

Shipped (bitwise, no knob): the column-dual export's fixed columns summed
row-wise over the rows with y_i != 0, its branch-free scatter and try gate,
and the dual exports' multiplication by exact inverse scales (see
[beers_lp.md](beers_lp.md#41-node-lane-pair-tree)).
Measured and dropped (pin-node-lp report on fixed per-solve costs on the large
KKT node LPs;
patches under `r63/scripts/`):
**Running sums of the fixed columns' reduced costs kept per CSC entry**
(`l1-memo-rejected.patch`: y compared by bit pattern with the last export,
each fixed column restarts its column-order sum at its first entry in a
changed row from the kept running sum; exact, 0 mismatches over 15k
shadow-checked exports): the restart saves 56-60 % of the fixed columns'
flops on sp97ar / sp98ic (71 / 81 % of the columns meet a changed row, the
suffix from the first one is 55 % of them), but the export got slower
(same binary, memo vs plain: sp97ar 1.546 vs 1.523 s per 4.47k exports;
anatomy `lp_extract` 3.2 -> 4.2 s): the per-entry stores and the cold
restart reads into a 5.6 MB array plus the changed-row marking pass
(0.31 s) cost more than the saved streaming sums.
**Row-wise reduced costs in the full Optimal verification on sparse A**
(`l3-verify-rowwise-rejected.patch`: `rowwiseReducedCosts` over the rows
with y_i != 0 at 0.3 / 0.6 of nnz(A), c_j = -0 columns column-wise; same
trees): node verification cycles pg5_34 5.42 / 5.46 / 5.72 G (off / 0.3 /
0.6), h80x6320d 1.65 / 1.81 / 2.09, neos-686190 3.12 / 3.39 / 2.95,
sp97ar 3.89 / 3.32 / 3.87, cap6000-0.9 0.85 / 0.84 / 0.86 -- no gain.
Not built, ceilings measured: **sign certificates for the fixed columns'
statuses** (an error bound from the last fresh value and the changed rows'
|a_ij| |dy_i| certifies 92-96 % of the signs needing a fresh sum on sp9x with 0 violations, but
`computeLPDegneracy`, `complementarityRedcostTighten` and
`faceCanonicalPoint` read the fixed entries' values, so the export must
stay complete); **status reads (`colBasisStatus`, `sameBasis`,
`basisHash`) from the plain export buffer** -- their single fresh sums are
0.5 % of sp97ar's B&B, <= 0.2 % elsewhere; **skipping the Optimal
verification after one pivot** -- the large-KKT per-solve cost round / the
large-KKT verification and exit-scan round: the pass is the pivot's own y
move (285 us per call on sp97ar, 173 us on sp98ic, 8-9 % of B&B), and its
delta updates write the exported reduced costs, so no bitwise skip exists;
**incremental instead of full verification after fresh recomputes**
(pg5_34: 62k of 103k node verifications are full passes for lack of a
base, 8 % of B&B) -- the full pass rewrites every reduced cost fresh while
the incremental one keeps delta-updated values, so the exported duals
would differ; **restore-driven refactors on h80x6320d** -- 0 activation
refactors, 4 installs, 5097 of 5101 refactors are the 64-update trigger
(15.6 % of B&B; a trigger change is c-mechanics, open).

### Lambda-cleanup lane after its iteration cap (2026-10-31)

Shipped (behaviour, seed panel, no knob): warm lambda-cleanup solves get
a 5000-iteration lane floor (see
[beers_lp.md](beers_lp.md#43-cleanup-lane)).
Measured and dropped (pin-node-lp report on the λ-cleanup lane cap;
screen patch `r64/scripts/rej-r64-capfut-futk-capmin-screen.patch`).
Census (seed 0, 300 s): the capped calls split into W1, huge LPs whose
native finish runs into the 10000-iteration limit (nursesched-medium 11
calls / 67 s of 284 s B&B, s250r10 5 / 116 s of 177 s, supportcase6 1 /
6.6 s, co-100 6 / 61 s), and W2, where it reaches Optimal (air05-0.5 246
calls / 57 s, cmflsp50 454 / 81 s, both changing the pick on 97-98 % of
them; co-100 7 / 48 s, the calls that give it its overlay incumbent).
**A capped call counts as futile** (no native finish, raw ranking,
back-off; seeds 0-1): nodes nursesched 1.26, s250r10 3.1, air05 2.6, but
co-100 loses its overlay incumbent on both seeds (gap 0.065-0.073 ->
0.208 %) and cmflsp50's gap goes 0.31 -> 16.3 % on both.  **The same only
after k consecutive futile calls** (k = 1, 2): leaves W2 alone and gives
nursesched 1.21-1.24 / s250r10 2.7-3.0 / supportcase6 1.7x nodes with
unchanged gaps, but co-100 still loses its incumbent 2 / 2 (seed 0: a
native finish succeeds right after a streak of 2-3 futile ones).
**Raising the cap floor for every solve** (the lane cap's floor, `kLaneCapMin`,
3000 / 10000): 10000 (lane only) wins W2 and nursesched / s250r10 (lane
iterations are cheaper than native ones) but co-100 loses its incumbent
2 / 2 -- the lane does not reach Optimal in 10000 iterations after a cold
start where the native solver needs 5-7k; 3000 costs nursesched 8 %
nodes (0 / 2: 3000 lane + 10000 native iterations per futile call).
**Warm floors 2000 / 3000 / 10000** (5-seed panel for 3000): smaller W2
gains (3000: air05 nodes 1.12, cmflsp 1.36, but eilB101 B&B 1.063 and
14 / 8 runs against 5000's 14 / 4); 10000 lost co-100's incumbent on
seed 1.  Not built (ceiling): **ranking from the lane's own point at
the cap** -- the lane stops in the dual phase on 60-100 % of the capped
calls (air05 at most 99 / 246, cmflsp 7 / 455, OR30x250 2 / 491 had
reached primal phase 2), so there is no stationarity-feasible point to
read; **bounding the native finish by the node LP's work** -- already
measured negative as the cleanup-lane time-limit study's `ITER_CAP` and the
λ-cleanup residuals round's `ROW_ITERS` /
`LIMIT_TOTAL` (co-100 needs 5-7k native iterations against node LPs of
~300-1200); **a W1 lever that keeps co-100** -- no per-call signal found
that separates co-100's successful long native finishes from nursesched's
futile ones (all are cold starts of a worker without a recent Optimal).
The lane's primal phase 2 (43 % of the lane's iterations on air05-0.5,
50 % mod010, 84 % nw04) is the cleanup objective's own work: air05 80 %
of it after a dual phase (cost-edit shifts removed), mod010 62 % (mostly
tree jumps), nw04 99 % primal entries on child calls (bound edits keep
the basis primal feasible); no cold primal starts.  Every lever on it
moves the returned vertex (the cleanup-lane vertex determinism study / the
tree-neutral tie-break study), so none was built.

### Refactor trigger on large LPs (2026-10-31)

Shipped (behaviour, no knob): FT / full PFI epochs whose build part B is
>= 2.5e5 units run past the 64-update cap while the cost rule's overhead
stays below min(1, (t / 64)^2 / 16) B, and an activation past the cap
keeps the checkpoint's own count of iterations since fresh values (see
[beers_lp.md](beers_lp.md#33-refactor-triggers)).
Measured and dropped (pin-node-lp report on the refactorisation trigger;
screen patches `r67/scripts/s1.patch` .. `s4-full.patch`).
**A 256-update cap everywhere** (`Tolerances::maxUpdates` 256, seed-0
census at 300 s): h80x6320d nodes 54568 -> 64360, but sp97ar 105927 ->
101364 and every small LP's tree moves.  **The same cost gate against
the full rebuild R instead of the build part B, no size floor** (extend
while kappa (t S_t - P_t) < min(1, q (t / 64)^2) R; seeds 0-1, 300 s):
q = 1/8: h80x nodes 1.24x (2 / 2), nursesched-medium 1.13x, but sp97ar
0.97x (0 / 2), nw04 0.89x (0 / 2), air05-0.5 0.95x; q = 1/4: cmflsp50
1.32x but air05-0.5 0.83x (0 / 2, its lane epochs pass at 45 %), sp97ar
0.96x; and the gate alone moves cap6000-0.9 (1 % of its lane epochs
pass), pg5_34 and interKP-500-100-3-1 even at q = 1/16, air04-0.1 and
l152lav-0.5 at q = 1/8 (bitwise check under node caps), hence the build
floor.  **Against B at q = 1/8** (floor 1e5): air05-0.5
nodes 0.84x (0 / 2), nw04 0.95x (0 / 2), neos-686190 nodes 0.90x, sp97ar
0.96x (0 / 2).  **Without the checkpoint fresh count** (B, q = 1/16): sp97ar
0.973x (0 / 2) -- every node after activating an epoch past the cap ran
fresh values and a full verification (sp98ic profile with
`Tolerances::maxUpdates` 256: `recomputeDuals` 1.1 -> 4.9 % of the samples,
`verifyFullPass` 1.4 -> 3.8 %).  **Counting the other solves' eta work
in kappa** (exports, edits; an instrumented screen): the overhead at the
cap moved by < 3 % except on sp98ic's lane (0.008 -> 0.023 of R) -- the
per-solve growth on sp9x was the fresh values above, not eta passes.
**Epochs up to 512 / 1024 updates** (`Tolerances::extendMaxUpdates`, seeds
0-2): h80x nodes 1.013 / 1.012, cmflsp50 0.992 / 0.996 -- past 256 the
fresh values every 64 iterations dominate; 256 kept.  **Longer epochs on mid-size LPs**
(mod010, neos-686190, OR10x500, interKP: measured break-even epochs of
77-115 updates, i.e. at most 1-3 % of an iteration to gain; the engine mode
choice study's FT
extension lost mod010's gap on 5 / 5 seeds): left on the cap by the
floor and the B / 16 gate.  **The floor at 1e5 build units** (first
candidate, five-seed panel): the gate also passed on interKP-500-100-2-2 (12 % of its
node cap refactors), OR10x500 (2-7 %) and rare mod010 epochs, moving
their trees for no gain (interKP B&B 1.004, OR10x500 0.998, mod010 TL
nodes 0.988 over ten seeds with the gap worse on 5 / better on 1);
raised to 2.5e5.

### Refactor cost per build (2026-10-31)

Shipped (bitwise, no knob): reuse of factor epochs released by their last
checkpoint mark, and a prefetch of the basic columns in the minor's input
pass (see [beers_lp.md](beers_lp.md#31-minor-lu)).
Measured and dropped (pin-node-lp report on the refactorisation cost;
patches `r71/scripts/l1.patch`,
`l1-with-shadow.patch`).  **The singleton phase in label space over a
row file kept between builds** (columns = basis positions read straight
from the CSC, rows = global rows from a persistent row file patched by
the positions whose variable changed since the last build; the work
files of the Markowitz phase compacted into local indices): bitwise
(8 / 8 node-capped runs identical, shadow build against the old builder
0 mismatches), the input step 117 -> 79 kcycles per build on mod010's
node route and 1377 -> 490 on nw04's, but the singleton phase then reads
the CSC and the row file cold instead of the compact copies just written:
per build mod010 node 572 -> 619 kcycles, lane 415 -> 486, neos-686190
node 681 -> 1029, probe 1285 -> 1632, h80x6320d node 2370 -> 3765 (its
row-file patch alone 1.36 M: long rows shift on every insertion); only
nw04 got cheaper (node 3764 -> 3439).  **Not built (ceiling under 1 % of
B&B on mod010-0.5 / neos-686190, seed-0 census):** PRICE memoisation (a
reduced cost whose column sees no changed y_i and an unchanged cost is
bitwise the previous fresh value; 16-67 % of the priced entries qualify,
on h80x 83-91 %) 0.23 / 0.81 % (h80x 1.0 %, nw04 0.56 %); an incremental
rhs of the x recompute (rows touched by changed nonbasic values, summed
row-wise in the same column order) 0.12 / 0.23 %; reuse of the Markowitz
search between consecutive factors 0.37 / 0.28 % (OR10x500 3.5 %), and
not provably bitwise: 91-99 % of the pivot pairs recur but the identical
pivot prefix is 2-15 % of k; the row file alone kept between builds
(the column copy stays) about 0.7 % on mod010.

### Refactor build (2026-11-01)

Shipped (bitwise, no knob): grow-only L / U entry files, the Schur
update by vector search for long columns, and the Markowitz row scan's
merit cap and threshold-failure memory (see
[beers_lp.md](beers_lp.md#31-minor-lu)).  Measured
and dropped on 2261 replayed builds of eight instances (lab
`r86/lab/`, base and candidate builders
side by side, bitwise compared, kcycles per build; report
pin-node-lp report on the refactorisation build).
**Branch-free singleton-phase loops** (the U row of a column singleton
and the L column of a row singleton write every entry at the next slot
and keep it by its state; the queue push likewise): phase A h80x6320d
259 -> 309, cmflsp50 1072 -> 1197, mod010 94 -> 99 -- the state branches
predict well and the conditional slot counter serialises the loop.
**Branch-free input copy** (every entry written to the minor and to the
A21 spill, kept by its row class; the counter of a skipped entry to a
spare slot): whole build h80x 665 -> 710, mod010 386 -> 415, air03
420 -> 446.  **Prefetching the scatter targets** of the transposed views
and the row file (16 entries ahead, write intent): slower on 7 of 8
(views air03 70 -> 80, mod010 61 -> 67), cmflsp50 views 1037 -> 1011.
**A row file of column-file positions instead of values** (phase A reads
U values and row-singleton pivots from the column file, which phase A
never moves): row file -18 to -20 % (cmflsp50 511 -> 418, h80x 93 -> 74,
mod010 47 -> 38), phase A +4 to +9 % (cmflsp50 820 -> 893, neos-686190
99 -> 105); whole build within +-1.6 %.  **Branch-free compaction**
(ceiling under 1 % of B&B on every census instance): compaction cmflsp50
301 -> 269, neos-686190 63 -> 52, but OR30x250 and h80x +6-7 %.  **The
row-scan prune as a per-entry `merit > best` test**: same work saved as
the shipped length cap, but OR10x500's search 267 -> 297 (code layout);
replaced by the cap computed once per best.  Lab caveat: two copies of
the same builder in one binary differ by up to +-10 % per phase from
code placement alone (interKP search 50 vs 69 kcycles); the lab compares
were made with `-falign-loops=64` and confirmed in situ (census, panel).

### Remaining probe scan and candidate-scan costs (2026-10-31)

Shipped (bitwise, no knob): the 1000-feastol acceptance window in the range
pre-test (see
[lambda_probe_propagation.md](lambda_probe_propagation.md#the-acceptance-window-in-the-range-pre-test-2026-10-31-bitwise-measured-neutral-not-merged)).
Measured, not built -- every item below 1 % of B&B on sp98ic_0_100 and
sp97ar_0_100, the round's threshold
(pin-node-lp report on the λ-probe's remaining row-scan cost;
sampler census seed 0 with the probe row-scan round's phase tags, node caps 80k / 60k, B&B
121.7 / 145.5 s; counters `mkcnt74.py` under
`r74/scripts/`):
**the HighsCDouble arithmetic that is left** (accepted candidates and
the relative-rule rejections the pre-test cannot prove): 0.20 s / 0.22 s
after the window test, under 0.2 %; an FMA error-free product would give
the same bits as Dekker's split product but needs a runtime-dispatched
clone with contraction off (the build has no `-mfma`) -- not worth it at
that size; **the one-infinity side's entry tests** (the contribution test
of every finite entry, 286M per run on sp98ic): 0.10 / 0.08 s; **the
fused capacity threshold** (`boundRange`, `variableType`, `max`): ~0.11 /
0.09 s plus the bound loads every scan needs anyway; the stored value
feeds the queue predicate, so skipping it needs the probe row-scan round's
change tracking,
which loses on short rows; **the column-bound loads of the entry loop**
(the largest remaining line of the scans, 0.3 s each): no layout lever
(the probe row-layout study); **a coefficient map for the anchored long row**
(the probe row-scan round's lookup walks
each changed column to find the row): the walk is 0.35 s of the lookup's
0.84 s plus 0.21 s of re-anchors (full scans) on sp98ic, at most 0.3 %;
**compact open-pair records** (pair fields next to the open list): the
pair-record lines of the candidate scan (validity tests, `pairs[i]`,
the reload in `complementarityPairValue`) are 0.52 s (sp98ic, 0.4 %) /
0.78 s (sp97ar, 0.5 %), the rest is random loads of the primal column's
bound, the dual column's bounds and LP value; **testing the LP dual
first** (one load fewer for pairs with a zero dual) keeps tight pairs in
the open list and moves work, not removes it; **the complementarity
propagation heap** (ascending sweep with in-pass marks; a sort-and-merge
would give the same order): 0.29 / 0.38 s (0.2-0.3 %); **the queue
predicate `markPropagate`** (the probe call-bookkeeping round's open item):
0.08 / 0.14 s on these
models (it is an OR item); **the tier-1 test**: 0.12 / 0.34 s.
The shipped window lever removed 72M HighsCDouble evaluations per run on
sp98ic (1.0 % of B&B in sampler samples) and left B&B unchanged on 20
paired seeds (1.000; sp97ar 1.005 on 10): after the probe row-scan round the
scans are bound
by the loads of the entries they visit, so every arithmetic-only item
above is worth less than its sample share.

### Cutoff-proof passes (2026-10-31)

Shipped (tree-changing, no knob): the unrefined bound first and the
failure estimate before the full check (see
[beers_lp.md](beers_lp.md#27-certificates)).
Measured and not kept (pin-node-lp report on node-route cutoff proofs;
rdtsc census per proof pass, seed 0, 14 instances, `r77/scripts/mkcen77.py`;
2-seed paired both-orders panels on CPU pairs 13:14 / 19:20):
- **Row-wise d~ for L(y) on sparse A** (the M7b row-wise pass, allowed
  when every column stores its entries in ascending row order: bitwise,
  28 / 28 trees identical): pass cost 0.72 -> 0.47 % of B&B on OR30x100
  (y 2 % dense), 1.05 -> 0.94 % 2AP05, 1.32 -> 1.21 % general30, else
  within 0.05 %; at the 0.3 nnz limit h80x and cap6000 (y 47 % / 27 %
  dense) rarely qualify, and forced always the h80x pass is slower (4.31
  -> 5.61 %).  Ceiling below 0.3 %.
- **Branch-free gather of the nonzero-y terms** of each column before the
  long-double sum (same terms, same order: bitwise, 28 / 28): the pass got
  slower everywhere (h80x 4.31 -> 5.51 %, cap6000 2.14 -> 2.73 %); the skip
  branch is not what the pass waits on.
- **Rounding and relaxed-bound charges in two sums** (two short dependency
  chains instead of one; c-mechanics in the last bits of the bound): B&B
  1.000, 12 / 12 trees identical (h80x 0.997, cap6000 0.997).
- **Branch-free side select** (`dj > 0 ? lower : upper` by bit masks;
  bitwise): 1.002, 12 / 12 identical.
- **The failure estimate as a class-a pre-test**: even an exact estimate is
  not bitwise -- a skipped BTRAN changes the factor's solve-path history
  for later solves of the same class (neos-686190 seed 0 moved with 0
  mispredictions in its shadow); with a cost-shifted basic the maintained
  duals are not y0 and the estimate can be wrong (pb6 1 / 335, sento1 2 /
  371 skipped checks would have claimed; general30 64 / 239 without the
  wrong-sign gate).

### Lane primal phase 2 kernels (2026-10-31)

Shipped (bitwise, no knob): see
[beers_lp.md](beers_lp.md#23-entry-perturbation-cost-shifts-and-primal-cleanup).
Measured and dropped (pin-node-lp report on the lane's primal phase 2 kernels;
patches `r76/scripts/l1.patch` .. `l7.patch`, census `mkq76*.py`).
**The branch-free ratio scan on every column** (l1 / l3, closed-loop
census, one run each): ratio test 0.63 on OR30x250, 0.79-0.89 on eilB101,
air05, enigma-0.9, lseu, 2AP05, but 1.05-1.30 on mod010, nw04, cmflsp50,
neos-686190, air03 and l152lav (1.4-1.7 with the perturbation branch
inside the loop and the loop inlined into `primalPhase2`, whose register
pressure spilled every pointer): the old branching scan costs 14-18
cycles per alpha entry where the sign pattern is regular (0.13-0.37 sign
changes per entry) and 21-38 where it is not (0.43-0.50), the
branch-free one 17-21 flat.  **Counting the sign changes inside the
branching scan** (to choose the form per scan): ratio 1.08-1.11 on
mod010, nw04 and l152lav (census replay) -- replaced by re-measuring in
the branch-free form every 16th scan.  **The fused update loop through
the member arrays** (l3 / l4, closed-loop census): updates 1.01-1.10 on 7
of 12 instances (air05 1.07-1.10; the member pointers and `vBaseValid_`
were reloaded after the stores); through local pointers it is 0.78-0.97
(census replay).  Not built:
**an indexed FTRAN of a_q** -- the lane's alpha columns are 55-99 % dense
on 9 of 12 lane LPs (the dense path is right), and the hyper-sparse and
dense triangular paths accumulate in different orders, so a path change
is not bitwise; **one division per candidate** (t and the exact ratio
from 1 / rate) -- not bitwise; **position-indexed basic arrays in the
primal phase** (the position-indexed dense FTRAN round's posX_ / posLower_
...): the remaining gathers of
the fused loop and pass A are ~6 of 11 loads per entry (estimated
ceiling < 1.5 % of B&B on air05 / nw04), and x would need the dual loop's lazy flush
discipline across the phase boundary.

### Lane primal phase 2 pricing (2026-11-14)

Census only, nothing built (pin-node-lp report on lane primal phase 2 pricing;
instrument `r119/scripts/r119-census.patch`, never committed; seed 0, the
2026-11-14 B&B anatomy's node
caps, 8 lane instances).  **The pricing scan over `pCand_` is 0.02-0.77 %
of B&B** (air05 0.77, mod010 0.22, OR30x250 0.21, eilB101 0.15, air03 /
l152lav 0.14, cmflsp50 0.08, nw04 0.02): the 2026-11-14 B&B anatomy's 10.3 %
for air05 was the
FTRAN a_q column of its table D read one column early (its "FTRAN 8.1"
is the ratio test).  Even a free scan cannot reach a 1.02 paired
geomean.  **`pCand_` already is a maintained violation list**: the dual
update adds only columns that become violated and pricing compacts the
stale ones lazily, so 55-94 % of the entries priced are violated (stale
6-45 %); 16-204 entries per call at 22-44 cycles each (eight gathers and
one division).  A flag-maintained list or dropping the non-violated
loads saves at most the stale share of an already sub-1 % bucket.
**FTRAN a_q has no reuse**: a call with the same entering variable and an
unchanged factor happens 0-438 times in 51k-797k calls (< 0.06 %);
a_q is 57-99 % dense on 7 of 8 instances.  The phase's weight is
FTRAN a_q (2.2-10.2 % of B&B), the ratio test (1.0-7.8) and the
updates (1.3-9.2), whose kernels the lane primal-kernel round already passed;
the FTRAN side is the FT U solve (lever 2 of the 2026-11-14 B&B anatomy).

### Lane bookkeeping outside the engine and branch selection (2026-10-31)

Shipped (bitwise, no knob): see
[lambda_cleanup.md](lambda_cleanup.md#lane-bookkeeping-outside-the-engine-and-the-verdict-2026-10-31).
Measured and not built (pin-node-lp report on lane bookkeeping outside the engine;
census `r78/scripts/mkq78.py`, `tbl-census-c1.md`).  **Sorting the
referenced columns alone** (2-seed paired panel): 1.000 -- the scan's
gathers were already in address order (one run of all 22299 columns on
sp98ic, 1-3 runs on sp9x / cap6000 / 2AP05 / OR5x100); it stays only as
the precondition of the paired pass.  **Anchored sums for the cleanup
rows' fixed-entry shifts** (`rowSides`, 2 sums of ~5400 entries per call
on sp9x): the whole row update is 1.25 % of B&B on sp98ic / sp97ar, 0.95
nexp, 0.4-0.8 elsewhere -- under the 1 %-on-three bar.  **Lazy extraction
of the cleaned duals** (only candidates read them): 0.8-1.0 % on sp9x /
nexp, < 0.5 elsewhere, and `cleaned_dual` is an output of every `run()`
caller.  **The weight pass** (incl. the cost edits): 1.8 % on 2AP05, 1.1
lseu, <= 1 elsewhere, dominated by the backend call.  **The native mirror
of the lane's edits** (`Highs::changeColsBounds` / `changeColsCost` behind
`HighsLpBackend::changeColBounds`: sorts, `assessBounds`,
`setNonbasicStatusInterface`, `HighsLp::clear`) is visible in the cleanup
bucket (~1 % of B&B on 2AP05, 0.2-0.3 % h80x / cap6000): an adapter item
(a lazy native sync), outside this round.  **The probe's pair values**
already skip ruled-out duals first (the probe row-scan round's
`dualSideRulesOut`).  Layout:
the paired pass build moved `HEkkPrimal::chooseColumn` (h80x node PADM:
+21 % of its samples, B&B 1.013 on 2 seeds against the anchored build)
and the OR10x500 control (no lane bookkeeping) reads 1.011 on 5 / 5 seeds;
no code of these rounds runs there.

### Lambda-probe propagation: behaviour levers (2026-10-25)

Shipped opt-in, **code removed in the first pruning pass**:
the row-side fixpoint (level 1: skip
a model-row side at its propagation fixpoint -- no bound feeding its
activity changed since its last scan and no bound was loosened, so every
candidate is rejected again; `2`: also a one-infinity side whose cached
infinite entry fails the one-infinity pre-test; trajectory-identical,
own `<true>` instantiations of the row scans and flagging copies of the
activity updates) and the stale capacity cap (keep the capacity threshold
of a dequeued row with no side to scan; class b).  Shadow (seed 0, 14
instances): 0 mismatches; OR30x100-0.50_10 131.4M side tests, 39.8M
fixpoint and 41.0M one-infinity skips, 37.1M of 84.8M dequeued rows need no
scan.  Probe row scans OR30x100-0.50_10 8.65 s -> 7.3 s (`=2`) -> 6.3 s
(`=2` + stale cap); apply / undo +0.15 / +0.06 s (dirty flags).  5-seed
panel (14 instances, one interleaved batch) B&B against the frozen tip /
the same binary off: `FIXPOINT=2` 1.001 / 0.998 (trees identical), with
`STALE_CAP` 0.999 / 0.996 (OR30x100-0.50_10 0.980) -- inside the +-3 %
batch-to-batch drift of the long OR runs.
**Campaign verdict (espresso 155 at 300 s, pin `a6138a399`, arm `FIXSTALE` =
fixpoint level 2 with the stale capacity cap, single run against the ON
arm of the same binary): total 1.047, B&B 1.028, 11 % fewer nodes at the time
limit (OR 1.028, xuLarge 1.116, sorrell 1.148, ex 1.107, neos 1.079; no
family under 0.95) -- NEGATIVE at scale, both knobs stay off
(`RESULTS-a6138a399.md`);
lungo 264 (same pin): total 0.990, TL nodes 1.028, gap 5 better / 1 worse --
mixed, not a default.
Measured and dropped (pin-node-lp report on the λ-probe's propagation levers;
a 48-core machine, seed 0 anatomy pairs or 5-seed panels as stated):
**Fixpoint by own deductions only** (a side's record stays valid while every
change since its scan was one of its own applied deductions; exact without
any monotonicity argument): would-skip 2-15 % of the sides (OR30x100-0.50_10
2.5M of 131M, OR10x250-0.50_2 1.0M of 20M) -- other rows' deductions on the
shared dual columns void it; the monotone record skips 30 %.  **Skipping one
side of a both-sides scan** is worth little on its own: 676M skipped entries
on OR30x100-0.50_10 took the probe's scan bucket from 8.68 to 8.38 s; the
row's cost is its bound loads and capacity maximum, not one side's pre-test,
so only whole-row skips pay.  **Reporting the near-tie and the infinite
entry through the default scans** (a mutable member written in the scan, or
an extra pointer argument tested in the loop): the default path's scan
bucket +8 % / +13 % on OR30x100-0.50_10 (knob off), so the fixpoint path got
its own instantiations.  **64-bit change stamps instead of dirty flags**:
apply +0.36 s on OR30x100-0.50_10 against +0.14-0.17 s for 16-bit flags (an
8-bit flag aliases every array of the update loop).  **A minimum row length
for the fixpoint path** (rows of at least 8 entries only, panel 2): no
change on the short-row instances (OR5x500-0.50_2 1.019, interKP 1.009 vs
the frozen tip), whose cost is the flag stores every row pays; not kept.
**Snapshot undo of the probe (lever 2 of the OR row-propagation census of the
λ-probe)**, ceiling only: doubling the
undo's activity arithmetic (a second HighsCDouble product and sum per entry)
moved the probe's undo bucket by +0.25-0.45 s on OR30x100-0.50_10 (of
53-55 s B&B), +0.03 s OR10x250-0.50_2, +0.015 s OR5x500-0.50_2, +0.004 s
general30: a restore saves at most 0.15-0.8 % of B&B before paying its own
first-touch saves, and the rest of the undo bucket is per-change bookkeeping
(stack, complementarity marks, cut-pool and objective updates) a restore
keeps.  Not built.  **Deep-gate share 0.15** (probe budget re-tune, panel 1,
70 seed pairs): B&B 0.997, 14 wins / 8 losses beyond 2 %, OR30x100-0.50_5
1.055 against OR30x100-0.50_10 0.956 and OR5x100-0.25_7 0.971: noise; the
probe's work-unit rate on the box (40-53 M units/s on OR, 24 M general30)
sits inside `kWorkPerTick`'s calibration, so the gate's budget in seconds has
not moved enough to re-tune.  **Memoising identical rescans** (the 0.07-2.6 %
of the OR row-propagation census of the λ-probe) is subsumed by the fixpoint
record: identical inputs
are the special case of an unchanged contributing side.

### Lambda-probe propagation: per-entry costs (2026-10-25)

Shipped: the one-infinity pre-test (a constant since the landing cleanup; see solver_options and
[lambda_probe_propagation.md](lambda_probe_propagation.md)).  Measured and
dropped (pin-node-lp report on the λ-probe's row propagation on OR;
seed 0, anatomy buckets in 2 alternating runs per arm, PC-sampling profiles):
all were bitwise and did not move the probe's row-scan time beyond noise, or
made it slower.  **Two-phase scan of the stationarity rows** (one-infinity
sides locate their infinite entry in the loop and evaluate it after;
hoisted integrality and bound pointers): OR30x100-0.50_10 8.75 -> 8.69 s,
OR10x250-0.50_2 0.77 -> 0.78.  **Branch-free range pre-test** (no
short-circuits): OR30x100 8.73 -> 9.18 s.  **Out-of-line HighsCDouble
candidate path** (small scan loop): OR10x250 -2.5 %, OR30x100 +0.8 %.
**Capacity in a separate pass**: no change in the profile.  **Branch-free
capacity step** (select instead of skipping fixed columns): OR30x100
8.73 -> 11.1 s.  **Capacity folded into two running maxima** with the floor
applied once: +10-18 % on all four instances.  **Hoisting two_product's
split of the per-column delta in the activity updates**
(`HighsCDouble::mulSplit`): apply and undo unchanged.  The scan is bound by
the gathered column bounds and the capacity maximum's carried chain, and
the activity updates by their HighsCDouble arithmetic, not by instruction
count or mispredictions.  Ceilings measured with a census (`census2.patch`)
and not built: **a row-level skip of zero-deduction sides** (the side's
largest entry test proves all entries skip) hits 26 % of the no-infinity
sides on OR30x100, 55-72 % elsewhere, but needs the same per-entry
quantities as the pre-test it replaces; **memoising a row's scan** within a
node evaluation: identical inputs in 0.07 % (OR30x100) to 2.6 % (OR5x500)
of the scans, and those deduced nothing; **an exact incremental capacity**
would move an O(row) maximum into every activity update (480M entries on
OR30x100 against 80M row scans).

### Lambda-probe propagation: what else was measured (2026-10-24)

Shipped: the B&B anatomy diagnostic (removed in the first pruning pass), the row pre-test's relative clause, the one-scan propagation of two-sided rows
(both constants since the landing cleanup) and the hoisted activity updates (see solver_options and
[lambda_probe_propagation.md](lambda_probe_propagation.md)). Measured and
dropped (pin-node-lp report on B&B outside the node LP,
seed 0 traces of every deep probe):
**A deep gate on the shallow round's yield**: deep probes whose first round
deduces nothing cost nothing (OR10x250-0.50_2: 64k of 85k deep probes, 0 %
of the deep work, 0 refutations); those with 1-4 shallow deductions refute
at 6-49 % (OR10x250) or 1-28 % (OR30x100-0.50_10), and no bucket of shallow
deductions or shallow work separates refuting from surviving probes.
**Skipping a column's deep probe after k consecutive survivals** (across all
nodes, reset on a refutation): OR10x250 k=8 saves 22 % of the deep work and
loses 18 % of the deep refutations, OR30x100 k=32 saves 34 % and loses 24 %
-- the survivor of the λ-probe pass and lanes report carry-over across
non-descendant nodes measured worse
for the same reason. **Deduplicating a round's deductions per column**:
nothing to remove, applied bound changes equal distinct columns per round
(OR5x500 3.02M / 3.02M, OR10x250 5.63M / 5.63M). **Undo by restoring saved
activities** instead of reverse updates: not bitwise (HighsCDouble
`a + d - d`, the scan renormalizes activities in place, capacity thresholds,
cut / conflict / objective propagators) and its ceiling is the undo share,
about 4 % of B&B on OR. **Skipping probes that queue no row** with a dry
run: 600k of 955k OR30x100 deep probes queue nothing, but each costs two
activity updates of a ~6-entry column (< 0.3 s of a 17 s probe).
**A capacity-free scan of sides with one infinite contribution** (54 % of
the entries the OR30x100 probe visits): the fused capacity threshold needs
the full scan, and keeping the stale value changes later `markPropagate`
decisions. **An LP-point witness filter for candidates**: the child excludes
the parent's point (it branched on a pair the point violates), so earlier
LP points do not witness the child's dual side.

### Cleanup-lane vertex determinism (2026-10-25)

Report: pin-node-lp report on cleanup-lane vertex determinism.
**A lexicographic second stage with generic costs inside the lane**
(prototype modes 4/5 of the lane's secondary objective in `cleanSecondary`, not
committed: fix the nonbasics with nonzero reduced cost, minimise a hashed
mass or the hashed weights over the face): dense vs sparse picks agreed on
6 of 8 traces, but the lane cost 1.4-3.4x per call (ic97 3.4x) -- the
face's bound edits and their restore overflow the dirty lists, so every
next warm solve is a full edit.  **Snapping the cleaned values to a grid**
(36-bit, feastol / 1024 dyadic, feastol / 1024 and feastol / 8 irrational):
the dyadic grids put the values' dyadic clusters on rounding boundaries;
the irrational ones still split equal values that differ by 1e-9..1e-7
inside the feastol-widened sliver (enigma-0.9 closed loop diverged at
1/1024 and at 1/8); replaced by the tolerance rerank.  **Dyadic rerank
cut-offs** (tolerance 0.5 / 2 / 8, positivity at 1 or 1.5 feastol): replay
disagreements 4-65 per trace against 0 for 0.37 / 0.618 / 1.3 / 3.7.
**eps 1e-4**: one enigma-0.9 seed in five diverges (a 0.01 move of one
dual changed the perturbed objective by 3e-9).  **The tie-break as a
default** (12 x 5 panel): B&B 1.038, nodes 1.036, 15 / 22 (ic97 1.32,
plusBCP 1.24, enigma-0.5 1.15; eilB101 0.82); with the dense factor 1.012
vs off.  **Other hash salts and data-dependent factors** (mass steered to
large / small |primal| pairs; 5 instances x 5 seeds): 1.057 / 1.089 /
1.006 / 1.141 -- the per-instance effect is a lottery, but enigma-0.5,
plusBCP and lseu lose under every fixed choice.

### Tree-neutral cleanup tie-break (2026-10-25)

Report: pin-node-lp report on a tree-neutral tie-break.
Judged on five small-LP instances (2AP05-25, enigma-0.5, general30,
lseu-0.9, plusBCP) x seeds 0-19 against knobs off (5 seeds were too few:
the cleanup-lane vertex determinism study's 12 x 5 panel ratio 1.038 had a 95
% CI of [0.98, 1.10]).
**Anchoring the generic factors to the previous cleaned point**
(tie-break mode 2, prototype: spread x K on columns that
were zero there; weighted coordinates only, cut-off 23.6 feastol): lanes
agree (replay 0 / 10 traces differ, closed loop 59 / 60), but nodes / B&B
1.053 / 1.039 at K = 4, 1.050 / 1.037 at K = 32 (1.060 / 1.038 with the
final cut-off).  **The cleanup-lane vertex determinism study's hashed
factors** on the same set: 1.054 / 1.040.
**Rerank tolerance 3.7** (closes the last closed-loop divergence: 20 / 20
enigma-0.9 + cap6000 seeds 0-9): 1.083 / 1.052; **with max-|primal|
order in the window** 1.069 / 1.040.  **The tolerance rerank alone** fixes
no vertex disagreement (offline on the cleanup-lane vertex determinism study's
replay values: 2AP05 160 -> 159,
plusBCP 30 -> 24, cap6000 782 -> 782 differing picks).  **Parent-pick
anchor in the rerank**: vacuous (the parent's pick is branched, never a
candidate in the child).  **Smaller eps**: selects the same generic point,
only less robustly.  Every 95 % CI above 1: the warm lane's pivot-history
point is systematically better on small trees, so no generic tie-break is
tree-neutral.  **The dense lane inverse** (on LPs of at most 200 rows,
the small-LP engine iteration round) without a tie-break: nodes 1.017, B&B
0.979 (CI [0.957, 1.001]); with the anchored tie-break 1.060 / 1.005.  Both
knobs, the cleanup-lane vertex determinism study's replay
mirror and agreement ctest were removed (no opt-in path without a default
use).

### Engine iteration cost on small LPs (2026-10-25)

Report: pin-node-lp report on the engine's per-iteration cost on small LPs.
**Dense inverse cache on the node route** (patch
`r50/scripts/wip-node-dense.patch`, not committed): B0^{-1} per epoch, etas
kept, the cache rebuilt by a copy of B0^{-1} and a replay of the etas after
every restore.  lseu seed 0 (timers): BTRAN 0.56 -> 0.13, FTRAN 0.51 ->
0.14, DSE FTRAN 0.65 -> 0.43 Gcycles, but refactor 0.40 -> 0.87 (builds
0.55), eta 0.43 -> 0.72 and the rebuilds 0.97 Gcycles (24k rebuilds, 525k
eta replays, ~40k cycles each against ~17k saved per solve); warm us per
solve +19 %.  enigma-0.9 (100k nodes): kernel 16.7 -> 13.4 Gcycles, B&B
0.93 on a different tree -- mixed.  **The lane's dense inverse above 200
rows**: ic97 (m = 365) replay 1.21x slower.  **A lane dense refactor every
32 updates**: 7-9 % slower than 64 (128 equal).  **The dense inverse
built by m FTRANs of unit vectors** instead of row blocks: 2x the build
(enigma-0.9 22.9 vs 12.0 kcycles per call).  **The lane's dense knob as a
default** (13 x 5 panel): B&B 0.997 with enigma-0.5 1.034, lseu 1.027,
cap6000-0.9 1.039 against enigma-0.9 0.927 -- tree changes, not seed-robust.

### Engine iteration leftovers (2026-10-25)

Report: pin-node-lp report on engine iteration leftovers
(patches under `r57/scripts/rej-*.patch`).  All bitwise by construction;
timing by the lane replay (deterministic, identical iterations) and node
panels with the arms run concurrently.  **A nonzero bit mask in the
dense triangular loop** (SSE2 compare per 16-block, visit only the set
bits in scan order, re-read the mask after a line was applied): lane
us/call 1.005-1.021 (plusBCP 1.021, 2AP05 1.017); **only for blocks with
<= 4 nonzeros**: 0.996-1.014 -- the branchy per-entry scan is not the
cost.  **The flat row pool emptied per epoch** (segments regrown at every
refactor): lane 1.006-1.014; kept with segments that persist.  **The
column FTRAN of a_q and the DSE FTRAN of rho in one pass** (two
pivot-space vectors, one sweep over the eta slots with the two divisions
independent, the tau part's path states and work counts withdrawn when
the alpha check rejects the pivot): node panel 1.000 against the same
code without it (2 / 2 of 24) -- the shared work is loop control, not
arithmetic.  **Skipping zero components in the dot-path eta BTRAN**
(bitwise: the sum starts at +0 and is never -0, so val * (+-0) changes
nothing for finite stored values): branchy 1.011-1.034 lane, node panel
1.012 (0 / 6); branch-free compaction of the nonzero terms before the add
chain 1.000-1.013 -- the add chain is not the bottleneck.  **A lazily
built row index** (catch up at the first row-path BTRAN): probe counts
show 67-92 % of the pushes are needed anyway (8-33 % saved of a ~2 %
item); not built.

### Engine mode choice (2026-10-30)

Report: pin-node-lp report on the engine mode choice
(patches under `r61/scripts/rej-*.patch`).  Forced-mode anatomy at seed 0
(15 instances, the eta mode and the Forrest-Tomlin mode forced engine-wide) and seed-paired
panels (22 instances x seeds 0-4, arms concurrent, 300 s; same-binary
batch noise: B&B 0.997, 17 / 13 runs beyond 2 %, instances +-2.7 %).
**Full etas on every engine, the lane included** (full eta mode):
B&B 0.986 (31 / 20) with the node-route wins of the shipped rule, but
seed-robust losses where no node epoch is compact: cap6000-0.9 1.070
(0 / 3, same node count), ic97 1.163 (0 / 4, nodes 1.14), mod010 solved
2 -> 0 of 5 -- the lane's compact epochs and the F5 ratio they feed;
shipped instead as the rule "compact only without the DSE tau FTRAN".
**Compact epochs everywhere** (compact eta mode, seed 0): OR10x250
B&B 1.22, enigma-0.9 1.29, 2AP05 1.26, neos-686190 1.17; only sp98ic's
time-limited node rate rose (1.14).  **FT forced** (Forrest-Tomlin on):
OR30x100 0.92 and neos-686190's probe 216k vs 266k cycles per iteration,
but enigma-0.9 1.21 (25.3k vs 21.0k per node iteration), ic97 1.75
(nodes 1.8x), cap6000 1.04; **FT off**: neos-686190 1.16, eilB101 1.20,
mod010 / nw04 node rates 0.85 / 0.89.  **A 128-update cap**
(`Tolerances::maxUpdates` 128, seeds 0-1): 0.994 overall, cap6000-0.9 1.041
and OR30x100 1.031 (0 / 2 each).  **FT epochs past the 64-update cap
without the 3e6 build-cost gate** (`rej-c2-ft-extend.patch`, five-seed
panel against the shipped rule): B&B 0.997 (19 / 12), neos-686190 0.933
(3 / 0), neos-1337307 node rate +9 % (gap worse 0 / 3), but mod010 gap
worse on 5 / 5 seeds, nodes 0.945, solved 2 -> 0 -- the FT U pass grows
with the epoch on mod010's dense spikes.

### Engine solve paths outside full mode (2026-10-25)

Report: pin-node-lp report on engine solve paths outside full mode
(patches under `r59/scripts/rej-*.patch`).  Bitwise by construction;
timed by `beers-lp-bench` arm-B replays of the recorded node-LP workloads
(deterministic, identical iterations, arms rotated per round, medians of
3-5) and paired rdtsc anatomy.  **An SSE2 select form of the indexed add**
(`add()`'s stored value -- the sum, kCancelled on cancellation, an
untouched zero -- as masks, the append counted instead of branched):
compact eta forward pass 1.135-1.168x per call (OR30x100, interKP),
replays 1.008-1.019 (OR30x250, neos-950242, neos-1337307); in the compact
expansion and the full-mode eta pass / FTRAN expansion neutral
(0.996-1.006) -- the add's branches are predicted, the select chain is
longer.  **A nonzero bit mask driving the FT dense U pass** (the block's
nonzeros visited from the top bit, the mask recomputed below an entry
whose column reaches into the block): replays drayage 1.043, nw04
1.080, neos-950242 / neos-1337307 1.001-1.008 -- as the engine iteration
leftovers round's mask in the
full-mode triangular loop, the per-entry zero test is not the cost.
**A21 terms of the dense FT expansion added to every target** (no
per-term pivot test; the positions holding appended pivots, the only
targets that hold a pivot, saved before and restored after): expansion
0.96-0.98x on neos-933966 but 1.19-1.92x on eilB101, 1.29-1.41x on
mod010, 1.03-1.19x on nw04 -- the O(t) save / restore costs more than
the test saves except on the largest dense expansions.  **Skipping a
refactor that rebuilds the current epoch** (t = 0, same header and LP
version): 0-2.7 % of the refactors (OR30x100 182 / 6634, lseu 76 / 3171,
enigma-0.9 64 / 29871), about 0.1 % of a run, and the F5 mode
bookkeeping runs at each refactor; not built.

### Verification and exit scans on large KKT node LPs (2026-10-25)

Report: pin-node-lp report on verification and exit scans on the large KKT node LPs.
Paired anatomy, three rotated rounds, against the shipped prefilter and
delta-pointer commits.  **Locals for the objective sums, counters and
array pointers in the entry shift loop** (bitwise): shift loop sp98ic 58 ->
56 us, sp97ar 80 -> 79, nw04 65 -> 61, h80x6320d 64 -> 77 (SR) -- neutral,
dropped.  **The reused response applied by swapping d into the shadow and
writing d + Delta into the other buffer** (one write stream instead of
two, bitwise): reuse pass sp98ic 53 -> 59 us, sp97ar 64 -> 72, h80x6320d
44 -> 47, nw04 85 -> 88 (the cold buffer costs more than the saved
stream) -- dropped.  **A branch-free verification delta loop** (skipped
entries as zero updates selected away): sp98ic 179 -> 200 us, sp97ar 248
-> 274, nw04 904 -> 846 -- the loop is not bound by the skip branch.
**A separate lane setting for the shadow duals**: not built; the lane's
extra iterations under SR are not systematic (open-loop replay of one
trace, shadow in the lane engine only: sp98ic +13 % over perturbation
seeds 0-4 with one seed lower, sp97ar -8 % on 3 / 3 seeds, neos-686190
+0.6 %, lanes below 1000 rows identical); they come from the removal
restoring exact reduced costs where the BTRAN + PRICE leaves 1e-20 noise,
which the degenerate cleanup LPs turn into different optimal bases.
Analysed, not built: **an exit scan cached per 64-block** (about 1800
scattered verification rewrites plus the pivots' alphaRow touch nearly
every one of sp98ic's 451 blocks per solve; the prefilter reads only the
status byte and d instead); **the verification delta from the pivot's
PRICE row** (PRICE skips basic columns, whose |d_j| <= tolD check is what
certifies y, and alphaRow times the step is not the y difference the
certificate charges); **a column-major delta pass** (not bitwise: the
per-column summation order follows the dirty-row order, which is BTRAN
order, not row order).

### Per-solve costs on large KKT node LPs (2026-10-25)

Report: pin-node-lp report on per-solve costs on the large KKT node LPs.
**Premise measured false (the engine per-solve fixed-cost round)**: that the
sp9x Optimal verification is
expensive because the entry perturbation's and the removal's BTRANs mark
its rows.  86 % of those rows (sp98ic 4542 of 5283 per pass) come back
with dy = 0 exactly (BTRAN of xi and of -xi on the same factor) and are
skipped; the verification's cost is the pivot's own y move (about 720 rows
of rho and 1300 delta columns per pass on sp98ic, 170-250 us), present
with any perturbation form; the shadow duals take the 4.5k rows out
(verification 291 -> 219 us), not the delta work.  **The verification's
per-column data (reduced cost, allowance, drift, stamp) interleaved in one
array** so a delta update touches one line: bitwise, but neutral in the
paired rotation (delta loop sp98ic 178 vs 178 us, sp97ar 248 vs 253, nw04
1031 vs 1024, h80x6320d 16.9 vs 15.7) -- not shipped.  **The shadow dual carried through the pivots
alone**: solved B&B 0.987, time-limited nodes 1.045, air04 1.042 (2 / 2
seeds beyond 2 %); with the perturbation reused for 32 solves the same panel gives
0.951 / 1.068 and air04 0.824, so the shadow is measured as the reuse's
prerequisite, not as an arm of its own.  Not built, with the reason:
**caching the exit scan per 64-block from the removal scan** (the
verification rewrites about 1800 scattered reduced costs per pass on
sp98ic, so nearly every block would be recomputed); **restricting the
removal / repair scans to the changed columns** (they also list wrong signs
within tolerance that predate the solve; not provably bitwise); **a delta
verification from the pivot's PRICE** (alphaRow times the step is not the
y difference the certificate charges; a coarser error bound would refresh
more columns fresh).

### Engine per-solve fixed costs (2026-10-25)

Report: pin-node-lp report on engine per-solve fixed costs.
**The exit scan as branch-free 64-blocks with a filtered dual measure**
(divide only where the quotient can reach the running maximum, an exact
filter): bitwise (34 / 34 seed pairs), but the scan was 1.3-1.8x slower
than the plain fused loop (sp97ar node 161 vs 118 us per exit, anatomy
instrument) -- the per-variable predicate work, not memory, bounds these
scans, so fusing three predicates saves little over three block scans
(microbenchmark `r44/mb/scan_bench.cpp`).  **The fused exit scan with the
measure on the cleanup lane** (which reads none): lane zero-pivot scans
+35-55 % until the measure was made optional.  **Drift-mark reset modes 1 /
2** (clear the drift mark after a clean measurement): 5 seeds x 16
instances B&B 0.993 / 0.995 but enigma-0.5 1.10 (nodes 1.14, 4 of 5 seeds
worse), lseu 1.06 / 1.03 (nodes 1.11) against general30 0.96, ic97 0.93,
sp98ic 0.96; the fresh values at the exits change the trees where the mark
was set, so the saving is not seed-robust (code removed in the first pruning
pass).  Not retried: the small-LP fixed-cost study (entry perturbation,
eilB101 cleanup)'s
perturbation forms (the entry perturbation and its removal are the
largest per-solve fixed cost on sp9x, 190-300 us each).

### Lambda-cleanup lane on small-LP trees (2026-10-25)

Report: pin-node-lp report on the λ-cleanup lane on small-LP trees.
Replay of seed-0 traces (`beers-lp-cleanup-replay --arms beers-lp`, 8 small-LP
trees, us per call relative to the default lane): **bound edits before
cost edits** (dual simplex under the old costs, then primal phase 2 under
the new ones, instead of shifting the cost-edit wrong signs): iterations
0.89-1.08x, time 0.98-1.09x (only ic97 below 1) -- the shifted solves are the hard ones, not
wasteful ones; **a higher eta-work refactor trigger on the lane**
(workTrigger 4 / 8 instead of 2): refactors 0.4-0.9x, time 0.99-1.08x;
**dual-only method** (dual simplex only in the lane): 0.99-1.16x;
**the parent call's basis after a tree jump** (`PCR_PARENT_BASIS=1`):
iterations 0.84-0.98x (enigma-0.9 jumps 53 -> 33), but the cold install
costs more than it saves on these LPs: time 1.01-1.60x except enigma-0.9
0.92x.  **Removing HiGHS's edit calls from the lane** (ceiling, values
written into the HiGHS model directly, 3 seeds x 8 trees): B&B
0.975-1.006, lane 0.90-1.00 -- not worth a deferred-edit layer over every
backend entry point.  **Skipping single-violation solves** (skip the solve
with one violated pair; the replay of the cleanup-lane small-LP study, seed 0:
16 % of enigma-0.9's calls
and 24 % of its lane time, lseu 13 % / 9 %): seed panel (seeds 0-4, 16
instances) B&B 0.995 over 80 runs, 24 wins / 14 losses beyond 2 %, lseu
0.909 (nodes 0.932), 2AP05 0.968, but enigma-0.5 1.100 (nodes 1.105),
plusBCP 1.010, cap6000-0.9 1.019; the next call starts from an older basis,
so trees change on every small-LP instance.  Not seed-robust; code removed
in the first pruning pass.

### Small-LP per-node overhead (2026-10-25)

Shipped: the bitwise per-node changes listed in
[beers_lp.md](beers_lp.md#9-mip-side-changes-shipped-with-the-engine).
Measured and dropped (pin-node-lp report on per-node overhead on small-LP trees):
**A branch-free `DualSimplex::infeasibilities`** (primal side by the
violation bit masks, dual side as 64-variable blocks flagged branch-free
and rescanned with the division): bitwise, but ic97_potential B&B 40.8 ->
42.2 s (means of 5 runs each, +3 %); the flagged blocks are the common
case at an optimum (small in-tolerance wrong-signed reduced costs), so most
blocks are scanned twice.  Considered and not built: **reusing the exported
column duals for the fixed-variable statuses of `getBasis`** (1.6M of the
dual recomputations on ic97, < 0.1 s; an inexact shared snapshot reports
its base's duals, so the reuse needs a live-state-only guard);
**splitting the row-dual export from the column duals** (the redcost
callers fetch both through `getSolution`); **skipping zero-cost columns in
`resolveLp`'s objective sum** (about 1 % on cap6000-0.9, exact only with a
finiteness scan of the skipped values); **bypassing HiGHS's sort and copies
in `changeColsBounds`** (maxHeapsort 1-2 % on enigma-0.5, but the node
domain's changed-column list is unsorted and the HiGHS model must stay in
step); **linking queued nodes' bound sets lazily** (cap6000-0.9 still spends
several % of B&B inserting into them after the end hint; numNodesUp/Down and the prune check
read them, so a lazy form must flush before every query).

### Face-canonical LP: start bases and skips (2026-10-24)

Shipped: the face strategy's objective cache and lean pair scan, and
the face start rule (a constant since the landing cleanup; see
solver_options' Removed options).  Measured and dropped
(pin-node-lp report on the face-canonical LP lane, seed 0):
**Primal simplex from the node basis for every face solve**: native,
OR10x250-0.50_2 49 iterations per solve against 11 warm dual (dives 33-49
vs 3-5); only after jumps does it win. **Dual simplex from the node basis**
(the face objective makes it dual infeasible): 146 iterations per solve.
**Skipping the face LP when the node point is already the face optimum**:
the returned point equals the node point on 1-7 % of the solves (OR30x100
1746 of 71456), and those are the 0-1 iteration solves; proving it needs a
pricing pass with the node basis.  **Restoring the parent's face basis
after a backtrack** (per-depth slots, cold restore): jumps 81 -> 69
iterations on OR30x100 (choosing the closer of slots d-1 / d by bound
distance: -13 % lane iterations, fires on 3 % of the solves) -- the parent's
face is not much closer than the last one, the node vertex is.  **Keeping
factor and DSE weights across solves** is already the lane's behaviour (one
resident engine, constant cost; refactors are the update cap's).  **A
cheaper edit path**: the two bound sends cost ~6 us per solve (4 % of the
face bucket), mostly in the HiGHS model's `changeColsBounds` /
`changeRowsBounds`; not changed.  **The node-start rule on neos-933966**:
optimal faces with ~27k dual-degenerate nonbasics; the first primal start
ran into the 20000-iteration limit, hence the 1000-iteration cap and the
sticky switch-off.

### Face-canonical LP: starts, routes and skips (2026-10-25)

Shipped: the selector's face point reused by the strategy, node starts for
dives whose face moved like a jump, restore after a failed node start,
the native face lane after repeated cap declines, a cold first face solve,
no quality measures
(see [beers_lp.md](beers_lp.md#44-face-lane)).
Measured and dropped (pin-node-lp report on the face-canonical LP lane, part 2,
seed 0, shadow lanes that re-solve every face LP without touching the
tree): **Primal simplex from the node basis for every dive**: OR30x100-0.50_10
33.5 iterations per dive against 3.2 warm, OR10x500-0.50_9 154 against 3.9;
only dives with more than about (n+m)/4 bound edits gain (shipped as the
`face_moved` rule).  **Dual simplex from the previous face optimum after a
jump** (the rule before the first face-LP lane round) re-confirmed worse: 81
vs 33 (OR30x100), 242 vs 33
(OR10x500-0.50_10).  **Primal start on lane rebuilds** (row-set changes):
212 vs 279 iterations (OR10x500-0.50_10, 22 rebuilds), 195 vs 257
(OR10x500-0.50_9, 46); ceiling 0.1 s of 45-95 s B&B, not done.
**No cleanup-lane cap for the face LP** (lane cap off) on
neos-933966_0_100: the first face solve ran the engine into the
20000-iteration limit, the selector got no point and turned the face rule
off.  **The face LP native everywhere** (`bilevel_node_lp_face_lane=off`): faster only on
neos-933966 (30-node cap: face 37.6 vs 45.3 s); on the OR cells the lane is
2-3x faster (the 2026-10-22 B&B anatomy), hence the decline-driven switch instead.  **Other starts for the first face solve** (the selector's, seed 0 on
neos-933966_0_100: 17350 dual iterations from the node basis, 14.4 s):
native primal from the node basis hit 20000 iterations (13.9 s), barrier +
crossover 15.7 s; native cold dual simplex (11917 iterations, 6.9 s) was
shipped for the first solve only -- cold on every lane rebuild costs the OR
cells 2-3x the iterations (OR10x500-0.50_9 805 vs 263 per rebuild).
**Bitwise ceilings below 1 %**: reusing the node engine's factor for node
starts (~6000 starts x ~65 us install on OR30x100 = 0.4 s of 52 s; two
engine instances, no shared factor), certifying "node point is the face
optimum" by a pricing pass (the returned point equals the node point on
0-27 % of the solves, all 0-2 iteration solves of ~80 us: <= 0.2 %), skipping
solves with no bound edit (none exist apart from the selector duplicate),
a direct bound path into the lane (~5 us of 36 us per dive, <= 0.6 %).

### Probe policy on the engine route (2026-10-24)

Report: pin-node-lp report on probe policy on the engine route;
prototype patch `r35/g1-prototype.patch`, never committed.
**Decision-yield floor** (a floor and a window W: stop an LP
loop of an engine pass once its decisions over the trailing W effort-s fall
below theta x W). Exact prefix simulation over 96 pass censuses (the seed panel of the large-LP probe-route study + the engine-route probe policy round): no (W,
theta) cuts nursesched-sprint02's good-start row loop (420 LP refutations,
15.6 effort-s, 18-27 per effort-s) without cutting OR10x500-0.50_2's
(88 refutations, 6-8 per effort-s); the gainers' LP loops are too short to
reach a window. Live, W=3 theta=6: OR10x500 88 -> 18 sides, total 1.23x at
seeds 0 and 3 (nodes +35-48 %); nursesched good start (PADM floor off) seed 4
pass 16.4 -> 4.8 s but nodes 113 -> 592 (total 44.3 -> 24.9 s), seed 2
26.2 -> 12.4 s; nursesched default seed 0 1043 -> 1022 sides and
11.7 -> 37.4 s (59 -> 1771 nodes). The engine's extra LP refutations are
worth their price where they come at a moderate rate, and their rate does
not tell the instances apart (cost per decision, LP solves per decision,
iterations per decision relative to the root LP, base objective movement,
re-solve pivots and decision cascades were all checked; nursesched sits
mid-pack in each). **Rebase hold** (no base
re-solve after a capped one until the pass's first LP refutation): irp
saves one capped 2000-iteration re-solve (pass LP 2.33 -> 2.03 s, same
1643 sides), but neos-686190's first re-solve caps and the next one
converges at the same signal (sweep decisions only, no LP refutation):
held, its sides start from the capped state, never refute, and the pass
keeps 981 of 3674 sides; full runs seeds 0/1 go from Optimal in 196 / 183 s
to the time limit at 3.5 / 3.1 % gap. The two-capout stop
(`kRebaseCapoutStop`) stays.
**mushroom-best per-iteration gap**: not a phase / leaving-row lever. The
engine's sides cost 241-282 us per iteration whether chained from a capped
state or restored from the base, and native's converged sides cost 249-374;
only native's capped chained sides are cheap (68-127 us, dual phase 1, the
dual phase 1 and leftovers round),
and those decide nothing in either arm. Both passes end at the dead-tail
gate after 2 effort-s with the same single (propagation) decision; the
engine charges 75-92k ticks per iteration against native's 155-173k, so
its tail lasts longer in wall. The tick clamp's floor never
arms on the probe copy (no native iterations sampled there).

### Tick calibration: engine work model and PADM floor (2026-10-24)

Report: pin-node-lp report on the tick calibration.
**"Dense LPs over-charge 2x relative to sparse ones" is not a density
effect.** Against wall at 2.1e8/s the M4f engine units over-charge sparse
mid-size LPs as much as dense ones (OR10x250 3.2, interKP 2.9, eilB101 5.4
at 7-28 nonzeros per row against xuLarge 4.2 / bmilplib 4.4); the 2x was
engine against native ticks, and native ticks are no wall measure (the
the tick-cap band lifts h80x6320d's charge 4.7x towards them). A
per-nonzero (density) correction of PRICE alone does not close it: the
engine's PRICE is a minority of its wall; the per-solve passes and the
factor-line rate are the error. **Features that did not help** the
engine fit (least squares, 15 instances x 2 lanes, ticks/wall spread):
the CHUZR / ratio-test sweep counter in place of an O(m) per-iteration term
(5.0 vs 2.7), lane-specific coefficients (2.7-2.9), refactor count / fill,
nnz per solve or per iteration (no gain); a minimax refit reaches 1.8-2.0,
not 1.5, and leave-one-instance-out fails on the large-m few-iteration
family (h80x node 0.37, neos-950242 node 0.51, sp98ic node 2.91 of the
centre): their per-solve cost has no counted proxy yet. **The model as
the charge (the wall-calibrated engine model)**, the seed panel of the tick calibration
(31 instances x 5
seeds, `-t 300`): total 1.018, seed-robust losses air04-0.1 1.124 (0 / 5),
mushroom-best 1.057, OR30x500-0.50_5 1.025, eilB101 1.162, nursesched-sprint02
1.168, no robust win: the probe's effort-second gates were tuned on the
over-charging M4f units and its cap-outs double. With the tick split's split (below)
the model, the gate clock, the `BEERS_LP_TICK` trace and the work tallies were
removed in the first pruning pass. **PADM:** a
per-solve nnz term without the cold-start flag (fit 21 ticks per nonzero per
solve) would charge every warm 0-iteration re-solve; only solves that start
without a basis pay it. The nnz floor's over-charge is not its only error:
HEkk's update ticks alone run 2-7x the wall on factor-bound blocks (OR,
eil33, l152lav, mod010, air03 2nd blocks), outside any floor. **The
pure-integer policy-cost study's
nursesched-sprint02 knife edge is not a floor artefact:** with a floor
that tracks wall (0.8x on that block) the root PADM 1st block still stops at
93% of the 15.4k iterations it needs on seeds 0 and 1 (completes on 2, 4);
its first alternation overruns the 3.74 s probe in wall time too.
**The floor model as a knob** tracks wall
better (charge/wall 0.24-1.61 against 0.00-5.0) but the seed panel of the tick calibration
(31 instances x 5 seeds, `-t 300`) is 1.008 total with no seed-robust win
or loss; its decision changes are nursesched-sprint02 seeds 2 and 4 (root
PADM completes, total 15.0 -> 25.8 s and 15.7 -> 43.4 s) and sp97ar's root
clamp stops 5 -> 0 (no wall change). Code removed in the first pruning pass, with the HEkk
PRICE / sweep / auxiliary-solve counters that fed it.

### Lambda-cleanup residuals: W1 first calls, refactor interval (2026-10-24)

Report: pin-node-lp report on λ-cleanup residuals.
**A size-relative per-call iteration limit** (a limit relative to the row count,
limit = 1e8 / cleanup rows): s250r10 cleanup 137.7 -> 6.4 s, but co-100
never reaches its first optimal cleanup basis (it needs 2 x 10000 + 8767
iterations, then answers 109+ calls, some of 5000-9555 iterations) and
loses the gap-zero overlay incumbent (gap 0.0645 % -> 0.208 %, seed 0). A
node-relative budget fails the same way (the cleanup-lane time-limit study: W2
Optimal calls reach
1394-8136x the node LP's iterations). **Counting the lane's iterations
against the native continuation's limit** (lane and continuation sharing one limit):
saves 9 % of a futile call but moves where long progress calls stop
(co-100 nodes 217 -> 105, trees change on irp and air04_0_100).
**A fixed larger update cap on the cleanup lane** (256): h80x replay
0.585x but air03-0.1 1.42x, l152lav 1.36x, mod010 1.21x, sp98ic 1.30x.
**The give-up as a default** (give up after 3 futile calls, seed panel 0-4): more
nodes on nursesched-medium / s250r10 on every seed but no gap or time gain, and on co-100
seed 2 the worker gave up before its first optimum and lost the overlay incumbent (gap
0.0558 -> 0.208 %); seed 0 it cut cleanup time on nursesched-medium 71.7 -> 18.6 s
and s250r10 137.7 -> 64.0 s with identical final gaps.  No time or gap gain on the
panel; code removed in the first pruning pass. **The lane extension floor as a default**
(the lane's epoch-extension gate at 0): pooled gap 0.927 but air04-0.1 B&B 1.15x (4 of 5 seeds
slower); stayed opt-in until the refactorisation-trigger study, whose relative
extension rule (every
engine) takes the h80x lane gain by default and leaves air04-0.1 on the
cap, so the knob was removed.  Kept opt-in: the row-pool refactor trigger; proposed default
`BEERS_LAMBDA_CLEANUP_PV_INCR=1` (see solver_options).

### Wall-calibrated work clock for the heuristics (2026-10-24)

Report: pin-node-lp report on the tick split. **Moving the heuristics' clock
to the engine model of the tick calibration loses search.** With
the probe's gates held on the default clock (tick split mode 1), the
callbacks' `synthetic_ticks` read the main LP's model charge, which is
0.2-0.6x the default on mid-size engine node LPs, and that clock sees no
other lane (cleanup workers, probe copies, PADM). Node heuristics then
start late: seed 0, `-t 300`, eilB101 node-PADM improvements 8 -> 0 and
1.13x; time-limited air03-0.1 loses its pair restart (gap 1.89 -> 7.41 %),
mod010-0.5 gap 0.053 -> 0.149 %; wins OR10x500-0.50_2 0.93x and l152lav-0.5
gap 0.145 -> 0.072 %; total over 31 instances 1.000. The default charge's
over-count of the node LP was standing in for the unseen lanes. `=2`
(heuristics stay on the gate clock) reproduces the default trees. A wall
clock for the heuristics has to sum all lanes, not recalibrate one.
**The root-PADM probe re-tune is instance-shaped.** `BEERS_PADM_PROBE=0.2`
with the PADM floor model is chosen so nursesched-sprint02's first
alternation (charged 3.59-3.74 s under the floor model) stops again on all
seeds; it keeps nw04 (needs 6.6 of 9.0 s) and stops mushroom-best's dead
first alternation at 9.0 of 9.09 s, both by margin of the same order as
the seed spread, so it stays an opt-in pairing.
**The floor model carries no win of its own (the seed panel of the tick
split).** The pairing
(tick split mode 2 + the PADM floor model + `BEERS_PADM_PROBE=0.2`,
31 instances x 5 seeds) is 0.988 overall, but both seed-robust wins (air04
0.955, mushroom-best 0.689: dead first alternations cut shorter) come from
the probe fraction alone; the floor itself only adds sp97ar's root incumbent
(no gap change) and makes nursesched-sprint02 run its stopped first block
about twice as long in wall time (1.03-1.06x on identical trees, against
0.97x for `BEERS_PADM_PROBE=0.2` alone). **Tick split mode 2 is pure
neutral** (1.001, identical decisions on every solved instance-seed): moving
the deadline-like budgets to the calibrated model changes nothing measurable.
Code removed in the first pruning pass (the split, the model, `gateEffort()`).
**A smaller root-PADM progress probe (`BEERS_PADM_PROBE=0.2`) is not a free
win.** 39 instances x 5 seeds: 0.980 overall from cutting dead first
alternations (mushroom-best x2 0.69, air04 0.97), but air05-0.5's useful
first alternation (0.85-0.86 of the 0.25 probe) is cut on 3 of 5 seeds, its
root incumbent is lost and the time-limited gap doubles (7.3-8.7 ->
15.1-15.3 %). Dead and useful first alternations share the 0.8-1.0 band of
the probe, so the fraction alone cannot separate them.

### Lambda-cleanup lane on the time-limited set (2026-10-24)

Report: pin-node-lp report on the λ-cleanup lane on the time-limited set.
**Node-basis start after a tree jump** (an opt-in switch,
never committed): jump-call iterations 2.2-10.8x on 7 of 8 instances
(0.88x eilB101); the basis pool (removed in the
second pruning pass) is the better
jump start. **Removing the candidacy weight flips** (1 <-> 1.1 of
`BEERS_LAMBDA_CLEANUP_NONCAND_W`, which are the bulk of the cost edits on
air05/air03/h80x): replay iterations 0.92-1.06x on 14 traces, so the
primal phase-2 work comes from the weights switching on and off with the
node point, not from the tie-break; no knob.
**Node-relative iteration cap** (4x the node's iterations, removed
after the seed panel): seeds 0-4, total time air04-0.1 1.73x (5/5 slower),
air05-0.1 1.24x (4/5), final gap l152lav-0.5 0.45 -> 1.75 % (4/5 worse),
mod010-0.5 0.069 -> 0.185 % (3/4); the picks it gives up cost more than the
iterations it saves. Kept: the back-off (then a
former knob, a constant since the landing knob deletions; W1 gain on all
seeds, no seed-robust loss).

### Small-LP entry perturbation cost and the eilB101 cleanup (2026-10-23)

Report: pin-node-lp report on the small-LP fixed cost.
**Cheaper entry perturbation** (ic97: perturbation + shift removal are 40 %
of the engine's warm-solve time, 77 of 191 us per solve): Koberstein's
section 6.3.1 stall rule instead of the entry perturbation
(the lazy form), nonbasic columns only
and only solves entering with >= 5 infeasibilities
(at least 5 entry infeasibilities) all need fewer replay iterations, but the trees
grow: 12-instance panel B&B 1.36x / 1.10x / 1.15x, general30 1.34-1.56x,
lseu 1.22-1.89x, ic97 nodes 1.9-5x. The perturbation's tree value is the
optimal-face vertex it selects, which needs the basic columns perturbed. Code
removed in the third pruning pass (section below).
**Bitwise loop tightening** (perturbable-column list, fused removal,
branch-free block prefilters for the repair and removal scans): 0 of
243,098 replay records differ, wall 0.999-1.001 -- the blocks almost
always contain a wrong sign and the loops are not the cost; removed.
**Reusing the shift removal's BTRAN + PRICE at the next entry** (negated,
bitwise when the factor state and the input match): the input matched on
0 of 39,403 ic97 entries (removals see 2-3 basic shifted columns after cold
restores, entries 30+); not kept. **Adaptive DSE weight pick on the cleanup
lane** (alternate approximate / exact over the first 2 x 16 warm solves,
keep the cheaper by charged work, then by iterations): the work model
charges the tau FTRAN above its time and the alternating trial does not
predict the sustained iteration counts (eilB101 trial 121 vs 137
iterations in favour of approximate, sustained 127 vs 104 for exact);
removed. Kept opt-in then: exact cleanup-lane weights on small LPs and
the cleanup basis pool; both neutral in the 2026-10-24 campaign,
code removed in the second pruning pass (section below).

### Lambda-probe and lambda-cleanup lanes (2026-10-22)

Shipped: the λ-probe survivor skip and the shared cleanup pair values
(constants since the landing cleanup; see solver_options' Removed options). Measured and dropped
(pin-node-lp report on the λ-probe pass and lanes):
**implied refutations** (stop a deep probe once its cascade sets the dual of
an already refuted candidate to <= 0): OR10x250 seed 0, 145764 deep probes,
not one cascade reaches another candidate's dual bound -- the cascades
(141 bound changes per deep probe, 2-3 rounds, spread over the length-7
stationarity rows) never touch other duals' upper bounds. **A round cap on
deep probes**: 95 % of surviving deep probes end within 7 rounds, none
beyond 31, so there is no long tail to cut. **Survivor marks across
non-descendant nodes** (mode "3" of the first prototype: keep the marks
after a backtrack or queue jump): OR10x250 seed 0 refutations 15544 ->
13924, nodes 4346 -> 4607, B&B no better. **The survivor skip without a
cost gate**: lseu-0.9 nodes 1.10-1.19x, ic97 1.12-1.21x (seeds 0-4) where a
deep probe costs 36-61 work units -- hence the 256-unit gate.
**Warm-starting the cleanup LP from the parent call's basis after a jump**
(replay, `PCR_PARENT_BASIS=1`): eilB101 iterations -15 %, time -7 %
(~3 % of B&B), not worth a per-node basis store. **Primal phase-2 knobs on
the eilB101 cleanup lane** (Dantzig pricing, exact weights, no bound
perturbation): 111 -> 135 / 114 / 111 iterations per call, all slower.
**Sparse weight / bound passes in the cleanup update** (only the pair-dual
columns): bitwise but no measurable time on ic97 / 2AP05 / lseu.
**Skipping the cleanup when the ranking cannot change the pick** (one
candidate): 0.1-6 % of calls except lseu (13 %), and the skipped solve
changes the next call's warm start, so it is not trajectory-neutral.

### Probe decision-value gate refinement (2026-10-22)

Shipped: the decision-value gate in mode 5 (`kProbeValueGate`; bit 4: propagation refutations and
decision cascades make a batch informative). Tried and rejected on the way:
**propagate every decision while the gate is on** (to have each batch's
cascade complete at its own verdict): h80x6320d fell from 4294 to 3
decisions. Its fixings are rediscovered one by one as propagation
refutations of the evals while the decision cascade waits for its 8th
decision; propagated at once they become 779 cascade bound changes, the
first 50 evals then refute nothing by propagation and the adaptive
per-eval propagation switches itself off for the rest of the pass. The
shipped gate keeps the 8-decision cadence and withholds the verdict until
the group has propagated. **An engine tick floor per row** (to align the
probe gates' wall with native's): over 31 probe passes native's ticks per
iteration range 3.4-331 per row and native's ticks per wall-microsecond
222-1408, so no per-row or per-wall rule reproduces native's clock; the
engine/native tick ratio spans 0.01-2.7 on the same panel. **Ratio-test
knobs on mushroom-best's probe sides** (no tie ladder: 7.2k ->
35.6k iterations; tie-break mode 2, the pinned gate at 10000 rows:
iterations and per-iteration cost unchanged).
(pin-node-lp report on out-of-tree losses of the engine route.)

### Probe decision-value gate (2026-10-21) -- default withdrawn

**Withdrawn as default (2026-10-21, lungo campaign on b2a2a57c7):** with the
gate on, the probe decided far fewer sides on 10 lungo instances whose
base re-solves were idle but whose fixings still mattered: h80x6320d 4294
-> 867 sides, root bound after separation 36554 -> 16356, gap at 300 s
0.98% -> 24.3%; OR10x500-0.50_2 88 -> 23, OR10x500-0.50_8 86 -> 28,
OR10x250-0.50_1/_2 46/40 -> 12/15, sp97ar 3189 -> 2840. An idle base
re-solve only says the LP optimum already satisfies the decided side; the
fixing still feeds propagation, separation and the final root bound. The
panel of the probe decision-value gate study had no such instance.
Gate mode 1 stayed as an opt-in until the squashed PR #49
review fixes (2026-11-12); the switch itself was removed on 2026-11-19
(solver_options, Removed options).


(pin-node-lp report on the probe decision-value gate.)
Shipped: gate mode 1 (idle refutations do not revive the
yield stall). **The dead-tail clock alone (bit 2)** stops ns1688347 at
eval 1190 of 1376 instead of ~730: with no moving decision the allowance is
the 2 effort-s floor, and the engine's probe solves are charged ~8k ticks
per iteration against native's 43-58k on this LP (equal wall per
iteration), so 2 effort-s is most of the pass. **Fixing the tick charge
(c)** does not stop the pass on its own: the tail allowance scales with the
charge (decisions every 0.2 effort-s at any uniform scale 1-10x; census
simulation), the probe copy has no native iteration sample on ns1688347
(warm solve 0 iterations; native zero-iteration solves charge 0 ticks, so
no per-solve calibration exists), and native's own rate on the same LP is
15.6k/it on the cold root vs 43-58k/it on probe sides. **The base
objective** is not a value signal: it is constant over every base
re-solve of the pass on ns1688347 (decisions worthless for the tree),
neos-686190 (decisive) and interKP-500-100-3-1. **An effort or
iteration budget relative to the root LP** has no separating threshold:
neos-686190 needs > 23x root iterations between moving decisions (5.8k vs
256), ns1688347's native pass ends at 27x (14.4k vs 526).

**λ-cleanup per-call simplex choice and path-keyed bases: closed, never
default.** Two levers on the pair-branching cleanup LP: choosing primal
instead of dual simplex per warm solve (`CHOOSE_SIMPLEX`, with a structural
size guard: primal only if n+m < 3000 or nnz >= 1.9(n+m)), and restarting
from the basis stored for the current path prefix (`PATH_BASIS`, 16 MiB per
worker, deepest-first eviction). Both change the λ vertex and so the tree.
set50 (2026-10-16, pre-interface build, 120 s, `-j 1`, seeds 1-3, against a
same-binary control; `scratchpad/followup-20261016/` of the evaluation repository):
both on gave solved time 0.985, time-limit node rate 1.22, cleanup 0.82x
ms/call and 0.75x iterations/call; espresso (1 seed) 1.003/1.011 with
time-limit node rate 1.07, and some trees moved a lot (air04 10.6 -> 20.3 s).
Lungo on the LP interface (2026-10-18, a 48-core machine, 264 instances, 300 s,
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
On a 48-core machine, 264 Lungo instances, 300 s, four single-threaded jobs pinned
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

### Perturbation candidates at campaign scale (2026-10-25, pins a6138a399 and b7cc39aef)

`BEERS_LP_PERTURB_MAX_ROWS=5000` (`PERT5K`, no entry perturbation on the
large KKT LPs) and the shadow dual with the perturbation reused for 32 solves
(`SR`, the large-KKT per-solve cost round) against the ON arm of the same
binary, 300 s, single runs:

| arm | espresso total / B&B | espresso TL nodes | lungo total / B&B | lungo TL nodes |
|---|---|---|---|---|
| `PERT5K` (a6138a399) | 0.990 / 0.992 | 0.978 | 0.990 / 0.990 | 1.014 |
| `PERT5K` (b7cc39aef) | 1.018 / 1.008 | 0.943 | 0.976 / 0.983 | 1.059 |
| `SR` (b7cc39aef) | 1.021 / 1.013 | 0.941 | 0.969 / 0.977 | 1.086 |

MIXED: 2-3 % gains on lungo (sp97ar, sp98ic, h80x6320d, nw04 reach
6-15 % more nodes) against 2 % losses on espresso (`SR` also slows
root-only runs via the probe route: sorrell3 4.6 -> 5.9 s). Neither is
a default; a size / route gate is the perturbation-gate study's question. Reports
`RESULTS-{a6138a399,b7cc39aef}.md` in the campaign dirs.

**Correction by the perturbation-gate study (2026-10-25,
pin-node-lp report on the perturbation gates):
the espresso "losses" are environment drift between the sequentially run
arms, not the knobs.**  The pin-free phases moved with the arms
(Preparation / Presolve espresso PERT5K 1.008 / 1.016, SR 1.008 / 1.019;
lungo PERT5K 0.994 / 0.986, SR 0.993 / 0.983), runs identical to ON in
nodes and LP iterations moved by the same amount (espresso PERT5K 1.020 on
134 instances, SR 1.021 on 96; lungo 0.978 / 0.972), and on the 93
instances common to both campaigns the PERT5K per-instance ratios
correlate negatively between the campaigns (r = -0.51).  sorrell3 and
sing326 have no engine LP at all (the SR slowdown is Preparation 1.21 ->
1.61 s and Presolve 3.06 -> 3.67 s at load 44 vs 17); nursesched-medium's
node LP (m = 24428) is unperturbed in every arm; neos-686190 was faster
under PERT5K (Optimal 115 vs 184 s).  `BEERS_LP_PERTURB_MAX_ROWS=5000` is
the perturbation-gate study's recommended default (solver_options); `SR` is
removed (below).

### Shadow duals, response reuse and their gates (2026-10-25; code removed)

The large-KKT per-solve cost round's shadow dual (a copy of d
carried through the dual
pivots replaces the shift removal's BTRAN + PRICE) and
the reuse for 32 solves (the perturbation's response d(xi) carried and
re-applied at the next entry) were removed from `DualSimplex` after the
perturbation-gate study;

The large-KKT per-solve cost round's two bitwise commits (perturbation over
the perturbable columns only, polish check on changed basics) and the
large-KKT verification and exit-scan round's scans stay.  Same
exact-arithmetic
duals, different rounding, so the trees change.  Measured (report
pin-node-lp report on the perturbation gates,
seed-paired concurrent panels, seeds 0-4, 300 s, 0 disagreements):

- ungated `SR` against off, 15 campaign-moved instances: B&B 0.991, solved
  0.983, time-limited nodes 1.051 (nw04 1.12, sp98ic 1.07, h80x6320d 1.05;
  nursesched 1.075 although it is unperturbed there: the noise floor);
  no seed-robust loss, but a smaller gain than the size gate;
- on top of `BEERS_LP_PERTURB_MAX_ROWS=5000` (which leaves the large LPs,
  where `SR` saved its time, unperturbed) with a 2000-row gate: B&B 1.006,
  W/L 0 / 7, time-limited nodes 1.004 (9 instances); on the 14 other campaign
  instances where either knob acts: B&B 1.005, W/L 2 / 2, time-limited nodes
  1.000 (nursesched-sprint02 1.085);
- the effect below 2000 rows is the exact removal's different ratio-test
  ties, both signs, at 3-8 % cheaper iterations: node-capped engine
  iterations (same node count) l152lav 1.19, neos-686190 1.23, OR30x100
  1.03, mod010 0.97, 2AP05 0.93, ic97 0.88; shadow alone ic97 1.15,
  l152lav 1.12;
- the probe route pays the copy without using it (sp97ar 526 shadow solves,
  18 removals): probe solve 956 -> 1161 us, 0.3 s per run;
- gates built and dropped (not default candidates):
  a 2000-row minimum for the shadow (bitwise off below the gate,
  80 / 80 runs) alone: B&B 0.987, solved 0.969, time-limited nodes 1.067;
  a lane mask for it (lane mask; node lane only, node-capped
  B&B against ungated: sp97ar / sp98ic / h80x6320d within 3 %, nw04 1.075
  vs 1.015, neos-1337307 0.994 vs 0.969); a "lazy"
  shadow after the first perturbed solve is what the code already did
  (shadow and response exist only from a perturbed entry); the response
  carry on unperturbed pivots (l152lav 446k of 805k pivots) costs less than
  the removal saves.

### Size gate variants for `BEERS_LP_PERTURB_MAX_ROWS=5000` (2026-10-25)

Node-capped, seeds 0-1, same node count, against `5000` alone (build CPUs,
B&B indicative, iterations exact):
- **λ-cleanup lane kept perturbed** (`MAX_ROWS=10000` on the lane only):
  B&B nw04 1.224 (5000: 0.942), sp98ic 0.893 (0.821), sp97ar 0.814 (0.794);
  the lane gains from the unperturbed vertex too (sp98ic lane iterations
  0.475 vs 1.229 of the perturbed default) -- not kept;
- **tie ladder scale on the newly unperturbed LPs**
  (`beers::lp::Config::perturbScaleLarge`): `0` (= 100) nw04 iterations 0.70 (30: 0.885),
  neos-1337307 1.65 (1.85), but node solves sp97ar / sp98ic / h80x6320d
  +5-17 % and neos-686190 worse; `10` worse everywhere -- 30 stays;
- **gate 6000** (excludes neos-686190, m = 5500) not run: neos-686190 is
  the size gate's largest win (B&B 0.626, 5 / 5 seeds).
neos-1337307 (m = 7115) is the one instance where the unperturbed node LPs
need more iterations (node-capped 1.85x, lane 3.3x); at 300 s it reaches
1.10x the nodes with gap 0.863 -> 0.886 % (seed 0; seed 1's root PADM runs
past the budget in every arm, an unrelated open item).

### Opt-in paths removed in the second pruning pass (2026-10-25)

Second pruning pass under the owner's rule (an opt-in path without measured
value is deleted); defaults bitwise unchanged against `fc78ff64e` (report
pin-node-lp report on the second pruning pass). The numbers:

- **Entry perturbation on cold restores** (M4b):
  OR30 replay of 3000 records, 134.8 vs 64.8 iterations per cold restore
  (native 48.8), tree wall -15 % (general30 -3 %) without it; node counts
  identical with and without it on general30, enigma, interKP (seeds 0-3);
  the OR tree study (pin-node-lp report on the OR trees): `=1` stays inside ON's band on
  OR10x500_2 / OR30x100. Negative on time, neutral on trees.
- **Exact cleanup-lane weights on small LPs** (the small-LP fixed-cost study; exact DSE
  weights on cleanup LPs
  with >= m rows): replay us/call approximate -> exact eilB101 (m=1409)
  8701 -> 7521, air05-0.1 3933 -> 2481, air04_0_100 830k -> 700k, but
  air03-0.1 (1060) 2356 -> 2818, nw04 (8748) 11823 -> 13793 and every
  cleanup LP below 500 rows +2-17 %; seed panel `=500` B&B eilB101 0.785,
  air05-0.1 0.909, air04-0.1 0.963; campaign `64a9de5ec` total 1.006 espresso / 0.995 lungo, B&B
  1.005 / 0.998. No family moves beyond 1 %; no size gate separates
  air03 / nw04 from eilB101 / air05.
- **The cleanup basis pool** (the small-LP fixed-cost study; pooled
  optimal bases for cleanup
  calls after a tree jump, gated on 16 edits and an iteration EWMA of 20):
  on eilB101 the 14 % of calls after a jump take 49 % of the cleanup time;
  seeds 0-9, `=32`: per call eilB101 9.6 -> 8.7 ms, air05-0.1 4.1 -> 3.1 ms,
  air04-0.1 2.9 -> 1.7 ms, B&B 0.896 / 0.933 / 0.957, ic97 and lseu trees
  change; campaign `64a9de5ec` arm EXACT-POOL (with `EXACT_ROWS=500`) total
  1.008 espresso / 0.992 lungo, B&B 1.002 / 0.994. The jump calls are too
  small a share of whole runs to move a family.
- **Heuristic dives on the engine (modes 1 and 2) with the engine work cap** (M8b, the
  general-bilevel coverage study;
  heuristic dive node solves and the root-evaluation CLNS rungs on the
  engine, the remaining deterministic work as an iteration cap): M8b `=1`
  no gain; the general-bilevel coverage study: CLNS wall 20-35 % lower on
  xuLarge / bmilplib, and on 18
  general-bilevel instances x seeds 0-4 total 0.965, B&B 0.941, nodes 0.947
  (78 vs 77 solved); campaign `64a9de5ec` arm ON-DIVE total 1.008 espresso
  / 0.994 lungo, B&B 1.011 / 0.998, clique interdiction 1.17 / 1.08 (each
  CLNS LP copy pays a workspace load that sub-second instances never earn
  back), mixed-integer general bilevel 1.008 / 0.989. The gain of the
  general-bilevel coverage study's panel

  did not survive the families.
- **Integer-tree node LPs on the engine** with strong branching on the engine, its own perturbation
  and the strong-branching shadow (M8, M8b, the MIP-node LP kernel round;
  integer-branching and sub-MIP tree
  nodes, their strong-branching trials on the engine): M8 panel B&B 1.13x
  native (8 instances x 2 seeds; every native trial or dive between nodes
  evicted the engine); with `STRONG` (M8b) the route's B&B 0.835x of itself
  without it; the MIP-node LP kernel round without the entry perturbation (B&B
  1.23 -> 1.10); the 2026-10-22 B&B anatomy: 25 network instances x 3 seeds
  B&B 0.978; the general-bilevel coverage study: 10 x 5 seeds total 0.972, B&B
  0.959, nodes 1.003 (the trees differ on every run, node-ratio spread equal
  to native's seed spread: a reseed). Campaign `64a9de5ec` arm ON-MIPNODES
  total 0.999 espresso / 0.997 lungo, B&B 0.995 / 1.000; network
  interdiction 0.919 on espresso's 7 instances and 1.047 on lungo's 25,
  per-instance trees reseeding both ways. At `-r lp-lp` the route reaches
  only the binarized-leader network-interdiction models; the strong-branching
  route was reached only through it (default runs: `sb_shaped=0` on every
  mip-lp run of the second pruning pass's bitwise set).
- **The root route** (M10; warm re-solves of the main root LP on the
  engine): 10 instances x 2 seeds root seconds geo 1.002, total of solved
  runs 1.020, 0 declines, objectives identical; the main LP's root
  re-solves are 5-15 per root and milliseconds in total except on a large
  separation LP (neos-933966 8.8-11.5 -> 6.1-8.0 s); the root cut loop can
  follow another degenerate vertex (general30-10: 11 -> 13 rounds, another
  tree). Neutral on time, a tree reseed elsewhere; never campaigned. Measured
  against the tuned HiGHS LP solver; the route was re-derived against the
  untuned one as `bilevel_node_lp_root_resolves` (2026-11-20).
- **Checkpoint-cache path tracking** (M4d; checkpoint-cache class for the live
  state's checkpointed ancestors): removes OR30's misses (475 misses of 78
  plunge starts) like the default plunge tier, but keeps up to 256
  unrequested dive states: cap6000 node rate -4 %, up to 33 MB. Dominated
  by the plunge tier.
- **The cleanup lane's clamp** (the cleanup-lane study of the air05 / eilB101
  pathology; the M6b behaviour: work-deadline
  cleanup requests on the lane engine under a derived iteration cap): on
  eilB101 the engine ran 2.9x native's iterations per clamped call and
  stopped short of Optimal on 174 of 191 solves (11.3 s vs native 2.1 s);
  B&B 21.5 s vs 12.2 s geo (4 seeds) with native routing, the default
  from the cleanup-lane study of the air05 / eilB101 pathology (2026-10-20)
  until 2026-11-22. The negative is the derived iteration cap, not the
  routing: since 2026-11-22 the lane answers these requests under a limit
  on the engine's charged work itself (beers_lp.md, section 4.3).
- **Rotating exploration, a growing deep exploration and deep probing
  until a hit** (the OR tree study's variants of the λ-probe deep gate,
  pin-node-lp report on the OR trees): against the then default deep share 0.05,
  ROTATE and GROW=8 took OR10x500-0.50_6.dat-0 from 365 to 131 / 129
  median nodes (OR panel nodes 0.89 / 0.88, controls bit-identical), but
  the deep share 0.1 that the OR tree study made the default reaches 92 on the same case;
  UNTIL_HIT=0.2 reproduced `DEEP_SHARE=0.2` (OR10x500_6 92 nodes both).
  None was measured on top of the 0.1 default or campaigned.

### Opt-in paths removed in the third pruning pass (2026-10-25)

Third pruning pass under the owner's rule (an opt-in path without measured
value is deleted); defaults bitwise unchanged against `6cfe10732` (report
pin-node-lp report on the third pruning pass). The numbers:

- **An adaptive entry perturbation** (with its share, minimum and multiplier; the second node-LP
  iteration comparison: entry
  perturbation applied mid-solve, or at entry from an EWMA, on the LPs the
  size gate leaves unperturbed): neos-933966 same-basis iterations 1.4x
  (in-solve trigger, share 0.2 after 100 iterations) and 1.65x (EWMA entry
  form) of the unperturbed default; the all-structural form neutral.
- **Perturbing nonbasic columns only, a minimum entry-infeasibility count
  and the lazy form** (the small-LP fixed-cost study; cheaper forms of
  the entry perturbation
  on small node LPs): fewer replay iterations (ic97 0.91-0.94x, `MININF=5`
  ic97 replay wall 0.82x), but the trees grow: 12-instance panel B&B
  1.10x / 1.15x / 1.36x, general30 1.34-1.56x, lseu 1.22-1.89x, ic97 nodes
  1.8-4.3x in every arm, one extra ic97 time limit with `LAZY=1`. See the
  small-LP fixed-cost section above.
- **Avoiding zero-cost columns in ties** (S2; Harris-group entering choice that
  avoids zero-cost structurals): general30 7704-8615 nodes, against
  6909-7581 unperturbed and 5068-5424 with the entry perturbation (S2
  vertex study, 8 seeds).
- **Keeping flips and a fixed Harris tolerance** (the second node-LP
  iteration comparison; BFRT slope reserve,
  fixed Harris factor): same-basis iterations with reserve 0.1 / 0.01
  enigma 1.01 / 1.00, OR10x500_10 0.97 / 1.03, interKP-500 1.00; a fixed
  full-tolD Harris factor air04 1.00 / 0.98, ns1688347 within noise.
  Neutral.
- **Frozen random factors** (S2b; hashed per-variable random factors,
  the analogue of frozen random vectors): 4 seeds, node-limited, no tree
  effect beyond seed noise (OR30x100 gap at 100k nodes 4.0-6.8 % vs
  4.8-6.8 %, ic97 and the panel unchanged).
- **A second perturbation** (the cutoff-iteration study's switch for an M4
  member: the tie ladder re-shifts columns whose cost is already shifted):
  replay only. The cutoff-iteration study, 447
  interKP cutoff records from identical starts, 54.6k -> 47.9k iterations
  (at most 12 %, against 2x from the scaling fix the cutoff-iteration study
  shipped instead); the interKP-500-100-1-4 / ns1688347 loser study:
  restores 61-70k against native 44k, rejected. Never run as a tree arm.
- **Harris slack for free candidates** (the first node-LP iteration comparison against
  the tuned dual simplex; Harris slack for free ratio-test candidates):
  measured neutral in the first node-LP iteration comparison against the tuned
  dual simplex's air04 / air05 degenerate-pivot study; the interKP-500
  per-iteration cost study's interKP cutoff replay inside the 1.75-2.14 band
  (default
  2.06) of all ratio-test variants. Never a tree arm.
- **Partially seeded DSE weights** (M4e; exact DSE weights only for the
  rows infeasible after a cold install on large LPs): neos-1337307 -17 %,
  drayage 1.8x and neos-950242 2.3x slower (M4e); the replay of the MIP-node
  LP kernel round (binarized-leader rndgraph/tree) 1.08 / 0.99 /
  1.00, with 268 live exact seeds per run (checkpoint hits serve the
  restores).
- **Primal phase 2 in the cleanup lane** (M6a; primal phase 2 for the shift-removal
  clean-up of node-LP solves without cost edits): never measured. Removed
  as an opt-in path without shown value; the cost-edit solves of the
  cleanup lane keep primal phase 2.
- **Strict Farkas certificates and exact cutoff checks** (M2-M4b;
  stricter Infeasible certificate on node LPs, exact-LP cutoff bound):
  never run as arms; only the environment switches went at first.  The strict Farkas study
  (2026-11-10) made the tolP-relaxed Farkas test the only rule on every
  lane and removed the `strictFarkas` member. The owner reversed that rule
  on the node lanes on 2026-11-15 (the absolute infeasibility rule): they
  claim by the native
  solver's absolute standard; the λ-cleanup lane keeps the relaxed test
  (see [beers_lp.md](beers_lp.md#47-the-infeasibility-rule) and the
  note in the decline-path study's entry).
- **The lane's secondary objective** (with its tolerance and epsilon; the cleanup-lane study of
  the air05 / eilB101 pathology: minimum lambda-mass
  vertex of the min-gap face after each Optimal cleanup solve, mode 3 as a
  static cost term): pick agreement with the native cleanup up to 96-100 %
  on 2AP05 / lseu / air05 / eilB101, but B&B geo vs off 1.08 over the
  panel (eilB101 1.65, air04 1.21, 2AP05 1.14, lseu 0.80), lane cost per
  call 1.4-2.8x; mode 3 inexact (eilB101 objective 430 vs 0, 24 % of
  enigma objectives off by up to 0.9 %).
- **Exact cleanup-lane weights** (M6b; exact DSE weights on every
  cleanup LP): the all-LP form of the small-LP exact weights (the second
  pruning pass above,
  campaign-neutral at m >= 500) without the row gate, so it also pays the
  +2-17 % us/call the small-LP fixed-cost study measured on every cleanup LP
  below 500 rows (and
  air03 / nw04 1.20x / 1.17x). M6b chose the approximate update for -5..-10 %
  us/call on all six replay traces.
- **Accepting only Optimal engine outcomes** (M3; native re-solve of every
  non-Optimal engine outcome): an A/B of the result contract whose
  question is answered: returned Cutoff / Infeasible claims do not drive
  the tree differences (M3 interKP, STOP-air04 267 nodes as the default,
  the OR tree study inside ON's band on OR10x500_2 / OR30x100).
- **Unscaled engine loads** (the interKP-500 per-iteration cost study; unscaled
  engine LP): declines on general30 / enigma and one enigma disagreement in
  the interKP-500 per-iteration cost study's 31-trace replay; its interKP
  advantage (cutoff iterations 1.02x native vs 2.06x) was the cutoff-iteration
  study's scaling

  defect, fixed in the scaling, after which `SCALE=0` gave no gain (the
  interKP-500-100-1-4 / ns1688347 loser study).
- **Entry perturbation modes 2 and 4** (M4 lazy candidacy form, S2 post-solve
  face walk): general30 7812-8849 nodes with `=2` (native 4895-5617); with
  `=4` general30 5971 / 6149 / 6822 and enigma 39337 / 57080 / 88409 nodes
  (min / median / max, 8 seeds) against the default `=1` 5068 / 5105 / 5424
  and 19337 / 20406 / 29455.
- **The `rate` tick charge** (the M4 per-iteration native-rate charge of the
  engine): 0.03-1.30 of native's ticks on the M4f replay records against
  0.46-2.43 for the work model; it under-charged neos-1337307 so that node
  PADM kept its full budget; trees inside ON's band in the OR tree study.
- **No BTRAN reuse in the cut separator** (complementarity cuts: no reuse of the
  basis-inverse row for the tableau row): bit-identical coefficients by
  construction; never set in a recorded run.
- **A cut depth gate and its step** (depth gate and decaying
  budget of node complementarity cuts): never set in a recorded run; they
  tune node separation, off by default since 2026-09-09.
- **A node cut cap override** (temporary override of the node cut cap): three
  `candsel-sweep` runs at `=5` without a recorded verdict; node separation
  is off by default.
- **A node-LP edge-weight override** (node-LP dual edge-weight override): a
  self-labelled experiment, never set in a recorded run; the HiGHS option
  `simplex_dual_edge_weight_strategy` still reaches the node LP.
- **No node-LP cost perturbation** (node-LP native cost perturbation off): an
  ablation arm never set in a recorded run; the HiGHS option
  `dual_simplex_cost_perturbation_multiplier` still reaches the node LP.
- **An eager capacity bound** (eager capacity bound in the static McCormick
  rows from a hand-supplied incumbent): dominated by the default lazy
  separator (`bilevel_sd_capacity_bounds`, 23 of 24 rndgraph-50/80 stems closed
  at 60 s against 21 for the eager knob with a hand-supplied Z) and unsafe
  when Z undershoots. C1.d's stand-down under it (`witness_ubs_final`) went
  with it; a future optimality-valid writer of witness ubs must bring that
  stand-down back (`ll_presolve.h`, `apply_dominated`).
- **The corner as completion seed and first seed** (root greedy:
  the all-lb corner as a completion seed, and corner-first order): the
  reorder alone is inert (supportcase6, eilA101-2, tbfp-network: every seed
  TIME_LIMIT), the corner is an arbitrary leader whose follower LP may be
  infeasible, and two full-cap seeds doubled cuanza's greedy-root time
  (42.43 -> 84.35 s, nothing found).
- **A warm-started first follower solve** (greedy's first follower solve from the
  root LP point): `ex9_0_100` 22.90 s cold -> 44.98 s warm, same
  incumbent; with first-solve presolve nothing found (61.41 s).
- **All root engines past their gates** (attribution mode: every root chain engine runs past
  the soft pool): a measurement arm whose measurement is done
  (`heurattr-attr-300`, the evidence behind the greedy coupling gate).
  Re-adding it is the way to re-attribute the chain.
- **An unceilinged pool** (lift the legacy pool ceiling): never set in a
  recorded run; redundant since the fraction pool became the default.
- **Node re-fires of the rounding polish and their time cap** (node re-fires of the
  rounding polish): retired as negative in the 2026-07-30 node-heuristic
  sweep, off since; root rounding stays.
- **Slater dual bounds and their LP-computed alpha** (Slater-type aggregate dual
  bounds, 850 lines): `slater-apply-300` geomean 1.275, 64 slower / 0
  faster, 29 setup SIGKILLs; `slater-row-300` identical to `apply` (the
  certificate row inert). The later deadline and box-alpha default were
  never re-measured. Exact alpha LPs (`ALPHA_LP`) gave the same coverage
  as the box value at ~580x its time on general20-20-10-20-20-4.
- **IPM initialisation of PADM** (barrier for PADM's first cold
  solves): slower than cold primal simplex on xuLarge / bmilplib; never
  set in a recorded run.
- **The node-PADM minimum depth** (depth gate of the
  node-PADM cadence and its transport): within noise, losing 2 TL-edge
  solves in the 2026-07-04 sweep; never installed since.
- **The PADM penalty variable** (environment alias of `-Q`): never set in a
  recorded run; `-Q` stays.

### Engine refactor policies and cutoff-trigger modes removed in the PR #49 review fixes (2026-11-10)

The PR #49 review, item S4: the engine's opt-in alternatives were deleted (owner rule:
levers end as default or deleted); defaults bitwise unchanged against
`ee4f68a48` (pin-node-lp report on the PR #49 review fixes;
the removed knobs are rows of [Removed options](solver_options.md#removed-options)).
The numbers that decided them:

- **The cost refactor rule** (M4g, the E1 cost rule ends every epoch,
  with memory guard, eta-growth guard, E2 pivot retry and E3 solve-end
  refactor; `reports/M4g-kernel-log.md` section 2, same binary, 3
  alternating reps, cost / legacy tree time): interKP-500-100-2-2 **0.641**
  (refactors 8509 -> 1187), OR10x500-0.50_10 0.967, general30 / enigma
  0.990 / 1.009, but air04 **1.034** and air05 **1.092** (refactors
  1538 -> 2559 and 4092 -> 7037, 1.7x more), drayage 1.043, bmilplib_410_10
  1.045, ns1688347 1.227 (path chaos). Not adopted.
- **The legacy refactor rule** (the update cap halved to 16 on drift and
  regrown after clean refactors; with it its drift mode, regrowth,
  row gate and threshold): M4g section 6, nohalve / legacy:
  interKP-500-100-2-2 **0.609** (refactors 8509 -> 2499, 342 -> 186 us/it),
  OR10x500-0.50_10 0.942, OR30x250 0.963, air / drayage / bmilplib / cap6000
  / xu identical pivot paths, 11-trace panel <= 1.027 (ns1688347 1.71 is
  path chaos, 0.75-1.52 across every variant). `nohalve` has been the
  default since; the cost rule itself stays as the end of the epochs that the
  large-base kernel cost study / the refactorisation-trigger study extended.
- **Cutoff screen** modes (M7b, `reports/M7b-kernel-log.md`
  item 1): the default screen (c^T x as an upper estimate of L(y0), full
  C5 check only when it clears the cutoff) took xu checks 49 -> 16 (all
  claims), passes 114 -> 16, cutoff cycles 147 -> 3 ms, cap6000 604 ->
  208 ms. Mode 2 (unscreened first crossing): xu checks 16 -> 39 (+10 %
  tree), bmilplib 24 -> 61 (+20 %), general30 +1 %. Mode 3 (old cadence,
  screened): claims later, xu 1699 -> 1885 iterations (+9 % tree). Mode 0
  (the pre-M7b cadence of a fixed interval) is what the screen
  replaced: 33 of its 49 xu checks failed.

### Exact strong-duality rows: forms tried (2026-12-10)

Two forms of `bilevel_sd_exact_row` were replaced when the rows got one
builder (solver_options.md, the option's row; motherbase, `-t 300`, one
thread per run, three runs at a time, pinned binaries).

- **The structural mode without pairs.** Implied binarity and the
  reachability bound had their own builder: one `u` column and one McCormick
  row per capacity row, no complementarity pairs, the stock integer tree.
  The pairs were dropped because registering them switched the generic MIP
  separators and the stock primal heuristics off; the annotation
  `sd_exact_rows` now keeps both on next to the pairs. Same rows with the
  pairs kept, on the 72 inter-fire instances: all solved in both forms with
  equal objectives; shifted geometric mean (1 s) 2.26 s against 2.53 s under
  `-r lp-lp` and 2.18 s against 2.31 s under `-r mip-lp`. `tree-*` is faster
  with the pairs, `rndgraph-50` slower on five of six seed panels (about
  1.3 times under `-r mip-lp`): the same number of nodes, but more work per
  node, because the pair tree calls the separators at more nodes
  (`rndgraph-50_3-5-5_004`: 764 calls against 296, 25 944 path-aggregation
  cuts against 11 664, 13 108 node LPs against 8 934). Kept: the form with
  pairs, one code path for every model. Open: node separation in the tree
  is not limited on a model with the exact rows.
  The old note that combining the exact row with the root strong-duality
  block "produced a wrong Infeasible verdict" dates from 2026-07-28 and the
  linearized block of that time (`add_linearized_sd`, deleted since). It
  was never explained and cannot be reproduced on the current code; the
  root block is not installed on a model with the exact rows, as before.
- **Two McCormick rows per product** (PR #332: a column `w = lambda * x`
  with `w <= hi * x` and `w <= lambda - lo (1 - x)` for a positive coupling
  entry). Same LP relaxation as one row per product, where the second facet
  is the lower bound 0 of the complemented column `u = (lambda - lo)(1 - x)`.
  On the inter-fire trees the root bound after separation was lower with
  two rows on 29 of 32 instances (`tree-50_1-5-5_010`: 13.1 against 17.1,
  49 more rows), and `tree-50` and `rndgraph-50` needed up to twelve times
  the nodes. On the 80 declared-binary instances under `-r mip-lp`: 53
  solved against 56 with one row, total time on the 53 both solve 1157 s
  against 530 s. Removed.
- **Coverage asked of the reachability bound instead of implied binarity**
  (the first single builder, one day). The builder used the reachability
  bound only where the gated network is the whole lower level, and took
  implied binarity from the integral-polytope certificate and the zero-sum
  certificate alone. Both were wrong. Implied binarity without coverage
  returned a wrong optimum: a follower row outside the network with a
  leader entry makes follower feasibility depend on the leader point
  (`synth_sdcover_llrow`: 6 reported, optimum 5 at a fractional leader
  point; the two brute-force panels of 2 173 instances did not contain the
  shape). The reachability bound does not need coverage (its proof changes
  node columns only), and the restriction cost 37 of 700 small gated
  networks their rows under `-r mip-lp`. Now coverage is a precondition of
  the implied-binarity source and of the capacity links.

### Exact strong-duality rows: a per-term mix (considered, not built, 2026-12-10)

The builder of `bilevel_sd_exact_row` is all or nothing: it builds the rows
only when every linking leader column is binary and every follower dual that
multiplies one has a finite box. A possible extension mixes per term: a term
`lambda_p * x_j` of the strong-duality row gets an exact product where `x_j`
is binary (or a bounded integer, by binary expansion) and `lambda_p` has a
finite box, and the remaining terms are linearized as the root strong-duality
block does today. There are no known instances for it at the moment.

Census on the 434 collection (413 instances readable per mode), read at the
build seam: after the bilevel presolve, before the MIP presolve. With the
closed-form dual boxes the mix occurs on one instance (`atlanta-ip_50_50`,
1.8 % of the terms, Infeasible anyway). On the 10 structural gated-network
instances the closed form alone covers 4 to 39 % of the terms, but the
reachability bound completes them to all exact. Bounded-integer linking
variables occur on 47 instances (xuLarge 23, bmilplib 9, lectsched 4, others
11; no unbounded integer linking variable anywhere), but none of their terms
meets a finite dual box (0 terms in the collection), so a binary expansion
gains nothing today. The limit is the dual upper bound: on 208 instances
under `-r mip-lp` every linking variable is declared binary, but the coupled
duals have a lower bound only.

What a mix would need in the code (from the review of PR #370): a binarity
check per product (the per-column binarity answer exists,
`sd_exact::linking_binarity`), a linearized root block over the remaining
terms (`prepare_sd_corners` on a subset), a narrower meaning of the mark
`sd_exact_rows` (the rows alone are then not a complete formulation),
capacity links restricted to exact products, and pair branching for the
rest. Reopen when an instance class with a real mix appears, or when a new
source of dual boxes gives finite boxes on part of the coupled rows.

### A third dual-box provider for declared-binary instances (screened offline, not built, 2026-12-11)

On 208 instances of the 434 collection under `-r mip-lp` every linking
variable is declared binary, but `bilevel_sd_exact_row` builds no rows,
because a coupled follower dual has no finite upper bound from the existing
providers. 92 of the 208 are unsolved at 300 s. The question was whether a
generic third provider could supply the missing boxes. The screening was
offline; the solver was not changed.

Each method was asked to bound every coupled dual of an instance by at most
1e6. The table counts the instances where it did, of the 208 and of the 92
unsolved ones. The first two methods give a box valid for every optimal dual;
the others give a box valid for one optimal vertex per leader decision
(representative-valid), which is enough for the exact rows.

| method | of 208 | of 92 unsolved |
|---|---|---|
| LP over the dual polyhedron | 0 | 0 |
| bound over the optimal face | 2 | 0 |
| optimal face plus a singleton shift | 17 | 1 |
| plus a totally unimodular follower, vertex bound the sum of `abs(d)` | 44 | 4 |
| plus capped vertex enumeration | 50 | 4 |
| Hadamard/Cramer bound alone | 26 | 0 |
| best of all methods | 56 | 4 |

49 of the 56 instances with a usable box already solve. The four unsolved
ones are `cvs16r128-89_50_50`, `neos-950242_0_100`, `neos-950242_50_50` and
`s100_50_50`.

Two further candidates collapse by proof. A follower policy combined with
weak duality gives exactly the bound over the optimal face. The KKT
relaxation with a cutoff gives exactly the plain LP over the dual polyhedron.

The rest is out of reach for a generic provider. The general20 and general30
instances (27 of the unsolved ones) have an elastic follower whose slack
costs 1e5, and a probe shows that the smallest valid box is already 4.7e6 to
1.7e7. The other 61 unsolved instances are derived from MIPLIB and have no
finite LP-based bound: coupled equality rows have free duals, some coupled
rows have no follower column, and some rays span several rows. The exact
vertex maximum did not close a single row in 200 000 nodes on two of them.

Checks: a brute force over every binary leader decision on 20 small
instances, and over sampled decisions on larger ones, found no violated
bound, and the check itself was shown to be live, not vacuous. Limits: on
`neos-950242` and `s100` almost no sampled leader decision was
follower-feasible, so their bounds rest on the proof alone. The bounds were
derived on the raw follower, not on the presolved model. 46 instances hit a
cap in two of the methods.

Verdict: not built. A third provider would reach 4 unsolved instances of
this collection. Reopen if a collection with many unsolved declared-binary
instances of the totally unimodular or enumerable kind appears.

Follow-up on the four unsolved instances (2026-12-12, throwaway patch on
1c89d04b86 that reads the screened boxes from a file, `-r mip-lp -t 300`, one
thread, motherbase): the boxes move no root bound.

- `neos-950242_50_50`: Optimal 24 in 1.7 s at the root on three seeds
  (3 456 products); without the boxes no incumbent in 300 s at bound 24. The
  gain is primal: next to the exact rows the stock rounding heuristic finds a
  feasible point of value 24.
- `neos-950242_0_100`: an incumbent of 4 instead of none, bound unchanged at
  1 (also at 900 s); 46 368 products raise the presolve from 0.2 s to 27 s.
- `cvs16r128-89_50_50`: the box is 0 because the follower's optimal value is
  0 for every leader decision. No product remains, the instance is the plain
  MIPLIB instance and stays unsolved.
- `s100_50_50`: the root LP does not finish in 900 s in either arm.

The boxes of this follow-up were not validated by brute force. The bilevel
heuristics enabled under `-r mip-lp` in #420 find no incumbent on the two
`neos-950242` instances as first reviewed.

### Exact rows of a declared-binary leader: forms tried (2026-12-09)

The declared-binary gate of `bilevel_sd_exact_row` (solver_options.md) went
through four forms before the one kept. All numbers: motherbase, `-r mip-lp
-t 300`, one thread, pinned binaries, the 80 instances where the gate fires;
40 of them solve with the option off.

- **Rows without pairs (plain MIP on the rows).** 46 solved, 11 gained and 5
  lost. The five losses are knapsack interdiction instances with 400 and 500
  items whose root gap the rows close by 0 to 31 % (79 to 95 % on the gains);
  off solves them in 2 to 33 s through the pair machinery.
- **Rows next to the pairs, generic separators and stock heuristics still
  off.** On a sample of 36: recovers the five losses and loses five of the
  gains, which need 4 800 to 20 000 path-aggregation cuts.
- **Rows next to the pairs with generic separators and stock heuristics**
  (no further rule): 52 solved, none lost. `interKP-500-100-2-4` takes
  266 s (off 33 s): 136 s of it are path aggregation at the roots of nested
  sub-MIPs, outside the LP-iteration budget of the heuristics. Hence the
  rule kept: a sub-MIP of such a model runs without the generic separators.
- **Root tailing-off rule** (a separation round counts as improving only
  above 0.5 % of the lift since the first root LP; five rounds below that
  end the loop). Seed panel, 18 instances that need more than 1 s, seeds 0
  to 2 (solved per seed, total time, shifted geometric mean): no rule
  17/18/18, 4051 s, 20.84 s; sub-MIP rule alone 18/18/18, 3181 s, 18.96 s;
  root rule alone 17/16/17, 4057 s, 19.99 s; both 18/17/17, 3452 s, 18.14 s.
  The root rule stays inside the seed spread (15 to 30 % of the total time)
  and costs two solves on `OR30x250-0.50_7.dat-0`; it helps
  `interKP-400-100-4-4` (22 s to 8 to 18 s) by seconds. Removed. The
  sub-MIP rule carries the gain (`interKP-500-100-2-4` 268 to 294 s without
  it, 96 to 127 s with it) and costs `OR5x250-0.75_8.dat-100` on all three
  seeds (2 to 9 s without it, 13 to 20 s with it).
- **Sub-MIP rule alone on every class with exact rows** (2026-12-12,
  1c89d04b86, one-row form, metalgearray, both arms of an instance run at the
  same time in one L3 group; the machine carried other load, so the per-pair
  ratios and node counts are the result, not the absolute times). 596 runs:
  the 80 declared-binary instances and the 72 gated networks in both
  relaxations at seed 0, the 37 knapsack interdiction instances on seeds 0
  to 2. Removing the rule changes no solved count and no optimum. Shifted
  geometric mean of the time without the rule over the time with it:
  knapsack interdiction 0.978 over three seeds, OR and weish 1.479, K50xx
  1.003, `tree-*` 1.183 (`lp-lp`) and 1.240 (`mip-lp`), `rndgraph-*` 1.094
  and 1.208, all of seed 0 1.147; 81 of the 144 network pairs are more than
  10 % slower without the rule and 6 faster. Without the rule the sub-MIPs
  take 110 to 180 s of a 300 s run instead of 55 to 110 s: either the
  generic separators work at the sub-MIP roots outside the LP-iteration
  budget (47 s on `interKP-400-100-4-3`, 82 s on `OR30x250-0.50_7.dat-0`),
  or the changed sub-MIP results lead the main tree to 2 to 5 times more
  separation rounds (`rndgraph-*`, small OR instances). The rule stays, now
  on the evidence of the network and OR classes. Two earlier observations
  of this section do not reproduce on the one-row form: `interKP-500-100-2-4`
  takes 35, 131 and 85 s with the rule and 47, 76 and 44 s without it, and
  `OR5x250-0.75_8.dat-100` is slower without the rule (2.8 s to 20.7 s at
  seed 0), not with it. The reversal was not investigated.
- **Wall timers** per separator and per stock heuristic in the solving
  report, and a pair-branching counter (`BEERS_PAIR_BRANCH_STATS`): the
  instruments of these rounds, removed with them. What they showed: path
  aggregation is 96 % of the root separation time on the 400- and 500-item
  instances (0.4 to 0.7 s per round whatever the round yields), and no
  tree node of any run was branched on a pair.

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

**Infeasible through a cancellation residue on an unbounded column (Beers LP, 2026-11-22): measured unsound, not shipped.**
On neos-3754480-nidda the pair tree meets node LPs whose violated row can only be repaired through
a tableau entry of 1e-13 to 1e-8 on a column without an upper bound. Below the candidate tolerance
the ratio test has no candidate and the ray leans on an infinite side (unproven infeasible); above
it the pivot fails the threshold (pivot rejected). A prototype treated such an entry as noise: a
structural ray entry on an infinite side of at most 1e-9 of the sum of the magnitudes of its terms
was boxed at 1e6 beyond the column's current value, and the absolute rule then claimed. It ended
52 of 52 dumped declines Infeasible and agreed with the native solver wherever that had an answer.
It is wrong on the LPs as given:

- The entries are data. The instance holds 32.306376529 in one row and -32.30637653 in its mirror
  row for a pair of columns that splits a free variable, so the rows sum to a residue of 2e-10
  relative on both columns, orders of magnitude above the rounding bound of its own evaluation.
- For 31 of the 52 dumped node LPs a point was computed in exact rational arithmetic that satisfies
  every row and every bound of the dumped LP exactly, with one pair at 7.7e8 to 2.0e13. Six more
  have a point within 3e-10. The other 15 stay infeasible when the pairs are rescaled; nothing is
  proven for them. The native solver calls 27 of the 31 Infeasible and 4 Unknown.
- A two-row LP of the same shape is feasible in exact arithmetic and the prototype claimed 36 of
  48 variants Infeasible (`testResiduePairFeasible` in `TestBeersLpDualSimplex.cpp` pins that no
  ending is Infeasible).
- A certified variant cannot exist for these LPs: no multiplier vector proves a feasible LP
  infeasible. The claim rests on the assumption that a column without an upper bound stays within
  a fixed distance of its current value, and nothing in the LP states that.

Replays and in-solver counts did not show this: on 74 instances under `-r lp-lp` and `-r mip-lp`
(30 s each) the rule would have claimed in 20 solves of three instances and none of them ended
Optimal without it, and of 9,100 sampled and 321 declined node LPs replayed against the native
solver with and without its presolve it would have claimed on 13, all Infeasible for the native
solver. Agreement with a second floating-point solver that ignores the same entries is not
evidence here; the exact check is.

What a sound answer needs is a decision outside the LP solver: either the model states a finite
bound for such columns, and then the existing rules prove infeasibility of the LP that every
consumer sees, or the engine pivots on a resolved residue entry and returns what the LP as given
has, an optimum with values of 1e9 and more.
(report `beers-lp-drift-refinement.md`)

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
- **"Undoing a probe deduction re-marks only complementarity pairs that are still dirty"**
  (the probe call-bookkeeping round's starting assumption): false while `propagateComplementarity` runs inside deep probe
  passes -- 34-91 % of the undone entries set a new mark (OR10x500-0.50_10 52 %, OR5x250-0.25_2
  34 %, sento1 91 %, pb6 85 %); only entries pushed after the last such call can skip them.
- **"The λ-probe's apply / undo is bound by the per-entry row state spread over separate
  arrays"** (the probe apply/undo and node-queue round / the 2026-10-30 B&B anatomy). The probe row-layout study replayed recorded OR probe passes against struct-of-row layouts:
  the row state is cache-resident (40-82 KB) and the best record cuts the entry loop's cycles
  by 5-15 %, i.e. 3-10 % of apply + undo. The loop is bound by its own dependent arithmetic
  and checks, not by the layout.
- **"The engine's integer-root re-solves reach a worse vertex than the standard solver's"**
  (the trees that the root hint, `bilevel_node_lp_root_resolves` on integer and sub-MIP roots,
  grew on general30-20-20-20-20-3, 2AP05-22, tree-50_1-5-5_007; 2026-11-23). Measured with a
  per-round dump of the root LP (point, duals, basis) under `-r mip-lp`: the engine and the
  standard solver reach the same objective in every separation round. On general30 the
  primal point is also the same through six rounds after the first pair restart. At the
  sixth round's primal-degenerate vertex the two bases differ in two columns (one degenerate
  basic swapped for a nonbasic), so the duals differ by up to 22. The engine's basis yields
  one more complementarity cut, and the root bound goes to 58.76 against 53.43. CLNS pins
  41 pairs at that point instead of 44, finds no incumbent, the 34 % reduced-cost restart
  does not fire, and the tree runs without an incumbent. The root does not depend on the
  seed there, so the five-seed loss is one decision. On tree-50 and rndgraph-80_1 the first
  re-solve lands on another optimal vertex of the same objective, with a higher final root
  bound and fewer fractional columns on the engine. Over 43 roots the engine's root bound
  and incumbent are better and worse about equally often. The standard solver repeats the
  loss under a changed cost-perturbation multiplier
  (`dual_simplex_cost_perturbation_multiplier=0.5`, root route off): general30 takes the
  engine's path to 58.76 with CLNS dry and solves 3 of 5 against 5 of 5. Five seeds, nodes,
  geometric mean against the reference (233d665f66): engine roots ap 0.98 / net 1.12 /
  mkp 0.99; standard roots at multiplier 0.5: 0.97 / 0.98 / 1.16; at multiplier 2:
  0.95 / 1.00 / 1.11. At multiplier 2 mod010-0.1 takes 2.4x the nodes and 2AP05-22 0.53x;
  the engine roots give 0.70x and 4.5x. The moved trees are the spread among equally
  optimal root bases. No exit clean-up or basis defect was found, so no engine change was
  made. Per-instance seed panels cannot separate a root rule from this spread on instances
  whose root is seed-invariant.
  (pin-node-lp report on lane caps and root hints, section 9)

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

**Making ic97_potential's trees start-independent, and a degeneracy gate for the parent start (2026-11-12).**
The ic97 pair lost to the kept-state budget study's change (seed 0 `_0_100` 320215 -> 423741 nodes; clean 5efb511aa vs f62aad5a1, seeds 0-9: B&B 1.10
over 9 solved `_0_100` seeds, two `_50_50` seeds Optimal -> time limit). The node LPs are 81-90 % dual degenerate (share
of nonbasic finite-range variables at |d| < 1e-9): cold solves from the parent's and from the stay start's basis reach the
same objective and a different vertex at 100 % of 11813 parent starts. Seed 0 diverges once by noise (`_0_100`: a lean
claim refactors where the full state did not, x moves in the last bits, a 3-way exact tie of the cleaned-dual rerank
score picks another pair 750 solves later) and once by the vertex (`_50_50`: parent held in one arm only, same objective,
other basis). Measured and not kept:
- *Forced face lane* (`bilevel_complementarity_branching_point=face`; auto keeps it off on ic97, face/vertex violated pairs
  0.61-0.83 < 1.05): 0 differing canonical points over 13 differing vertices, but the trees still diverge through the
  duals and pruning, and all four seed-0 runs hit 300 s (default 74-108 s / 230 s-TL).
- *A tolerance tie-break in the rerank*: not built; it closes only the noise path (2 % / 12.5 % of `_0_100` / `_50_50`
  branchings are exact ties), the vertex path remains.
- *No parent start at all*: ic97 seeds 0-9 `_0_100` 0.699 (7 better / 2 worse), `_50_50` s0 / s4 time limit -> 28 / 60 s
  but s3 / s5 / s6 1.22-1.68; elsewhere the parent start is the h80x parent-start repair's large gain (OR 0.50 cells 0.640).
- *Parent only at >= 2 / >= 4 wrong-signed unfixes*: `_0_100` 0.800 / 0.757, `_50_50` 1.09 / 1.03; the panel cells have
  6-97 % of their triggers at <= 3.
- *Keep the start when the sampled dual degeneracy is >= 0.78* (branch feat/pin-node-lp-r98, prototype commit): census
  of 191 instances (seed 0, 30 s) puts only ic97, enigma-0.9, neos-950242 and ns1688347 above (next neos-1337307
  0.743-0.750, OR cells 0.60-0.65); ic97 seeds 0-5 as the no-parent screen (`_0_100` 0.673), the panel of the kept-state budget study seeds 0-2 bitwise
  where Optimal (geomean 1.000), but enigma-0.9 loses a unit of dual bound at 300 s on 2 of 3 seeds (6 -> 5, gap
  14.3 -> 28.6 %, reproduced). Not seed-robust on `_50_50`, a loss on enigma-0.9: not shipped.
(pin-node-lp report on ic97_potential and the parent start)

**Kept parent states: what was measured and not kept (2026-11-11).**
The honest 512 MB held 2336 sento1.dat-50 states (228 KiB each, 91 % factor epoch); the fix
(release the epoch and the exports, `releaseForStart`) shipped, these did not:
- *A tally bug or overcount* (checked first): none. Every engine, checkpoint, epoch and table
  is counted once (marks, no double counting; an epoch shared with the cache is charged to the
  cache), and RSS tracks the tally (sento1 600 MB RSS at a 556 MB retained peak, pb6 592 / 541).
  The tally counts capacities, and those are resident: a recycled epoch keeps the largest eta
  file it ever had (425 KB of capacity per epoch against ~132 KB of live entries on sento1,
  347 vs 54 KB on h80x6320d). Shrinking retired epochs was not built in the
  kept-state budget study; with the release the kept states no longer hold
  epochs under pressure. (The epoch sleep round built the bitwise form,
  retired epochs that sleep; see the entry of the epoch sleep round.)
- *A count floor* (do not evict below N states when they are small): not needed. The bound
  that held pg5_34_50_50 at 4700 states was the count bound of the h80x
  parent-start repair (512 MB / `bytesBound()`,
  a full checkpoint and full exports per state), not the bytes; it is now 512 MB /
  `startBytes()` and pg5 holds 10.4k.
- *Releasing the 2n+16 oldest kept states per round, then recounting* (the first version,
  281d8afc8): three recounts per check under pressure; cap6000-0.900000 at 15.6k kept
  states spent mem_s 10.3 s of 300 (5efb511aa: 6.0 s) and ran 2.0-3.5 % fewer nodes on
  seeds 0-2. Replaced by one release pass and an eviction estimated at the released size
  in the same round, plus the checkpoint's bytes cached next to its tally mark (mem_s 5.9;
  release 0.22 s per 120 s; seeds 0 and 2 at 0.999 / 0.992 of the nodes, seed 1 at 0.93
  with the same gap, reproduced: a tree move, the no-release control is at 1.00 there).
- *Releasing every keep at once* (no epoch on any kept state): not built; trees whose kept
  bytes stay under the bound would pay a refactor per parent start for nothing.
(pin-node-lp report on the kept parent state budget)

**Honest kept-state bytes at 256 MB cost h80x6320d 3 % of its gap; the budget is 512 MB (the PR #49 review fixes).**
The PR #49 review, item S1: the kept parent states (the h80x parent-start
repair) were capped by count at 256 MB / `bytesBound()`, which
charges neither the factor epoch a state keeps alive nor its LP table. Counted honestly
(`MemoryTally`, each epoch and table once) the same 256 MB holds about 194 h80x6320d parents
instead of 230, parent starts fall 1308 -> 450 and the 300 s gap goes 0.650 -> 0.671 % on 5 of 5
seeds (seeds 0-4, both launch orders; same-binary control equal). At 512 MB honest the store
holds what the accepted campaign `19e130bd7` held (parent starts 1410, RSS at 60 s 1.41 GB
against 1.36 GB before, gap 0.662: +0.5-1.5 % on four seeds, +4 % on seed 2 where the tree
moved). The constant is 512 MB; the alternative, keeping states without their factor epoch,
would cost a refactor on every parent start and was not built.
(pin-node-lp report on the PR #49 review fixes)

