# Restart policy

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

## Current policy (2026-10-01): pure-pair models restart only on a large tree improvement

(Pair models with integer columns: see
[the section on them](#pair-models-with-integer-columns-2026-11-29-issue-87).)

Pure-pair models (no integer columns, complementarity pairs present) never
take the stock restart triggers (`restartAllowed()` returns false); their one
restart path is `pairIncumbentRestartDue` (`bilevel_pair_restarts`, default on;
gap share 0.25, at most 2 restarts, tree weight 0.5, all constants; see
`solver_options.md`).

Since 2026-11-27 (issue #82) the stock vote also acts in the asynchronous
parallel tree (`-j >= 2`, pair models, so in practice models with pairs and
integer columns): worker 0 casts it at its dive ends, weighted by the nodes
all workers processed, and the next pause confirms it
([parallel_tree_search.md](parallel_tree_search.md), "Tree restarts in the
asynchronous tree").  The incumbent trigger stays serial-tree only: in the
asynchronous tree, its pre-phase and its pauses it measured mixed on six
`-r lp-lp` instances (see measured_negatives.md), so a pure-pair model at
`-j >= 2` still never restarts.

Why, measured on the current code (branch `pair-restart-eval`, `-j 1`,
`-t 300`; wall times were taken on a loaded box, node counts are
deterministic and are the metric):

* **Stock triggers on (espresso, `pairrestart-m1-esp-300` vs `-m0-`):** 69/155
  instances restart, 99 of 101 restarts at the ROOT (the "anything resolved on
  the first pass" clause); first rebuild -14% nonzeros median; 138 = 138
  solved, 0 flips. Restarted solved instances: node sgeo(10) 0.938 (16 better,
  7 worse by >1.2x: OR10x500-0.50_6 x5.2, OR5x500-0.25_2 x4.9, air04-0.1 x1.8,
  lseu-0.9 x1.7, interKP-500 x1.2-1.26). Time-limit duals 4 better / 2 worse.
  So the August blow-up (below) is gone, but root restarts do not pay: we
  usually already hold the optimum at the root, so a root rebuild has nothing
  new to work with.
* **Stock tree trigger only (`pairrestart-m2-esp-300`):** fires on 3/155
  (irp, mod010, nw04, all time-limit), rebuilds -3.7% nonzeros, effects
  mixed. Too little global information accumulates in a pair-model tree
  (conflict analysis is off, pair decisions are local) to make a rebuild
  worthwhile without a new incumbent.
* **Incumbent trigger (`pairrestart-m3g25-300` vs `pairrestart-m0-300`,
  434):** 352 = 352, 0 flips, 0 disagreements; fires on 5 time-limit
  instances, all 5 end with a better dual bound, 3 with a better primal;
  everything else node-identical. Mechanism: l152lav's post-restart probe
  decides 208 sides instead of 107 under the new cutoff; nw04's rebuild drops
  ~6000 pairs by reduced-cost fixing. `_GAPFRAC=0.10` fires on 13 and hurts
  solved instances (2AP05-8 x2.66, xuLarge1000-1 x1.54 nodes).

The August rationale below ("basis lineage") predates the lambda cleanup and
was refuted by the 2026-08-14 fresh-model oracle (the rebuilt interKP model
solved standalone, nothing carried, was still ~38x worse: the harm lived in
the rebuilt model, not in lost state). Both sections are kept as history.

## Pair models with integer columns (2026-11-29, issue #87)

`-r mip-lp` models keep the stock restart triggers (they have integer
columns), and their pairs bring the cutoff-driven complementarity probe to
every restarted root.  Issue #87 found that the tree after a restart depends
on which optimal vertex the restarted root returns: on interKP-400-100-4-4
one seed solved in 4 s and the others ran to the time limit.  What separates
the draws is the cutoff the probe gets at a restarted root, not the vertex.
With a cutoff close to the optimum, the probe decides every side (all 401 on
interKP-400-100-4-4) and the root closes the run.  Without an incumbent the
probe does not run.  A restart without one can still pay through the
rebuild itself: on lectsched-5-obj_0_100 seed 7, restarts #1 and #2 shrink
the model (nnz 102064 -> 100808 -> 100805) and the run solves in 24 s.  The
earlier evidence is in the reports `restart-root-vertex.md`,
`beers-lp-resolves-campaign-losses.md` and `beers-lp-l152lav.md`.

`bilevel_mixed_pair_restarts` (default on) acts on that mechanism in two
parts.  Both need the serial tree: `-j 1`, or `-j >= 2` with
`--serial-tree` (`bilevel_parallel_tree=off`).  Only `-j 1` was measured.

* **No stock tree restart before an incumbent.**  While `upper_bound` is
  infinite, `checkRestart` returns a huge-tree vote where it would restart
  (log `[pair-restart] tree restart due at node N waits for an incumbent`).
  The vote does not carry over: `upperLimLastCheck` stays at the infinite
  limit, so the first check after an incumbent sees an infinite gap ratio,
  votes "no huge tree" and resets the count.  The restart vote then starts
  again from zero, as in a stock tree that finds its first incumbent.  On
  interKP-400-100-4-3 the restart falls due at node 2319 and the first one
  comes at node 4437; on milp_30_30_30_2310_5_25 seed 0, at node 1787 and
  14255.
* **The incumbent trigger fires on these models too**
  (`pairIncumbentRestartDue`: a quarter of the tree-start gap, at most 2 per
  solve).  It also fires after a byte-identical rebuild: the stall flag
  guards the level-based stock triggers, while a better incumbent is new
  input for the probe.  It fires only while under 0.1 of the tree weight is
  pruned (0.5 on pure-pair models), because a mixed tree holds integer
  fixings and pseudocosts that a rebuild throws away.  **The cap 0.1 was
  chosen in-sample**, on interdiction45-3 of the panel below.

The panel ran on motherbase, `-r mip-lp -t 300 -j 1 --seed s`, three
single-thread jobs at a time.  It is a composite of prototype builds of the
same code, not one build:

* The off arm (512 runs) comes from three prototype binaries with the
  policy off: 36 runs of a build switched by an environment variable, 402 of
  a second such build, and 74 of a build with the option (option off).
* The on arm takes 156 runs from the build with the option, with the
  environment variable selecting the shipped 0.1 cap.  The other 356 runs are
  stand-ins from the environment-switched builds with the 0.5 cap.  A stand-in
  equals the shipped behaviour as long as it never fires the trigger at
  0.1-0.5 of the tree weight pruned; no `mip-lp` stand-in did (the three that
  did are `-r lp-lp` runs of l152lav, where the cap is 0.5 anyway).
* Identity checks: with the policy off, the builds are node-identical with
  each other (BCPIns_10_9_1 and milp_30 seed 0, milp_30 seed 6,
  interdiction45-3 seed 0).  Off is develop's code path by construction; a
  build of develop itself was not run in this panel.  With the 0.5 cap, the option build matches the
  environment-switched one (milp_30 seed 6, 315901 nodes in both).
* No run of this panel used the PR-tip build.  The PR-tip check further down
  did.

Solved counts, and the shifted geometric mean of the time (shift 1 s, the
time limit counted as 300 s):

| instance | seeds | off: solved, sgeo | on: solved, sgeo |
|---|---|---|---|
| interKP-400-100-4-4 | 18 | 1, 237.9 | 18, 14.4 |
| interKP-400-100-5-5 | 18 | 6, 77.8 | 17, 18.5 |
| K5050W15.KNP | 18 | 6, 76.4 | 14, 16.9 |
| milp_30_30_30_2310_5_25 | 18 | 18, 28.3 | 18, 22.7 |
| BCPIns_10_9_1.txt_trad.txt_K10 | 18 | 18, 1.5 | 18, 1.4 |
| weish11.dat-50 | 18 | 13, 27.2 | 18, 11.3 |
| interdiction45-3 | 18 | 16, 126.0 | 11, 189.6 |
| lectsched-5-obj_0_100 | 18 | 18, 20.8 | 18, 32.2 |
| mod010-0.100000 | 18 | 18, 36.7 | 18, 38.5 |
| general20-20-20-20-20-4 | 18 | 18, 98.7 | 18, 99.0 |
| plusBCPIns_8_9_8 | 18 | 18, 1.3 | 18, 1.4 |
| l152lav-0.500000 | 6 | 0, 300 | 0, 300 |

The family part covers 62 `mip-lp` instances at seeds 0-5.  They are the 38
of the earlier knapsack-interdiction losses panel, 22 instances that restart
under `-r mip-lp` in a 434 campaign, BCPIns_10_9_1 and l152lav.

* Per-seed ratio of the policy (shifted geometric mean, on/off): 0.985,
  0.904, 0.895, 0.902, 0.881 and 0.881, a geometric mean of 0.907.
* Paired runs, 512 in all: 504 `mip-lp` runs (447 solved off, 483 on) and
  8 `-r lp-lp` controls (7 and 7), so 454 against 490.
* No objective disagreements.  Seed-paired, the only optimal-value
  difference is on milp_30_30_30_2310_5_25, seeds 9 and 12 (2.4e-5
  relative).  Across seeds, the optimal values differ in both arms alike:
  general20-20-20-20-20-8 by 7.5e-5, general20-30-10-20-20-3 by 4e-5,
  milp_30 by 2.4e-5 and weish10.dat-100 by 1.3e-5.  All of these are below
  the relative gap tolerance of 1e-4.

The losses:

* interdiction45-3 (16 -> 11 of 18): the trigger fires at node 30k-205k,
  after an unchanged rebuild, and the probe under the new cutoff decides 11
  sides against 8.  The restart throws away a tree that would have closed.
  With the pure-pair cap of 0.5 the loss was 8 of 18.  Every winning trigger
  fired at 0.04 or less of the tree weight pruned.
* lectsched-5-obj_0_100 (sgeo 20.8 -> 32.2 s, 1.55x, nothing lost): only the
  restart hold fires.  It blocks restarts that pay on this model, which finds
  its first incumbent late; seed 7 waits from node 1185 until an incumbent
  near 220 s, against 24 s with the policy off.  Six of 18 seeds run 2.9-9x
  longer.

**Models that find no incumbent** (measured at the PR tip, 0997d5644e, seeds
0-2, option on vs off).  The five instances are `-r mip-lp` time-limit
instances without an incumbent in a 434 campaign that restart there.  No
infeasible `mip-lp` instance of the 434 restarts at all, so none was run.
All 30 runs hit the time limit.  With the policy on, no run restarts, and
each waits from its first due restart on:

| instance | off: restarts, incumbents found, dual bound | on: dual bound |
|---|---|---|
| exp-1-500-5-5_0_100 | 9 each; 2 of 3 seeds (728776, 748776); 508807 / 519309 / 515106 | none found; 431231 / 438278 / 449272 |
| p0548-0.500000 | 2-3; none; 18691 / 19599 / 19579 | 17164 / 17148 / 17132 |
| mine-90-10_0_100 | 3-5; 1 of 3 seeds; -792.62e6 / -792.84e6 / -792.63e6 | none found; -792.53e6 / -792.57e6 / -792.56e6 |
| mitre-0.100000 | 3-4; none; 115118.8 / 115133.8 / 115133.8 | 115118.1 / 115133.8 / 115133.8 |
| nursesched-sprint02_0_100 | 3-4; none; 1090 on all | 1090 on all |

**The hold costs on these models.**  exp-1-500-5-5 loses both incumbents
and 13-17 % of the dual bound; p0548 loses 8-12 % of the dual bound.
mine-90-10 loses its one incumbent, while its dual bound moves a little the
other way (about 1e-4 relative).  mitre and nursesched are unchanged.  On a
model that finds its incumbent late or never, the stock restarts were doing
useful presolve work, and the hold gives it up.


**PR-tip check** (0997d5644e, the real option on vs off, seeds 0-5, 8
instances, 48 paired runs): 39 against 29 solved.

| instance | off: solved, sgeo | on: solved, sgeo |
|---|---|---|
| interKP-400-100-4-4 | 0/6, 300.0 | 6/6, 9.0 |
| interKP-400-100-5-5 | 3/6, 38.2 | 6/6, 19.7 |
| K5050W15.KNP | 2/6, 106.7 | 4/6, 28.2 |
| milp_30_30_30_2310_5_25 | 6/6, 27.8 | 6/6, 21.3 |
| BCPIns_10_9_1.txt_trad.txt_K10 | 6/6, 1.2 | 6/6, 1.7 |
| l152lav-0.500000 | 0/6, 300 | 0/6, 300 |
| interdiction45-3 | 6/6, 117.8 | 5/6, 158.3 |
| lectsched-5-obj_0_100 | 6/6, 20.4 | 6/6, 33.4 |

Every run solved in both builds has the same node count in the PR-tip build
as in the composite panel's cell: 39 of 39 on, 29 of 29 off.


`-r lp-lp` is untouched: no model there has pairs and integer columns (a
binarized leader drops its pairs).  Of eight control cells, seven were
node-identical; the eighth hit the time limit in both arms.
The variants that were not shipped are in `measured_negatives.md`.

# Staged: restart policy (from source comments)

## (History, 2026-08) Pure-pair restart suppression measurements (from solver.h, print_config_banner())

The banner no longer has a "Restarts" row (removed 2026-09-20: restarts are
not configurable from the CLI, so the row reported state, not a knob).  What
it used to say mirrors HighsMipSolverData::restartAllowed(): for a pure-pair model the MIP core
suppresses ALL restarts, whatever the pair branching rule -- a rebuild
re-solves the root from a fresh basis, discarding the incremental basis
lineage every pair rule depends on. Measured on interKP-500-100-1-2 -R:
value-based rules 408 nodes -> timeout with any rebuild; pseudocost rules an
order of magnitude in nodes PER rebuild. The exception, which the log now
states where it actually happens instead of hedging in the banner:
bilevel_sd_exact_row (default on), when its certificate fires, BINARIZES the leader
and drops the pairs -- the core model then has integer columns and restarts
run stock even though the relaxation was LP-LP.  That path prints
"Detected implied-binary leader: using the exact strong-duality formulation
(N linking vars binarized, complementarity dropped)".
# Restart policy — narratives moved from highs/mip (staging)

## (History) Tree-restart yield gate for pure pair models (from HighsMipSolver.cpp, restart vote / huge-tree check)

(The gate was unreachable behind the pure-pair ban and was removed
2026-10-01; the incumbent trigger has its own cap of 2.)

A huge-tree verdict answers "is continuing hopeless?", but a restart is only
the right response when re-presolving will bake something in. For integer
MIPs that is a safe background assumption (the cut pool is appended to the
model, integer fixings accumulate from conflicts and propagation,
pseudocosts carry over), so stock HiGHS never gates on yield. For a pure
complementarity model all three legs fail at once: once the probe runs dry
the rebuild is byte-identical, and each restart just wipes the frontier and
re-arms a dry probe pass -- measured on interKP-500-100-1-2 -R as an
unbounded restart loop (8 tree restarts in 120s, dual bound pinned at the
restarted root value, 4s -> timeout). The gate uses the same >= 10%
resolved-since-last-rebuild signal the root restart uses
(percentageInactiveIntegers counts only pairs still in the CURRENT model, so
after a rebuild it measures exactly the new material). Returning kNoHugeTree
resets the vote counter and re-baselines the gap/tree trackers, so the vote
can rebuild if fixings do arrive.

## (History, 2026-08-07) Restart dose-response on pure pair models (from HighsMipSolverData.cpp, restartAllowed)

Pure complementarity model: restarts are disabled outright, for every
pair-branching rule. Pair branching depends on the basis lineage the search
inherits from the incremental root process (solve -> cut rounds -> probe
fixings applied one warm re-solve at a time); a restart re-solves the
rebuilt model from a mapped or slack basis, lands on an arbitrary vertex of
the (massively degenerate) KKT face, and the picks degrade from there down.
Measured on interKP-500-100-1-2 -R: value-based rules (0 max-product, 3
maxminviolation) go 408 nodes / 6s without restarts to TIMEOUT at >5% gap
with ANY rebuild (even a reduction-capped, LP-content-identical one -- six
variants out of six); pseudocost rules (1, 2) survive but bleed by an order
of magnitude PER REBUILD (405 nodes at 0 restarts, 8.5k at 1, 23.6k at 2,
deterministic), the carried pseudocosts being lineage-stale. This was first
shipped conditioned on rules 0/3 under the belief that pseudocost benefits
from restarts; the dose-response measurement retired that belief. What a
restart offers a pure-pair model is otherwise redundant: fixings act through
the domain (and removeFixedIndices), and the cut pool contributed nothing
bakeable. MIP-LP models (numintegercols > 0) keep stock behavior -- integer
fixings make rebuilds genuinely productive there.

## Retired bound-pair restart quarantine (from HighsMipSolverData.cpp, restartAllowed)

> **Internal relaxation.** `mip-lp` (`-r mip-lp`) here is internal and experimental: since
> 2026-11-26 (issue #105) it runs only with `BEERS_ALLOW_MIP_LP=1`
> ([solver_options.md](solver_options.md#diagnostics-and-internal-transport)). The
> runs of it recorded in this file predate the switch; to repeat one, set it.

The former bound-pair soundness quarantine (no restarts while bound-aware
column pairs are present) is retired. Its trigger -- an unsound stored VLB
caught by HighsDebugSol on cclw/interdiction40-7 -r mip-lp with restarts on
-- was root-caused to implication RECORDING, not to the restart machinery:
HighsImplications::computeImplications harvested ROW-bound stack entries
(complementarity row pins) as if they were column bounds, storing e.g. a pin
of row 41 under the probe x_39=1 as the false fact "col41 >= x_39".
Restarts merely surfaced it (the pin rule needs a positive global dual lower
bound, which this instance only develops by restart time).
computeImplications now filters row entries out of the harvest; the
configuration runs clean under HighsDebugSol with restarts on.

## Why row pins count in the restart yield predictor (from HighsMipSolverData.cpp, percentageInactiveIntegers)

Counting only column pairs made a probe pass that pinned mostly rows
(interKP: 171 row duals vs 6 columns) look like ~0 yield.

## Probe re-arm gating (from HighsMipSolverData.cpp, runSetup)

Unconditional re-arming let a restart loop pay ~1s of dry probing per
restart (interKP-500-100-1-2 -R: 14s of probe across 9 restarts, 5s of it
useful); re-arm only when the restart actually changed the model.

## Restart-churn guard restart_sig_stalled_ (from HighsMipSolverData.h)

The restart triggers key on percentageInactiveIntegers(), a level (not a
delta): an unchanged rebuild leaves that level exactly where it was, so the
trigger re-fires forever -- measured on cclw/interdiction45-1 -r mip-lp as 7
byte-identical restarts (same rows/cols/nz/pairs) straight into the time
limit. Once set (byte-identical rebuild signature, the same signature the
compl_probe_rearm_ decision uses), restartAllowed() returns false: a restart
that provably changed nothing has demonstrated that further rebuilds from
this state are dry. Pair-free models keep stock behavior.
