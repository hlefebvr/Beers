# Restart policy

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

## Current policy (2026-10-01): pure-pair models restart only on a large tree improvement

(Pair models with integer columns: see
[the section on them](#pair-models-with-integer-columns-2026-11-30-issue-87).)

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

## Pair models with integer columns (2026-11-30, issue #87)

`-r mip-lp` models keep the stock restart triggers (they have integer
columns), and their pairs bring the cutoff-driven complementarity probe to
every restarted root.  Issue #87 found that the tree after a restart depends
on which optimal vertex the restarted root returns: on interKP-400-100-4-4
one seed solved in 4 s and the others ran to the time limit.  What separates
the draws is the cutoff the probe gets at a restarted root, not the vertex.
With a cutoff close to the optimum, the probe decides every side (all 401 on
interKP-400-100-4-4) and the root closes the run.  The earlier evidence is in
the reports `restart-root-vertex.md`, `beers-lp-resolves-campaign-losses.md`
and `beers-lp-l152lav.md`.

`bilevel_mixed_pair_restarts` (default on) lets the incumbent trigger of the
pure-pair models (`pairIncumbentRestartDue`: a quarter of the tree-start
gap, at most 2 per solve) fire on these models too, next to the stock
triggers.  The serial tree checks it after every round; the asynchronous
tree (`-j >= 2`, default) checks it in its single-worker pre-phase and at
each pause, on the synced incumbent (issue #192).  The panels below ran at
`-j 1`.

* It also fires after a byte-identical rebuild.  The stall flag guards the
  level-based stock triggers, while a better incumbent is new input for the
  probe.  On interKP-400-100-4-4 the decisive trigger comes after an
  unchanged rebuild on 10 of 18 seeds (11 of 18 in the both-parts arm).
* It fires only while under 0.1 of the tree weight is pruned (0.5 on
  pure-pair models), because a mixed tree holds integer fixings and
  pseudocosts that a rebuild throws away.  **The cap 0.1 was chosen
  in-sample**, on interdiction45-3 (8 of 18 solved with 0.5, 11 with 0.1,
  both measured in the both-parts arm).
* It never fires without an incumbent, so a model that finds none runs
  exactly as with the option off.

The guessed-cutoff sub-MIP (`bilevel_guessed_cutoff_submip`,
[heuristics.md](heuristics.md#mip-lp-heuristics-issue-104), issue #275) brings such a cutoff
without waiting for the tree. Its point asks for one restart of its own
(`consumeGuessedCutoffRestart`) when it closes a quarter of the gap at its call, under the same
tree-weight, restart and presolve conditions, but outside the cap of two and without the
tree-start reference, and independently of `bilevel_mixed_pair_restarts`: on interKP-400-100-4-4 at seed 3 the last tree starts without an incumbent,
and on K5050W15.KNP at seed 7 both incumbent restarts go to tree points above the collapse
threshold before the sub-MIP finds 4 610.

A first version also held back every stock tree restart until an incumbent
existed.  It solved more interKP-400-100-4-4 seeds, but cost on models that
find their incumbent late or never, and was dropped (owner decision,
2026-11-30; numbers in `measured_negatives.md`).

### Panel

Motherbase, `-r mip-lp -t 300 -j 1 --seed s`, at most three single-thread
solver jobs on the machine.  Three arms: off, trigger only (shipped), and
both parts (the dropped version).

* **Trigger only:** every run is fresh, from one pinned binary
  (`pins/tri-a86d3a5312-nohold`).  That binary is branch a86d3a5312 plus a
  temporary environment switch that skips the restart hold; the switch is
  not in any commit.  Its runs never print the hold's log line.  The
  shipped code is that binary's code with the hold deleted.  The build of
  e3d576b5be, which deletes it, gives the same node count on 10 of 10 solved
  cells (interKP-400-100-4-4 seeds 1, 2 and 8, interKP-400-100-5-5 seed 0,
  K5050W15 seed 2, BCPIns_10_9_1, milp_30 and weish11 seed 0,
  interdiction45-3 seed 1, lectsched seed 2).
* **Off and both parts:** reused runs from the earlier composite of
  prototype builds.  The off arm comes from three prototypes with the
  policy off.  The both-parts arm's 504 `mip-lp` runs are 156 with the
  0.1 cap and 348 stand-ins with the 0.5 cap; no `mip-lp` stand-in fired the
  trigger at 0.1-0.5 pruned.  (The 8 `-r lp-lp` control runs are 0.5-cap
  stand-ins too, which is the pure-pair cap anyway.)  The PR-tip build 0997d5644e matched the composite node
  for node on 68 solved runs.
* **Identity of the reused runs with the pinned binary:** the pinned binary
  ran off and both parts on 8 cells each.  Every solved cell has the
  composite's node count (15 cells); the 16th hit the time limit in both
  builds.
* **No-incumbent models:** the 15 off and 15 both-parts runs are the PR-tip
  build's 300 s runs (0997d5644e, the real option).

Solved counts, and the shifted geometric mean of the time (shift 1 s, the
time limit counted as 300 s), 18 seeds unless shown:

| instance | off | trigger only | both parts |
|---|---|---|---|
| interKP-400-100-4-4 | 1, 237.9 | 11, 46.7 | 18, 14.4 |
| interKP-400-100-5-5 | 6, 77.8 | 17, 18.6 | 17, 18.5 |
| K5050W15.KNP | 6, 76.4 | 14, 17.0 | 14, 16.9 |
| milp_30_30_30_2310_5_25 | 18, 28.3 | 18, 29.2 | 18, 22.7 |
| BCPIns_10_9_1.txt_trad.txt_K10 | 18, 1.5 | 18, 1.1 | 18, 1.4 |
| weish11.dat-50 | 13, 27.2 | 18, 11.3 | 18, 11.3 |
| interdiction45-3 | 16, 126.0 | 11, 190.8 | 11, 189.6 |
| lectsched-5-obj_0_100 | 18, 20.8 | 18, 20.6 | 18, 32.2 |
| mod010-0.100000 | 18, 36.7 | 18, 39.0 | 18, 38.5 |
| general20-20-20-20-20-4 | 18, 98.7 | 18, 98.4 | 18, 99.0 |
| plusBCPIns_8_9_8 | 18, 1.3 | 18, 1.4 | 18, 1.4 |
| l152lav-0.500000 (6 seeds) | 0, 300 | 0, 300 | 0, 300 |

The family part covers 62 `mip-lp` instances at seeds 0-5.  They are the 38
of the earlier knapsack-interdiction losses panel, 22 instances that restart
under `-r mip-lp` in a 434 campaign, BCPIns_10_9_1 and l152lav.

Ratios of the shifted geometric mean per seed, sgeo(t) = exp(mean ln(t +
1)) - 1 with t in seconds and a time limit counted as 300 s, the same
definition as the per-instance columns above:

| seed | trigger only / off | trigger only / both parts | both parts / off |
|---|---|---|---|
| 0 | 1.036 | 1.055 | 0.982 |
| 1 | 0.888 | 1.005 | 0.883 |
| 2 | 0.854 | 0.981 | 0.871 |
| 3 | 0.911 | 1.041 | 0.875 |
| 4 | 0.942 | 1.105 | 0.853 |
| 5 | 0.852 | 0.996 | 0.856 |
| geometric mean | 0.912 | 1.030 | 0.885 |

* Seed 0's 1.036 comes mostly from plusBCPIns_8_9_8, 1 s to 29 s, a cost
  both versions share.
* Solved, of the 504 paired `mip-lp` runs: off 447, trigger only 476, both
  parts 483.  The trigger alone gets 29 of the 36 extra solved runs.  It
  gives up 7 on interKP-400-100-4-4, and the both-parts version's gain on
  milp_30 (28.3 -> 22.7 s).
* Optimal values: 476 cells end Optimal in at least two arms.  The only
  differences are milp_30_30_30_2310_5_25 seeds 9 and 12, 2.4e-5 relative,
  where trigger only equals off.  Across seeds, the optimal values of
  general20-20-20-20-20-8 (7.5e-5), general20-30-10-20-20-3 (4e-5), milp_30
  (2.4e-5) and weish10.dat-100 (1.3e-5) vary in every arm alike.  All of
  these are below the relative gap tolerance of 1e-4.

**The loss:** interdiction45-3, 16 -> 11 of 18, accepted by the owner
(2026-11-30).  On the five seeds lost against off (4, 6, 8, 10, 14) the
trigger fires at node 15k-55k, at 0.006-0.055 of the tree weight pruned,
after an unchanged rebuild.  The probe under the new cutoff decides at most
2 more sides (9 -> 11, 10 -> 12, 17 -> 19, 9 -> 11, 10 -> 12).  The restart
throws away a tree that would have closed.  The triggers in solved runs fire
in the same range, up to 0.097; K5050W15 seed 12 (0.041) and weish11 seed
16 (0.056) turn time limits into solves.  So the 0.1 cap removes only the
late losses at 0.20-0.24 of the tree weight pruned (seeds 0, 3 and 11,
nodes 111k-205k), which occur with the 0.5 cap.

**Models that find no incumbent:** exp-1-500-5-5_0_100, p0548-0.500000,
mine-90-10_0_100, mitre-0.100000 and nursesched-sprint02_0_100, seeds 0-2.
They are `mip-lp` time-limit instances without an incumbent in a 434
campaign that restart there.  No infeasible `mip-lp` instance of the 434
restarts at all, so none was run.

* At a node limit of 20000, trigger only and off are identical on all 15
  cells: nodes, dual bound and primal bound, with no trigger line.
* At 300 s both arms restart equally often and find the same incumbents
  (exp-1-500-5-5 on seeds 0 and 1, mine-90-10 on seed 2).  The dual bounds
  differ by 1e-4 relative or less, which is time-limit timing.

`-r lp-lp` is untouched: no model there has pairs and integer columns (a
binarized leader drops its pairs).  Of eight control cells, seven were
node-identical; the eighth hit the time limit in both arms.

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

## (History) Why row pins counted in the restart yield predictor (from HighsMipSolverData.cpp, percentageInactiveIntegers)

Counting only column pairs made a probe pass that pinned mostly rows
(interKP: 171 row duals vs 6 columns) look like ~0 yield. The predictor's
branch for models without integer columns, which counted resolved pairs,
is removed: pure-pair models never consult the stock triggers
(`restartAllowed`), so it only fed the `[pair-restart]` rebuild line's
percentage, which went with it. Without integer columns the predictor
reports 0.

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
that changed nothing shows that further level-triggered rebuilds from this
state are dry. A better incumbent does change the state (a new cutoff for
the probe), so the incumbent trigger of pair models with integer columns
restarts past the flag (bilevel_mixed_pair_restarts). Pair-free models keep
stock behavior.
