> **Provenance (added at branch triage, 2026-09-21):** this campaign record
> was harvested from branch `close-timelimits` before its deletion.  The
> experiment knobs it names (HBS_PAIR_STRONG, HBS_ORACLE_LAMBDA_*,
> HBS_BRANCH_STATROW, HBS_SD_EF_FRAC, HBS_LAMBDA_CLEANUP_MAXSHARE,
> HBS_PROBE_DEADLINE_FRAC, HBS_ROOT_LP, ...) existed only on that branch and
> are GONE; the verdicts are what this file preserves.  Two things from the
> campaign DID land on the trunk by other routes: the sound emptyCol
> handling for complementarity members (trunk 5242ccbbb -- the kasai
> wrong-Infeasible fix) and the SD gate C1/C2 coverage (rebuilt as the
> default-on gate fix on kkt-restructure, task #17).

# Time-limit triage, 2026-09-16

What blocks the instances that hit the 300 s limit in the last full curated
run, what was fixed on branch `close-timelimits`, and what is left.

## Correction: the current baseline is dualpin-300 (2026-09-13)

The first pass below was cut against `sd-final-300` (2026-08-07) because the
local clone of the evaluation repo was a month behind.  The current baseline
is `dualpin-300` (run id 171, `ef519e372` = bilevel HEAD minus docs):
**298 Optimal / 54 Infeasible / 82 Time limit**.  kasai is one of the 54
Infeasible there, so the fix below closes one against the current baseline
too.  The blocker classes are the same; the TL list shrank from 120 to 82.

## Where the 82 time-limit instances stand after 300 s (dualpin-300 logs)

`tree % of gap` = (final dual - root bound after cuts) / (primal - root bound
after cuts).  It measures what the branch-and-bound tree itself contributed to
the bound in the time it had.

| tree % of gap | count | instances |
|---|---|---|
| >= 40 % | 7 | mod010 81, neos-686190 78, l152lav 68, h80x6320d 63, p0548 51, enigma-0.9 43, p0201 41 |
| 15-40 % | 4 | rmine6 37, nidda_0_100 18, air03-0.1 15, cap6000 15 |
| 1-15 % | 10 | p0282 10, loue 9, cmflsp 7, exp-1-500 x2 5, neos-1337307 5, air05 3, reblock x2 2, mine-166-5 1 |
| **0-1 %** | **35** | pg5_34, mine-90-10, widden, OR30x*, tavua x2, nattai x2, nw04 x2, irp, co-100 x2, opm2 x2, air03-0.9, drayage, inde, square41/47, neos-1122047, neos-1456979, rahue, neos-631710 x2, neos-933966, nexp, nursesched-medium, toguru, supportcase12, mitre x2, neos-957323, s100 |
| no primal | 26 | the large-LP class (cuanza, jarama, kasavu, s100_50_50, s250r10, sing326/44_50_50, supportcase6/19, tbfp, eilA101, navua, cygnet, netdiversion, neos-848589, ...) plus mine-166-5_50_50, nidda_50_50, neos-933966_50_50, neos-934278_50_50 |

Of the 35 with 0-1 %, 20 processed 5k-136k nodes (mitre-0.1 55784 nodes,
OR30x250 136008, pg5_34 89370, mine-90-10 53013) and the final dual bound
still equals the root bound to 6 digits.  Where the bound did move, it was
the ROOT CUT loop: exp-1-500-5-5_0_100 145491 -> 469987, p0282 360508 ->
437157, p0548 2880 -> 3686, h80x6320d 15192 -> 17367, air03 338864 -> 347561.

So the blocker on the bulk of the TL set is not throughput.  Pair branching
on these KKT models does not move the LP bound: the dual block is degenerate
(zero-cost columns pinned only by stationarity), fixing lambda_i = 0 rarely
changes the primal optimum, and the primal-side pin is the only child that
can raise the objective.  A tree that runs 100k nodes and leaves the bound at
its root value is doing enumeration, not bounding.  The levers that match this
are bound levers -- cuts that fire at the root (the SD/aggregation and
intersection families are what moved exp/p0282/p0548/h80x), node-level cuts
on the instances whose tree contributes nothing (`-C node`/`both` is off by
default since 2026-09-09; that decision was certified on solved count and
time, not on the bound trajectory of the TL set), and branching that scores
the children's LP objective change rather than the complementarity residual.
Search-speed work (probe budget, cleanup cost) only helps the 11 instances in
the first two rows.

## Baseline and its staleness (first pass, against the August run)

Last full 434-instance run of `highs-bilevel`: `sd-final-300` (2026-08-07,
`../highs-bilevel-evaluation/results/runs.db`, run ids 39-41): 257-261
Optimal, 51-53 Infeasible, 120-125 Time limit.  The code has moved a lot since
(bound-pairs, dual pinning, SD delivery, ...), and the TL list is stale: of the
31 TL instances re-run here on bilevel `6dff23982` at `-t 120` (this Mac is
not slower than the benchmark box: bab2 30 s here vs 53 s recorded), **10
already solve**: bab2 (30 s), ex10 (57 s), sing44 (11 s), air04-0.1 (22 s),
satellites2-40 (9 s), nursesched-sprint02 (79 s), sp98ar_50_50, weish10/11,
nexp-150-20-8-5_50_50.  A fresh full run is the first thing to do.

## Fixed: spurious `Presolve: Infeasible` (neos-3627168-kasai_0_100)

TL with a 0.2 % gap before 2026-08-10; from `boundpairs-300` on, every run
(about 60, the current baseline included) returned **Infeasible in 0.02 s**.
`HBS_PRESOLVE=off` solves it in 0.8 s.  Bisecting HiGHS presolve rules
(`HBS_HIGHS_OPTS="presolve_rule_off=<2^k>,presolve_rule_off_allow_all=true"`)
showed that disabling either `EmptyCol` (bit 3) or `FreeColSubstitution`
(bit 8) restores feasibility.

Mechanism, pinned down with `HBS_PRESOLVE_REFSOL` once it tracked fixed
columns: reduction 8 is `emptyCol` on column 1389, a follower variable with
bounds [0, 1], UL cost 8000 and BOTH bound pairs live (y >= 0 with mu, y <= 1
with nu); a free-column substitution had deleted its only row.  The stock rule
fixes an empty column by cost sign, so y := 0, which through the upper-bound
pair forces nu := 0 -- but at the optimum y = 1 and nu > 0.  Fifty-nine such
columns were fixed the same way; the stationarity system then collapses and
`rowPresolve` reports infeasibility ~1100 reductions later (the first report of
this bug named column 4307 there: a downstream symptom, not the cause).

Fix (refined rule in `HPresolve::emptyCol`): collect the member's LIVE pair
targets -- a dual member must sit at 0, a primal member at the pair's
reference bound, and a pair whose dual partner is already pinned at 0 imposes
nothing.  Exactly one target v that is also cost-optimal for the empty column
(cost 0, or the cost points at v): fix to v -- it satisfies every live pair
regardless of the partners and loses nothing.  Two targets (both bound pairs
of a primal member live), or a cost pulling away from v: keep the column.  No
live target: the stock rule.  Result: Optimal 1589229.4 in 0.9 s / 96 nodes.

How much behaviour it changes (434-instance `-t 2` sweep, `HBS_EMPTYCOL_TRACE`):
88 instances reach the rule; 121346 empty dual members are fixed at 0 exactly
as before; 37457 empty primal members with two live pairs are now kept, on 7
instances (kasai, co-100_50_50, gmu-35-50_0_100, lectsched-4/5-obj both
splits).  The 37 instances that are `Presolve: Infeasible` at `-t 2` are all
Infeasible in the baseline too.  ctest 43/43.

Independent verification of the kasai optimum (highspy, MPS + aux only):
UL objective 1589229.4, max row violation 9e-13, follower LP at the fixed
leader optimal with the same LL value (diff 5e-10).  sos1_kkt (CPLEX) had the
same incumbent with a 1.38 % gap left after 1.2 M nodes; highs-bilevel before
the regression had 0.18-0.2 %.  All arms solve the `-r lp-lp` relaxation
(535 integer columns in the MPS; the point is fractional).

Diagnostics kept (`62ae80321` + follow-ups): `HBS_PRESOLVE_REFSOL=<file>`,
`HBS_PRESOLVE_INFEAS_TRACE`, `HBS_EMPTYCOL_TRACE`; see `solver_options.md`.

## Blocker classes on current code (31 instances, `-t 120`)

Timing lines are the solver's own `Timing` block.

| class | instances | what the time goes to |
|---|---|---|
| Probe eats the run, 0 nodes | irp (probe 118 s, gap 0.53 %), co-100_0_100 (109 s, gap 0.21 %) | irp: productive pass, 2538 fixings / 5664 evals, 91 % LP wall, no dead tail -- it just has 20k pairs.  co-100: every forced solve caps out at 1000 iterations (~1 s), 0 LP refutations, 35 propagation fixings |
| Degenerate plunge | nexp-150-20-8-5_0_100 (gap 0.0128 % vs tol 0.01 %, bound stuck at 7816) | one dive to depth 2400+, every sibling pruned, 1.6 LP iterations per node.  45 ms/node of which **37 ms is λ-cleanup** (8 auxiliary LP solves per node); `HBS_LAMBDA_CLEANUP=0` gives 75 nodes/s instead of 21 and 98.6 % of the tree at 300 s -- still TL |
| Large LP, root-bound | s100 (root LP 114 s), neos-631710 (116 s), kasavu (98-270 s), cuanza (74 s), s250r10 (73 s), jarama (52 s), square47 (prep 27 s + presolve 54 s + root LP 39 s), supportcase12 (24 s + root heuristics 62 s) | root LP simplex 40-270 s, root heuristics 20-80 s, then 50-200 s per node (cuanza 55 s/node, jarama 105 s/node).  s250r10 additionally spends 192 s in "other" at the root after greedy's candidate is rejected on a 4.9e-4 row violation |
| Expensive nodes | eilA101-2 (8 s/node, 2.4 ms/iter, 1.5 M nnz), tbfp-network (4.6 s/node LP + strong-branching), co-100 (17-22 s/node) | dense KKT LPs; thousands of dual simplex iterations per pair branching |
| SD root aggregation | neos-933966_0_100 | EF LP ~40 s inside the Presolve clock (hits `-t` at `-t 55`), then 2 s/node, gap 0.63 % after 16 nodes |
| Search-bound, small gap | mod010-0.5 (24k nodes, 0.25 %), ic97 (147k, 0.61 %), l152lav (22k, 2.5 %), neos-1337307 (4.9k, 0.88 %), nw04-0.1, widden | bound moves too slowly |

## Second batch (14 more TL instances, small August gaps, `-t 120`)

Three more solve on current code: lotsize_0_100 (0.6 s), lseu-0.9 (4.7 s),
interdiction55-2 (0.05 s).  neos-686190_0_100 is another probe-eats-the-run
case (119.6 s, 0 nodes, gap 15 %).  co-100_50_50 spends 43 s in the Presolve
clock (SD aggregation) and 23 s probing, 0 nodes.  The rest are search-bound
with 3-45 % gaps after 10k-370k nodes (air03/05, cap6000, mitre, p0201,
pg5_34, neos-957323, neos-1445765) -- not within reach of small changes.

## The large-LP class at `-t 300` (8 instances, 2-3 concurrent on this Mac)

| instance | root LP | root heur | probe | B&B | nodes | outcome |
|---|---|---|---|---|---|---|
| neos-5049753-cuanza | 71 s | 58 s | 0 | 167 s | 3 | TL, no incumbent |
| neos-5104907-jarama | 46 s | 34 s | 0 | 211 s | 2 | TL, no incumbent |
| neos-5114902-kasavu | 273 s | 80 s | 0 | 2 s | 0 | TL at **380 s** (root heuristics ignore the deadline) |
| neos-631710 | 64 s | **128 s** | 52 s | 52 s | 0 | TL, gap 66 % |
| s100 | 286 s | 37 s | 0 | 0 | 0 | TL at 337 s |
| s250r10 | 73 s | 24 s | 0 | 192 s | 0 | TL: the 192 s is ONE repair LP (121683 iterations, infeasible) for greedy's candidate rejected on a 4.9e-4 row violation |
| square47 | 150 s | 92 s | 5 s | 6 s | 0 | TL (prep 22 s + presolve 25 s on top) |
| supportcase12 | 2 s | 53 s | 20 s | 165 s | 11 | TL; its repair LP (62863 iterations) DID produce the incumbent |

None is within reach of 300 s by a small change: the root LP alone is 15-95 %
of the budget, and the root heuristics (greedy, PADM, rounding -- each an LP
of the same size) add 25-130 s.  Two hygiene defects visible here:

- The user-solution repair LP (`transformNewIntegerFeasibleSolution`) gets
  the WHOLE remaining time (`time_available = time_limit - now`), stock HiGHS
  behaviour.  On s250r10 that is 192-214 s for a repair that fails; on
  supportcase12 the same path (63k iterations) is what finds the incumbent,
  so a flat cap is a trade-off, not a fix.
- Root heuristics and the root LP overrun `-t` by up to 80 s (kasavu, s100);
  only the wall-time accounting is affected.

## Knobs added (all measured on <= 4 instances; need the 434 set)

- `HBS_PROBE_LP_FUTILITY` (default 30 effort-s) and `HBS_PROBE_CAPOUT_MAX`
  (default 16): switch the forced LP off inside a probe pass that refutes
  nothing with it (`415d13f2e`).  co-100: LP off after 16 cap-outs, 17960
  propagation fixings, root separation 43 s -> 6 s; nw04-0.1 and
  interKP-500-100-4-3 byte-identical.  co-100 still does not close (22 s per
  node).
- `HBS_PROBE_DEADLINE_FRAC` (default 1.0 = off): cap one pass at a fraction of
  the remaining budget (`6212be669`).  irp at 0.25: 6194 nodes instead of 0,
  bound 12123.53 -> 12123.85, still TL.
- `HBS_ROOT_LP=ipm|pdlp` (`ac4aae39b`, from branch root-lp-ipm): sing44 IPM
  11.4 s vs simplex 4.5 s -- try it on the large-LP class, not a default.
- `HBS_LAMBDA_CLEANUP_MAXSHARE` (default 0 = uncapped, `289d43cfc`): skip the
  λ-cleanup while its cumulative time exceeds this share of the tree time.
  nexp at 0.3: 2398 nodes in 33 s instead of 654 in 32 s; interKP unchanged.

## Sweep 1: the knobs (sweep-knobs-300, 2026-09-16, stopped at 47/87)

87 instances (every dualpin-300 instance with >= 3 s of probe time and
<= 100k pairs, 25 tree-heavy ones, 12 controls), four synchronised arms at
300 s on this Mac: base (bilevel HEAD), fix (kasai fix only), probe (fix +
LP-futility 30 / cap-out 16), lc (probe + λ-cleanup share 0.3).  Stopped
after 47 instances because no arm was going to change its verdict:

| arm | solved (of 15 common) | exit gap on 32 TL: better / same / worse | geomean time |
|---|---|---|---|
| fix | 15 | 2 / 25 / 5 (4th-digit noise) | -0.3 % |
| probe | 15 | 2 / 24 / 6 | +10.1 % |
| lc | 15 | 10 / 11 / 11 | +5.2 %, nodes -6.6 % |

Soundness clean, no objective disagreements.  The probe arm's +10 % is
mushroom-best on both splits (19.5 -> 39.0 s, 24.9 -> 53.8 s): with the LP
switched off the propagation-only remainder finds 4 fixings instead of 1, the
root LP lands on another vertex and the root cut loop grinds **225 rounds /
24-31 s** at the same bound (1 round in base).  Both probe rules are opt-in
since `b298a5176`.  The lc arm is the pair-branching noise floor (10 better /
11 worse), not a lever.  Separately worth fixing: a root separation loop that
runs 225 rounds without moving the bound.

## Sweep 2: pair strong branching (HBS_PAIR_STRONG), and what it measured

The first run of this sweep produced wrong answers (cap6000-0.9 "Optimal" at
-581073.8 against a base incumbent of -581088.5; air03, air05, OR30x250
likewise): `evalChild` cleared the domain's changed-column records after each
child, so the last child's bounds stayed in the node LP for the rest of the
solve.  Fixed in `776f80211`; the sweep was rerun with the fixed binary.

The instrument is more valuable than the rule.  With `HBS_PAIR_STRONG=6` and
`HBS_PAIR_STRONG_TRACE`, every node reports, for the best of the top-6
residual-product candidates, the LP objective gain of its two children.  At
`-t 25`:

| instance | nodes traced | nodes where best min(zA, zB) gain > 0 | nodes where the lambda = 0 child gains > 0 |
|---|---|---|---|
| mitre-0.100000 | 409 | **0** (4 nodes had both children cut off) | 47 (all of them cut-off, none finite > 0) |
| pg5_34_0_100 | 340 | **0** | 15 |
| OR30x250-0.25_9.dat-0 | 601 | **0** | 0 |

So on the bound-stuck class **no single pair disjunction moves the KKT LP
objective at all**: not the pair the product rule picks, and not any of the
five runners-up.  The primal-pin child is free too in >= 90 % of nodes.  The
bound only moves after MANY pairs are pinned together, deep in a dive, which is
enumeration.  Strong branching cannot fix that (it can only choose among
zero-gain dichotomies, at 12 extra LP solves per node); a branching rule of
any kind cannot.  What can: (a) cuts derived from the pair disjunction and
its neighbours -- the complementarity intersection cuts exist and are root-only
by default; on this class they, and the SD/aggregation family, are the only
bound device; (b) multi-pair disjunctions (fix a block of pairs implied by one
stationarity row) so a branch actually restricts the LP; (c) a different
relaxation of the lower level than the KKT LP (value-function / SD rows).

Rerun verdict (6 instances, stopped -- the direction was uniform): strong
branching cuts node throughput 3-10x for an exit gap that is equal or worse
on every instance.

| instance | base gap / nodes | k=2 | k=6 |
|---|---|---|---|
| OR30x250-0.25_9 | 29.06 % / 116k | 29.14 % / 25k | 29.16 % / 9.9k |
| air03-0.1 | 4.66 % / 23k | 8.03 % / 9.4k | 8.79 % / 3.6k |
| air03-0.9 | 59.5 % / 1724 | 61.4 % / 245 | 61.5 % / 131 |
| air05-0.5 | 17.2 % / 1655 | 18.1 % / 485 | 19.3 % / 278 |
| cap6000-0.9 | 2.86 % / 487k | 2.97 % / 137k | 2.97 % / 73k |
| drayage-25-23 | 92.8 % / 4787 | 93.9 % / 1392 | 96.3 % / 438 |

Keep `HBS_PAIR_STRONG` for its trace, not as a rule.

## Sweep 3: node cuts on the zero-tree class (lever 1), three arms

Same 33 instances (the 35 zero-tree TL instances minus the four with more
than 150k pairs), bilevel `5242ccbbb`, 300 s, exit gap as the metric:

| arm | what it delivers | exit gap vs first `-C root` run: better / same / worse |
|---|---|---|
| `-C both` (current code) | node pass builds the local intersection cut, discards it, pools the shifted-apex GLOBAL variant | 4 / 23 / 6 |
| `-C both` + `HBS_LOCAL_CUTS=1` (branch `local-cuts-revert`, store of df4d86243 restored) | the node-local cut itself as a subtree-local LP row | 12 / 15 / 4 |
| `-C root` again (control: same binary, second run) | nothing new | 11 / 18 / 2 |

The control row is the reading key: the default arm run twice differs on 13
of 33 instances by the same magnitudes as the treatment arms (nw04-0.1 28.1 %
vs 33.6 %, widden_50_50 140.9 % vs 170.0 %), because the wall-clock deadline
cuts a load-dependent point of a deterministic search.  Against that floor
the local cuts are indistinguishable from noise.  The direct measurement
confirms it: the largest dual-bound movement the node-local cuts produced on
any instance is **0.59 % of the root gap** (pg5_34, 5881 local rows); on 23 of
31 it is 0.00 %.  The two gap improvements that look large (nw04-0.1 28 -> 17
%, opm2-z7 16.8 -> 14.5 %) came from a better incumbent, not from the bound,
and the control arm produced the opm2 one too.

So lever 1 is closed, negative, in both of its forms: neither the pooled
global variants nor the real node-local intersection cuts move the KKT LP
bound on this class.  This is the same message as the strong-branching trace
(no single pair disjunction changes the node objective): cuts derived from
one pair's disjunction are as weak as the disjunction they come from.  What
remains for these 35 instances is a different relaxation of the lower level
or disjunctions over blocks of pairs, not per-pair cuts and not search speed.
Two instances (neos-1445765_50_50, square47_0_100) have no local-arm report
(killed at the limit); they are excluded from the counts.

## Sweep 4: block disjunctions over stationarity rows (HBS_BRANCH_STATROW)

The idea.  A stationarity row sum_i D_ij lambda_i - mu_lb + mu_ub = d_j with
d_j != 0 whose multipliers are all pair duals says that at every
bilevel-feasible point at least one multiplier is nonzero, hence at least one
PARTNER is tight: (LL row i1 active) v (row i2 active) v ... v (y_j = lb) v
(y_j = ub).  Every disjunct is a primal restriction, which the lambda = 0 side
of a single pair is not.  The k-way disjunction is realizable in the existing
binary tree as a chain of pair branches on that row's pairs (each lambda = 0
child shrinks the open set; FBBT on the row forces the last multiplier
positive; complementarity propagation pins its partner; the all-zero chain is
dual-infeasible) -- max-product just never stays on one row.

Prototype (`HBS_BRANCH_STATROW=1|2`, default off, on close-timelimits): score
each violated pair by the fewest still-open multipliers among the qualifying
stationarity rows containing its dual (mode 2: prefer a row the dive has
already started to close), product as tie-break.  Structure: pg5_34 has 1300
such rows of 5 multipliers, tavua 2000 rows of 3, OR30x250 250 rows of 31,
mitre only 7 (its LL costs are mostly zero), nw04 none.

A/B at 120 s (mode 1 vs default), dual bound: mitre identical at 5x the nodes,
neos-957323 identical, pg5_34 -16628.7 -> -16641.3 (worse), OR30x250 / nw04 /
tavua / mine-90-10 / neos-1456979 see the table in the session record -- no
instance moved its bound.

Why, measured directly (`HBS_BRANCH_STATROW_TRACE`, root disjunctive-bound
probe: pin every disjunct of the 8 tightest rows one at a time on the root LP):

| instance | rows probed | disjuncts per row | min gain | **max gain** |
|---|---|---|---|---|
| pg5_34 | 8 of 1300 | 5 | 0 | **0** |
| OR30x250-0.25_9 | 8 of 250 | 31 | 0 | **0** |
| neos-4387871-tavua | 8 of 2000 | 3 | 0 | **0** |

Not the minimum over disjuncts -- the MAXIMUM is zero.  Pinning any single LL
row active, or any follower variable at a bound, leaves the HPR objective
exactly where it is.  So the disjunctive bound of every stationarity-row
disjunction is 0 at the root, and by the same token no cut derived from these
disjunctions (CGLP over the union of the k restricted polyhedra) can raise the
objective: a disjunctive cut's bound is at most the disjunctive bound.  Block
disjunctions of this kind are exhausted on the class before tuning begins.

What this says about the class: the high-point relaxation has enough slack
that ONE primal vertex condition costs nothing; lower-level optimality only
bites through many joint conditions (which is the enumeration the tree does)
or through dual information -- value-function / strong-duality inequalities
d'y <= phi(x), which is the SD-row line of work.  That is the remaining lever
for the 35 instances, and it is a relaxation question, not a search question.

## Where the strong-duality relaxation stands on the same 33 instances

From the sweep-3 root logs (`[sd-root-agg]`, `-R block skipped`) and the
read-only census `HBS_SD_GATE_SCREEN=1`:

| state | instances | detail |
|---|---|---|
| SD block skipped: a link has no overestimator | 22 of 33 | always a FREE dual (LL equality row with leader variables): mitre 1 of 1983 links, tavua 2 of 2554, nw04 32 of 32.  One uncovered link voids the whole aggregated row |
| installed, gate says violated, EF LP solved | 7 | **EF LP optimum == plain HPR optimum on every one** (pg5_34 -16646.6, OR30x250 34276.2, OR30x500 68466.7, neos-957323 -167.815, neos-933966 318, nexp 7816, co-100_50_50 917102); 3 deliver an aggregated row, 4 none |
| installed, gate vacuous | 2 | opm2-z7, opm2-z10 |
| one facet per link (exact corner) | 1 | mine-90-10; bound stuck anyway |

Two facts follow.  (1) The McCormick-relaxed SD block, even as the FULL
extended formulation before aggregation, does not lift the HPR bound on any
covered zero-tree instance: the dual ranges feeding the corners are too loose
(OR30x250: smallest derived lambda ub 408).  The aggregated row cannot do
better than the EF it is projected from.  (2) The coverage gap is free duals,
and their ranges do not exist globally: over the x-independent dual polyhedron
{D^T lambda + nu = d, sign constraints} every one of 116 free-dual directions
tested (mitre 40, tavua 40, nw04 36; `scratchpad/dualbox.py`) is UNBOUNDED,
which is what `lambda_bound_tightening.md` recorded for the lambda-OBBT LP.
Only optimality-valid ranges (some optimal dual satisfies them) can exist, and
those need structure (the closed form) or a basic-solution argument whose
generic constants are astronomically loose.

So on this class the bound is blocked at the relaxation level from both
sides: primal disjunctions have zero gain (sweep 4), and the dual-side
linearization has no usable ranges.  The value function's concavity is the
nonconvexity behind both -- linear (x, y)-cuts cannot express d'y >= phi(x)
(the `HBS_VF_CUTS` record in solver_options.md), so enforcing lower-level
optimality IS the complementarity enumeration.  Tighter optimality-valid dual
ranges are the one research direction left for this class.

## The 11 tree-productive instances at 900 s (bilevel 5242ccbbb, this Mac)

| instance | 300 s gap (dualpin-300) | 900 s |
|---|---|---|
| neos-686190 | 2.26 % | **Optimal at 420 s** (probe 227 s + tree 192 s); a 30 s probe cap makes it WORSE (4.08 % at 300 s), the probe-efficiency recommended config does not shorten its productive pass (286 s, 3696 fixings) |
| mod010-0.5 | 0.158 % | TL 0.073 %, 162k nodes |
| l152lav-0.5 | 0.93 % | TL 0.44 % |
| air03-0.1 | 8.0 % | TL 4.6 % |
| cap6000-0.9 | 2.85 % | TL 2.68 %, 1.6 M nodes |
| h80x6320d | 20 % | TL 19.3 % |
| enigma-0.9 | 57 % | TL 28.6 %, 2.4 M nodes |
| p0201 / p0548 / rmine6 / nidda_0_100 | 6 / 36 / 114 / 3095 % | see the session record: all TL |

Only neos-686190 solves with 3x the time, and not comfortably.  Gaps halve
per tripling of time on mod010 and l152lav -- the enumeration signature.  No
immediate action on this group either.

## Lever 3 dive: are dual ranges the bottleneck of the SD block? (oracle)

`HBS_ORACLE_LAMBDA_SCALE=f` (experiment, default off, `kkt_reformulation.hpp`
after `apply_dominated`) multiplies every finite positive dual upper bound by f.
It is NOT valid -- it cuts KKT points -- but it measures how the EF LP bound
responds to range tightness, which no valid derivation can beat.

**Covered instances without derived lambda ranges** (pg5_34, neos-957323,
nexp): 0 dual columns have a finite ub; their SD corners come from the
complementarity forms (OE1/C1).  The knob changes nothing; the range question
for them is the Dy box, not lambda.

**Knapsack interdiction (OR30x250-0.25_9, OR30x500-0.25_2)**: 250 / 500
coupled singleton rows y_j <= 1 - x_j, closed-form lambda_j <= p_j (profits
408..1057).  Root bound vs scale f (best-known primal 48376 / 98342):

| f | OR30x250 root | gap | OR30x500 root | gap |
|---|---|---|---|---|
| 1.0 (valid) | 34276 | 29.1 % | 68467 | 30.4 % |
| 0.7 | 38679 | 20.0 % | 77304 | 21.4 % |
| 0.5 | 42172 | 12.8 % | 84643 | 13.9 % |
| 0.3 | 46633 | 3.6 % | 103144 | **> primal: invalid** |

Nearly linear: every 10 % of range buys ~3 points of root gap.  At the
best-known leader point the true LL duals satisfy lambda_j <= 0.53 p_j (max
over 250 links; 90 % of links <= 0.33 p_j; 167 of 250 are zero), so valid
ranges roughly twice as tight as the closed form plausibly exist for THIS
leader polytope -- but not over the leader BOX: interdict nearly everything
and every surviving item's dual equals its profit, so p_j is the tight
optimality-valid bound without the budget row.  Tighter valid ranges have to
use the leader's constraints (the 25 % budget keeps the knapsacks binding,
which bounds the knapsack duals gamma from below and hence lambda_j =
max(0, p_j - w_j' gamma) from above).  Generic OBBT over the KKT relaxation
cannot deliver this (gamma has no lower bound there; max lambda_j returns
p_j), so it is a structure-specific derivation: "budget-aware optimality-valid
dual bounds for interdiction".  Even at the plausible f ~ 0.5 the family does
not close at the root (13 % gap); the tree has to do the rest, and on this
family the tree does move (OR30x250: 34276 -> 34337 in 300 s at f = 1).

**Verdict for lever 3.** The prize is real but confined to families with
derived lambda ranges and a constrained leader (the OR / interKP knapsack
interdiction instances; interKP already solves), and it is a derivation, not
a knob.  For the rest of the zero-tree class the SD corners do not depend on
lambda ranges at all and the EF equals the HPR for a different reason (the
Dy-box corners of the complementarity forms), which is the next thing to
oracle if this line is pursued.

## Lever 3, second oracle: would bounding the MISSING links help?

`HBS_ORACLE_LAMBDA_BOX=M` (experiment, default off) gives every dual column
with an infinite bound the range [max(lb, -M), M] (free duals of LL equality
rows become [-M, M]).  Invalid in general -- it is sized from the true LL duals
at an incumbent (`scratchpad/lldual.py`: 2x and 10x their maximum), i.e. as
tight as any valid range could be -- and it lets the SD block install on the
22 zero-tree instances it skips today.  Root EF bound vs the HPR bound:

| response | instances |
|---|---|
| **closes at the root** | neos-957323: EF = -150.824 = the best-known optimum at M <= 2 (2x the true duals), proved Optimal in seconds; at M = 3 the root gap is back to 9 %, at 5x to 1 % lift only |
| lifts, far from closing | tavua_0_100 root 12.7 -> 141 (11x) at 2x duals, 76 at 4x, 36 at 10x; still 80 % gap -- but the strengthened LP steers the heuristics to a better incumbent than any 300 s run found (703 vs 1195).  tavua_50_50 15.3 -> 33.4 |
| **no movement at any range** | pg5_34, drayage, neos-1456979, irp, neos-1445765_50_50, neos-2978193-inde, toguru, rahue, mitre-0.1/0.5 (at 1e4), nw04-0.1 (at 1e4): EF == HPR to 6 digits |
| still skipped (other blocker) | neos-1122047, nattai: the Dy box, not lambda |
| inconclusive | widden, nursesched-medium, co-100 x2: the EF LP itself does not finish in 40-90 s; air03-0.9, nw04-0.5, square41: dual sizing failed (LL infeasible at the KKT-space incumbent -- a column-order issue in the script, not a solver fact), M = 100 cut the model to Infeasible |

Answer: bounding the missing links pays on a minority -- 1 of ~15 conclusive
instances closes, 2 lift -- and where it pays the ranges have to sit within
about 2x of the true optimal duals; at 3x the effect is mostly gone.  Ranges
that tight do not exist over the leader box (the dual polyhedron is unbounded
in every free-dual direction tested), so as for interdiction they would have to
come from the leader's constraints, instance structure by instance structure.
On the majority the McCormick SD block is exactly as weak with tight ranges as
without: its limitation there is not the lambda range.

## Why neos-1122047 and nattai stay skipped, and what a link actually needs

A link p enters the aggregated SD row through ONE upper estimate of
z_p = lambda_p * (b_p - C_p x); the four families the template carries are

| family | needs finite |
|---|---|
| OE1 | lam_lo and max C_p x |
| OE2 | lam_hi and min C_p x |
| C1 (complementarity-substituted) | lam_lo and min D_p y |
| C2 | lam_hi and max D_p y |

So a lambda corner is needed by every family, and then EITHER a C_p x box
(classic) OR a D_p y box (complementarity form) -- never both.  The shipped
gate `first_uncovered_sd_link` accepts only OE1/OE2, i.e. it demands the C_p x
box even when the D_p y box is closed and the template would emit C1/C2 for
that link anyway; the screen comment in `kkt_reformulation.hpp` names this gap
("leader columns unbounded but follower columns boxed: the block is discarded
although a valid upper estimate of every z_p exists").

- neos-1122047 (30600 links): under the lambda box the census is
  classic-covered 2210, compl-only 28390, uncovered 0, "MIX armed 30600/30600,
  has content" -- and the gate still skips it on a classic-uncovered link.
  `HBS_SD_GATE_MIX=1` (experiment, default off) accepts C1/C2 coverage; with
  it the template installs (25670 links).  Whether the EF then lifts the HPR
  bound of 161 is open: the gate LP on 25k links did not finish inside 60 s.
- nattai (21670 links): 12 links have NEITHER box -- C_p x and D_p y both
  open ("Dy-box-only 12") -- so no family applies; the mixed gate cannot help.
- Without the oracle boxes, every skipped instance I censused is skipped on a
  FREE DUAL (both lambda corners open); the classic-vs-compl strictness of
  the gate only becomes visible once lambda has a range.

## Consequences of the lever-3 findings

1. The bound of the 35-instance zero-tree class is a lambda-range problem on a
   minority and a McCormick-weakness problem on the majority.  Where ranges
   decide (OR30x*: closed form ~2x loose; neos-957323: two free duals with no
   range; tavua: 11x lift), they must come from the leader's constraints,
   which is structure-specific derivation work (interdiction budget: bound the
   knapsack duals from below).  Where they do not (pg5_34, drayage, irp,
   mitre, nw04, neos-1456979, inde, toguru, rahue: EF == HPR at ANY range),
   the SD block needs a different linearization or a different relaxation,
   and no dual-range work will move them.
2. The gate should accept any covering family per link (HBS_SD_GATE_MIX);
   this is a small, sound-by-the-template's-own-validity change, but it only
   matters once lambda ranges exist, so it is not a lever on its own today.
3. The strengthened LP has PRIMAL value even where it does not bound: tavua's
   heuristics found 703 against 1195 in every 300 s run once the block was
   installed.  If optimality-valid ranges are ever derived for a family, the
   incumbent side benefits too.
4. The measurement tools (`HBS_ORACLE_LAMBDA_SCALE`, `HBS_ORACLE_LAMBDA_BOX`,
   `HBS_SD_GATE_SCREEN`, `scratchpad/lldual.py`) let a range derivation be
   judged in minutes: derive, compare with the true duals at incumbents, run
   the box at the derived value, read the EF bound.

## What would actually close more

1. Run the 434 set on current HEAD + this branch (the kasai fix is the only
   default-path change left; every knob added is opt-in).
1b. The 35-instance zero-tree class is blocked at the relaxation: node
   cuts (sweep 3), stationarity-row disjunctions (sweep 4, zero gain per
   disjunct) and the McCormick SD block (EF == HPR on every covered
   instance; free duals have no global range) are all measured out.  Only
   optimality-valid dual ranges remain as a research direction.  For the
   300 s metric, effort is better spent on the 11 instances where the tree
   DOES move the bound (mod010 81 %, neos-686190 78 %, l152lav 68 %, h80x
   63 %, p0548 51 %, enigma 43 %, p0201 41 %, ...): there search speed and
   the probe budget pay off (neos-686190 spends 214 s of 300 in the probe),
   and on the 26 no-primal large-LP instances (root LP + root heuristics).
2. λ-cleanup per-node cost on large pair models (nexp: 4x the node LP).  An
   adaptive skip when the cleanup's cumulative time dominates the node LP time
   is the obvious lever; it changes branching, so seed-paired measurement.
3. Root LP algorithm for the large-LP class (IPM/PDLP), and the root
   heuristics' cost there (greedy 17 s + rounding 7 s on s250r10 for a
   candidate rejected on a 4.9e-4 row violation).
4. neos-933966: budget the SD EF LP.
