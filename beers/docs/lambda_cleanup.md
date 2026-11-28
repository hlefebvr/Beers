# Lambda cleanup

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

**Where it runs.** The clean-up is the ranking lambda of the default node relaxation
(`beers::DefaultNodeRelaxation`, [node_relaxation.md](node_relaxation.md)): the relaxation
owns the search's `HighsLambdaCleanupWorker`, one per instance, created with it, and answers
`branchingDuals` with the cleaned duals, the bound-exceeding prune of a self-contained
infeasible system, and the pair values the candidate loop reuses. The incumbent overlay and
the prunes stay in the search. CLNS clamps the clean-up LPs of its dive through its own
relaxation's worker. The root overlay and the user-solution repair use the structure as a
library, with workers of their own.

# Staged from source comments: lambda cleanup

## Default-ON flip: the full-corpus measurement (from HighsLambdaCleanup.cpp, lambdaCleanupEnabled)

bilevel_dual_cleanup was flipped to default ON after measuring it on the full
curated set (434 instances, -t 300, -j 1) against the same binary with the
flag off:

- 328 solved vs 320, ZERO instances lost;
- geomean time 0.70 vs 0.80 (-11.8%);
- shifted geomean (+10) 3.15 vs 3.72 (-15.4%);
- 756k nodes against 2035k -- the search tree is cut by 63%.

The eight gains are bab2_0_100, bab6_0_100, ex10_0_100, ex10_50_50,
lseu-0.900000, mod010-0.500000, nursesched-sprint02_0_100 and
satellites2-40_0_100, every one of them a 300s timeout turned into a proof.

## Uniform vs gap weighting (from HighsLambdaCleanup.cpp, objective swap in run)

The weights are uniform: w_i = 1.0 per violated-partner pair (the gap
weighting's switch was retired on 2026-11-14).  The alternative measured
here is w_i = |partner value|, the true complementarity gap sum w_i lambda_i, whose optimum 0 certifies that a
complementary point exists at the node.  Uniform gives up that exact-gap
reading -- but an optimum of 0 still means every violated pair's dual can be
driven to zero, which is the property the incumbent overlay and the
load-bearing test actually use, so the soundness contract survives.

Measured over 434 instances at -t 300, uniform is the better weighting under
BOTH ranks, and the effect is independent of the rank:

- veto:    geomean 0.976, nodes 0.963, 73 faster / 47 slower, +1 solved
- product: geomean 0.984, nodes 0.923, 68 faster / 44 slower, +1 solved

The shared gain is satellites2-60-fs_0_100 (~73s against a 300s timeout
under both ranks, so it is the WEIGHTING that wins it, not the rank).  Under
product it additionally recovers biella1_0_100 (37.1s against a timeout) at
the price of mod010-0.500000 (257s of a 300s budget, i.e. the marginal one)
-- a 2-for-1 trade.
# Lambda cleanup — narratives moved from highs/mip (staging)

## Rank-mode measurements and the guarded dead end (from HighsComplementarityBranching.cpp, complBranchCleanupRerank; formerly HighsSearch.cpp)

Two ranking modes over the raw survivors, measured when the rank mode was
still switchable; product is the only rule since 2026-11-19. Two
independent choices sit behind them: which pairs may WIN (all, or only those
whose cleaned dual stays positive), and which dual enters the SCORE (raw, or
cleaned).

* product (DEFAULT): no filter, score with the CLEANED dual, which replaces
  the arbitrary vertex value in the score.
* veto (the removed alternative): filter on the cleaned dual, score
  with the RAW one. Branch on the most-violated pair, but only among the
  ones stationarity actually forces (load-bearing) -- the property the
  incremental root basis lineage selects for implicitly.

MEASURED, 434 curated instances, -t 300 (see also the older 10-seed paired
sweep whose interKP-1/interKP-2/general20-4 regressions no longer reproduce
-- it predates the bound-pairs merge).

Under the DEFAULT uniform weights product beats veto on every metric with NO
flips in either direction: geomean 0.965, shifted geomean (+10) 0.959, 15%
fewer nodes, 66 faster / 40 slower, both at 328 solved. That is what makes
it defaultable.

Under the OLD gap weights it was a wash and NOT safe to default: 3.5-4.3%
faster on the geomeans with 11% fewer nodes, but at EQUAL solved count (327
each), because its one win (mod010-0.500000, 257s of a 300s budget) was paid
for by one decisive loss -- biella1_0_100, which veto closes in 479 nodes /
33.7s and product did not close in 300s / 16295 nodes, never finding a
primal solution at all. Verified a rank effect and not a build artifact:
veto solved it identically on the pre-fix and post-fix binaries (479 nodes,
33.70s vs 33.76s). Uniform weights remove that loss.

Why it failed there: scoring with the cleaned dual discards the violation
magnitude that says how badly a pair is violated at the CURRENT point, so
the pick is driven by cleanup output instead. Measured on that instance,
product overrides the raw pick at 98.1% of nodes (picks-changed 15299 of
15591 calls) against veto's 12.1% (58 of 478), while the cleanup zeroes
54.5% of duals vs 2.8% -- the zeroed pairs' scores collapse to ~0 and the
argmax turns arbitrary. Cleanup then costs 67.2s of the 300s budget, against
veto's 1.15s.

DEAD END, do not re-try: a third "guarded" mode -- product's score with
veto's positivity filter -- was implemented and measured on the theory that
product was promoting pairs the cleanup had zeroed. It was not. Guarded is
IDENTICAL to product on biella1_0_100 (16319 nodes, 15610 calls, 15312
picks-changed, every digit matching) and on interdiction45-1 /
general20-20-10-20-20-4 / 2AP05-1 / weish10.dat-100, differing only
marginally on enigma-0.500000 (53697 -> 52620 nodes) and mod010-0.500000
(14200 -> 14225). The filter essentially never binds, because product's
picks DO have a positive cleaned dual -- it just orders them badly. The win
and the blowup share one cause, the cleaned dual in the score, and no
admissibility filter separates them.

## Committing the cleaned winner (from HighsComplementarityBranching.cpp, cleaned-winner commit; formerly HighsSearch.cpp)

Committing a different column with the raw winner's pin branches the wrong
bound spec, which makes no-op children (observed as an openNodesToQueue
spin) or an unsound wrong-side pin -- hence the cleaned winner is committed
with EVERY per-winner field the raw loop assigns, including the bound-aware
pin (col_boundtype/col_boundval). Branching points stay the RAW clamped
values: they feed pseudocost observations, which must describe the node the
child was actually cut from -- only the RANKING used cleaned duals.

## The col_value branching-point bug (from HighsComplementarityBranching.cpp, cleaned-winner commit; formerly HighsSearch.cpp)

The branching POINT is the column VALUE, not the residual (pseudocost deltas
are boundval - point). They coincide only for the historic at_upper=false,
bound_val=0 encoding; every bound pair with a finite ub is at_upper=true
with bound_val=ub, where primal = ub - col_value. Storing the residual there
fed every pseudocost observation of a cleanup-overridden pick the wrong
delta (and mis-tested the "branching_point != boundval" skip gate). Same
class as the pin fix in 41bc605d3, which synced col_boundval/col_boundtype
after the bound-pairs merge and missed col_value.

## Re-deriving a user solution's duals (`repairAtFixedPrimal`)

The root heuristics solve the follower on *their own* model -- greedy's
completion LP, PADM's second block -- and hand back whichever optimal dual
basis that LP happened to land on.  That basis knows nothing about the KKT
model's dual-side presolve reductions (dead rows, released bounds,
duality-fixed sides, elastic lambda pins, the C1.d dominated-bound skips),
each of which pins a dual column.  `solutionFeasible` then rejects the whole
candidate on a *bound* violation -- and the primal part it threw away was
often the optimum.  Measured cost on `atlanta-ip_0_100` when C1.d merged:
greedy-root produced 81.2482 at 0.5s (the true optimum, and the root dual
bound was already 81.2432), the gate discarded it over `bound = 7.745e-06`,
and the solve then timed out at 300s with **no primal bound at all**.

The repair does not patch the duals rule by rule.  It discards them and
solves for them: with `(x, y)` FIXED, complementarity stops being a
disjunction -- a pair whose primal side is slack forces its dual to the value
closest to zero its model bounds allow, a tight one leaves the dual free, and
both are plain bound fixings.  What is left is an LP over the dual block
(stationarity rows, dual signs, the model's own column bounds, which *are*
the presolve pins), reusing the cleanup's existing closure structure on a
worker of its own.  Feasible => duals consistent with every reduction,
present and future.

### Why min-violation, not feasibility-with-slack

The first cut of this reused `run()`'s per-call row relaxation
(`rl -= shift + feastol`).  `run()` relaxes because for BRANCHING a witness
that satisfies stationarity to within feastol is no worse than the raw dual
vertex, which satisfies it only to tolerance anyway.  For CERTIFICATION that
slack is exactly what the gate measures, and the LP spends all of it -- it
has no reason not to.  Measured on `atlanta-ip_0_100`:

| | bound | row | complementarity |
|---|---|---|---|
| no repair (user-solution gate) | 7.745e-06 | 0 | 6.424e-09 |
| repair, feastol-relaxed rows | 0 | **8e-06** | 6.385e-15 |
| repair, elastic min-violation | 0 | **0** | 0 |

So the mechanism was right and the formulation was wrong: the pinned-mu bound
violation and the complementarity gap both went away, and a fresh
stationarity violation of about feastol took their place.

The fix is to make the miss a *measured number* instead of a baked-in
allowance.  In the elastic build the closure rows keep their EXACT bounds and
every finite side gets a slack column at `[0, inf)` with cost 1, so the LP
minimises the total row violation and each slack's value is that row's own
violation.  L1 rather than L-infinity because min-max needs either a shared
`t` bounded above every per-row slack (more columns, not fewer) or the rows
split one-sided; the sum bounds the max, a sum optimum of 0 gives a max of 0,
and the *max* is what gets reported and tested.  Unit weights, not row-scaled
ones, because `solutionFeasible`'s row test is absolute too.  On
`atlanta-ip_0_100` the achieved residual is exactly 0 -- an exact dual
completion existed all along; the old formulation simply never asked for one.

### One tolerance, and a second gate

Everything in `repairAtFixedPrimal` is measured against
`options_mip_->mip_feasibility_tolerance` -- read from the gate that will
judge the result, not from `mipdata.feastol`, with an assert tying the two.
Both uses depend on it: the complementarity fixings are only correct because
pinning the dual whenever `|primal| > certtol` is what drives
`min(|primal|, |dual|)` to 0 under the gate's own measure, and the residual
test is the same absolute row infeasibility the gate computes.

The reduced-space residual is nevertheless a *proxy*: postsolve reconstructs
eliminated rows and columns from the surviving ones, so a reduced-space miss
is not the original-space miss (which is how a feastol relaxation showed up
as 8e-06 above).  The caller therefore postsolves the repaired point and runs
`solutionFeasible` on the ORIGINAL model -- the identical function, the
identical tolerance, that rejected the candidate a few lines earlier.  The
contract is then exact: **the repair is accepted only if the repaired point
passes the same test the original failed.**  A still-infeasible repair is
dropped rather than handed to `addIncumbent`, so it can never be stored as
the reported solution.

Every attempt reports: accepted at `kInfo` with the residual, over-tolerance
/ still-violating / not-taken-by-the-incumbent-gate at `kWarning`.  None of
those lines is reachable for a candidate that certified on its own, so a
healthy solve stays silent -- but a repaired candidate never vanishes without
a word, which is what an earlier draft did.

### Coverage limits (not defects)

* The cleanup's structure guard (`max_float = max(2*num_seed, num_col/2)`)
  makes the whole structure refuse and stay inert when the closure escapes
  the dual block.  The repair is simply unavailable there and says so.
* A pair whose dual did not make the float set cannot be fixed; it keeps the
  candidate's own value.  A missed repair, never an unsound one -- the
  original-space re-certification is downstream of it.
* An INTEGRALITY violation is on an integer, hence primal, column: out of
  reach of any dual re-derivation, so the LP is not paid for there.

### What it did to the affected instances (-t 300 -j 1, vs results/c1d-dombound-300)

Only 10 of the 434 curated instances ever hit the discard warning, so this is
a narrow path.  On them:

| instance | baseline primal | with the repair |
|---|---|---|
| `atlanta-ip_0_100` | Time limit, **inf** | **Optimal 81.248203246** at 0 nodes |
| `nursesched-medium-hint03_0_100` | Time limit, **inf** | 44254.5333333 (dual bound unchanged) |
| `OR30x250-0.25_9.dat-0` | 50579.4172433 | **48445.5476758** |
| `OR30x500-0.25_2.dat-50` | 99287.1513699 | **98342.1018425** |
| `momentum1_0_100` | Optimal (bound viol. 20.71 discarded) | same optimum, violation repaired to 0 |
| `biella1_0_100`, `tree-50_1-5-5_007` | Optimal | identical |
| `netdiversion_0_100` | Time limit, inf | unchanged |
| `neos-4722843-widden_50_50` | Time limit | identical (see below) |
| `cmflsp50-24-8-8_0_100` | 55226892.4846 | 65240455.2837 (see below) |

Soundness spot-check over 40 instances that solve fast at baseline: 40/40
objectives identical, maximum relative difference 0.0e+00.

`netdiversion_0_100` is a correct non-repair for two reasons at once: the
candidate's bound violation is 1e+05, nothing a dual pin explains, and its
dual block is 214400 pairs, so the auxiliary LP hits its 10000-iteration
limit.  That is reported as "the auxiliary LP reached no verdict", never as a
claim that no completion exists.

`neos-4722843-widden_50_50` and `cmflsp50-24-8-8_0_100` were both A/B'd
deterministically on one binary (`BEERS_DETERMINISTIC=1`,
`bilevel_user_solution_dual_repair` off and on), because the wall-clock heuristic budgets make
raw log-to-log comparison unreliable (see docs/determinism.md):

* widden is IDENTICAL both ways.  The repair runs and correctly refuses --
  residual 78.125, far over the tolerance -- so the candidate is discarded
  exactly as before.  An earlier non-deterministic pair that showed 4759 vs
  4107 was heuristic noise, not this change.
* cmflsp is a genuine loss, and the cause is the COMPLEMENTARITY ROOT PROBE,
  not the repair.  The probe already eats 284.74s of the 300s budget on this
  instance.  Accepting an incumbent makes `addIncumbent` fire a second root
  probe (294.39s), leaving the tree 1.90s and 0 nodes instead of 11.64s and
  14 nodes -- and it was in those 14 nodes that the baseline's
  `transformNewIntegerFeasibleSolution` repair LP found the better point.
  The re-derived candidate itself is clean (residual 0, all violations 0).
  Instances where the probe owns the budget will trade like this whenever
  anything hands them an earlier incumbent; the lever is the probe's budget
  share (docs/compl_probe.md), not this path.

## Candidate-preferring weights (`BEERS_LAMBDA_CLEANUP_NONCAND_W`, 2026-10-20)

Uniform weights give every pair with a nonzero partner weight 1, whether or
not the node LP violates it.  The min-gap face is rarely a point: its
residual gap can sit on violated pairs (the branching candidates) or on
pairs the raw node LP already satisfies, at equal cost.  Which one the
solver returns is pivot history.  When all of it sits on satisfied pairs,
every candidate's cleaned dual is 0 and the product rank silently falls back
to the raw pick -- and on air04 raw branching needs 3-8k nodes against
~300 with the cleanup.

The warm Beers LP cleanup lane of the PR #49 node-LP engine (cost edits ->
primal phase 2 from the previous vertex) lands there far more often than the native perturbed dual simplex:
42-50% of air04 calls vs 28-34% native, 19% of ic97 calls vs 1.5%.  The
native solver did not pick better vertices by any per-call property the
2026-10-20 study of the air04 / ic97 node-count losers could find (mass, support, pick agreement); its random cost perturbation
simply avoided that fallback more often (native unperturbed: air04 1630
nodes).  Weighting the satisfied pairs 1.1 (default) removes the tie:
all-zero calls drop to 13-15% on air04 and 0.1-0.2% on ic97, in both arms.

Seeds 0-4, `-t 120` (ic97 `-t 600`), medians (nodes, B&B s):

| instance | native w=1 | Beers LP w=1 | Beers LP w=1.1 | native w=1.1 |
|---|---|---|---|---|
| air04-0.100000 | 391, 11.7 | 1065, 17.2 | 167, 3.9 | 203, 4.2 |
| air05-0.100000 | 671, 5.8 | 439, 4.8 | 207, 3.4 | 229, 3.3 |
| eilB101_0_100 | 586, 15.5 | 1018, 14.8 | 749, 11.9 | 886, 15.1 |
| ic97_potential_0_100 (solved / 5) | 3 | 2 | 4 | 4 |

Neutral within seed noise on enigma-0.5, 2AP05-1, general30-30-10-20-20-2,
xuLarge1000-1, OR5x250-0.25_2.dat-50 and ex9_0_100.  Rejected on the way:
lane perturbation variants of the PR #49 engine (the form of the cleanup-lane
study of the air05 / eilB101 pathology (2026-10-20) at all sizes, no
perturbation of zero-cost columns, dual method; the lane's own perturbation
and method switches were removed in the PR #49 review fixes), the min-mass
secondary objective (two of its variants, removed 2026-10-25), a native-like
(1+r_j)-weighted face objective and handing every engine optimum to the
native solver: air04 801-1270 median nodes, none near native.

### Bisect and review of the PR #53 bundle: the weight is a trade; 1.1 kept

A weight w on the satisfied pairs does more than order equal-gap optima: the
cleanup LP may return a point with up to (w - 1) more total gap if that moves
dual mass onto candidates.  At 1.1 that trade is large enough to change the
branching on pg5_34_50_50 (native node LPs, 24 row pairs, 600 column pairs):
cleaned points zero fewer pairs (960k vs 1060k over 100k nodes on seed 0),
the 100k-node dual bound falls from -12361 (w = 1) to -12388..-12400 on
seeds 0-2, and the 300 s gap is 1.05-1.13x that of w = 1 on all 8 seeds.  The
gain the weight was introduced for stays at 1.01:

| seed 0 | w = 1 | w = 1.001 | w = 1.01 | w = 1.03 | w = 1.1 (PR head) |
|---|---|---|---|---|---|
| pg5 dual bound at 100k nodes | -12361.2 | -12361.2 | -12363.7 | -12365.2 | -12399.4 |
| ic97_potential_0_100 B&B s / nodes | not solved in 300 s (175948 nodes) | 150.1 / 174506 | 63.5 / 76108 | 82.3 / 94072 | 98.8 / 110424 |

(Bundle of PR #53 with the PADM floor dropped, except the last column; node counts are deterministic, B&B seconds single runs.)

The PR #53 review (2026-11-10) re-measured the three settings seed-paired against the base (300 s,
B&B time or gap at the limit, 5-8 seeds):

| instance | w = 1 | w = 1.01 | w = 1.1 |
|---|---|---|---|
| air04-0.1 | 1.16 | 0.54 (5/5 better) | 0.55 |
| air05-0.1 | 1.11 | 0.65 (5/5 better) | 0.64 |
| pg5_34_50_50 (gap) | 1.00 | 1.01 (7/8 worse) | 1.10 (8/8 worse) |
| nursesched-sprint02 | 1.00 | 1.24 | 0.87 |
| ic97_potential | 0.96 | 0.75 | 0.58 |
| eilB101 | 1.09 | 1.24 | 1.24 |
| lseu-0.9 | 1.06 | 1.18 | 1.26 |

Weight 1 gives up the air gains the weight exists for; 1.01 keeps them but
gives back ic97 and sprint02; 1.1 buys those two at a 10 % pg5 gap on every
seed.  **The default stays 1.1** (owner decision 2026-11-10): it has the
campaign-scale measurement base (every engine campaign since 2026-10-20, the PR #53
lungo numbers), and pg5's gap is the one seed-robust cost, recorded in
`measured_negatives.md`.  Multi-seed tables:
the pin-node-lp reports on the PR #53 policy bisect and on the PR #53
review (2026-11-10).

## Per-call cost on small-LP trees (2026-10-25)

Report: pin-node-lp report on the lambda-cleanup lane on small-LP trees.
On the small-LP trees (cleanup LPs of 26-365 rows) a solved call costs
31-114 us, 60-90 % of it the warm engine solve; what the lane deduces is
the pick change (23-92 % of calls), with 0-1 gap-zero overlays and no
infeasibility prune per run.  The per-call update now works from the
incremental pair pass (weights, violated count, extraction, row sides),
bitwise; it matters on the dense-pair W3 instances (lane 0.76-0.78x on
sp97ar / sp98ic) and is noise on the tiny LPs.  A fresh worker's first
call is one cold solve from the slack basis (< 0.5 ms on these trees); on
the W1 instances no donor basis exists (the root overlay worker is
work-clamped and never optimal on co-100, and a restart changes the
structure).  Skipping the solve when one pair is violated
(an opt-in switch) changed trees through the warm-start
chain and was not seed-robust (lseu 0.91, enigma-0.5 1.10); removed in the
first pruning pass (2026-10-25).

## Vertex tie-break (2026-10-25; removed the same day)

Report: pin-node-lp report on cleanup-lane vertex determinism.
The knob and the dense lane factor were removed after the tree-neutral
tie-break study (next section); this section keeps what the cleanup-lane
vertex determinism study measured.

**What the rerank reads, and what is not unique.**  `run()` hands the
caller the status (unique: it decides the infeasibility prune), the
objective (unique), and the column values of the cleanup LP's optimum.
The pair branching reads those values at the candidates' dual columns
(product: argmax |primal| x cleaned dual, with the raw pick standing when
no cleaned dual exceeds feastol; veto: the cleaned-dual filter); the
gap-zero overlay reads all float columns, but only when every weighted
column is zero, so its acceptance does not depend on the point.  The
min-gap optimum is a face: on the cleanup-lane small-LP study's
seed-0 traces the dense lane factor
(on LPs of at most 200 rows) picks differently from the sparse one on
0-4.2 % of the calls (cap6000-0.9 782 of 18546, plusBCP 3.1 %, 2AP05
1.9 %), the native lane on 0-16 %, and never with a different min-gap
objective: the paths return other points of the same face (about a third
of the disagreements on enigma / lseu were pure rounding ties between
equal products).  Open loop that is 0.1-4 % of the calls; closed loop the
first disagreement moves the tree, so the dense factor alone kept only
30 / 60 node-capped trees.

**The tie-break.**  (1) Every cleanup column's weight is multiplied by
the fixed factor 1 + eps (1 + u_c) / 2, u_c in [0, 1) hashed from the
column index (eps, default 1e-3).  A generic linear functional has one
minimiser on the projection of the face onto the weighted coordinates,
and the candidates' dual columns are weighted columns, so the values the
rerank reads are a function of the LP alone.  (2) The rerank reads them
with a tolerance: a cleaned dual counts as positive above 1.618 feastol,
and the pick is the first candidate (pair order) whose score is within
tol x feastol x max |primal| of the best (tol, default 1.3).  The
system is feastol-widened, and two paths still end at points that differ
by up to ~feastol inside such a sliver (enigma-0.9: two equal candidates
at 2^-10 - 1e-9 and 2^-10 + 4e-9) -- below anything a cost perturbation
can resolve against the engine's dual tolerance.  Both cut-offs are
non-dyadic on purpose: the values cluster on dyadic multiples of feastol
and dyadic fractions, and a cut-off at 1, 1.5, 2 or 8 feastol (or a
dyadic rounding grid) splits equal true values by noise again (replay:
65 disagreements on 2AP05 at tol 2, 0 at 0.37 / 0.618 / 1.3 / 3.7).
eps 1e-4 is too small: a 0.01 move of one candidate's dual changed
the perturbed objective by 3e-9, which the engine accepts as optimal
(enigma-0.9 one seed in five diverged; 1e-3 and 1e-2: 25 / 25).

**Contract.**  Zero weights stay zero, so a gap-zero optimum is still
exactly gap zero and the overlay and prune contracts are unchanged; the
status of the system does not depend on costs, so the prune is
unchanged too.  The min-gap value is within a factor 1 + eps of the
unperturbed one (every weighted term is >= 0, every factor in
[1 + eps/2, 1 + eps)), and the candidate-preferring order of
`BEERS_LAMBDA_CLEANUP_NONCAND_W` (1 vs 1.1) is kept.  The rerank's
tolerance only reorders near-ties among the raw candidates; the
candidate set and the committed winner's fields are untouched.

**Agreement.**  Replay (10 traces, open loop): dense vs sparse 0
disagreements on every trace, Beers LP vs native lane 100 % on 9 traces and
19888 / 19894 on enigma-0.9 (without the knob 84-100 %); the shadow /
reuse perturbation variants (the shadow dual carried through the pivots,
and the perturbation reused for 32 solves) never moved a pick on these traces with or
without the tie-break -- their tree changes come from the node LPs, which
the lane cannot absorb.  Closed loop: knob off is bitwise the previous
code (24 / 24); dense vs sparse under the knob identical on 59 / 60
node-capped runs at eps 1e-4 and on every non-time-limited panel run at
1e-3 but one enigma-0.9 seed at the 300k-node cap (51 / 52); Beers LP vs
native lane 19 / 24 identical (5 / 24 without).  The lane costs 0-8 %
more iterations per call (the unique optimum has to be reached rather
than any vertex of the face), sp98ic 1.67x (a time-limited instance,
nodes at the limit unchanged).

**Search effect -- why it stays opt-in.**  Seed panel (12 instances x
5 seeds, 300 s; cap6000-0.9 / enigma-0.9 at 300k nodes): the knob changes
trees by itself, B&B 1.038 (nodes 1.036, 15 / 22 beyond 2 %): eilB101
0.821, OR30x100 0.977, 2AP05 0.978, but ic97 1.324 (nodes 1.38),
plusBCP 1.240, enigma-0.5 1.147, cap6000-0.9 / enigma-0.9 1.05 (other
trees to the same node cap, plus the lane's extra iterations).  With the knob the dense factor is the pure speed gain
the small-LP engine iteration round measured, same trees: B&B 0.975, 30 / 0 wins
(enigma-0.9 0.900, enigma-0.5 0.933, 2AP05 0.955, general30 0.956); against
knobs off the pair is 1.012.  The components split (5 losing / winning instances
x 5 seeds): weights alone 1.070 (ic97 1.31, eilB101 0.82), the tolerance rerank
alone 1.034 (enigma-0.5 1.13, plusBCP 1.13, ic97 0.99).  Which face point
the weights select is a lottery per instance -- two other hash salts give
ic97 0.957 / 1.016 and eilB101 0.900 / 1.079 -- but enigma-0.5 (1.09-1.24),
plusBCP (1.17-1.28) and lseu (1.05-1.19) lose under every salt and under
data-dependent factors (residual mass steered to large or to small
|primal| pairs: 1.141 / 1.006 on the same five), so on these small trees
the pivot-history point the warm lane returns is systematically a little
better than any fixed choice tried.  The vertex determinism study left it
opt-in; the tree-neutral tie-break study removed it.

## No tree-neutral tie-break (2026-10-25)

Report: pin-node-lp report on a tree-neutral tie-break for the λ-cleanup
lane's pick.

**Noise first.**  The vertex determinism study's 12 x 5 panel ratio 1.038 had a
bootstrap 95 % CI of [0.98, 1.10]; whether a tie-break is tree-neutral was
decided on five small-LP instances (2AP05-25, enigma-0.5, general30, lseu-0.9,
plusBCP; cleanup LPs of 26-75 rows) x seeds 0-19, paired with knobs off.

**Variants.**  (a) Preferring the parent's pick in the rerank is vacuous:
the parent branched on that pair, so it is never a candidate in the
child.  (b) Anchored factors: the hashed spread multiplied by K (4, 32)
on columns that were zero at this worker's previous cleaned point, so the
generic optimum prefers the previous support -- deterministic given the
history because the anchor reads only weighted coordinates (unique on the
face; reading all columns left 0.01-0.35 % replay disagreements) above
23.6 feastol (at 1.618 feastol a 2-feastol sliver residue flipped an
anchor on enigma-0.9).  (c) A smaller eps does not change which face point
is selected (the generic optimum is the same for every eps above the
engine tolerance), only its robustness; the vertex determinism study's 1e-4
divergence was such a
case.  (d) The rerank tolerance alone changes the pick on 0.1-4.2 % of the
calls (window first in pair order) but fixes almost none of the dense /
sparse disagreements, which are vertex choices (2AP05 160 -> 159, cap6000
782 -> 782 offline on the vertex determinism study's replay values).

**Agreement.**  (b) at K = 32: replay dense vs sparse 0 pick differences
on 10 / 10 traces; closed loop 59 / 60 node-capped trees at tolerance
1.3 (enigma-0.9 seed 1: a 2-feastol sliver on the best candidate, 4 vs
3.999998, moved a second candidate in and out of the window) and 20 / 20
enigma-0.9 + cap6000 x seeds 0-9 at 3.7.  Lane iterations +0.8-9.7 % on
the small LPs, sp98ic 1.17x (hash 1.67x).

**Tree effect (seeds 0-19, small-LP five).**  Nodes / B&B vs off:
hashed 1.054 / 1.040, anchored K4 1.053 / 1.039, K32 1.050 / 1.037 (with
the 23.6 cut-off 1.060 / 1.038), tolerance 3.7 1.083 / 1.052, 3.7 with
max-|primal| order in the window 1.069 / 1.040 -- every 95 % CI above 1.
The dense factor alone (no tie-break): nodes 1.017, B&B 0.979; anchored
K32 + dense 1.060 / 1.005.  The point the warm lane returns -- the vertex
reached from the previous call's basis -- is systematically a little
better on these trees than any generic choice, including one steered to
the previous point's support, so no tie-break is tree-neutral; the knob
and the dense lane factor (whose only path to a default was that
tie-break) were removed.

## The lane cap on warm solves (2026-10-31)

Superseded on 2026-11-22: the lane has no cap any more. The counts below
are now the points from which a warm lane solve runs exact weights, cold
solves run them from the start, and the lane finishes every such solve
itself ([beers_lp.md](beers_lp.md#43-cleanup-lane), cold and long solves).
The capped calls described here did not converge on the lane because of
its approximate weight update, not because of the LPs.

Report: pin-node-lp report on the λ-cleanup lane after its 1000-iteration cap.
The resident lane (Beers LP) hands a solve past its cap -- max(1000, 3 x the
EWMA of its Optimal iterations) -- to the native solver warm from its
basis, and the next call restarts the lane cold from the native basis.
On the medium-hard cleanup LPs (air05-0.5, cmflsp50) the calls past 1000
iterations are ordinary node-to-node re-solves (2000-2900 iterations)
whose cleaned duals change the pick on 97-98 % of them; the lane does
them at 0.4-0.5x the native cost per iteration.  Warm solves of the
lambda-cleanup LP now have the floor 5000 (cold starts and the face LP
keep 1000): seed panel air05-0.5 nodes 1.16 with the gap 8.27 -> 7.90 %,
cmflsp50 nodes 1.33, co-100's overlay incumbent kept on 5 / 5 seeds.

On the huge LPs (nursesched-medium, s250r10, supportcase6) every capped
call is a cold start whose native finish runs into the 10000-iteration
limit and is counted futile (the back-off of the cleanup-lane time-limit
study then skips calls);
nursesched spends ~67 s of 284 s B&B on 11 such calls.  Cutting them
short (counting a capped call futile, always or after one or two futile
calls in a row, or letting the lane run them alone) gains nodes there but
loses co-100's overlay incumbent on every seed tried: co-100's native
finishes succeed after cold starts the lane cannot finish in 10000
iterations, sometimes right after two or three futile ones, and no
per-call signal separated them.  Those calls stay as they are
([measured negatives](measured_negatives.md)).

## Lane bookkeeping outside the engine and the verdict (2026-10-31)

Report: pin-node-lp report on lane bookkeeping outside the engine and branch
selection.
Four bitwise changes, no knob.  On the KKT models with many row pairs
(sp98ic: 11405 pairs, row sums of ~2000 entries with ~66 nonzero terms)
the pair pass, the leaf verdict and the candidate loop were a third of
B&B; everywhere else they are 1-4 %.

- **Verdict** (`complementarityVerdict`, the count-free path of
  `complementarityFeasible`: the leaf test at every integral node point and
  the overlay check): a row pair whose |dual| is at most feastol is not
  violated whatever its activity, so its row sum is skipped.  The verdict
  is an OR over the pairs, so this changes nothing but the work.
- **Candidate flags**: the incremental pair pass keeps a byte per pair with
  the candidate loop's own test (`valid && !(violation <= feastol)`), and
  the loop skips the pairs it rules out instead of copying every pair value.
- **Anchored row-pair sums**: per summed row pair, a bit per entry whose
  clamped value is nonzero and the partial sum before every 64-entry block;
  a changed support restarts the sum at its block and adds only nonzero
  terms in row order.  A zero term adds +-0.0 to a sum that began at +0.0
  (which can never become -0.0), so it is the full sum bit for bit.
- **Paired compare passes**: the scan of the referenced columns (kept in
  ascending order) and the float-column bound compare walk runs of
  consecutive columns two at a time with SSE2 (MINPD / MAXPD pick the same
  operand as `std::min(v, up)` / `std::max(lo, m)` for every input); a pair
  with any difference goes through the scalar body, in order.

Shadow comparators (activity, verdict, candidate flags, scan marks, bound
edit list against the old code on copies) found 0 mismatches; a mutated
build was flagged.  Not built: the same anchoring for the cleanup rows'
fixed-entry shifts (`rowSides`, ceiling 1.25 % on sp98ic / sp97ar, < 1 %
elsewhere) and lazy extraction of the cleaned duals (< 1 %), see
[measured negatives](measured_negatives.md).

