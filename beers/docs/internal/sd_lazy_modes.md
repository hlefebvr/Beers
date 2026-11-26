# Sd lazy modes

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

> **STATUS 2026-09: `HighsSdProjectedCuts` -- the separator every section
> below attributed to `HighsSdProjectedCuts.cpp` -- has been DELETED,
> along with every environment variable that switched or tuned it (the
> separator itself, its dynamism threshold, dry-out, provisional root cuts,
> the overestimator variant, the column and pair channels, OBBT push and
> local OBBT, the background refinement and its refinement latch, and the
> compl-substituted candidates).  It was armed
> only under `-X` (a non-`aggregate_root` template), never under the `-R`
> default.  Everything below is a historical record of a mechanism that
> no longer exists; the SD template itself and the `-R` root aggregation
> (`HighsSdRootAggregate`, docs/sd_aggregation.md) are unaffected.**
>
> **STATUS 2026-09 (second pass): the PRODUCERS are gone too.**
> `KktReformulation::setup_lazy_sd_projected` (all modes) and
> `add_root_sd_cuts_kelley` (mode 2) are deleted, with them the lazy-SD
> mode switch and its root-cut, box-bound, sweep and statistics variables,
> the `-X` / `--no-initial-vis` CLI flag and `solver.h`'s mode dispatch.  Inertness was MEASURED before removal, not
> assumed: temporary entry counters showed zero entries into
> `setup_lazy_sd_projected`, `add_root_sd_cuts_kelley`,
> `setup_separation_model`, `optimize_over` and the `SdExprBoundRefiner`
> constructor on nine default runs (2AP05-1/-13, general20-20-10-20-20-4,
> general20-30-20-20-20-8, general30-30-30-20-20-9, tree-50_1-5-5_007,
> tree-80_2-2-2_002, rndgraph-25_3-3-3_001, rndgraph-50_1-3-3_002) AND
> across the whole 207-test ctest suite.  `-X` was NOT a no-op -- it
> disabled the `-R` block, costing 2AP05-13 779->388 nodes,
> general20-20-10-20-20-4 498->595 and general20-30-20-20-20-8 2912->3058
> at identical objectives -- but it separated nothing: even under `-X`,
> `optimize_over` was never entered -- but by TWO independent default-off
> gates, not one: its four call sites on the lazy path were gated by the
> lazy-SD sweep switch (default off), and only the four in
> `prepare_sd_corners` / `first_oes_cix_plus_pass` by the `-R` box-bound
> switch (default ON).  The one thing `-X` still built was an
> `SdExprBoundRefiner` whose methods only `add_root_sd_cuts_kelley` ever
> called.  The sections below that name `setup_lazy_sd_projected`,
> `add_root_sd_cuts_kelley` or the mode catalog are therefore records of
> deleted code; the `-R` sections (the compl-substituted overestimators,
> the coverage gate, the box-bound decision) still describe live
> behaviour.**

# Staged: lazy-SD modes (from source comments)

## -R vs bilevel_sd_exact_row interaction (from solver.h, solve())

The SD root aggregation (formerly -R / add_initial_vis; the option is
deleted and the block unconditional) is skipped when bilevel_sd_exact_row fired: the SD block (in its
historical static-z form, add_linearized_sd -- deleted 2026-09) was
found (empirically, the same way as the lazy-SD interaction) to produce a
wrong "Infeasible" verdict on a real inter-fire instance with a known true
optimum when combined with the exact SD row + dropped complementarity. The
exact row already supersedes what -R would add.

## Compl-substituted overestimators in -R: rationale (from solver.h, solve())

The complementarity-substituted overestimators (default ON since
383a4f08c; always on since 2026-11-19, when the switch was removed) are
overestimators of the SAME z_p. Estimators of one term, not a rival partition,
so they stack with the classic first/second overestimators rather than needing
their own lin_sd row. The identical substitution in the LAZY separator stays
gated on an open soundness question (see add_compl_oes_to).

The violation-only variant (deleted) added only the facets that cut the root
LP point (Kelley loop on a plain-LP side copy), which is the direct answer to
what made the static form lose: there, all 2*m_C
facets ride in every node LP and the measurements said they are dominated at
the points actually visited.

## Lazy SD default-on decision (HISTORICAL -- lazy branch deleted 2026-09)

Lazy SD is ON BY DEFAULT (user decision 2026-07-16, ahead of the
full-collection sweep): the mapped template + gap-triggered refinement +
dry-out combination is transformative on SD-bound-critical families (clique:
unsolvable -> node-0 seconds), at-or-near default elsewhere, with the known
worst case capped by the dry-out (xuLarge +26%, sweep to tune).

Skipped entirely when bilevel_sd_exact_row fired (problem_.sd_exact_mode()): the exact
persistent SD row it added already provides the same guarantee for binary
leaves, so the lazy separator is redundant -- and empirically, running BOTH
together produced a wrong (too high) "proven optimal" bound on a real
inter-fire instance (verified against the independently-established true
optimum), most likely from the two mechanisms tightening the same h_v/p dual
columns via different, interacting bound-setting paths. Root-caused only as
far as "don't combine them"; not worth chasing further since bilevel_sd_exact_row's
own row makes it unneeded.

## Lazy-SD mode catalog and history (HISTORICAL -- all modes deleted 2026-09)

Lazy-SD variants (measured 2026-07-15 per family). The DEFAULT (=1, =4, any
other nonzero) is the mapped template: the original column-list template is
pushed through the affine postsolve map after every presolve round -- in-tree
separation with presolve ON, no carrier rows, no fill-in; at-or-near
best-known on every measured family. A/B modes:

- =2 root-Kelley: SD cuts derived pre-presolve as model rows, presolve ON, no
  in-tree re-derivation.
- =3 row-carried template: protected free carrier rows (cause presolve
  fill-in, xuLarge 2.7x -- superseded by mapped).
- =5 (removed) built the SAME column-list template as the default but skipped
  the postsolve remap, so it forced presolve+restarts off for the whole solve.
  It was the baseline the remap was measured against, never a configuration
  worth shipping, and it is gone; =5 now falls through to the mapped default.
- =6 (removed 2026-09) z-persistent scaffold: DELETED together with the whole
  model-resident z machinery (setup_lazy_sd, the product-triple stack,
  HighsProductMcCormickCuts); =6 now falls through to the mapped default.
  Its measured verdict is kept below as history.

A root gate ("skip SD if root-slack") was considered and REJECTED: hp1/K5030
are root-slack under presolve yet won via 30/37 in-tree node cuts; if
slack-instance overhead ever matters, add a dry-out counter (stop separating
after N calls with the TRUE bilinear gap non-violated), not a root gate.

## Mode 6 (z-persistent scaffold) post-mortem (HISTORICAL -- code deleted 2026-09)

Everything this section names -- setup_lazy_sd, lin_sd + z_p columns,
registered product links and their propagation, HighsProductMcCormickCuts,
remapProductTriples, propagateProductTriples -- was deleted from the tree;
the verdict below is why nothing of value was lost.

=6 z-persistent scaffold: the lin_sd row + z_p columns + registered product
links, with NO static overestimator rows -- HighsProductMcCormickCuts
separates the violated McCormick facets on demand. The motivation was that
this is per-link stronger than the z-free modes, which pick only the single
pointwise-tightest estimator per link, fold it into ONE aggregate row, and
discard it next round: here both facets of every violated link would enter the
pool and accumulate.

MEASURED DEAD (2026-08-03, 13 instances x 4 dynamism thresholds, lp-lp, TL
120, -j 1). Objectives always matched the default arm, so it is sound -- and
uniformly worthless. Two independent reasons, either one fatal:

(a) It cannot survive presolve. remapProductTriples admits only a PURE
RENAMING of z_col/u_col/every expression column, because a triple asserts the
nonlinear identity z = u*(a'x) and no affine rewrite preserves that. The z_p
are free continuous columns sitting in one row, so presolve substitutes them
away immediately: measured 0/857 triples surviving on normalClique50-70-3, at
every restart generation. Both consumers (propagation and the separator) then
refuse for the whole solve, so mode 6 adds 857 columns plus a vacuous row and
gets nothing back -- dual bound pinned at 0 where the default closes the
instance at node 0.

(b) Even with presolve off, where the links do survive and facets do get
emitted (41 on that instance), the bound still does not move. lin_sd is
base + sum_p z_p >= 0 with every z_p free ABOVE, so it is vacuous until EVERY
link carries a finite upper facet; short of that the LP simply reallocates the
needed slack into whichever z_p still has a loose envelope, and no individual
McCormick facet reads as violated. Raising the per-call cut limit from 10 to
5000 changed nothing (still 41 facets) -- it is not a separation-throughput
problem. Covering all m_C links up front is exactly what -R already does.

So the product-cut dynamism threshold could not be gated on measurement
here: with presolve on, zero facets are emitted at 1e4, 1e5, 1e6 and 1e8
alike, so the threshold is unobservable. Its 1e5 default was justified only
by the -R + product-propagation hang it was tuned on. Kept as a labelled
negative result.

## Root intersection cuts default-off with lazy SD (HISTORICAL -- the lazy-SD root-cut switch deleted 2026-09)

Root intersection cuts synergize with SD in principle, but they also fill the
pool and dominate the runtime on this family -- they were kept OFF by default
under lazy SD so the SD separator was measured in isolation.
# Staged from source comments: SD projected (z-free lazy) separation

## Provisional-root acceptance: why (from HighsSdProjectedCuts.cpp, separateLpSolution)

Root SD cuts are optimality cuts whose worth shows in the BOUND -- a
violated cut that fails to lift the root LP objective is bound-neutral
vertex churn.  Measured: ONE such cut inflates the tree ~4x on assignment
interdiction.  Hence provisional root cuts (default on): the round loop
resolves the LP between calls, so the cuts recorded last call are judged --
lifted -> accepted; not lifted -> RETRACTED from pool and LP before any tree
is built, and a strike is recorded.  Two strikes latch root SD separation
off for the solve.  Purely bound-response-driven; instances where the cuts
bite (clique: root gap closed by the first cut) accept immediately and never
strike.

## Strikes also stop node separation (from HighsSdProjectedCuts.cpp, separateLpSolution)

A root retraction strike is direct evidence that the SD inequality is
bound-neutral on the instance; node re-derivations churn subtrees the same
way.  Measured: 9 dry-out-capped node cuts cost ~10s extra on 2AP05-17.
Instances whose node cuts pay (hp1/K5030) are root-SLACK -- no root cut is
ever derived there, so they cannot strike.

## Node separation default history (from HighsSdProjectedCuts.cpp, node_ok)

Two design generations, both once recorded at this site: originally
node-level re-derivation was considered churn (the z-free relaxation
violates the SD inequality almost everywhere, so a cut is separated every
node) and the default was root-only pooling with the pool re-selecting/aging.
Node separation was then found to be wanted: with fixed root bounds the cut
is not re-violated at children, but as redcost fixing tightens u and node
domains tighten x, the re-derived (stronger) cut can cut the node point.
Current state: the separator is ROOT-ONLY again, and its node switch is
gone.  A node re-derivation is only valid in its subtree, and its only
delivery -- HighsLpRelaxation's node-local cut rows -- was removed (measured
free: 351 = 351 solved on 434 instances, 0 objective disagreements).  Node
separation was thin anyway: 9 node cuts on one of four probed -X instances.
The provisional-strike and dry-out mechanisms still guard the root cuts.

## Dry-out limit (from HighsSdProjectedCuts.cpp, dryout_limit)

SD cuts are optimality cuts against the DUAL bound; if the bound has not
improved over the last 12 added cuts (the dry-out default), the
remaining gap is not SD-linearizable at the points being visited (xuLarge:
needs branching; rndgraph: structural) and further separation is churn --
stop for the rest of the solve.  Any bound improvement re-arms the counter,
so productive phases (clique root, hp1/K5030 node cuts) are unaffected.

## Overestimator vs underestimator variant (from HighsSdProjectedCuts.cpp, `over`)

The root-bound measurement (BOBILib clique/normalClique40-70-1, lp-lp)
decided the variant's default: the OVERestimator variant matches
static -R and closes the root gap with a single cut, while the
underestimator LHS satisfies base + sum UE <= base + sum u*(Cx) <= 0 at
EVERY relaxation point by weak duality, so that cut can never be violated
(measured: 118/118 separation calls "already-satisfied", bound frozen).
The underestimator variant is provably inert for this base form and was
kept for A/B only.

## Refinement latch: two-threshold design and measurements (from HighsSdProjectedCuts.cpp, refine latch + refine loop + background prefetch)

The latch fires only once BOTH a wall-TIME floor (default 1000 ms) AND a
non-firing-LP-COUNT ceiling (default 16 LPs) have been passed without a
win.  The
two dimensions cover different regimes:

- the time floor protects CHEAP refinement -- interdiction does 64 OBBT LPs
  but in 0.06s, never reaching the floor, so its (win-less but
  bound-tightening) refinement runs in full;
- the count ceiling caps EXPENSIVE refinement -- xuLarge's 66ms LPs hit 16
  at ~1s and stop, instead of grinding the full batch (the 13s bug);
- ANDing them also gives an "OBBT valuable but LPs hard" instance a fair
  shot: the count floor guarantees >= max_lps LPs even when each is slow,
  where a pure time cap would cut it at ~5.  (No time/count rule can tell
  expensive-useful from expensive-useless at 0 wins; this bounds the damage
  while giving cheap/moderate cases full runway.)

Either threshold set to 0 disables the latch; it resets on a win or a dual
bound gain.  The latch is checked LIVE inside the refine loop (not just per
call): a census with the latch off (the max-lps-to-win stat) shows that
where refinement pays it wins on its FIRST LP after a reset (bmilplib/milp:
max-lps-to-win 0), so a winner never approaches the budget, while a futile
instance (xuLarge: 0 wins ever) is stopped mid-batch once the wall budget is
burned.  Charging by time rather than LP count is what stops xuLarge's 66ms
LPs fast while leaving interdiction's 0.3ms LPs -- whose bound tightening
pays even at 0 wins -- to run freely.

The background prefetch respects the latch too: the background worker solves
the SAME OBBT models under the refiner's mutex, so a futile prefetch batch
(up to bg_max LPs seeded on the very call that trips the latch) contends
with foreground separation and dominates its wall -- that, not the
foreground LP count, was the residual xuLarge cost.  A winning call is
already violated and never prefetches, so gating on the latch costs
productive instances nothing.

## Assembly must reuse the evaluation's candidate enumeration (from HighsSdProjectedCuts.cpp, phase 3)

An earlier hand-written OE1 assembly had the w/u coefficients swapped.  It
never fired at the root -- OE1 needs a finite u upper bound -- but would
have assembled an invalid node cut once redcost fixing bounded a lambda.
Hence phase 3 re-derives the chosen candidate through the SAME enumeration
used for evaluation (chooseCand), so value and assembly cannot drift.
# Staged from kkt_reformulation.h -> sd_lazy_modes.md

## One z per link that enters lin_sd (HISTORICAL -- add_linearized_sd_to deleted 2026-09)

A row with an empty C_i contributes no bilinear term, so its z would appear in no row at all: presolve strips it, but only after it has been built, shipped and remapped, and with presolve off it simply stays. Measured on air04-0.100000: 823 z columns created for the 39 that matter. z_index_of_link_ replaces the old implicit "first_aux + p" identity mapping.

## Lazy-SD scaffold design (HISTORICAL -- setup_lazy_sd deleted 2026-09)

Lazy-SD mode 6 (also auto-SD probe mode 3) installed the lin_sd row + z columns + product links but NO static McCormick overestimator rows -- the HighsProductMcCormickCuts separator adds only the violated facets, with the box taken live from the domain, so they sharpen as redcost fixing tightens lambda and node domains tighten x. This is the "one generic scaffold, cuts added along the way only when they cut" design; contrast add_linearized_sd + add_initial_*_overestimators, which freezes 2*m_C dense rows into every node LP.

## Bound-mode default: box bounds (HISTORICAL -- setup_lazy_sd_projected deleted 2026-09)

Measured 2026-07-15 on BOBILib clique: box bounds give IDENTICAL cuts to the full upfront LP sweep at zero install cost, so the sweep is no longer the default. The default is box bounds at install (0 LPs) plus the dynamic refiner, which requests warm-started bound LPs only when the true bilinear SD gap is violated but the box-bound cut is still slack.

## Carrier-row mode cost (HISTORICAL -- setup_lazy_sd_projected deleted 2026-09)

In row-carried mode (sd_mode=3) presolve protects the carrier rows (rowComplMember, unconditional), rewrites them under column substitutions, remaps their indices and tracks their constant shifts. Cost: presolve fill-in -- every column substitution splices its expression into every carrier row containing it; measured 2.7x on xuLarge1000-1.

## Root-Kelley motivation (HISTORICAL -- add_root_sd_cuts_kelley deleted 2026-09)

Measured 2026-07-15, xuLarge1000-1 lp-lp: the template mode's entire regression vs default (95 s / 95 nodes -> 141 s / 214 nodes with the separator OFF) is its presolve+restarts-off requirement; the cuts themselves cost ~6 s. Adding the cuts as ordinary original-space model rows keeps presolve/restarts fully on (rows are first-class citizens of presolve). This is the paper's cut-and-branch done in the bilevel layer. What the mode gives up is node-level re-derivation; the follow-up for that is the compositional seeded-cut transform through the postsolve stack (push an original-space cut row through the affine substitutions instead of seeded_cuts_'s conservative drop).

## -R box-bound motivation (HISTORICAL -- switch deleted 2026-09, box bounds are now unconditional)

On normalClique60-90-1 the OBBT sweep is 6.56 s of a 7.21 s -R run while the tree itself takes 0.65 s -- the sweep, not the block, is what makes -R look expensive. The box bounds are only ever LOOSER than OBBT's (interval arithmetic cannot see the LL constraints, notably a leader cardinality budget), so every facet built from them stays valid; the open question the switch answered was whether they are as TIGHT, which shows up as the node count.

## SD block coverage gate measurement (HISTORICAL -- first_uncovered_sd_link deleted; coverage is now decided only at the root, sd_architecture.md)

Measured before the gate existed: -R builds ZERO overestimators on 48 of 434 curated instances yet still paid for the block on all of them (columns, rows, and a perturbed search) -- partial coverage is worth exactly as much as no coverage because a single uncovered z_p makes the whole lin_sd row vacuous.

## Compl-substituted overestimators: why C1 pays, default-on evidence (HISTORICAL as row builders -- add_compl_oes_to deleted 2026-09; the compl-substituted FORMS live on in the root-aggregation template, always on since 2026-11-19)

Why this is worth it on exactly the families -R helps: C1 needs only a lambda LOWER bound, and lambda >= 0 always supplies one. With ulo = 0 it collapses to z_i <= (b_i - vlo)*lambda_i -- a facet available where the classic OE1 is NOT, since that one needs a finite lambda UPPER bound and the max-lambda LP returns +inf on clique, xuLarge and general20 alike (measured: 0 second overestimators on every one). Its coefficient b_i - vlo is a row-derived bound on max C_i x, which can be far tighter than the box bound Cix_plus the classic facet uses.

The classic and compl facets estimate the SAME term z_i (unlike the column/pair SLICINGS, which partition lambda'Cx differently and would each need their own lin_sd row), so adding both is monotone -- the LP takes the binding one.

DEFAULT ON since 383a4f08c (2026-08-08: 434-instance sweep, box+compl +3 solved over plain box, reproduced across four independent sweeps). NB the SAME substitution in the lazy separator (its compl-substituted candidates) stayed gated off: candidate c1 there cut off the known optimum on miblp_20_20_50_0110_15_5 (-245.5 vs -285.8 true), suspected mismatch between the assumed lambda_i*s_i = 0 and the pair/dual semantics of that row-pair reformulation. The static facets went through the full sweep with no objective mismatch, which is the evidence the default rests on; the lazy-candidate root cause stays open.

## Dominance merge measurement (HISTORICAL -- add_compl_oes_to deleted 2026-09)

Presolve does not remove the dominated C1 rows: the rows are not proportional, so parallel/duplicate-row detection does not match them, and z has no a-priori upper bound, so activity-based redundancy cannot prove either one redundant -- the implication needs the sign of lambda. Measured: on xuLarge500-1 (lambda_ub infinite, so A2 and C1 are the only facets) adding the 200 dominated C1 rows still moved the search, 83 -> 87 nodes.

## Violation-only compl facets: design + harness-kill incident (HISTORICAL -- add_compl_oes_lazy deleted 2026-09; the switch that later only dropped the compl forms from the root-aggregation template was removed 2026-11-19)

The static form measured slightly negative on some sweeps: facets dominated by the classic ones at the points actually visited sit in every node LP earning nothing; the violation-only variant pays only for the ones that bite (root Kelley loop). Why a ROOT loop rather than in-tree separation: rows added to model_ before the MIP are ordinary model rows and nothing has to survive a presolve remap; in-tree separation would need per-link metadata to stay index-stable, which is exactly what kills the product-triple path (remapProductTriples admits only a pure renaming and drops 100% of links; see the lazy-SD mode 6 notes above).

The time budget is load-bearing, not defensive: the loop runs BEFORE the MIP and is outside the -t accounting entirely, so without a cap it is pure additional wall clock. Measured on the curated sweep before the cap existed: 20 runs were hard-killed by the harness against 3 for plain -R box, and on 17 of those -R box finished normally -- the loop had eaten the slack on its own. It also made the arm look BETTER on timeouts (73 vs 90) purely because killed runs never got to report one.
# SD lazy modes — narratives moved from highs/mip (staging)

## SD-cut dry-out measurements (from HighsMipSolverData.h, sd_dryout members)

Cut yield without bound progress is churn -- measured: xuLarge 44 root
cuts / 1409 refine LPs to a frozen bound; rndgraph 578 node cuts, bound 0.0.
When the cuts-since-gain counter passes the limit the SD separator disables
itself for the rest of the solve.

## Refinement latch rationale (from HighsMipSolverData.h, sd_refine members)

The cut-dryout keys on cuts ADDED since a bound gain, so on families that
add zero cuts (xuLarge: the true bilinear gap is violated but no McCormick
box tightening can flip a slack cut -- needs branching) it never trips, and
phase-2 OBBT refinement burns its full LP budget every separation round to
no effect (measured: xuLarge800-2 root separation 11.3s / 115 refine LPs /
0 wins).

The latch's time floor budgets refinement by WALL TIME, not
LP count: a refine LP is ~66ms on xuLarge's 1600-col KKT relaxation but
~0.3ms on interdiction55-10 (166 cols), and an LP-count cap that stops
xuLarge fast also starves interdiction, whose cheap refinement tightens OBBT
bounds that strengthen its node cuts (measured: latching it cost 2633->3995
nodes at 0 wins). A time budget self-scales -- 1s buys ~15 futile xuLarge
LPs (fixes the 13s) but thousands of interdiction LPs (never cuts its useful
refinement).

## Provisional root SD cuts: the retraction rationale (from HighsMipSolverData.h, sd_pending members)

No objective lift after the round loop re-solved the LP means the cuts were
bound-neutral vertex churn -- measured on a single root cut to inflate the
tree ~4x on assignment interdiction. Retraction is purely
bound-response-driven: no instance or family knowledge. Pending entries
carry the pool rhs recorded at add time because pool slots can be aged out
and reused between record and verdict (5x performAging after root eval,
OBBT pushes at nodes), so an index alone may point at an unrelated cut by
verdict time -- retract only when the rhs still matches.
