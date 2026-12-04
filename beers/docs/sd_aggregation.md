# Replacing the static SD block by its dual-aggregated rows

The `-R` block (`lin_sd` + one FREE zero-cost `z_p` per link + 2·m_C
overestimator rows) is a net win on the curated set but harmful on 20 of the
270 instances where it builds, and a net drag outside the 59 it helps.
Mechanism, measured previously: `lin_sd` is one aggregated row over free
zero-cost columns, so the LP optimum is a face the simplex wanders, branching
scores become pivot noise, and an 80%-dense row rides in every node LP.

The aggregation extracts what the block PROVES into a handful of ordinary rows
over the original KKT columns; no `z` column reaches the MIP search.

## Root aggregation is the only -R semantics (the aggregation mode knob retired)

`-R` now means exactly one thing — **root aggregation**: nothing is built
into `model_` pre-presolve; `setup_sd_aggregate_root_template` installs the
mapped SD template as pure bookkeeping, and `HighsSdRootAggregate` rebuilds
the z-block in PRESOLVED space at the MIP root.  The order there
([sd_architecture.md](sd_architecture.md#the-order-at-the-root)): the
regime corners are derived and the first root LP is solved with them; at
its optimum a closed-form test decides whether the aggregated row could add
anything; only then is the extended formulation (EF) of the strong-duality
condition — a throwaway SIDE LP, never the solved model — solved once, cold
with its own LP presolve, and its dual-aggregated row appended.  Corners and
aggregated row are permanent model rows.  The original root-aggregation
certification (over three 434-instance sweeps: 347 solved vs
aggregate-and-drop's 346, leading on all metrics) predates this order.

The aggregation mode knob is retired: the historical modes were
`0` (the static z-block kept as model rows/columns — DELETED together with
the whole model-resident z machinery: `add_linearized_sd`, the OE row
builders, the product-triple stack), `1` ("aggregate-and-drop", the former
default — DELETED earlier, measurements preserved below) and `2` (root
aggregation, now the only path). Setting the env prints a one-line
retirement notice and changes nothing.

## The rows

Write the block as `base(v) + Σ_p z_p ≥ 0` with `z_p ≤ OE_{p,k}(v)` for each
facet `k` of link `p`. Substituting any valid upper estimate of `z_p` for
`z_p` weakens the row and keeps it valid, so **every per-link facet selection
gives a valid row**. The projection is the intersection of all `2^m` of them;
we ship a handful.

1. **Dual-optimal row.** Solve the LP relaxation once with the block in
   place. Each `z_p` is free and zero-cost, so LP dual feasibility prices it
   out exactly — `y0 = Σ_k μ_pk` *per link* — the `z` terms of the dual
   aggregate cancel identically, and what remains is
   `base(v) + Σ_p Σ_k α_pk·g_pk(v) ≥ 0` with `α_pk = μ_pk/y0` convex per link.
   It reproduces the block's root LP bound EXACTLY.
2. **Regime corners**, `base(v) + Σ_p OE_f,p(v) ≥ 0`, one per facet family
   `f` (first/second McCormick, and the two complementarity-substituted C1/C2).
   Pure box arithmetic, no LP. A family is used only when EVERY link has a
   facet of it — one missing link leaves that `z` unbounded above and the row
   vacuous (the coverage-gate rule).

The corners do NOT depend on the duals, so they are emitted even when the
aggregation is vacuous (no block row carries a dual). That case was 137 of
the 270 in the mode-1 sweep, and emitting them there was worth 2AP going
1.55 → 0.94.

### The block-coverage gate accepts ANY covering family per link

Distinct from the per-corner "one family covers all links" rule above: whether
the block is installed AT ALL is decided per link, and a link is covered when
ANY of the four families gives it a facet. Classic OE1/OE2 need a finite `C_p x`
box; the compl-substituted C1/C2 (always carried by the template) need a
finite `D_p y` box instead. The gate used to demand a classic OE1/OE2 of every
link, so it discarded the whole block whenever a link's `C_p x` box was open but
its `D_p y` box closed — even though the template already carries and the
builder already emits C1/C2 for exactly that link. `BEERS_SD_GATE_MIX` (default
on) accepts C1/C2 coverage; `=0` restores the classic-only gate. The fix lives
on both sides so they agree term for term — the build-time
`first_uncovered_sd_link` and the presolved-space gate in
`deriveSdBlockAndCorners` — so every accepted link really gets an emitted facet
and no term is silently dropped. It is inert on the curated 434 (without a
lambda range the newly-acceptable links have free duals, which C1/C2 decline
too); it bites only where a link has an open `C_p x` box, a closed `D_p y` box
and a finite lambda corner. The coverage census was taken with a gate-screen
diagnostic since removed; `beers/check/instances/synthetic/synth_gatemix`
is a worked one-link case.

## Why the corners are needed, and why these

Ablating the block's facet families on interKP, where it wins biggest:

| interKP-500-100-3-1 | time | nodes | root LP |
|---|---|---|---|
| full block | 4.08 | 178 | 2769.87 |
| first McCormick only (the deleted `-F` flag) | 300 (TL) | 253013 | **0** |
| no complementarity overestimators | 4.13 | 178 | 2769.87 |

The families do DIFFERENT jobs. **OE2 carries the root level** — drop it and
the root LP falls to 0. It needs a finite `λ_ub`, which is why the block pays
on interKP/OR/KNP/interdiction/weish and not on general/2AP/xu/normalClique/
plusBCP, where zero second overestimators are built. **OE1 carries the
collapse**: with `λ_lo = 0` it reads `z_p ≤ Cix_max·λ_p`, so branching `λ_p` to
0 forces `z_p ≤ 0` and the bound rises.

The block holds both per link and the LP takes the min, so it **switches regime
per link for free** as branching drives each `λ` down. A single aggregated row
freezes one combination, chosen at the root where OE2 binds, and can never
reach the OE1 regime — which is exactly why it holds the root bound and still
explodes in the tree (identical root LP, 47 nodes against 129851). The pure
corners supply both regimes as standing rows.

## Knobs

- `bilevel_sd_root_corners=off` — dual-optimal row only (no regime corners).
- `bilevel_sd_root_block=off` — skip the whole presolve-end derivation.
  (It no longer means "deliver as pooled cuts": there is no cut path any
  more.)
- The cold root start — retired 2026-08.  Since the root order of
  [sd_architecture.md](sd_architecture.md#the-order-at-the-root) the root LP
  starts from the first root LP's basis; an appended aggregated row enters
  basic and the root is a warm re-solve across it.
- The root-gate arm and its unprotected-cut variant — **DELETED
  2026-09**, together with `addSdRootAggregateCuts`.  The root-gate arm
  deferred the vacuity gate to the root LP and delivered the aggregate as
  a protected pool cut; it measured 1.65-3x tree inflation on interKP/OR
  against the permanent-model-row default (the same model-row-vs-pool-cut
  channel effect the corner rows show at 1.8-2.3x), so it never had a path
  to becoming the default.  The cut-pool "protected cut" machinery that
  existed only to serve it (`HighsCutPool::setProtected`/`isProtected`, the
  aging exemptions in `HighsCutPool::performAging` /
  `HighsLpRelaxation::performAging` / `removeObsoleteRows`, and the
  force-selection pre-loop in `HighsCutPool::separate`) was removed with it.
  See `beers/mip/HighsSdRootAggregate.cpp`.
- The root-block LP deliberately has NO time cap: it is solved cold,
  with its own LP presolve, on the presolved model, where the mode-1 budget
  pathology (below) does not arise.

## Historical: mode 1, "aggregate-and-drop" (DELETED, was the default)

(All mode numbers below are historical values of the aggregation mode knob;
the knob itself is retired.)

Mode 1 built the full block into `model_` pre-presolve, solved a full-model
EF LP copy, dual-aggregated the block rows, and deleted the block
again (`aggregate_and_drop_sd_block` + `drop_sd_block`). Its measured record,
kept as the baseline the current default was certified against:

**Full curated set, 434 instances, `-t 300`, `-j 1`, `--jobs 3`**
(`sdagg-C-434` vs `greedy-unify-300`):

| | solved | geo | sgm10 |
|---|---|---|---|
| static `-R` block (default before mode 1; DELETED) | 343 | 1.000 | 1.000 |
| mode 1 (aggregate-and-drop) | **346** | **0.952** | **0.977** |

**0 objective disagreements over 434.** Three gains, no losses, all previously
timing out: `OR5x250-0.50_9` 300 → 2.3 s, `OR10x100-0.50_1` 300 → 1.8 s,
`OR10x500-0.50_6` 300 → 5.2 s.

Confined to where the block builds, verified rather than assumed:

| population | n | geo | solved |
|---|---|---|---|
| block builds (the 270) | 270 | **0.922** | 241 → **244** |
| gate-skipped / SD-exact | 164 | 1.003 | 102 → 102 |

Of the 164, every instance that finishes is **node-identical** to the baseline
(132/132); the 32 that differ are all at the 300 s wall clock, i.e. the known
timeout jitter.

By label on the 270: harmful (20) **0.25**, helpful (59) **1.17**, neutral
(191) **0.97**. Per family vs the block: OR 0.22, general 0.74, KNP 0.80,
neos 1.13, miplib-dm 1.20, interKP 1.35, 2AP 0.94.

Mode 1 carried two knobs that died with it: an EF LP time cap (default 0.01
of the time limit; median cost 0.015 s but exceeding 5 s on 15 of the 270,
where the block was simply kept) and a switch to solve the EF LP without
presolve.

Mode 1 also carried the **contiguity wart**: the block was built into
`model_` and then deleted (`drop_sd_block`), whose correctness rested on its
rows and columns being contiguous at the end of the model. Deleting the mode
resolved the wart; mode 2 never touches `model_`.

Mode 2 superseded mode 1 with content parity of the derived rows proven
(post-presolve derivation) and 347 vs 346 solved over three 434-instance
sweeps.

## Measured and rejected

Each of these was implemented, swept over the 270, and removed (all against
the mode-1 pipeline; the arguments carry over to mode 2 unchanged).

- **Corners without the dual-optimal row** (no LP at all): 241 solved, geo
  1.081. Loses 3 solves and 14% geomean, concentrated in the helpful bucket
  (2.03 vs 1.52). Box arithmetic reproduces the regime extremes but not the
  LP-optimal mixture supporting the root optimum.
- **Root SD separation instead of the EF-LP row**: 241 / 1.057, helpful 1.61.
  The separator IS the argmin proxy of the dual aggregation, but derived at a
  weaker point. It fires only where estimators exist (zero SD cuts on 105 of
  181 sampled, max 18) and does not converge to the block's bound. The three
  instances it loses — `mine-90-10_50_50`, `n3div36_0_100`,
  `reblock115_50_50` — are solved by the EF row at 1–19 nodes and time out
  without it.
- **Root SD separation ON TOP of the EF row**: 244 / 0.968, all the damage in
  the neutral bucket (0.97 → 1.04). Bound-neutral churn.
- **Corners added to the EF model too**: 244 / 0.935. They are implied by the
  block already there, so they cannot change its optimal value — only which
  optimal basis the simplex reaches. Steering it toward the regimes yields a
  measurably WORSE certificate than leaving the simplex alone.
- **Partial aggregation** (keep the top-K links in extended form, aggregate the
  rest): NOT an interpolation. Geomean 0.94 at K=0, 1.11 at 10%, 1.45 at 50%,
  with a non-monotone per-instance K-curve and a catastrophic middle
  (`OR30x250-0.50_7`: 2.9 s at 25 kept links, 221.9 s at 125, 34.0 s with all
  250). A kept link brings back its free `z` and its degeneracy; a frozen link
  permanently loses the collapse. Half and half pays both.
- **Staircase rows** (order links by root `λ`, top `j` take OE2, step `j`):
  flat on five probes at ~1300 extra nonzeros per row.
- **Keeping the block AND adding the row**: the row is then redundant, so it
  can only pin the (x, y, λ) part. Real where the `z` face destroyed the
  branching signal (`OR30x250-0.50_7` 34.0 → 1.9 s) and pure dense-row cost
  elsewhere: geomean 1.15, both OR timeouts unrecovered.
- **z box bounds**: fixes the tree where free columns were the problem
  (xuLarge1000-6 894 → 29 nodes) but per-node cost rises and the wall clock
  moves only 1.7x. Row density, not the free columns, is the residual.
- **Per-link hole filling** for incomplete facet families: fires on nothing.
  Families are all-or-nothing per instance, not partial.
- **Predictors for when to keep the block**: `lin_sd` density, family name,
  block size relative to the model, root-bound lift, and a lambda-dive probe
  (fix the largest link lambdas to 0 — a real branching child — and compare
  what block and row then prove) ALL fail to separate. On the 54 non-vacuous
  instances above 0.5 s the dive's win bucket straddles the entire loss bucket,
  and every threshold in the discriminating range costs solved instances.

## Template mapping under presolve: the residual disabled classes (closed)

The mode-2 template maps through MIP presolve via the affine primal map;
any link support with non-affine recovery used to disable the WHOLE
template (fail-closed).  After the duplicate-pair proportional rewrite and
the degenerate-linear keep, 5 of 434 remained disabled.  Instrumented
(every `DISABLED` line now names the form, the mechanism and the first
offending original column) and closed on branch `sd-template-soundness`:

- **exp-1-500-5-5_50_50** — `multi-column-u-recovery`: lambda recovers as
  an affine form over several presolved columns.  Closed by the link
  u-form vectors (`u_form_index`/`u_form_value`, aggregate_root consumers
  only; the projected-cuts separator stays single-column and is never
  armed for these templates).
- **neos-5052403-cygnet_0_100 / _50_50, neos-787933_50_50, mas76_0_100** —
  `dup-chained-merge`: a merged duplicate-column slot re-merged, poisoning
  the captured merged-variable recovery that the pairwise rewrite
  substitutes.  No pairwise identity rescues a chain, so these merges are
  now VETOED at the presolve site (`sdTemplateVetoesMerge`), along with
  form-non-proportional pairs and multiplier merges that violate the
  link-merge closing condition `C_q == s*C_p` — exactly the merges the
  rescue paths cannot undo.  Skipping a reduction is always sound.
- Two links whose u_cols merged as a proportional duplicate pair now merge
  into ONE link on `zeta = lambda_p + s*lambda_q` when `C_q == s*C_p`
  (checked; identity, no preimage selection); compl candidates merge only
  under the additional checked `b_q == s*b_p`, `D_q == s*D_p` and are
  dropped otherwise (candidate-dropping is sound, term-dropping is not).
- **ForcingColumn protection was NOT implemented**: the instrumented
  measurement showed ForcingColumn as the binding poison on NONE of the 5
  (4x dup-chained-merge, 1x multi-column-u).  If a future instance
  reports `forcing-column` / `dup-then-forcing-column`, the planned fix
  is to skip the ForcingColumn reduction on template-support columns.

All 5 now map USABLE; the no-regression set (interKP-500-100-3-1,
OR5x250-0.50_9.dat-50, 2AP05-1, lseu-0.900000, neos-1109824_50_50,
sorrell3_0_100, xuLarge900-9) reproduces its objectives exactly.  Known
conservative edge: cross-restart chains are not tracked by the veto; they
fail CLOSED with the `dup-chained-merge` instrument.

### Zero-link templates are templates too (delivery guard)

`setup_sd_aggregate_root_template` emits one link per lower-level row that
contains a leader variable, so a model whose lower level has NO coupling row
installs a template with a full base form and **zero links** at build time.
That is a legitimate carrier, not a broken one: `lin_sd` is then the purely
linear row `base(v) >= -base_const` from the outset — the same delivered
object the all-links-vanished-under-presolve case produces, reached without
presolve having to remove anything.

Three guards keyed on `links` being non-empty rather than on the template
being live, and together they let such a template reach the root delivery
UNMAPPED, i.e. still carrying ORIGINAL KKT column indices:

- the `remapSdTemplate()` call gate in `runMipPresolve`,
- the mapped-path branch inside `remapSdTemplate()`, and
- `SdTemplateRemapper::publish`, which writes the mapped result back.

All three now test liveness (`base_index` non-empty / `aggregate_root`), so a
base-only template maps like any other.  The hazard this closes is not the
visible one: an out-of-range stale index merely makes `addRow` fail, but a
stale index that is still IN RANGE (presolve removed few enough columns)
passes `addRow`'s range-only validation and silently attaches the base
coefficients to unrelated presolved columns — a permanent invalid model row,
i.e. a wrong optimum or a false Infeasible with no error anywhere.  The
delivery sites therefore also check `addRow`'s return, validate indices
against `presolvedModel.num_col_` first, and set `sd_root_agg_rows_done` /
register with the postsolve stack / log a successful append only once a row
has actually landed.  The block/corner path needed the same treatment for a
second reason: `nnew` is what `appendRowsToModel` is told, and it used to
count append *attempts*, so a rejected `addRow` would desynchronise
`origRowIndex` for every subsequent row.

Regression: `beers/check/TestSdRootAggDelivery.cpp` on `synth_nolink`,
which asserts `rows(append on) == rows(append off) + rows claimed`.  No
curated instance installs a zero-link template, so this is behaviour-neutral
on the test set.
