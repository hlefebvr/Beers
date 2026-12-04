# SD root machinery: architecture and why it is what it is

The design distilled to its load-bearing, measured facts.  Code:
`beers/mip/HighsSdRootAggregate.cpp/.h` (derivation + delivery), the
`finalizeRootModel()` phase, which `HighsMipSolver::run` invokes right
after it prints the presolve wall-clock line (moved out of the tail of
`HighsMipSolverData::runMipPresolve` on 2026-09-20 so the log reads
presolve -- with its total -- then extended formulation, and so the EF
solve is no longer charged to the presolve figure printed above it; the
restart rebuild and the presolve-only API path call it themselves), and the
`HighsSdTemplate` carrier in `highs/lp_data/HighsLp.h`.  Measurement
history and per-arm numbers live in `sd_aggregation.md`; the mechanism of
the retired model-resident z-block is in `internal/sd_lazy_modes.md` and the
`why the -R block hurts` record referenced there; the capacity-bound
sibling is `sd_capacity_bound.md`.  This file states WHY the architecture
has its current shape, not the sweep tables.

## What the SD content is

The strong-duality condition contributes a **family of valid rows**, not
one row: lin_sd with each product variable z_p replaced by a per-link
convex combination α over the McCormick overestimator facets
(OE1/OE2/C1/C2).  Every choice of α is valid.  The **corners** are the
simplex vertices of that combination — one pure facet family per link —
and are computable by box arithmetic alone.  The **extended formulation
(EF)** — KKT LP + one free zero-cost z_p per link + the facet rows + the
lin_sd row — is the family's exact separation model: its dual is the
**bound-optimal α**, equivalent to the limit of a cutting-plane loop over
the family (the Benders / EF-separation analogy).  Dual-aggregating the
EF's block rows yields the single aggregated row delivered at the root.

## Why delivery is permanent model rows, pre-root

Delivery channel is not a detail: **identical row content** delivered as
a pool cut instead of a permanent model row spans −47% to +10x nodes,
purely by channel × instance (measured).  The mechanism is **root-state
anchoring**: permanent rows exist upstream of every root-state snapshot
(firstlpsol, firstrootbasis, heuristic seeds), so everything downstream
is conditioned on the SD-bounded root.  It is NOT propagation: the
appended rows contribute 0–2 propagation deductions either way
(measured).  Hence the rows are appended at presolve-end, before runSetup
builds any row-indexed structure.

Restart presolve processes the appended SD rows with the original model
rows. The postsolve stack keeps their indices across restarts, and only
temporary LP cuts go back to the cut pool. Presolve may rescale an SD row
into `<=` form, change its right-hand side and coefficients as columns are
fixed or substituted, or remove it when it is redundant or merged with a
parallel row. SD rows support implied bounds like other model rows. For
continuous complementarity members, presolve applies the usual tightening
threshold and writes the bound directly to the column.

After a successful derivation, the one-shot latch stays set across restarts.
A restart retries a skipped derivation, so the first row delivery can happen
after restart presolve. Repeat derivation on changed restart models was
measured but not adopted; the results and the counterexamples are recorded
in [measured negatives](measured_negatives.md#re-deriving-sd-rows-at-mip-restarts-2026-11-23).

## Why derivation is post-presolve

Pre-presolve SD rows change the presolve trajectory itself, and net
negatively on interKP/OR — an intrinsic, coefficient-independent effect,
not a tuning issue (434-instance sweep: solved parity 347 = 347, but a
~5–6% geomean time tax).  Presolve is also already bilevel-aware
(LL-presolve duality fixing; C3's λ-FBBT, which now runs inside HPresolve
itself), so corner content fed into
presolve is largely redundant with what it derives itself.  Therefore:
presolve first, SD/EF finalization second (`finalizeRootModel()`), root
third.

## The order at the root

We derive all corner inequalities, add those, solve that LP, see if the
aggregated inequality could add something, and if yes, run the extended
formulation, add the aggregated row and re-solve the root.  No LP is ever
solved without the corner rows.

1. **Corners.** Box arithmetic on the presolved boxes tightened by one
   propagation of the presolved rows (see below), no LP.
2. **First root LP.** The presolved model with the corner rows.
3. **Test.** At its optimum x the family is evaluated in closed form
   (`sdGateMargin`): the block admits x iff
   base(x) + Σ_p min_k OE_pk(x) clears lin_sd's bound.  The block implies
   every corner, so the EF optimum is at least the first LP's optimum; if
   the block admits x the two are equal and the aggregated row cannot add
   anything beyond the corners.  The EF is then not solved.  The test
   reads one optimal vertex, so under dual degeneracy it can still send a
   block to the EF whose aggregated row turns out empty.
4. **EF, aggregated row, re-solve.** The EF is the presolved model
   (without the corners: implied by the block, they only steer the EF to a
   worse certificate) plus one free zero-cost z column per link and the
   block rows, solved cold with its own LP presolve.  Its row duals give
   the aggregated row, which is appended after the corners, and the root
   LP is re-solved warm across it: it starts from the first LP's basis
   with the new row basic, which stays dual feasible.

At `-j 2` and above the first LP, the only root LP solved from scratch,
and then the EF are each raced like the root LP
([root_lp_racing.md](root_lp_racing.md)), one race at a time.  A winning
lane's basis is re-solved warm on the EF's own object, so the aggregated
row comes from the duals of a simplex optimum; since a different optimal
basis gives different duals, the row can differ between runs at two or
more threads, as everything downstream of a race.

Without an aggregated row the root LP is the first LP itself and starts
from its basis, so that solve costs nothing.  Either way the root LP starts
from a valid basis: it skips the LP presolve, its dual simplex starts warm
(at `-j 2` and above, with the aggregated row appended, the root LP race
arms and its lanes start only if that warm solve outlives the grace), and
the first LP's iterations and work are counted as
the root LP's, the yardstick of the root heuristics' work budget.  The first LP's optimum is
also kept as a second root-heuristic seed, published where an appended
aggregated row moved the root vertex.

**Single surviving type.**  When every link keeps exactly one facet,
Fourier-Motzkin on the free z_p projects the EF onto one row:
base(v) + Σ_p (R_p − G_p(v)) ≥ lo.  With the same family on every link
that row is the family's corner, which is already appended, and the
aggregated row could only be a positive multiple of it: it is never
added, at any model size, and no LP runs in the block.  With different
families on the links no corner exists (a corner needs its family on
every link); the projection row is then built in closed form, appended
in the corner's place, and again no LP runs in the block.  It stands in
for the aggregated row, so with `bilevel_sd_root_ef=off` (corners only,
the literature preset) it is not built.

The EF solve is the ONLY LP that selects α.  Corners — and any
point-anchored selection of α — are LP-free evaluations of the same
family.  Point-anchored selections (incumbent- or PADM-anchored α)
measured non-beneficial, and point tightness (Σ gap at the anchor) is
non-predictive of tree effect; **bound response is the only valid
selection criterion**, and the EF dual optimizes it by construction.

## Where coverage is decided: at the root, after a constant fold

There is no build-time coverage gate any more (the presolve-ownership
rework, internal/presolve_ownership_brief.md).  The template is always installed
(unless sd_exact fired; there is no -R option), and coverage is decided in
`deriveSdBlockAndCorners` on the live presolved boxes intersected with the
stored ones -- the build-time gate saw only the looser stored boxes and could
only veto blocks the root might keep.  Before the gate, a link whose u box or
expr box is a single point c / e is LINEAR (c*expr or e*u) and is folded into
the base form (`foldConstantSdLinks`); the same fold already runs at template
install on the stored boxes.  This is not the forbidden term drop: the term
is moved exactly, not estimated away.  The root prints one default-view row,
`SD root block`, with the verdict (skipped: link N uncovered / linear /
one facet per link / no gain over the corners at the first LP optimum / EF
outcome), corner rows and, under `-V`, the remap, first-LP and EF seconds.

**The box the block is derived over.**  The live boxes are the presolved
model's bounds tightened by one propagation of its rows on a private domain
(`addSdRootAggregateModelRows`).  The MIP presolve gives a continuous column
with an infinite bound no capacity-threshold range
(`HighsDomain::boundRange`), so it leaves bounds underived that this
propagation, which uses the tree's range, derives at once; on interdiction
models these are the pair primals' upper bounds, the u corners of the
links.  The private domain holds the presolved model's bounds and runs its
rows, the complementarity rules and integer rounding, with no cut pool, no
conflict pool and no objective propagation: it adds no cutoff, cut or
conflict information (at a restart the presolved bounds already contain the
restart's cutoff-based reductions, as always).  Its bounds therefore hold
for every bilevel-feasible point, not for every point of the LP relaxation,
which is what the root rows need.  Only the derivation (fold, gate, corners,
block) reads them; the presolved model, the first LP and the global domain
keep their own bounds.  The corner rows change with the box in every mode,
including the literature preset, which keeps the corners and turns the
extended formulation off.  Measured (10 seeds, mip-lp):
interKP-400-100-1-8 needs 239 nodes on every seed against 1.7k-25k with the
presolved bounds alone (develop 1.76k).

PROTECTION POLICY (a cost decision, not a gate): HPresolve's mappability
veto and the extra root separation rounds are spent only on templates whose
STORED boxes already prove coverage (`sdTemplateCoveredOnStoredBoxes`,
printed as `protected` / `unprotected` on the SD template row).  An
unprotected template is still installed and still reaches the root whenever
presolve leaves it mappable (6 of the 45 formerly build-skipped espresso
templates got a root block).  Paying the protection unconditionally turned
atlanta-ip_0_100 and nursesched-sprint02_0_100 from Optimal to time limit at
-t 60.

## Aggregate vs corners

The aggregated row coincides with a corner only on **uniform per-link
data** (plusBCP), where every link's optimal α sits on the same vertex.
This is a data property, NOT a family/coverage property: on general20/30,
removing the EF row costs 20–25% nodes even though single-facet coverage
holds — the dual mixture there is not any corner.  So corners never
substitute for the EF row; they are the cheap pure-regime complements
appended alongside it.

## Open fronts

- **Post-append bound minting**: run OBBT/FBBT off the appended rows so
  their bound content reaches the domain explicitly (today they anchor
  the root LP but propagate almost nothing).
- **Node-level EF re-derivation** under local bounds: bound-response by
  construction (the EF is re-solved under the node's boxes); deliver as
  pool cuts, with the channel held fixed in any evaluation so the
  channel × instance effect above cannot masquerade as content effect.
  A node-level aggregate *row* carried in every node LP was measured dead
  on a ~1:1 density exchange
  ([internal/sd_row_sparsification.md](internal/sd_row_sparsification.md));
  delivery as pool cuts is what this front would change.

Both fronts are also on the extension list carried over from the former
`architecture_flow.html` (issue #106).
