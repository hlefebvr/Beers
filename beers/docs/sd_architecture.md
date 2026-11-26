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

## Why exactly one LP

The EF solve is the ONLY LP the machinery needs.  Corners — and any
point-anchored selection of α — are LP-free evaluations of the same
family.  Point-anchored selections (incumbent- or PADM-anchored α)
measured non-beneficial, and point tightness (Σ gap at the anchor) is
non-predictive of tree effect; **bound response is the only valid
selection criterion**, and the EF dual optimizes it by construction.
The closed-form vacuity gate (evaluate the family at the plain-LP
optimum) decides whether even that one LP is worth solving (vacuous on
252/434; see `sd_aggregation.md`).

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
vacuous / one-facet / EF outcome), corner rows and remap/probe/EF seconds.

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
