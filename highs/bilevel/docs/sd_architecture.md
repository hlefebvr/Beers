# SD root machinery: architecture and why it is what it is

The design distilled to its load-bearing, measured facts.  Code:
`highs/mip/HighsSdRootAggregate.cpp/.h` (derivation + delivery), the
`finalizeRootModel()` phase, which `HighsMipSolver::run` invokes right
after it prints the presolve wall-clock line (moved out of the tail of
`HighsMipSolverData::runMipPresolve` on 2026-09-20 so the log reads
presolve -- with its total -- then extended formulation, and so the EF
solve is no longer charged to the presolve figure printed above it; the
restart rebuild and the presolve-only API path call it themselves), and the
`HighsSdTemplate` carrier in `highs/lp_data/HighsLp.h`.  Measurement
history and per-arm numbers live in `sd_aggregation.md`; the mechanism of
the retired model-resident z-block is in `sd_lazy_modes.md` and the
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

## Why derivation is post-presolve

Pre-presolve SD rows change the presolve trajectory itself, and net
negatively on interKP/OR — an intrinsic, coefficient-independent effect,
not a tuning issue (434-instance sweep: solved parity 347 = 347, but a
~5–6% geomean time tax).  Presolve is also already bilevel-aware
(LL-presolve duality fixing, C3 λ-FBBT), so corner content fed into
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
