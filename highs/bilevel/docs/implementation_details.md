# Implementation details

## Two kinds of complementarity pair

Lower-level KKT complementarity comes in two forms, handled differently:

- **Column pairs** `(col, λ)` — `HighsLp::complementarity_pairs_`. Used for
  **variable-bound** complementarities `y_j ⊥ λ_lb_j` (and upper bounds). The
  primal side is a *column*: either the lower-level variable itself when its
  bound is 0 (Tier 1 drop-in, no slack), or an explicit slack column when the
  bound is nonzero. Branching fixes a **column** to a bound: child A sets the
  primal column to its bound (`UB→0` for the `lb==0` case), child B sets `λ→0`.
  A variable bound is a *bound*, not a matrix row, so this is the natural and
  cheapest handling — column-pair branching remains essential (on bmilplib, 460
  of 644 pairs are column pairs).

- **Row pairs** `(row, λ)` — `HighsLp::complementarity_row_pairs_`. Used for
  **constraint** complementarities `λ_i ⊥ (b_i − C_i x − D_i y)`, with no slack
  column (Tier 2+3). The primal side is a *row*; branching fixes a **row** bound
  (see below).

The complementarity feasibility test compares magnitudes per part —
`min(|part_a|, |part_b|) > feastol` means violated — not the product
`part_a·part_b`, which is scale-sensitive (a tiny residual times a large dual, or
LP-tolerance sign noise, would otherwise trip it). Branch selection scores by the
product (max-product rule, default); pseudocost scoring exists for column pairs
only.

### Complementarity tolerance

There is no dedicated complementarity tolerance: `feastol` above is
`mip_feasibility_tolerance`, the same value that gates column bounds, row
activities and integrality (and that sets the node LPs' primal feasibility
tolerance, `HighsLpRelaxation.cpp`).  This is deliberate (issue #1).  Each part
of a pair is a bound or row residual — `|λ|` is λ's distance to its bound 0,
`|r|` the primal column's distance to its reference bound or the row's distance
to its rhs — so `min(|r|, |λ|) <= feastol` is exactly the row/bound feasibility
test of the disjunction `r = 0 ∨ λ = 0`, in the same units as every other
constraint.  A separate knob would only matter for loosening complementarity
while keeping rows strict, which no instance has needed.

The tolerance is absolute (issue #38, owner's decision: no scale-aware
`tau_eff`).  In the ORIGINAL space the residual part is therefore judged in
the rounded form of the stock bound test, `!(v < b - tol) && !(v > b + tol)`
(`complResidualWithinTol` / `complPairViolation` in `mip/HighsMipSolver.h`),
not as `fabs(b - v) <= tol`: where `ulp(b) > tol` (`|b| ~ 1e10`), `b - tol`
rounds to `b - 1 ulp`, so the residual form would reject a 1-ulp miss that
the row-bound test on the same row accepts.  `solutionFeasible` (row and
column pairs), `verifyComplementarityInOriginalSpace` and
`originalSpaceViolatedPairs` all use that form, and all three read row
activities from `calculateRowValuesQuad`, so the incumbent gate and the final
check cannot disagree on a point.  The presolved-space measures
(`complementarityPairValue`, the separation gates) keep the residual form:
they steer the search and never decide the reported status.

The one measure (up to the original-space rounding form above) is used at
every gate: incumbent acceptance
(`complementarityFeasible`, `HighsMipSolver::solutionFeasible`), leaf test and
branch eligibility (`HighsSearch`, so a pair rejected at a leaf is always a
branching candidate), domain-level "pair resolved" tests (`col_upper[λ] <=
feastol`, primal side pinned within `feastol` of its reference bound), and the
final original-space check (`verifyComplementarityInOriginalSpace`, which
decides `kSolveError` for an accepted incumbent, or for a stored point under a
status that claims a solution; a limit stop that never accepted a point keeps
its status and its rejected candidate is withheld from the caller).  The
product `r·λ` is only a branching **score**; it never decides feasibility.  The separation gate (`hasViolatedComplementarityPair`)
is the one variant: it asks whether *both* signed parts exceed `feastol`, which
is a cut-trigger heuristic, not an acceptance test.

## Row-active complementarity branching (Tier 2+3)

Constraint complementarities `λ_i ⊥ (b_i − C_i x − D_i y)` are modelled *without* a
slack column: the lower-level inequality row is kept as `C_i x + D_i y ≤ b_i` and
the pair is registered as a **row pair** `(row_i, λ_i)`
(`HighsLp::complementarity_row_pairs_`). Branching is:

- **primal-tight child** — force the row active by tightening its node-local
  bound to equality (`row_lower_[i] = row_upper_[i] = b_i`), a *row* bound change
  (`HighsDomainChange::isRow`), propagated and backtracked like a column bound;
- **dual child** — fix `λ_i = 0` (a normal column bound change).

The row residual is computed from the column solution and the row-wise matrix
(`getSolution().row_value` is not reliably populated in the node-LP context).

## Correctness guards for row-active branching

Several HiGHS routines were written assuming complementarity branching is a
**column-bound fix** (`s_k = 0` or `λ_k = 0`). Row-active branching instead
tightens a *row* bound, which those routines cannot represent, so their derived
cuts/conflicts become invalid. Two guards are required; a third turned out to be
unnecessary. Each was verified empirically (bmilplib_110_10/260_9/410_8/460_9,
presolve off):

1. **Complementarity intersection cuts** —
   `HighsComplementarityCuts::separateLpSolution` returns early when
   `complementarity_row_pairs_` is non-empty. The Balas intersection-cut
   derivation (see `intersection_cuts.md`, §3) assumes every branch restriction
   on the path is a column-bound fix; its validity/lifting argument (§3.1–3.3)
   does not model a row forced to equality. With row-active branches present the
   derived cut is not valid on the optimum's subtree and removes it.
   *Necessary:* removing the guard (or `-N`) reproduces a wrong, too-high bound
   (e.g. bmilplib_460_9 → −176.743 instead of −176.861733).
   **STALE — the "future work" below is DONE.** `c40319618` ("cuts: rework
   Balas intersection cuts for row-based complementarity pairs") made the
   separator row-aware and also fixed swapped ray-step signs for nonbasic
   rows. This entry is kept for the history; do not re-do it.
   *Former future work:* make the cut derivation row-aware instead of skipping.

2. **Infeasibility conflict analysis** — both `HighsDomain::conflictAnalysis`
   overloads return early when `hasRowChangeOnStack()`. (Note the THIRD entry
   point, `conflictAnalyzeReconvergence`, has no such guard — only its
   pairs/row_pairs early return keeps row literals out, and relaxing that
   would index `increaseConflictScoreUp` with a row index.) Conflicts are resolved
   over column-bound branching literals; a row-active literal cannot be
   represented, so the conflict is invalid.
   *Necessary:* disabling both guards prunes the whole tree — every instance
   reports INFEASIBLE.
   *Attribution correction:* that "every instance INFEASIBLE" result was **not**
   caused by row literals in the conflict machinery. Its cause was globally
   storing dual proofs built from node-locally pinned row bounds (item 3 of
   the `0ae763f49` writeup), which `rowBoundsLocallyModified` now
   prevents. This conflict-analysis gate is a redundant second belt.
   *And the real blocker for row-pair conflict work is elsewhere.* Measured
   2026-08: `HighsLpRelaxation::rowBoundsLocallyModified` refuses to **build**
   a dual proof at all once any complementarity row is node-locally pinned,
   and on row-pair models that is nearly always true — 97–99.999% of proof
   attempts refused (interdiction40-7 394/394; interdiction55-3 105907/105910;
   general20-20-10-20-20-2 394/395). So lifting *this* gate for row pairs
   yields **zero** clauses: there is no proof left to explain. Reworking
   `ConflictSet`'s column-indexed literals would build a road to a bridge that
   is out. Two follow-ups were measured and rejected: tightening the refusal
   to fire only when a pinned row carries nonzero Farkas weight (~100% of
   objective-bound refusals genuinely do, since a pinned row is binding by
   construction), and turning the refused proofs into node-local cuts
   (implemented and swept over 164 instances: geomean node ratio 1.0013 and
   1.0234, i.e. neutral — a subtree cut living 5–10 nodes cannot repay its LP
   row).

3. **Bound-exceeding conflict** (`HighsSearch::addBoundExceedingConflict`) —
   *no guard needed.* Its dual proof is built against the **global** domain
   (`computeDualProof(mipsolver.mipdata_->domain, …)`), so the resulting cut is
   globally valid regardless of node-local row tightenings.
   *Verified:* results stay correct without a guard here.

(HISTORICAL. At the time this was written the local-cut wiring was intact:
non-root complementarity cuts used `addLocalCut`, removed on backtrack via
`removeLocalCutsAfter`, and the issue was the cut's *validity assumption*,
not its scope. `addLocalCut` / `removeLocalCutsAfter` were DELETED 2026-09 —
HiGHS has no local-cut concept and that store bypassed five cut-pool
services — so node complementarity cuts now reach the tree only as their
globally valid shifted-apex companions.)

## Presolve of row pairs

Row-based complementarity pairs register absolute row indices, which presolve
would invalidate by renumbering/removing rows. Two pieces make presolve safe
(the row analogue of the existing column machinery):

- **Protection.** `HPresolve` marks each complementarity row (`rowComplMember`,
  with its dual in `rowComplDual`) and its λ-column (`colComplMember`), and skips
  them in the rules that would remove/transform them while the pair is still
  live: singleton-row collapse in `rowPresolve`, free-column substitution (as
  pivot row), forcing rows, and substitution-opportunity seeding. Bound
  tightening is still allowed.
- **Redundant rows.** A complementarity row that provably cannot bind (implied
  max activity strictly below its `≤` bound, or min above its `≥` bound) has
  residual `> 0` everywhere, so `complementarityBoundTighten` fixes `λ_i = 0`.
  Once the dual is fixed, `rowPresolve` is allowed to remove the row as
  redundant and the remap drops the pair — the correct reduction. A row that is
  redundant but can still bind (max activity equal to the bound) is *not*
  removed: the dual stays free and the row is kept for branching.
- **Remap.** `HighsMipSolverData::remapComplementarityPairs` remaps row pairs
  from original to presolved indices (`getOrigRowsIndex` for the row,
  `getOrigColsIndex` for λ), keeping only pairs where both survive.

With this, the default (presolve-on) path is correct. On the bmilplib instances
presolve still removes no rows, because none of the complementarity rows are
provably non-binding (they can all bind) and the λ-containing stationarity rows
are protected; column reductions still apply. Recovering more row shrink would
require aggregating the protected rows/duals, which conflicts with keeping them
branchable — a trade-off inherent to the row-active approach.
