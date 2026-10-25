# Deferred delivery of a certified objective floor

Status: implemented in source89b03d637; all198 bilevel tests and116 ordinary
HiGHS test cases pass. An actual fifteen-resource diagnostic confirms one
pooled/delivered row after119 baseline pooled cuts. The full-five-case
plain/early/late300-second comparison is mixed: late gains speed on `_7`
but loses the `_5` solve. No blanket activation is justified; see the
[complete table](../results/or15_deferred/per-instance-table.md).
This changes the delivery time of an existing certified scalar bound; it is
not a new mathematical cutting-plane principle or a novelty claim.

## Hypothesis and controlled comparison

An early objective floor changes presolve, SD aggregation and the root LP
vertices from which ordinary complementarity cuts and heuristics run. A
stronger initial bound can therefore lead to a less useful cut collection.
The observed mixed higher-resource results motivate testing this explanation,
but do not establish its cause.

Compute the same repaired scalar lower bound `L` during preparation, then
compare its existing early row with delivery after ordinary root processing.
The late arm registers a proof value, not an early row or an early MIP bound.
It preserves the baseline model until the designated insertion point. Keep
other experimental cut producers off in this first comparison; an early
value-CGLP row using the cached floor would defeat the isolation. Candidate
injection, branching, node selection and heuristic policies remain unchanged.

Do not assume identical pre-insertion trajectories. Preparation consumes the
user deadline and may affect wall-budget-limited heuristics even when their
models and policies are identical. Record SD rows, pooled cuts, root points
and heuristic candidate signatures before insertion and compare them. Both
delivery arms must charge preparation and delivery work to the user deadline
and record the same bound/witness signature.

## First implementation contract

Use a new default-off experimental delivery gate. Restrict the first version
to linear minimization, a genuine global objective lower certificate, and
`user_objective_scale=user_bound_scale=0`. Refuse unsupported cases instead
of inferring conversions. The existing packing floor remains valid for
MIP-LP because its continuous leader domain enlarges the integer domain;
no continuous-leader feasible upper bound is needed for this scalar cut.

Register the bound in the full objective units of the original `Highs`
model, including its offset. Retain an exact snapshot of its objective costs,
offset, sense and column count, and refuse a stale registration if that
original objective changes before consumption. Row additions may proceed;
an objective rewrite must not silently inherit a proof in different units.

The certificate producer can use raw original follower profit `p'y`, while
the constructed model may have rewritten its objective. Verify their
agreement or compensate their difference over finite original global boxes:
if `f_raw-f_model <= Delta_upper`, then the model floor is the downward
enclosure of `L_raw-Delta_upper`. If the required enclosure is not finite,
refuse registration. On the intended OR path the original objective and
zero offset should agree directly.

Store immutable, index-free scalar metadata on the original model, together
with its registration guard and provenance. It should not trigger MIP or
bilevel routing by itself and must clear with the model. Read it from
`orig_model_` rather than relying on a presolved copy: the original metadata
survives column substitutions and restart rebuilding without an index remap.

## Delivery point and solver integration

The first version should consume the metadata in
`HighsMipSolverData::evaluateRootNode`, immediately after the existing
`kExternalMipSolutionQueryOriginEvaluateRootNode4` query, which publishes
`HighsMipHeuristicCallPoint::kRootDone`, and before `removeFixedIndices` and
root node-queue creation. This is after the main separation loop, the root
heuristics pass and heuristic-triggered additional root separation rounds.
Earlier normal exits, an already solved root or an exhausted deadline leave
the deferred feature unused.

`HighsMipHeuristicHook` currently returns candidate solutions, not cuts.
Mutating the outer `Highs` model through callback input would not update the
active presolved relaxation or cut-pool bookkeeping. Do not use that as an
injection mechanism and do not install a competing heuristic hook.

At the insertion point, construct one global floor row, register it in the
global pool, append that registered cut to the active LP, then call ordinary
`evaluateRootLp`. Handle its normal infeasible, solved, interrupted and limit
outcomes. Do not restart the ordinary root separation loop or change branching
rules. Existing propagation and reduced-cost logic reached by the ordinary
LP evaluation may naturally react to the added row.

## Objective mapping and numeric safety

The current presolved minimization objective represents

```
f_model = current_offset + c_reduced' * x_reduced.
```

`HighsLpRelaxation::loadModel` deliberately sets the LP relaxation's offset
to zero. Consequently the new row is

```
c_reduced' * x_reduced >= down(L_model - current_offset).
```

Use the current MIP model's unscaled reduced costs and its current offset.
Fixed-column elimination and restart presolve can change that offset. Do not
subtract only the initial offset, map original profit columns with
`getOrigColIndex` alone, or apply an internal simplex cost scale. The LP
interface handles its backend's internal scaling. Current costs plus offset
alone are insufficient: presolve can explicitly zero tiny transformed costs,
and large signed variable bounds can amplify the lost contribution.

The prepared implementation therefore verifies a restricted original-objective
recovery and bounds its loss before constructing this row. Only original
nonzero-cost columns that survive as untransformed identities or recover as
forced `FixedCol` constants are accepted. Chosen, poisoned, scaled, merged or
substituted recovery refuses delivery. This avoids trusting rounded or
dropped coefficients in a general composed affine recovery map. Even an
apparently simple composed substitution is outside the first-version contract.

Let `f_recovered` be the original full objective reconstructed under these
restricted identities and constants, and `f_current` the current reduced
full objective. Independently enclose

```
f_recovered - f_current <= objective_transfer_loss
```

over the complete current global boxes, with upper rounding on the fixed
constant accumulation and signed residual products. Exactly equal recovered
and current coefficients have exactly zero residual and are skipped, avoiding
a spurious interval around zero on an unbounded variable. A needed infinite
extreme refuses delivery. The delivered current-cost RHS starts at

```
down(L_model - objective_transfer_loss - current_offset),
```

before the separate retained-row tiny-coefficient compensation below. The
loss and refusal reason are logged explicitly. No HPresolve rule, cost-dropping
policy or baseline presolve behavior changes.

The reduced costs can be signed and can involve transformed variables. A
tiny coefficient dropped from a `>=` row needs compensation

```
rhs -= max_{v in [global_lower_j, global_upper_j]} coefficient_j * v.
```

Use outward arithmetic and the full current global reduced-variable boxes.
Original `[0,1]` compensation is insufficient after substitutions. If the
needed extreme is infinite, refuse delivery rather than silently drop the
coefficient. Retained coefficients must survive the backend's small-matrix
threshold. A finite negative RHS is legitimate after offset subtraction.
An all-zero cost vector should be treated as a dominated constant bound or
an inconsistent registration, not used to fabricate an infeasible empty row.

Call the pool's explicit `HighsCutSense::kGe` interface with the positive
objective row. `HighsCutPool::addCut` negates coefficients and RHS in place to
store a `<=` row; do not negate twice. Avoid unrelated clique extraction for
this continuous objective cut.

Future support for user scaling requires an explicit transformation. In this
fork `userScaleLp` leaves the objective offset `o` unchanged, while the full
scaled objective is

```
o + 2^(user_bound_scale + user_objective_scale) * (f - o).
```

Thus its floor scales around `o`, not simply as `K*L`. Use actually applied
scaling and outward arithmetic; option values alone are not sufficient.
The initial implementation should refuse these settings and maximization.

## Cut-pool lifecycle and restarts

Pool acceptance is not LP delivery. Ordinary pool selection uses efficacy,
density and parallelism tests and can decline the floor. A small
`HighsCutPool` helper should select exactly one registered cut into a
`HighsCutSet`, with the same age, reference-count and propagation bookkeeping
as ordinary selection. This avoids a fresh full pool-separation pass that
could inject additional baseline rows. `HighsLpRelaxation::addCuts` can then
append the row while retaining the existing root LP rows.

Duplicate rejection, inactive rows, deleted slots and failed appends must
not be counted as delivery. A remembered pool index requires a matching slot
generation, not an assumption that the slot still contains this floor.
Retain ordinary global-pool synchronization and row aging; do not promise
that every baseline cut remains in every later LP. Subsequent aging changes
strength, not the validity of the bound or cut.

Restarts export active LP cuts into model rows and register them with the
postsolve stack. Retain that existing machinery. Do not append directly to
`presolvedModel` mid-root, which would require rebuilding row-indexed domain
state. Read the immutable original scalar after each presolve epoch and
derive any needed replacement from the new costs and offset. Attempt at most
one delivery per epoch and avoid duplicate work when the floor already
survived as a model row or is dominated at the current root. A lost or aged
row can be reconsidered safely; a stale presolved coefficient vector cannot.

Root insertion occurs before tree workers need the new global cut. A later
extension to delivery at deeper nodes would need the existing synchronized
global-pool communication rules; an arbitrary worker must not mutate the
global pool while other workers are using it.

## Concrete implementation surface

- `highs/lp_data/HighsLp.h`, `highs/Highs.h` and
  `highs/lp_data/Highs.cpp`: scalar registration, objective snapshot and clear
  contract, all opt-in.
- The existing bilevel floor producer, or a small preparation wrapper:
  choose early row versus deferred registration without changing the bound
  computation or witness. KKT may retain the same certified lower cache.
- `highs/mip/HighsMipSolverData.{h,cpp}`: guarded late consumer, LP evaluation,
  status handling and per-epoch tracking.
- `highs/mip/HighsCutPool.{h,cpp}`: bounded one-cut selection and ordinary
  lifecycle bookkeeping, without changing existing selection paths.
- Focused tests, build registration and option documentation.

This is a moderate, localized core extension. Objective conversion, pool
lifecycle and restart handling are the main work. A generic callback for
arbitrary original-coordinate cuts would be substantially broader.

## Tests and evidence needed

- Gate off is a no-op; preparation failure or an unsupported objective/scale
  refuses safely without model, pair, type or policy changes.
- A fixed positive-cost column changes the presolve offset. The delayed row
  still represents the known original floor and preserves the known optimum.
- Nonzero initial offsets, permutations, signed reduced costs and supported
  substitutions map correctly, or trigger a documented conservative refusal.
- Tiny coefficients use finite global-box compensation; an infinite required
  extreme refuses delivery. No compensation assumes reduced variables are
  unit bounded.
- Global pool registration and actual LP append are counted separately.
  Duplicate, aging, slot reuse, restart and time-limit paths maintain their
  ordinary row/reference bookkeeping.
- The root LP is re-evaluated after insertion and node queue bounds remain
  coherent. The same unconditional scalar proof also preserves a MIP-LP
  optimum when that mode is included in the supported contract.
- On a deterministic small instance, compare pre-insertion fingerprints of
  SD rows, pooled/active root cuts, root point and heuristic candidates against
  baseline, then verify exactly one floor delivery and the correct optimum.
- Paired native timings must include all preparation and re-solve costs.
  A useful bound or retained cut fingerprint alone is not a runtime result.

Log the certified bound and witness signature, original and reduced offsets,
objective-transfer loss, compensated RHS, epoch/stage, pool versus LP delivery, baseline cut counts and
fingerprints, root objective before/after, solve status, delivery/re-solve time
and remaining user wall allowance.

The prepared global-pool bypass is scoped to this proved floor: ordinary
parallel-row deduplication ignores RHS and can otherwise reject a stronger
floor because a weaker parallel cut is already in use. It adds a separate
slot without changing or deleting the older cut; default deduplication stays
unchanged. A feature-scoped LP recovery deadline also bounds the legacy IPM
iteration-limit rescue requests during the extra root solve, with restoration
afterward. Ordinary recovery behavior outside this feature is unchanged.

A later name-free activation rule could prefer early delivery only when a
certified lower and genuinely guarded feasible upper already close the user's
requested objective gap, and otherwise try late delivery. That is a proposed
policy requiring timing evidence; no default change is authorized by this
design note.
