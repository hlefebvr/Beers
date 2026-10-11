# Packing structure in complementarity branching

The KKT backend reuses the exact structural detector of
[`packing_price_search.md`](packing_price_search.md). It recognizes

```
min { max { p'y : Fy<=b, 0<=y<=1-x } : Lx<=d, 0<=x<=1 }
```

with positive profits and capacities, nonnegative packing coefficients,
unit item bounds and matching leader/follower objectives. Detection uses
the unpresolved instance and never instance names. The price-bound argument
also holds when leader integrality is preserved in `mip-lp`.

## Price bounds

At a KKT point, strong duality gives

```
p'y = b'pi + (1-x)'q + ub'mu_upper - lb'mu_lower.
```

On the original unit boxes every term on the right is nonnegative. The
item caps imply `y<=1`, so each resource price satisfies
`pi_i <= sum(p)/b_i`. This holds for every KKT dual, including
noncanonical dual solutions. The implementation rounds each positive sum
and division upward, applies the initial bounds before the SD template
is built, and registers them with the existing lambda-bound oracle.

The producer checks the actual dual boxes after bilevel presolve. It
refuses support if a resource or item-cap multiplier can be negative,
if a follower lower-bound term can be nonzero, or if another dual-objective
term can be negative. This matters when presolve creates equality rows
or tightens follower lower bounds.

A certified global incumbent `U` gives the tighter bound `pi_i<=U/b_i`
on the objective sublevel that can improve or tie it. These adaptive
cuts preserve an optimum; they are cutoff conditional rather than valid
at every bilevel-feasible point. The separator reads a worker's incumbent
snapshot, adds conservative feasibility padding, rejects sub-MIPs and
delivers cuts through the global cut pool. It does not use a node-local
incumbent or the improving-solution cutoff as `U`.

## Pair selection

### Canonical response pairs

For each item with follower lower bound zero, both `q_j` and `mu_LB_j`
can be positive only when original complementarity forces `y_j=0` and
`x_j+y_j=1`, hence `x_j=1`. Subtracting `min(q_j,mu_LB_j)` from both
preserves stationarity, every original complementarity condition, and the
dual objective: the change to `(1-x_j)q_j` is zero. Doing this simultaneously
for all items retains every original feasible leader/follower point.

The front end therefore adds the globally representative restrictions
`q_j * mu_LB_j = 0` before HiGHS presolve and search. It requires both dual
lower bounds and the follower lower bound to be exactly zero, skips pinned
zero multipliers, and skips exact-SD mode. Upper caps and zero pins compose
with the normalization because both modified multipliers only decrease.

Stationarity gives the price interpretation of the existing zero/zero
branch disjunction:

```
q_j = 0       => F_j'pi + mu_UB_j >= p_j
mu_LB_j = 0   => F_j'pi + mu_UB_j <= p_j.
```

When the redundant upper-bound multiplier is pinned zero, these are the
resource-price hyperplanes at follower-response changes. This uses the
native complementarity engine and its generic propagation and cuts.

Assembled follower witnesses and already-full candidates are normalized
before submission, then pass the ordinary feasibility gate. Lambda cleanup
also permits the cap dual to float when both dual columns have verified
positive pure scales, zero cost and continuous type. Normalization subtracts
in original multiplier units and converts back to current units. Columns supporting a
row-pair primal activity remain fixed. The cleanup objective uses input
partner weights as heuristic signals; every pair is recomputed on the full,
normalized overlay before candidate submission. Subtree pruning still
requires infeasibility of a necessary linear subsystem with no fixed support.
Fixed-primal repair omits input-dual-based response fixings, solves the
original primal-dual completion LP, normalizes its result, and recertifies
it in the original space. An input cap dual cannot force its repaired lower
dual to zero.

DVS is disabled for this extension, and its builder explicitly refuses
dual-dual pairs. Its current single-partner table cannot represent both
`(y_j,mu_LB_j)` and `(q_j,mu_LB_j)`. Original front-end pair lists stay
unchanged for rounding and user contexts. The new response pairs live in
the native model annotations.

### Structural scoring

The registered `packing-resource` policy implements the existing
`ComplementarityBranchingPolicy` interface. It weights the residual-product
score by resource-price uncertainty and the influence of a price across
items. Canonical price thresholds are heuristic signals only. The policy
returns an engine-validated pair; children remain the existing primal-side
pin and dual-zero branch. It adds no spatial split or per-node LP.

When an ordinary violated pair already requires a branching decision, the
engine can also offer a canonical response pair that the current LP
satisfies. Both zero-pin children must still tighten the local domain.
The structural rule ranks these offers by price-box balance, threshold
proximity and collective influence. Root-probe promotions retain priority.
Explicit named max-product receives its ordinary candidate lists.
With an unpinned upper multiplier, threshold proximity includes its current
value as a heuristic box shift. Box crossing and scores supply no certificate.

For recognized KKT structure, the default policy is selected automatically.
Explicit named policies take precedence, and unsupported structure uses
the ordinary rule. The generic solver's continuous packing default still
selects the spatial backend; `--no-packing-price-search` selects KKT for
comparisons. This is a transfer of structural information from the spatial
experiment into the existing tree. The spatial backend retains its interval
splits and rebuilt local envelopes.

## Presolve and edits

Metadata lives in `HighsLp::bilevel_.packing_price`. Every presolve and
restart maps it from the immutable original model with enforced inverse
checks. Resource prices require identity-only mappings. Transformed resource prices
are dropped; surviving resource bounds do not depend on item survival.
Item column associations that disappear become `-1`. Original item profits
and resource coefficients remain available for scoring when their resource
prices survive: the threshold signal uses no primal-column index and never
supplies a cut or bound.
Item cap and lower-bound duals can survive positive pure scaling. The
cumulative postsolve expression must have one surviving column, positive
finite coefficient, zero constant and no chosen or poisoned recovery.
Shifts, negative scales, merges and other substitutions are refused.
This is necessary because `scaleMIP` also runs with presolve switched off.
The native response-pair index is recomputed on every remap and checked
against its current members and zero reference before any promotion.
Consumers check the published column width. Sub-MIP model loading clears
annotations, and adaptive separation also explicitly rejects sub-MIPs.
Structural edits that could invalidate the certificate clear its metadata.
Appending constraints preserves it because it only restricts the feasible
set and leaves its column indices unchanged.

## Component comparison

Use the same immutable executable/library pin, instance set, thread count,
gap and time budget for all configurations:

| Configuration | KKT options |
|---|---|
| Full baseline | `--highs-option mip_complementarity_branching_policy=max-product --highs-option mip_packing_price_bounds=false --highs-option mip_packing_response_pairs=false` |
| Response pairs only | `--highs-option mip_complementarity_branching_policy=max-product --highs-option mip_packing_price_bounds=false` |
| Response pairs and bounds | `--highs-option mip_complementarity_branching_policy=max-product` |
| Response pairs and rule | `--highs-option mip_complementarity_branching_policy=packing-resource --highs-option mip_packing_price_bounds=false` |
| Combined | Default KKT response pairs, policy and price bounds |

All five also use `--no-packing-price-search`. Spatial comparison uses the
normal continuous packing default. Policy registration alone does not prove
activation: check metadata survival and the active-policy diagnostic, and
require a controlled test whose selected pair differs from max-product.
Verbose output also counts actual structural threshold branches.
Disable DVS equally in component comparisons: the response-pair models
exclude it automatically, and other configurations otherwise retain it.

## Local evidence

Two initial eight-instance pilots used one thread, sequential configurations
and 20 seconds per instance on the Mac. Complementarity probing was disabled
to expose tree progress. Price caps and weighted selection without response
pairs each closed 2/8, including the same two controls; spatial price search
closed 5/8. Adding canonical pairs while keeping identity-only dual mapping
also closed 2/8 in every KKT arm. DVS was disabled equally for that comparison.
On the 500-item activation case, the identity gate lost every item-dual
association to HiGHS column scaling, although resource-price metadata and
canonical native pairs survived.
These are local pilots, not full-corpus timings or evidence of a closure gain.

The subsequent positive-scale remap restores 500/500 item-dual associations
on the 500-item activation case. In its presolve-off check, cleanup has only
3 fixed-support rows out of 504, versus all 504 before the remap repair.
Full original-space recertification remains mandatory after scaled normalization.

The revised four-instance pilot retained both solved controls. On
`OR5x500-0.25_1.dat-50`, at the requested 20-second budget:

| KKT configuration | Lower bound | Upper bound | Relative gap |
|---|---:|---:|---:|
| Full baseline | 78163.485096 | 107848.119341 | 27.5245% |
| Response pairs and structural rule | 88019.138157 | 107848.119341 | 18.3860% |
| Combined with price bounds | 88617.662983 | 107848.119341 | 17.8311% |

The combined arm selected 443 structural threshold branches, including
heuristic dives. Spatial search closed this case at its default gap in about
1.5 seconds. No additional hard instance closed in this pilot. The selected
five-price case showed no benefit. Two logs for that case reported 47.50 and
907.57 seconds despite the requested 20-second budget while the Mac was busy;
elapsed-time comparisons involving them are inconclusive. These results
support a longer matched two-price follow-up and retaining spatial search
as the ordinary continuous-packing default.
