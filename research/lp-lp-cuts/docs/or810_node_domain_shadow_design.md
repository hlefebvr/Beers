# Actual-node resource-price shadow diagnostic: audited design and blockers

The current source lacks the passive resource registry and certified core-row
cache required by the requested diagnostic. This audit therefore stops at
design, as explicitly allowed by the task. No flag, instrumentation, model
mutation, build, test or native run is introduced. No compiled target is
affected. The completed census and other research artifacts are untouched.

## What is available and what is missing

The insertion point is clear: in
[`HighsSearch::evaluateNode`](../../../highs/mip/HighsSearch.cpp), after
`localdom.propagate()` and subsequent symmetry/orbitope propagation, inside
the feasible-domain branch immediately before`lp->flushDomain(localdom)`.
The later`TreeTraceScope` already identifies actual main-tree LP calls with
`!inheuristic && !mipsolver.submip && !root_eval_active_`. The same predicate
must gate this diagnostic. A retry is another call, not another node.

Three required data contracts are absent:

1. **Original resource-price identities.**
   [`packing_price_mixing_cuts::KktBinding`](../../../highs/bilevel/core/packing_price_mixing_cuts.h)
   verifies the genuine raw/built/actual KKT structure and returns resource
   rows and their original dual columns. It is local to preparation.
   [`HighsBilevelAnnotations`](../../../highs/lp_data/HighsLp.h) carries no
   complete resource-price registry. Generic column/row complementarity
   pairs include gates and bound multipliers and may be dropped in presolve;
   they cannot identify the complete original resource set. Names alone
   are not the binder's proof.

2. **Passive globally certified core rows.**
   [`resource_core_price_floor::add_root_cuts`](../../../highs/bilevel/core/resource_core_price_floor.cpp)
   prepares radial policies and consumption certificates, then eagerly
   appends model rows and may run guidance LPs/probes. Its`CoreTrace` and
   `Stats` contain useful coefficients, but
   [`KktReformulation::add_resource_core_price_root_cuts`](../../../highs/bilevel/core/kkt_reformulation.cpp)
   keeps only the return value`.added`. There is no immutable registration
   carrying those certificates into the MIP tree. Calling the producer
   merely to populate a shadow cache would change the model and preparation.
   Reading rows named`resource_core_price_floor_*` cannot substitute for
   explicit producer provenance and an original proof-domain snapshot.

3. **The intended singleton-core certificates.**
   [`packing_cut_policy::resolve_resource_core`](../../../highs/bilevel/core/packing_cut_policy.cpp)
   sets the provisional automatic profile to`max_cores=0,max_rows=1`.
   Its sole full-resource floor has zero omitted-price penalties, so it
   cannot answer the singleton-price-face question. The159 exact singleton
   rows in the archived arithmetic screen are not registered solver data.
   Importing that JSON by filename or assuming raw row order would require
   an independently verified certificate importer and instance binding.

Strict presolve recovery is available, but it does not fill these missing
producer contracts. The
[`global-menu mapper`](../../../highs/mip/HighsGlobalCutMenu.cpp) checks a
snapshot, obtains an affine original-column map, and accepts only unique,
untransformed identity survivors. Its registration also seeds rows into a
cut pool and invokes a separator; installing a shadow cache through that
delivery path would change search. Its row-count limit and conic-only
producer metadata are additional reasons to use a separate registration.

## Minimal safe implementation contract

Before adding the node hook, provide a distinct, immutable reporting-only
registration owned by the main solve. It should contain:

- A strict binder-produced original resource list: original follower row,
  original multiplier column and canonical resource identity.
- Caller-certified global rows in the form
  `V + sum_s a_js*lambda_s >= L_j`, with represented lower RHS, represented
  upper coefficients, profit definition and all original column identities.
- A proof-domain snapshot covering original bounds, resource/gate rows,
  stationarity, complementarity, objective alignment and bound-dual premises.
  Compatible appended rows and tighter bounds may be accepted; relaxed
  premises, changed coefficients or stale dimensions must refuse.
- An original objective snapshot and a certified conversion between raw
  follower profit`V` and the internal minimization objective.

Registration must not seed rows, add constraints, query a heuristic, call an
LP, tighten a bound, reorder branching or publish an incumbent. The existing
preparation may optionally publish its already computed rows without
changing that preparation's behavior. Obtaining the archived exact singleton
rows instead requires a separately verified passive producer/importer; it
is not a node-hook change.

Map the registration once per presolve/restart generation, before entering
node processing. Require serial main solve, continuous supported KKT
structure, IEEE outward arithmetic and supported scaling. Reuse the global
menu's strict affine checks without its row delivery. For each required
original price column require a unique identity expression, zero constant,
unit coefficient, no poisoned/chosen/transformed recovery and a correct
original-index round trip. A removed or ambiguous column is unavailable;
do not infer that it was fixed to zero. Fixed-column support can be added
later only with a separately certified constant-recovery case.

At each fully identified committed node domain, report:

```
exact_zero_upper = count(upper_s == 0)
remaining_nonzero_upper = count(upper_s > 0)
positive_committed_lower = count(lower_s > 0)
positive_fixed = count(lower_s == upper_s && lower_s > 0)
```

Bounds are the actual`localdom` arrays, not scratch implied bounds, current
LP coordinates or reconstructed approximate zeros. Nonfinite or invalid
required domains refuse row evaluation. Count mapping/row/objective/cutoff
unavailability explicitly, including reasons. A partly mapped resource set
cannot be silently reported as a complete price face.

For every cached global row, compute the conservative shadow raw-profit bound

```
B_j = lower_round(L_j - upper_sum_s max(a_js*lower_s,a_js*upper_s)).
B = max_j B_j.
```

An infinite endpoint with a nonzero coefficient makes that row unavailable;
an exactly zero coefficient contributes exactly zero. All arithmetic must
enclose endpoints and products in the safe direction. This shadow result
must never be assigned to`currnode.lower_bound`, an objective limit, the
domain, a cut pool or an LP row.

## Objective and cutoff handling

Raw profit cannot be compared directly with`getUpperLimit()` or
`currnode.lower_bound`. The resident MIP LP has zero objective offset;
`HighsMipSolverData::limitsToGap` adds the current model offset, and
`computeNewUpperLimit` applies feasibility/integrality/gap adjustments.
Presolve can also change the offset or drop a tiny transformed cost.

The existing
[`applyDeferredObjectiveFloor`](../../../highs/mip/HighsMipSolverData.cpp)
contains an audited pattern for objective-snapshot verification, restricted
affine recovery and outward objective-transfer loss. Reuse that contract
in a pure reporting helper, or conservatively require exact objective
identity and matching offsets. Refuse a hypothetical improvement/prune
when this conversion is unavailable.

Record both the finite feasible incumbent value and the actual search
cutoff, with their units and guard. A configured objective bound, infinity
or absent feasible incumbent must not be labelled a guarded live incumbent.
Report separately: shadow improvement beyond
`1e-6*max(1,abs(existing_bound))`, strict incumbent-gap closure, and strict
search-cutoff exceedance. All comparisons require outward bound conversion;
equality or an unknown conversion is not a hypothetical prune certificate.

## Call identity and validation boundary

The diagnostic needs a generation identifier, monotonically increasing
main-LP-call identifier, depth, branch-path identifier, parent-path identifier,
and a retry marker. Construct path identity from actual committed branching
decisions, including row-active decisions, and retain enough exact branch
data to resolve hash collisions. Queued/restored paths must keep the same
identity; repeated LP calls remain separate. This permits later accounting
of baseline descendant LP work below a hypothetically pruned path.

Read-only logging still changes wall time and can perturb wall-budget-driven
search. Diagnostic runs must remain separate from matched performance
measurements. Before using any hypothetical prune as evidence, validate the
new registration lifecycle, stale-snapshot refusals, strict mapping, restart
recovery, objective conversion, queue/backtrack identity and a live positive
prune control. The task explicitly requested no tests for this stage; the
missing producer-to-tree contract is therefore recorded rather than added
untested to shared model/presolve infrastructure.

The next concrete prerequisite is the passive certified registration. The
node hook itself is small once that handoff exists. No runtime value follows
from this design or from price-face eligibility counts alone.
