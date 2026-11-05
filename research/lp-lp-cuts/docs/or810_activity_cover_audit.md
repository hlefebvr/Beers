# Resource-activity covers from exact core floors: negative baseline audit

All159 singleton-core/baseline combinations prove **no violated activity
cover**, including every subset of omitted resources. The unconditional
objective-lifted version also separates0/159. This exact arithmetic result
does not justify a native implementation or timing campaign. No LP, native
solver, build, benchmark or solver-source change accompanies this audit.

## Equation and certificate scope

Use the strictly bound canonical packing follower
`max p'y: Fy<=b,0<=y<=a=1-x<=1`, with nonnegative resources and positive
capacities. Let `V=p'y`, and let `lambda>=0` be actual optimal resource
multipliers. The existing [resource-core policy certificate](resource_core_price_floor.md)
proves

```
V + sum_{s outside R} a_s*lambda_s >= L_R,  a_s=C_s-b_s.
```

`L_R` is a raw-profit policy floor; it has no additional multiplying factor.
Its proof requires a policy feasible for retained resources and availability,
with profit at least`L_R` for every genuine leader-feasible availability.
The policy may violate omitted resources, whose consumption is bounded by
`C_s`. Genuine follower lower bounds are zero, genuine upper bounds are at
least one or have independently fixed-zero duals, and actual stationarity,
strong duality, complementarity and original resource identities must hold.
Leader budgets enter the policy guarantee, not a follower-improvement proof.

Given independently ALL-KKT-valid caps`0<=lambda_s<=M_s`, define

```
c_s=max(0,a_s)*M_s,
D_T=L_R-sum_{s outside (R union T)} c_s,  T subset of R's complement.
```

If all multipliers in`T` vanish, the core row implies`V>=D_T`: each remaining
term is at most`c_s`, including terms with negative`a_s`. Consequently an
independently certified competitive cutoff`V<=U<D_T` forces some multiplier
in`T` positive. Its resource binds by complementarity. Resource loads are
nonnegative, so the valid competitive activity cover is

```
sum_{s in T} F_s*y/b_s >= 1.
```

This is an optimality cut for the competitive region, not an ALL-KKT cut for
every worse leader. It remains valid as a certified cutoff decreases. A
printed historical incumbent alone does not certify its premise. The saved
independently certified upper is used throughout this audit.

At a point, the strongest member of this cover family solves the covering
knapsack

```
min_T sum_{s in T} F_s*ybar/b_s
such that sum_{s outside (R union T)} c_s < L_R-U.
```

The inequality is strict: equality never certifies a cover. Minimum
cardinality is obtained by taking largest`c_s` first until the strict
condition holds. This does not generally minimize point activity.

For an unconditional alternative, suppose`V>=L0` globally and`D_T>=L0`.
Then

```
V + (D_T-L0)*sum_{s in T} F_s*y/b_s >= D_T.
```

If all prices in`T` vanish,`V>=D_T`; otherwise the load sum is at least one
and`V>=L0` suffices. This audit uses the valid packing bound`L0=0`.

## Frozen inputs and exact nonseparation proof

Membership is the nine previously frozen first lexical AUTO timeouts in
resources9/15/29 by items100/250/500, all rho0.25. This is a postselected
mechanism cohort. The audit uses **only the nine baseline points** from the
[archived private first-LP diagnostic](or810_subset_mixed_native.md), not its
other arms, actual main-root endpoints, or branch nodes. All159 singleton
cores are retained. The initial private profile and its limitations remain
those of that diagnostic.

The [standalone script](../scripts/audit_or810_activity_covers.py) uses
standard-library Fraction arithmetic, preserving exact binary64 point
values without clipping or tolerances. It verifies every capture against
both source-artifact hashes, recomputes every saved weak-dual upper, and
independently recertifies each native represented density cap by the strict
high-support load test. Raw leader-feasibility and exact scalar core-floor
certificates are inherited from the hash-bound input audits; this script
does not reparse raw instances or repeat the scalar oracles.

For each core let`z_s=F_s*ybar/b_s` and`C=sum c_s`. The script computes the
exact fractional-knapsack upper

```
B=max{sum_s c_s*t_s: sum_s z_s*t_s<=1, 0<=t_s<=1}.
```

It independently verifies equality with the dual certificate
`theta+sum_s max(0,c_s-theta*z_s)`, for a nonnegative rational`theta`.
Any violated activity cover must have`z(T)<1`, so
`D_T<=L_R-C+B`. All159 such upper bounds are **negative**, independently
excluding every violated competitive cover for any nonnegative`U`, and every
violated unconditional lift with`L0=0`. No subset enumeration or numerical
optimizer is needed.

Every baseline resource load exceeds0.5. Thus a violated activity cover
could contain only one resource; the fractional certificate additionally
rules out that possibility. The table gives the largest certified
`L_R-C+B` across a case's cores. Decimal values are descriptive; all
decisions use the exact fractions stored in JSON/CSV.

|Resources/items|Cores|Minimum normalized load|Largest potential D at load<=1|
|---|---:|---:|---:|
|9/100|9|0.5898302842|-124819.227|
|9/250|9|0.6502004324|-340029.749|
|9/500|9|0.7126703205|-682080.923|
|15/100|15|0.6561971551|-256313.919|
|15/250|15|0.6566597170|-660719.632|
|15/500|15|0.6855728735|-1366472.794|
|29/100|29|0.5308828387|-572366.195|
|29/250|29|0.6490166020|-1461764.192|
|29/500|29|0.6423368595|-3023557.628|

Only five cores have`L_R>U` using the saved certified upper: zero-based
cores12,17,22,23,25 of`OR30x100-0.25_1.dat-0`, with
`U=22182.69289425669` to displayed precision. For every one, the exact
minimum-cardinality cover contains **all28 omitted resources**. Its cover
is therefore unique and also strongest by point activity. Since each load
exceeds0.5, its activity exceeds14 and it is comfortably nonviolated.
The remaining154 cores cannot produce any valid competitive cover with
that saved`U`, because even`D_{R-complement}=L_R<=U`.

## Artifacts, validation and next step

- [Complete audit and exact certificates](../results/or810_activity_covers/audit.json)
- [All159 retained per-core records](../results/or810_activity_covers/per-core.csv)
- [Exact core input](../results/or810_exact_resource_core_screen.json), SHA-256
  `cd2dedf6edd57b0b02d5a7906f06e605cde092d38ed6817a67e2f29d443d1f9d`
- [Certified-upper input](../results/or810_local_density_screen.json), SHA-256
  `f78dfe8028e231b035b688fdfd2dd5bcf671034ee7882de74a9ab5bc6cf78725`

The JSON also records the reproduction-script hash, all nine capture hashes,
the freeze hash and inherited original AUX/MPS hashes. Reproduce the JSON
and CSV from the task worktree with:

```bash
python3 -B research/lp-lp-cuts/scripts/audit_or810_activity_covers.py
```

The full reproduction completes in well under one second locally. This is
arithmetic preparation time, not native performance evidence. Mutation
controls verify that a zeroed native price cap and a changed saved upper
are refused. A synthetic positive cover confirms that the mathematical
test can recognize separation; the result is not vacuous by construction.

The useful next question remains actual committed-node domain strength,
as described in the [exact-core node measurement route](or810_exact_resource_core_plan.md#concrete-next-measurement-route).
Smaller local price caps can change the cover or cached-core bound. A shadow
node experiment should record certified hypothetical prunes and descendant
LP work, separately from timings. These baseline negatives do not establish
node nonseparation, and no competing compute was launched during the current
AUTO/off timing campaign.
