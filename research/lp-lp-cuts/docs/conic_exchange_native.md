# Native conic exchange conflict experiment

This implements the multi-donor direction searched by
[the rational prototype](../scripts/prototype_conic_exchange.py). It is an
experimental application of follower improving-direction conflicts, with no
novelty claim and no measured runtime claim. Earlier individual-pair and
resource-aggregate exchange configurations have measured negatives; this
experiment retains a distinct multi-donor selector and stays default off.

For a unit-cap packing follower, let availability be `a_i=1-x_partner(i)`.
For receiver `i`, a nonempty donor set `D` and strictly positive weights
`alpha_j` satisfy

```
sum_D F_sj alpha_j >= F_si       for every follower resource s,
sum_D p_j alpha_j < p_i.
```

If a feasible follower had positive receiver slack `a_i-y_i` and positive
`y_j` for all donors, a sufficiently small step increasing `y_i` and
reducing each donor by `alpha_j` would remain feasible and improve profit.
Consequently every follower optimum has `a_i-y_i=0` or `y_j=0` for at least
one donor. Since all these nonnegative coordinates are at most one, the
global unit-box conflict is

```
(a_i-y_i) + sum_D y_j <= |D|,
x_partner(i) + y_i - sum_D y_j >= 1-|D|.
```

No leader row, incumbent objective, or follower resource dual bound enters
this proof. The follower must be continuous: the improving step can be
fractional. The three-item binary-follower optimum violates this row, and
the wrapper rejects every integer original primal column. A three-item example with
profits `(1.5,1,1)`, resource rows `(2,3,1)` and `(2,1,3)`, and capacities
`(4,4)` has a direction with receiver zero and donor weights `(1/2,1/2)`.
Neither donor individually improves the receiver. The point `x=0,
y=(0,1,1)` satisfies the global value floor two and both resource-tight
maximality disjuncts but violates this conflict by one. The actual follower
optimum there is 2.5; the leader budget `sum x<=1` gives bilevel optimum two.
A separated point need not improve the root objective: the same value face
can contain other points satisfying the new row.

## Candidate search and proof boundary

A small LP minimizes donor profit subject to resource coverage of one
receiver. Full donors `y_j>=1-1e-6` and receivers with
`a_i-y_i>=1-1e-6` are screened first. If this yields no conflict, donors
`y_j>.5` and receivers with positive slack are screened; a candidate is
returned only when its actual unit conflict violates the point by more
than `1e-7`. LP status and LP feasibility are not accepted as certificates.

The standalone `certify` helper rejects malformed/nonfinite data and
negative weights, removes weights at most `1e-10`, then computes outward
lower resource activities. It refuses any positive receiver resource left
uncovered after filtering. It proposes an upward common scale using the
worst resource ratio and a small arithmetic margin, rounds every stored
weight upward, and explicitly rechecks every outward resource residual
and the outward strict profit gain. Zero products are skipped so structural
zeros introduce no invented arithmetic error. Failure of any check returns
no valid certificate. Round-to-nearest IEEE arithmetic is required;
fast-math builds are refused.

The strict raw detector is reused to prove the original positive packing
structure, exact unit gates, and bijection between receiver items and leader
partners. Target original-column names and finite leader unit/nonnegative
follower bounds are checked before probing. Delivery uses exact `+1/-1`
coefficients and an exact integer right side, and refuses a matrix omission
threshold at least one. This initial root wrapper explicitly refuses
integer target primal columns, including followers. The mathematical row
remains valid for integer leaders with a continuous follower. Target annotations and variable types are preserved.

The annotated first root point is preferred; an unannotated LP clone is a
fallback. The latter often has no positive donors. Every probe, selector,
certificate construction, and delivery shares the root allowance. Hard
caps are five seconds, three rounds, twenty rows, one hundred selector
LPs, and the configured aggregate simplex iteration cap. Receiver plus
sorted donor support deduplicates rows within a root preparation call.
No incumbent is injected and no branching rule changes.

The public helpers and wrapper live in
[`conic_exchange_cuts.h`](../../../highs/bilevel/core/conic_exchange_cuts.h).
Activation and bounded overrides are `HBS_CONIC_EXCHANGE_CUTS`,
`HBS_CONIC_EXCHANGE_SECONDS`, `HBS_CONIC_EXCHANGE_ROUNDS`, and
`HBS_CONIC_EXCHANGE_MAXCUTS`; see the canonical
[solver option table](../../../highs/bilevel/docs/solver_options.md).

## Validation scope

The dedicated native test uses the analytical three-item example, strict
and tied certificates, malformed/filtered resource controls, all optimal
follower vertices on a fractional availability grid, a selector activation
control, and target gate/name/type/threshold refusal controls. It also
checks the delivered unit row in a model with permuted raw gate partners.
A known bilevel-infeasible face fixes zero interdiction and both donors at
one: its uncut HPR is feasible at profit two, and the delivered conflict
makes it infeasible. Releasing the fixings retains the independently known
zero-interdiction follower optimum and the global bilevel optimum.
The Release build passed all four focused conic cases and all 221 registered
`hbs_*` cases. The real OR15 `_6` mechanism check delivered 11 rows in
0.109 seconds (63 selector LPs, 1,671 iterations); its 20-second diagnostic
is not a matched runtime comparison. Validation logs are retained in
[`conic_native_validation`](../results/conic_native_validation). The full
300-second cohort comparison is the next experiment.
