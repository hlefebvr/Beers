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

## Default-off rank-three child

`HBS_CONIC_EXCHANGE_RANK_THREE_CUTS=1` enables the child only under the
conic parent. A unit direction defines the typed blocker clause
`E={cap_receiver} union {donor_j}`, where `cap_i=a_i-y_i` and `donor_i=y_i`
are distinct coordinates even for the same item. For three clauses whose
pair intersections are all nonempty but whose triple intersection is
empty, a zero-blocker set hitting all three clauses needs at least two
distinct elements. Hence, for the union's unique cap-item set `R` and
unique donor-item set `D`,

```
sum_R (a_i-y_i) + sum_D y_j <= |R|+|D|-2,
sum_R (x_partner(i)+y_i) - sum_D y_j >= 2-|D|.
```

The proof uses actual zero-blocker disjunctions, which are stronger than
their individual linear unit relaxations. Three cap coordinates at one and
three pairwise-shared donors at one half satisfy every individual unit
row but violate the union row by one half. Cap and donor roles are kept
separate for intersections; their original follower coefficients cancel
exactly when an item appears in both roles.

The public `separate_rank_three` re-certifies every supplied numerical
direction against the follower data and ignores cached validity flags and
residual fields. At most twenty source clauses produce at most 1140
triples. The root uses a private pool of delivered unit certificates;
rank rows require actual outward violation at the same captured point.
Canonical integer coefficient/RHS signatures deduplicate after exact
cancellation. At most three rank rows share the existing five-second,
three-round, twenty-total-row allowance, reserving up to three row slots
while retaining at least three potential unit sources. No extra probe or
LP solve is added by the child. Child off retains the original unit-only
path. The Release extension now passes all four focused conic tests and all
221 registered bilevel tests. Timing benefit is still unmeasured.

Tests cover every binary zero/nonzero support of an analytical triangle,
a fractional strictness witness, shared-triple refusal, forged certificate
refusal, typed-role overlap and cancellation, clause deduplication, and
actual mapped native delivery from three real selector directions. The
native full-donor fixture also compares child on/off and the shared row cap.

The initial rank fixture failed its sparse row-stream contract; a test-only
ordering fix passes the full suite. Ten real five-second OR15 mechanism
checks (all five cases, with/without radial) deliver rank rows on 3/5 plain
and 4/5 radial cases, at 0.086–0.108 seconds total preparation. These are
activation checks, not matched runtime evidence. Logs, failed control,
source/binary hashes and mechanism summary are retained in
[`conic_rank_native_validation`](../results/conic_rank_native_validation).


## Default-off slack-assisted child (source checkpoint)

`HBS_CONIC_EXCHANGE_SLACK_CUTS=1` retains positive support/weight guidance
from selector LPs already performed by the parent. A failed full-cone
profit certificate is permitted as guidance; no validity flag or LP status
certifies the new direction. At most one hundred source directions supply
singleton, full-support and one-donor-deletion bases. For each fixed ratio
base, only the unique largest coverage-ratio resource can be omitted while
leaving exactly one positive resource change at the minimum common scale.
The ratio choice is guidance and every actual direction is checked outward.
Mining adds no dedicated selector LP or joint-point probe. A delivered slack
row may keep a later parent round active when the unit-only path would stop;
all such work remains inside the shared preparation budgets.

The shared repair helper keeps the full-cone `certify` contract unchanged.
The new `certify_slack` allows a common scale below one, independently
certifies nonpositive directional change in every other resource, proves
strict profit gain, and requires a positive lower bound for the omitted
resource's directional increase. The public slack certificate records the
omitted row and all checked residuals. Positive capacity and the original
nonnegative packing structure normalize its slack to the unit interval.
Every follower optimum therefore has a tight receiver cap, a zero donor,
or the omitted resource tight. Its global row is

```
b_s*x_partner(i)+b_s*y_i-b_s*sum_D y_j+sum_j F_sj*y_j
    >= b_s*(1-|D|).
```

All resource coefficients participate, so these rows are typically dense.
Exact structural cancellations are performed first. Small integer rows
are represented exactly; general combined coefficients round upward and
the RHS downward, weakening a >= row on nonnegative original variables.
A backend-dropped positive coefficient is compensated by subtracting its
unit-box maximum from the RHS; dropping a negative coefficient already
weakens the row. The final represented row must still violate the captured
point. Nonfinite coefficients/RHS are refused.

At most ten slack rows and ten thousand mining candidates share the same
five-second, three-round, twenty-total-row preparation allowance. Receiver,
donor set and omitted resource deduplicate rows. Slack and rank have
independent children/counters and share the aggregate budget. Both children
off retain the original unit-only path. No incumbent or branching change
is introduced. This source checkpoint has not yet been built or timed.

The analytical two-item control has p=(1.5,1), resources (3,1),(1,3), and
capacities (4,3). It has no profitable full-cone exchange. The slack row
4*x_partner(0)+7*y0-3*y1>=0 excludes x=0,y=(0,1), even though this point has
the exact global optimum/floor/cutoff value one and the second resource
tight. The actual zero-interdiction follower optimum is 13/6. Tests cover
all independently known fractional-grid follower optima, failed-selector
support reuse, omitted-row/profit/coverage refusal, integer follower
refusal, exact cancellation and general coefficient rounding, actual
permuted delivery, and positive tiny-term omission compensation.

The exact research examples overlap improving-direction response cuts;
no mathematical novelty or runtime improvement is claimed. See
[the research proof](slack_assisted_conic.md).


## Global menu delivery validation checkpoint

The default-off `HBS_CONIC_EXCHANGE_GLOBAL_MENU` replaces static MAIN-model
conic insertion with preparation in a private worker clone. Newly appended
certified rows are extracted by row count and registered in original column
space. The owning Highs instance holds immutable caller-certified metadata
outside model/options copies, so auxiliary probes and sub-MIPs do not
inherit it. Main rows, bounds, pairs and types stay unchanged before
ordinary root-done processing.

Serial strict-identity mapping is rebuilt per presolve epoch, with explicit
refusal of transformed, chosen, poisoned, missing or unsafe-threshold
support. Initial consumption is single-thread only. After ordinary root
hooks, passive pool seeding lets ordinary node separation select global
rows. A cached-menu separator can reinsert actually violated rows after
normal aging; it creates no new node LP, callback interface, branching or
propagation policy. Logs distinguish preparation/pooling from real
positive-depth LP delivery. Full build, five focused tests, all 222 bilevel
tests, 2,071 ordinary assertions in 116 cases, and the C API test pass.
The live delivery/aging fixture uses the existing test-only plunge cadence
override identically in all arms; production search cadence is unchanged.
Real-cohort delivery frequency and runtime remain unmeasured; see
[the integration note](dynamic_conic_global_menu.md).
