# One constant cap on canonical packing resource prices

Validated experimental checkpoint, 2026-10-28: Release build and focused,
full bilevel, ordinary HiGHS and C API checks passed. The immutable
`7777ad968` executable/private-library pin passed all 72 actual-configuration
known-objective preflights and all 14 seven-case mechanism checks. The
four-arm, three-seed campaign completed all 84 timing logs. Its
[independent audit](../results/high7_resource_price_cap_audit/README.md)
found no reference or pairwise bound-consistency flags, but mixed timing
and no clear CAP benefit. The feature remains default off. Frozen evidence
is archived in [the campaign record](../results/high7_resource_price_cap/README.md).

This is a cheap specialization of familiar strong/weak duality and
weighted Slater certificates, not a new mathematical cut family. It tests
whether one unconditional aggregate resource-dual cap is useful without
the earlier Slater pipeline's many auxiliary LPs or individual column-bound
changes. Existing measured-negative Slater evidence remains relevant:
[measured negatives](../../../highs/bilevel/docs/measured_negatives.md#strong-duality-cuts-and-the-r-block).
No bound or runtime improvement is claimed at this checkpoint.

## All-optimal-dual proof

The canonical raw follower is

```
phi(a) = max {p'y : Fy<=b, 0<=y<=a},
p>0, F>=0, b>0, a=1-x_partner, 0<=a<=1.
```

Let actual resource duals be `lambda>=0`, gate duals `mu>=0`, extra
nonnegative upper-box duals `eta>=0`, and zero-lower-bound duals `nu>=0`.
With zero actual follower lower bounds and extra upper bounds `u>=0`,
stationarity and complementarity yield, for every optimal KKT selection,

```
p'y = b'lambda + a'mu + u'eta >= b'lambda.
p'y <= Phi(1) = max {p'q : Fq<=b, 0<=q<=1}.
```

Infinite upper bounds have no corresponding upper-bound-dual term. The
shared strict binding also refuses nonzero upper-bound duals for tightened
upper boxes below one; the cap adds an explicit actual nonnegative-UB
guard. Hence any certified `U>=Phi(1)` gives the global row

```
sum_s b_s * lambda_s <= U.
```

This holds for all compatible optimal duals, including degenerate choices;
it is independent of leader budgets, incumbents and objective cutoffs.
It can cut an unbounded direction of a KKT LP relaxation even when its
minimized follower objective is unchanged.

The zero actual lower bound is essential. With profit one, resource
`y<=1`, and `y=1` fixed by its lower box, multipliers `lambda=M` and
`nu=M-1` satisfy stationarity/complementarity for any `M>=1`, while
`p'y=1=lambda-nu`. The putative resource cap `lambda<=1` would remove
true optimal dual choices. The actual-KKT binder refuses this domain
before any guidance LP or row mutation.

## Independent upward upper certificate

For any finite represented nonnegative price vector `pi`, box weak duality
gives

```
Phi(1) <= U(pi) = b'pi + sum_i max(0, p_i - (F'pi)_i).
```

The pure `certify_upper` API accepts raw packing data and prices only. It
recomputes every item load DOWN, then every residual and the final upper
sum UP, with checked round-to-nearest IEEE arithmetic. Products/sums use
outward long-double bounds followed by outward double conversion. No LP
objective, status, dual feasibility, cached valid flag or cached bound can
serve as proof. Unsupported/nonfinite arithmetic refuses. Prices equal
zero give an independently certified box bound `sum p_i`.

Mode one builds the full-box packing LP and minimizes `-p'q`. Negated
resource row marginals, clamped nonnegative, are only price guidance.
The pure certificate rechecks them and keeps the smaller upper against the
independently certified zero-price box bound. Failed or unusable guidance
retains the box fallback if the shared deadline remains. A primal optimum
or incumbent cannot replace this upward certificate.

## Delivery and budget

`HBS_RESOURCE_PRICE_CAP_CUT=1` enables the default-off LP-LP control.
`HBS_RESOURCE_PRICE_CAP_MODE=0` publishes the box upper without an LP;
mode one, the default, tries one serial native packing LP. Off/box/LP give
three cap settings. The frozen timing plan adds a corrected native-guided
diagonal one-row control, giving four matched arms. Invalid mode input
restores one.

The shared original-KKT binder verifies unchanged raw/built follower
coefficients and senses, canonical follower-item order, reversed gate
partners when present, genuine continuous unit leader boxes, zero actual
follower lower bounds, dual signs, actual stationarity and complementarity,
original names/indices and unscaled linear objective. Actual resource
columns are `first_dual_var_idx+data.follower_row[s]`. The same raw `b[s]`
is paired with that column, without any publication-side normalization.

At most one row is appended. In a `<=` row, removing a positive tiny
`b[s]*lambda_s` term weakens the inequality because actual `lambda_s>=0`.
All retained coefficients are the exact raw capacities and the RHS is the
certified upward `U`. All-tiny resource support refuses publication. A
second call recognizes the existing named row before further LP work.

Preparation shares at most two seconds and the remaining user allowance.
The only optional guidance LP shares that deadline and at most one second
including LP setup, uses one thread/simplex, and at most200000 iterations.
Deadline checks follow binding, LP work and proof before publication.
There are no probes, target auxiliary columns, candidates, objective rows,
primal-row changes, direct column-bound edits, custom propagator calls,
main-branch or plunge changes. Ordinary model/row processing owns any
implied finite dual bounds and original-column remapping.

Logs distinguish mode, LP calls/status/iterations, chosen upper source,
omitted tiny terms, previously unbounded resource columns and retained
terms whose implied bound `U/b[s]` is finite below backend infinity.
The implied-bound count is an arithmetic consequence of the installed row,
not a claim that this producer invoked propagation or changed a column UB.

## Duplicate audit and validation instruments

The private resource-core probe row `b'lambda<=p'y` is a related weaker
SD consequence. Competitive price-mixing rows rely on a different,
cutoff-dependent upper seed. Singleton lambda bounds choose bounded dual
representatives and do not cover arbitrary dense resource rows.

The broader existing `HBS_SLATER=row` identity is
`sum sigma_i*dual_i <= phi_max-p'yhat`; at `yhat=0`, resource margins `b`
and zero omitted margins recover this cap theorem. Its implementation
solves coverage and per-dual Charnes-Cooper LPs, derives individual bounds,
then obtains a generic margin-weighted row. This new implementation is
an isolated, outward-certified, one-LP/two-second specialization. The
earlier negative Slater apply/row measurements do not establish a benefit
for this simpler specialization.

Validated tests include pure upper/residual/permutation/poison checks;
full floating-environment restoration; canonical interleaved resource and
reversed gate mapping; an actual tiny-capacity omission; positive actual
lower-bound, stale binding and integer-target refusals; default-off and
zero-allowance controls; one-row-only delivery; box and live-LP arms; and
a set of independently constructed true KKT optima spanning resource,
gate and lower-dual ties. A private ordinary-LP instrument requires an
unbounded resource direction before the cap and a finite optimal maximum
after adding the actual stored row. It clears annotations only on that
private test clone. Registered end-to-end controls cover off/box/LP
publication and MIP-LP refusal against independent reference optima.

The optional packing guidance LP and the native diagonal guidance LP both
had a sparse-row-offset construction bug: appending an initial zero to the
backend's existing `start_{0}` shifted rows and dropped the last row. The
corrected builders initialize that vector explicitly. Both fixes and a live
guidance regression precede this pin and every CAP preflight/timing run.
Independent certification had kept the earlier cuts valid, but those
measurements describe bugged guidance and remain separately labelled.
The corrected native one-row control was added to the frozen plan before
the first CAP preflight/timing run. The related core-consumption builder's
regression and repair were scheduled separately after this timing campaign;
that producer is disabled in every CAP arm.

The current validation selected 52 focused tests and 238 registered `hbs`
tests, plus 116 ordinary HiGHS cases (2071 assertions) and one C API test;
all passed. All seven packing-upper and seven native-policy mechanism
checks installed exactly one requested row. The full timing audit retains
all outcomes and all regressions. Control, corrected native and packing-upper
each solve 20/21 observations, box 18/21. Pooled common-solved packing-upper/
control ratios are 1.01900 and 1.01803 at shifts 1 and 10; a seed-zero OR7
solve gain is offset by a seed-two loss. No activation follows.
