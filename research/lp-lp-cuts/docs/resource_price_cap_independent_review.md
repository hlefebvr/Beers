# Independent review of the global resource-price cap

Source-only mathematical review; no LP, build, solver run or timing claim.
This reviews the proposed inequality and the existing canonical binding.
The new implementation must also satisfy the numerical and publication
obligations below.

Let the genuine continuous follower maximize `p'y` subject to
`Fy<=b, 0<=y<=a`, where `p>0, F>=0, b>0` and `0<=a<=1` are genuine unit-gate
availabilities. Additional actual follower upper bounds `y<=u` with `u>=0`
are harmless. Write their nonnegative multipliers as `eta`, resource
multipliers as `lambda>=0`, gate multipliers as `mu>=0`, and lower-bound
multipliers as `nu>=0`. Actual stationarity and complementarity give

```
F'lambda+mu+eta-nu=p,
z=p'y=b'lambda+a'mu+u'eta,
b'lambda<=z<=Phi(1),
Phi(1)=max{p'q: Fq<=b, 0<=q<=1}.
```

For infinite upper bounds, the corresponding `eta` term is absent. The
lower-bound contribution is exactly zero because the actual follower lower
bounds are zero. Monotonicity supplies `z<=Phi(1)` because every actual
follower response is feasible in the all-available packing LP, even if
additional nonnegative upper bounds tighten it.

Consequently `b'lambda<=U` is valid for **every** compatible optimal KKT
dual whenever `U>=Phi(1)`. This is stronger than an existence-of-a-bounded-
representative statement. Intersecting it with existing representative dual
restrictions cannot remove a retained genuinely optimal KKT representative.
No incumbent, competitive objective cutoff or leader budget is needed.

## Upper certificate

For any finite represented `pi>=0`, unit-box weak duality yields

```
U(pi)=b'pi+sum_i max(0,p_i-(F'pi)_i) >= Phi(1).
```

The certificate must enclose this expression upward independently of any
LP status, objective, marginal sign convention or dual feasibility residual.
In particular, each residual needs an upper enclosure, so a pointwise lower
enclosure of `(F'pi)_i` is needed when it is subtracted. Enclose the positive
capacity-price products and their sum upward. Reject unsupported arithmetic,
nonfinite source coefficients and nonfinite candidate prices; clipping
finite negative candidate prices to zero is harmless. A certified `pi=0`
fallback is the outward-upward box sum `sum p_i`. The minimum of two
independently certified upper bounds remains certified.

An approximate optimal follower primal objective is a lower bound on
`Phi(1)` and cannot replace this upper certificate. An incumbent bilevel
objective is also generally below the largest follower value, so it cannot
replace `U` in an all-optimal-KKT cap.

## Binding and presolve

The existing `packing_price_mixing_cuts::bind_original_kkt` is sufficient
for this theorem, although stricter than necessary. It checks unchanged
raw/built objective and follower rows/senses, genuine unit-gate bijection,
actual nonnegative dual signs, zero actual follower lower bounds, current
upper-bound dual layout, actual follower primal and stationarity rows,
complementarity coverage, unscaled target objective and original column
identity. Original follower resources retain their local row indices;
their actual resource-dual columns are `first_dual_var_idx+follower_row[s]`.
The row must pair **original** `b[s]` with precisely that column. Any
normalization used only inside the upper-bound LP must not silently change
these publication coefficients.

Optimality-based presolve may pin duals, tighten upper bounds or choose
representatives. With the binding guards intact, these changes do not
invalidate an inequality holding for all remaining true optimal KKT duals.
Changed follower row senses, positive actual lower bounds or otherwise
unverified KKT layouts must be refused. Once appended on original columns,
ordinary MIP presolve owns the row's remapping; there is no separate manual
dual-column remap to infer from a later LP point.

For publication as `sum b_s*lambda_s<=U`, removing a positive tiny `b_s`
coefficient weakens the row because `lambda_s>=0`. No RHS compensation is
needed. Rounding a retained coefficient down also weakens it. Rounding it
up, or rounding `U` down, needs an independent compensating argument.

## Essential counterexample and classification

Positive follower lower bounds break the all-dual assertion. Let `p=1`,
`y=1` be fixed by its lower/upper bounds, resource `y<=1` have capacity
`b=1`, and availability be `a=1`. For every `M>=1`, take resource multiplier
`lambda=M`, lower-bound multiplier `nu=M-1`, and other multipliers zero.
Stationarity and complementarity hold and `z=1`, but `b*lambda=M`.
The dual objective has the cancelling term `-1*nu`. A proposed cap `U=1`
would exclude these true optimal duals. The actual-zero-lower-bound binding
guard rules out exactly this issue. Free or negative resource multipliers
also invalidate the tiny-coefficient omission argument; their sum need not
itself violate the undropped cap. Negative gate or upper-bound contributions
invalidate the nonnegative-summand proof of `b'lambda<=z`.

The mechanism is a specialization of the repository's existing weighted
Slater aggregate certificate, as well as a standard strong-duality/weak-
duality and monotonicity consequence. The existing
[`HBS_SLATER=row` implementation](../../../highs/bilevel/core/slater_dual_bounds.cpp)
publishes `sum_i sigma_i*lambda_i <= phi_max-p'y_hat`. Choose the robust
feasible point `y_hat=0`: resource margins are exactly `b`, the unit-gate
worst-case margins are nonnegative, and lower-bound margins are zero.
Dropping the other nonnegative margin terms gives precisely the proposed
resource cap. This is not a new theorem or mathematical cut family.

The operational distinction is an isolated constant resource row, one
bounded packing LP for price guidance, an independently outward-certified
upper bound and no custom column-bound changes. The broader Slater pipeline
uses coverage and Charnes--Cooper LPs and tightens individual dual bounds.
The cap is also operationally different from existing auxiliary competitive-
price simplex/mixing planes and the private `b'lambda<=p'y` guidance row.

The [measured negatives](../../../highs/bilevel/docs/measured_negatives.md)
remain applicable history: the old Slater apply experiment reported geomean
1.275, 64 slower / 0 faster and 29 setup SIGKILLs; its row arm was inert
relative to apply on all 405 common instances. The
[option record](../../../highs/bilevel/docs/solver_options.md) explicitly
notes that those runs predate the per-LP deadline and box-alpha changes.
They are neither evidence for this isolated specialization nor a current
measurement of the revised broader pipeline. Efficacy and timing of the
new native delivery require their own matched evidence.

## Review of the drafted implementation

Source inspection of `resource_price_cap.{h,cpp}` found the upper enclosure
directions, box fallback comparison, strict canonical binding and original
capacity/dual-column pairing consistent with the argument above. The
publisher retains exact original positive coefficients, omits tiny positive
ones only in the weakening direction, and appends one original-column row
without changing column bounds or complementarity annotations. Integration
is default off, stores raw data before optimality-based presolve, refuses
`mip-lp`, and charges the caller's remaining preparation allowance.

Source inspection of `TestResourcePriceCap.cpp` found meaningful controls:
analytic upper certificates, arbitrary-price residual repair, resource row
permutation and reversed gates, poisoned proof guidance, rounding-mode
refusal, a genuinely unbounded private resource-dual direction made finite
by the actual stored row, explicit complete optimal KKT points with many
dual selections, tiny capacity omission, positive actual lower-bound and
integer-target refusal, and distinct box/LP guidance paths. No test or build
was executed as part of this independent review while timing was active.
