# Certified profit floors tighten resource-slack blockers

Source-only status: exact proof, two fixed OR15 rows, and 20 fixed comparisons
replay successfully with zero LPs. The stronger residual normalization raises
violations on the two existing `_6` witnesses by approximately 24–29%. It
does not separate any of the four saved conic-rank witnesses. This is a
possible later child extension; the initial native slack implementation is
unchanged and must be measured independently.

## Required premise and exact certificate

Assume a genuinely valid global follower-profit floor `p'y>=L`, with the
original positive profit vector and unit follower boxes. This premise can
come from an explicitly installed certified global objective-floor row. A
candidate primal objective, incumbent, guessed dual value, or weakened row
whose coefficients no longer equal p cannot silently supply L.

For resource s define

```
m_s = min {F_s y : 0<=y<=1, p'y>=L}.
```

This continuous min-cover knapsack is solved by increasing `F_sj/p_j`, taking
full items until one fractional item completes profit L. More importantly,
for **any** nonnegative lambda there is an independent exact lower certificate

```
m_s >= lambda*L - sum_j max(0,lambda*p_j-F_sj).
```

It follows by minimizing `(F_s-lambda*p)'y` over the unit box and using
`p'y>=L`. The greedy breakpoint lambda attains equality, verified by an exact
primal vector and the displayed dual expression. No LP status is involved.

With certified lower bound `m_lower>=0`, set the upper residual cap
`M_s=b_s-m_lower`. Every follower optimum satisfying the floor has
`0<=b_s-F_s y<=M_s`. A safely larger M weakens the resulting cut. Require
positive M for normalization; M zero means the resource is already forced
tight, and a negative cap should cause refusal/independent infeasibility
handling rather than an unchecked division.

## Strengthened conflict and safe emission

For an independently certified slack-assisted direction with donors D and
omitted resource s, replace its original resource residual bound b_s by M_s:

```
(a_i-y_i)+sum_D y_j+(b_s-F_s y)/M_s <= |D|+1.
```

Multiplication and `a_i=1-x_partner(i)` give exactly

```
M_s*x_partner(i)+M_s*y_i-M_s*sum_D y_j+F_s y >= b_s-M_s*|D|.
```

For `M_s=b_s`, this recovers the original RHS `b_s*(1-|D|)`. On the genuine
primal domain the resource residual is nonnegative, so decreasing its valid
upper bound strengthens the normalized conflict.

For floating native certificates, evaluate the lambda expression downward
(the subtracted positive-part sum upward), clamp its lower bound with zero,
and compute M upward. It can also be clamped with b, since b is independently
valid. After fixing this certified M, enclose combined coefficients `F_si+M`
and `F_sj-M` upward and RHS `b-M*|D|` downward. All original variables are
nonnegative, so those conversions weaken the `>=` row. Positive tiny-column
drops need unit-box RHS compensation. Floor validity and direction validity
remain separate proof obligations.

The saved Python replay uses exact fractions and verifies every converted
binary64 coefficient/RHS against its exact value. A future native producer
should receive an explicit floor certificate/premise from its owner rather
than infer it from arbitrary target rows. Cap computations are reusable by
all directions sharing a resource and floor.

## Two fixed OR15 rows

All values below are for `OR30x100-0.50_6.dat-50`, original raw resource order.
The inherited exact uniform floor is approximately 22991.093323; the weighted
floor is approximately 24474.335357. Their original radial proof producers
are not rerun here. The saved artifacts supply these certified constants
as explicit premises.

| Receiver / donor / slack resource | Floor | Exact min-cover value (decimal) | M (decimal) | Original violation | Strengthened violation |
|---|---|---:|---:|---:|---:|
| y54 / y30 / 3 | uniform | 4526.988738 | 18873.011262 | 0.250116 | 0.310110 |
| y54 / y30 / 3 | weighted | 5121.193016 | 18278.806984 | 0.250116 | 0.320191 |
| y21 / y55 / 14 | uniform | 5030.562701 | 20213.437299 | 0.367555 | 0.459029 |
| y21 / y55 / 14 | weighted | 5716.993331 | 19527.006669 | 0.367555 | 0.475165 |

These are the exact source-only controls already verified against common
linear rows, all six stored full-cone units, maximality, both constant floors
and the recorded cutoff. Their complete pointwise-policy caveat remains:
the pointwise uniform radial responses exceed their objectives.

For each of the two rows and both floor choices, all four saved rank witnesses
were also checked. No negative violation becomes positive. For example the
y54 row at objective 26000 changes from approximately -0.251380 to -0.181724
under the weighted floor. This small comparison does not demonstrate new
real-instance cut coverage beyond plain slack conflicts, a native objective
bound gain, or any runtime benefit.

## Analytic strictness beyond the plain slack row

Reuse the two-item model in [the original derivation](slack_assisted_conic.md):
profits `(3/2,1)`, columns `(3,1),(1,3)`, capacities `(4,3)`, leader budget
`x0+x1<=1`, and valid exact global floor one. For resource 0, min-cover value
is one (lambda one), hence M is three. The original row is
`4*x0+7*y0-3*y1>=0`; the strengthened row is `3*x0+6*y0-2*y1>=1`.

At `x=0,y=(3/8,7/8)`, resource 1 is tight, the original slack row holds at
equality, and profit is `23/16>=1`. The strengthened row violates by one-half
in multiplied coordinates, or `1/6` in normalized blocker coordinates. This
proves additional content after the plain row, floor and maximality. It does
not obey the tight optimum cutoff one; it obeys, for example, valid loose
cutoff two. The previously replayed simplex vertex certificates prove the
floor premise independently.

## Reproduction

```bash
python3 -S research/lp-lp-cuts/scripts/replay_floor_capped_slack.py --slack-analysis research/lp-lp-cuts/results/slack_assisted_conic/analysis.json --rank-witnesses research/lp-lp-cuts/results/conic_rank_objective_face/witnesses.json --output research/lp-lp-cuts/results/slack_assisted_conic/floor-capped-fixed.json
python3 -S research/lp-lp-cuts/scripts/replay_floor_capped_slack.py --replay research/lp-lp-cuts/results/slack_assisted_conic/floor-capped-fixed.json
```

The artifact contains both exact min-cover primal/dual proofs per floor,
both safely converted rows per resource, 20 fixed comparisons, the analytic
strictness control, and input hashes. Generation and replay are small standard-
library algebra checks. No broader mining, LP, build or native edit was run.
