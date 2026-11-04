# Joint resource-price support caps: certified but weak in competitive region

A bounded zero-LP extension gives 150 valid ALL-KKT pair rows on the 15
other-resource-cap diagnostic cases. Every row strengthens the improved
component boxes and a certified full-box aggregate cap. However **none of
150 strengthens the boxes plus a resource-price aggregate capped at the
current printed AUTO incumbent**, even after enlarging that value by 1%.
This is a negative prioritization result. Native integration is unsupported
unless the actual relaxation is missing that stronger SD consequence.

## Joint support-density argument

Use independently ALL-KKT-valid positive resource caps Mr,Ms for distinct
r,s, and any finite nonnegative other-resource prices pi with pi_r=0. Define

```
C = b'pi,
w_i = max(0,F_ri-F[:,i]'pi),
h_i = max {lambda_r/Mr+lambda_s/Ms:
           0<=lambda_r<=Mr, 0<=lambda_s<=Ms,
           F_ri*lambda_r+F_si*lambda_s<=p_i}.
```

Each h_i is an exact two-variable fractional-knapsack support. For any T>=1,
if

```
C + sum_{i:h_i>T} w_i < b_r,
```

then the ALL-KKT-valid inequality is

```
lambda_r/Mr+lambda_s/Ms <= T.
```

If lambda_r=0, the other cap gives activity at most1<=T. Otherwise resource
r binds. At any positive y_i, lower complementarity and nonnegative other
stationarity terms imply `F_ri*lambda_r+F_si*lambda_s<=p_i`, hence activity
is at most h_i. If pair activity were above T, all positive y would therefore
lie in `h_i>T`. The displayed weak-dual upper shows that this support cannot
fill resource r, a contradiction. Every availability in the unit cube is
covered; no leader row, incumbent or objective assumption enters validity.

The row can be published as `Ms*lambda_r+Mr*lambda_s<=up(T*Mr*Ms)`, preserving
both binary64 coefficients and rounding only the RHS upward. Exact-tie groups
leave the strict high-support set together. Native arithmetic must use upper
support enclosures, conservative high-set membership, outward residual/load
bounds and strict capacity comparison. A tiny coefficient must not disappear
without safe compensation. A native binder must verify actual resource-dual
indices, nonnegative stationarity signs and complementarity.

This generalizes the earlier box-load [cover-pair construction](resource_price_cover_pairs.md)
by using the other-resource weak-dual load bound. It is elementary KKT,
weak-duality and disjunctive support convexification, with no novelty claim.
The earlier exact native-SD nonimplication witness does not by itself prove
nonimplication for these actual-case rows or the current relaxation.

## Frozen screen and exact replay

Reuse all 15 cases, complete raw data and selected certificates of the
[other-resource-cap screen](or810_other_resource_caps.md). Select the first
ten ordered distinct resource-index pairs per case, lexically, before
computing their outcomes. The frozen plan retains all 150 pairs. For each
anchor use its saved nonnegative consumption prices. Sort exact h_i values
and choose the first threshold T>=1 with a strict load deficit.

This completes in 9.0294 seconds, with zero LPs, native solves or builds.
All 150 represented rows independently replay exactly. Their normalized
RHSs range1.371475–1.700942, median1.550613, versus component-box support2.
All 150 also strengthen a certified aggregate bound `b'lambda<=U_all`.
That U_all is computed without LPs from the minimum of `sum(p)` and the
follower weak-dual upper of each single-coordinate capped price vector;
it is valid for every availability but need not equal Phi(1).

A separate support review substitutes the existing AUTO printed incumbent
for the aggregate RHS. This is a strength diagnostic only: printed incumbents
are not independently repaired/certified by this script, and no new objective
cutoff is installed. With that aggregate, **0/150** rows strengthen. They
remain redundant in all150 when the printed value is enlarged by1%, so this
negative signal is not a last-digit comparison artifact.

In a full SD extended formulation, `b'lambda<=p'y` follows from nonnegative
unit-gate cost terms and `z_i<=eta_i`. Combined with an incumbent objective
cutoff, it implies the stronger competitive aggregate. The existing native
projected-aggregation model need not contain the complete EF. Therefore
actual model presence must be checked: if the direct valid row is missing,
adding `b'lambda<=p'y` is a simpler candidate than all pair rows. The present
screen establishes neither full native-SD implication nor root-bound change.

Evidence: [screen](../results/or810_joint_price_caps/screen.json),
[frozen selection](../results/or810_joint_price_caps/screen.plan.json),
[incumbent aggregate review](../results/or810_joint_price_caps/incumbent-aggregate-review.json),
[screen/replay script](../scripts/screen_or810_joint_price_caps.py), and
[review script](../scripts/review_or810_joint_price_caps.py).

```
python3 research/lp-lp-cuts/scripts/screen_or810_joint_price_caps.py --seconds 60 --max-pairs-per-case 10
python3 research/lp-lp-cuts/scripts/screen_or810_joint_price_caps.py \
  --replay research/lp-lp-cuts/results/or810_joint_price_caps/screen.json
python3 research/lp-lp-cuts/scripts/review_or810_joint_price_caps.py
```

Coordinate these computations with root; zero LP count does not make exact
arithmetic cost free during benchmark timing.
