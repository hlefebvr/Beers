# Resource-price cover pairs: exact synthetic proof and frozen zero-LP plan

Status: source-only synthetic proof, no official pair scan, LP, CGLP, native
solve, build or production integration. A sparse aggregate price inequality
can be strictly stronger than the individual density boxes and the exact
full-box aggregate cap. An exact dyadic lift below also establishes
nonimplication by the specified full native strong-duality extended
formulation, rather than by a weak primal relaxation alone. These are
synthetic mathematical statements, not runtime or current-facade results.

## ALL-follower-optimal cover implication

Use the strict nonnegative packing follower with actual lower bounds zero,
genuine unit upper gates and correctly signed nonnegative resource/gate/upper
multipliers. For any resource r and item set J satisfying

```
sum_{i outside J} F_ri < b_r,
```

resource complementarity implies the valid disjunction

```
lambda_r = 0  OR  F[:,i]'lambda <= p_i for some i in J.
```

When lambda_r>0, resource r binds. Outside J cannot supply its capacity,
so some y_i>0 in J. Actual lower-bound complementarity gives nu_i=0, and
stationarity with other nonnegative contributions yields the displayed
item inequality. This holds for **every follower-optimal KKT representation
at every availability**, including globally nonoptimal leaders. No leader
budget, zero-sum objective, incumbent or global-leader-optimality premise is
needed. Equality of outside consumption and capacity does not establish the
cover; the analytic artifact includes an exact KKT counterexample to the
equality-based implication. Nonzero actual follower lower bounds, free duals,
negative other resource contributions or missing complementarity invalidate
the proof premise and require refusal.

For a general nonnegative support d and certified price box M, support over
one cover disjunction is the maximum of the zero-price face support and all
item-branch supports. Each item branch adds one nonnegative packing inequality
to a box, so its support is bounded fractional knapsack, computed by sorting
exact ratios. The zero face must be retained. An aggregate cap can be ignored
inside those branches to obtain a safe but weaker support; optimizing over
both constraints is not generally a single fractional-knapsack problem.
Multiple covers could later be intersected through disjunctive methods, but
no CGLP or such intersection is implemented in this artifact.

## Sparse pair specialization and enlarging Ts

Take distinct resources r,s with independently certified represented
`Mr>0, Ms>0`. Choose represented `Ts>=Ms` and define

```
J = {i : F_ri*Mr >= p_i AND F_si*Ts >= p_i}.
```

If the strict outside-J capacity test holds, then

```
lambda_r/Mr + lambda_s/Ts <= 1.                       (1)
```

On the lambda_r=0 branch use lambda_s<=Ms<=Ts. Otherwise a positive item in J
satisfies `p_i>=F_ri*lambda_r+F_si*lambda_s`, which dominates p_i times the
left side of (1). Dropping the other nonnegative prices only weakens the
stationarity implication. Enlarging Ts enlarges J and weakens its coefficient
in (1); validity is preserved. Zero boxes are retained as skips since they
cannot supply a strict improvement over the individual box in this form.

The fixed selection rule examines exact thresholds `p_i/F_si` among items
with `F_ri*Mr>=p_i` and `F_si>0`, in increasing order, including Ms. Entire
exact-tie groups enter together. Choose the first threshold at least Ms
whose outside anchor capacity is **strictly** below b_r. Round Ts up to
binary64, then independently recompute both membership inequalities and the
strict outside capacity. If eligible items cannot cover enough anchor
consumption for any finite Ts, refuse the pair. No source-point violation,
instance name, later timing or measured outcome changes this rule.

For `p=(1,1), F=((1,1/2),(1/2,1)), b=(1,1)`, density boxes are `(1,1)`.
The anchor0/other1 pair requires Ts=2; Ts=1 covers nothing. The resulting
`lambda_0+lambda_1/2<=1` is still beyond the boxes plus the exact aggregate
cap Phi(1)=4/3: their support is7/6. Exact primal and dual full-box witnesses
and the larger-Ts proof are retained in the analytic controls.

The represented publication candidate uses the equivalent unscaled row
`Ts*lambda_r + Mr*lambda_s <= Mr*Ts`. Both coefficients already are exact
binary64 inputs; accumulate the RHS exactly and round it up. This avoids
rounding reciprocal coefficients. The script records weakening in this
represented row separately from the ideal normalized inequality. No tiny
coefficient is dropped. A future publisher must preserve both mapped
coefficients, handle scaling/overflow and backend matrix thresholds explicitly,
and bind actual stationarity and complementarity; this artifact edits no
native model.

## Strictness beyond boxes, aggregate cap and native SD envelopes

All model coefficients and witness coordinates here are exactly representable
binary64 fractions. Take p=(1,1), unit gates, and nonproportional resources

```
y1 + (1/2)*y2 <= 1,
y1 + (1/4)*y2 <= 3/4.
```

Both exact rowwise critical-density bounds are Mr=Ms=1. For the first
resource J={item1}, outside capacity1/2<1, so (1) is
`lambda1+lambda2<=1`. Full-box follower value Phi(1)=3/2 is certified by
primal y=(1/2,1) and dual resource lambda=(1,0), gate eta=(0,1/2).
Thus the existing ideal aggregate price cap is
`lambda1+(3/4)*lambda2<=3/2`. Its intersection with the unit price box has
maximum pair sum7/4, attained at lambda=(3/4,1). This proves strictness even
against an exact full-box cap, not merely a loose numerical upper.

The following distinct point lifts to the specified raw-box KKT relaxation:

| Coordinate | Exact value |
|---|---|
| leader x | `(3/8,1/2)` |
| follower y | `(5/8,1/2)` |
| resource lambda | `(5/8,5/8)` |
| gate eta | `(0,17/32)` |
| lower-bound nu | `(1/4,0)` |
| native SD link z=x*eta envelope coordinates | `(0,1/2)` |
| resource residuals | `(1/8,0)` |

The exact checker verifies primal boxes/gates/resources and stationarity;
resource/gate price boxes1 and valid lower-dual boxes2; the individual convex
hull of every resource-slack, gate-slack and lower-bound complementarity pair;
and the full classical McCormick envelopes for x*eta. It additionally checks
both complementarity-substituted envelopes for eta*(1-y), all native
OE1/OE2/C1/C2 upper facets and every pure-family corner. Native linear SD has
activity exactly zero:

```
p'y - b'lambda - sum(eta) + sum(z) = 0.
```

The aggregate activity is35/32<=3/2, yet the pair sum5/4 exceeds1 by1/4.
For unit boxes the native facet upper sides are `z<=eta`, `z<=x`, `z<=eta`
and `z<=1-y`; the checker preserves all of them. Therefore no row implied
by the **entire specified native SD EF** and these baseline constraints can
imply the pair inequality at this point. It is stronger than any one valid
projected SD aggregation under the same boxes. It is not a claim about an
untouched facade, an actual presolved native model, other stronger inferred
boxes, prior exchange/policy cuts or every possible complementarity closure.
No numerical solve or capture supports this proof; all equations are checked
by Fraction arithmetic against the source formulas in
[HighsSdRootAggregate.cpp](../../../highs/mip/HighsSdRootAggregate.cpp).

## Provenance and distinctness limits

This combines elementary KKT/cover reasoning with known disjunctive
convexification. Balas' [1979 Disjunctive Programming survey](https://www.sciencedirect.com/science/article/pii/S016750600870342X)
describes optimization over unions and convex-hull cuts. The rowwise density
bounds themselves have the established single-row continuous-knapsack
provenance documented in the [density note](density_resource_dual_bound.md).
No novelty, priority or comprehensive literature-exclusion claim is made.
The scoped inspected source provides density component bounds, aggregate
full-box caps, SD envelopes and separate primal slack/exchange clauses;
none is evidence that this exact sparse price-cover specialization is novel.
The explicit lift establishes the limited algebraic nonimplication claimed
above, which source-name comparisons alone could not establish.

## Frozen seven-case zero-LP scan, queued explicitly by root

The plan retains all seven existing canonical frozen cases and every ordered
pair of distinct resources. It runs only after successful CAP/core gates and
the preceding density scan/replay completion marker. Root must explicitly
queue it; source preparation installs no background runner. No official pair
scan has run at this checkpoint. The prior density output and its controller
hash are checked and exactly replayed before use. Each individual Mr/Ms is
independently recertified, and original Data must match the frozen source.
No new model parse, LP, solver call, native build, capture or CGLP is required.
There are ten seconds per case, with all overruns, refusals and unattempted
pairs retained; setup/replay overhead is charged to the first case.

For every accepted pair, compute the **exact** maximum of its normalized
LHS over `0<=lambda_r<=Mr,0<=lambda_s<=Ms` and
`b_r*lambda_r+b_s*lambda_s<=U_all`, using two-variable fractional knapsack.
Other prices are zero, so this is also the exact support of that pair
objective over the full component box plus aggregate cap. Store primal and
dual support certificates. Report box strengthening separately from
strengthening beyond box+aggregate: some pairs are already implied by the
aggregate cap and must remain in the results. Use the recorded all-followers
packing cap's exact17-digit binary64 value; never substitute a competitive
optimization-only upper. Exact signs and fixed1e-6 counts are both retained.

Evaluate every accepted pair at the old first captured resource prices.
Binding checks all original column names/positions, local follower-row IDs,
resource coefficient/RHS order and the hash-bound capture helper. Raw prices
are retained without clipping. Point violations are guidance only, explicitly
labeled PRIVATE BUILD+SD. Preserve whether each pair box, the full component
box, and the aggregate cap already hold, so removing a point already outside
the old box is not misattributed to added pair strength. These observations
establish no new native root bound or runtime result.

```
python3 -S research/lp-lp-cuts/scripts/prototype_resource_price_cover_pairs.py --self-test
python3 -S research/lp-lp-cuts/scripts/prototype_resource_price_cover_pairs.py --prepare-only
# Only when root explicitly queues after successful prior density replay:
python3 -S research/lp-lp-cuts/scripts/prototype_resource_price_cover_pairs.py --scan
python3 -S research/lp-lp-cuts/scripts/prototype_resource_price_cover_pairs.py \
  --replay research/lp-lp-cuts/results/resource-price-cover-pairs-screen.json
```

The [source](../scripts/prototype_resource_price_cover_pairs.py),
[analytic controls](../results/resource-price-cover-pairs-analytic.json),
[scan plan](../results/resource-price-cover-pairs-plan.json) and
[ready manifest](../results/resource-price-cover-pairs-ready.json) are kept
separate from any future official outcome. Six negative controls, zero-cost
support handling, exact threshold enlargement, aggregate-implied null control,
full-box optimality certificates and the full native-EF lift all pass without
an optimizer.
