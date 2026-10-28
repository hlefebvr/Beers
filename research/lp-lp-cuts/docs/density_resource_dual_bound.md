# Known rowwise density/capacity dual bound: exact source-only prototype

This is established continuous-knapsack dual-bound machinery, not a new cut
family. The source-only prototype has exact synthetic controls and a frozen,
gated seven-case **zero-LP** scan implementation. No official case scan,
native solve or build has run for this prototype. A default-off native
implementation would require separate actual-KKT binding and validation;
this artifact changes no C++, flags or solver state.

## Provenance and local duplication check

Ioslovich and Gutman, *Robust evaluations for duals of non-negative linear
programs with box-constrained uncertainties*, Algorithmic Operations Research
3(2008),51–58, Section2, Theorem1 and equations8–9, describe bounding each
nonnegative packing-row dual by a single-row continuous-knapsack dual.
They specify the upper critical-density endpoint in degenerate cases and
attribute the underlying theorem to Ioslovich and Makarenkov (1975).
Section4 extends the construction to uncertain data. This is a direct
substantive precedent. The older cited paper was not inspected; no claim
of exhaustive priority tracing is made. The strict-capacity proof below is
independently checked for this prototype's exact unit-gated model.
[Publisher article](https://journals.hil.unb.ca/index.php/AOR/article/view/4667)
and [published PDF, pages53–55](https://journals.lib.unb.ca/index.php/AOR/article/download/4667/6666/9443).

The inspected local sources implement related but distinct mechanisms:

| Source | Existing behavior | Difference from this source-only certificate |
|---|---|---|
| [lambda_bound_derivation.h](../../../highs/bilevel/core/lambda_bound_derivation.h) and [.cpp](../../../highs/bilevel/core/lambda_bound_derivation.cpp) | Leader-coupled singleton rows; guarded `p_j/a` cap, with a SOME-optimal-dual contract | Does not select a multi-item resource-row critical density by cumulative capacity |
| [lambda_bound_oracle.hpp](../../../highs/bilevel/core/lambda_bound_oracle.hpp) | Combines provider bounds; source-specific validity contracts | Combining bounds does not supply this density certificate |
| [vector_price_bound.cpp](../../../highs/bilevel/core/vector_price_bound.cpp) | Search price-box initialization and tightening use certified objective upper divided by each resource capacity | No observed high-density capacity-prefix bound in the inspected implementation |
| [resource_price_cap.cpp](../../../highs/bilevel/core/resource_price_cap.cpp) | Certifies `b'lambda<=U_all` from a full-box follower upper | Aggregate cap implies `lambda_r<=U_all/b_r`; density can be tighter or weaker |
| [slater_dual_bounds.h](../../../highs/bilevel/core/slater_dual_bounds.h) | Aggregate dual bounds from feasible-point slack and a profit upper | Distinct weighted aggregate argument; singleton forcing refinements also exist |

This search predates the separate source-only native density implementation.
It is a scoped source search, not a claim that no other historical branch,
external solver or paper implements this known bound. Existing providers'
SOME-optimal-dual contracts must not silently become ALL-representation
claims merely because an oracle combines their numbers.

## Independent theorem and exact certificate

Fix any availability `0<=a<=1` and the follower LP

```
max p'y  subject to F*y<=b, 0<=y<=a,
```

with positive p, nonnegative F, and target resource `r` having `b_r>0`.
Use a KKT representation with nonnegative resource, gate/upper and lower
multipliers, with stationarity

```
p_i = F_ri*lambda_r + sum_{s!=r} F_si*lambda_s
      + eta_i + other_nonnegative_upper_terms_i - nu_i.
```

Actual follower lower bounds are zero, with `nu_i*y_i=0`. The actual resource
complementarity is `lambda_r*(b_r-F_r*y)=0`. For any represented `M>=0`, set

```
H_r(M) = {i : p_i > M*F_ri}.
```

If `sum_{i in H_r(M)} F_ri < b_r`, then **every follower-optimal KKT
representation satisfies lambda_r<=M**, for every allowed availability.
Indeed, suppose `lambda_r>M`. It is positive, so the target resource binds.
For any positive y_i, lower complementarity gives nu_i=0. Nonnegativity of
all other stationarity contributions implies `p_i>=F_ri*lambda_r`. When
`F_ri>0`, this is strictly above `M*F_ri`; zero-weight items contribute no
resource load. All positive consumption therefore lies in H, but unit upper
bounds imply `F_r*y <= sum_H F_ri < b_r`, contradicting resource binding.

This theorem is valid at **all follower-optimal KKT points**, including those
of globally nonoptimal leaders and all degenerate dual representations. It
needs no zero-sum leader objective, leader budget or leader-optimality premise.
It therefore has a stronger feasible-set preservation scope than the separate
[competitive cap](competitive_resource_cap_plan.md). It is not valid for an
arbitrary dual-feasible point without primal complementarity.

Sort exact `p_i/F_ri` for positive F_ri in decreasing order, with lexical
item-name ties. Select the density at which cumulative F first **reaches or
exceeds** b_r. If total row consumption at unit upper bounds is strictly less
than b_r, choose M=0. Round the selected rational density up to finite binary64,
then independently recompute H and its exact potential capacity. The proof
uses the latter strict check, not the sorting routine or a floating ratio.
Zero-weight items never enter a ratio division and contribute zero to the
high-set capacity. All tied items at density exactly M are excluded by the
strict profit test.

The prototype intentionally refuses nonzero actual follower lower bounds,
nonunit genuine global upper bounds, negative other resource coefficients,
free/equality dual rows, nonpositive capacities, nonfinite or negative bounds,
and a candidate bound that is not represented binary64. These are proof
premises, not tolerance tests. Future native binding must verify actual
stationarity signs, zero actual lower bounds, genuine unit gates, correct
named resource/RHS pairing and row/lower complementarity. Raw structure or
a plausible dual-column name alone is insufficient.

## Exact controls and floating implementation trap

For `p=(3,1), F_r=(1,1), b_r=3/2`, the exact bound is M=1. The full-box
follower optimum is 7/2, certified by primal y=(1,1/2) and dual
lambda=1,eta=(2,0),nu=0. Therefore 1 is strictly smaller than both the exact
aggregate-implied cap `(7/2)/(3/2)=7/3` and maximum item density3.

Capacity equality is load-bearing. Change b_r to1: candidate M=1 now has
high-set capacity exactly1 and is invalid. The optimal KKT point y=(1,0),
lambda=3,eta=(0,0),nu=(0,2) violates that candidate. The correct density bound
is3. A critical-item implementation using first cumulative **strictly above**
capacity would select the lower endpoint1 here and fail the ALL-dual contract.
The analytic artifact preserves this explicit counterexample.

Other exact counterexamples show why the guards matter. With b=0, y=0 allows
arbitrarily large resource lambda offset by the lower-bound multiplier. With
a positive actual lower bound, that multiplier can remain positive when y is
positive and defeat the stationarity implication. Upper bounds above1 allow
more resource consumption than the high-set unit capacity. Negative other
resource coefficients or free equality multipliers can offset target lambda.
An independent general LP KKT checker validates each counterexample without
calling an optimizer. Eleven refusal controls also cover nonfinite/negative
bounds, missing row/lower complementarity and fractional nonbinary bounds.
Exact tied densities, zero-weight/all-zero rows, redundant rows, total-capacity
equality, row/RHS mutation and upward rounding of1/3 are positive controls.

Floating certification must include **every possibly high item**. If exact
p and M*f are enclosed in intervals, exclude an item only when its profit
upper bound is at most the product lower bound. Include ambiguous comparisons,
sum potential capacity upward and compare strictly against a capacity lower
bound. An epsilon, rounded ratio comparison, or exclusion based on a product
upper bound can be unsound. Refuse nonfinite intervals or unresolved equality.
For the example at M=1, a conservative one-ULP product interval includes the
tied low-profit item and refuses; M=`nextafter(1,+inf)` passes that synthetic
interval diagnostic. This is an arithmetic refusal/weakening issue, not a
reason to accept equality. The exact Fraction certificate remains independent
of the conservative interval simulator. Native implementation needs its own
outward-arithmetic review and regression tests.

## Honest strength comparison and frozen zero-LP scan

The seven cases are exactly the frozen records of
`results/fresh-recourse-diagonal-screen.json`. Preparation hashes their existing
canonical Data, original item/gate/resource names, source records, raw input
hashes and existing exact readers. It does not scan an official raw model.
The later `--scan` path requires both CAP84 completion and successful full
resource-core guidance validation markers, then rebinds each original MPS/AUX
model once through the reused exact reader and private-point binder. The Data
must equal the frozen record. Exact raw resource/profit/capacity values must
also equal their binary64 native images before this scan suggests a native
bound. It preserves raw names and coefficient/RHS row pairing.

One zero-LP exact density sort/certificate is attempted per resource, keeping
every row and case. At most seven raw case bindings are allowed, with ten
seconds per case including binding, comparators and certificates; remaining
rows are retained as unattempted on exhaustion. All configured thread counts
are one. There are **zero LP calls** and no native build/capture. Actual elapsed
times and overruns are retained; Python cannot enforce hard return deadlines.
The official scan has not been executed at this source checkpoint.

Compare each represented density bound with:

- The exact simple profit-box upper `sum(p)/b_r`.
- Existing CAP seed-zero box and packing-upper producer bounds `U_all/b_r`.
  Bind each 17-digit token to its exact round-tripping binary64 value and
  verify completed raw logs, actual flags, matched configuration, source
  commit and immutable executable/library pin hashes. These certify upper
  bounds on Phi(1); neither is relabeled as its exact optimum.
- Maximum positive-weight item density, a simple rowwise cap.
- The saved exact feasible full-box q profit divided by b_r, explicitly a
  **lower bound on ideal Phi(1)/b_r**, not a dual upper. If density M lies
  below this lower bound, it proves density is below even the ideal aggregate
  full-box price cap. Failure of that test proves no dominance either way.

Report exact signs and a fixed1e-6 threshold. Preserve weak, equal, zero,
refused and interval-ambiguous rows. In several-resource models density and
aggregate caps are not generally ordered: another resource can reduce Phi(1)
so much that Phi(1)/b_r is smaller than this row's density bound. The analytic
artifact includes p=(3,1), target row(1,1) with capacity3/2 and a second
row(100,100) with capacity1/10: exact full-box profit is3/1000, so ideal
aggregate-implied target price cap1/500 is smaller than density1. Bounds may
be combined by taking their minimum only after checking each validity scope.
A cheaper/tighter certificate is not a main-root or runtime result, and no
case outcome is used to change the selection rule.

Reproduce the analytic/source-only artifacts:

```
python3 -S research/lp-lp-cuts/scripts/prototype_density_resource_dual_bound.py \
  --self-test --output research/lp-lp-cuts/results/density-resource-dual-bound-analytic.json
python3 -S research/lp-lp-cuts/scripts/prototype_density_resource_dual_bound.py --prepare-only
# Only after root schedules and both completion gates succeed:
python3 -S research/lp-lp-cuts/scripts/prototype_density_resource_dual_bound.py --scan
python3 -S research/lp-lp-cuts/scripts/prototype_density_resource_dual_bound.py \
  --replay research/lp-lp-cuts/results/density-resource-dual-bound-screen.json
```

The [standalone source](../scripts/prototype_density_resource_dual_bound.py),
[analytic controls](../results/density-resource-dual-bound-analytic.json),
[frozen scan plan](../results/density-resource-dual-bound-plan.json) and
[ready manifest](../results/density-resource-dual-bound-ready.json) preserve
proofs, refusals and provenance separately from any later scan outcome.
