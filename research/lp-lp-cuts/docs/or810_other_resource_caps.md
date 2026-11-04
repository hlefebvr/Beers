# Other-resource caps on unresolved OR810 cases

The first bounded screen is positive for bound strength: every one of 186
resource-dual caps on 15 selected unresolved models tightens. This has no
native root-bound, solve-count or runtime claim yet. The producer would
strengthen the existing density method, retaining its all-KKT validity scope.

For the strict packing follower `max p'y: Fy<=b, 0<=y<=a<=1`, fix a resource
r and a represented nonnegative candidate M. If lambda_r>M, every positive
y_i lies in `H={i:p_i>M*F_ri}` and resource r binds. Thus any certified strict
upper below b_r on

```
max F_r*y: F_other*y<=b_other, 0<=y<=1, y_i=0 outside H
```

contradicts lambda_r>M. Arbitrary finite nonnegative other-resource prices pi
supply the weak-dual certificate

```
U = b_other'pi + sum_{i in H} max(0,F_ri-F_other[:,i]'pi) < b_r.
```

This proof preserves every follower-optimal KKT representation at every unit
availability, including leaders that are globally suboptimal or violate the
actual leader budgets. It needs no leader objective alignment, incumbent,
leader-budget row or global-optimum-preservation exception. Its premises are
actual zero follower lower bounds, unit availability upper bounds, nonnegative
resources and multipliers, positive target capacity, and the target-resource
and lower-bound complementarity conditions. The target row must be omitted
from the consumption certificate. Equality U=b_r never suffices.

The derivation and exact strictness/attainment controls predate this screen in
[other_resource_density_bound.md](other_resource_density_bound.md). This is
an extension of established complementary-slackness dual propagation and
weak-duality certification; no publication novelty is claimed. The exact
cube-wide maximum characterization in that note does not make a numerical
search endpoint exact without a separate attained-endpoint witness.

## Frozen diagnostic selection and numerical guidance

Before optimization, select the first lexical AUTO timeout in each nonempty
(resources,items) cell, with resources4/5/9/15/29 and items100/250/500. Retain
all 15 cases and all their 186 resources. Selection uses the completed AUTO
census, so this is explicitly a postselected mechanism screen, not a holdout
performance study. The plan records exact membership before guidance begins.

The reused exact raw MPS/AUX reader verifies integer positive resources,
unit gates, boxes and original objective compatibility; raw inputs are hashed.
Items retain AUX order and complete resource rows are lexically sorted. The
standalone certificates retain that order explicitly; a native implementation
must use its own verified raw-row-to-actual-dual-column binder.

For each resource, binary search the finite original critical-density list
below its existing row-only cap. LP guidance maximizes target consumption on
the strict high-density support using only other resource rows and unit
boxes. Each finite numerical resource multiplier is clamped nonnegative and
reconstructed as its exact binary64 fraction. Every accepted candidate is
recomputed with Python Fraction on the original integer data, independently
of reported LP status, objective or dual feasibility. An unknown/failure
retains the previously certified larger cap. This conservatism can miss
improvements; it cannot justify an unsafe cap or an exact-maximum claim.

The single serial process used one thread, a 120 second total allowance and
at most one second per LP. It completed 1291 guidance LPs and all original
rows in 37.7994 seconds, including setup/raw parsing/exact certification but
excluding the subsequent no-LP replay. All 603 accepted trial certificates
replayed exactly against the original input hashes. No native bilevel solve,
build, timing sweep, model edit or option/default change occurred.

| Resources | Caps tested/improved | Minimum improvement | Median improvement | Maximum improvement |
|---:|---:|---:|---:|---:|
|4|12/12|13.76%|17.45%|23.91%|
|5|15/15|8.63%|16.92%|21.09%|
|9|27/27|12.79%|17.66%|29.95%|
|15|45/45|12.05%|17.79%|34.29%|
|29|87/87|10.42%|19.83%|36.97%|

Overall improvement is 8.6279–36.9747%, median18.4506%. The finite row-only
bounds remain valid if no guidance finishes. No rows/cases are dropped.

## Native candidate and stopping decision

A cheap initial implementation can try M=.85*oldcap, then M=.925*oldcap on
failed certificates, with a shared preparation deadline and finite simplex
iteration cap. These two trial fractions are proposed after this diagnostic;
they must be frozen before a native experiment and are not a prospective
validation result. Each trial still requires its own independent strict
certificate. The exhaustive diagnostic search should not be copied into an
unbounded native preparation phase.

Build LP guidance from verified follower resources only. Classify possible
high items conservatively with outward products. Bound every residual using
outward arithmetic, retain all uncertain terms, sum upper bounds, and require
strict comparison to a lower enclosure of capacity. Never use numerical
objective/status or a tolerance to accept equality. Negative guidance prices
may be clamped to zero. Unsupported arithmetic, nonfinite terms, exhaustion
or ambiguity retain the row-only cap. Bind target resource duals with their
actual raw follower-row IDs; resources are not necessarily a native prefix.

The decisive next check is a matched native relaxation/tree comparison on
the full frozen cell selection, including preparation cost and all negative
outcomes. If original-KKT bound progress is negligible, these stronger
individual caps alone are not the missing joint bound and should not trigger
a broad campaign. Local availability upper bounds could further strengthen
the target-load LP, but any resulting caps are node local unless globally
recertified.

Evidence: [summary](../results/or810_other_resource_caps/summary.json),
[all186caps](../results/or810_other_resource_caps/caps.csv),
[complete certificates and attempts](../results/or810_other_resource_caps/screen.json),
[frozen plan](../results/or810_other_resource_caps/screen.plan.json), and
[reusable script](../scripts/screen_or810_other_resource_caps.py).

```
python3 research/lp-lp-cuts/scripts/screen_or810_other_resource_caps.py --seconds 120 --lp-seconds 1
python3 research/lp-lp-cuts/scripts/screen_or810_other_resource_caps.py \
  --replay research/lp-lp-cuts/results/or810_other_resource_caps/screen.json
```

Both numerical guidance and exact replay are computational work; coordinate
them with root so they do not overlap native timing runs.
