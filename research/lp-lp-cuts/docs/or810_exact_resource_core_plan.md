# Exact scalar resource-core floors and node price faces

Status: the complete arithmetic screen finished after the intersection pilot
and two idle checks, using no LP or native solver calls. Two rows separate
only one previously weakened gate-gap point. No baseline point separates,
and no native bound or runtime improvement follows from this screen.

This specializes the existing
[resource-core policy inequality](resource_core_price_floor.md). It replaces
the reduced-resource radial policy guarantee by a complete scalar
critical-price floor where a single leader budget is available. It is not a
new weak-duality or disjunctive principle.

## Local price-face floor and its necessary premise

Use the strictly bound canonical packing follower

```
phi(a) = max{p'y:Fy<=b,0<=y<=a},
a=1-x, X={0<=x<=1:Wx<=A}, p>0,F>=0,b>0,W>=0,A>=0.
```

The leader minimizes the same follower profit, with no extra leader cost or
upper coupling row. Original follower lower bounds are zero. Additional
genuine follower upper bounds are at least one, or their duals are fixed zero
by a separately valid representative argument. Row/gate/upper/lower dual
signs, actual stationarity, complementarity and original column mapping must
be verified.

For any actual optimal original follower resource-price vector lambda, the
canonical minimal gate duals give

```
p'y = H(x,lambda)
     = b'lambda + sum_i (1-x_i)*max(0,p_i-F[:,i]'lambda).
```

This equality is compatible with arbitrary degenerate optimal dual
representations. Replacing their gate and bound duals by canonical values
cannot increase the dual objective; weak duality and original optimality
therefore force equality. The raw zero lower bounds and genuine upper-bound
condition are material to that argument.

Suppose committed local domain bounds fix every lambda_s outside R={r} to
zero. A lower bound on

```
min_{x in X, t in [local_lower_r,local_upper_r]} H(x,t*e_r)
```

is a valid lower bound for this node's raw follower profit. Additional local
leader/pair restrictions may be ignored because this enlarges the domain.
With a single leader packing budget, fixed t is a fractional leader knapsack.
Between consecutive item breakpoints t=p_i/F_ri the minimized function is
concave, so the complete scalar price interval needs only its endpoints and
all contained breakpoints. Endpoint and omitted-region accounting must cover
an interrupted search; a sampled price list alone is not a floor.

The original root points record numerical price values, not committed local
upper bounds or search-node stacks. A zero at the LP point does not certify
the price-face premise. Such point support is guidance only.

Even proving all axis faces is not a complete disjunction of the nonnegative
price orthant. Their minimum is a lower bound only under an independently
proved support-at-most-one condition. Their maximum is not a valid bound for
that union. With two free resource prices, an interior positive-positive
price can beat both axes; a one-price oracle must not replace complete
two-dimensional coverage.

An exact existing toy illustrates the distinction. Take p=(1,1), resource
rows (8,1),(1,8), capacities (4,4), and leader budget4*x1+4*x2<=1. Both axis
minima are37/32, while the full two-price follower value is8/9, attained by
y=(4/9,4/9), lambda=(1/9,1/9), for every leader in that small budget. Thus a
37/32 root floor would be invalid. The script's pure arithmetic control
checks these exact fractions.

## Global lift through reduced-follower policies

For each leader availability a, choose an optimizer q_r(a) of the follower
retaining resource r alone. If L_r is a valid lower bound on its minimum
over the genuine leader domain, then

```
0<=q_r(a)<=a, F_r*q_r(a)<=b_r, p'q_r(a)>=L_r
```

for every genuine leader-feasible a. The policy need not satisfy omitted
resources. This gives a global linear inequality without assuming any
resource price is zero.

Write actual original stationarity as
`p=F'lambda+mu-nu+eta` and strong duality as
`p'y=b'lambda+a'mu+u'eta`. Subtracting the objective of q=q_r(a) gives

```
p'y-p'q = lambda'(b-Fq)+mu'(a-q)+nu'q+eta'(u-q).
```

All nonresource terms are nonnegative under the stated raw bounds. The
retained-resource term is nonnegative. If C_s upper-bounds F_s*q for every
policy response, the other terms are at least `(b_s-C_s)*lambda_s`. Hence

```
p'y + sum_{s!=r}(C_s-b_s)*lambda_s >= L_r.
```

This is valid for every follower-optimal KKT selection at every leader
point, including worse leader solutions. The coefficients may have either
sign. In a >= row, round each dual coefficient upward and the RHS downward
because resource duals are nonnegative. A positive tiny coefficient cannot
be dropped without an independently valid finite dual bound and RHS repair;
a negative tiny coefficient can be dropped safely. Native delivery remains
unimplemented by this screen.

The no-LP consumption upper is the exact fractional knapsack

```
C_s = max{F_s*q:0<=q<=1,F_r*q<=b_r}.
```

Its feasible set contains every reduced-follower policy response for every
raw leader-feasible availability. It need not contain availability a itself.
This distinction matters: a direct Lipschitz lift of H uses the load F_s*a,
whose safe maximum is sum_i F_si because x=0 is leader feasible. That larger
availability bound is evaluated separately as a control. Neither proof
silently treats availability as a retained-resource feasible packing.

On a node whose omitted prices are committed zero, this globally valid row
reduces to the desired local floor p'y>=L_r. Thus a prepared global menu can
serve such nodes without introducing node-dependent rows into a global pool.
The gain may be absent at the root and active deeper in the tree. Actual
node frequency, delivery and incremental objective effect still require
native evidence.

## Frozen arithmetic screen

Evaluate every singleton core of all nine previously frozen
resources9/15/29 by items100/250/500 cases, and every one of their42 valid
archived first-LP points. Original raw input, canonical ordering, resource
capacity/dual mapping and file hashes are revalidated.

For one leader budget the scalar floor is exact. For multiple leader
budgets, use two predeclared single-budget relaxations: sum all raw budgets,
and the raw budget with minimum A/sum(W), tied by raw index. Each contains the
genuine leader domain; take the larger of their valid scalar floors. The
full price interval [0,max_i p_i/F_ri] is covered in every call. No interval
or omitted resource is chosen from a favorable outcome.

Each C_s is an exact fractional knapsack, requiring no numerical optimizer.
Evaluate both the policy lift and the direct-H availability control, retain
every nonviolated row, and distinguish raw and binary64 rounded activity.
Point zeros are reported with `committed_face_evidence=false`.

The executed script is
[screen_or810_exact_resource_core.py](../scripts/screen_or810_exact_resource_core.py).
Its --self-test uses only the two-item exact control above and passes. The
full screen requires --execute and the completed current timing/audit marker.
It must run only after the timing machine is idle. No native solver or
numerical LP package is imported or called.

## Complete result and retained controls

All159 singleton cores,204 complete scalar-price oracles and722 core/point
evaluations finished in41.5seconds. These are arithmetic preparation times,
not native performance measurements. A separate exact check independently
constructs3282 fractional-knapsack dual prices and verifies every consumption
upper by `b_r*pi+sum max(0,F_si-pi*F_ri)`. All3282 match the stored C_s.
No optimizer is used in this replay.

Only two represented rows separate a point by more than1e-6. Both occur at
the29-resource100-item gate-gap extension point, whose objective had fallen
from the baseline13044.216 to10290.838. Core13 has represented violation
1604.329285 and core17 has640.033471. With L1 normalization by
`sum_i p_i+sum_{s!=r}|represented_penalty_s|`, their violations are0.00306710
and0.00130664. None separates that case's baseline, full, subset or aggregate
point. This is separation of a previously weaker private relaxation, not
evidence of a stronger current AUTO root bound.

The table gives the largest represented violation in each case. Core indices
are zero based in the native archived resource ordering. The final column
gives the best baseline violation over all cores, including cores different
from the best all-arm row. All values are in raw profit units except the
normalized column.

|Resources/items|Core|Best arm|Represented violation|L1 normalized|Best baseline violation|
|---|---:|---|---:|---:|---:|
|9/100|8|baseline|-6110.891|-0.029668|-6110.891|
|9/250|4|aggregate|-20175.487|-0.039378|-20175.487|
|9/500|3|gap|-40866.537|-0.039953|-41015.474|
|15/100|3|subset|-3603.853|-0.012771|-3649.856|
|15/250|9|subset|-14596.635|-0.019211|-16355.066|
|15/500|6|aggregate|-30564.149|-0.020431|-30778.685|
|29/100|13|gap|1604.329|0.003067|-5129.494|
|29/250|24|baseline|-18201.323|-0.013798|-18201.323|
|29/500|15|baseline|-38149.336|-0.015106|-38149.336|

The larger availability-load control separates0/722 points. Its best
violation is still negative. The minimum nonzero represented omitted-price
coefficient is11812.9144, so tiny-coefficient omission is unnecessary on these
rows. All native mapping, row append and actual LP-bound questions remain
untested by this arithmetic screen. The fifteen-resource result uses the two
declared leader relaxations; it does not reject a stronger exact multi-budget
floor.

## Conditional singleton-face strength and its missing premise

For every one of159 cores, its floor exceeds the case's inherited corrected
AUTO printed incumbent. The following ratios use the exact scalar floors
stored in the artifact and the inherited decimal incumbent tokens from
[the corrected census](../results/or810_corrected_full_results/auto-unsolved-gaps.csv).
Values shown here are rounded. These comparisons are **not proof of a live
cutoff**, do not install any cutoff, and do not certify the hypothetical face
premise. A native use needs a live guarded incumbent in the same objective
units and committed price bounds.

|Resources/items|Minimum singleton floor|Old printed incumbent|Floor/incumbent|
|---|---:|---:|---:|
|9/100|19978.652162|18871.582336|1.058663|
|9/250|52165.894446|48205.759383|1.082151|
|9/500|106176.889684|100976.262634|1.051503|
|15/100|20911.794454|19566.561959|1.068752|
|15/250|54507.292655|49268.228729|1.106338|
|15/500|109528.476257|99722.049179|1.098338|
|29/100|19238.623529|17748.255450|1.083973|
|29/250|49885.940726|46438.688709|1.074232|
|29/500|101940.900532|96653.480697|1.054705|

Every archived point has6–18 positive resource prices; none lies even on a
two-price point face. The29/100 gate-gap point has six positive prices,
versus11 at its other stages. Point zeros are not committed domain upper
bounds. Thus this archive contains no demonstrated actual singleton node
face, and the potentially strong conditional bounds have no measured node
frequency yet.

## Concrete next measurement route

An [audited node-shadow design](or810_node_domain_shadow_design.md) now
identifies the missing passive resource/certificate registration and objective
transfer contract. It adds no instrumentation or solver behavior; the
implementation is deferred rather than inferring identities from names.

No hard OR10/OR30 branch-node snapshots were found in the task campaign or
evaluation archive. The only existing node-LP traces there are two OR5x100
correctness diagnostics. The general `HBS_NODE_LP_TRACE` stream already
contains committed column bounds and releases, structural epochs and an
actual main-tree-call flag. It omits original resource identities and column
names. A future hard-OR trace needs an independently verified per-presolve
resource-column sidecar; raw index guesses or point zeros cannot fill that
gap. Full tracing is deliberately expensive and changes wall-budget-driven
search, so its wall times would not be performance evidence.

A smaller guarded source diagnostic can run at the actual main node LP call
in `HighsSearch::evaluateNode`, after ordinary domain propagation and before
the LP flush. Bind original resource columns once per presolve generation
with strict identity recovery. Count `upper==0` exactly, treating unknown
mapping as unavailable. Report remaining nonzero-capacity price count,
positive fixed prices, depth, current LP bound, and the live guarded incumbent.
Do not treat a tiny positive upper bound as zero. Repeated main LP calls
should be reported as calls, not silently called distinct nodes.

For each fully identified domain, cached global rows also give the local
bound

```
L_r - sum_{s!=r} max{(C_s-b_s)*lower_s,(C_s-b_s)*upper_s}.
```

This can be tested even with multiple remaining prices, with no new price
search. Record whether it improves the existing node bound or closes the
live guarded gap. A sensible next prototype gate is a demonstrated
certificate that would prune an actual recorded node or improve its bound
by more than `1e-6*max(1,abs(node_bound))`; eligibility counts alone are not a
speed claim. For a shadow node test, include a branch-path identifier so
baseline descendant LP work below a hypothetically pruned node can be
counted. Keep any diagnostic run separate from matched timings.

The current resource-core producer appends eager main-model rows; it has no
passive global-menu preparation path. Conic-menu extraction explicitly
refuses columns beyond the original primal prefix. The generic menu itself
can carry continuous original dual columns under strict identity recovery,
and can select violated globally valid rows at nodes. It currently admits
at most20 registered rows, so all29 singleton cores do not fit unchanged.
A separate verified resource-core producer, row-selection policy and actual
delivery evidence would be needed. There is no node-local cut-pool shortcut:
only the globally valid lifted rows may use the current global menu.

This screen alone does not justify a timing experiment. Its useful next
question is actual domain frequency and cached-row bound strength in hard
OR nodes, rather than another root-point separation test.

## Artifacts and reproduction

- [Complete screen](../results/or810_exact_resource_core_screen.json)
- [Summary and3282 exact consumption-upper certificates](../results/or810_exact_resource_core_summary.json)
- [All159 cores, best arm and baseline controls](../results/or810_exact_resource_core_per_core.csv)
- [Exact summarizer and independent upper replay](../scripts/summarize_or810_exact_resource_core.py)

The screen's script and all original input/capture hashes are retained in
the JSON. Its native timing completion marker is also hash-bound. Re-run the
full arithmetic only when the timing machine is idle; the summarizer performs
zero LP and native calls as well.
