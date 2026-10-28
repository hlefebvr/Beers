# Other-resource density bounds: source-only checkpoint

Status: exact synthetic proof and frozen future plan only. No LP, official
case scan, native solve or build has run. No numerical LP implementation is
included. This reuses known weak duality and complementarity reasoning;
there is no novelty, runtime or native-root-gain claim.

For a strict nonnegative packing follower with zero actual lower bounds and
unit upper gates, fix resource r with positive capacity and M>=0. If
`H={i:p_i>M*F_ri}`, every positive consumption at a KKT point with lambda_r>M
lies in H: lower complementarity gives nu_i=0 and stationarity implies
`p_i>=F_ri*lambda_r` for positive y_i. Resource r must bind. Therefore any
certified upper below b_r on

```
max F_r*y  subject to F_other*y<=b_other, 0<=y<=1, support(y) subset H
```

proves lambda_r<=M for **every follower-optimal KKT representation and every
availability in the unrestricted unit cube**. Arbitrary nonnegative prices
pi on the OTHER resources give the independent weak-dual upper

```
U=b_other'pi + sum_{i in H} max(0,F_ri-F_other[:,i]'pi).
```

Require U<b_r strictly. Neither numerical LP status nor objective is a proof
premise. The target resource must not enter this upper certificate. Negative
price guidance may be clamped to zero; nonfinite values refuse. Free duals,
negative other resource contributions, nonzero actual lower bounds or missing
resource/lower complementarity invalidate the stated argument.

The weak-dual residual formula already exists locally in
`resource_core_price_floor::certify_consumption` and the old
`prototype_resource_core_price_floor.py::upper_certificate`. That machinery
bounds resource usage using retained resources and an optional profit floor.
The additional restriction to density support, resulting coordinate cap and
cube-wide attainment characterization are the candidate here. Current
`density_resource_price_bound` uses the unit-box high-set load alone; the
closed-form lambda provider handles leader-coupled singleton rows.

Primary related work includes [Ioslovich–Gutman 2008](https://journals.lib.unb.ca/index.php/AOR/article/download/4667/6666/9443)
on single-row continuous-knapsack dual bounds and
[Gemander et al. 2020, Section3.5](https://link.springer.com/article/10.1007/s13675-020-00129-6)
on complementary-slackness dual propagation/presolve. These are related
established techniques, not proof of priority for this exact characterization.
The literature check is scoped and does not justify a novelty claim.

## Exact improvement and nonredundancy

Take p=(3,2,1), target F_r=(1,1,1), b_r=3/2, and other resource
F_s=(1,1,1/8), b_s=7/8. The old row-only density bound is2. At M=1,
H={item0,item1}; other price pi_s=1 proves U=7/8<3/2. Thus the stronger
coordinate bound1 is certified without solving an LP.

It is attained: y=(1/2,0,1), availability a=y, resource lambda=(1,0),
gate multipliers mu=(2,1,0), lower multipliers nu=(0,0,0) satisfy every
exact KKT condition. Follower profit and dual objective both equal5/2.
The target row is not redundant: after omitting it, y=(3/4,0,1) is feasible
and has target load7/4>3/2. Price pi_s=1 plus the unit-box residual for item2
also certifies the omitted-target maximum7/4 exactly.

## Exact cube-wide coordinate maximum

For t>0, lambda_r=t is attainable for some unrestricted availability iff
there is y satisfying all other resource rows and boxes, target load exactly
b_r, and support within the INCLUSIVE set `{i:p_i>=t*F_ri}`. Necessity follows
from resource binding and nonnegative stationarity. For sufficiency choose

```
a=y, lambda=t*e_r,
mu_i=max(p_i-t*F_ri,0), nu_i=max(t*F_ri-p_i,0).
```

Stationarity is exact, gate complementarity is automatic and lower
complementarity follows from inclusive support. Other resource multipliers
are zero. Extra nonnegative resource prices cannot enlarge the attainable
coordinate range. This is a construction over the availability CUBE: a=y
need not satisfy the real leader budget, so no leader-budget-feasible
attainment is claimed.

Consequently the exact maximum is the highest positive density p_i/F_ri
whose inclusive support can supply b_r under the other rows. If the target
can never bind, its coordinate maximum is0; that value is always attainable
at a=y=0. Zero target-weight items enter no density division and contribute
zero target load; their weak-dual residual is zero under nonnegative other
resources. Strict upper-proof support and inclusive attainment support must
not be interchanged. A rational critical density rounded up to binary64
remains a safe bound but need not itself be attained.

For future outward arithmetic include every possibly high item, use lower
bounds on subtracted other-price dot products and upper bounds on positive
residuals/products/sums. Unresolved high-set ties may force refusal. One
additional upward ULP in M can exclude an ambiguous critical tie, after
independent recertification. Never accept U=b_r using a tolerance.

## Frozen limited future experiment, after density42

Retain all seven frozen cases and all15 resource rows each. Before any new
outcome, select the first seven original resource NAMES in lexical order
per case. Exactly one trial M=up(simple represented Mr/2) is permitted on
each selected row; zero/non-improving trials are retained inactive. The
other eight rows are explicitly unattempted by design. There is no adaptive
binary search, replacement row, retry or further price search.

At most49 guidance LPs total, seven per case; one thread; two seconds per
call including setup, ten seconds per case including binding and proof.
Each LP maximizes target consumption on its strict H, using all other rows
and unit boxes. Independently certify arbitrary finite price guidance by the
exact residual formula. A finite primal can be repaired against those rows;
if it supplies at least b_r, scale to target equality and construct an exact
inclusive-support KKT witness. Otherwise retain an unknown result. Every
miss, refusal, inactive row, overrun and unattempted row remains. Stop
starting calls when allowance is exhausted; Python return is not a hard wall
clock guarantee.

Execution needs successful density42 completion, a separately reviewed LP
implementation and explicit root scheduling. This checkpoint supplies none
of those execution actions. Compare against the old density cap, all-follower
aggregate-implied component cap, and any exact attained lower endpoint;
keep valid upper improvements separate from proven exact coordinate maxima.
