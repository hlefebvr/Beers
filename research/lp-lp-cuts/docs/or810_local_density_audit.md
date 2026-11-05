# Local density tightening and global mass lifting: exact OR810 screen

The new arithmetic screens find no useful root separator in the tested
families. They do identify a sound way to tighten packing resource prices
inside a node, but the frozen hypothetical child boxes yield only small
additional changes. No native solver call, build, timing run, source change,
or automatic activation accompanies this report.

The inputs are all nine previously frozen higher-resource cells:
resources9/15/29 by items100/250/500, first lexical AUTO timeout, all rho0.25.
The original declared private build/SD profile and its limitations remain
those of [the archived first-LP diagnostic](or810_subset_mixed_native.md).
There are42 valid baseline/full/subset/aggregate/gap points; three previously
unavailable extension points remain unavailable. These are first LP points,
not final main-root points or a sample of actual search nodes.

## Direct aggregate and objective-aware support are negative here

Exact represented evaluation of `b'lambda-p'y` finds no meaningful violation
on any of42 points. Its maximum is6.129505e-11. The simple direct SD aggregate
therefore cannot separate these saved points. This closes the specific
arithmetic question left in [the joint-cap review](or810_joint_price_caps.md);
it does not prove a complete native relaxation implication.

For each case, every valid saved leader point is clipped and scaled downward
to satisfy its original nonnegative budgets exactly. Every saved nonnegative
resource-price vector is paired with each repaired leader to certify

```
U = b'pi + sum_i (1-x_i)*max(0,p_i-F[:,i]'pi).
```

The least such U is a valid upper bound on the global zero-sum optimum.
Inside the competitive region `p'y<=U`, the other-resource support bound can
add the profit budget `p'y<=U`. After dualizing the other resources with
previously certified prices, the remaining one-budget support is an exact
fractional knapsack and requires no LP. On these nine cases this gives
**zero** resource caps tighter than the simpler
`min(existing other-resource cap,U/b_r)`. This rejects this saved-witness and
saved-price portfolio, not all possible competitive support caps. A globally
optimality-valid upper restriction must never be relabelled as a constraint
valid for all worse bilevel-feasible points.

## Node-local density proof

Let `u_i` be a committed upper bound on the actual follower column in the
current node. Let `L_s>=0` be committed lower bounds on other resource duals.
For a proposed cap T on resource r, define

```
H(T) = {i : p_i > F_ri*T + sum_{s!=r} F_si*L_s}.
```

If `lambda_r>T`, stationarity and zero-lower-bound complementarity imply
that every positive target-consuming follower item belongs to H(T). Resource r is then
tight. Consequently either of the strict upper certificates

```
sum_{i in H(T)} F_ri*u_i < b_r,

b_-r'pi + sum_{i in H(T)} u_i*max(0,F_ri-F_-r,i'pi) < b_r,
pi>=0,
```

proves `lambda_r<=T` for every KKT point of that node. The second is ordinary
weak duality for target consumption over the other resource constraints.
No leader row is used as a follower-optimality certificate. Zero actual
follower lower bounds, nonnegative resource/gate/upper contributions, actual
row/lower complementarity, and the stated committed node bounds are required.
An LP point's current coordinate is not a committed bound.

The arithmetic screen reuses the previous other-resource price guidance and
uses L=0. It fixes y to zero successively in decreasing archived
`y_i*lower_dual_i` order, with follower-name tie breaks. These are explicitly
hypothetical nested child domains, not measured tree paths. All50 domains
are retained. Seven cases have no improvement. The29-resource100-item case
tightens one cap by0.6401% after its one zero fixing. The29-resource500-item
case tightens four distinct caps by depth11, with maximum0.5877% improvement.
This is insufficient evidence to prioritize a native refresh over a stronger
bound mechanism. Local positive lower resource-price bounds were not tested.

## A global mass cut from the same proof also fails this root screen

Let M be an independently valid ALL-KKT cap on lambda_r and choose any
`0<=T<=M`. Define `H={i:p_i>T*F_ri}`. If lambda_r>T, all target-resource
consumption lies in H and resource r binds. Otherwise lambda_r<=T. These two cases
prove the unconditional row

```
b_r*lambda_r - (M-T)*sum_{i in H} F_ri*y_i <= b_r*T.
```

At T=0 this is the ordinary resource complementarity box hull. Positive T
couples price with high-density follower mass. This follows from elementary
KKT and disjunctive arguments; no novelty claim is made.

The screen checks every exact rational `p_i/F_ri` breakpoint in [0,M], plus
0 and M, and both guarded values around every breakpoint, with guard
`1e-7*max(1,M)` clipped to [0,M]. It uses the independently recertified
represented native rowwise caps. There are **98,824 exact thresholds and
195,136 guarded thresholds** over722 resource/point pairs, covering all42
points. No exact or guarded row violates a point by1e-6 in the normalized
units obtained by dividing the row by b_r. The maximum exact normalized
violation is **-0.54572618**.

A conservative binary64 row control also fails to separate any point. It
rounds M-T up to a power of two and rounds b_r*T upward. Raw F and b are
small exact integers, so all retained coefficients are exact binary64; a
minimum factor keeps negative terms above the backend tiny threshold.
Increasing that factor weakens the <= row for genuine y>=0. Tiny archived
point-box residuals are retained and evaluated without clamping; their
effect on the weakening comparison is bounded exactly. This control verifies
arithmetic behavior, not native row delivery. No native recapture or timing
campaign is justified by these null violations.

## Safe location for a future node implementation

The separator's pool is not node local. `HighsSeparation::separationRound`
passes `mipworker_.getCutPool()` to every separator. The master worker uses
the global pool, while worker pools synchronize active or propagated rows
unconditionally into the global pool. Neither the row slot nor sync carries
branch-bound dependencies. A node-dependent price cap must not enter that
pool as a row.

The existing node domain provides the narrower route: after
`localdom.propagate()` and before `lp->flushDomain(localdom)` in
`HighsSearch::evaluateNode`, append a proved local upper bound with
`localdom.changeBound(...,Reason::unspecified())`, then propagate normally.
The current complementarity propagator already uses this reason for a local
lambda=0 inference from a resource that cannot bind. Unknown reasons remain
unresolved conflict literals; backtracking restores the previous bound, and
queued node stacks retain and restore their tightest changes. A native
implementation still requires exact original-to-presolved identities, full
branch/backtrack/queue/conflict validation, and an outward scale-aware
certificate. This audit makes no implementation or performance claim.

Another prospective node mechanism is to invoke existing exact scalar/two-price
machinery once committed bounds fix all but one/two resource prices to zero.
Restricting the dual price domain gives a lower bound for that KKT piece;
it cannot become a root lower bound without covering every omitted price
face. Actual node frequency and incremental bound strength must be measured
before implementing it. The earlier
[resource-core floor](resource_core_price_floor.md) already identifies small
remaining price support as a prospective node use; it is not a new principle.

## Artifacts

- [Direct, competitive and hypothetical-node arithmetic](../results/or810_local_density_screen.json)
- [Complete threshold screen](../results/or810_density_mass_screen.json)
- [Local audit script](../scripts/audit_or810_local_density_candidates.py)
- [Mass-cut screen script](../scripts/screen_or810_density_mass_cuts.py)

Run both scripts with `python3 -B` after timing campaigns are idle. They use
only the standard library and the existing exact raw reader. Original input,
capture, reused guidance and script hashes are retained in the artifacts.
