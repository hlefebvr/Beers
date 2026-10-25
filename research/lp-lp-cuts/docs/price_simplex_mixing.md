# Competitive-price simplex mixing cuts

Status: complete five-case root-LP screen improves all5 compact lower bounds;
all10 selected LP certificates replay exactly. No native timing claim. This is a perspective/disjunctive
relaxation strengthening, with no claim that the underlying principle is new.
The completed OR12 compact60s/workscale10 timing arms cover only the six
five-resource cases. An earlier fifteen-resource compact diagnostic hit its
5000-box cap at11.6s with bound21538.9 on `_7`; the work log records a later
workscale10 diagnostic as pending, not a completed full-five matched screen.

The native compact price-box method minimizes

```
b'lambda + sum_i z_i,
z_i = a_i max(0,p_i-F_i'lambda),
a in D, lambda>=0,
```

using projected McCormick lower planes. A rigorously guarded feasible upper
bound U permits restriction to the **competitive price simplex**
b'lambda<=U: outside it the true objective is already greater thanU because
all z_i are nonnegative. The native `vector_price_bound.cpp` currently uses
separate coordinate caps lambda_s<=U/b_s and tightens those caps after its
initial alternating candidate search; it does not add this simplex or the
mixing cuts below. Adding the simplex alone cannot improve an LP optimum
already<=U (its objective dominates b'lambda), but it justifies substantially
tighter joint product inequalities.

## Global cut and proof

For every item i and every tau>=0,

```
z_i >= (p_i-U*tau)*a_i
       -sum_s max(0,F_si-b_s*tau)*lambda_s.             (1)
```

Fix lambda in the competitive simplex and write
c_s=max(0,F_si-b_s*tau). At a_i=0 the RHS is -c'lambda<=0.
At a_i=1,

```
p_i-U*tau-c'lambda
 <= p_i-F_i'lambda + tau*(b'lambda-U)
 <= p_i-F_i'lambda
 <= max(0,p_i-F_i'lambda).
```

Both the true product at fixed lambda and the candidate RHS are affine in
a_i. Interpolating the endpoint inequalities proves (1) for0<=a_i<=1.
Tau0 recovers the existing compact plane z_i>=p_i*a_i-F_i'lambda.
Between consecutive breakpoints tau=F_si/b_s, the whole candidate row is
affine in tau, so cuts at the breakpoints and0 imply every intermediate one.
Past the largest breakpoint the RHS decreases; no additional row is needed.
A row with p_i-U*tau<=0 is redundant under nonnegative a,lambda,z.
On OR15 this adds at most1500 rows to215 columns, with fewer useful rows
when negative availability coefficients are skipped. It adds no n*k product
variables and differs from the previously measured weak leader-budget RLT
relaxation. It may nevertheless fail to improve bounds or runtime.

For a concrete exact point use p=1,F=(1,4),b=(4,4),U=2,
a=1/4,lambda=(2/5,0). The existing projected plane permits z=0 because
p*a-F'lambda=-3/20. The tau1/4 row requires z>=1/8, while the true product
is3/20. Thus the new plane has strict relaxation content.

## Price-box shift

For a covered box lambda in[l,u], set pi=lambda-l>=0,
P_i=p_i-F_i'l, C=U-b'l. If C<0, the whole box is outside the competitive
simplex and its true objective exceeds U. If P_i<=0, the true gain is zero
throughout the box. Otherwise C>=0 and

```
z_i >= (P_i-C*tau)*a_i
       -sum_s max(0,F_si-b_s*tau)*pi_s.                (2)
```

Use the same endpoint proof after shifting. In original price coordinates,
write c_s=max(0,F_si-b_s*tau); the <= row is

```
(P_i-C*tau)*a_i -sum_s c_s lambda_s -z_i <= -sum_s c_s l_s.
```

This can improve every covered price-box relaxation with the existing
branch-and-bound cover, not just the initial LP. The union coverage and
pending-parent safeguards must remain unchanged. Tightening U only shrinks
the competitive domain; LP certificates above U must still be capped by U
when converted into whole-problem lower bounds. An interrupted auxiliary
solve cannot discard its parent domain merely because newly tightened U
suggests the unsolved child is probably uncompetitive.

## Exact LP certificate and proposed screen

`prototype_price_simplex_mixing.py` builds compact-only and compact+mixing
LPs over the same competitive simplex and finite price caps. Every selected
LP inequality H v<=h has exact rational coefficients (binary normalization
is exact). For arbitrary nonnegative multipliers mu, repair

```
R=c+H'mu,
L=-h'mu+sum_j min(R_j*l_j,R_j*u_j).
```

L is a certified lower bound for the restricted LP, regardless of reported
LP status/dual feasibility. The whole bilevel lower bound is min(U,L), since
the excluded price region has true objective>U. The script rounds selected
multipliers to denominator2^40 and computes this expression with exact
Fractions. Its `--replay` mode reconstructs all rows and checks saved
certificates with zero optimization calls. Guarded-U provenance comes from
an existing native audit and is explicitly not independently revalidated by
this script. This inheritance must be retained in any report.

The source passes compilation-to-bytecode and rational point/row/certificate
checks, with no LP calls. Run only in a coordinated gap with no timing jobs:

```
python3 research/lp-lp-cuts/scripts/prototype_price_simplex_mixing.py \
 --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5 \
 --instances-file ACTUAL_FIVE_CASE_MEMBERSHIP_FILE \
 --previous-audit research/lp-lp-cuts/results/vector_price_primal/timing/analysis.json \
 --output /tmp/or15-price-simplex.json --seconds 60
python3 research/lp-lp-cuts/scripts/prototype_price_simplex_mixing.py \
 --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5 \
 --replay /tmp/or15-price-simplex.json
```

Check the actual previous-audit path/schema and membership path before
launch. `--upper-json` alternatively accepts an explicit instance-to-guarded-U
mapping. A first negative root LP screen should stop native integration.
Positive root strength only justifies bounded spatial-price experiments,
followed by fully charged same-pin native timing comparisons on all five.
The raw unit-cap zero-sum packing detector supplies mathematical eligibility;
no instance name or manual resource selection enters the inequality.

## Native arithmetic requirements

U must be a validated upper certificate for the **same leader domain**.
For MIP-LP, a continuous-leader U is insufficient; current global price
bounds use continuous-leader relaxation witnesses and must retain their
relaxation-proof treatment rather than claiming integer-domain cutoff validity.
For a continuous relaxation used only to lower-bound MIP-LP, the domain is
that relaxation and its own U is valid for that auxiliary lower-bound search.
Do not inject that U as a main integer incumbent.

Coefficient rounding or omission must weaken the constructed <= row over
its full finite box: accumulate the worst positive row error and raise RHS
outward. Compute C downward or otherwise repair all resulting coefficient
changes, including the shifted RHS; simply rounding C or tau in isolation
can strengthen a row. Any nonnegative approximate tau still selects a
mathematically valid exact row, so rational/binary tau can avoid ambiguous
breakpoint division. The existing finite-box residual bound can certify the
resulting safely relaxed floating LP. A real native feature needs explicit
work/deadline accounting, tests proving its gate fires, objective controls,
and the normal full bilevel/ordinary-core checks as applicable.

## Direct summed rows in the actual KKT formulation

A native price-space lower bound is not the only delivery route. Under the
additional KKT guards below, every competitive actual KKT point satisfies

```
p'y >= sum_i (p_i-U*tau_i)*a_i
       +sum_s [b_s-sum_i max(0,F_si-b_s*tau_i)]*lambda_s.  (3)
```

Each tau_i>=0 can be chosen independently. This sums the item mixing rows
and eliminates every auxiliary product z. In original unit-gate columns
x_partner(i), write c_i=p_i-U*tau_i and
h_s=b_s-sum_i max(0,F_si-b_s*tau_i). The delivered >= row is

```
p'y + sum_i c_i*x_partner(i) -sum_s h_s*lambda_s >= sum_i c_i.
```

Its coefficient signs are not restricted; rounding must weaken the **whole**
row over finite global original-column boxes. Existing primal-only radial
rows cannot establish this dual-dependent inequality. Conversely, adding
this inequality to the native KKT formulation may interact with ordinary SD
and complementarity rows better or worse than a standalone price LP.
No native benefit follows from the17% first exploratory price-LP improvement.

### Strong-duality and bound-dual guards

For the actual built model, let gate multipliers be mu, lower-bound
multipliers nu, and finite constant upper-bound multipliers eta. When all
follower lower bounds are0, stationarity and strong duality give

```
F'lambda+mu+eta-nu=p,
p'y=b'lambda+a'mu+u'eta.
```

If lambda,mu,eta,nu>=0 and every such u_i>=1>=a_i, then

```
p'y >= b'lambda + sum_i a_i max(0,p_i-F_i'lambda).
```

The RHS uses a feasible follower dual canonical gain, bounded above by this
particular optimal dual's value. Moreover p'y>=b'lambda, so p'y<=U implies
the required competitive price simplex. This proves (3). A finite upper
bound is harmless if its multiplier is pinned identically0 even when u<1.
Do not silently drop other bound-dual contributions.

A **tightened follower upper bound u_i<1 with a nonzero eta_i breaks the
raw-resource-lambda-only proof**: u_i eta_i may be less than a_i eta_i.
Positive follower lower bounds likewise add negative terms to dual value,
and free/negative row duals break the nonnegative price-simplex argument.
A first implementation should refuse these cases unless it explicitly uses
an extended proof. LLPresolve can tighten bounds or flip senses before the
KKT model exists, even though it preserves all original indices. An
original raw detector match alone is insufficient for this direct row.

A broader extension treats every built finite upper bound u_i>0 as an
additional genuine packing resource e_i'y<=u_i, with price eta_i. Then use
F_extended=[F;I_selected], b_extended=[b;u_selected], and the existing bound
dual columns as its prices. Stationarity and strong duality become the
standard packing equations again, provided all lower bounds remain0 and
all resource/gate prices are nonnegative. Sparse resources cause no problem
for the mixing proof; dense full support was needed only by the earlier
radial Charnes-Cooper finite-cap proof. Zero capacities, fixed variables,
and nonzero lower bounds need a separate treatment or refusal. In
particular U/b is not a finite bound for a zero-capacity resource.

### Exact original-KKT mapping

`ModelBuilder::dual_lower_level` creates every follower-row dual, in original
local follower-row order, followed by original lower-bound duals and upper-
bound duals. Therefore raw resource s maps to

```
original_lambda_col = first_dual_var_idx + packing.follower_row[s].
```

The sign is **positive**: the original maximize-follower stationarity is
D'lambda +eta -nu =p. There is no row scaling in this original binding.
`first_dual_var_idx` is captured by `KktReformulation::build_model()` before
creating the block; pass this actual value into a module rather than
inferring it from a width alone. Verify source local-row counts/IDs,
unchanged C,D,b,p, primal names and unit-gate coefficients against the built
instance. Current native row dual names are
`lambda_<ul_num_primal_constraints+local_row>`; names are useful checks, not
an alternative mathematical mapping. Bound-dual columns use
`first_dual_var_idx+instance.ub_dual_pos(position)` with
`ll_var_with_ub_idxs[position]` identifying the associated original follower.
Read the actual built model's bound values and dual signs/pins.

Appending an ordinary complete original-KKT row **before HiGHS MIP
presolve** lets normal HiGHS presolve/postsolve own all transformations. No
new annotation remap is needed for that eager route. A separator acting on
a root/node LP must instead map from orig_model_ through the current full
postsolve stack, refuse unsupported transformed terms, enforce round trips
and generation/width stamps, and reject the **whole row** if any necessary
term cannot be safely mapped. A missing resource term cannot be dropped.
Never apply raw first_dual+row indices directly to a reduced LP. Existing
`presolve_raw_index_contract.md` explicitly requires this lifecycle.

### Cheap separation of tau

For fixed observed a_i and nonnegative prices lambda, the RHS item function

```
h_i(tau)=(p_i-U*tau)*a_i-sum_s(F_si-b_s*tau)_+*lambda_s
```

is piecewise-linear concave in tau. Its slope is
-U*a_i+sum_{s:F_si/b_s>tau} b_s*lambda_s. Sort the fixed ratios F_si/b_s
once per item; then find where the remaining price weight drops below
U*a_i. This chooses a maximizing breakpoint in O(k) after sorting, or just
enumerate0 and the k breakpoints. If b'lambda<=U*a_i, tau0 is already best.
Any finite nonnegative rounded tau is safe; exact breakpoint division is
not necessary for validity. On100 items and15 resources, forming one
summed row needs only around1500 coefficient operations after selection.
A valid but loose U can make most selected tau0 and erase the extra
strength, so keep upper-bound quality and its preparation cost visible.

A native direct-row experiment should start with eager original-KKT
closure, a small fixed number of cuts, guarded U, and strict mapping/bound
refusal. Dynamic post-root delivery is separate integration work; the scalar
floor channel cannot carry arbitrary dual-dependent rows. Matched timing
must include upper-certificate selection, probe LPs, tau selection, and every
failed/refused candidate. Automatic structural detection is possible under
these guards; automatic performance activation still requires held-out
measurements rather than case names.

## Completed OR15 root-LP diagnostic

The entire five-case screen completed with the same inherited guarded-U
sources. Both variants include the competitive-price simplex. Compact
versus mixing numerical objectives (both accompanied by exact repaired
lower certificates) are:

| Case suffix | Compact | Mixing |
|---|---:|---:|
| 10 | 17855.5953 | 20848.6608 |
| 5 | 18429.9443 | 21217.7327 |
| 6 | 17625.8383 | 20680.0428 |
| 7 | 18018.5447 | 20739.6917 |
| 9 | 18281.9657 | 21369.2590 |

This is relaxation strength, not an end-to-end gain; the resulting lower
bounds still trail the uniform radial bound. Ten exact certificates replay
without LP calls. Saved [screen and source hashes](../results/or15_price_mixing/screen.json).
Next assess whether these rows accelerate the spatial cover or strengthen
the original KKT relaxation through the summed direct row derived above.

## Related principles and scope of the literature check

[Hijazi, Perspective Envelopes for Bilinear Functions (2015)](https://optimization-online.org/2015/03/4841/)
uses additional domain constraints to strengthen bilinear relaxations via
perspective envelopes. [Locatelli, On the computation of convex envelopes
for bivariate functions through KKT conditions](https://optimization-online.org/2016/01/5280/)
considers envelopes over polytopes. These primary sources support the
established domain-aware convexification principle; their abstracts do not
establish the exact item-price formula or LP-LP implementation above.
No first-in-literature claim is made for either.

## Native direct-row prototype, source checkpoint

The separate `packing_price_mixing_cuts.{h,cpp}` module implements eager
original-KKT summed rows under default-off
`HBS_PACKING_PRICE_MIXING_CUTS`. Its binding accepts `(target, raw, built,
first_dual_var_idx, wall_cap, Settings)`. Integration through KKT/CMake/options
is owned by the root implementation task. This checkpoint records source
preparation only; it has not yet been compiled or executed.

The first implementation uses the strict raw-resource-price proof, without
the sparse bound-eta extension. It refuses changed original leader boxes or
original leader rows, raw/built C,D,b,dl/A,B,a/objective differences, changed
primal names, positive follower lower bounds, a tightened upper bound with a
nonzero eta column, noncontinuous target columns, scaling, offset, quadratic
terms, and negative/free row or bound duals. It checks actual original primal
rows and actual original stationarity rows, not merely their names. All
needed row and bound complementarity conditions must be registered or
already identically satisfied by an actual zero dual/fixed primal/tight row.
Stationarity-only target models are refused. This narrow coverage test does
not currently support a different exact-SD encoding in place of pairs.

Seed generation reuses the bounded compact vector-price routine with no
spatial splits, at most100 auxiliary LPs and a1-second allowance, to obtain
a guarded continuous-leader upper value. The cached primal is not submitted.
It then selects independent tau breakpoints at a captured original KKT
primal/dual point. A plain LP clone is the fallback; an optional one-thread
annotated root probe supplies actual SD-root geometry under a.25-second
ceiling. Every probe and seed shares the total10-second maximum deadline,
with at most10 rounds and a shared simplex-iteration allowance. Annotated
probe iteration counters do not enumerate all nested SD auxiliary work;
its wall deadline covers that work. No CGLP is solved by this module.

Outward arithmetic builds A_i<=p_i-U*tau_i and
H_s<=b_s-sum_i(F_si-b_s*tau_i)_+. The row uses the same represented A in
both the x coefficient and the RHS sum, accumulated downward. This directly
weakens the exact RHS over a>=0 and lambda>=0, including negative A/H.
No coefficient normalization is performed. Before calling addRow, tiny
positive LHS terms are compensated against genuine unit boxes for primal
x/y, or actual finite model upper bounds for resource lambda. If a required
positive tiny lambda coefficient has no finite model bound, the entire row
is refused. Removing a tiny negative LHS term only increases the LHS and is
safe for the checked nonnegative columns. Original unit gates establish
y<=1 even if its stored primal upper bound is infinite.

`TestPackingPriceMixingCuts.cpp` includes a live analytical strictness point
(tau-zero summed RHS.2, new RHS.275 at objective.2), independent tiny follower
LP/grid validity controls restricted to the supplied valid U, an actual
root producer with reversed gate partners, retention of an independently
known original-KKT optimum, annotation preservation, and refusal instruments
for missing pairs, changed costs/stationarity/names/scaling/types, raw/built
mismatch and tightened upper-bound eta. Source-only structural checks pass;
root-coordinated compile/native validation remains required before claiming
this implementation ready or measuring performance.
